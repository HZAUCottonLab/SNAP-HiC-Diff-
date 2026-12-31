"""Indexed inputs for the original 3DNetMod window constructor sequence."""

from functools import lru_cache
import importlib.util
import json
import math
from pathlib import Path


@lru_cache(maxsize=4)
def _window_module(code_dir):
    path = Path(code_dir) / "slice_genomic_coordinates_genomewide_majregv.py"
    spec = importlib.util.spec_from_file_location("tad_window_kernel", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _default_code_dir():
    return str(Path(__file__).resolve().parent / "staged_backend" / "python3_3dnetmod")


def plan_windows(chrom, n_bins, settings):
    """Return original groups and all MatrixMake coordinate arguments in order."""
    overlap = int(settings["overlap"])
    stride = (int(settings["region_size"]) - overlap
              if "region_size" in settings else int(settings["stride"]))
    if stride <= 0 or n_bins < 1 or overlap < 0:
        raise ValueError("window settings require positive stride/bins and nonnegative overlap")
    groups, _ = _window_module(_default_code_dir()).window_plan(
        str(chrom), int(n_bins), overlap, stride, str(settings["logged"]),
        str(settings.get("qnorm", "False")),
    )
    return groups


def _read_pixels(uri, chrom, signal, scale, *, include_trans=False):
    import cooler
    import numpy as np

    if signal not in {"raw", "balanced"}:
        raise ValueError("signal must be raw or balanced")
    if signal == "balanced" and (scale is None or not math.isfinite(scale) or scale <= 0):
        raise ValueError("balanced inputs require a fixed positive global scale")
    clr = cooler.Cooler(uri)
    first, last = clr.extent(chrom)
    # Reading stored bin1 rows keeps the source order and never mirrors pixels.
    with clr.open("r") as group:
        left = int(group["indexes/bin1_offset"][first])
        right = int(group["indexes/bin1_offset"][last])
        frame = clr.pixels()[left:right]
        bin1 = frame["bin1_id"].to_numpy(dtype=np.int64)
        bin2 = frame["bin2_id"].to_numpy(dtype=np.int64)
        count = frame["count"].to_numpy(dtype=np.float64)
        keep = np.isfinite(count) & (count > 0)
        value = count
        if signal == "balanced":
            if "weight" not in group["bins"]:
                raise ValueError("balanced inputs require source weights")
            local_weight = group["bins/weight"][first:last]
            other_ids, inverse = np.unique(bin2, return_inverse=True)
            weight1 = local_weight[bin1 - first]
            weight2 = group["bins/weight"][other_ids][inverse]
            keep &= (np.isfinite(weight1) & np.isfinite(weight2)
                     & (weight1 > 0) & (weight2 > 0))
            value = count * weight1 * weight2
            keep &= np.isfinite(value) & (value > 0)
            value = value * scale
    if not include_trans:
        keep &= (bin2 >= first) & (bin2 < last)
    return bin1[keep] - first + 1, bin2[keep] - first + 1, value[keep]


def read_cis_pixels(uri, chrom, signal, scale=None):
    """Return 1-based local bin IDs and float64 values in storage order.

    Values are not rounded here: MatrixMake's memory parser applies the same
    six-decimal conversion as the legacy chromosome counts writer.
    """
    return _read_pixels(uri, chrom, signal, scale)


def _window_cursors(groups, pixels):
    """Record the original readfile seek as a row offset for every window.

    The early default windows expand backwards. Reading every pixel in each
    window would restore rows the original seek had already passed. Trans
    rows participate in cursor advancement even though test rejects them.
    """
    bin1, bin2, _ = pixels
    cursor = 0
    cursors = {}
    for group in groups:
        for window in group["windows"]:
            cursors[window["number"]] = cursor
            increase = True
            index = cursor
            while index < len(bin1):
                first, second = int(bin1[index]), int(bin2[index])
                if (window["start"] <= first <= window["stop"]
                        and window["start"] <= second <= window["stop"]
                        and (first >= window["stop"] - window["overlap"]
                             or first >= window["final_start"])):
                    increase = False
                if increase:
                    cursor = index + 1
                if first > window["stop"]:
                    break
                index += 1
    return cursors


@lru_cache(maxsize=1)
def _chromosome_input(uri, chrom, signal, scale, settings_json):
    import cooler

    pixels = _read_pixels(uri, chrom, signal, scale, include_trans=True)
    bins = cooler.Cooler(uri).bins().fetch(chrom)
    rows = [[str(chrom), str(start), str(end), str(index)]
            for index, (start, end) in enumerate(zip(bins["start"], bins["end"]), 1)]
    groups = plan_windows(chrom, len(rows), json.loads(settings_json))
    return pixels, rows, groups, _window_cursors(groups, pixels)


def build_superregion(item, input_manifest, output_dir):
    """Build one original group and return its actual paired artifact paths."""
    for value in (item["id"], input_manifest["sample"], input_manifest["tags"][0]):
        if not value or Path(value).name != value or value in {".", ".."}:
            raise ValueError("artifact names must be single path components")
    settings = input_manifest["settings"]
    if str(settings.get("qnorm", "False")) != "False":
        raise ValueError("mcool inputs use the original HiC (qnorm=False) format")
    pixels, rows, groups, cursors = _chromosome_input(
        input_manifest["input_uri"], item["chrom"], input_manifest["signal"],
        input_manifest.get("scale"), json.dumps(settings, sort_keys=True),
    )
    expected = next((group for group in groups if group["id"] == item["id"]), None)
    if item != expected:
        raise ValueError("superregion differs from the original window plan")
    result = {"id": item["id"], "chrom": item["chrom"], "artifacts": [],
              "status": "empty" if not item["windows"] else "built", "matrices": []}
    if not item["windows"]:
        return result
    kernel = _window_module(str(Path(input_manifest.get("code_dir", _default_code_dir())).resolve()))
    input_dir = Path(output_dir).resolve() / "input"
    input_dir.mkdir(parents=True, exist_ok=True)
    stem = item["id"] + "_" + input_manifest["sample"] + "_" + input_manifest["tags"][0]
    counts_path = input_dir / (stem + "finalpvalues.counts")
    bed_path = input_dir / (stem + "final.bed")
    counts_tmp = counts_path.with_name(counts_path.name + ".tmp")
    bed_tmp = bed_path.with_name(bed_path.name + ".tmp")
    with counts_tmp.open("w") as counts, bed_tmp.open("w") as bed:
        for window in item["windows"]:
            offset = cursors[window["number"]]
            data = kernel.MatrixMake(None, None, find_char_counts=0,
                                    pixels=tuple(array[offset:] for array in pixels),
                                    bed_rows=rows, **window)
            data.write_pair(counts, bed)
            if input_manifest.get("retain_matrices", False):
                import numpy as np
                matrix_path = input_dir / (stem + str(window["number"]).zfill(5) + "_heatmap.csv")
                np.savetxt(str(matrix_path), data.Heatmap, delimiter=",", fmt="%f")
                result["matrices"].append({"number": window["number"], "path": str(matrix_path)})
    counts_tmp.replace(counts_path)
    bed_tmp.replace(bed_path)
    result.update(counts=str(counts_path), bed=str(bed_path))
    result["artifacts"] = [{"kind": "counts", "path": str(counts_path)},
                           {"kind": "bed", "path": str(bed_path)}]
    return result
