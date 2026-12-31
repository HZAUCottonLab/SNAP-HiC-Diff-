"""Scientific differential tests: run these on a compute node, not the login node."""

import inspect
from pathlib import Path
import subprocess
import sys
import types

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest


REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import tad_window_inputs as inputs
from tad_from_mcool import iter_pixels_as_triples

REFERENCE = "7c4dd8a5f785b75bd7844c12c0eeaa2f2b146dcc"
KERNEL = "scripts/python3_3dnetmod/slice_genomic_coordinates_genomewide_majregv.py"
WINDOW_KEYS = ("start", "stop", "first", "last", "number", "region", "logged",
               "stride", "overlap", "qnorm", "final_start")


def original_kernel():
    source = subprocess.check_output(["git", "show", REFERENCE + ":" + KERNEL], cwd=REPO, text=True)
    module = types.ModuleType("original_window_kernel")
    exec(compile(source, REFERENCE + ":" + KERNEL, "exec"), module.__dict__)
    return module


def recorded_plan(module, chrom, size, settings, monkeypatch):
    records = {}
    names = list(inspect.signature(module.MatrixMake).parameters)

    class Recorder:
        def __init__(self, *args, **kwargs):
            self.arguments = dict(zip(names, args))
            self.arguments.update(kwargs)
            self.current_char_counts = 0

        def save(self, heatmap, counts, bed):
            identifier = heatmap.split("_tag_")[0]
            records.setdefault(identifier, []).append({key: self.arguments[key] for key in WINDOW_KEYS})

    monkeypatch.setattr(module, "MatrixMake", Recorder)
    stride = int(settings["region_size"]) - int(settings["overlap"])
    _, total = module.process4((chrom, "bins.bed", "counts", "sample", settings["overlap"],
                               stride, settings["logged"], size, settings.get("qnorm", "False"), "tag"))
    for group in range(1, total + 1):
        records.setdefault(chrom + "." + str(group), [])
    return records


@pytest.mark.parametrize("size", [1, 50, 100, 101, 102, 150, 151, 152, 200, 251, 252, 401, 451, 452, 2500])
@pytest.mark.parametrize("region_size,overlap,qnorm", [(150, 100, "False"), (10, 2, "False"),
                                                      (10, 2, "True"), (12, 6, "False")])
def test_plan_matches_recorded_original_process4(size, region_size, overlap, qnorm, monkeypatch):
    settings = {"region_size": str(region_size), "overlap": str(overlap), "logged": "True", "qnorm": qnorm}
    expected = recorded_plan(original_kernel(), "HC04_A06", size, settings, monkeypatch)
    actual = inputs.plan_windows("HC04_A06", size, settings)
    assert {group["id"]: group["windows"] for group in actual} == expected
    # Nonempty constructor order, not merely membership, is scientific input.
    assert [window for group in actual for window in group["windows"]] == [
        window for windows in expected.values() for window in windows
    ]


def make_cooler(tmp_path, size=452):
    bins = pd.DataFrame({"chrom": ["HC04_A06"] * size + ["HC04_A07"] * 7,
                         "start": list(range(0, size * 4000, 4000)) + list(range(0, 7 * 4000, 4000)),
                         "end": list(range(4000, (size + 1) * 4000, 4000)) + list(range(4000, 8 * 4000, 4000))})
    # No eligible cis in the first 101..151 window. Its first outside row is
    # trans, and it is consumed by the old cursor. The next cis row survives.
    rows = [(0, 0, 2.0), (59, 64, 3.0), (151, size, 7.0), (152, 152, 2.0),
            (160, 161, 0.99999949), (170, 171, 1.00000049), (200, 201, 2.123456789),
            (size - 2, size - 1, 8.7654321), (size, size, 3.0), (size + 1, size + 2, 0.0)]
    pixels = pd.DataFrame(sorted(rows), columns=["bin1_id", "bin2_id", "count"])
    path = tmp_path / "source.cool"
    cooler.create_cooler(str(path), bins, pixels, dtypes={"count": "float64"}, ordered=True)
    weights = np.linspace(0.01, 0.2, len(bins))
    weights[0] = np.nan
    weights[size + 1] = 0.0
    with h5py.File(path, "r+") as handle:
        handle["bins"].create_dataset("weight", data=weights)
    return str(path)


def global_scale(clr):
    frame = clr.pixels()[:]
    count = frame["count"].to_numpy(dtype=float)
    weights = clr.bins()[:]["weight"].to_numpy(dtype=float)
    weight1 = weights[frame["bin1_id"].to_numpy()]
    weight2 = weights[frame["bin2_id"].to_numpy()]
    keep = (np.isfinite(count) & (count > 0) & np.isfinite(weight1) & np.isfinite(weight2)
            & (weight1 > 0) & (weight2 > 0))
    value = count * weight1 * weight2
    keep &= np.isfinite(value) & (value > 0)
    return float(count[keep].sum() / value[keep].sum())


@pytest.mark.parametrize("signal", ["raw", "balanced"])
def test_indexed_cis_preserves_original_values_and_order(tmp_path, signal):
    uri = make_cooler(tmp_path)
    clr = cooler.Cooler(uri)
    scale = global_scale(clr) if signal == "balanced" else None
    triples = list(iter_pixels_as_triples(clr, signal))
    for chrom in clr.chromnames:
        first, last = clr.extent(chrom)
        expected = [(b1 - first, b2 - first, value) for b1, b2, value in triples
                    if first < b1 <= last and first < b2 <= last]
        actual = inputs.read_cis_pixels(uri, chrom, signal, scale)
        assert [tuple(row) for row in zip(*actual)] == expected
        assert actual[0].dtype == actual[1].dtype == np.dtype("int64")
        assert actual[2].dtype == np.dtype("float64")
        assert list(actual[0]) == sorted(actual[0])


def test_balanced_rejects_missing_global_scale(tmp_path):
    with pytest.raises(ValueError, match="global scale"):
        inputs.read_cis_pixels(make_cooler(tmp_path), "HC04_A06", "balanced", None)


def write_original_chromosome_inputs(directory, clr, chrom, signal):
    input_dir = directory / "input"
    input_dir.mkdir(parents=True)
    first, last = clr.extent(chrom)
    with (input_dir / (chrom + "_tag_counts")).open("w") as handle:
        for bin1, bin2, value in iter_pixels_as_triples(clr, signal):
            if first < bin1 <= last:
                handle.write("%s\t%s\t%f\n" % (bin1 - first, bin2 - first, value))
    with (input_dir / (chrom + "_tag_bins.bed")).open("w") as handle:
        bins = clr.bins().fetch(chrom)
        for index, (start, end) in enumerate(zip(bins["start"], bins["end"]), 1):
            handle.write("%s\t%s\t%s\t%s\n" % (chrom, start, end, index))


@pytest.mark.parametrize("size", [401, 451, 452])
@pytest.mark.parametrize("logged", ["True", "False"])
@pytest.mark.parametrize("signal", ["raw", "balanced"])
def test_paired_files_and_matrices_match_original_in_reverse_group_order(tmp_path, monkeypatch, size, logged, signal):
    uri = make_cooler(tmp_path, size)
    clr = cooler.Cooler(uri)
    settings = {"region_size": "150", "overlap": "100", "logged": logged}
    groups = inputs.plan_windows("HC04_A06", size, settings)
    legacy = tmp_path / "legacy"
    write_original_chromosome_inputs(legacy, clr, "HC04_A06", signal)
    monkeypatch.chdir(legacy)
    original_kernel().process4(("HC04_A06", "bins.bed", "counts", "sample", 100, 50,
                                logged, size, "False", "tag"))
    candidate = tmp_path / "candidate"
    manifest = {"input_uri": uri, "sample": "sample", "signal": signal,
                "resolution": 4000, "settings": settings, "tags": ["tag", "gps", "mmcp", "hsvm"],
                "code_dir": str(REPO / "scripts/staged_backend/python3_3dnetmod"), "retain_matrices": True,
                "scale": global_scale(clr) if signal == "balanced" else None}
    results = {group["id"]: inputs.build_superregion(group, manifest, candidate)
               for group in reversed(groups)}
    for group in groups:
        result = results[group["id"]]
        if not group["windows"]:
            assert result["status"] == "empty" and result["artifacts"] == []
            assert not list((candidate / "input").glob(group["id"] + "_*final*"))
            continue
        assert result["status"] == "built"
        for key, suffix in [("bed", ".bed"), ("counts", "_pvalues.counts")]:
            # This is exactly the shell cat order of old preprocessing.
            legacy_files = sorted((legacy / "input").glob(group["id"] + "_tag_sample0*" + suffix))
            expected = b"".join(path.read_bytes() for path in legacy_files)
            assert legacy_files
            assert Path(result[key]).read_bytes() == expected
        for matrix in result["matrices"]:
            old = legacy / "input" / (group["id"] + "_tag_sample" + str(matrix["number"]).zfill(5) + "_heatmap.csv")
            assert Path(matrix["path"]).read_bytes() == old.read_bytes()


def test_original_file_entrypoint_retains_constructor_and_pair_bytes(tmp_path, monkeypatch):
    uri = make_cooler(tmp_path)
    clr = cooler.Cooler(uri)
    original = tmp_path / "old"
    candidate = tmp_path / "new"
    for directory in (original, candidate):
        write_original_chromosome_inputs(directory, clr, "HC04_A06", "raw")
    element = ("HC04_A06", "bins.bed", "counts", "sample", 100, 50, "True", 452, "False", "tag")
    monkeypatch.chdir(original)
    expected = original_kernel().process4(element)
    monkeypatch.chdir(candidate)
    result = inputs._window_module(inputs._default_code_dir()).process4(element)
    assert result == expected
    old_paths = sorted(path.name for path in (original / "input").iterdir())
    assert sorted(path.name for path in (candidate / "input").iterdir()) == old_paths
    for name in old_paths:
        assert (candidate / "input" / name).read_bytes() == (original / "input" / name).read_bytes()


def test_changed_plan_is_rejected(tmp_path):
    uri = make_cooler(tmp_path)
    settings = {"region_size": "150", "overlap": "100", "logged": "True"}
    group = inputs.plan_windows("HC04_A06", 452, settings)[0]
    group["windows"][0]["stop"] += 1
    with pytest.raises(ValueError, match="original window plan"):
        inputs.build_superregion(group, {"input_uri": uri, "sample": "sample", "signal": "raw",
                                        "tags": ["tag"], "settings": settings}, tmp_path / "output")
