#!/usr/bin/env python3
"""CHESS (chess-hic) sliding-window similarity.

A call is a window, placed at its centre; it has no boundary direction and never enters the
boundary ranking. score = 1 - ssim. The CHESS documentation gives no fixed cut-off: it advises
quantiles of a reference comparison (SN 90th, SSIM 10th percentile). The references are null
replicate pairs of the same species and protocol at matched depth, never this run itself, because
its own quantiles always call some windows. With several references each threshold is the median
over pairs. For a null comparison, pass all other null pairs (leave one out).

``--reference-only`` runs CHESS on a null pair and writes the native table that serves as a
reference; it makes no call. z_ssim is normalised within a run and is not used.
"""
import hashlib
import os
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd

from benchmark import schema
from benchmark.adapters import base
from benchmark.runner import ToolFailure

TOOL = "CHESS"
TRACKS = ("unified_20kb",)
RESOLUTION = 20000
WINDOW_BP, STEP_BP = 3_000_000, 100_000
MIN_WINDOW_BINS = 20  # smaller matrices are skipped by the tool
SN_QUANTILE, SSIM_QUANTILE = 0.9, 0.1
NO_REFERENCE = "CHESS needs --chess-reference: external null pairs set its thresholds"
SPAWN = Path(__file__).with_name("chess_spawn.py")  # plain ``chess sim`` deadlocks in about 1 of 10 runs


def read_output(path):
    return pd.read_csv(path, sep="\t", usecols=["ID", "SN", "ssim"])


def thresholds(output, references):
    """SN and ssim limits: quantiles of every external null pair, then the median over pairs."""
    limits = []
    for name, reference in references.items():
        if reference[["ID", "SN", "ssim"]].reset_index(drop=True).equals(
                output[["ID", "SN", "ssim"]].reset_index(drop=True)):
            raise ToolFailure("error", 1, f"CHESS reference {name} is this comparison itself")
        finite = reference.dropna(subset=["SN", "ssim"])
        if finite.empty:
            raise ToolFailure("error", 1, f"CHESS reference {name} has no comparable window")
        limits.append((finite["SN"].quantile(SN_QUANTILE), finite["ssim"].quantile(SSIM_QUANTILE)))
    if not limits:
        raise ToolFailure("error", 1, NO_REFERENCE)
    return tuple(np.median(limits, axis=0))


def scored(output, windows, references):
    """Windows that pass the SN filter, scored by 1 - ssim."""
    if output.dropna(subset=["SN", "ssim"]).empty:
        raise ToolFailure("error", 1, "CHESS returned no comparable window")
    sn, ssim = thresholds(output, references)
    table = windows.merge(output, left_on="ID", right_on="ID", validate="one_to_one").dropna(subset=["SN", "ssim"])
    calls = table[table["SN"] >= sn]
    calls = calls.assign(score=1 - calls["ssim"], called_default=calls["ssim"] <= ssim, native_unit="window",
                         information_resolution=RESOLUTION)
    return table, calls, {"sn_min": float(sn), "ssim_max": float(ssim)}


def window_size(context):
    window = context.parameters.get("chess_window") or WINDOW_BP
    if window < MIN_WINDOW_BINS * RESOLUTION:
        raise ToolFailure("error", 1, f"CHESS needs windows of at least {MIN_WINDOW_BINS} bins")
    if window > max(context.chrom_sizes.values()):
        raise ToolFailure("error", 1, f"the {window} bp window is longer than every chromosome")
    return window


def preflight():
    """TMPDIR exists, can be written, and hictkpy loads. hictk fails late and obscurely when the folder is absent."""
    folder = Path(os.environ.get("TMPDIR") or tempfile.gettempdir())
    try:
        folder.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=folder) as probe:
            probe.write(b"1")
            probe.flush()
    except OSError as problem:
        raise ToolFailure("error", 1, f"TMPDIR {folder} cannot be written: {problem}") from problem
    tempfile.tempdir = None          # an earlier fallback to /tmp must not survive the repair
    try:
        import hictkpy  # noqa: F401
    except ImportError as problem:
        raise ToolFailure("error", 1, f"CHESS needs hictkpy: {problem}") from problem


def compare(context):
    """Run CHESS on the sliding windows of the pair; returns its table, the windows and their geometry."""
    preflight()
    window, step = window_size(context), context.parameters.get("chess_step") or STEP_BP
    sizes, pairs, output = (context.scratch / name for name in ("chrom.sizes", "pairs.bedpe", "chess.tsv"))
    sizes.write_text("".join(f"{chrom}\t{size}\n" for chrom, size in context.chrom_sizes.items()))
    context.run(["chess", "pairs", sizes, window, step, pairs, "--file-input"])
    context.run([sys.executable, SPAWN, "sim", f"{context.mcool['A']}@{RESOLUTION}",
                 f"{context.mcool['B']}@{RESOLUTION}", pairs, output, "-p", context.cpus])
    windows = pd.read_csv(pairs, sep="\t", header=None, usecols=[0, 1, 2, 6], names=["chrom", "start", "end", "ID"],
                          dtype={0: str})
    windows["point_bp"] = (windows["start"] + windows["end"]) // 2
    return read_output(output), windows, {"window_bp": window, "step_bp": step}


def run(context):
    paths = context.parameters.get("chess_reference") or []
    window_size(context)
    if not paths:  # known before the slow comparison starts
        raise ToolFailure("error", 1, NO_REFERENCE)
    own, windows, geometry = compare(context)
    table, calls, limits = scored(own, windows, {str(path): read_output(path) for path in paths})
    units = pd.DataFrame({"chrom": table["chrom"], "start": table["point_bp"]})
    parameters = {"resolution": RESOLUTION, **geometry, **limits,
                  "sn_quantile": SN_QUANTILE, "ssim_quantile": SSIM_QUANTILE,
                  "threshold_source": {str(path): hashlib.sha256(Path(path).read_bytes()).hexdigest() for path in paths},
                  "threshold_aggregation": "median over null pairs",
                  "windows": len(windows), "windows_compared": len(table)}
    keep = context.out_dir / f"{TOOL}.{context.comparison}.{context.split}.native.tsv"
    own.to_csv(keep, sep="\t", index=False, na_rep="NA")
    return base.Result(base.package_version("chess-hic"), {"unified_20kb": calls.drop(columns=["start", "end"])},
                       {"unified_20kb": units}, None, parameters)


def add_arguments(parser):
    parser.add_argument("--chess-window", type=int, default=WINDOW_BP)
    parser.add_argument("--chess-step", type=int, default=STEP_BP)
    parser.add_argument("--chess-reference", nargs="+",
                        help="native CHESS tables of external null pairs: same species, protocol, depth and windows")


def write_reference(context):
    """Native table of a null pair, without thresholds or calls."""
    name = f"{TOOL}.reference.{context.comparison}.{context.split}"
    context.log_path = context.out_dir / "logs" / f"{name}.log"
    context.log_path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="scratch.CHESS.", dir=context.out_dir) as scratch:
        context.scratch = Path(scratch)
        return schema.write_table(compare(context)[0], context.out_dir / f"{name}.tsv")


def main():
    parser = base.parser(__doc__)
    add_arguments(parser)
    parser.add_argument("--reference-only", action="store_true", help="write the reference table of a null pair")
    args = parser.parse_args()
    context = base.context_from(
        args, chess_window=args.chess_window, chess_step=args.chess_step, chess_reference=args.chess_reference)
    if args.reference_only:
        print(write_reference(context))
        return
    base.finish(context, sys.modules[__name__])


if __name__ == "__main__":
    main()
