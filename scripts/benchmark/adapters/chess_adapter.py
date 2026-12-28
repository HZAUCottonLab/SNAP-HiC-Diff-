#!/usr/bin/env python3
"""CHESS (chess-hic) sliding-window similarity.

A call is a window, placed at its centre; it has no boundary direction and never enters the
boundary ranking. score = 1 - ssim. The CHESS documentation gives no fixed cut-off: it advises
quantiles of a reference comparison (SN 90th, SSIM 10th percentile). ``reference`` takes the
output of a null comparison; without it the quantiles of the run itself are used and recorded
as such, which always calls some windows. z_ssim is normalised within a run and is not used.
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import pandas as pd

from benchmark.adapters import base
from benchmark.runner import ToolFailure

TOOL = "CHESS"
TRACKS = ("unified_20kb",)
RESOLUTION = 20000
WINDOW_BP, STEP_BP = 3_000_000, 100_000
MIN_WINDOW_BINS = 20  # smaller matrices are skipped by the tool
SN_QUANTILE, SSIM_QUANTILE = 0.9, 0.1
SPAWN = Path(__file__).with_name("chess_spawn.py")  # plain ``chess sim`` deadlocks in about 1 of 10 runs


def read_output(path):
    return pd.read_csv(path, sep="\t", usecols=["ID", "SN", "ssim"])


def scored(output, windows, reference):
    """Windows that pass the SN filter, scored by 1 - ssim."""
    finite = reference.dropna(subset=["SN", "ssim"])
    if finite.empty:
        raise ToolFailure("error", 1, "CHESS returned no comparable window")
    sn, ssim = finite["SN"].quantile(SN_QUANTILE), finite["ssim"].quantile(SSIM_QUANTILE)
    table = windows.merge(output, left_on="ID", right_on="ID", validate="one_to_one").dropna(subset=["SN", "ssim"])
    calls = table[table["SN"] >= sn]
    calls = calls.assign(score=1 - calls["ssim"], called_default=calls["ssim"] <= ssim, native_unit="window",
                         information_resolution=RESOLUTION)
    return table, calls, {"sn_min": float(sn), "ssim_max": float(ssim)}


def run(context):
    window = context.parameters.get("chess_window") or WINDOW_BP
    step = context.parameters.get("chess_step") or STEP_BP
    reference = context.parameters.get("chess_reference")
    if window < MIN_WINDOW_BINS * RESOLUTION:
        raise ToolFailure("error", 1, f"CHESS needs windows of at least {MIN_WINDOW_BINS} bins")
    if window > max(context.chrom_sizes.values()):
        raise ToolFailure("error", 1, f"the {window} bp window is longer than every chromosome")
    sizes, pairs, output = (context.scratch / name for name in ("chrom.sizes", "pairs.bedpe", "chess.tsv"))
    sizes.write_text("".join(f"{chrom}\t{size}\n" for chrom, size in context.chrom_sizes.items()))
    context.run(["chess", "pairs", sizes, window, step, pairs, "--file-input"])
    context.run([sys.executable, SPAWN, "sim", f"{context.mcool['A']}@{RESOLUTION}",
                 f"{context.mcool['B']}@{RESOLUTION}", pairs, output, "-p", context.cpus])
    windows = pd.read_csv(pairs, sep="\t", header=None, usecols=[0, 1, 2, 6], names=["chrom", "start", "end", "ID"],
                          dtype={0: str})
    windows["point_bp"] = (windows["start"] + windows["end"]) // 2
    own = read_output(output)
    table, calls, limits = scored(own, windows, read_output(reference) if reference else own)
    units = pd.DataFrame({"chrom": table["chrom"], "start": table["point_bp"]})
    parameters = {"resolution": RESOLUTION, "window_bp": window, "step_bp": step, **limits,
                  "sn_quantile": SN_QUANTILE, "ssim_quantile": SSIM_QUANTILE,
                  "threshold_source": str(reference) if reference else "quantiles of this run",
                  "windows": len(windows), "windows_compared": len(table)}
    keep = context.out_dir / f"{TOOL}.{context.comparison}.{context.split}.native.tsv"
    own.to_csv(keep, sep="\t", index=False, na_rep="NA")  # the reference of later comparisons
    return base.Result(base.package_version("chess-hic"), {"unified_20kb": calls.drop(columns=["start", "end"])},
                       {"unified_20kb": units}, None, parameters)


def add_arguments(parser):
    parser.add_argument("--chess-window", type=int, default=WINDOW_BP)
    parser.add_argument("--chess-step", type=int, default=STEP_BP)
    parser.add_argument("--chess-reference", help="native CHESS output of a null comparison")


def main():
    parser = base.parser(__doc__)
    add_arguments(parser)
    args = parser.parse_args()
    base.finish(base.context_from(
        args, chess_window=args.chess_window, chess_step=args.chess_step, chess_reference=args.chess_reference),
        sys.modules[__name__])


if __name__ == "__main__":
    main()
