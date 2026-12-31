#!/usr/bin/env python3
# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-04（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 将绝缘分数和候选区间传入Meltron R命令，执行指定比较方向。

"""
Python wrapper for the vendored Meltron R CLI (scripts/vendor/meltron).

Meltron.R calculates melting scores for supplied genomic intervals by comparing
insulation scores between two samples.

Usage:
    python scripts/run_meltron.py \
        --comparison Mutant1_vs_Mutant2 \
        --is-a results/IS/Mutant1/Mutant1_IS.tsv \
        --is-b results/IS/Mutant2/Mutant2_IS.tsv \
        --genomic-intervals results/meltron/Mutant1_vs_Mutant2/Mutant1_vs_Mutant2_intervals.tsv \
        --outfile results/meltron/Mutant1_vs_Mutant2/Mutant1_vs_Mutant2_decondensation.tsv \
        --comparison-direction decondensation \
        --cutoff-na 0.5 \
        --screen-json results/meltron/Mutant1_vs_Mutant2/Mutant1_vs_Mutant2_screen.json \
        --log-file results/logs/meltron/Mutant1_vs_Mutant2.log
"""

import argparse
import json
from pathlib import Path
import subprocess


MELTRON_R = Path(__file__).resolve().parent / "vendor" / "meltron" / "Meltron.R"


def run():
    parser = argparse.ArgumentParser(
        description="Run Meltron R CLI for insulation score comparison."
    )
    parser.add_argument(
        "--is-a", required=True,
        help="Path to reference sample IS table (4-col TSV: chrom, viewpoint, IS_distance, IS)"
    )
    parser.add_argument(
        "--is-b", required=True,
        help="Path to input sample IS table (4-col TSV: chrom, viewpoint, IS_distance, IS)"
    )
    parser.add_argument(
        "--genomic-intervals", required=True,
        help="Path to genomic intervals (4-col TSV: chrom, start, end, ID)"
    )
    parser.add_argument(
        "--outfile", required=True,
        help="Path to output TSV"
    )
    parser.add_argument(
        "--comparison-direction", required=True,
        choices=["decondensation", "condensation"],
        help="'decondensation' for melting events, 'condensation' for chromatin compaction"
    )
    parser.add_argument(
        "--cutoff-na", type=float, default=0.5,
        help="Max fraction of missing IS values per interval (0-0.99, default: 0.5)"
    )
    parser.add_argument(
        "--cores", type=int, default=None,
        help="Number of CPU cores for data.table (default: all available)"
    )
    tests = parser.add_mutually_exclusive_group(required=True)
    tests.add_argument(
        "--n-tests", type=int,
        help="Fixed number of tests for the Bonferroni term of the score"
    )
    tests.add_argument(
        "--screen-json",
        help="Screen summary of prepare_meltron_intervals.py; its n_tests value is used"
    )
    parser.add_argument(
        "--log-file",
        help="Log file path"
    )
    args = parser.parse_args()

    n_tests = args.n_tests
    if n_tests is None:
        with open(args.screen_json) as handle:
            n_tests = int(json.load(handle)["n_tests"])

    cmd = [
        "Rscript",
        str(MELTRON_R),
    ]
    if args.cores is not None:
        cmd.extend(["--cores", str(args.cores)])
    cmd.extend([
        "--referenceIS", args.is_a,
        "--inputIS", args.is_b,
        "--genomicIntervals", args.genomic_intervals,
        "--outfile", args.outfile,
        "--comparison", args.comparison_direction,
        "--cutoff_NA", str(args.cutoff_na),
        "--n-tests", str(n_tests),
    ])

    print(f"[run_meltron] CMD: {' '.join(cmd)}")
    if args.log_file:
        with open(args.log_file, "a") as f:
            f.write(f"[run_meltron] Running {args.comparison_direction}\n")
            f.write(f"[run_meltron] CMD: {' '.join(cmd)}\n")

    subprocess.run(cmd, check=True, capture_output=False, text=True)
    print(f"[run_meltron] Done: {args.outfile}")


if __name__ == "__main__":
    run()
