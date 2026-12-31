#!/usr/bin/env python3
# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-04（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 对每种尺度的经验概率逐指标进行BH预筛选，生成区域表及窗口身份映射。
# 使用说明: BH校正发生在各窗口尺度的单项指标内；此处仅负责进入Meltron的预筛选。

"""
Prepare Meltron genomic intervals from KNN enriched windows.

Steps:
1. Read knn_enriched.tsv
2. Screen: keep windows with >= min_metrics raw p-values < pvalue_threshold
   (scripts/knn_screen.py; both settings come from candidate_screen in the config)
3. Compute window-level BH values of each metric as description only
4. Output strict 4-col Meltron interval format
5. Output separate interval_map.tsv for downstream join, with the screen count
   n_significant and the *_window_BH_descriptive columns
6. Output *_screen.json with the screen and its window counts; n_tests, the number
   of windows with a finite p-value, is the fixed number of tests for Meltron

Usage:
    python scripts/prepare_meltron_intervals.py \
        --enriched results/knn_empirical_pvalue/Mutant1_vs_Mutant2/Mutant1_vs_Mutant2_knn_enriched.tsv \
        --out results/meltron/Mutant1_vs_Mutant2/Mutant1_vs_Mutant2_intervals.tsv \
        --pvalue-threshold 0.05 \
        --min-metrics 1 \
        --log-file results/logs/meltron/Mutant1_vs_Mutant2.log
"""

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

from knn_screen import (
    PVALUE_SUFFIX,
    CandidateScreen,
    check_pvalues,
    count_passing_metrics,
    count_tested_windows,
    pvalue_columns,
    screen_mask,
)


SCALE_COLUMNS = [
    "resolution_bp",
    "window_bins",
    "window_size_bp",
    "step_bins",
    "step_size_bp",
]


def log(msg, log_file):
    print(msg)
    if log_file:
        with open(log_file, "a") as f:
            f.write(f"{msg}\n")


def benjamini_hochberg(p_values):
    """
    Benjamini-Hochberg adjusted p-values of the finite entries.

    Missing p-values stay missing and do not count as tests.
    """
    p = check_pvalues(p_values)
    finite = np.flatnonzero(np.isfinite(p))
    order = finite[np.argsort(p[finite], kind="stable")]
    m = len(order)
    q = p[order] * m / np.arange(1, m + 1)
    # Cumulative minimum from the largest p-value backward
    adjusted = np.full(len(p), np.nan)
    adjusted[order] = np.minimum(np.minimum.accumulate(q[::-1])[::-1], 1.0)
    return adjusted


def run():
    parser = argparse.ArgumentParser(
        description="Prepare Meltron genomic intervals from KNN enriched windows."
    )
    parser.add_argument(
        "--enriched", required=True,
        help="Path to knn_enriched.tsv"
    )
    parser.add_argument(
        "--out", required=True,
        help="Path to output Meltron intervals TSV (4 cols: chrom, start, end, ID)"
    )
    parser.add_argument(
        "--pvalue-threshold", type=float, required=True,
        help="A metric passes when its raw empirical p-value is strictly below this"
    )
    parser.add_argument(
        "--min-metrics", type=int, required=True,
        help="Minimum number of passing metrics for a window to enter Meltron"
    )
    parser.add_argument(
        "--log-file",
        help="Log file path"
    )
    args = parser.parse_args()
    screen = CandidateScreen(args.pvalue_threshold, args.min_metrics)

    log(f"[prepare_meltron_intervals] Input: {args.enriched}", args.log_file)

    if not os.path.exists(args.enriched):
        log(f"[ERROR] Input file not found: {args.enriched}", args.log_file)
        sys.exit(1)

    df = pd.read_csv(args.enriched, sep="\t")
    log(f"[INFO] knn_enriched rows: {len(df)}", args.log_file)

    canonical_coordinates = {"start", "end"}
    window_coordinates = {"window_start", "window_end"}
    has_canonical_coordinates = canonical_coordinates.issubset(df.columns)
    has_window_coordinates = window_coordinates.issubset(df.columns)
    if not (has_canonical_coordinates or has_window_coordinates):
        parser.error(
            "input coordinate schema requires either start/end or window_start/window_end"
        )
    if has_canonical_coordinates:
        if not has_window_coordinates:
            df["window_start"] = df["start"]
            df["window_end"] = df["end"]
    else:
        df["start"] = df["window_start"]
        df["end"] = df["window_end"]

    missing_scale = sorted(set(SCALE_COLUMNS).difference(df.columns))
    if missing_scale:
        parser.error(f"input missing scale columns: {', '.join(missing_scale)}")

    pval_cols = pvalue_columns(df)
    log(f"[INFO] P-value columns: {pval_cols}", args.log_file)

    # Window-level BH describes the scale; the screen below does not use it
    descriptive_cols = []
    for col in pval_cols:
        q_col = col.replace(PVALUE_SUFFIX, "_window_BH_descriptive")
        df[q_col] = benjamini_hochberg(df[col])
        descriptive_cols.append(q_col)

    df["n_significant"] = count_passing_metrics(df, screen.pvalue_threshold)
    df_filtered = df[screen_mask(df, screen.pvalue_threshold, screen.min_metrics)].copy()
    n_after = len(df_filtered)
    summary = {
        "pvalue_threshold": screen.pvalue_threshold,
        "min_metrics": screen.min_metrics,
        "n_windows": len(df),
        "n_tests": count_tested_windows(df),
        "n_screened": n_after,
    }
    log(f"[INFO] Screen: {summary}", args.log_file)

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out.replace("_intervals.tsv", "_screen.json"), "w") as handle:
        json.dump(summary, handle, indent=2, sort_keys=True)
        handle.write("\n")

    if n_after == 0:
        log("[WARN] No windows pass the screen — outputting empty intervals file", args.log_file)
        os.makedirs(os.path.dirname(args.out), exist_ok=True)
        interval_cols = ["chrom", "start", "end", "ID"]
        pd.DataFrame(columns=interval_cols).to_csv(args.out, sep="\t", index=False)
        map_out = args.out.replace("_intervals.tsv", "_interval_map.tsv")
        empty_map_columns = [
            *SCALE_COLUMNS,
            "chrom", "interval_start", "interval_end",
            "window_start", "window_end", "window_id", "ID", "n_significant",
            *descriptive_cols,
        ]
        pd.DataFrame(columns=empty_map_columns).to_csv(
            map_out, sep="\t", index=False
        )
        sys.exit(0)

    df_filtered["ID"] = (
        "r" + df_filtered["resolution_bp"].astype(str)
        + "_w" + df_filtered["window_bins"].astype(str)
        + "_" + df_filtered["chrom"].astype(str)
        + "_" + df_filtered["window_id"].astype(str)
    )

    # Prepare interval_map: for joining meltron scores back to original windows
    interval_map_columns = [
        *SCALE_COLUMNS,
        "chrom", "start", "end", "window_start", "window_end",
        "window_id", "ID", "n_significant", *descriptive_cols,
    ]
    interval_map = df_filtered[interval_map_columns].rename(
        columns={"start": "interval_start", "end": "interval_end"}
    )

    # Prepare strict 4-col Meltron interval output
    intervals_out = df_filtered[["chrom", "start", "end", "ID"]].copy()

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    intervals_out.to_csv(args.out, sep="\t", index=False)
    log(f"[INFO] Intervals written: {args.out} ({len(intervals_out)} rows)", args.log_file)

    # Write interval_map alongside
    map_out = args.out.replace("_intervals.tsv", "_interval_map.tsv")
    interval_map.to_csv(map_out, sep="\t", index=False)
    log(f"[INFO] Interval map written: {map_out}", args.log_file)


if __name__ == "__main__":
    run()
