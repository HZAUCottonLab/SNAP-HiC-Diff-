#!/usr/bin/env python3
# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-02（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 从平衡矩阵提取对应窗口，计算Tracy-Widom统计量及谱差异概率。

"""
Compute Tracy-Widom test statistics for ICE window pairs.
Fetches ICE-balanced contact matrices from .cool files, computes
D = ln(mat_A) - ln(mat_B), then applies the Tracy-Widom test. Swapping the two
samples only flips the sign of D and leaves the statistic unchanged.

Usage:
    python scripts/compare_iced_windows_tw.py \
        --comparison H1398_rep1_vs_H1398_rep2 \
        --sample-a H1398_rep1 \
        --sample-b H1398_rep2 \
        --chroms HC04_A01 HC04_A02 \
        --covariates results/window_compare/H1398_rep1_vs_H1398_rep2/H1398_rep1_vs_H1398_rep2_covariates.tsv \
        --out results/window_compare/H1398_rep1_vs_H1398_rep2/H1398_rep1_vs_H1398_rep2_tw.tsv \
        --outdir results/window_compare/H1398_rep1_vs_H1398_rep2 \
        --resolution 4000 \
        --min-nbin 10 \
        --filter-threshold 0.5 \
        --n-jobs 80 \
        --log logs/window_compare/H1398_rep1_vs_H1398_rep2/compare_tw.log
"""

import argparse
import os
import sys
from pathlib import Path

import cooler
import numpy as np
import pandas as pd
from TracyWidom import TracyWidom
from joblib import Parallel, delayed

# Initialize Tracy-Widom distribution (beta=1 for real symmetric matrices)
TW_DIST = TracyWidom(beta=1)


def log(msg, log_file):
    print(msg)
    if log_file:
        with open(log_file, "a") as f:
            f.write(f"{msg}\n")


def log_difference(mat_a, mat_b):
    """ln(A) - ln(B) where both are finite and positive, NaN elsewhere.

    No pseudocount: it would add a bias that depends on sequencing depth.
    """
    valid = np.isfinite(mat_a) & np.isfinite(mat_b) & (mat_a > 0) & (mat_b > 0)
    diff = np.full(mat_a.shape, np.nan)
    diff[valid] = np.log(mat_a[valid]) - np.log(mat_b[valid])
    return diff


def standardize_diagonals(diff):
    """Scale each off-diagonal k >= 1 to mean 0, SD 1 over its finite entries.

    Missing entries, the main diagonal, and diagonals with fewer than two
    values or no spread are 0. The spread is compared with rounding error
    because A = c * B leaves a constant diagonal whose SD is not exactly 0.
    """
    n = diff.shape[0]
    result = np.zeros((n, n))
    for k in range(1, n):
        row = np.arange(n - k)
        values = diff[row, row + k]
        valid = np.isfinite(values)
        if valid.sum() < 2:
            continue
        mean = values[valid].mean()
        sd = values[valid].std(ddof=1)
        if sd <= 1e-12 * max(1.0, abs(mean)):
            continue
        scaled = np.where(valid, (values - mean) / sd, 0.0)
        result[row, row + k] = result[row + k, row] = scaled
    return result


def tracy_widom_difference(mat_a, mat_b, min_nbin, na_fraction):
    """Return (T, p, status) for the difference of two symmetric matrices.

    T = n^(2/3) * (max|eigenvalue| - 2) of the standardised difference divided
    by sqrt(n). The absolute value covers both spectral edges, which are
    asymptotically independent, hence p = 1 - F1(T)^2. The p-value is nominal
    only: Hi-C pixels are correlated. T and p are NaN on every failure.
    """
    diff = log_difference(mat_a, mat_b)
    keep = np.mean(np.isnan(diff), axis=1) <= na_fraction
    n = int(keep.sum())
    if n < min_nbin:
        return np.nan, np.nan, "INSUFFICIENT_VALID"
    normed = standardize_diagonals(diff[np.ix_(keep, keep)])
    try:
        eigenvalues = np.linalg.eigvalsh(normed / np.sqrt(n))
    except np.linalg.LinAlgError:
        return np.nan, np.nan, "EIGENVALUE_ERROR"
    tw_stat = float(n ** (2.0 / 3.0) * (np.abs(eigenvalues).max() - 2.0))
    return tw_stat, float(np.clip(1.0 - TW_DIST.cdf(tw_stat) ** 2, 0.0, 1.0)), "OK"


def fetch_ice_matrix(sample, chrom, win_start, win_end, resolution, outdir):
    """
    Fetch the ICE-balanced matrix of exactly the bins that make up a window.
    Returns symmetric matrix with NaN for masked/gap bins.

    A window ends on the bin grid or at the chromosome end, so rounding the end
    up adds only the partial last bin, which the window QC counts as well.
    """
    cool_path = f"{outdir}/balanced/{sample}/{sample}__{chrom}_iced.cool"

    clr = cooler.Cooler(cool_path)
    lo, hi = clr.extent(chrom)
    if win_start % resolution:
        raise ValueError(f"window start {win_start} is off the {resolution} bp bin grid")
    s = win_start // resolution
    e = min(-(-win_end // resolution), hi - lo)
    mat = clr.matrix(balance=True, sparse=False)[lo + s:lo + e, lo + s:lo + e]

    mat = np.asarray(mat, dtype=np.float64)
    mat = (mat + mat.T) / 2.0
    return mat


def process_single_window(row, chrom, sample_a, sample_b, resolution, outdir, min_nbin, na_fraction, log_file):
    """Process a single window: fetch ICE matrices, take the log difference, run TW."""
    window_id = row["window_id"]
    win_start = int(row["window_start"])
    win_end = int(row["window_end"])

    mat_a = fetch_ice_matrix(sample_a, chrom, win_start, win_end, resolution, outdir)
    mat_b = fetch_ice_matrix(sample_b, chrom, win_start, win_end, resolution, outdir)

    if mat_a.shape != mat_b.shape:
        raise ValueError(
            f"{chrom}:{win_start}-{win_end} matrices differ in shape: {mat_a.shape} and {mat_b.shape}")

    n = mat_a.shape[0]
    if n < min_nbin:
        return {
            "chrom": chrom,
            "window_id": window_id,
            "window_start": win_start,
            "window_end": win_end,
            "tw_statistic": np.nan,
            "tw_pvalue": np.nan,
            "n_bins": n,
            "status": "TOO_SMALL",
        }

    tw_stat, p_value, status = tracy_widom_difference(mat_a, mat_b, min_nbin, na_fraction)

    return {
        "chrom": chrom,
        "window_id": window_id,
        "window_start": win_start,
        "window_end": win_end,
        "tw_statistic": tw_stat,
        "tw_pvalue": p_value,
        "n_bins": n,
        "status": status,
    }


def compare_iced_windows_tw(
    comparison, sample_a, sample_b, chroms, covariates_path,
    output, outdir, resolution, min_nbin, na_fraction, n_jobs, log_file
):
    """Compute Tracy-Widom test for ICE window pairs."""
    log(f"[INFO] Computing Tracy-Widom for {comparison}", log_file)
    log(f"[INFO] Sample A: {sample_a}, Sample B: {sample_b}", log_file)
    log(f"[INFO] Resolution: {resolution} bp", log_file)
    log(f"[INFO] min_nbin: {min_nbin}, na_fraction: {na_fraction}", log_file)

    try:
        cov_df = pd.read_csv(covariates_path, sep="\t")
        cov_df = cov_df[cov_df["chrom"].isin(chroms)]
        log(f"[INFO] Loaded {len(cov_df)} windows from covariates", log_file)

        log(f"[INFO] Processing {len(cov_df)} windows with {n_jobs} jobs...", log_file)

        results = Parallel(n_jobs=n_jobs, backend="loky", verbose=10)(
            delayed(process_single_window)(
                row=row,
                chrom=row["chrom"],
                sample_a=sample_a,
                sample_b=sample_b,
                resolution=resolution,
                outdir=outdir,
                min_nbin=min_nbin,
                na_fraction=na_fraction,
                log_file=log_file,
            )
            for _, row in cov_df.iterrows()
        )

        result_df = pd.DataFrame(results)
        result_df = result_df.sort_values(["chrom", "window_id"]).reset_index(drop=True)

        Path(output).parent.mkdir(parents=True, exist_ok=True)
        result_df.to_csv(output, sep="\t", index=False)

        log(f"[INFO] Saved TW results to {output}", log_file)
        log(f"[INFO] Total windows: {len(result_df)}", log_file)

        valid_results = result_df.dropna(subset=["tw_statistic"])
        log(f"[INFO] Valid TW results: {len(valid_results)}/{len(result_df)}", log_file)
        missing = len(result_df) - len(valid_results)
        log(f"[INFO] Missing TW results (kept as NaN rows): {missing}/{len(result_df)}", log_file)

        if len(valid_results) > 0:
            sig_count = (valid_results["tw_pvalue"] < 0.05).sum()
            log(f"[INFO] Significant (p < 0.05): {sig_count}", log_file)

        return True

    except Exception as e:
        log(f"[ERROR] Failed to compute TW statistics: {e}", log_file)
        import traceback
        traceback.print_exc()
        return False


def main():
    parser = argparse.ArgumentParser(
        description="Compute Tracy-Widom statistics for ICE window pairs."
    )
    parser.add_argument("--comparison", required=True, help="Comparison name")
    parser.add_argument("--sample-a", required=True, help="Sample A name")
    parser.add_argument("--sample-b", required=True, help="Sample B name")
    parser.add_argument("--chroms", nargs="+", required=True, help="Chromosome names")
    parser.add_argument("--covariates", required=True, help="Covariates TSV file")
    parser.add_argument("--out", required=True, help="Output TSV file")
    parser.add_argument("--outdir", required=True, help="Output directory")
    parser.add_argument("--resolution", type=int, required=True, help="Hi-C resolution (bp)")
    parser.add_argument("--min-nbin", type=int, default=10, help="Minimum valid bins for TW test")
    parser.add_argument("--filter-threshold", type=float, default=0.5, help="Max NaN fraction per row")
    parser.add_argument("--n-jobs", type=int, default=80, help="Number of parallel jobs")
    parser.add_argument("--log", required=True, help="Log file path")
    args = parser.parse_args()

    Path(args.log).parent.mkdir(parents=True, exist_ok=True)

    success = compare_iced_windows_tw(
        comparison=args.comparison,
        sample_a=args.sample_a,
        sample_b=args.sample_b,
        chroms=args.chroms,
        covariates_path=args.covariates,
        output=args.out,
        outdir=args.outdir,
        resolution=args.resolution,
        min_nbin=args.min_nbin,
        na_fraction=args.filter_threshold,
        n_jobs=args.n_jobs,
        log_file=args.log,
    )

    sys.exit(0 if success else 1)


if __name__ == "__main__":
    main()
