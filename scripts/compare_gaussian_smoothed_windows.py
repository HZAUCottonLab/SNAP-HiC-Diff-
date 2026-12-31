#!/usr/bin/env python3
# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-02（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 比较两样本的平滑窗口矩阵，计算MSE、结构相似性、秩相关和归一化相关。

"""
Compute MSE, SSIM, Spearman correlation for Gaussian-smoothed window pairs.
Compares smoothed Hi-C matrices between two samples.

Usage:
    python scripts/compare_gaussian_smoothed_windows.py \
        --comparison H1398_rep1_vs_H1398_rep2 \
        --sample-a H1398_rep1 \
        --sample-b H1398_rep2 \
        --chroms HC04_A01 HC04_A02 \
        --covariates results/window_compare/H1398_rep1_vs_H1398_rep2/H1398_rep1_vs_H1398_rep2_covariates.tsv \
        --out results/window_compare/H1398_rep1_vs_H1398_rep2/H1398_rep1_vs_H1398_rep2_gaussian_metrics.tsv \
        --n-jobs 80 \
        --log logs/window_compare/H1398_rep1_vs_H1398_rep2/compare_gaussian.log
"""

import argparse
import h5py
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from joblib import Parallel, delayed

from masked_ssim import masked_ssim

METRIC_COLUMNS = ["MSE", "SSIM", "Spearman", "NCC", "joint_valid_fraction"]
DIAGONAL_SKIP = 1               # pixels with |i - j| <= 1 are never compared
MIN_JOINT_FRACTION = 0.30
MIN_JOINT_PIXELS = 100


def log(msg, log_file):
    print(msg)
    if log_file:
        with open(log_file, "a") as f:
            f.write(f"{msg}\n")


def load_window_matrix(h5_path: str, window_id: int):
    """Load a window matrix from gaussian.h5, or None if the window is absent."""
    with h5py.File(h5_path, 'r') as f:
        key = f"w{window_id:06d}"
        return f[key]['matrix'][:] if key in f else None


def compute_window_metrics(matrix_a: np.ndarray, matrix_b: np.ndarray) -> dict:
    """Compute MSE, SSIM, Spearman and NCC over one joint mask.

    The mask holds pixels that are finite in both matrices and off the diagonal
    band. SSIM uses the full symmetric matrices; the others use the upper
    triangle. All four are NaN when too few pixels are shared.
    """
    if matrix_a.shape != matrix_b.shape or matrix_a.ndim != 2:
        raise ValueError(f"window shape mismatch: {matrix_a.shape} and {matrix_b.shape}")
    metrics = dict.fromkeys(METRIC_COLUMNS, np.nan)
    n = matrix_a.shape[0]
    i, j = np.indices(matrix_a.shape)
    joint = np.isfinite(matrix_a) & np.isfinite(matrix_b) & (np.abs(i - j) > DIAGONAL_SKIP)
    upper = joint & (j > i)
    n_pixels = int(upper.sum())
    n_possible = (n - DIAGONAL_SKIP) * (n - DIAGONAL_SKIP - 1) // 2
    if n_possible > 0:
        metrics["joint_valid_fraction"] = n_pixels / n_possible
    if n_pixels < MIN_JOINT_PIXELS or metrics["joint_valid_fraction"] < MIN_JOINT_FRACTION:
        return metrics

    vals_a = matrix_a[upper].astype(np.float64)
    vals_b = matrix_b[upper].astype(np.float64)
    metrics["MSE"] = float(np.mean((vals_a - vals_b) ** 2))
    metrics["SSIM"] = masked_ssim(np.where(joint, matrix_a, np.nan),
                                  np.where(joint, matrix_b, np.nan))
    if np.ptp(vals_a) > 0 and np.ptp(vals_b) > 0:
        metrics["Spearman"] = float(spearmanr(vals_a, vals_b)[0])
        metrics["NCC"] = float(np.mean((vals_a - vals_a.mean()) * (vals_b - vals_b.mean()))
                               / (vals_a.std() * vals_b.std()))
    return metrics


def process_single_window(
    row: pd.Series,
    chroms: list,
    sample_a: str,
    sample_b: str,
    windows_dir: str,
    h5_a_files: list = None,
    h5_b_files: list = None,
) -> dict:
    """Process a single window and return metrics."""
    chrom = row["chrom"]
    window_id = row["window_id"]

    if h5_a_files and h5_b_files:
        # Use explicit file lists provided by Snakemake
        h5_a = next((f for f in h5_a_files if f"/{sample_a}__{chrom}_gaussian.h5" in f), None)
        h5_b = next((f for f in h5_b_files if f"/{sample_b}__{chrom}_gaussian.h5" in f), None)
        if not h5_a or not h5_b:
            raise FileNotFoundError(f"H5 files not found for {chrom}")
    else:
        h5_a = f"{windows_dir}/{sample_a}__{chrom}_gaussian.h5"
        h5_b = f"{windows_dir}/{sample_b}__{chrom}_gaussian.h5"

    matrix_a = load_window_matrix(h5_a, window_id)
    matrix_b = load_window_matrix(h5_b, window_id)
    # A window that one sample does not have is missing data. Anything else that
    # goes wrong here is a real error and must stop the run.
    if matrix_a is None or matrix_b is None:
        print(f"[WARN] {chrom} window {window_id} is absent from one sample", file=sys.stderr)
        metrics = dict.fromkeys(METRIC_COLUMNS, np.nan)
    else:
        try:
            metrics = compute_window_metrics(matrix_a, matrix_b)
        except ValueError as error:
            raise ValueError(f"{chrom} window {window_id}: {error}") from error
        if np.isnan(metrics["SSIM"]):
            print(f"[WARN] {chrom} window {window_id} has no SSIM: shape {matrix_a.shape}, "
                  f"joint_valid_fraction {metrics['joint_valid_fraction']:.3f}", file=sys.stderr)

    return {
        "chrom": chrom,
        "window_id": window_id,
        "window_start": row["window_start"],
        "window_end": row["window_end"],
        **metrics,
    }


def compare_gaussian_smoothed_windows(comparison, sample_a, sample_b, chroms, covariates_path,
                                     output, outdir, n_jobs, log_file,
                                     h5_a_files=None, h5_b_files=None):
    """Compute Gaussian-smoothed comparison metrics for window pairs."""
    log(f"[INFO] Comparing Gaussian-smoothed windows for {comparison}", log_file)
    log(f"[INFO] Sample A: {sample_a}, Sample B: {sample_b}", log_file)
    log(f"[INFO] Chroms: {chroms}", log_file)

    try:
        # Load covariates
        cov_df = pd.read_csv(covariates_path, sep="\t")
        log(f"[INFO] Loaded {len(cov_df)} windows from covariates", log_file)

        # Filter to relevant chroms
        cov_df = cov_df[cov_df["chrom"].isin(chroms)]
        log(f"[INFO] Filtered to {len(cov_df)} windows for specified chroms", log_file)

        # Process windows in parallel
        # outdir = results/window_compare/{comparison}/...; .h5 lives in results/windows
        windows_dir = f"{outdir}/../windows"

        log(f"[INFO] Processing windows with {n_jobs} jobs...", log_file)

        results = Parallel(n_jobs=n_jobs, verbose=10)(
            delayed(process_single_window)(
                row=row,
                chroms=chroms,
                sample_a=sample_a,
                sample_b=sample_b,
                windows_dir=windows_dir,
                h5_a_files=h5_a_files,
                h5_b_files=h5_b_files,
            )
            for _, row in cov_df.iterrows()
        )

        result_df = pd.DataFrame(results)

        # Sort by chrom and window_id
        result_df = result_df.sort_values(["chrom", "window_id"]).reset_index(drop=True)

        Path(output).parent.mkdir(parents=True, exist_ok=True)
        result_df.to_csv(output, sep="\t", index=False)

        log(f"[INFO] Saved Gaussian metrics to {output}", log_file)
        log(f"[INFO] Total pairs: {len(result_df)}", log_file)

        # Summary statistics
        valid = result_df.dropna(subset=["SSIM", "Spearman"])
        if len(valid) > 0:
            log(f"[INFO] Summary (valid windows: {len(valid)}/{len(result_df)}):", log_file)
            log(f"  MSE:     mean={valid['MSE'].mean():.4f}, std={valid['MSE'].std():.4f}", log_file)
            log(f"  SSIM:    mean={valid['SSIM'].mean():.4f}, std={valid['SSIM'].std():.4f}", log_file)
            log(f"  Spearman: mean={valid['Spearman'].mean():.4f}, std={valid['Spearman'].std():.4f}", log_file)
            log(f"  NCC:     mean={valid['NCC'].mean():.4f}, std={valid['NCC'].std():.4f}", log_file)

        return True

    except Exception as e:
        log(f"[ERROR] Failed to compare windows: {e}", log_file)
        import traceback
        traceback.print_exc()
        return False


def main():
    parser = argparse.ArgumentParser(description="Compare Gaussian-smoothed windows.")
    parser.add_argument("--comparison", required=True, help="Comparison name")
    parser.add_argument("--sample-a", required=True, help="Sample A name")
    parser.add_argument("--sample-b", required=True, help="Sample B name")
    parser.add_argument("--chroms", nargs="+", required=True, help="Chromosome names")
    parser.add_argument("--covariates", required=True, help="Covariates TSV file")
    parser.add_argument("--h5-a-files", nargs="+", default=None,
                        help="Explicit list of H5 files for sample A (from Snakemake input)")
    parser.add_argument("--h5-b-files", nargs="+", default=None,
                        help="Explicit list of H5 files for sample B (from Snakemake input)")
    parser.add_argument("--out", required=True, help="Output TSV file")
    parser.add_argument("--n-jobs", type=int, default=80, help="Number of parallel jobs")
    parser.add_argument("--log", required=True, help="Log file path")
    args = parser.parse_args()

    outdir = os.path.dirname(os.path.dirname(args.out))

    Path(args.log).parent.mkdir(parents=True, exist_ok=True)

    success = compare_gaussian_smoothed_windows(
        comparison=args.comparison,
        sample_a=args.sample_a,
        sample_b=args.sample_b,
        chroms=args.chroms,
        covariates_path=args.covariates,
        output=args.out,
        outdir=outdir,
        n_jobs=args.n_jobs,
        log_file=args.log,
        h5_a_files=args.h5_a_files,
        h5_b_files=args.h5_b_files
    )

    sys.exit(0 if success else 1)


if __name__ == "__main__":
    main()
