#!/usr/bin/env python3
# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-02（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 提取ln(O/E)窗口，处理短缺口和长缺口掩码，进行稳健标准化和平滑并保存HDF5。
# 使用说明: 短缺口可插补，长缺口保留NaN；平滑结束后恢复原缺失位置。

"""
Sliding window processing for Hi-C matrices: gap fill, z-score, and Gaussian smoothing.
Reads from ln(O/E) matrix and pre-computed gap.tsv, produces per-window HDF5 files.

Usage:
    python sliding_window.py \
        --gap-tsv-files results/windows/{sample}/{sample}__{chrom}_gaps.tsv \
        --ln-oe-files results/oe/{sample}__{chrom}_oe.npz \
        --outdir results/windows/{sample} \
        --chrom {chrom} \
        --sample {sample} \
        --resolution 4000 \
        --window-size 300000 \
        --step-size 32000 \
        --sigma 1.0 \
        --log results/logs/windows/{sample}__{chrom}.log
"""

import argparse
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from joblib import Parallel, delayed
from scipy.ndimage import distance_transform_edt, gaussian_filter


def log(msg, log_file):
    print(msg)
    if log_file:
        with open(log_file, "a") as f:
            f.write(f"{msg}\n")


DIAGONAL_SKIP = 1       # pixels with |i - j| <= DIAGONAL_SKIP carry no usable signal
MIN_MAD = 1e-6
MIN_SMOOTHING_SUPPORT = 0.5


# ── Stage 1: presence ──────────────────────────────────────────────────────────

def densify_ln_oe(sparse_oe, dtype=np.float32):
    """Dense ln(O/E) in which every pixel that is not stored is NaN.

    The O/E writer stores only pixels with O/E > 0, so an absent pixel has no
    observation. A stored 0.0 means "exactly as expected" and stays 0.0.
    """
    coo = sparse_oe.tocoo()
    coo.sum_duplicates()
    dense = np.full(coo.shape, np.nan, dtype=dtype)
    dense[coo.row, coo.col] = coo.data
    return dense


def check_symmetric_oe(sparse_oe, atol=1e-6):
    """Raise unless both triangles store the same pixels and values.

    The comparison stays sparse because a whole chromosome is passed in.
    """
    lower, upper = sparse_oe.tocsr(copy=True), sparse_oe.T.tocsr()
    for matrix in (lower, upper):
        matrix.sum_duplicates()
    if (lower.shape != upper.shape
            or not np.array_equal(lower.indptr, upper.indptr)
            or not np.array_equal(lower.indices, upper.indices)
            or not np.allclose(lower.data, upper.data, rtol=0, atol=atol, equal_nan=True)):
        raise ValueError("ln(O/E) matrix is not symmetric")


# ── Stage 2: gap fill ──────────────────────────────────────────────────────────

def classify_gap_bins(gap_bin_mask, *, max_fill_bins=2):
    mask = np.asarray(gap_bin_mask, dtype=bool)
    if mask.ndim != 1 or isinstance(max_fill_bins, bool) or not isinstance(max_fill_bins, int) or max_fill_bins < 0:
        raise ValueError("invalid gap mask or max_fill_bins")
    short = np.zeros(mask.size, dtype=bool)
    hard = np.zeros(mask.size, dtype=bool)
    edges = np.diff(np.r_[False, mask, False].astype(np.int8))
    for start, end in zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)):
        (short if end - start <= max_fill_bins else hard)[start:end] = True
    return short, hard


def _build_2d_gap_masks(gap_bin_mask, n):
    if len(gap_bin_mask) != n:
        raise ValueError("gap mask length mismatch")
    short, hard = classify_gap_bins(gap_bin_mask)
    return short[:, None] | short[None, :], hard[:, None] | hard[None, :]


def _tie_offsets(aligned, squared):
    """Row-major (dy, dx) of every source position at one weighted distance."""
    reach = int(np.sqrt(squared)) + 1
    span = np.arange(-reach, reach + 1)
    dy, dx = np.meshgrid(span, span, indexing="ij")
    keep = (dy * dy + dx * dx == squared) & (((dy == 0) | (dx == 0)) == aligned)
    return list(zip(dy[keep].tolist(), dx[keep].tolist()))


def _nearest_source_indices(source_mask, target_mask):
    """Nearest source of each target; score = Euclidean distance - 0.5 if aligned.

    "Aligned" means on the target's own row or column. An ordinary EDT covers
    the unaligned sources, and directional scans cover the aligned ones, so
    work and memory stay O(matrix cells) rather than O(targets * sources).
    Equal scores resolve to the first source in row-major order, which is also
    what the reference search returns. An aligned score is a half integer and
    an unaligned squared distance is an integer, so the two never tie.
    """
    indices = distance_transform_edt(~source_mask, return_distances=False, return_indices=True)
    y, x = np.where(target_mask)
    best_y, best_x = indices[0][target_mask], indices[1][target_mask]
    best_score = (np.hypot(y - best_y, x - best_x)
                  - 0.5 * ((y == best_y) | (x == best_x)))
    for axis in (0, 1):
        size = source_mask.shape[axis]
        coordinate = np.arange(size).reshape((-1, 1) if axis == 0 else (1, -1))
        before = np.maximum.accumulate(np.where(source_mask, coordinate, -size), axis=axis)
        after = np.flip(np.minimum.accumulate(
            np.flip(np.where(source_mask, coordinate, 2 * size), axis=axis), axis=axis), axis=axis)
        target_coordinate = y if axis == 0 else x
        for candidates in (before, after):
            candidate = candidates[target_mask]
            score = np.abs(target_coordinate - candidate) - 0.5
            better = (candidate >= 0) & (candidate < size) & (score < best_score)
            best_y[better] = candidate[better] if axis == 0 else y[better]
            best_x[better] = x[better] if axis == 0 else candidate[better]
            best_score[better] = score[better]

    dy, dx = best_y - y, best_x - x
    aligned = (dy == 0) | (dx == 0)
    squared = dy * dy + dx * dx
    height, width = source_mask.shape
    for flag, value in sorted(set(zip(aligned.tolist(), squared.tolist()))):
        pending = np.flatnonzero((aligned == flag) & (squared == value))
        for oy, ox in _tie_offsets(flag, value):
            sy, sx = y[pending] + oy, x[pending] + ox
            inside = (sy >= 0) & (sy < height) & (sx >= 0) & (sx < width)
            hit = np.zeros(pending.size, dtype=bool)
            hit[inside] = source_mask[sy[inside], sx[inside]]
            best_y[pending[hit]], best_x[pending[hit]] = sy[hit], sx[hit]
            pending = pending[~hit]
            if not pending.size:
                break
    return best_y, best_x


def _nearest_source_reference(source_mask, target_mask):
    """Exhaustive search with the same contract; the tests compare against it."""
    sy, sx = np.where(source_mask)
    y, x = np.where(target_mask)
    best = [int(np.argmin(np.hypot(ty - sy, tx - sx) - 0.5 * ((ty == sy) | (tx == sx))))
            for ty, tx in zip(y, x)]
    return sy[best], sx[best]


def fill_gaps_classified(ln_oe, short_bins, hard_bins, *, lookup=_nearest_source_indices):
    """Fill missing pixels on short-gap rows/columns from the nearest source.

    Only short-gap pixels are targets. A pixel missing elsewhere stays NaN, as
    do hard gaps, the diagonal band, and targets for which no source exists.
    Any finite value, zero included, is a source.
    """
    values = np.asarray(ln_oe)
    n = len(short_bins)
    if values.shape != (n, n) or len(hard_bins) != n:
        raise ValueError("classified gap grid mismatch")
    short_bins = np.asarray(short_bins, dtype=bool)
    hard_bins = np.asarray(hard_bins, dtype=bool)
    if np.any(short_bins & hard_bins):
        raise ValueError("short and hard gap bins overlap")
    positions = np.arange(n)
    excluded = (hard_bins[:, None] | hard_bins[None, :]
                | (np.abs(positions[:, None] - positions[None, :]) <= DIAGONAL_SKIP))
    sources = np.isfinite(values) & ~excluded
    targets = (short_bins[:, None] | short_bins[None, :]) & ~sources & ~excluded
    result = np.where(sources, values, np.nan).astype(values.dtype)
    if sources.any() and targets.any():
        # Equidistant sources would otherwise resolve differently at (i, j) and
        # (j, i), so a symmetric matrix is filled above the diagonal and mirrored.
        symmetric = np.array_equal(result, result.T, equal_nan=True)
        if symmetric:
            targets = np.triu(targets)
        y, x = np.where(targets)
        filled = values[lookup(sources, targets)]
        result[y, x] = filled
        if symmetric:
            result[x, y] = filled
    return result


def _fill_gaps_2d_nearest(sub_oe, gap_bin_mask):
    """Reference gap fill using the exhaustive search. Used by tests only."""
    return fill_gaps_classified(sub_oe, *classify_gap_bins(gap_bin_mask),
                                lookup=_nearest_source_reference)


# ── Stage 3: z-score ───────────────────────────────────────────────────────────

def global_robust_zscore(matrix):
    """Per-window (x - median) / MAD over the finite values.

    Non-finite pixels stay NaN. A window whose MAD is below MIN_MAD has no
    spread to scale by and is returned as all NaN.
    """
    valid = np.isfinite(matrix)
    result = np.full_like(matrix, np.nan)
    if not np.any(valid):
        return result
    center = float(np.median(matrix[valid]))
    spread = float(np.median(np.abs(matrix[valid] - center)))
    if spread >= MIN_MAD:
        result[valid] = (matrix[valid] - center) / spread
    return result


# ── Stage 4: smoothing ─────────────────────────────────────────────────────────

def normalized_gaussian(zscore, sigma, min_support=MIN_SMOOTHING_SUPPORT):
    """Gaussian smoothing that averages finite pixels only: G(m * z) / G(m).

    Support is G(m) / G(1), the share of the kernel mass inside the matrix that
    falls on finite pixels. Pixels that were missing, or whose support is below
    min_support, are NaN.
    """
    valid = np.isfinite(zscore)

    def smooth(values):
        return gaussian_filter(values.astype(np.float64), sigma=sigma, mode="constant", cval=0.0)

    weight = smooth(valid)
    support = weight / smooth(np.ones(zscore.shape))
    keep = valid & (support >= min_support)
    result = np.full_like(zscore, np.nan)
    result[keep] = (smooth(np.where(valid, zscore, 0.0))[keep] / weight[keep])
    return result


def process_chromosome(gap_tsv_path, ln_oe_npz_path, outdir, chrom, sample,
                       resolution, window_size, step_size, sigma, log_file, n_jobs):
    """
    Process one chromosome: read pre-computed gap bins, build windows,
    apply gap fill → z-score → Gaussian smoothing. Writes 4 HDF5 files.
    """
    def _log(msg):
        print(msg)
        if log_file:
            with open(log_file, "a") as f:
                f.write(f"{msg}\n")

    _log(f"[{sample}/{chrom}] Starting sliding window processing")
    _log(f"  Gap TSV: {gap_tsv_path}")
    _log(f"  Ln(O/E): {ln_oe_npz_path}")
    _log(f"  Resolution: {resolution} bp, Window: {window_size} bp, Step: {step_size} bp")

    # ── Load gap bins ──────────────────────────────────────────────────────────
    gap_df = pd.read_csv(gap_tsv_path, sep="\t")
    gap_bins = set(gap_df["bin_start"].values) if len(gap_df) > 0 else set()
    _log(f"  Loaded {len(gap_bins)} gap bins from TSV")

    # ── Load ln(O/E) matrix ────────────────────────────────────────────────────
    sparse_oe = sp.load_npz(ln_oe_npz_path)
    check_symmetric_oe(sparse_oe)
    ln_oe = densify_ln_oe(sparse_oe)
    n_bins = ln_oe.shape[0]
    index = np.arange(n_bins)
    for offset in range(-DIAGONAL_SKIP, DIAGONAL_SKIP + 1):
        row = index[max(0, -offset):n_bins - max(0, offset)]
        ln_oe[row, row + offset] = np.nan
    _log(f"  Ln(O/E) shape: {ln_oe.shape}, nnz: {sparse_oe.nnz}")

    # Classify gap runs on the whole chromosome: a window edge must not turn a
    # long run into a short one.
    gap_bin_mask = np.zeros(n_bins, dtype=bool)
    gap_index = np.array(sorted(gap_bins), dtype=np.int64) // resolution
    gap_bin_mask[gap_index[gap_index < n_bins]] = True
    short_bins, hard_bins = classify_gap_bins(gap_bin_mask)

    # ── Build sliding windows ──────────────────────────────────────────────────
    # Reconstruct bin boundaries from resolution
    bin_starts = np.arange(n_bins, dtype=np.int64) * resolution
    bin_ends = bin_starts + resolution

    chrom_length = int(bin_ends[-1])
    window_tasks = []
    window_id = 0
    bins_per_window = window_size // resolution

    for ws in range(0, chrom_length, step_size):
        we = min(ws + window_size, chrom_length)
        bin_mask = (bin_starts >= ws) & (bin_ends <= we)
        bin_idx = np.where(bin_mask)[0]
        if len(bin_idx) < bins_per_window // 2:
            continue
        window_tasks.append({
            "window_id": window_id,
            "genomic_start": ws,
            "genomic_end": we,
            "bin_start": int(bin_idx[0]),
            "bin_end": int(bin_idx[-1]) + 1,  # exclusive
        })
        window_id += 1

    _log(f"  Total windows: {len(window_tasks)}")

    if not window_tasks:
        _log(f"  No windows to process for {chrom}")
        return True

    # ── Per-window processing (parallel) ─────────────────────────────────────
    def process_window(task):
        w = task
        s, e = w["bin_start"], w["bin_end"]
        n = e - s
        if n <= 0:
            return None

        stage_ln_oe = ln_oe[s:e, s:e].copy()
        stage_filled = fill_gaps_classified(stage_ln_oe, short_bins[s:e], hard_bins[s:e])
        stage_zscore = global_robust_zscore(stage_filled)
        stage_gaussian = normalized_gaussian(stage_zscore, sigma)

        return {
            "window_id": w["window_id"],
            "genomic_start": w["genomic_start"],
            "genomic_end": w["genomic_end"],
            "stage_ln_oe": stage_ln_oe,
            "stage_filled": stage_filled,
            "stage_zscore": stage_zscore,
            "stage_gaussian": stage_gaussian,
        }

    _log(f"  Processing {len(window_tasks)} windows with {n_jobs} workers...")

    results = Parallel(n_jobs=n_jobs, backend="loky")(
        delayed(process_window)(task) for task in window_tasks
    )
    results = [r for r in results if r is not None]
    _log(f"  Processed {len(results)} windows successfully")

    # ── Write HDF5 files ──────────────────────────────────────────────────────
    prefix = f"{outdir}/{sample}__{chrom}"
    Path(prefix).parent.mkdir(parents=True, exist_ok=True)

    def write_h5(path, stage_name, results):
        with h5py.File(path, "w") as f:
            for r in results:
                wid = f"w{r['window_id']:06d}"
                f.create_dataset(f"{wid}/matrix", data=r[f"stage_{stage_name}"], compression="gzip")
                f.create_dataset(f"{wid}/window_start", data=r["genomic_start"])
                f.create_dataset(f"{wid}/window_end", data=r["genomic_end"])

    _log(f"  Writing HDF5 files...")
    write_h5(f"{prefix}_ln_oe.h5", "ln_oe", results)
    write_h5(f"{prefix}_gap_filled.h5", "filled", results)
    write_h5(f"{prefix}_zscore.h5", "zscore", results)
    write_h5(f"{prefix}_gaussian.h5", "gaussian", results)
    _log(f"  Wrote: ln_oe.h5, gap_filled.h5, zscore.h5, gaussian.h5")

    _log(f"[{sample}/{chrom}] Done")
    return True


def main(chroms, sample, gap_tsv_files, ln_oe_files, outdir,
         resolution, window_size, step_size, sigma, log_file, n_jobs):
    Path(log_file).parent.mkdir(parents=True, exist_ok=True)

    results = []
    for i, chrom in enumerate(chroms):
        r = process_chromosome(
            gap_tsv_path=gap_tsv_files[i],
            ln_oe_npz_path=ln_oe_files[i],
            outdir=outdir,
            chrom=chrom,
            sample=sample,
            resolution=resolution,
            window_size=window_size,
            step_size=step_size,
            sigma=sigma,
            log_file=log_file,
            n_jobs=n_jobs,
        )
        results.append((chrom, r))

    failures = [chrom for chrom, ok in results if not ok]
    if failures:
        print(f"[ERROR] Failed chromosomes: {failures}")
        return False
    print(f"[INFO] Finished sample {sample}: all {len(chroms)} chromosomes done")
    return True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Sliding window: gap fill, zscore, gaussian."
    )
    parser.add_argument("--chroms", nargs="+", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--gap-tsv-files", nargs="+", required=True)
    parser.add_argument("--ln-oe-files", nargs="+", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--resolution", type=int, required=True)
    parser.add_argument("--window-size", type=int, required=True)
    parser.add_argument("--step-size", type=int, required=True)
    parser.add_argument("--sigma", type=float, default=1.0)
    parser.add_argument("--log-file", required=True)
    parser.add_argument("--n-jobs", type=int, default=10)
    args = parser.parse_args()
    sys.exit(0 if main(**vars(args)) else 1)
