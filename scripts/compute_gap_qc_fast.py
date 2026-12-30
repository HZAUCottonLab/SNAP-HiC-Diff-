#!/usr/bin/env python3
"""Gap bins and window QC of one sample at every window scale, from one read of each chromosome.

The two tables equal those of compute_gap_qc.py byte for byte; docs/perf-accel/contract_gap_window_v1.md says what
that rests on. One process; the chromosome stays sparse and only stretches of it are dense at a time.
"""
import argparse
from functools import lru_cache
from pathlib import Path
import sys

import cooler
import numpy as np
import pandas as pd

from code_provenance import git_state
from compute_gap_qc import detect_gaps_in_window
from cworld_is_backend import sha256
from window_backend import dense_diagonal, publish, writing

GAP_COLUMNS = ["sample", "chrom", "bin_start", "bin_end", "window_id", "window_start", "window_end"]
SCAN = 5                # bins of the square that slides along the diagonal, as in detect_breakpoint_by_nan_density


def read_balanced(path, chrom):
    """(balanced CSR matrix with both triangles, bin starts, bin ends)"""
    clr = cooler.Cooler(path)
    pixels = clr.matrix(balance=True, sparse=True).fetch(chrom)
    matrix = pixels.tocsr()
    if matrix.nnz != pixels.nnz or matrix.dtype != np.float64:
        raise ValueError(f"{path}: repeated pixels, or values of type {matrix.dtype}")
    bins = clr.bins().fetch(chrom)
    starts, ends = (bins[column].to_numpy(dtype=np.int64) for column in ("start", "end"))
    if (np.diff(starts) <= 0).any() or (np.diff(ends) <= 0).any():
        raise ValueError(f"{path}: bins are not in order")
    return matrix, starts, ends


def coverage(matrix, block=64):
    """np.nansum(dense, axis=1) without holding the dense matrix.

    numpy adds a row in pairs, so the last bits depend on the zeros between the values: the rows are expanded in full.
    nansum itself is a sum after NaN was replaced by 0; here that happens in the sparse matrix.
    """
    filled = matrix.copy()
    filled.data[np.isnan(filled.data)] = 0
    return np.concatenate([np.sum(filled[start:start + block].toarray(), axis=1)
                           for start in range(0, matrix.shape[0], block)])


def windows(starts, ends, resolution, size, step):
    """[(genomic start, genomic end, first bin, end bin)]; the last windows end at the true chromosome end."""
    length, found = int(ends[-1]), []
    for start in range(0, length, step):
        end = min(start + size, length)
        first, last = int(np.searchsorted(starts, start)), int(np.searchsorted(ends, end, side="right"))
        if last - first < (size // resolution) // 2:
            continue
        if last <= first:
            raise ValueError(f"window {start}-{end} holds no whole bin")
        found.append((start, end, first, last))
    return found


@lru_cache(maxsize=None)
def upper_triangle(n):
    return np.triu(np.ones((n, n), dtype=bool), k=1)


@lru_cache(maxsize=None)
def diagonal_squares(n):
    """Row and column indices of the SCAN x SCAN square at every position of the diagonal."""
    row, column = np.indices((SCAN, SCAN))
    position = np.arange(n - SCAN + 1)[:, None, None]
    return position + row, position + column


def breakpoint(matrix, gaps):
    """(best_K, upper_zero_frac) of detect_breakpoint_by_nan_density; `gaps` marks rows and columns to leave out."""
    n, keep = len(matrix), ~gaps
    if n < SCAN:
        return -1, np.nan
    zero = ((matrix == 0) | np.isnan(matrix)) & keep[:, None] & keep[None, :]
    found = zero[diagonal_squares(n)].sum(axis=(1, 2))
    valid = np.convolve(keep.astype(np.int64), np.ones(SCAN, np.int64), "valid") ** 2
    if not valid.any():
        return -1, np.nan
    fraction = np.full(n - SCAN + 1, np.nan)
    np.divide(found, valid, out=fraction, where=valid > 0)
    best = int(np.nanargmax(fraction)) + SCAN // 2
    cells = int(keep[best + 1:].sum()) * int(keep[:best].sum())
    return best, float(zero[best + 1:, :best].sum() / cells) if cells else np.nan


def window_row(square, bin_gaps, window, limits):
    """The values of one row of the QC table that do not depend on other windows."""
    start, end, first, last = window
    n = last - first
    gaps = np.zeros(n, dtype=bool)
    gaps[bin_gaps - first] = True
    upper = square[upper_triangle(n)]
    best, fraction = breakpoint(square, gaps)
    abnormal = bool(fraction > limits.nan_abnormal_threshold)
    bad = len(bin_gaps) / n
    status, reason = "PASS", ""
    if bad > limits.max_bad_bin_frac:
        status, reason = "FAIL_BAD_BIN", f"bad_bin_frac={bad:.3f}>{limits.max_bad_bin_frac:.3f}"
    if abnormal:
        status = "FAIL_NAN_ABNORMAL"
        reason = f"nan_upper_zero_frac={fraction:.3f}>{limits.nan_abnormal_threshold:.3f}"
    return {"window_start": start, "window_end": end, "bin_start": first, "bin_end": last, "n_gaps": len(bin_gaps),
            "raw_sum_cpm": float(np.nanmean(upper)),
            "nz_frac": int(np.sum(np.isfinite(upper) & (upper != 0))) / max(upper.size, 1),
            "bad_bin_frac": bad, "nan_is_abnormal": abnormal, "nan_best_K": best, "nan_upper_zero_frac": fraction,
            "nan_status": "ok" if best >= 0 else "skip", "status": status, "fail_reason": reason}


def apply_percentile(rows, percentile):
    """The thresholds of the chromosome. A window below both keeps the later failure, as in the reference."""
    limits = {key: float(np.percentile(np.array([row[key] for row in rows], dtype=np.float64), percentile))
              if percentile > 0 else None for key in ("raw_sum_cpm", "nz_frac")}
    for row in rows:
        for key, status in (("raw_sum_cpm", "FAIL_RAW_SUM"), ("nz_frac", "FAIL_NZ_FRAC")):
            row[f"{key}_p20_threshold"] = limits[key]
            if percentile > 0 and row[key] < limits[key]:
                row["status"], row["fail_reason"] = status, f"{key}={row[key]:.3f}<{limits[key]:.3f}"


def tables(sample, chrom, starts, ends, found, rows, gaps):
    """The gap table and the QC table as bytes."""
    names = [{"sample": sample, "chrom": chrom, "window_id": number} for number in range(len(rows))]
    listed = pd.DataFrame([{"sample": sample, "chrom": chrom, "bin_start": int(starts[k]), "bin_end": int(ends[k]),
                            "window_id": number, "window_start": window[0], "window_end": window[1]}
                           for number, window in enumerate(found) for k in gaps[number]], columns=GAP_COLUMNS)
    quality = pd.DataFrame([{**name, **row} for name, row in zip(names, rows, strict=True)])
    return {"_gaps.tsv": listed.to_csv(index=False, sep="\t").encode(),
            "_window_qc.tsv": quality.to_csv(index=False, sep="\t").encode()}


def measure(path, sample, chrom, scales, args):
    """{scale: contents for publish} of one chromosome"""
    matrix, starts, ends = read_balanced(path, chrom)
    covered = coverage(matrix)
    found = {name: windows(starts, ends, args.resolution, size, step) for name, (size, step) in scales.items()}
    keys = [(name, number) for name in scales for number in range(len(found[name]))]
    spans = [found[name][number][2:] for name, number in keys]
    rows, gaps = ({name: [None] * len(found[name]) for name in scales} for _ in range(2))
    # The windows of all scales come from the same stretches of the diagonal. Expanding adds the stored values to
    # zeros, which turns -0.0 into 0.0 as in the reference.
    for k, square in dense_diagonal(matrix, spans, lambda part: part.toarray()):
        (name, number), (first, last) = keys[k], spans[k]
        window = found[name][number]
        gaps[name][number] = first + detect_gaps_in_window(
            starts[first:last], ends[first:last], covered[first:last], window[0], window[1],
            args.gradient_threshold, args.min_low_ratio)
        rows[name][number] = window_row(square, gaps[name][number], window, args)
    contents = {}
    for name in scales:
        if rows[name]:
            apply_percentile(rows[name], args.dynamic_raw_sum_cpm_pct)
        contents[name] = tables(sample, chrom, starts, ends, found[name], rows[name], gaps[name]) if rows[name] else {}
        passed = sum(row["status"] == "PASS" for row in rows[name])
        print(f"[INFO] {sample}/{chrom} {name}: {len(rows[name])} windows, {passed} PASS, "
              f"{sum(map(len, gaps[name]))} gap rows", flush=True)
    return contents


def scale(text):
    name, size, step = text.split(":")
    return name, (int(size), int(step))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--chroms", nargs="+", required=True)
    parser.add_argument("--balanced-cool-files", nargs="+", required=True)
    parser.add_argument("--scale-root", type=Path, required=True, help="results go to SCALE_ROOT/NAME/windows/SAMPLE")
    parser.add_argument("--scales", nargs="+", type=scale, required=True, metavar="NAME:WINDOW_BP:STEP_BP")
    parser.add_argument("--resolution", type=int, required=True)
    parser.add_argument("--gradient-threshold", type=float, required=True)
    parser.add_argument("--min-low-ratio", type=float, required=True)
    parser.add_argument("--dynamic-raw-sum-cpm-pct", type=int, required=True, help="0: no thresholds of this kind")
    parser.add_argument("--max-bad-bin-frac", type=float, required=True)
    parser.add_argument("--nan-abnormal-threshold", type=float, required=True)
    args = parser.parse_args(argv)
    scales = dict(args.scales)
    if len(scales) != len(args.scales) or len(args.chroms) != len(args.balanced_cool_files):
        parser.error("a scale is repeated, or there is not one cooler for each chromosome")
    try:
        here = Path(__file__).resolve().parent
        code = {**git_state(), "sha256": {name: sha256(here / name) for name in (
            "compute_gap_qc_fast.py", "compute_gap_qc.py", "window_backend.py")}}
        limits = {name: getattr(args, name) for name in (
            "resolution", "gradient_threshold", "min_low_ratio", "dynamic_raw_sum_cpm_pct", "max_bad_bin_frac",
            "nan_abnormal_threshold")}
        with writing(args.scale_root, "gap_qc", args.sample, list(scales)):
            for chrom, path in zip(args.chroms, args.balanced_cool_files):
                contents = measure(path, args.sample, chrom, scales, args)
                inputs = {"balanced_cool": {"path": str(path), "sha256": sha256(path)}}
                for name, (size, step) in scales.items():
                    publish(args.scale_root / name, "gap_qc", args.sample, chrom, contents[name],
                            {"code": code, "parameters": {**limits, "window_size": size, "step_size": step},
                             "inputs": inputs})
    except ValueError as error:
        print(f"[ERROR] compute_gap_qc_fast {args.sample}: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
