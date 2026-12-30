#!/usr/bin/env python3
"""Window matrices of sliding_window.py without the dense chromosome and without thousands of small writes.

Every number comes from the functions of sliding_window.py; docs/perf-accel/contract_gap_window_v1.md. The command
line is the same. One process; each HDF5 file is built in memory and written in one piece.
"""
import argparse
from pathlib import Path
import sys

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

from code_provenance import git_state
from cworld_is_backend import sha256
from sliding_window import (DIAGONAL_SKIP, check_symmetric_oe, classify_gap_bins, densify_ln_oe, fill_gaps_classified,
                            global_robust_zscore, normalized_gaussian)
from window_backend import STEPS, dense_diagonal, publish, writing

GROWTH = 2 ** 24        # bytes by which an HDF5 file in memory grows


def read_ln_oe(path):
    """CSR matrix without repeated entries; both triangles have to agree."""
    stored = sp.load_npz(path)
    if stored.format == "csc" and not stored.has_canonical_format:
        # check_symmetric_oe would add the entries up inside this matrix and leave it broken; so does the reference.
        raise ValueError(f"{path}: a CSC matrix with repeated or unsorted entries; store it as CSR")
    check_symmetric_oe(stored)
    if stored.format == "csr" and stored.has_canonical_format:
        return stored
    coo = stored.tocoo(copy=True)       # summed as in densify_ln_oe; tocsr() would add in another order
    coo.sum_duplicates()
    return coo.tocsr()


def refuse_empty(paths):
    """The reference fails on a matrix without bins as well, but only when it has begun to write."""
    for path in paths:
        with np.load(path) as stored:
            shape = tuple(map(int, stored["shape"]))
        if 0 in shape:
            raise ValueError(f"{path}: the ln(O/E) matrix is empty ({shape[0]} x {shape[1]} bins)")


def gap_runs(path, resolution, n):
    """(short, hard) gap bins, classified on the whole chromosome."""
    table = pd.read_csv(path, sep="\t")
    index = np.unique(table["bin_start"].to_numpy(dtype=np.int64)) // resolution
    mask = np.zeros(n, dtype=bool)
    mask[index[index < n]] = True
    return classify_gap_bins(mask)


def windows(n, resolution, size, step):
    """[(genomic start, genomic end, first bin, end bin)]; here the chromosome ends with a whole bin."""
    length, found = n * resolution, []
    for start in range(0, length, step):
        end = min(start + size, length)
        first, last = -(-start // resolution), end // resolution
        if last - first < (size // resolution) // 2:
            continue
        if last <= first:
            raise ValueError(f"window {start}-{end} holds no whole bin")
        found.append((start, end, first, last))
    return found


def densify(part):
    """Dense stretch of the diagonal: absent pixels and the band next to the diagonal are NaN."""
    dense = densify_ln_oe(part)
    index = np.arange(len(dense))
    for offset in range(-DIAGONAL_SKIP, DIAGONAL_SKIP + 1):
        row = index[max(0, -offset):len(dense) - max(0, offset)]
        dense[row, row + offset] = np.nan
    return dense


def stages(square, short, hard, sigma):
    filled = fill_gaps_classified(square, short, hard)
    zscore = global_robust_zscore(filled)
    return square, filled, zscore, normalized_gaussian(zscore, sigma)


def make_files(matrix, short, hard, found, sigma):
    """The four HDF5 files as bytes; {} when there is no window."""
    if not found:
        return {}
    endings = STEPS["sliding_window"][1]
    files = [h5py.File(f"in_memory{ending}", "w", driver="core", backing_store=False, block_size=GROWTH)
             for ending in endings]
    try:
        for k, square in dense_diagonal(matrix, [window[2:] for window in found], densify):
            start, end, first, last = found[k]
            for file, values in zip(files, stages(square, short[first:last], hard[first:last], sigma), strict=True):
                file.create_dataset(f"w{k:06d}/matrix", data=values, compression="gzip")
                file.create_dataset(f"w{k:06d}/window_start", data=start)
                file.create_dataset(f"w{k:06d}/window_end", data=end)
        for file in files:
            file.flush()
        return {ending: file.id.get_file_image() for ending, file in zip(endings, files)}
    finally:
        for file in files:
            file.close()


def main(chroms, sample, gap_tsv_files, ln_oe_files, outdir, resolution, window_size, step_size, sigma, log_file, n_jobs):
    """Same arguments as sliding_window.main. `log_file` and `n_jobs` have no use: one process, and the rule keeps the
    output in the log."""
    outdir = Path(outdir)
    if outdir.name != sample or outdir.parent.name != "windows":
        raise ValueError(f"--outdir has to be SCALE_ROOT/SCALE/windows/{sample}, got {outdir}")
    if not len(chroms) == len(gap_tsv_files) == len(ln_oe_files):
        raise ValueError("there is not one gap table and one ln(O/E) file for each chromosome")
    scale_dir, here = outdir.parent.parent, Path(__file__).resolve().parent
    refuse_empty(ln_oe_files)
    details = {"code": {**git_state(), "sha256": {name: sha256(here / name) for name in (
                   "sliding_window_fast.py", "sliding_window.py", "window_backend.py")}},
               "parameters": {"resolution": resolution, "window_size": window_size, "step_size": step_size,
                              "sigma": sigma}}
    with writing(scale_dir.parent, "sliding_window", sample, [scale_dir.name]):
        for chrom, gaps, ln_oe in zip(chroms, gap_tsv_files, ln_oe_files):
            matrix = read_ln_oe(ln_oe)
            n = matrix.shape[0]
            found = windows(n, resolution, window_size, step_size)
            contents = make_files(matrix, *gap_runs(gaps, resolution, n), found, sigma)
            inputs = {name: {"path": str(path), "sha256": sha256(path)}
                      for name, path in (("gaps", gaps), ("ln_oe", ln_oe))}
            publish(scale_dir, "sliding_window", sample, chrom, contents, {**details, "inputs": inputs})
            print(f"[INFO] {sample}/{chrom} {scale_dir.name}: {len(found)} windows, "
                  f"{sum(map(len, contents.values())) / 1e6:.1f} MB", flush=True)
    return True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("--chroms", "--gap-tsv-files", "--ln-oe-files"):
        parser.add_argument(name, nargs="+", required=True)
    for name in ("--sample", "--outdir", "--log-file"):
        parser.add_argument(name, required=True)
    for name in ("--resolution", "--window-size", "--step-size"):
        parser.add_argument(name, type=int, required=True)
    parser.add_argument("--sigma", type=float, default=1.0)
    parser.add_argument("--n-jobs", type=int, default=1)
    sys.exit(0 if main(**vars(parser.parse_args())) else 1)
