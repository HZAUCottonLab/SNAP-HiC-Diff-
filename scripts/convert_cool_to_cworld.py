#!/usr/bin/env python3
"""
Convert balanced cooler (.cool) to cworld-dekker matrix format.

Uses cooler built-in balance: clr.matrix(balance=True).fetch().
Returns balanced float64 dense matrix directly.

cworld matrix format:
    Header: [empty]\tHiC_1|aaa|chrom:start-end\t...
    Rows: HiC_i|aaa|chrom:start-end\tval\tval\t...

Mask modes (--mask-mode):
    legacy_zero_nan       default: a bin that ICE rejected is written as 0. Output bytes as before this option existed.
    bilateral_valid_mask  a bin that ICE rejected in this cooler or in --partner-cool is written as NA; a valid pixel
                          without contacts stays 0. The mode must be part of the output name, so that neither kind of
                          matrix is ever read from the cache of the other.
Caller v3.2 does not read these matrices: its IS tables come from pair_masked_is.py, which applies the same mask.

Usage:
    python scripts/convert_cool_to_cworld.py \
        --cool results/balanced/HC04_rep1/HC04_rep1__HC04_A01_iced.cool \
        --chrom HC04_A01 \
        --out /tmp/HC04_rep1__HC04_A01.matrix.gz \
        --log /tmp/convert.log
"""

import argparse
import gzip
import sys
from pathlib import Path

import cooler
import numpy as np

from pair_masked_is import JOINT, LEGACY, valid_bins


def log(msg, log_file):
    print(msg)
    sys.stdout.flush()
    if log_file:
        with open(log_file, "a") as f:
            f.write(f"{msg}\n")


def joint_valid_bins(clr, partner_path, chrom, n_bins):
    """Bins of chrom with a usable ICE weight in both coolers."""
    partner = cooler.Cooler(partner_path)
    if partner.info["bin-size"] != clr.info["bin-size"] or chrom not in partner.chromnames:
        raise ValueError(f"{partner_path} does not hold {chrom} at the bin size of its partner")
    weights = [own.bins().fetch(chrom)["weight"] for own in (clr, partner)]
    if {len(weight) for weight in weights} != {n_bins}:
        raise ValueError(f"{chrom} has another length in {partner_path}")
    return valid_bins(weights[0]) & valid_bins(weights[1])


def convert_cool_to_cworld(
    cool_path, chrom, output_path, log_file=None, expected_bin_size=None, mask_mode=LEGACY, partner_cool=None
):
    output_path = Path(output_path)
    if mask_mode not in (LEGACY, JOINT):
        raise ValueError(f"mask mode must be {LEGACY} or {JOINT}")
    if (mask_mode == JOINT) != (partner_cool is not None):
        raise ValueError(f"{JOINT} needs a partner cooler, and only that mode takes one")
    if mask_mode == JOINT and JOINT not in output_path.name:
        raise ValueError(f"the name of a masked matrix must contain {JOINT}: {output_path.name}")
    log(f"[INFO] Opening cooler: {cool_path}", log_file)
    clr = cooler.Cooler(cool_path)

    resolution = int(clr.info["bin-size"])
    if expected_bin_size is not None and resolution != expected_bin_size:
        raise ValueError(
            f"Cooler {cool_path} has wrong bin size: expected {expected_bin_size} bp, "
            f"found {resolution} bp"
        )

    if chrom not in clr.chromnames:
        raise ValueError(f"Chromosome {chrom} not found in {cool_path}")

    bins = clr.bins()[:]
    chrom_bins = bins[bins["chrom"] == chrom].reset_index(drop=True)
    n_bins = len(chrom_bins)
    log(f"[INFO] Chrom {chrom}: {n_bins} bins @ {resolution}bp", log_file)

    log(f"[INFO] Fetching balanced matrix...", log_file)
    mat = clr.matrix(balance=True).fetch(chrom).astype(np.float64)
    log(f"[INFO] Matrix loaded: {n_bins}x{n_bins}, NaN cells: {int(np.isnan(mat).sum())}", log_file)

    mat = np.nan_to_num(mat, nan=0.0)
    if mask_mode == JOINT:
        masked = ~joint_valid_bins(clr, partner_cool, chrom, n_bins)
        mat[masked, :] = mat[:, masked] = np.nan
        log(f"[INFO] {mask_mode}: {int(masked.sum())} bins masked", log_file)

    bin_labels = [
        f"HiC_{i+1}|aaa|{chrom}:{chrom_bins.iloc[i]['start']}-{chrom_bins.iloc[i]['end']}"
        for i in range(n_bins)
    ]

    log(f"[INFO] Writing matrix: {output_path}", log_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(output_path, "wt") as f:
        f.write("\t" + "\t".join(bin_labels) + "\n")
        for i in range(n_bins):
            row = mat[i]
            parts = [bin_labels[i]] + ["NA" if np.isnan(v) else f"{v:.6g}" if v != 0.0 else "0" for v in row]
            f.write("\t".join(parts) + "\n")
            if (i + 1) % 2000 == 0:
                f.flush()
                log(f"[INFO]  row {i+1}/{n_bins}", log_file)
        f.flush()

    log(f"[INFO] Done: {output_path}", log_file)


def run():
    parser = argparse.ArgumentParser(
        description="Convert balanced cooler to cworld matrix."
    )
    parser.add_argument("--cool", required=True)
    parser.add_argument("--chrom", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--log")
    parser.add_argument(
        "--expected-bin-size",
        type=int,
        help="Require this cooler bin size in bp before conversion",
    )
    parser.add_argument("--mask-mode", choices=(LEGACY, JOINT), default=LEGACY)
    parser.add_argument("--partner-cool", help=f"the other cooler of the pair, needed for {JOINT}")
    args = parser.parse_args()

    if args.log:
        Path(args.log).parent.mkdir(parents=True, exist_ok=True)

    log(f"[convert_cool_to_cworld] cool={args.cool}", args.log)
    log(f"[convert_cool_to_cworld] chrom={args.chrom}", args.log)
    log(f"[convert_cool_to_cworld] out={args.out}", args.log)

    try:
        convert_cool_to_cworld(
            args.cool,
            args.chrom,
            args.out,
            log_file=args.log,
            expected_bin_size=args.expected_bin_size,
            mask_mode=args.mask_mode,
            partner_cool=args.partner_cool,
        )
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    run()
