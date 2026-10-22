#!/usr/bin/env python3
"""Derive ground-truth "affected regions" from a control/perturbed map pair.

Why this exists
---------------
An Akita edit is a single genomic coordinate, but its consequence is not local.
A CTCF-motif insertion can restructure an entire TAD and its neighbourhood, so
scoring a detector by distance-to-edit is simultaneously too strict (it misses
correct detections 200 kb away) and too lenient (any candidate near the edit
counts). Measured on chr1:100,000,000, only 4.9% of the perturbation's effect
falls within +/-20 kb of the edit, and the peak is ~45 kb upstream.

The ground truth therefore comes from the data: the difference between the two
predicted maps. A bin belongs to the affected set when its ROW-MEAN absolute
delta exceeds a threshold derived from the null distribution (identity control),
which is exactly zero, so the threshold is set by an explicit quantile of the
observed delta instead.
"""
import json

import numpy as np


def row_effect(ctrl, pert):
    """Per-bin mean absolute change across the row, ignoring NaN."""
    d = np.abs(pert - ctrl)
    with np.errstate(invalid="ignore"):
        row = np.nanmean(d, axis=1)
    return np.nan_to_num(row, nan=0.0)


def affected_bins(ctrl, pert, min_effect=0.02, rel_quantile=0.90):
    """Bins whose row-mean |delta| exceeds both an absolute and a relative bar."""
    row = row_effect(ctrl, pert)
    finite = row[np.isfinite(row)]
    if finite.size == 0 or finite.max() <= min_effect:
        return np.zeros(row.shape, dtype=bool), row
    thr = max(min_effect, float(np.quantile(finite, rel_quantile)))
    return row >= thr, row


def merge_runs(mask, max_gap=1):
    """Join runs separated by `max_gap` bins, so a one-bin dip does not split a TAD."""
    out = mask.copy()
    idx = np.where(mask)[0]
    for a, b in zip(idx[:-1], idx[1:]):
        if 1 < b - a <= max_gap + 1:
            out[a:b] = True
    return out


def regions(mask, bin_size, chrom, offset, pad_bins=0):
    """Contiguous True runs -> list of (chrom, start, end) in genomic coords."""
    out = []
    if pad_bins:
        mask = np.convolve(mask.astype(int), np.ones(2 * pad_bins + 1, int), "same") > 0
    idx = np.where(mask)[0]
    if idx.size == 0:
        return out
    breaks = np.where(np.diff(idx) > 1)[0]
    starts = np.r_[idx[0], idx[breaks + 1]]
    ends = np.r_[idx[breaks], idx[-1]]
    for s, e in zip(starts, ends):
        out.append({
            "chrom": chrom,
            "start": int(offset + s * bin_size),
            "end": int(offset + (e + 1) * bin_size),
        })
    return out


def build(ctrl_path, pert_path, meta_path, min_effect=0.02, pad_bins=2):
    import cooler
    meta = json.load(open(meta_path))
    ctrl = cooler.Cooler(ctrl_path).matrix(balance=False)[:]
    pert = cooler.Cooler(pert_path).matrix(balance=False)[:]
    mask, row = affected_bins(ctrl, pert, min_effect=min_effect)
    mask = merge_runs(mask)
    regs = regions(mask, meta["bin_size"], meta["chrom"], meta["start"],
                   pad_bins=pad_bins)
    return {"regions": regs, "row_effect": row.tolist(), "meta": meta,
            "n_affected_bins": int(mask.sum())}
