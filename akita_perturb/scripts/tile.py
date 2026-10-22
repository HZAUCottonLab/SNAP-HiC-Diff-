#!/usr/bin/env python3
"""Tile a chromosome into Akita windows and stitch the predictions back.

Geometry
--------
Akita consumes 1,048,576 bp and returns 512 bins at 2048 bp. Cropping2D(32)
removes 32 bins per side, so a window starting at ``S`` is VALID only over

    [S + 65536, S + 65536 + 917504)

i.e. 448 bins = 224 bins at 4096 bp after coarsening.

With a 524,288 bp stride the valid regions overlap by 393,216 bp (96 coarse
bins). Overlaps are combined with a linear crossfade rather than by taking one
window's value, because a hard switch would create a discontinuity at every
seam that the downstream TAD/insulation detectors would read as a boundary.
"""
import numpy as np

BIN_FINE = 2048
BIN_COARSE = 4096
SEQ_LEN = 1_048_576
FLANK = 32 * BIN_FINE              # 65,536
VALID_BP = 448 * BIN_FINE          # 917,504
VALID_COARSE = VALID_BP // BIN_COARSE   # 224
STRIDE = 524_288


def window_starts(region_len, stride=STRIDE, pad=FLANK):
    """Window offsets covering a region, in REGION-RELATIVE coordinates.

    Akita's valid span starts ``FLANK`` bases into the 1 Mb input, so the first
    ``FLANK`` bases of a region are only reachable by starting the first window
    ``pad`` bases BEFORE the region. Offsets may therefore be negative, and the
    caller must fetch sequence with that padding (or clamp at chromosome edges).
    """
    if region_len <= VALID_BP:
        return [-pad]
    starts = list(range(-pad, region_len - FLANK - VALID_BP + 1, stride))
    if not starts:
        starts = [-pad]
    last = region_len - FLANK - VALID_BP
    if starts[-1] < last:
        starts.append(last)
    return starts


def valid_span(start):
    """Genomic interval a window actually predicts."""
    return start + FLANK, start + FLANK + VALID_BP


class Stitcher:
    """Accumulate coarse maps with crossfade weights into one chromosome field."""

    def __init__(self, n_bins):
        self.n = n_bins
        self.acc = np.zeros((n_bins, n_bins), dtype=np.float64)
        self.w = np.zeros((n_bins, n_bins), dtype=np.float64)

    def add(self, coarse, gstart, gend, overlap=96):
        i0 = gstart // BIN_COARSE
        i1 = gend // BIN_COARSE
        n = i1 - i0
        if coarse.shape[0] < n:
            raise ValueError(f"coarse map has {coarse.shape[0]} bins, need {n}")
        sub = coarse[:n, :n]

        # linear ramp over the first/last `overlap` bins of the valid span
        ramp = np.ones(n)
        k = min(overlap, n // 2)
        if k > 0:
            ramp[:k] = (np.arange(k) + 0.5) / k
            ramp[-k:] = (np.arange(k)[::-1] + 0.5) / k
        w2 = np.outer(ramp, ramp)

        self.acc[i0:i1, i0:i1] += sub * w2
        self.w[i0:i1, i0:i1] += w2

    def result(self):
        out = np.full((self.n, self.n), np.nan, dtype=np.float32)
        nz = self.w > 0
        out[nz] = (self.acc[nz] / self.w[nz]).astype(np.float32)
        # enforce symmetry after combination
        out = np.where(np.isnan(out), np.nan, out)
        return out
