#!/usr/bin/env python3
"""Structural similarity of two matrices that contain missing pixels."""

import numpy as np
from scipy.ndimage import uniform_filter


def masked_ssim(a, b, win=7, min_local=0.5, k1=0.01, k2=0.03):
    """Mean local SSIM of two symmetric matrices, ignoring non-finite pixels.

    Both matrices are first scaled together to [0, 1]. On complete input the
    result equals skimage's structural_similarity with data_range=1.0. A pixel
    counts when it is finite in both matrices and at least `min_local` of its
    win x win neighbourhood is too. The caller applies the joint mask,
    including the diagonal band. Returns NaN when no pixel counts or the
    matrix is smaller than the window.
    """
    if a.shape != b.shape or a.ndim != 2:
        raise ValueError(f"masked_ssim needs equal 2D shapes, got {a.shape} and {b.shape}")
    if min(a.shape) < win:
        return np.nan
    m = np.isfinite(a) & np.isfinite(b)
    if not m.any():
        return np.nan
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    lo = min(a[m].min(), b[m].min())
    span = max(a[m].max(), b[m].max()) - lo
    if span <= 0:
        return 1.0
    x = np.where(m, (np.where(m, a, 0.0) - lo) / span, 0.0)
    y = np.where(m, (np.where(m, b, 0.0) - lo) / span, 0.0)

    def mean(z):
        return uniform_filter(z.astype(np.float64), win, mode="constant")

    frac = mean(m)
    n = np.rint(frac * win * win)
    w = np.where(n > 0, frac, 1.0)
    mx, my = mean(x) / w, mean(y) / w
    c = n / np.maximum(n - 1, 1)
    vx = np.maximum(c * (mean(x * x) / w - mx * mx), 0.0)
    vy = np.maximum(c * (mean(y * y) / w - my * my), 0.0)
    cov = c * (mean(x * y) / w - mx * my)
    c1, c2 = k1**2, k2**2
    s = (2 * mx * my + c1) * (2 * cov + c2) / ((mx**2 + my**2 + c1) * (vx + vy + c2))
    p = (win - 1) // 2
    ok = m & (n >= min_local * win * win)
    ok[:p] = ok[-p:] = False
    ok[:, :p] = ok[:, -p:] = False
    return float(s[ok].mean()) if ok.any() else np.nan
