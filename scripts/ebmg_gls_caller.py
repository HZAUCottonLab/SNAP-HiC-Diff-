#!/usr/bin/env python3
"""EBMG-GLS (caller v3): IS-change peaks scored in units of an external replicate null.

    1D evidence   change in boundary strength plus band-wise change in detrended insulation, each
                  divided by the noise of external tuning replicates and kept apart by direction
    peaks         called on the smoothed 1D track, with constants shared by all species
    2D gate       psi(M), from the Meltron score, rescales a peak AFTER it was called

Nothing is ranked within the query, so a chromosome full of changes does not hide its own peaks.
The query supplies only a location (the median over its silent bins); every spread, correlation and
gate parameter is frozen in a JSON written by ``fit-null`` from tuning pairs.

Sign convention: direction +1 is a stronger boundary in B (delta BS > 0, delta IS < 0), -1 a weaker
one. Arrays with two direction columns hold -1 first, like the score columns of locus_fdr.py.
"""
import argparse
from collections.abc import Mapping
from dataclasses import asdict, dataclass
import json
from math import erf, sqrt
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

import boundary_strength_state as strength

CALLER_V2, CALLER_V3 = "v2_region_percentile", "v3_ebmg_gls"
CALLER_MODES = (CALLER_V2, CALLER_V3)
GATE_MODES = ("ebmg", "1d_only")
V3_COLUMNS = ("locus_score", "z_1d", "psi_m", "w_gap", "summit_subbin_bp")
SCHEMA, SCHEMA_VERSION = "ebmg_gls_null_params", 1

# Locked constants, identical for all species.
RESOLUTION = 4_000
PROJECTED = 20_000
SCALES = (32_000, 60_000, 92_000, 120_000, 152_000, 180_000, 212_000, 240_000, 272_000, 300_000)
BANDS = {"small": slice(0, 3), "medium": slice(3, 6), "large": slice(6, 10)}
DIRECTIONS = (-1, 1)
MIN_DETREND_FINITE = 0.80
N_STRATA, NU_0 = 5, 50
MIN_SILENT_BINS = 200
BAND_Z, MIN_BAND_SCALES = 0.5, 2
GAP_ZERO, GAP_RAMP = 0.5, 0.3
PSI_MIN = 0.20
M0_FALLBACK, MIN_NULL_Q99, MIN_TAU_M = 5.0, 1.0, 0.5
R0_LIMITS = (-0.95, 0.99)
PEAK_DISTANCE, PEAK_PROMINENCE, PEAK_HEIGHT = 5, 1.0, 1.5
MIN_SANITY_BINS = 200


def _smoothing_kernel(sigma=1.0, half=2):
    """Mass of a Gaussian in each of the five bins, normalised to 1."""
    edges = (np.arange(-half, half + 2) - 0.5) / sigma
    mass = np.diff([0.5 * (1 + erf(edge / sqrt(2))) for edge in edges])
    return mass / mass.sum()


KERNEL = _smoothing_kernel()


@dataclass(frozen=True)
class ChromInput:
    """One chromosome of one pair on the 4 kb grid; IS arrays are (bins, scales).

    A bin that ICE rejected has no insulation, whatever the IS table says: its rows become NaN here,
    so neither the null fit, nor the flanks of a neighbour, nor the strength of a summit can read it.
    """
    is_a: np.ndarray
    is_b: np.ndarray
    coverage: np.ndarray = None      # log2 relative coverage; NaN marks a bin that ICE rejected
    meltron: np.ndarray = None       # M(x); None when Meltron was not run

    def __post_init__(self):
        if self.coverage is None:
            return
        rejected = ~np.isfinite(self.coverage)
        for name in ("is_a", "is_b"):
            values = np.asarray(getattr(self, name), dtype=float)
            if values.shape[:1] == rejected.shape and rejected.any():    # _raw_tracks reports a wrong shape
                object.__setattr__(self, name, np.where(rejected[:, None], np.nan, values))


@dataclass(frozen=True)
class NullParams:
    """Everything that is estimated, and only from external tuning replicates."""
    coverage_edges: tuple      # 4 inner edges of 5 strata; empty without coverage
    sigma_bs: tuple            # per stratum, then the global value for bins without a stratum
    sigma_is: tuple            # the same, one row per scale
    corr_is: tuple             # scales x scales
    r0: float
    silent_threshold: float    # Q_0.50 of the null M; None without Meltron
    gate: str                  # "meltron", or "none" for psi = 1
    m0: float = None
    tau_m: float = None


@dataclass(frozen=True)
class ChromScores:
    """Dense tracks of one chromosome; two-column arrays hold direction -1, then +1."""
    delta_bs: np.ndarray
    z_bs: np.ndarray
    z_is: np.ndarray
    band_support: np.ndarray   # bins x directions x bands
    w_gap: np.ndarray
    z_raw: np.ndarray          # Z_1D before gap weight and smoothing
    z_1d: np.ndarray           # S_1D_smooth, the track that is searched for peaks
    psi: np.ndarray
    score: np.ndarray          # psi * z_1d
    evaluable: np.ndarray      # the direction rule of boundary_strength_state in A and B


# ── raw tracks ───────────────────────────────────────────────────────────────

def detrend_half_bins(scale_bp):
    return max(2, round(scale_bp / (2 * RESOLUTION)))


def _window_mean(values, start, stop):
    """NaN-aware mean over x+start..x+stop; a bin outside the chromosome counts as missing."""
    n, width = len(values), stop - start + 1
    finite = np.isfinite(values)
    total = np.concatenate([[0.0], np.cumsum(np.where(finite, values, 0.0))])
    count = np.concatenate([[0], np.cumsum(finite)])
    x = np.arange(n)
    low, high = np.clip(x + start, 0, n), np.clip(x + stop + 1, 0, n)
    seen = count[high] - count[low]
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(seen >= MIN_DETREND_FINITE * width - 1e-9, (total[high] - total[low]) / seen, np.nan)


def detrend_is(minus_delta_is, scale_bp):
    """Difference of boxes: the value minus the mean of both flanks, h+1..2h bins away.

    A shift that is constant over the window gives 0, so a broad shift never makes a peak.
    """
    h = detrend_half_bins(scale_bp)
    left, right = _window_mean(minus_delta_is, -2 * h, -h - 1), _window_mean(minus_delta_is, h + 1, 2 * h)
    return minus_delta_is - 0.5 * (left + right)


def _row_medians(values):
    """Median of the finite values per row; sorting puts NaN last."""
    ordered, count = np.sort(values, axis=1), np.isfinite(values).sum(axis=1)
    rows, last = np.arange(len(values)), np.maximum(count, 1)
    middle = 0.5 * (ordered[rows, (last - 1) // 2] + ordered[rows, last // 2])
    return np.where(count > 0, middle, np.nan)


def boundary_strength_track(values, chunk=4096):
    """``boundary_strength_state.boundary_strength`` at every bin, and the finite share of its worse flank.

    Strength is given down to a finite share of 0.5, where the gap weight reaches 0.
    """
    n = len(values)
    bs, share = np.full(n, np.nan), np.zeros(n)
    offsets = np.arange(strength.FLANK_NEAR, strength.FLANK_FAR + 1)
    centre_ok = np.isfinite(values).sum(axis=1) >= strength.MIN_SCALES
    inside = np.arange(strength.FLANK_FAR, n - strength.FLANK_FAR)
    for first in range(0, len(inside), chunk):
        x = inside[first:first + chunk]
        left = values[x[:, None] - offsets].reshape(len(x), -1)
        right = values[x[:, None] + offsets].reshape(len(x), -1)
        share[x] = np.minimum(np.isfinite(left).mean(axis=1), np.isfinite(right).mean(axis=1))
        use = centre_ok[x] & (share[x] > GAP_ZERO)
        flank = _row_medians(np.concatenate([left[use], right[use]], axis=1))
        bs[x[use]] = flank - _row_medians(values[x[use]])
    return bs, share


@dataclass(frozen=True)
class _Raw:
    delta_bs: np.ndarray
    minus_delta_is: np.ndarray
    detrended: np.ndarray
    share: np.ndarray
    evaluable: np.ndarray


def _raw_tracks(chrom):
    a, b = (np.where(np.isfinite(values), values, np.nan) for values in (chrom.is_a, chrom.is_b))
    if a.shape != b.shape or a.ndim != 2 or a.shape[1] != len(SCALES):
        raise ValueError(f"IS arrays must be equally long with {len(SCALES)} scales")
    for name in ("coverage", "meltron"):
        track = getattr(chrom, name)
        if track is not None and np.shape(track) != (len(a),):
            raise ValueError(f"the {name} track does not match the IS bins")
    (bs_a, share_a), (bs_b, share_b) = boundary_strength_track(a), boundary_strength_track(b)
    delta_bs, share, minus = bs_b - bs_a, np.minimum(share_a, share_b), a - b
    evaluable = np.isfinite(delta_bs) & (share >= strength.MIN_FLANK_FINITE)
    detrended = np.column_stack([detrend_is(minus[:, k], scale) for k, scale in enumerate(SCALES)])
    detrended[~np.isfinite(delta_bs)] = np.nan
    return _Raw(delta_bs, minus, detrended, share, evaluable)


def sign_check(raw):
    """Correlation of delta BS with -delta IS over the evaluable bins; it must be positive."""
    use = raw.evaluable & np.isfinite(raw.delta_bs)
    y = _row_medians(raw.minus_delta_is[use])
    x, y = raw.delta_bs[use][np.isfinite(y)], y[np.isfinite(y)]
    if len(x) < MIN_SANITY_BINS or np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return None
    return float(np.corrcoef(x, y)[0, 1])


# ── standardised tracks ──────────────────────────────────────────────────────

def silent_bins(meltron, threshold, n):
    """Bins at or below the null median of M. ``<=``, because that median is often exactly 0."""
    if meltron is None or threshold is None:
        return np.ones(n, dtype=bool)
    return meltron <= threshold


def silent_median(values, silent):
    """Background level of one track; all finite bins when too few of them are silent."""
    finite = np.isfinite(values)
    use = finite & silent
    if use.sum() < MIN_SILENT_BINS:
        use = finite
    return float(np.median(values[use])) if use.any() else 0.0


def _strata(coverage, edges, n):
    """Coverage stratum per bin; N_STRATA is the slot of the global value."""
    if not len(edges):
        return np.full(n, N_STRATA)
    if coverage is None:
        raise ValueError("the null parameters use coverage strata, but this pair has no coverage track")
    return np.where(np.isfinite(coverage), np.searchsorted(edges, coverage, side="right"), N_STRATA)


def _centred(raw, silent):
    tracks = np.column_stack([raw.delta_bs, raw.detrended])
    return tracks - np.array([silent_median(column, silent) for column in tracks.T])


def fuse_bands(z_is, corr):
    """Largest consistent band score per direction, and the bands that are consistent.

    Every available scale has the same weight and the sum is divided by its null standard deviation.
    Inverting the correlation matrix instead gave negative weights to scales with r = 0.98.
    """
    best = np.zeros((len(z_is), 2))
    support = np.zeros((len(z_is), 2, len(BANDS)), dtype=bool)
    corr = np.asarray(corr, dtype=float)
    for number, band in enumerate(BANDS.values()):
        z, r = z_is[:, band], corr[band, band]
        known = np.isfinite(z).astype(float)
        variance = ((known @ r) * known).sum(axis=1)
        total = np.where(np.isfinite(z), z, 0.0).sum(axis=1)
        score = np.divide(total, np.sqrt(np.maximum(variance, 1e-12)), out=np.zeros(len(z)), where=variance > 0)
        for column, d in enumerate(DIRECTIONS):
            with np.errstate(invalid="ignore"):
                support[:, column, number] = (d * z > BAND_Z).sum(axis=1) >= MIN_BAND_SCALES
            best[:, column] = np.maximum(best[:, column], support[:, column, number] * np.maximum(0, d * score))
    return best, support


def gap_weight(share):
    return np.clip((share - GAP_ZERO) / GAP_RAMP, 0.0, 1.0)


def psi_gate(meltron, m0, tau_m):
    """From PSI_MIN without any 2D support to 1; never 0, so a called peak keeps a positive score."""
    exponent = np.clip(-(np.asarray(meltron, dtype=float) - m0) / tau_m, -700, 700)
    return PSI_MIN + (1 - PSI_MIN) / (1 + np.exp(exponent))


def smooth(track):
    return np.convolve(track, KERNEL, mode="same") if len(track) >= len(KERNEL) else np.zeros(len(track))


def _psi(chrom, params, gate_mode, n):
    if gate_mode not in GATE_MODES:
        raise ValueError(f"gate_mode must be one of {', '.join(GATE_MODES)}")
    if gate_mode == "1d_only" or params.gate == "none":
        return np.ones(n)
    if chrom.meltron is None:
        raise ValueError("gate_mode ebmg needs the Meltron tables of this pair; use 1d_only without them")
    return psi_gate(chrom.meltron, params.m0, params.tau_m)


def _score(chrom, raw, params, gate_mode):
    n = len(raw.delta_bs)
    silent = silent_bins(chrom.meltron, params.silent_threshold, n)
    stratum = _strata(chrom.coverage, params.coverage_edges, n)
    sigma = np.column_stack([np.asarray(params.sigma_bs)[stratum], np.asarray(params.sigma_is).T[stratum]])
    z = _centred(raw, silent) / sigma
    z_bs, z_is = z[:, 0], z[:, 1:]
    band, support = fuse_bands(z_is, params.corr_is)
    usable, weight = np.isfinite(z_bs), gap_weight(raw.share)
    positive = np.maximum(0, np.where(usable, z_bs, 0.0)[:, None] * DIRECTIONS)
    z_raw = np.where(usable[:, None], (positive + band) / sqrt(2 * (1 + params.r0)), 0.0)
    z_1d = np.column_stack([smooth(weight * z_raw[:, column]) for column in (0, 1)])
    psi = _psi(chrom, params, gate_mode, n)
    return ChromScores(raw.delta_bs, z_bs, z_is, support, weight, z_raw, z_1d, psi, psi[:, None] * z_1d, raw.evaluable)


def score_chromosome(chrom, params, gate_mode="ebmg"):
    return _score(chrom, _raw_tracks(chrom), params, gate_mode)


# ── peaks ────────────────────────────────────────────────────────────────────

PEAK_COLUMNS = ["chrom", "bin", "caller_direction", "locus_score", "z_1d", "psi_m", "w_gap", "summit_subbin_bp",
                "delta_bs", "support_scale_bands", "support_scales"]


def refine_summit(track, x):
    """Vertex of the parabola through the peak bin and its neighbours, in bins from the bin centre."""
    left, top, right = track[x - 1:x + 2]
    curvature = left - 2 * top + right
    return float(np.clip(0.5 * (left - right) / curvature, -0.5, 0.5)) if curvature < 0 else 0.0


def peaks_of(chrom_name, scores):
    """Peaks per direction. The 2D gate has no part in where a peak is, or whether it is one."""
    rows = []
    for column, d in enumerate(DIRECTIONS):
        track = scores.z_1d[:, column]
        found, _ = find_peaks(track, height=PEAK_HEIGHT, distance=PEAK_DISTANCE, prominence=PEAK_PROMINENCE)
        for x in found:
            bands = [name for name, own in zip(BANDS, scores.band_support[x, column]) if own]
            with np.errstate(invalid="ignore"):
                scales = [scale for scale, own in zip(SCALES, d * scores.z_is[x] > BAND_Z) if own]
            rows.append((chrom_name, int(x), d, scores.score[x, column], track[x], scores.psi[x], scores.w_gap[x],
                         int(round((x + 0.5 + refine_summit(track, x)) * RESOLUTION)), scores.delta_bs[x],
                         ",".join(bands), ",".join(map(str, scales))))
    return pd.DataFrame(rows, columns=PEAK_COLUMNS).sort_values(["bin", "caller_direction"], ignore_index=True)


def call_ebmg_gls_peaks(chroms, params, gate_mode="ebmg"):
    """Peaks of all chromosomes ({name: ChromInput}) and a report: sign check, warnings, evaluable bins."""
    tables, signs, warnings, evaluable = [], {}, [], {}
    if gate_mode == "ebmg" and params.gate == "none":
        warnings.append("the null parameters have no Meltron pool, so psi = 1 and the result is exploratory")
    for name, chrom in chroms.items():
        raw = _raw_tracks(chrom)
        signs[name], evaluable[name] = sign_check(raw), raw.evaluable
        if signs[name] is not None and signs[name] <= 0:
            warnings.append(f"{name}: corr(delta BS, -delta IS) = {signs[name]:.3f}, expected a positive value")
        tables.append(peaks_of(name, _score(chrom, raw, params, gate_mode)))
    filled = [table for table in tables if len(table)]
    peaks = pd.concat(filled, ignore_index=True) if filled else pd.DataFrame(columns=PEAK_COLUMNS)
    return peaks, {"sign_check": signs, "warnings": warnings, "evaluable": evaluable}


def project_to_20kb(calls, chrom_sizes):
    """Best call per (20 kb bin, direction) at its exact bin; nothing leaks into a neighbour.

    ``calls`` needs chrom, summit, delta_bs and locus_score. The direction is the sign of delta_bs.
    Tolerance between replicates belongs to fold 2 of locus_fdr.py alone.
    """
    calls = calls[calls["delta_bs"].notna() & calls["delta_bs"].ne(0)]
    start = calls["summit"].astype("int64") // PROJECTED * PROJECTED
    frame = pd.DataFrame({
        "chrom": calls["chrom"], "start": start,
        "end": np.minimum(start + PROJECTED, calls["chrom"].map(chrom_sizes)).astype("int64"),
        "track": "unified_20kb", "direction": np.where(calls["delta_bs"] > 0, strength.STRENGTHENED, strength.WEAKENED),
        "delta_bs": calls["delta_bs"], "locus_score": calls["locus_score"]})
    ranked = frame.sort_values("locus_score", ascending=False, kind="stable")
    return ranked.drop_duplicates(["chrom", "start", "direction"]).sort_values(["chrom", "start", "direction"], ignore_index=True)


def evaluable_20kb(evaluable, chrom_sizes):
    """20 kb bins with at least one 4 kb bin the direction rule can judge: the units of locus_fdr.py."""
    rows = []
    for chrom, mask in evaluable.items():
        start = np.unique(np.flatnonzero(mask) * RESOLUTION // PROJECTED * PROJECTED)
        end = np.minimum(start + PROJECTED, chrom_sizes[chrom])
        rows.append(pd.DataFrame({"chrom": chrom, "start": start, "end": end}))
    return pd.concat(rows, ignore_index=True)


# ── null parameters ──────────────────────────────────────────────────────────

def _spread(values):
    return 1.4826 * float(np.median(np.abs(values - np.median(values))))


def _stratum_sigmas(values, stratum):
    """MAD per stratum, shrunk toward the global MAD; the last entry is the global one."""
    finite = np.isfinite(values)
    if finite.sum() < MIN_SILENT_BINS:
        raise ValueError(f"only {finite.sum()} null bins with data, {MIN_SILENT_BINS} needed")
    overall = _spread(values[finite])
    if not overall > 0:
        raise ValueError("the null pool has no variation")
    result = []
    for number in range(N_STRATA):
        own = values[finite & (stratum == number)]
        variance = _spread(own) ** 2 if len(own) else 0.0
        result.append(sqrt((NU_0 * overall ** 2 + len(own) * variance) / (NU_0 + len(own))))
    return (*result, overall)


def _gate_parameters(meltron):
    """Gate from the null distribution of M, with a floor for a pool that hardly has any signal."""
    if meltron is None:
        return dict(silent_threshold=None, gate="none"), None, [
            "no external Meltron null pool: psi = 1, use the result as exploratory only"]
    q50, q95, q99, q995 = (float(q) for q in np.quantile(meltron, [.5, .95, .99, .995]))
    warnings, m0, tau_m = [], q99, max(MIN_TAU_M, (q995 - q95) / 2.2)
    if q99 < MIN_NULL_Q99:
        m0 = M0_FALLBACK
        warnings.append(f"null Q_0.99(M) = {q99:.3g} < {MIN_NULL_Q99}: M_0 is set to {M0_FALLBACK}")
    return (dict(silent_threshold=q50, gate="meltron", m0=m0, tau_m=tau_m),
            {"q50": q50, "q95": q95, "q99": q99, "q995": q995}, warnings)


def fit_null_params(pairs):
    """Parameters and diagnostics from external tuning pairs, {pair: {chromosome: ChromInput}}.

    Every chromosome of a pair is centred on its own silent bins, then all bins are pooled.
    """
    items = [chrom for chroms in pairs.values() for chrom in chroms.values()]
    if not items:
        raise ValueError("no tuning pair was given")
    for name in ("coverage", "meltron"):
        if len({getattr(chrom, name) is None for chrom in items}) != 1:
            raise ValueError(f"the {name} track must be given for every tuning pair or for none")
    raws = [_raw_tracks(chrom) for chrom in items]
    used = [raw.evaluable & np.isfinite(raw.delta_bs) for raw in raws]
    if not any(mask.any() for mask in used):
        raise ValueError("the tuning pairs have no evaluable bin")
    pool = lambda name: np.concatenate([getattr(chrom, name)[mask] for chrom, mask in zip(items, used)])
    gate, quantiles, warnings = _gate_parameters(None if items[0].meltron is None else pool("meltron"))
    edges = () if items[0].coverage is None else tuple(
        float(q) for q in np.quantile(pool("coverage"), np.arange(1, N_STRATA) / N_STRATA))
    centred = np.concatenate([
        _centred(raw, silent_bins(chrom.meltron, gate["silent_threshold"], len(mask)))[mask]
        for chrom, raw, mask in zip(items, raws, used)])
    stratum = np.concatenate([_strata(chrom.coverage, edges, len(mask))[mask] for chrom, mask in zip(items, used)])
    sigmas = np.array([_stratum_sigmas(column, stratum) for column in centred.T])
    z = centred / sigmas.T[stratum]
    complete = np.isfinite(z).all(axis=1)
    if complete.sum() < MIN_SILENT_BINS:
        raise ValueError(f"only {complete.sum()} null bins with all scales, {MIN_SILENT_BINS} needed")
    corr = np.corrcoef(z[complete, 1:], rowvar=False)
    band, _ = fuse_bands(z[:, 1:], corr)
    signed = band[:, 1] - band[:, 0]
    raw_r0 = float(np.corrcoef(z[:, 0], signed)[0, 1]) if np.std(signed) > 0 else 0.0
    if not raw_r0 >= R0_LIMITS[0] or raw_r0 > R0_LIMITS[1]:
        warnings.append(f"r_0 = {raw_r0:.3f} was clamped to {R0_LIMITS}")
    signs = {f"{pair}:{name}": None for pair, chroms in pairs.items() for name in chroms}
    signs.update(zip(signs, map(sign_check, raws)))
    warnings += [f"{name}: corr(delta BS, -delta IS) = {value:.3f}, expected a positive value"
                 for name, value in signs.items() if value is not None and value <= 0]
    params = NullParams(edges, tuple(map(float, sigmas[0])), tuple(tuple(map(float, row)) for row in sigmas[1:]),
                        tuple(tuple(map(float, row)) for row in corr), float(np.clip(raw_r0, *R0_LIMITS)), **gate)
    check_params(params)
    return params, {"n_bins": int(len(z)), "r0_raw": raw_r0, "meltron_quantiles": quantiles,
                    "sign_check": signs, "warnings": warnings}


def check_params(params):
    """Refuse parameters that could only come from an edited or broken file."""
    sigma_bs, sigma_is = np.asarray(params.sigma_bs, float), np.asarray(params.sigma_is, float)
    corr = np.asarray(params.corr_is, float)
    sound = (sigma_bs.shape == (N_STRATA + 1,) and sigma_is.shape == (len(SCALES), N_STRATA + 1)
             and np.isfinite(sigma_bs).all() and (sigma_bs > 0).all()
             and np.isfinite(sigma_is).all() and (sigma_is > 0).all()
             and corr.shape == (len(SCALES),) * 2 and np.isfinite(corr).all()
             and np.allclose(corr, corr.T) and np.allclose(np.diag(corr), 1)
             and all(corr[band, band].sum() > 0 for band in BANDS.values())
             and len(params.coverage_edges) in (0, N_STRATA - 1)
             and (np.diff(params.coverage_edges) >= 0).all() and R0_LIMITS[0] <= params.r0 <= R0_LIMITS[1]
             and params.gate in ("meltron", "none"))
    if sound and params.gate == "meltron":
        sound = (all(value is not None and np.isfinite(value)
                     for value in (params.m0, params.tau_m, params.silent_threshold))
                 and params.tau_m >= MIN_TAU_M)
    if not sound:
        raise ValueError("invalid EBMG-GLS null parameters")


def locked_constants():
    """Written into the JSON, so that a file fitted with other constants is refused."""
    return {"resolution_bp": RESOLUTION, "scales_bp": list(SCALES), "n_strata": N_STRATA, "nu_0": NU_0,
            "min_silent_bins": MIN_SILENT_BINS, "min_detrend_finite": MIN_DETREND_FINITE, "band_z": BAND_Z,
            "min_band_scales": MIN_BAND_SCALES, "psi_min": PSI_MIN, "kernel": [float(k) for k in KERNEL],
            "peak_distance": PEAK_DISTANCE, "peak_prominence": PEAK_PROMINENCE, "peak_height": PEAK_HEIGHT}


def load_null_params(path):
    """The frozen parameters and the whole record; another code or schema version is an error."""
    from knn_background import sha256
    record = json.loads(Path(path).read_text())
    if (record.get("schema"), record.get("schema_version")) != (SCHEMA, SCHEMA_VERSION):
        raise ValueError(f"{path} is not a {SCHEMA} file of version {SCHEMA_VERSION}")
    if record.get("pool_role") != "tuning":
        raise ValueError(f"{path}: null parameters must come from tuning pairs")
    if record.get("code_sha256") != sha256(__file__):
        raise ValueError(f"{path} was written by another version of this script; fit again")
    if record.get("constants") != locked_constants():
        raise ValueError(f"{path} was fitted with other constants")
    if not record.get("exclusion_units") or not record.get("sample_ids"):
        raise ValueError(f"{path} does not say which samples it was fitted on")
    params = NullParams(**record["params"])
    check_params(params)
    return params, record


def refuse_overlap(record, units, label):
    """The parameters may not come from an accession of the query or of the S6 calibration."""
    shared = sorted(set(record["exclusion_units"]) & set(units))
    if shared:
        raise ValueError(f"ERROR[TUNING_LEAK] the null parameters were fitted on {label}: {', '.join(shared)}")


# ── configuration ────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class CallerSettings:
    mode: str = CALLER_V2
    null_params_json: str = None
    gate_mode: str = "ebmg"
    write_20kb: bool = False       # let the workflow also write the 20 kb inputs of locus_fdr.py


def parse_caller_settings(config, config_dir="."):
    """is_change.caller_mode and is_change.ebmg_gls; a configuration without them means v2."""
    section = config["is_change"]
    mode, raw = section.get("caller_mode", CALLER_V2), section.get("ebmg_gls")
    if mode not in CALLER_MODES:
        raise ValueError(f"is_change.caller_mode must be one of {', '.join(CALLER_MODES)}")
    if raw is None:
        return CallerSettings(mode)
    if mode != CALLER_V3:
        raise ValueError(f"is_change.ebmg_gls is only valid with caller_mode {CALLER_V3}")
    if not isinstance(raw, Mapping) or not set(raw) <= {"null_params_json", "gate_mode", "write_20kb"}:
        raise ValueError("is_change.ebmg_gls may contain null_params_json, gate_mode and write_20kb only")
    gate_mode, path, write_20kb = raw.get("gate_mode", "ebmg"), raw.get("null_params_json"), raw.get("write_20kb", False)
    if type(write_20kb) is not bool:
        raise ValueError("is_change.ebmg_gls.write_20kb must be true or false")
    if gate_mode not in GATE_MODES:
        raise ValueError(f"is_change.ebmg_gls.gate_mode must be one of {', '.join(GATE_MODES)}")
    return CallerSettings(mode, str((Path(config_dir) / path).resolve()) if path else None, gate_mode, write_20kb)


# ── files ────────────────────────────────────────────────────────────────────

def run_record_path(table):
    """The record beside a table of caller v3: x.tsv and x.tsv.gz both have x.ebmg.json."""
    path = Path(table)
    return (path.with_suffix("") if path.suffix == ".gz" else path).with_suffix(".ebmg.json")


def masked_intervals(chroms):
    """[start, end) in bp of the bins that ICE rejected, so that a reader can repeat the mask."""
    result = {}
    for name, chrom in chroms.items():
        rejected = np.concatenate([[False], ~np.isfinite(chrom.coverage), [False]])
        edges = np.flatnonzero(np.diff(rejected.astype(int))).reshape(-1, 2) * RESOLUTION
        result[name] = edges.tolist()
    return result


def n_bins(size):
    return -(-int(size) // RESOLUTION)


def read_is_arrays(path, chrom_sizes):
    """Pipeline IS table (chrom, viewpoint, IS_distance, IS) as {chrom: (bins, scales)}."""
    table = pd.read_csv(path, sep="\t", usecols=["chrom", "viewpoint", "IS_distance", "IS"], dtype={"chrom": str})
    if table.duplicated(["chrom", "viewpoint", "IS_distance"]).any():
        raise ValueError(f"{path}: duplicate positions")
    if (table["viewpoint"] % RESOLUTION).any() or (table["viewpoint"] < 0).any():
        raise ValueError(f"{path}: viewpoint is not on the 4 kb grid")
    if set(table["IS_distance"]) != set(SCALES):
        raise ValueError(f"{path}: the IS distances must be {', '.join(map(str, SCALES))}")
    result, groups = {}, dict(tuple(table.groupby("chrom")))
    for chrom, size in chrom_sizes.items():
        own = groups.get(chrom)
        if own is None or own["viewpoint"].max() >= size:
            raise ValueError(f"{path}: {chrom} is missing or longer than its chromosome size")
        values = np.full((n_bins(size), len(SCALES)), np.nan)
        values[own["viewpoint"] // RESOLUTION, np.searchsorted(SCALES, own["IS_distance"])] = pd.to_numeric(
            own["IS"], errors="coerce")
        result[chrom] = np.where(np.isfinite(values), values, np.nan)
    return result


def _sample_coverage(paths, chrom_sizes):
    """log2(1 / ICE weight) per bin, relative to the chromosome median; no contact is read."""
    import cooler
    result = {}
    for path in paths:
        bins = cooler.Cooler(str(path)).bins()[["chrom", "start", "weight"]][:]
        for chrom, own in bins.groupby("chrom", observed=True):
            if chrom not in chrom_sizes:
                continue
            if chrom in result:
                raise ValueError(f"two coolers hold {chrom}")
            index = own["start"].to_numpy() // RESOLUTION
            if (own["start"] % RESOLUTION).any() or index.max() >= n_bins(chrom_sizes[chrom]):
                raise ValueError(f"{path}: {chrom} is not a 4 kb matrix of the expected length")
            weight = own["weight"].to_numpy(dtype=float)
            track = np.full(n_bins(chrom_sizes[chrom]), np.nan)
            good = np.isfinite(weight) & (weight > 0)
            track[index[good]] = -np.log2(weight[good])
            result[chrom] = track - np.nanmedian(track) if good.any() else track
    missing = sorted(set(chrom_sizes) - set(result))
    if missing:
        raise ValueError(f"no cooler holds {', '.join(missing)}")
    return result


def pair_coverage(cool_a, cool_b, chrom_sizes):
    """Mean log2 relative coverage of A and B; NaN where either sample has no weight."""
    a, b = (_sample_coverage(paths, chrom_sizes) for paths in (cool_a, cool_b))
    return {chrom: 0.5 * (a[chrom] + b[chrom]) for chrom in chrom_sizes}


def project_meltron(tables, chrom_sizes):
    """M(x): best Meltron score of all windows, of any scale, that cover a 4 kb bin; 0 without one."""
    result = {chrom: np.zeros(n_bins(size)) for chrom, size in chrom_sizes.items()}
    for path in tables:
        table = pd.read_csv(path, sep="\t", usecols=["chrom", "start", "end", "meltron_best_score"],
                            dtype={"chrom": str})
        table["meltron_best_score"] = pd.to_numeric(table["meltron_best_score"], errors="coerce")
        table = table[np.isfinite(table["meltron_best_score"]) & table["chrom"].isin(chrom_sizes)]
        for row in table.itertuples(index=False):
            own = slice(int(row.start) // RESOLUTION, -(-int(row.end) // RESOLUTION))
            np.maximum(result[row.chrom][own], row.meltron_best_score, out=result[row.chrom][own])
    return result


def load_chromosomes(is_a, is_b, cool_a, cool_b, meltron_tables, chrom_sizes):
    """One pair as {chrom: ChromInput}; ``meltron_tables`` may be empty."""
    a, b = read_is_arrays(is_a, chrom_sizes), read_is_arrays(is_b, chrom_sizes)
    coverage = pair_coverage(cool_a, cool_b, chrom_sizes)
    meltron = project_meltron(meltron_tables, chrom_sizes) if meltron_tables else dict.fromkeys(chrom_sizes)
    return {chrom: ChromInput(a[chrom], b[chrom], coverage[chrom], meltron[chrom]) for chrom in chrom_sizes}


def run_fit_null(args):
    """Freeze the parameters of the tuning pairs in one JSON file."""
    from compute_knn_empirical_pvalue import atomic_json
    from knn_background import read_sample_units, sha256
    from locus_fdr import read_chrom_sizes, read_null_pairs
    from thin_cool import git_state, refuse_existing
    refuse_existing([args.out])
    sizes = read_chrom_sizes(args.chrom_sizes)
    registered = read_null_pairs(args.null_pairs, read_sample_units(args.sample_units)).set_index("pair_id")
    columns = ["pair_id", "is_a", "is_b", "cool_a", "cool_b", "meltron_tables"]
    manifest = pd.read_csv(args.manifest, sep="\t", dtype=str, keep_default_na=False)
    if list(manifest.columns) != columns or manifest.empty or manifest["pair_id"].duplicated().any():
        raise ValueError(f"{args.manifest} needs unique pairs and the columns {', '.join(columns)}")
    unknown = sorted(set(manifest["pair_id"]) - set(registered.index))
    if unknown:
        raise ValueError(f"unregistered pairs: {', '.join(unknown)}")
    chosen = registered.loc[manifest["pair_id"]]
    if not chosen["role"].eq("tuning").all():
        wrong = ", ".join(chosen.index[chosen["role"].ne("tuning")])
        raise ValueError(f"ERROR[CALIBRATION_LEAK] only tuning pairs may set the null parameters, not {wrong}")
    folder, pairs, files = Path(args.manifest).resolve().parent, {}, []
    for row in manifest.itertuples(index=False):
        lists = {name: [str(folder / part) for part in getattr(row, name).split(",") if part and part != "NA"]
                 for name in columns[1:]}
        pairs[row.pair_id] = load_chromosomes(lists["is_a"][0], lists["is_b"][0], lists["cool_a"], lists["cool_b"],
                                              lists["meltron_tables"], sizes)
        files += [{"pair_id": row.pair_id, "kind": kind, "path": path, "sha256": sha256(path)}
                  for kind, paths in lists.items() for path in paths]
    params, diagnostics = fit_null_params(pairs)
    atomic_json({
        "schema": SCHEMA, "schema_version": SCHEMA_VERSION, "caller_mode": CALLER_V3, "pool_role": "tuning",
        "code_sha256": sha256(__file__), **git_state(), "constants": locked_constants(), "params": asdict(params),
        "diagnostics": diagnostics, "warnings": diagnostics["warnings"], "chrom_sizes": sizes,
        "pair_ids": manifest["pair_id"].tolist(), "exclusion_units": sorted(chosen["unit"]),
        "sample_ids": sorted([*chosen["sample_a"], *chosen["sample_b"]]), "files": files,
        "null_pairs_sha256": sha256(args.null_pairs), "sample_units_sha256": sha256(args.sample_units)}, args.out)
    for warning in diagnostics["warnings"]:
        print(f"[WARN] {warning}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    fit = commands.add_parser("fit-null", help="freeze the null parameters from external tuning pairs")
    fit.add_argument("--manifest", required=True, help="TSV with pair_id, is_a, is_b, cool_a, cool_b, meltron_tables; "
                     "comma-separated lists, paths relative to the file, NA without Meltron")
    for option in ("--null-pairs", "--sample-units", "--chrom-sizes", "--out"):
        fit.add_argument(option, required=True)
    fit.set_defaults(run=run_fit_null)
    args = parser.parse_args(argv)
    args.run(args)


if __name__ == "__main__":
    main()
