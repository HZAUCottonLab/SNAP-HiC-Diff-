#!/usr/bin/env python3
"""Variance of insulation where the joint mask removed pixels from the diamond (caller v3.2, variants with valid fraction).

Notation: a diamond has rows i and columns j, v is 1 for a bin that is valid in both samples, m(i, j) is the expected contact.
A viewpoint reads S = sum of v_i v_j c_ij and IS = log2(S / valid pixels / chromosome mean). To first order

    var(IS) = c0 + cP * P + cR * R          each normalised to 1 in a full diamond, c0 + cP + cR = the variance there

    c0   noise that all pixels share (a level, a domain); removing pixels does not change it
    P    pixel noise. Poisson: var(c_ij) ~ m_ij, so P = sum(m) over the diamond / sum(m) over its valid pixels. The pixels near
         the diagonal hold most contacts, so a lost pixel counts by its expected contact and not as one of n: P is not 1 / fraction
    R    noise of a whole row or column (ICE weight, local coverage), which is why pixels are correlated. In a uniform diamond with
         the shares a and b of valid rows and columns, R = (1/a + 1/b) / 2 while P = 1/(ab), and (1/a - 1)(1/b - 1) >= 0 gives
         0 <= R - 1 <= (P - 1) / 2, with equality when only rows or only columns are lost

R is therefore nearly a fixed multiple of P and the two cannot be told apart. One number per channel is left, the share
lambda in [0, 1] of the variance that grows like P:

    var(IS) / var(IS in a full diamond) = 1 + lambda * (P - 1)

lambda = 1 is the bound of independent Poisson pixels, lambda = 0 is noise that does not depend on the pixels. It is estimated
from the tuning pairs only, and the same lambda serves the references and the query.

A diamond below MIN_FRACTION is missing in BOTH samples before anything is derived from them. Boundary strength, its flank share,
delta IS, the detrending and the state of a summit all read the masked insulation; nothing reads a diamond that was masked.

Assumed, not measured: m falls as 1 / distance. delta IS has the same P in both samples, because their mask is the same.
"""
from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np
import pandas as pd

import boundary_strength_state as strength
import ebmg_gls_caller as eg
import pair_masked_is as masked_is

# Locked before any result of contract v1.4.0 and unchanged in v1.5.0, see tools.SNAP-HiC-Diff.v3_2_adaptive.valid_fraction.
MIN_FRACTION = 0.64          # 0.8 of the rows times 0.8 of the columns: the share that flanks and detrending windows need already
DECAY = -1.0                 # expected contact ~ distance ** DECAY
FULL = 1.05                  # a diamond with at most 5 % more variance under lambda = 1 counts as full when lambda is estimated
MIN_BINS = eg.MIN_SILENT_BINS       # bins that each of the two groups needs; otherwise lambda is its upper bound 1
CHANNEL_TRACKS = {"bs": [0], "short": [1, 2, 3], "medium": [4, 5, 6], "long": [7, 8, 9, 10]}       # columns: BS, then the ten scales
WIDTHS = tuple(masked_is.half_width(scale) for scale in masked_is.SCALES)


# ── geometry ─────────────────────────────────────────────────────────────────

def _full_mass(w):
    a = np.arange(1, w + 1)
    return float(((a[:, None] + a[None, :]).astype(float) ** DECAY).sum())


@lru_cache(maxsize=256)
def _geometry(packed):
    valid = np.frombuffer(packed, dtype=bool)
    n, widths = len(valid), np.array(WIDTHS)
    share, gain = np.ones((n, len(widths))), np.ones((n, len(widths)))
    if not valid.all():
        distance = np.arange(masked_is.REACH + 1, dtype=float)
        decay = np.where(distance > 0, np.maximum(distance, 1) ** DECAY, 0.0)
        band = np.zeros((n, len(distance)))
        for k in range(min(len(distance), n)):
            band[:n - k, k] = decay[k] * (valid[:n - k] & valid[k:])
        pixels, mass = masked_is.valid_pixels(valid, widths), masked_is.diamond_sums(band, widths)
        for number, w in enumerate(widths):
            y = np.arange(w, n - w)
            y = y[pixels[y, number] < w * w]            # a full diamond keeps exactly 1
            share[y, number] = pixels[y, number] / (w * w)
            with np.errstate(divide="ignore"):
                gain[y, number] = np.maximum(1.0, _full_mass(w) / mass[y, number])
    share.flags.writeable = gain.flags.writeable = False
    return share, gain


def geometry(chrom):
    """(valid share of the pixels, P) per bin and scale. A viewpoint whose diamond leaves the chromosome has no IS at all, and
    a pair without coverage has no mask; both count as full here."""
    n = len(chrom.is_a)
    valid = np.ones(n, dtype=bool) if chrom.coverage is None else np.isfinite(chrom.coverage)
    return _geometry(valid.tobytes())


def _flanks(values, near, far):
    """Mean of the known values near..far bins away on both sides; the value of the bin itself where there is none."""
    n, known, x = len(values), np.isfinite(values), np.arange(len(values))
    total, count = (np.concatenate([[0.0], np.cumsum(part)]) for part in (np.where(known, values, 0.0), known))
    cut = lambda at: np.clip(at, 0, n)
    window = lambda sums: (sums[cut(x - near + 1)] - sums[cut(x - far)]) + (sums[cut(x + far + 1)] - sums[cut(x + near)])
    seen = window(count)
    return np.divide(window(total), seen, out=values.copy(), where=seen > 0)


def _contrast(gain, near, far):
    """P of 'bin minus the mean of both flanks', as the mean of P with the squared weights 1, 1/4, 1/4.

    The bins of one flank count as one: a flank is h = w / 2 bins long, so their diamonds share most of their pixels.
    """
    return np.where(np.isfinite(gain), (gain + 0.5 * _flanks(gain, near, far)) / 1.5, np.nan)


# ── tracks ───────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class View:
    """One chromosome without the diamonds below MIN_FRACTION, and P of its tracks. Columns of a P: BS, then the ten scales."""
    is_a: np.ndarray
    is_b: np.ndarray
    raw: eg._Raw                 # every track recomputed from is_a and is_b above
    gain: np.ndarray             # P of the tracks that are scored: a bin minus its flanks
    step_gain: np.ndarray        # P of the tracks that tau is measured on: BS as above, delta IS of the bin alone
    unscored: np.ndarray         # bins that had a delta BS and lost it


def raw_of(chrom):
    """The raw tracks of a chromosome, computed once. ChromInput is frozen, and a changed copy is another object."""
    if "_raw_once" not in chrom.__dict__:
        object.__setattr__(chrom, "_raw_once", eg._raw_tracks(chrom))
    return chrom.__dict__["_raw_once"]


def view_of(chrom):
    if "_view_once" in chrom.__dict__:
        return chrom.__dict__["_view_once"]
    raw, (share, gain) = raw_of(chrom), geometry(chrom)
    low, is_a, is_b = share < MIN_FRACTION - 1e-9, chrom.is_a, chrom.is_b
    unscored = np.zeros(len(low), dtype=bool)
    if low.any():
        before, gain = raw, np.where(low, np.nan, gain)
        is_a, is_b = (np.where(low, np.nan, values) for values in (is_a, is_b))
        raw = eg._raw_tracks(replace(chrom, is_a=is_a, is_b=is_b))
        unscored = np.isfinite(before.delta_bs) & ~np.isfinite(raw.delta_bs)
    known = np.isfinite(gain)
    centre = np.divide(np.where(known, gain, 0.0).sum(axis=1), known.sum(axis=1), out=np.full(len(gain), np.nan), where=known.any(axis=1))
    half = [eg.detrend_half_bins(scale) for scale in eg.SCALES]
    strength_gain = _contrast(centre, strength.FLANK_NEAR, strength.FLANK_FAR)
    tracks = np.column_stack([strength_gain, *(_contrast(gain[:, k], h + 1, 2 * h) for k, h in enumerate(half))])
    object.__setattr__(chrom, "_view_once", View(is_a, is_b, raw, tracks, np.column_stack([strength_gain, gain]), unscored))
    return chrom.__dict__["_view_once"]


def inflation(gain, shares):
    """Factor of the noise, (bins, 11): sqrt(1 + lambda (P - 1)), exactly 1 in a full diamond and NaN in a masked one."""
    share = np.ones(gain.shape[1])
    for channel, columns in CHANNEL_TRACKS.items():
        share[columns] = shares[channel]
    return np.sqrt(1 + share * (gain - 1))


def corrected(chrom, shares, silent_threshold):
    """Raw tracks whose distance from the background level of the pair is divided by the inflation of their noise.

    The division comes after the detrending. Before it, a broad shift would turn into a dent wherever the mask changes.
    """
    view = view_of(chrom)
    silent, factor = eg.silent_bins(chrom.meltron, silent_threshold, len(view.gain)), inflation(view.gain, shares)

    def shrink(values, own):
        return values - (values - eg.silent_median(values, silent)) * (1 - 1 / own)          # own = 1 returns the value itself
    return replace(view.raw, delta_bs=shrink(view.raw.delta_bs, factor[:, 0]),
                   detrended=np.column_stack([shrink(view.raw.detrended[:, k], factor[:, k + 1]) for k in range(len(eg.SCALES))]))


# ── estimates from the tuning pairs ──────────────────────────────────────────

def share_of_variance(full, reduced, gain):
    """lambda that gives the reduced diamonds the median |z| of the full ones, within [0, 1]. The spread falls with lambda."""
    target, reduced = np.median(np.abs(full)), np.abs(reduced)
    spread = lambda share: np.median(reduced / np.sqrt(1 + share * (gain - 1)))
    if spread(0.0) <= target:
        return 0.0
    if spread(1.0) >= target:
        return 1.0
    low, high = 0.0, 1.0
    for _ in range(20):
        middle = 0.5 * (low + high)
        low, high = (middle, high) if spread(middle) > target else (low, middle)
    return 0.5 * (low + high)


def _pooled(items, raws, params):
    """(centred tracks, coverage stratum, used bins per chromosome) over all tuning chromosomes, as eg.fit_null_params pools them."""
    used = [raw.evaluable & np.isfinite(raw.delta_bs) for raw in raws]
    centred = np.concatenate([eg._centred(raw, eg.silent_bins(chrom.meltron, params.silent_threshold, len(mask)))[mask]
                              for chrom, raw, mask in zip(items, raws, used)])
    stratum = np.concatenate([eg._strata(chrom.coverage, params.coverage_edges, len(mask))[mask] for chrom, mask in zip(items, used)])
    return centred, stratum, used


def fit(pairs, params):
    """(null parameters in corrected units, {"shares", "bins", "warnings"}).

    ``params`` of eg.fit_null_params keep their coverage strata and silent threshold. The spread of the full diamonds is taken per
    stratum, so that low coverage beside a gap is not mistaken for an effect of the lost pixels.
    """
    items = [chrom for chroms in pairs.values() for chrom in chroms.values()]
    views = [view_of(chrom) for chrom in items]
    centred, stratum, used = _pooled(items, [view.raw for view in views], params)
    gain = np.concatenate([view.gain[mask] for view, mask in zip(views, used)])
    shares, bins, warnings = {}, {}, []
    for channel, columns in CHANNEL_TRACKS.items():
        full, reduced, gains = [], [], []
        for column in columns:
            values, own = centred[:, column], gain[:, column]
            known = np.isfinite(values) & np.isfinite(own)
            whole = known & (own <= FULL)
            if whole.sum() < MIN_BINS:
                continue
            z = values / np.array(eg._stratum_sigmas(np.where(whole, values, np.nan), stratum))[stratum]
            full.append(z[whole])
            reduced.append(z[known & ~whole])
            gains.append(own[known & ~whole])
        full, reduced, gains = (np.concatenate(part) if part else np.array([]) for part in (full, reduced, gains))
        enough = min(len(full), len(reduced)) >= MIN_BINS
        shares[channel] = share_of_variance(full, reduced, gains) if enough else 1.0
        bins[channel] = {"full": len(full), "reduced": len(reduced)}
        if not enough:
            warnings.append(f"valid fraction, {channel}: {len(reduced)} reduced and {len(full)} full diamonds, {MIN_BINS} needed: "
                            "lambda is set to its upper bound 1")
    raws = [corrected(chrom, shares, params.silent_threshold) for chrom in items]
    centred, stratum, _ = _pooled(items, raws, params)
    sigmas = np.array([eg._stratum_sigmas(column, stratum) for column in centred.T])
    z = centred / sigmas.T[stratum]
    complete = np.isfinite(z).all(axis=1)
    if complete.sum() < eg.MIN_SILENT_BINS:
        raise ValueError(f"only {complete.sum()} null bins with all scales, {eg.MIN_SILENT_BINS} needed")
    corr = np.corrcoef(z[complete, 1:], rowvar=False)
    band, _ = eg.fuse_bands(z[:, 1:], corr)
    signed = band[:, 1] - band[:, 0]
    r0 = float(np.corrcoef(z[:, 0], signed)[0, 1]) if np.std(signed) > 0 else 0.0
    params = replace(params, sigma_bs=tuple(map(float, sigmas[0])), sigma_is=tuple(tuple(map(float, row)) for row in sigmas[1:]),
                     corr_is=tuple(tuple(map(float, row)) for row in corr), r0=float(np.clip(r0, *eg.R0_LIMITS)))
    eg.check_params(params)
    return params, {"shares": shares, "bins": bins, "warnings": warnings}


# ── calls ────────────────────────────────────────────────────────────────────

def call_peaks(chroms, params, shares):
    """eg.call_ebmg_gls_peaks without the 2D gate, on corrected tracks. delta_bs in the table is the measured one, not the corrected.

    ``evaluable`` is the domain before the mask of low shares, so that the lost bins stay in the denominator of check R6.
    """
    tables, signs, warnings, evaluable = [], {}, [], {}
    for name, chrom in chroms.items():
        raw = view_of(chrom).raw
        signs[name], evaluable[name] = eg.sign_check(raw), raw_of(chrom).evaluable
        if signs[name] is not None and signs[name] <= 0:
            warnings.append(f"{name}: corr(delta BS, -delta IS) = {signs[name]:.3f}, expected a positive value")
        scores = eg._score(chrom, corrected(chrom, shares, params.silent_threshold), params, "1d_only")
        tables.append(eg.peaks_of(name, replace(scores, delta_bs=raw.delta_bs)))
    filled = [table for table in tables if len(table)]
    peaks = pd.concat(filled, ignore_index=True) if filled else pd.DataFrame(columns=eg.PEAK_COLUMNS)
    return peaks, {"sign_check": signs, "warnings": warnings, "evaluable": evaluable}


def record(chroms, shares):
    """What the correction did to one pair."""
    views = {name: view_of(chrom) for name, chrom in chroms.items()}
    low = [(geometry(chrom)[0] < MIN_FRACTION - 1e-9) & np.isfinite(raw_of(chrom).minus_delta_is) for chrom in chroms.values()]
    gains = np.concatenate([view.gain[np.isfinite(view.raw.delta_bs)] for view in views.values()])
    return {"shares": shares, "min_fraction": MIN_FRACTION,
            "masked_diamonds": {str(scale): int(sum(own[:, k].sum() for own in low)) for k, scale in enumerate(eg.SCALES)},
            "bins_without_score": int(sum(view.unscored.sum() for view in views.values())),
            "reduced_share": {channel: float(np.mean(gains[:, columns] > FULL)) if len(gains) else None
                              for channel, columns in CHANNEL_TRACKS.items()}}


def locked_constants():
    return {"min_fraction": MIN_FRACTION, "decay_exponent": DECAY, "full_gain": FULL, "min_bins": MIN_BINS, "flank_weight": 0.5}
