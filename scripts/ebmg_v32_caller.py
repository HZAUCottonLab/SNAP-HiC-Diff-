#!/usr/bin/env python3
"""Caller v3.2 (v3_2_adaptive): caller v3.1 on jointly masked insulation, in noise units of the query itself.

    insulation   bilateral_valid_mask of pair_masked_is.py, for tuning pairs and query alike
    tau          one factor per channel (BS and three IS bands): how much noisier the query is than the reference pairs,
                 measured by differences of neighbouring bins in quiet zones far from any boundary, on tracks that do not
                 reach back to one
    fraction     a diamond that lost pixels to the mask has more noise: its sigma grows, or it is masked (valid_fraction.py)
    score        caller v3.1 with every sigma of a channel multiplied by its tau; everything after that is unchanged
    qc_blocked   a pair whose tau is above 3 or cannot be estimated gets no call table at all

Order: z = centred / (sigma * tau), support gate (0.5), band fusion, gap weight, smoothing, peak search, gap mask, t*.
Equal tau in all four channels is NOT a mere rescaling: the support gate and the peak floor are absolute, so calls and
ranks may change. Quiet zones are chosen without the Meltron score, and never from the size of a change.

Variants, one per development arm. A parameter file belongs to one variant, and a call takes the variant from that file.

    lag1                         tau from y[i+1] - y[i]; at least 2000 of them (contract v1.3.0, arm M3)
    second_order                 tau from y[i+1] - 2 y[i] + y[i-1]; the minimum falls with the evaluated part of the genome
    valid_fraction               tau = 1 and never measured; correction for lost pixels
    second_order_valid_fraction  both

Why second order: a smooth change of period L bins enters first differences in proportion to 2 sin(pi/L) and second ones to
4 sin(pi/L)^2, 8 to 12 times less for 200-300 kb. What it cannot do: a change that itself alternates from bin to bin counts
as noise and raises tau, and excess noise that is smooth over many bins is not seen. Like lag1, it compares pairs rightly only
if the noise of query and references has the same autocorrelation. Shared diamonds make that likely, but nothing enforces it: for
AR(1) noise of one variance, rho 0.95 against 0.90 gives tau 0.70 before the floor, and rho 0.80 gives 1.45. The ratio
second_over_first hardly shows this. Record field ``autocorrelation`` does (see autocorrelation_check); it never blocks a pair.

Rules and constants: docs/benchmark/v3_2_adaptive_spec.md, contract v1.5.0.
"""
import argparse
from dataclasses import asdict, dataclass, replace
import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

import boundary_strength_state as strength
import ebmg_gls_caller as eg
import ebmg_v31_caller as v31
import pair_masked_is as masked_is
import valid_fraction

CALLER_V32, CALLER_VERSION = "v3_2_adaptive", "3.2"
CHANNELS = ("bs", "short", "medium", "long")          # long is the band "large" of caller v3
TAU_COLUMNS = tuple(f"tau_{name}" for name in CHANNELS)
V32_COLUMNS = (*v31.V31_COLUMNS, *TAU_COLUMNS)
SCHEMA, SCHEMA_VERSION = "ebmg_v32_null_params", 3
BLOCKED, BLOCKED_EXIT = "qc_blocked", 4

# Locked constants, see tools.SNAP-HiC-Diff.v3_2_adaptive of the contract.
PEAK_BS = 0.1                         # a candidate boundary of one sample: local maximum of BS with at least this height
PEAK_GUARD = 25                       # bins that a quiet bin stays away from one; the reach of the flank
MASK_GUARD = 5                        # bins that a quiet bin stays away from a masked bin
MIN_RUN = 5                           # contiguous quiet bins, 20 kb
BLOCK_BP = 5_000_000
JACKKNIFE_GROUPS = 20
MIN_BLOCKS, MIN_DIFFERENCES = 20, 2_000
MIN_OMEGA = log(1.10)                 # three reference pairs cannot show that pairs differ by less than this
MAX_TAU = 3.0
LAGS = (1, 2, 3, 5, 10)               # bins; of the recorded autocorrelation, which decides nothing
LOW_FRACTION = "LOW_VALID_FRACTION"   # guard reason: caller v3.1 keeps the bin, but it or a bin its score reads lost its diamonds
FLOOR_DIFFERENCES = 500               # second order only: fewer never do, however small the evaluated part of the genome is
GENOME_BP = {"human": 2_875_001_522,  # hg38, chr1-22
             "mouse": 2_462_745_373,  # mm10, chr1-19
             "cotton": 2_297_180_987}  # HC04, A01-A13 and D01-D13


@dataclass(frozen=True)
class Variant:
    order: int                 # of the differences that give tau; 0: tau is 1
    fraction: bool


VARIANTS = {"lag1": Variant(1, False), "second_order": Variant(2, False), "valid_fraction": Variant(0, True),
            "second_order_valid_fraction": Variant(2, True)}


@dataclass(frozen=True)
class Model:
    """Variant, species (for the size of its genome) and the frozen lambda per channel of the valid-fraction correction."""
    variant: str = "lag1"
    species: str = None
    shares: dict = None

    @property
    def order(self):
        return VARIANTS[self.variant].order


def needed_differences(chroms, model):
    """2000 for lag1 and for a whole genome; otherwise 2000 x evaluated bp / genome bp, rounded up, and never below 500.

    The 21 chromosomes of gates R and U1 have 704,106 bins: 2000 x 2,816,424,000 / 2,875,001,522 = 1959.25, so 1960 are needed.

    Evaluated bp are the 4 kb bins of the chromosomes that were given, masked ones included. They do not depend on the data, so
    a poor pair cannot lower its own minimum. The genome is the fixed autosome length of the species, never what was given.
    """
    if model.order != 2:
        return MIN_DIFFERENCES
    if model.species not in GENOME_BP:
        raise ValueError(f"ERROR[GENOME_SIZE] no registered genome length for species {model.species}; known: {', '.join(GENOME_BP)}")
    evaluated = sum(len(chrom.is_a) for chrom in chroms.values()) * eg.RESOLUTION
    share = -(-MIN_DIFFERENCES * evaluated // GENOME_BP[model.species])
    return min(MIN_DIFFERENCES, max(FLOOR_DIFFERENCES, share))


# ── callable bins ────────────────────────────────────────────────────────────

def sides(chrom, model=Model()):
    """(IS of A, IS of B) as the caller reads them: without the diamonds below the minimum share if the variant masks them."""
    if model.shares is None:
        return chrom.is_a, chrom.is_b
    view = valid_fraction.view_of(chrom)
    return view.is_a, view.is_b


def guard_of(chrom, model=Model()):
    """The one guard of tuning pairs, query and benchmark adapter, so that every rate counts the same kind of unit.

    v31.guard_of, minus the bins whose own score, or that of a bin within the smoothing reach (CORE_RADIUS), was lost to the mask of
    low shares. ``evaluable`` keeps the domain before that mask: check R6 has to count those bins as lost.
    """
    guard = v31.guard_of(chrom)
    if model.shares is None:
        return guard
    raw = valid_fraction.view_of(chrom).raw
    lost = guard.eligible & ~(v31.core_ok(np.isfinite(raw.delta_bs)) & raw.evaluable)
    return replace(guard, eligible=guard.eligible & ~lost, reason=np.where(lost, LOW_FRACTION, guard.reason))


# ── quiet zones ──────────────────────────────────────────────────────────────

def _scale_tracks(chrom, params, shares=None):
    """(z, factor), (bins, 11) each: BS and the ten scales in units of sigma, and the noise factor of the lost pixels.

    The bands take -delta IS of the bin itself, without the flank boxes of the detrending. Those reach 2h = 76 bins at 300 kb,
    so a boundary lost far outside PEAK_GUARD would enter and leave them inside a quiet zone and raise tau. The factor follows:
    it is that of the diamond itself, not the average with its flanks. A bin still counts only where the detrended track of every
    scale is finite. The score of the caller keeps the detrended tracks.
    """
    n = len(chrom.is_a)
    view = valid_fraction.view_of(chrom) if shares is not None else None
    raw = view.raw if view else valid_fraction.raw_of(chrom)
    raw = replace(raw, detrended=np.where(np.isfinite(raw.detrended), raw.minus_delta_is, np.nan))
    stratum = eg._strata(chrom.coverage, params.coverage_edges, n)
    sigma = np.column_stack([np.asarray(params.sigma_bs)[stratum], np.asarray(params.sigma_is).T[stratum]])
    z = eg._centred(raw, eg.silent_bins(chrom.meltron, params.silent_threshold, n)) / sigma
    return z, valid_fraction.inflation(view.step_gain, shares) if view else np.ones_like(z)


def _channels(z, params):
    """BS and the sum of each band over its null standard deviation, (rows, 4)."""
    corr = np.asarray(params.corr_is)
    return np.column_stack([z[:, 0], *(z[:, 1:][:, band].sum(axis=1) / sqrt(corr[band, band].sum())
                                       for band in eg.BANDS.values())])


def channel_tracks(chrom, params, shares=None):
    """Signed tracks in units of sigma for BS and the three bands, (bins, 4): the level whose steps give the noise."""
    z, factor = _scale_tracks(chrom, params, shares)
    return _channels(z / factor, params)


FIRST, SECOND = (-1, 1), (1, -2, 1)


def lagged(lag):
    return (-1, *(0,) * (lag - 1), 1)


def differences(tracks, weights, params):
    """sum of weights[k] * y[i + k] per channel, one row per start bin i, from the (z, factor) of _scale_tracks.

    The difference is taken first and then divided by the noise factor of its bins, which count by the square of their weights.
    Dividing first would turn a level into a step wherever the mask changes. This holds for every order and lag.
    """
    z, factor = tracks
    n = max(len(z) - len(weights) + 1, 0)
    used = [(k, weight) for k, weight in enumerate(weights) if weight]
    total = sum(weight * z[k:k + n] for k, weight in used)
    square = sum(weight ** 2 * np.square(factor[k:k + n]) for k, weight in used) / sum(weight ** 2 for _, weight in used)
    return _channels(total / np.sqrt(square), params)


def second_differences(chrom, params, shares=None):
    """y[i+1] - 2 y[i] + y[i-1] per channel, (bins, 4), NaN at both ends."""
    result = np.full((len(chrom.is_a), len(CHANNELS)), np.nan)
    if len(result) > 2:
        result[1:-1] = differences(_scale_tracks(chrom, params, shares), SECOND, params)
    return result


def _distance_to(at, n):
    """Bins from every bin to the nearest one of ``at``; n where there is none."""
    at, x = np.asarray(at, dtype=int), np.arange(n)
    if not len(at):
        return np.full(n, n)
    after = np.searchsorted(at, x)
    return np.minimum(np.abs(at[np.minimum(after, len(at) - 1)] - x), np.abs(x - at[np.maximum(after - 1, 0)]))


def candidate_boundaries(bs):
    return find_peaks(np.where(np.isfinite(bs), bs, -1.0), height=PEAK_BS, distance=eg.PEAK_DISTANCE)[0]


def long_runs(mask, least=MIN_RUN):
    """The mask without its runs of fewer than ``least`` bins."""
    edges = np.flatnonzero(np.diff(np.concatenate([[False], mask, [False]]).astype(int))).reshape(-1, 2)
    result = np.zeros(len(mask), dtype=bool)
    for start, stop in edges:
        result[start:stop] = stop - start >= least
    return result


def quiet_zones(chroms, tracks, model=Model()):
    """{chromosome: mask} of the bins that set tau. The level is one median of max(BS_A, BS_B) for the whole pair."""
    strongest, eligible, far = {}, {}, {}
    for name, chrom in chroms.items():
        n = len(chrom.is_a)
        both = [eg.boundary_strength_track(np.asarray(values, dtype=float))[0] for values in sides(chrom, model)]
        guard = guard_of(chrom, model)
        strongest[name] = np.maximum(*both)
        eligible[name] = guard.eligible & np.isfinite(tracks[name]).all(axis=1) & np.isfinite(strongest[name])
        peaks = np.union1d(*(candidate_boundaries(side) for side in both))
        far[name] = (_distance_to(peaks, n) > PEAK_GUARD) & (_distance_to(np.flatnonzero(guard.masked), n) > MASK_GUARD)
    pooled = np.concatenate([strongest[name][eligible[name]] for name in chroms])
    level = np.median(pooled) if len(pooled) else -np.inf
    return {name: long_runs(eligible[name] & (strongest[name] <= level) & far[name]) for name in chroms}


@dataclass(frozen=True)
class PairScale:
    """Noise of one pair per channel, the variance of its logarithm, and why it could not be measured."""
    scale: tuple
    log_variance: tuple
    quiet_bins: int
    differences: int
    blocks: int
    lag5_over_lag1: tuple           # diagnostic only, never a reason to block a pair
    problems: tuple
    needed: int = None              # minimum number of differences for this pair
    second_over_first: tuple = ()   # second order only: scale of the second over that of the first differences, diagnostic
    level: tuple = ()               # spread of the quiet bins themselves; diagnostic, because broad changes of the query raise it
    autocorrelation: tuple = ()     # per channel, one value per lag of LAGS; diagnostic


def _spread(values):
    return eg._spread(values) if len(values) else float("nan")


def _scales_of(rows):
    """Robust spread per channel; NaN without a row."""
    return np.array([_spread(column) for column in rows.T])


def _all_quiet(mask, width):
    """Start bins of the windows of ``width`` bins that are quiet throughout, and so valid and contiguous."""
    count = np.concatenate([[0], np.cumsum(mask)])
    first = np.arange(max(len(mask) - width + 1, 0))
    return first[count[first + width] - count[first] == width]


def positive(values):
    """Finite and above 0, per value. A scale or a variance of 0 is a degenerate estimate, never a certain one."""
    values = np.array([np.nan if value is None else value for value in np.atleast_1d(values)], dtype=float)
    return np.isfinite(values) & (values > 0)


def measure(chroms, params, model=Model()):
    """Scale of the differences whose bins are all quiet, and so valid and contiguous. A block is 5 Mb of one chromosome."""
    if model.order not in (1, 2):
        raise ValueError(f"variant {model.variant} does not measure tau")
    needed = needed_differences(chroms, model)
    scales = {name: _scale_tracks(chrom, params, model.shares) for name, chrom in chroms.items()}
    tracks = {name: _channels(z / factor, params) for name, (z, factor) in scales.items()}
    quiet = quiet_zones(chroms, tracks, model)
    weights = FIRST if model.order == 1 else SECOND
    steps, blocks, offset = [], [], 0
    for name, mask in quiet.items():
        x = _all_quiet(mask, len(weights))
        steps.append(differences(scales[name], weights, params)[x])
        blocks.append(offset + (x + (len(weights) - 1) // 2) * eg.RESOLUTION // BLOCK_BP)
        offset += len(mask) * eg.RESOLUTION // BLOCK_BP + 1
    steps, blocks = np.concatenate(steps), np.concatenate(blocks)
    lag = {k: _scales_of(np.concatenate([differences(scales[name], lagged(k), params)[_all_quiet(mask, k + 1)]
                                         for name, mask in quiet.items()])) for k in LAGS}
    level = _scales_of(np.concatenate([tracks[name][mask] for name, mask in quiet.items()]))
    own, problems = np.unique(blocks), []
    if len(own) < MIN_BLOCKS:
        problems.append(f"{len(own)} quiet blocks, {MIN_BLOCKS} needed")
    if len(steps) < needed:
        problems.append(f"{len(steps)} quiet differences, {needed} needed")
    scale = _scales_of(steps)
    variance = np.full(len(CHANNELS), np.nan)
    if not problems:
        if not positive(scale).all():
            problems.append("a channel has no finite positive noise scale")
        else:
            group = np.searchsorted(np.cumsum([len(part) for part in np.array_split(own, JACKKNIFE_GROUPS)]),
                                    np.searchsorted(own, blocks), side="right")
            with np.errstate(divide="ignore", invalid="ignore"):
                left = np.log([[_spread(column[group != g]) for column in steps.T] for g in range(JACKKNIFE_GROUPS)])
                left -= left[0]             # so that equal estimates give exactly 0, not the rounding error of their mean
                variance = (JACKKNIFE_GROUPS - 1) / JACKKNIFE_GROUPS * np.square(left - left.mean(axis=0)).sum(axis=0)
            if not positive(variance).all():
                problems.append("the variance of a noise scale is not finite and positive")
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = lag[5] / lag[1]
        rough = () if model.order == 1 else tuple(map(float, scale / lag[1]))
        smooth = np.array([1 - 0.5 * np.square(lag[k] / level) for k in LAGS])
    return PairScale(tuple(map(float, scale)), tuple(map(float, variance)), int(sum(mask.sum() for mask in quiet.values())),
                     len(steps), len(own), tuple(map(float, ratio)), tuple(problems), needed, rough, tuple(map(float, level)),
                     tuple(tuple(map(float, column)) for column in smooth.T))


# ── tau ──────────────────────────────────────────────────────────────────────

def reference_of(measured):
    """Level and spread of the reference pairs per channel, {channel: {...}}, from {pair: PairScale}."""
    unusable = lambda own: [text for text, values in (("a noise scale is not finite and positive", own.scale),
                                                      ("the variance of a noise scale is not finite and positive", own.log_variance))
                            if not positive(values).all()]
    found = {name: list(own.problems) or unusable(own) for name, own in measured.items()}
    blocked = [f"{name}: {'; '.join(problems)}" for name, problems in found.items() if problems]
    if blocked:
        raise ValueError(f"ERROR[REFERENCE_QC] a reference pair has no noise scale: {' | '.join(blocked)}")
    if len(measured) < 2:
        raise ValueError("ERROR[REFERENCE_QC] the noise of the query needs at least two reference pairs")
    result = {}
    for number, channel in enumerate(CHANNELS):
        scales = np.array([own.scale[number] for own in measured.values()])
        variances = [float(own.log_variance[number]) for own in measured.values()]
        noise = float(np.mean(variances))
        result[channel] = {"scales": dict(zip(measured, map(float, scales))), "log_variances": dict(zip(measured, variances)),
                           "centre": float(np.median(scales)), "centre_log_variance": noise / len(scales),
                           "omega2": max(MIN_OMEGA ** 2, float(np.var(np.log(scales), ddof=1)) - noise)}
    return result


def _noise_over_level(measured):
    """Scale of the differences over the spread of the quiet bins, per channel; NaN where either is unknown."""
    if not measured.level:
        return np.full(len(CHANNELS), np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.array(measured.scale) / np.array(measured.level)


def _or_none(values):
    return [float(value) if np.isfinite(value) else None for value in values]


def autocorrelation_check(measured, references):
    """Is the noise of the query as smooth as that of the references? Recorded per channel; it changes no tau and blocks no pair.

    Differences see the variance of the noise only through its autocorrelation: second ones have the variance
    s^2 (6 - 8 rho_1 + 2 rho_2). ``tau_by_smoothness`` is the noise ratio that this factor alone gives at equal s, which is
    (scale / level of the query) / (the same in the references, median). 1 means equal smoothness. ``differs`` marks a factor
    of more than 1.10 either way, the resolution that MIN_OMEGA states for three references.

    Limit: the level of a quiet bin also holds real broad changes. They raise autocorrelation and level together and push the
    factor below 1 although the noise is the same. The check says that the comparison is unsafe, and not why.
    """
    own, result = _noise_over_level(measured), {}
    table = {name: _noise_over_level(pair) for name, pair in references.items()}
    for number, channel in enumerate(CHANNELS):
        others = np.array([values[number] for values in table.values()])
        factor = own[number] / np.median(others) if len(others) else float("nan")
        lags = lambda pair: dict(zip(map(str, LAGS), _or_none(pair.autocorrelation[number]))) if pair.autocorrelation else None
        result[channel] = {"lags_bins": lags(measured), "references": {name: lags(pair) for name, pair in references.items()},
                           "noise_over_level": _or_none([own[number]])[0],
                           "references_noise_over_level": dict(zip(table, _or_none(others))),
                           "tau_by_smoothness": _or_none([factor])[0],
                           "differs": bool(abs(log(factor)) > MIN_OMEGA) if np.isfinite(factor) and factor > 0 else None}
    return result


@dataclass(frozen=True)
class Calibration:
    status: str                # "pass" or "qc_blocked"
    reasons: tuple
    tau: dict                  # {channel: factor >= 1}; None when the pair is blocked
    hat: dict                  # before the floor of 1; NaN where it is unknown
    observed: dict             # noise of the pair / level of the references, before shrinkage
    measured: PairScale

    def record(self, references=None):
        """``references``: {pair: PairScale} of the reference pairs, for the check of the autocorrelation."""
        return {"status": self.status, "reasons": list(self.reasons), "tau": self.tau, "hat_tau": _numbers(self.hat),
                "observed_ratio": _numbers(self.observed), "measured": measured_record(self.measured),
                "autocorrelation": autocorrelation_check(self.measured, references) if references else None}


def _numbers(values):
    return {name: value if np.isfinite(value) else None for name, value in values.items()}


def measured_record(measured):
    own = asdict(measured)
    for name in ("scale", "log_variance", "lag5_over_lag1", "second_over_first", "level"):
        own[name] = _numbers(dict(zip(CHANNELS, own[name]))) or None
    own["autocorrelation"] = {channel: dict(zip(map(str, LAGS), _or_none(values)))
                              for channel, values in zip(CHANNELS, own["autocorrelation"])} or None
    return own


def calibrate_measured(measured, reference):
    """Normal shrinkage of log(noise ratio) toward 0. Only noise above that of the references changes anything."""
    hat, observed, reasons = {}, {}, list(measured.problems)
    for number, channel in enumerate(CHANNELS):
        own, scale, variance = reference[channel], measured.scale[number], measured.log_variance[number]
        usable = not measured.problems and positive([scale, variance]).all()
        observed[channel] = scale / own["centre"] if usable else float("nan")
        hat[channel] = exp(log(observed[channel]) * own["omega2"] / (own["omega2"] + variance + own["centre_log_variance"])) \
            if usable else float("nan")
        if not np.isfinite(hat[channel]):
            reasons += [] if measured.problems else [f"tau_{channel} cannot be estimated"]
        elif hat[channel] > MAX_TAU:
            reasons.append(f"tau_{channel} = {hat[channel]:.3f}, above {MAX_TAU}")
    tau = None if reasons else {channel: max(1.0, value) for channel, value in hat.items()}
    return Calibration(BLOCKED if reasons else "pass", tuple(reasons), tau, hat, observed, measured)


def unmeasured():
    """The calibration of a variant without tau: 1 in every channel, by definition and not by measurement."""
    unknown = (float("nan"),) * len(CHANNELS)
    blank = dict(zip(CHANNELS, unknown))
    return Calibration("pass", (), dict.fromkeys(CHANNELS, 1.0), blank, dict(blank), PairScale(unknown, unknown, 0, 0, 0, unknown, ()))


def calibrate(chroms, params, reference, model=Model()):
    return calibrate_measured(measure(chroms, params, model), reference) if model.order else unmeasured()


def smoothness_of(record):
    """{pair: PairScale} of a parameter file, with what autocorrelation_check reads and nothing else."""
    blank = (float("nan"),) * len(CHANNELS)
    numbers = lambda values: tuple(float("nan") if value is None else value for value in values)
    row = lambda own: numbers(own[channel] for channel in CHANNELS)
    return {name: PairScale(row(own["scale"]), blank, 0, 0, 0, blank, (), level=row(own["level"]),
                            autocorrelation=tuple(numbers(own["autocorrelation"][channel][str(lag)] for lag in LAGS) for channel in CHANNELS))
            for name, own in record["smoothness"].items()}


def scaled(params, tau):
    """The same null parameters with the noise of this pair; caller v3.1 then runs as it is."""
    sigma_is = np.array(params.sigma_is, dtype=float)
    for channel, band in zip(CHANNELS[1:], eg.BANDS.values()):
        sigma_is[band] *= tau[channel]
    return replace(params, sigma_bs=tuple(float(value) * tau["bs"] for value in params.sigma_bs),
                   sigma_is=tuple(tuple(map(float, row)) for row in sigma_is))


def with_tau(table, tau):
    """A loci table of v3.1 with the four factors, the same in every row."""
    return table.assign(**{column: tau[channel] for column, channel in zip(TAU_COLUMNS, CHANNELS)})


# ── null parameters and threshold ────────────────────────────────────────────

def _parameters(pairs, variant="lag1"):
    """Null parameters of v3.1 without the 2D gate; with the correction, its lambda and the spread of the corrected tracks."""
    params, diagnostics = eg.fit_null_params(pairs)
    params = replace(params, gate="none", m0=None, tau_m=None)
    if VARIANTS[variant].fraction:
        params, found = valid_fraction.fit(pairs, params)
        diagnostics = {**diagnostics, "valid_fraction": found, "warnings": [*diagnostics["warnings"], *found["warnings"]]}
    return params, diagnostics


def _model(variant, species, diagnostics):
    return Model(variant, species, diagnostics["valid_fraction"]["shares"] if VARIANTS[variant].fraction else None)


def _references(pairs, params, model):
    """{pair: PairScale} of the tuning pairs; empty for a variant without tau."""
    return {name: measure(chroms, params, model) for name, chroms in pairs.items()} if model.order else {}


def call_peaks(chroms, params, model):
    """The peaks of caller v3.1, on corrected tracks if the variant has the correction."""
    if model.shares is None:
        return eg.call_ebmg_gls_peaks(chroms, params, v31.GATE_MODE)
    return valid_fraction.call_peaks(chroms, params, model.shares)


def tuning_scores(chroms, params, boundary, model):
    """v31.tuning_scores for the variant: same guard, same masked insulation and same units as a call of the query."""
    if model.shares is None:
        return v31.tuning_scores(chroms, params, boundary)
    peaks, _ = call_peaks(chroms, params, model)
    guards = {name: guard_of(chrom, model) for name, chrom in chroms.items()}
    keep = []
    for peak in peaks.itertuples():
        state = strength.summit_state(*sides(chroms[peak.chrom], model), peak.bin, boundary.tau, boundary.delta)
        keep.append(bool(guards[peak.chrom].eligible[peak.bin] and state["direction_evaluable"]
                         and np.sign(state["delta_bs"]) == peak.caller_direction and state["boundary_state"] != "not_at_boundary"))
    called = peaks[np.array(keep, dtype=bool)]
    return v31.TuningScores(v31.best_per_bin(called["chrom"], called["bin"], called["z_1d"]), v31.unit_counts(guards)["eligible_20kb"])


def _scores(name, chroms, params, measured, reference, boundary, model):
    found = calibrate_measured(measured, reference) if model.order else unmeasured()
    if found.status == BLOCKED:
        raise ValueError(f"ERROR[REFERENCE_QC] tuning pair {name} is {BLOCKED}: {'; '.join(found.reasons)}")
    return found, tuning_scores(chroms, scaled(params, found.tau), boundary, model)


def fit(pairs, boundary=strength.BoundaryStrengthSettings(), alpha=v31.ALPHA, variant="lag1", species=None):
    """(params, reference, diagnostics, default call).

    A pair is never its own reference: t_j comes from the sigmas, correlations, r_0, lambda and noise level of the OTHER pairs.
    The null rate of a left-out pair uses a threshold that was set without it at every step.
    """
    if len(pairs) < v31.MIN_TUNING_PAIRS:
        v31.combine_thresholds(dict.fromkeys(pairs, eg.PEAK_HEIGHT))
    params, diagnostics = _parameters(pairs, variant)
    model = _model(variant, species, diagnostics)
    references = _references(pairs, params, model)
    reference = reference_of(references) if model.order else {}
    diagnostics["smoothness"] = {name: {part: measured_record(own)[part] for part in ("scale", "level", "autocorrelation")}
                                 for name, own in references.items()}
    rows, left_out = {}, {}
    for name, chroms in pairs.items():
        others = {other: own for other, own in pairs.items() if other != name}
        reduced, notes = _parameters(others, variant)
        inner_model = _model(variant, species, notes)
        measured = _references(others, reduced, inner_model)
        level = reference_of(measured) if model.order else {}
        mine = measure(chroms, reduced, inner_model) if model.order else None
        found, own = _scores(name, chroms, reduced, mine, level, boundary, inner_model)
        threshold, k = v31.pair_threshold(own, alpha)
        rows[name] = {"t_j": threshold, "k_j": k, "units_20kb": own.units, "candidates_20kb": len(own.scores),
                      "call_rate": None, "calibration": found.record(measured)}
        inner = max(v31.pair_threshold(_scores(other, chrom, reduced, measured.get(other), level, boundary, inner_model)[1], alpha)[0]
                    for other, chrom in others.items())
        left_out[name] = {"call_threshold": inner, "call_rate": v31.call_rate(own, inner)}
        rows[name]["scores"] = own
    threshold, ratio = v31.combine_thresholds({name: row["t_j"] for name, row in rows.items()})
    for row in rows.values():
        row["call_rate"] = v31.call_rate(row.pop("scores"), threshold)
    return params, reference, diagnostics, {"alpha": alpha, "call_threshold": threshold, "max_over_median": ratio,
                                            "pairs": rows, "leave_one_pair_out": left_out}


# ── parameter file ───────────────────────────────────────────────────────────

def locked_constants(variant="lag1"):
    """Those of one variant, so that a file of another variant or of other constants is refused."""
    own = VARIANTS[variant]
    return {"variant": variant, "difference_order": own.order, **v31.locked_constants(),
            "is_mask": {"mode": masked_is.JOINT, **masked_is.rules()}, "channels": list(CHANNELS),
            "peak_bs": PEAK_BS, "peak_guard_bins": PEAK_GUARD, "mask_guard_bins": MASK_GUARD, "min_run_bins": MIN_RUN,
            "block_bp": BLOCK_BP, "jackknife_groups": JACKKNIFE_GROUPS, "min_blocks": MIN_BLOCKS,
            "min_differences": MIN_DIFFERENCES, "min_omega": MIN_OMEGA, "min_tau": 1.0, "max_tau": MAX_TAU,
            **({"floor_differences": FLOOR_DIFFERENCES, "genome_bp": dict(GENOME_BP)} if own.order == 2 else {}),
            **({"valid_fraction": valid_fraction.locked_constants()} if own.fraction else {})}


def code_sha256():
    from knn_background import sha256
    return {Path(path).name: sha256(path) for path in (__file__, v31.__file__, eg.__file__, masked_is.__file__, valid_fraction.__file__)}


def check_noise(path, reference, pairs):
    """Every frozen scale and variance, of each reference pair and of each left-out pair, is finite and positive."""
    values = {}
    for channel in CHANNELS:
        own = reference[channel]
        values.update({f"reference {channel} {name}": own.get(name) for name in ("centre", "centre_log_variance", "omega2")})
        for kind in ("scales", "log_variances"):
            if set(own.get(kind) or {}) != set(pairs):
                raise ValueError(f"ERROR[NOISE_SCALE] {path}: reference {channel} {kind} do not name every tuning pair")
            values.update({f"reference {channel} {kind} {name}": value for name, value in own[kind].items()})
        for name, pair in pairs.items():
            for kind in ("scale", "log_variance"):
                values[f"{name} {kind} {channel}"] = pair["calibration"]["measured"][kind][channel]
    wrong = [name for name, value in values.items() if not positive(value).all()]
    if wrong:
        raise ValueError(f"ERROR[NOISE_SCALE] {path}: not finite and positive: {', '.join(wrong)}")


def model_of(record):
    """The variant of a parameter file, with the lambda that it froze."""
    return Model(record["variant"], record["match"]["species"], (record["valid_fraction"] or {}).get("shares"))


def load_null_params(path):
    """The frozen parameters and the whole record, after every check that caller v3.1 makes on its own file."""
    record = json.loads(Path(path).read_text())
    if (record.get("schema"), record.get("schema_version")) != (SCHEMA, SCHEMA_VERSION):
        raise ValueError(f"{path} is not a {SCHEMA} file of version {SCHEMA_VERSION}")
    if record.get("pool_role") != "tuning" or not record.get("exclusion_units") or not record.get("sample_ids"):
        raise ValueError(f"{path}: null parameters must come from tuning pairs that are named")
    if record.get("code_sha256") != code_sha256():
        raise ValueError(f"{path} was written by another version of the caller; fit again")
    variant = record.get("variant")
    if variant not in VARIANTS:
        raise ValueError(f"{path} does not name a variant of {CALLER_V32}: {', '.join(VARIANTS)}")
    if record.get("constants") != locked_constants(variant):
        raise ValueError(f"{path} was fitted with other constants")
    match, protocols = record["match"], record.get("tuning_protocols")
    if not protocols or len(protocols) != 1 or record.get("target_protocol") != match["protocol"]:
        raise ValueError(f"{path} does not say which protocols it was fitted on and for")
    v31.target_kind({"species": match["species"], "protocol": protocols[0]}, match["protocol"], record.get("cross_protocol_waiver"))
    params = eg.NullParams(**record["params"])
    eg.check_params(params)
    default = record["default_call"]
    threshold, ratio = v31.combine_thresholds({name: own["t_j"] for name, own in default["pairs"].items()})
    reference = record["reference"]
    if set(reference) != (set(CHANNELS) if VARIANTS[variant].order else set()):
        raise ValueError(f"{path} has other channels")
    if reference:
        check_noise(path, reference, default["pairs"])
    if set(record.get("smoothness") or {}) != (set(default["pairs"]) if VARIANTS[variant].order else set()):
        raise ValueError(f"{path} does not state the autocorrelation of every tuning pair")
    shares = (record.get("valid_fraction") or {}).get("shares")
    if VARIANTS[variant].fraction != (shares is not None) or shares is not None and not (
            set(shares) == set(CHANNELS) and all(isinstance(value, (int, float)) and 0 <= value <= 1 for value in shares.values())):
        raise ValueError(f"{path}: the valid-fraction correction needs one lambda from 0 to 1 per channel, and only variants with it have one")
    sound = (params.gate == "none" and v31.location_source(params) == match["location_source"]
             and np.allclose([threshold, ratio], [default["call_threshold"], default["max_over_median"]], rtol=1e-12)
             and all(own["omega2"] >= MIN_OMEGA ** 2 - 1e-15
                     and np.isclose(own["centre"], np.median(list(own["scales"].values())), rtol=1e-12)
                     and np.isclose(own["centre_log_variance"], np.mean(list(own["log_variances"].values())) / len(default["pairs"]),
                                    rtol=1e-12, atol=0)
                     for own in reference.values()))
    if not sound:
        raise ValueError(f"{path} contradicts itself")
    return params, record


def run_fit_null(args):
    from compute_knn_empirical_pvalue import atomic_json
    from knn_background import read_sample_units, sha256
    from locus_fdr import read_chrom_sizes, read_null_pairs
    from thin_cool import git_state, refuse_existing
    refuse_existing([args.out])
    if args.target_cis <= 0:
        raise ValueError("--target-cis must be positive")
    sizes = read_chrom_sizes(args.chrom_sizes)
    registered = read_null_pairs(args.null_pairs, read_sample_units(args.sample_units)).set_index("pair_id")
    columns = ["pair_id", "is_a", "is_b", "cool_a", "cool_b", "meltron_tables"]
    manifest = pd.read_csv(args.manifest, sep="\t", dtype=str, keep_default_na=False)
    if list(manifest.columns) != columns or manifest["pair_id"].duplicated().any():
        raise ValueError(f"{args.manifest} needs unique pairs and the columns {', '.join(columns)}")
    unknown = sorted(set(manifest["pair_id"]) - set(registered.index))
    if unknown:
        raise ValueError(f"unregistered pairs: {', '.join(unknown)}")
    chosen = registered.loc[manifest["pair_id"]]
    if not chosen["role"].eq("tuning").all():
        raise ValueError("ERROR[CALIBRATION_LEAK] only tuning pairs may set the null parameters, not "
                         + ", ".join(chosen.index[chosen["role"].ne("tuning")]))
    if len(manifest) < v31.MIN_TUNING_PAIRS:
        raise ValueError(f"ERROR[TUNING_PAIRS] {len(manifest)} tuning pairs, at least {v31.MIN_TUNING_PAIRS} are needed")
    samples = sorted([*chosen["sample_a"], *chosen["sample_b"]])
    tuning = v31.sample_kind(args.sample_units, samples)
    kind = v31.target_kind(tuning, args.target_protocol, args.cross_protocol_waiver)
    folder, pairs, files, masks = Path(args.manifest).resolve().parent, {}, [], {}
    for row in manifest.itertuples(index=False):
        own = {name: [str(folder / part) for part in getattr(row, name).split(",") if part and part != "NA"] for name in columns[1:]}
        if len(own["is_a"]) != 1 or len(own["is_b"]) != 1 or not own["meltron_tables"]:
            raise ValueError(f"{row.pair_id} needs one insulation table per side and its Meltron tables")
        masks[row.pair_id] = masked_is.require_joint(own["is_a"][0], own["is_b"][0], own["cool_a"], own["cool_b"], pair=row.pair_id,
                                                     samples=tuple(chosen.loc[row.pair_id, ["sample_a", "sample_b"]]), chroms=sizes)
        files += [{"pair_id": row.pair_id, "kind": name, "path": path, "sha256": sha256(path)}
                  for name, paths in own.items() for path in paths]
        pairs[row.pair_id] = own
    v31.admit(json.loads(Path(args.pair_qc).read_text()), {
        name: {side: [own["sha256"] for own in files if (own["pair_id"], own["kind"]) == (name, f"cool_{side}")]
               for side in "ab"} for name in pairs})
    pairs = {name: eg.load_chromosomes(own["is_a"][0], own["is_b"][0], own["cool_a"], own["cool_b"],
                                       own["meltron_tables"], sizes) for name, own in pairs.items()}
    boundary = strength.BoundaryStrengthSettings()
    params, reference, diagnostics, default = fit(pairs, boundary, variant=args.variant, species=kind["species"])
    warnings = [text for text in diagnostics["warnings"] if "M_0" not in text]
    atomic_json({
        "schema": SCHEMA, "schema_version": SCHEMA_VERSION, "caller_mode": CALLER_V32, "pool_role": "tuning",
        "variant": args.variant, "code_sha256": code_sha256(), **git_state(), "constants": locked_constants(args.variant), "params": asdict(params),
        "reference": reference, "valid_fraction": diagnostics.pop("valid_fraction", None), "smoothness": diagnostics.pop("smoothness"), "is_mask": masks,
        "match": v31.match_key(kind["species"], kind["protocol"], args.target_cis, v31.location_source(params), boundary),
        "cross_protocol_waiver": args.cross_protocol_waiver, "tuning_protocols": [tuning["protocol"]],
        "target_protocol": kind["protocol"], "default_call": default, "diagnostics": diagnostics, "warnings": warnings,
        "chrom_sizes": sizes, "pair_ids": list(pairs), "exclusion_units": sorted(chosen["unit"]), "sample_ids": samples,
        "files": files, "pair_qc_sha256": sha256(args.pair_qc), "null_pairs_sha256": sha256(args.null_pairs),
        "sample_units_sha256": sha256(args.sample_units)}, args.out)
    print(f"t* = {default['call_threshold']:.4f}, max/median {default['max_over_median']:.3f}")
    for warning in warnings:
        print(f"[WARN] {warning}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    command = parser.add_subparsers(dest="command", required=True).add_parser(
        "fit-null", help="freeze null parameters, reference noise and t* from external tuning pairs")
    for option in ("--manifest", "--null-pairs", "--sample-units", "--chrom-sizes", "--out", "--pair-qc"):
        command.add_argument(option, required=True)
    command.add_argument("--variant", required=True, choices=list(VARIANTS), help="see above; there is no default")
    command.add_argument("--target-cis", required=True, type=int, help="D*, the cis contacts every sample was thinned to")
    command.add_argument("--target-protocol", help="protocol of the query; default: that of the tuning pairs")
    command.add_argument("--cross-protocol-waiver", metavar="ID", help="as in ebmg_v31_caller.py")
    command.set_defaults(run=run_fit_null)
    args = parser.parse_args(argv)
    args.run(args)


if __name__ == "__main__":
    main()
