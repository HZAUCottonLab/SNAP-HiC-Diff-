#!/usr/bin/env python3
"""Locus-level FDR of IS-change calls, calibrated on replicate null pairs.

A test unit is one evaluable 20 kb bin in one direction (the sign of delta_bs). Its score is
|delta_bs|, or another positive column named by --score-column (locus_score of caller v3). A unit without a
call has p = 1 and stays in the denominator. The null is every unit of all calibration pairs
(replicate 1 against replicate 2 of one accession), run through the same pipeline as the query.

    single     one fold, BH; may enter the held-out evaluation
    two-fold   both folds must agree; adaFilter (Wang et al. 2022, doi 10.1214/21-AOS2139),
               or BH on max(p1, p2) when the null pairs are not independent enough

Fold 2 supports a unit from the same bin or a direct neighbour with the same sign. Its null goes
through the same window, so the p-values stay comparable. ``calibrate`` fixes the two-fold method
before any query is read; there is no option to choose it.
"""

import argparse
from dataclasses import dataclass
from itertools import combinations, permutations
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
import yaml

from boundary_strength_state import STRENGTHENED, WEAKENED, boundary_strength, evaluable
from compute_knn_empirical_pvalue import atomic_json, atomic_tsv
from knn_background import (
    depth_record_problems, merged_samples, read_depth_table, read_sample_units, sha256, units_for,
)
from thin_cool import git_state, publish, refuse_existing

BIN = 20_000
NATIVE = 4_000
TRACK = "unified_20kb"
DIRECTIONS = (WEAKENED, STRENGTHENED)       # score column 0: delta_bs < 0, column 1: delta_bs > 0
DENSE_COLUMN, EBMG_SCORE = "abs_delta_bs", "locus_score"
IDENTITY_KEYS = ("gate_mode", "null_params_sha256")
ALPHA = 0.05
MIN_PAIRS = 21
RHO_FALLBACK = 0.25
PSEUDO_FALLBACK = 0.10
MAX_R, MAX_SUM_R, MAX_Q = 3, 4, 1.25
LOO_RANK, MIN_LOO_RANK = 100, 20
ROLES = ("tuning", "calibration")
OUTPUT_COLUMNS = [
    "comparison", "chrom", "start", "end", "direction", "score_1", "score_2", "p1", "p2", "p_max", "q", "method",
    "confirmed", "locus_id", "fold2_match_start", "fold2_match_shared", "calling_fold", "scoring_fold",
    "heldout_compatible", "label",
]
REPO = Path(__file__).resolve().parents[1]
CONTRACT = REPO / "docs/benchmark/benchmark_contract.yaml"


@dataclass(frozen=True)
class PairScores:
    """One query fold or one null pair on the 20 kb grid."""
    pair_id: str
    units: dict      # chrom -> bool[n_bins], evaluable bins
    scores: dict     # chrom -> float[n_bins, 2], |delta_bs| by direction, -inf without a call

    @property
    def n_bins(self):
        return int(sum(mask.sum() for mask in self.units.values()))


# ── p- and q-values ──────────────────────────────────────────────────────────

def dilate_within_chrom(scores):
    """Largest score within one bin, along axis 0 of one chromosome; the ends are truncated."""
    out = scores.copy()
    out[1:] = np.maximum(out[1:], scores[:-1])
    out[:-1] = np.maximum(out[:-1], scores[1:])
    return out


def pooled_pvalues(scores, null_sorted, n_null_units):
    """``null_sorted`` holds the called null scores only; ``n_null_units`` counts all, 2 * sum(M_b)."""
    at_least = len(null_sorted) - np.searchsorted(null_sorted, scores, side="left")
    return np.where(_called(scores), (1 + at_least) / (1 + n_null_units), 1.0)


def _called(scores):
    return np.isfinite(scores) & (scores > 0)


def _check_p(*columns):
    for p in columns:
        if p.shape != columns[0].shape or p.ndim != 1:
            raise ValueError("p-value vectors must be one-dimensional and equally long")
        if not ((p > 0) & (p <= 1)).all():
            raise ValueError("p-values must lie in (0, 1]")


def _step_up(sorted_p, multiplier, order):
    rejected = np.searchsorted(sorted_p, sorted_p, side="right")
    raw = multiplier * sorted_p / rejected
    q = np.empty(len(order))
    q[order] = np.minimum(1, np.minimum.accumulate(raw[::-1])[::-1])
    return q


def bh_qvalues(p):
    p = np.asarray(p, dtype=float)
    _check_p(p)
    order = np.argsort(p, kind="stable")
    return _step_up(p[order], len(p), order)


def adafilter_qvalues(p1, p2):
    """BH on max(p1, p2), with the number of tests replaced by #{min(p1, p2) <= t}.

    That count is never below the number of rejections, so it cannot be 0 while a unit exists.
    """
    p1, p2 = np.asarray(p1, dtype=float), np.asarray(p2, dtype=float)
    _check_p(p1, p2)
    low, high = np.minimum(p1, p2), np.maximum(p1, p2)
    order = np.argsort(high, kind="stable")
    t = high[order]
    return _step_up(t, np.searchsorted(np.sort(low), t, side="right"), order)


# ── one and two folds ────────────────────────────────────────────────────────

def _dilated(pair):
    """Fold-2 scores of every bin; a neighbour that is not evaluable has no score to lend."""
    return {chrom: dilate_within_chrom(scores) for chrom, scores in pair.scores.items()}


def _pooled_null(nulls, dilate=False):
    """Sorted called scores of all pairs at their own units, and the number of units."""
    parts = [np.empty(0)]
    for pair in nulls:
        scores = _dilated(pair) if dilate else pair.scores
        parts += [scores[chrom][mask].ravel() for chrom, mask in pair.units.items()]
    pooled = np.concatenate(parts)
    return np.sort(pooled[_called(pooled)]), 2 * sum(pair.n_bins for pair in nulls)


def _unit_table(units):
    """Chromosome, start and direction of every unit, in the order of ``scores[mask].ravel()``."""
    names, starts = [], []
    for chrom, mask in units.items():
        bins = np.flatnonzero(mask)
        names.append(np.repeat(np.array([chrom], dtype=object), 2 * len(bins)))
        starts.append(np.repeat(bins * BIN, 2))
    chrom = np.concatenate(names) if names else np.empty(0, dtype=object)
    start = np.concatenate(starts) if starts else np.empty(0, dtype=np.int64)
    return pd.DataFrame({"chrom": chrom, "start": start.astype(np.int64),
                         "direction": np.tile(np.array(DIRECTIONS, dtype=object), len(start) // 2)})


def _flat(scores, units):
    return np.concatenate([np.empty(0), *(scores[chrom][mask].ravel() for chrom, mask in units.items())])


def _finish(frame, method, n_null_units):
    """Mark the confirmed units and keep those with a call in at least one fold."""
    n_units = len(frame)
    frame["method"] = method
    frame["confirmed"] = frame["q"] <= ALPHA
    called = frame["score_1"].notna() | frame["score_2"].notna()
    frame = frame[called].reset_index(drop=True)
    locus = merge_adjacent_bins(frame[frame["confirmed"]])
    frame["locus_id"] = locus.map("locus_{}".format).reindex(frame.index)
    frame.attrs = {"status": "ok" if n_units else "no_evaluable_units", "M_c": n_units // 2,
                   "n_null_units": n_null_units}
    return frame


def single_fold_locus_fdr(query, nulls):
    """BH over all evaluable units of one fold."""
    null, n_null_units = _pooled_null(nulls)
    frame, scores = _unit_table(query.units), _flat(query.scores, query.units)
    p = pooled_pvalues(scores, null, n_null_units)
    frame["score_1"], frame["score_2"] = np.where(_called(scores), scores, np.nan), np.nan
    frame["p1"], frame["p2"], frame["p_max"], frame["q"] = p, np.nan, p, bh_qvalues(p)
    frame["fold2_match_start"] = pd.array([pd.NA] * len(frame), dtype="Int64")
    frame["fold2_match_shared"] = pd.array([pd.NA] * len(frame), dtype="boolean")
    return _finish(frame, "bh", n_null_units)


def _match_bins(scores, dilated):
    """Bin the window maximum comes from: the bin itself, else the left, else the right neighbour."""
    index = np.broadcast_to(np.arange(len(scores))[:, None], scores.shape)
    left = np.full(scores.shape, -np.inf)
    left[1:] = scores[:-1]
    return np.where(scores == dilated, index, np.where(left == dilated, index - 1, index + 1))


def _common_units(fold1, fold2):
    shapes = [{chrom: len(mask) for chrom, mask in fold.units.items()} for fold in (fold1, fold2)]
    if shapes[0] != shapes[1]:
        raise ValueError("the two folds are not on the same bins")
    return {chrom: mask & fold2.units[chrom] for chrom, mask in fold1.units.items()}


def _two_fold(fold1, fold2, nulls, method):
    units, dilated = _common_units(fold1, fold2), _dilated(fold2)
    (null1, n_null_units), (null2, _) = _pooled_null(nulls), _pooled_null(nulls, dilate=True)
    frame, s1, s2 = _unit_table(units), _flat(fold1.scores, units), _flat(dilated, units)
    p1, p2 = pooled_pvalues(s1, null1, n_null_units), pooled_pvalues(s2, null2, n_null_units)
    high = np.maximum(p1, p2)
    frame["score_1"], frame["score_2"] = np.where(_called(s1), s1, np.nan), np.where(_called(s2), s2, np.nan)
    frame["p1"], frame["p2"], frame["p_max"] = p1, p2, high
    frame["q"] = adafilter_qvalues(p1, p2) if method == "adafilter" else bh_qvalues(high)
    match = _flat({c: _match_bins(fold2.scores[c], dilated[c]) for c in units}, units).astype(np.int64) * BIN
    frame["fold2_match_start"] = pd.Series(match, dtype="Int64").where(_called(s2))
    # One fold-2 peak may support several neighbouring units of fold 1; say where it does.
    supported = _called(s1) & _called(s2)
    shared = frame[supported].duplicated(["chrom", "direction", "fold2_match_start"], keep=False)
    frame["fold2_match_shared"] = shared.reindex(frame.index, fill_value=False).astype("boolean")
    return _finish(frame, method, n_null_units)


def two_fold_adafilter_fdr(fold1, fold2, nulls):
    return _two_fold(fold1, fold2, nulls, "adafilter")


def two_fold_conservative_fdr(fold1, fold2, nulls):
    return _two_fold(fold1, fold2, nulls, "max_p_bh")


def merge_adjacent_bins(frame):
    """Locus number per row: direct neighbours on one chromosome with one direction share it.

    For counting and display only; the FDR statement holds for the units.
    """
    ordered = frame.sort_values(["chrom", "direction", "start"], kind="stable")
    before = ordered[["chrom", "direction", "start"]].shift()
    joined = (ordered["chrom"].eq(before["chrom"]) & ordered["direction"].eq(before["direction"])
              & ordered["start"].eq(before["start"] + BIN))
    return (~joined).cumsum().astype(int).reindex(frame.index)


def _n_loci(frame):
    return int(frame.loc[frame["confirmed"], "locus_id"].nunique())


# ── is adaFilter allowed? ────────────────────────────────────────────────────

def dense_delta_bs(is_a, is_b, chrom_sizes):
    """Largest |BS_B - BS_A| over the evaluable 4 kb positions of every 20 kb bin.

    Not filtered by calls: with called loci only, most bins tie and hide any correlation.
    """
    tables = []
    for path in (is_a, is_b):
        table = pd.read_csv(path, sep="\t", usecols=["chrom", "viewpoint", "IS_distance", "IS"], dtype={"chrom": str})
        if table.duplicated(["chrom", "viewpoint", "IS_distance"]).any():
            raise ValueError(f"{path}: duplicate positions")
        if (table["viewpoint"] % NATIVE).any() or (table["viewpoint"] < 0).any():
            raise ValueError(f"{path}: viewpoint is not on the 4 kb grid")
        tables.append(table)
    scales = [np.unique(table["IS_distance"]) for table in tables]
    if not np.array_equal(*scales):
        raise ValueError("the two IS tables have different scales")
    rows = []
    for chrom, size in chrom_sizes.items():
        arrays = []
        for path, table in zip((is_a, is_b), tables):
            own = table[table["chrom"].eq(chrom)]
            if own.empty or own["viewpoint"].max() >= size:
                raise ValueError(f"{path}: {chrom} is missing or longer than its chromosome size")
            values = np.full((-(-size // NATIVE), len(scales[0])), np.nan)
            values[own["viewpoint"] // NATIVE, np.searchsorted(scales[0], own["IS_distance"])] = own["IS"]
            arrays.append(values)
        a, b = arrays
        best = {}
        for x in range(len(a)):
            if evaluable(a, x) and evaluable(b, x):
                start = x * NATIVE // BIN * BIN
                best[start] = max(best.get(start, 0.0), abs(boundary_strength(b, x) - boundary_strength(a, x)))
        rows += [(chrom, start, value) for start, value in best.items()]
    return pd.DataFrame(rows, columns=["chrom", "start", "abs_delta_bs"])


def dense_ebmg(is_a, is_b, cool_a, cool_b, meltron_tables, null_params_json, gate_mode, chrom_sizes):
    """Largest S_d, over both directions and the evaluable 4 kb positions of every 20 kb bin.

    S_d is the track whose peaks become locus_score, so ``rho`` describes the statistic that enters
    adaFilter. One value per bin, as for |delta_bs|: the two directions of a bin are not independent.
    """
    import ebmg_gls_caller as ebmg
    params, _ = ebmg.load_null_params(null_params_json)
    rows = []
    for chrom, data in ebmg.load_chromosomes(is_a, is_b, cool_a, cool_b, meltron_tables, chrom_sizes).items():
        dense = ebmg.score_chromosome(data, params, gate_mode)
        x = np.flatnonzero(dense.evaluable)
        best = pd.Series(dense.score[x].max(axis=1)).groupby(x * NATIVE // BIN * BIN).max()
        rows.append(pd.DataFrame({"chrom": chrom, "start": best.index, EBMG_SCORE: best.to_numpy()}))
    return pd.concat(rows, ignore_index=True)


def compute_cross_pair_bin_corr(dense_tracks, min_common_bins=1000, column=DENSE_COLUMN):
    """Median Spearman correlation of the dense tracks over all pairs of null pairs.

    ``rho`` is None if any correlation is undefined, which selects the conservative method.
    """
    wide = pd.concat([track.set_index(["chrom", "start"])[column].rename(number)
                      for number, track in enumerate(dense_tracks)], axis=1).to_numpy(dtype=float)
    finite, found = np.isfinite(wide), []
    for i, j in combinations(range(wide.shape[1]), 2):
        common = finite[:, i] & finite[:, j]
        if common.sum() < min_common_bins:
            raise ValueError(f"only {common.sum()} common bins between two null pairs, {min_common_bins} needed")
        a, b = (pd.Series(wide[common, k]).rank().to_numpy() for k in (i, j))
        found.append(np.corrcoef(a, b)[0, 1] if np.ptp(a) and np.ptp(b) else np.nan)
    undefined = int(np.isnan(found).sum())
    usable = bool(found) and not undefined
    q10, rho, q90 = (float(v) for v in np.quantile(found, [.1, .5, .9])) if usable else (None, None, None)
    return {"rho": rho, "q10": q10, "q90": q90, "n_pairs": len(found), "n_undefined": undefined}


def pseudo_two_fold_null_check(nulls, alpha=ALPHA):
    """Share of ordered null pairs (a, b), a as fold 1 and b as fold 2, with any adaFilter hit.

    The other pairs calibrate. The order matters because only fold 2 is dilated.
    """
    if len(nulls) < 3:
        return {"f_pseudo": None, "n_hits": 0, "n_combinations": 0}

    def grid(values):
        return np.concatenate([values[chrom] for chrom in nulls[0].units])
    shape = {chrom: len(mask) for chrom, mask in nulls[0].units.items()}
    if any({chrom: len(mask) for chrom, mask in pair.units.items()} != shape for pair in nulls):
        raise ValueError("the null pairs are not on the same bins")
    units = [grid(pair.units) for pair in nulls]
    total = sum(2 * int(mask.sum()) for mask in units)
    folds = []                       # per fold type: scores, own sorted null, tail counts to subtract from
    for dilate in (False, True):
        scores = [grid(_dilated(pair) if dilate else pair.scores) for pair in nulls]
        own = [np.sort(s[mask][_called(s[mask])]) for s, mask in zip(scores, units)]
        pooled = np.sort(np.concatenate(own))
        folds.append([(s, null, _at_least(pooled, s) - _at_least(null, s)) for s, null in zip(scores, own)])

    def p_values(fold, me, other, n_null_units):
        scores, _, counts = fold[me]
        counts = counts - _at_least(fold[other][1], scores)
        return np.where(_called(scores), (1 + counts) / (1 + n_null_units), 1.0)
    hits = combinations_run = 0
    for a, b in permutations(range(len(nulls)), 2):
        n_null_units = total - 2 * int(units[a].sum()) - 2 * int(units[b].sum())
        both = units[a] & units[b]
        p1 = p_values(folds[0], a, b, n_null_units)[both].ravel()
        p2 = p_values(folds[1], b, a, n_null_units)[both].ravel()
        near = np.minimum(p1, p2) <= alpha          # the others cannot change whether any q <= alpha
        hits += bool((adafilter_qvalues(p1[near], p2[near]) <= alpha).any())
        combinations_run += 1
    return {"f_pseudo": hits / combinations_run, "n_hits": hits, "n_combinations": combinations_run}


def _at_least(null_sorted, scores):
    return len(null_sorted) - np.searchsorted(null_sorted, scores, side="left")


def choose_method(rho, f_pseudo):
    """adaFilter needs independent folds; anything high or unknown selects BH on max(p1, p2)."""
    reasons = []
    for name, value, bad, limit in (
            ("rho", rho, lambda v: v >= RHO_FALLBACK, f">= {RHO_FALLBACK}"),
            ("f_pseudo", f_pseudo, lambda v: v > PSEUDO_FALLBACK, f"> {PSEUDO_FALLBACK}")):
        if value is None or not np.isfinite(value):
            reasons.append(f"{name} could not be computed")
        elif bad(value):
            reasons.append(f"{name}={value:.4g} {limit}")
    return ("max_p_bh" if reasons else "adafilter"), reasons


# ── can the calibration be trusted? ──────────────────────────────────────────

def floor_q(n_bins, n_null_units):
    """q of a single unit that beats the whole null; above alpha, one strong locus can never pass."""
    return 2 * n_bins / (1 + n_null_units)


def loo_calibration_check(nulls, alpha=ALPHA):
    """Score every null pair against the others: few loci may pass, and no pair may be much louder."""
    total = 2 * sum(pair.n_bins for pair in nulls)
    counts, floors, called = {}, {}, {}
    for pair in nulls:
        frame = single_fold_locus_fdr(pair, [other for other in nulls if other is not pair])
        counts[pair.pair_id] = int(merge_adjacent_bins(frame[frame["q"] <= alpha]).nunique())
        floors[pair.pair_id] = floor_q(pair.n_bins, total - 2 * pair.n_bins)
        called[pair.pair_id] = np.sort(frame["score_1"].to_numpy())[::-1]
    rank = min([LOO_RANK, *(len(scores) for scores in called.values())])
    enough = bool(nulls) and rank >= MIN_LOO_RANK
    tails = {name: float(scores[rank - 1]) for name, scores in called.items()} if enough else None
    ratio = max(tails.values()) / float(np.median(list(tails.values()))) if enough else None
    max_r, sum_r = max(counts.values(), default=0), sum(counts.values())
    reasons = [f"{name}={value:.4g} > {limit}" for name, value, limit in
               (("max_R", max_r, MAX_R), ("sum_R", sum_r, MAX_SUM_R), ("Q", ratio, MAX_Q))
               if value is not None and value > limit]
    status = "fail" if reasons else "pass"
    if not enough:
        status = "not_evaluable"
        reasons.append(f"a pair has only {rank} called units, {MIN_LOO_RANK} needed" if nulls else "no null pairs")
    return {"status": status, "reasons": reasons, "R_b": counts, "max_R": max_r, "sum_R": sum_r, "Q": ratio,
            "r": rank, "T_b": tails, "floor_ok": all(value <= alpha for value in floors.values())}


def result_label(role, n_pairs, query_floor, loo, missing_pairs=()):
    """confirmatory, provisional or exploratory, and why it is not confirmatory."""
    reasons = [] if role == "confirmatory" else [f"analysis role is {role}"]
    if n_pairs < MIN_PAIRS:
        reasons.append(f"B={n_pairs} calibration pairs, {MIN_PAIRS} needed")
    if query_floor > ALPHA:
        reasons.append(f"floor q {query_floor:.4g} > {ALPHA} for the query")
    if not loo["floor_ok"]:
        reasons.append(f"floor q > {ALPHA} for a held-out null pair")
    if loo["status"] != "pass":
        reasons.append(f"leave-one-out gate: {loo['status']}" + "".join(f"; {r}" for r in loo.get("reasons", [])))
    if missing_pairs:
        reasons.append(f"calibration pairs left out: {', '.join(missing_pairs)}")
    if role != "confirmatory":
        return "exploratory", reasons
    return ("provisional" if reasons else "confirmatory"), reasons


# ── files ────────────────────────────────────────────────────────────────────

def _read_table(path, columns):
    table = pd.read_csv(path, sep="\t", keep_default_na=False, na_values=["NA"], dtype={"chrom": str})
    missing = [column for column in columns if column not in table.columns]
    if missing:
        raise ValueError(f"{path} missing columns: {', '.join(missing)}")
    return table


def read_chrom_sizes(path):
    table = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1], names=["chrom", "size"], dtype={"chrom": str})
    if table["chrom"].duplicated().any() or not (table["size"] > 0).all():
        raise ValueError(f"{path}: chromosome names must be unique and sizes positive")
    return {chrom: int(size) for chrom, size in zip(table["chrom"], table["size"])}


def load_pair(pair_id, calls_path, evaluable_path, chrom_sizes, score_column=None):
    """Read one unified 20 kb call table and its evaluable bins.

    The direction is the sign of delta_bs, whatever the boundary state says; a call without a
    sign has no direction and no score. With |delta_bs| as the score a bin keeps its strongest call.
    ``score_column`` names another magnitude; then each direction of a bin keeps its own best call,
    because caller v3 searches the two directions separately.
    """
    units = {chrom: np.zeros(-(-size // BIN), dtype=bool) for chrom, size in chrom_sizes.items()}
    scores = {chrom: np.full((len(mask), 2), -np.inf) for chrom, mask in units.items()}
    bed = pd.DataFrame({"chrom": [], "start": [], "end": []})
    if Path(evaluable_path).stat().st_size:
        bed = pd.read_csv(evaluable_path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"],
                          dtype={"chrom": str})
    calls = _read_table(calls_path, ["chrom", "start", "delta_bs", *([score_column] if score_column else [])])
    if "track" in calls and not calls["track"].eq(TRACK).all():
        raise ValueError(f"{calls_path}: every call must be on the {TRACK} track")
    for path, table in ((evaluable_path, bed), (calls_path, calls)):
        unknown = sorted(set(table["chrom"]) - set(chrom_sizes))
        if unknown:
            raise ValueError(f"{path}: chromosomes without a size: {', '.join(unknown)}")
        length = table["chrom"].map(chrom_sizes)
        if len(table) and not ((table["start"] % BIN == 0) & (table["start"] >= 0) & (table["start"] < length)).all():
            raise ValueError(f"{path}: starts must lie on the 20 kb grid of the chromosome")
        if len(table) and "end" in table and not table["end"].eq(np.minimum(table["start"] + BIN, length)).all():
            raise ValueError(f"{path}: every interval must be one 20 kb bin")
    if bed.duplicated(["chrom", "start"]).any():
        raise ValueError(f"{evaluable_path}: duplicate bins")
    for chrom, own in bed.groupby("chrom"):
        units[chrom][own["start"].to_numpy(dtype=np.int64) // BIN] = True
    calls = calls.assign(delta_bs=calls["delta_bs"].astype(float), bin=calls["start"].astype(np.int64) // BIN)
    outside = [not units[chrom][index] for chrom, index in zip(calls["chrom"], calls["bin"])]
    if any(outside):
        first = calls[outside].iloc[0]
        raise ValueError(f"{calls_path}: call at {first['chrom']}:{first['start']} is not in an evaluable bin")
    if np.isinf(calls["delta_bs"]).any():
        raise ValueError(f"{calls_path}: delta_bs must be finite or NA")
    calls = calls[calls["delta_bs"].notna() & calls["delta_bs"].ne(0)]
    if "is_change_type" in calls:
        calls = calls[calls["is_change_type"].ne("broad_shift")]
    size = calls[score_column].astype(float) if score_column else calls["delta_bs"].abs()
    if not (np.isfinite(size) & (size > 0)).all():
        raise ValueError(f"{calls_path}: {score_column} must be positive for every call with a direction")
    calls = calls.assign(size=size, direction=calls["delta_bs"].gt(0)).sort_values(["size", "delta_bs"])
    unit = ["chrom", "bin", "direction"] if score_column else ["chrom", "bin"]
    for row in calls.drop_duplicates(unit, keep="last").itertuples():
        scores[row.chrom][row.bin, int(row.delta_bs > 0)] = row.size
    return PairScores(pair_id, units, scores)


def caller_identity(path, declared):
    """Null parameters and gate behind one table, or None for a table of caller v2.

    The run record beside the table decides. ``declared`` (--null-params-json with --gate-mode) speaks
    for a table without a record and may not contradict one.
    """
    from ebmg_gls_caller import run_record_path
    record_path = run_record_path(path)
    if not record_path.is_file():
        return declared
    record = json.loads(record_path.read_text())
    if sha256(path) not in record.get("outputs", {}).values():
        raise ValueError(f"{record_path} does not describe {path}")
    identity = {key: record.get(key) for key in IDENTITY_KEYS}
    if None in identity.values():
        raise ValueError(f"{record_path} does not name the gate and the null parameters")
    if declared and identity != declared:
        raise ValueError(f"ERROR[CALLER_MISMATCH] {path} was made with {identity}, not {declared}")
    return identity


def common_identity(paths, declared, score_column, expected=None, against="the other tables"):
    """The one identity of all tables; ``expected`` is a tuple that holds that of the calibration."""
    for path in paths:
        own = caller_identity(path, declared)
        if own is None and score_column:
            raise ValueError(f"{path}: --score-column needs the .ebmg.json record beside the table, "
                             "or --null-params-json with --gate-mode")
        if expected is not None and own != expected[0]:
            raise ValueError(f"ERROR[CALLER_MISMATCH] {path} was made with {own}, {against} with {expected[0]}")
        expected = (own,)
    return expected[0]


def _declared_identity(args):
    if bool(args.null_params_json) != bool(args.gate_mode):
        raise ValueError("--null-params-json and --gate-mode belong together")
    return {"gate_mode": args.gate_mode, "null_params_sha256": sha256(args.null_params_json)} if args.gate_mode else None


def read_null_pairs(path, units):
    """The registered replicate pairs, with the accession of each and its role."""
    table = _read_table(path, ["pair_id", "sample_a", "sample_b", "role"])
    if table["pair_id"].duplicated().any() or table["sample_a"].eq(table["sample_b"]).any():
        raise ValueError(f"{path}: pair_id must be unique and a pair needs two samples")
    if not table["role"].isin(ROLES).all():
        raise ValueError(f"{path}: role must be one of {', '.join(ROLES)}")
    accession = [units_for(units, pair) for pair in zip(table["sample_a"], table["sample_b"])]
    if any(len(found) != 1 for found in accession):
        raise ValueError(f"{path}: both samples of a null pair must share one exclusion unit")
    table["unit"] = [found[0] for found in accession]
    if table["unit"].duplicated().any():
        raise ValueError(f"{path}: an exclusion unit may have one null pair only")
    return table


def _depths(args):
    depths = read_depth_table(args.depth_table)
    depths["is_merged"] |= depths.index.isin(merged_samples(args.sample_units))
    return depths


def _depth_problems(depths, samples, target_cis):
    unknown = [sample for sample in samples if sample not in depths.index]
    return ([f"{sample}: missing from the depth table" for sample in unknown]
            + depth_record_problems(depths, [s for s in samples if s not in unknown], target_cis))


def _depth_entries(depths, samples):
    """Cis contacts and thinning error per sample; None where nothing is recorded."""
    entries = {}
    for sample in samples:
        known = sample in depths.index
        record = Path(depths.loc[sample, "depth_json"]) if known and depths.loc[sample, "depth_json"] else None
        entries[sample] = {
            "cis_contacts": float(depths.loc[sample, "cis_contacts"]) if known else None,
            "relative_error": json.loads(record.read_text()).get("relative_error")
            if record and record.is_file() else None}
    return entries


def _contract_version():
    if not CONTRACT.is_file():
        return None
    content = yaml.safe_load(CONTRACT.read_text())
    return content.get("version") or content.get("contract", {}).get("version")


# ── commands ─────────────────────────────────────────────────────────────────

def run_dense_track(args):
    refuse_existing([args.out])
    _publish_track(dense_delta_bs(args.is_a, args.is_b, read_chrom_sizes(args.chrom_sizes)), args.out)


def run_dense_ebmg(args):
    from ebmg_gls_caller import CALLER_V3, run_record_path
    record_path = run_record_path(args.out)
    refuse_existing([args.out, record_path])
    _publish_track(dense_ebmg(args.is_a, args.is_b, args.cool_a, args.cool_b, args.meltron_tables or [],
                              args.null_params_json, args.gate_mode, read_chrom_sizes(args.chrom_sizes)), args.out)
    atomic_json({"caller_mode": CALLER_V3, "gate_mode": args.gate_mode, "null_params_sha256": sha256(args.null_params_json),
                 "outputs": {str(Path(args.out).resolve()): sha256(args.out)}}, record_path)


def _publish_track(track, out):
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=f".{out.name}.") as folder:
        partial = Path(folder) / out.name           # keeps the suffix, which decides the compression
        track.to_csv(partial, sep="\t", index=False)
        publish([(partial, out)])


def run_calibrate(args):
    """Fix the null, the two-fold method and the trust gate for one set of excluded accessions."""
    refuse_existing([args.out])
    sizes, units = read_chrom_sizes(args.chrom_sizes), read_sample_units(args.sample_units)
    pairs = read_null_pairs(args.null_pairs, units).set_index("pair_id")
    manifest = _read_table(args.null_manifest, ["pair_id", "calls", "evaluable", "dense_track"])
    unknown = sorted(set(manifest["pair_id"]) - set(pairs.index))
    if unknown or manifest["pair_id"].duplicated().any():
        raise ValueError(f"{args.null_manifest}: pairs must be registered and unique; unregistered: {unknown}")
    tuning = [name for name in manifest["pair_id"] if pairs.loc[name, "role"] == "tuning"]
    if tuning:
        raise ValueError(f"ERROR[TUNING_LEAK] tuning pairs in the calibration manifest: {', '.join(tuning)}")
    excluded = sorted({name.strip() for name in args.exclude_accessions.split(",") if name.strip()})
    strange = sorted(set(excluded) - set(units.values()))
    if strange:
        raise ValueError(f"unknown exclusion units: {', '.join(strange)}")
    removed = manifest["pair_id"].map(pairs["unit"]).isin(excluded)
    kept = manifest[~removed]
    if kept.empty:
        raise ValueError("no calibration pairs left")
    wanted = pairs[pairs["role"].eq("calibration") & ~pairs["unit"].isin(excluded)]
    samples = [sample for name in kept["pair_id"] for sample in pairs.loc[name, ["sample_a", "sample_b"]]]
    depths = _depths(args)
    problems = _depth_problems(depths, samples, args.target_cis)
    if problems:
        raise ValueError(f"ERROR[DEPTH_SUPPORT] {'; '.join(problems)}")

    dense_column = EBMG_SCORE if args.score_column else DENSE_COLUMN     # rho must describe the score that is tested
    folder, files, nulls, tracks = Path(args.null_manifest).resolve().parent, [], [], []
    identity = common_identity([folder / path for path in (*kept["calls"], *(kept["dense_track"] if args.score_column else ()))],
                               _declared_identity(args), args.score_column)
    for row in kept.itertuples():
        paths = {kind: folder / getattr(row, kind) for kind in ("calls", "evaluable", "dense_track")}
        files += [{"pair_id": row.pair_id, "kind": kind, "path": str(path), "sha256": sha256(path)}
                  for kind, path in paths.items()]
        nulls.append(load_pair(row.pair_id, paths["calls"], paths["evaluable"], sizes, args.score_column))
        tracks.append(_read_table(paths["dense_track"], ["chrom", "start", dense_column]))
    correlation, pseudo = compute_cross_pair_bin_corr(tracks, column=dense_column), pseudo_two_fold_null_check(nulls)
    method, reasons = choose_method(correlation["rho"], pseudo["f_pseudo"])
    atomic_json({
        **git_state(), "code_sha256": sha256(__file__), "contract_version": _contract_version(),
        "score_column": args.score_column, **(identity or dict.fromkeys(IDENTITY_KEYS)), "target_cis": args.target_cis, "chrom_sizes": sizes, "B": len(nulls),
        "calibration_pairs": kept["pair_id"].tolist(), "calibration_units": pairs.loc[kept["pair_id"], "unit"].tolist(),
        "M_b": {pair.pair_id: pair.n_bins for pair in nulls}, "n_null_units": 2 * sum(pair.n_bins for pair in nulls),
        "excluded_units": excluded, "removed_pairs": manifest.loc[removed, "pair_id"].tolist(),
        "missing_pairs": sorted(set(wanted.index) - set(kept["pair_id"])),
        "tuning_units": sorted(pairs.loc[pairs["role"].eq("tuning"), "unit"]),
        "method": method, "fallback_reasons": reasons, "rho": correlation["rho"], "rho_detail": correlation,
        "f_pseudo": pseudo["f_pseudo"], "f_pseudo_detail": pseudo, "loo": loo_calibration_check(nulls),
        "depth": _depth_entries(depths, samples), "files": files,
        "null_pairs_sha256": sha256(args.null_pairs), "sample_units_sha256": sha256(args.sample_units),
    }, args.out)


def _read_calibration(path, sizes, score_column):
    calibration = json.loads(Path(path).read_text())
    if calibration["code_sha256"] != sha256(__file__):
        raise ValueError(f"{path} was written by another version of this script; calibrate again")
    if calibration["chrom_sizes"] != sizes:
        raise ValueError(f"{path} was written for other chromosome sizes")
    if calibration["score_column"] != score_column:
        raise ValueError(f"{path} was calibrated with --score-column {calibration['score_column']}, not {score_column}")
    changed = [entry["path"] for entry in calibration["files"]
               if not Path(entry["path"]).is_file() or sha256(entry["path"]) != entry["sha256"]]
    if changed:
        raise ValueError(f"null files changed since the calibration: {', '.join(changed)}")
    return calibration


def _check_query(args, calibration, state):
    """Refuse what may never be scored; return what else keeps the result from being confirmatory."""
    units = read_sample_units(args.sample_units)
    sides = [units_for(units, side) for side in (args.sample_a, args.sample_b)]
    samples = [*args.sample_a, *args.sample_b]
    if any(len(side) != 1 for side in sides):
        raise ValueError("both folds must compare the same two accessions")
    if len(set(samples)) != len(samples):
        raise ValueError("a sample may be used once only; each fold needs its own replicate")
    accessions = sorted({unit for side in sides for unit in side})
    leaked = sorted(set(accessions) & set(calibration["tuning_units"]))
    confirmatory, problems = args.analysis_role == "confirmatory", []
    if leaked:
        problems.append(f"ERROR[TUNING_LEAK] tuning accessions in the query: {', '.join(leaked)}")
    inside = sorted(set(accessions) & set(calibration["calibration_units"]))
    if inside:
        raise ValueError(f"query accessions are still in the calibration pool: {', '.join(inside)}; exclude them")
    if state["uncommitted_changes"] is not False or calibration["uncommitted_changes"] is not False:
        problems.append("uncommitted changes, or unknown code state, in this run or its calibration")
    depths = _depths(args)
    depth = _depth_problems(depths, samples, calibration["target_cis"])
    if depth:
        problems.append(f"ERROR[DEPTH_SUPPORT] {'; '.join(depth)}")
    if confirmatory and problems:
        raise ValueError("\n".join(problems))
    comparison = f"{sides[0][0]}_vs_{sides[1][0]}"
    return comparison, problems, "leak" if leaked else "pass", _depth_entries(depths, samples)


def run_query(args):
    """Score one comparison; the report is written last, so a table without one is unfinished."""
    table_path, report_path = (Path(f"{args.out_prefix}.locus_fdr.{kind}") for kind in ("tsv", "json"))
    refuse_existing([table_path, report_path])
    two_fold = args.command == "two-fold"
    if not two_fold and args.calling_fold == args.scoring_fold:
        raise ValueError("the calling fold and the scoring fold must differ")
    sizes, state = read_chrom_sizes(args.chrom_sizes), git_state()
    calibration = _read_calibration(args.calibration, sizes, args.score_column)
    own = {key: calibration[key] for key in IDENTITY_KEYS}
    common_identity([args.calls_1, args.calls_2] if two_fold else [args.calls], _declared_identity(args), args.score_column,
                    (own if own["gate_mode"] else None,), "the calibration")
    comparison, problems, tuning_check, depth = _check_query(args, calibration, state)

    files = pd.DataFrame(calibration["files"]).pivot(index="pair_id", columns="kind", values="path")
    nulls = [load_pair(name, files.loc[name, "calls"], files.loc[name, "evaluable"], sizes, args.score_column)
             for name in calibration["calibration_pairs"]]
    if two_fold:
        inputs = [args.calls_1, args.evaluable_1, args.calls_2, args.evaluable_2]
        score = {"adafilter": two_fold_adafilter_fdr, "max_p_bh": two_fold_conservative_fdr}[calibration["method"]]
        folds = [load_pair(name, *own, sizes, args.score_column)
                 for name, own in (("fold1", inputs[:2]), ("fold2", inputs[2:]))]
        frame, swapped = score(*folds, nulls), score(*folds[::-1], nulls)
    else:
        inputs = [args.calls, args.evaluable]
        frame, swapped = single_fold_locus_fdr(load_pair("query", *inputs, sizes, args.score_column), nulls), None
    m_c, n_null_units, status = (frame.attrs[key] for key in ("M_c", "n_null_units", "status"))
    label, reasons = result_label(args.analysis_role, calibration["B"], floor_q(m_c, n_null_units),
                                  calibration["loo"], calibration["missing_pairs"])
    frame["comparison"], frame["label"], frame["heldout_compatible"] = comparison, label, not two_fold
    frame["end"] = np.minimum(frame["start"] + BIN, frame["chrom"].map(sizes).astype(np.int64))
    frame["calling_fold"] = "NA" if two_fold else args.calling_fold
    frame["scoring_fold"] = "NA" if two_fold else args.scoring_fold
    frame = frame[OUTPUT_COLUMNS]
    atomic_tsv(frame.astype(object).where(frame.notna(), "NA"), table_path)
    atomic_json({
        **state, "code_sha256": calibration["code_sha256"], "contract_version": _contract_version(),
        **{key: calibration[key] for key in (
            "calibration_pairs", "B", "M_b", "excluded_units", "missing_pairs", "tuning_units", "target_cis",
            "rho", "f_pseudo", "loo", "score_column", *IDENTITY_KEYS)},
        "n_null_units": n_null_units, "calibration": str(Path(args.calibration).resolve()),
        "calibration_sha256": sha256(args.calibration), "calibration_commit": calibration["commit"],
        "depth": {**calibration["depth"], **depth}, "tuning_check": tuning_check,
        "analysis_role": args.analysis_role, "label": label, "label_reasons": problems + reasons,
        "method": calibration["method"] if two_fold else "bh",
        "fallback_reasons": calibration["fallback_reasons"] if two_fold else [],
        "comparison": comparison, "sample_a": args.sample_a, "sample_b": args.sample_b,
        "inputs": [{"path": str(Path(path).resolve()), "sha256": sha256(path)} for path in inputs],
        "table_sha256": sha256(table_path), "status": status, "heldout_compatible": not two_fold,
        "M_c": m_c, "n_units": 2 * m_c, "alpha": ALPHA,
        "n_confirmed_bins": int(frame["confirmed"].sum()), "n_confirmed_loci": _n_loci(frame),
        "swapped_folds": {"n_confirmed_bins": int(swapped["confirmed"].sum()),
                          "n_confirmed_loci": _n_loci(swapped)} if two_fold else None,
    }, report_path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)

    def command(name, run, text, *options):
        sub = commands.add_parser(name, help=text)
        for option in options:
            sub.add_argument(option, required=True)
        sub.set_defaults(run=run)
        return sub
    command("dense-track", run_dense_track, "uncalled |change of boundary strength| per 20 kb bin of one null pair",
            "--is-a", "--is-b", "--chrom-sizes", "--out")
    dense = command("dense-ebmg", run_dense_ebmg, "uncalled EBMG-GLS score per 20 kb bin of one null pair, needed with --score-column",
                    "--is-a", "--is-b", "--null-params-json", "--chrom-sizes", "--out")
    dense.add_argument("--cool-a", nargs="+", required=True)
    dense.add_argument("--cool-b", nargs="+", required=True)
    dense.add_argument("--meltron-tables", nargs="+")
    dense.add_argument("--gate-mode", choices=("ebmg", "1d_only"), default="ebmg", help="must equal that of the calls")
    shared = ("--sample-units", "--depth-table", "--chrom-sizes")
    calibrate = command("calibrate", run_calibrate, "fix null, method and trust gate before any query is read",
                        "--null-manifest", "--null-pairs", "--exclude-accessions", "--out", *shared)
    calibrate.add_argument("--target-cis", type=int, required=True, help="cis contacts every sample was thinned to")
    query = ("--calibration", "--out-prefix", *shared)
    single = command("single", run_query, "one fold", "--calls", "--evaluable", "--calling-fold", "--scoring-fold", *query)
    double = command("two-fold", run_query, "two independent folds",
                     "--calls-1", "--evaluable-1", "--calls-2", "--evaluable-2", *query)
    for sub, folds in ((single, 1), (double, 2)):
        sub.add_argument("--sample-a", nargs=folds, required=True, help="sample A of each fold")
        sub.add_argument("--sample-b", nargs=folds, required=True, help="sample B of each fold")
        sub.add_argument("--analysis-role", choices=("confirmatory", "exploratory"), required=True)
    for sub in (calibrate, single, double):
        sub.add_argument("--score-column", help="positive score column of the call tables (caller v3: locus_score); "
                         "default |delta_bs|. Calibration and query must use the same one")
        sub.add_argument("--null-params-json", help="caller v3 without .ebmg.json records beside the tables: the null used")
        sub.add_argument("--gate-mode", choices=("ebmg", "1d_only"), help="as above: the gate used")
    args = parser.parse_args(argv)
    args.run(args)


if __name__ == "__main__":
    main()
