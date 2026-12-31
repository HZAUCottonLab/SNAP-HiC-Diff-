#!/usr/bin/env python3
"""Operating points, endpoints E1 to E4 and the frozen summary table.

There is no composite score. Every expected cell appears in the summary; a cell without a
result carries its recorded failure instead of a number.
"""
import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from benchmark.contract import load_contract
from benchmark.resampling import block_labels, bootstrap_mean, bootstrap_ratio
from benchmark.schema import CELL_KEY, STRENGTHENED, WEAKENED, missing_cells, read_table, write_table

SUMMARY_COLUMNS = CELL_KEY + ["endpoint", "metric", "operating_point", "value", "ci_low", "ci_high", "n",
                              "outcome", "reason"]
ENDPOINTS = ("E1", "E2", "E3", "E4", "A1", "A3", "A4", "A5", "A7", "A8")


# ── operating points ─────────────────────────────────────────────────────────

def operating_sets(calls, top_k=None, threshold=None):
    """Matched Top-K, equal-FPR and unfiltered sets of one ranked table.

    Top-K and unfiltered use the calls of the tool; the equal-FPR set replaces the default
    threshold, so it is taken from every scored candidate. A short list is flagged, never padded.
    """
    default = calls[calls["called_default"]].sort_values("rank")
    result = {"unfiltered": (default, {"n": len(default)})}
    if top_k is not None:
        chosen = default.head(top_k)
        result[f"top_{top_k}"] = (chosen, {"n": len(chosen), "requested": top_k, "shortage": len(chosen) < top_k})
    if threshold is not None:
        chosen = calls[calls["score"] >= threshold].sort_values("rank") if np.isfinite(threshold) else calls.iloc[:0]
        result["equal_fpr"] = (chosen, {"n": len(chosen), "threshold": threshold})
    return result


def min_n(tables):
    """Smallest number of calls among boundary-primary tools; the ablation and CHESS do not count."""
    tools = load_contract()["tools"]
    counts = [int(table["called_default"].sum()) for tool, table in tables.items()
              if tool in tools and "min_N" not in tools[tool].get("excluded_from", [])
              and any(str(track).startswith("boundary_primary") for track in tools[tool]["enters"])]
    if not counts:
        raise ValueError("no boundary-primary tool among the tables")
    return min(counts)


# ── E1 and equal FPR ─────────────────────────────────────────────────────────

def null_rate(calls, n_evaluable):
    """E1: default calls per evaluable unit of one null pair, with the nominal 0.05 rate when p exists."""
    if n_evaluable <= 0:
        raise ValueError("a null pair has no evaluable unit")
    count, pvalues = int(calls["called_default"].sum()), calls["pvalue"].dropna()
    nominal = float((pvalues <= 0.05).mean()) if len(pvalues) else np.nan
    return {"null_calls": count, "evaluable": n_evaluable, "FDP_null": count / n_evaluable,
            "p_le_0.05": nominal, "fails": bool(nominal > 0.10)}


def _fpr(pair, threshold):
    scores, n_evaluable = pair
    return (np.asarray(scores) >= threshold).sum() / n_evaluable


def equal_fpr_threshold(null_pairs, target):
    """Smallest score threshold whose mean null call rate is at most ``target``.

    ``null_pairs`` maps a pair to (scores, evaluable 20 kb bins). NaN means that the tool cannot
    reach the target, which happens when its best null scores are tied.
    """
    candidates = np.unique(np.concatenate([np.asarray(scores, float) for scores, _ in null_pairs.values()]))
    if not len(candidates):
        return -np.inf  # no null call at any threshold
    low, high = 0, len(candidates)
    while low < high:  # the mean rate never rises with the threshold
        middle = (low + high) // 2
        if np.mean([_fpr(pair, candidates[middle]) for pair in null_pairs.values()]) <= target:
            high = middle
        else:
            low = middle + 1
    return float(candidates[low]) if low < len(candidates) else np.nan


def calibrate_equal_fpr(null_pairs, target=None):
    """Threshold from all null pairs plus the leave-one-pair-out achieved rates."""
    target = load_contract()["operating_points"]["equal_fpr"]["primary_target"] if target is None else target
    threshold, achieved = equal_fpr_threshold(null_pairs, target), {}
    if len(null_pairs) > 1:
        for name, pair in null_pairs.items():
            held_in = equal_fpr_threshold({key: value for key, value in null_pairs.items() if key != name}, target)
            achieved[name] = float(_fpr(pair, held_in)) if not np.isnan(held_in) else np.nan
    rates = np.array(list(achieved.values()), float)
    known = np.isfinite(rates).any()
    return {"target": target, "threshold": threshold, "eligible": not np.isnan(threshold), "held_out_fpr": achieved,
            "held_out_mean": float(np.nanmean(rates)) if known else np.nan,
            "held_out_min": float(np.nanmin(rates)) if known else np.nan,
            "held_out_max": float(np.nanmax(rates)) if known else np.nan}


def transfer_threshold(calibration, null_context, test_context):
    """A null threshold is only valid for the same tool, species and protocol at matched cis depth."""
    for name in ("tool", "track", "species", "protocol"):
        if null_context[name] != test_context[name]:
            raise ValueError(f"equal-FPR threshold of {null_context[name]} cannot be used for {test_context[name]}")
    depths = null_context["cis_contacts"], test_context["cis_contacts"]
    limit = load_contract()["samples"]["depth_matching"]["max_cis_depth_ratio"]
    if max(depths) / min(depths) > limit:
        raise ValueError(f"null and test differ in cis depth by more than {limit}")
    return calibration["threshold"]


# ── E2 and peak support ──────────────────────────────────────────────────────

def direction_consistency(calls, chrom_sizes, background=None):
    """E2: weakened or lost share of directional boundary calls minus the matched background share."""
    if len(calls) and calls["tool"].iloc[0] in _excluded_from("direction_consistency"):
        raise ValueError("this tool has no boundary direction")
    directional = calls[calls["direction"].isin([WEAKENED, STRENGTHENED])]
    weakened = directional["direction"].eq(WEAKENED).to_numpy(float)
    blocks = block_labels(directional["chrom"], directional["point_bp"], chrom_sizes)
    result = {**bootstrap_mean(weakened, blocks), "n_unresolved": len(calls) - len(directional),
              "background": np.nan, "minus_background": np.nan}
    if background is not None:
        control = pd.Series(background)
        control = control[control.isin([WEAKENED, STRENGTHENED])]
        if len(control):
            result["background"] = float(control.eq(WEAKENED).mean())
            result["minus_background"] = result["value"] - result["background"]
    return result


def _excluded_from(name):
    return {tool for tool, spec in load_contract()["tools"].items() if name in spec.get("excluded_from", [])}


def near_peaks(points, peaks, tolerance):
    """Whether each (chrom, point_bp) lies within ``tolerance`` of a peak interval."""
    result = np.zeros(len(points), dtype=bool)
    chroms, positions = points["chrom"].to_numpy(), points["point_bp"].to_numpy()
    for chrom, group in peaks.groupby("chrom"):
        group = group.sort_values("start")
        starts, reach = group["start"].to_numpy(), np.maximum.accumulate(group["end"].to_numpy())
        here = np.flatnonzero(chroms == chrom)
        index = np.searchsorted(starts, positions[here] + tolerance, side="right") - 1
        result[here] = (index >= 0) & (reach[index.clip(0)] > positions[here] - tolerance)
    return result


def average_precision(labels, scores):
    """Step sum of the precision-recall curve over the unique scores, as average_precision_score of scikit-learn.

    A group of tied scores enters as one threshold: sum of (recall_g - recall_(g-1)) * precision_g. Infinite scores are
    ordinary values here, so all boundaries without a call (-inf) are one last group and their file order cannot matter.
    """
    labels, scores = np.asarray(labels, bool), np.asarray(scores, float)
    if labels.shape != scores.shape or labels.ndim != 1:
        raise ValueError("labels and scores must be two vectors of one length")
    if np.isnan(scores).any():
        raise ValueError("average precision needs scores without NaN")
    if not labels.any():
        return np.nan
    order = np.argsort(-scores, kind="stable")
    labels, scores = labels[order], scores[order]
    last = np.append(np.flatnonzero(scores[1:] != scores[:-1]), len(scores) - 1)
    hits = np.cumsum(labels)[last]
    precision, recall = hits / (last + 1), hits / labels.sum()
    return float((np.diff(np.append(0, recall)) * precision).sum())


def average_precision_legacy(labels, scores):
    """The formula up to contract v1.2.1, kept unchanged as a control for A1_auprc_legacy; never judged.

    It pools finite ties only: -inf minus -inf is NaN, so boundaries without a call are ranked one by one in file order.
    """
    labels, scores = np.asarray(labels, bool), np.asarray(scores, float)
    if not labels.any():
        return np.nan
    order = np.argsort(-scores, kind="stable")
    labels, scores = labels[order], scores[order]
    last = np.append(np.flatnonzero(np.diff(scores)), len(scores) - 1)
    hits = np.cumsum(labels)[last]
    precision, recall = hits / (last + 1), hits / labels.sum()
    return float((np.diff(np.append(0, recall)) * precision).sum())


def cobound_auprc(baseline, calls, ctcf, rad21, tolerance=None):
    """A1: rank baseline boundaries by the best call nearby; truth is CTCF and RAD21 co-binding."""
    if tolerance is None:
        tolerance = load_contract()["output_schema"]["matching"]["primary_tolerance_bp"]
    truth = near_peaks(baseline, ctcf, tolerance) & near_peaks(baseline, rad21, tolerance)
    scores = np.full(len(baseline), -np.inf)  # a boundary without a call ranks last
    for chrom, group in calls.groupby("chrom"):
        here = np.flatnonzero(baseline["chrom"].eq(chrom))
        for index in here:
            near = (group["point_bp"] - baseline["point_bp"].iloc[index]).abs() <= tolerance
            if near.any():
                scores[index] = group.loc[near, "score"].max()
    return {"auprc": average_precision(truth, scores), "auprc_legacy": average_precision_legacy(truth, scores),
            "prevalence": float(truth.mean()) if len(truth) else np.nan,
            "n": len(baseline)}


def top_k_peak_enrichment(calls, units, peaks, k, chrom_sizes, tolerance=None):
    """Share of the Top-K calls near a peak over the share of all evaluable bins."""
    if tolerance is None:
        tolerance = load_contract()["output_schema"]["matching"]["primary_tolerance_bp"]
    chosen, note = operating_sets(calls, top_k=k)[f"top_{k}"]
    bins = units.assign(point_bp=(units["start"] + units["end"]) // 2)
    expected = near_peaks(bins, peaks, tolerance).mean()
    hits = near_peaks(chosen, peaks, tolerance).astype(float)
    blocks = block_labels(chosen["chrom"], chosen["point_bp"], chrom_sizes)
    return {**bootstrap_ratio(hits, np.full(len(hits), expected), blocks), "background_share": expected, **note}


# ── summary ──────────────────────────────────────────────────────────────────

def e4_rows(gap_table):
    """E4 rows of one gap table: log2(Obs/Exp) of the union tier at the primary 20 kb flank."""
    chosen = gap_table[gap_table["tier"].eq("G1_4_union") & gap_table["flank_bp"].eq(20000)]
    if "universe" in chosen:
        chosen = chosen[chosen["universe"].eq("tool_evaluable")]
    if len(chosen) != 1:
        raise ValueError("the gap table needs exactly one union row at 20 kb")
    row = chosen.iloc[0]
    with np.errstate(divide="ignore"):
        return [{"endpoint": "E4", "metric": "log2_obs_exp", "value": row["log2_obs_exp"],
                 "ci_low": np.log2(row["obs_exp_ci_low"]), "ci_high": np.log2(row["obs_exp_ci_high"]),
                 "n": row["n_queries"]},
                {"endpoint": "E4", "metric": "odds_ratio", "value": row["odds_ratio"], "n": row["n_queries"]}]


def gap_fails(gap_table):
    """Contract rule: the lower 95% bound of Obs/Exp exceeds 1.5 in any gap tier at the 20 kb flank."""
    primary = gap_table[gap_table["flank_bp"].eq(20000)]
    if "universe" in primary:
        primary = primary[primary["universe"].eq("tool_evaluable")]
    return bool((primary["obs_exp_ci_low"] > 1.5).any())


def write_summary(results, outcomes, expected_cells, path):
    """Write one frozen table. Raise when a cell has neither a result nor a recorded outcome."""
    absent = missing_cells(expected_cells, outcomes)
    if absent:
        raise ValueError(f"cells without a recorded outcome: {absent}")
    rows = pd.DataFrame(results, columns=SUMMARY_COLUMNS)
    if not rows["endpoint"].isin(ENDPOINTS).all():
        raise ValueError(f"unknown endpoint; the contract has no composite score: {sorted(set(rows['endpoint']))}")
    status = outcomes.astype({name: str for name in CELL_KEY}).set_index(CELL_KEY)[["outcome", "reason"]]
    table = rows.drop(columns=["outcome", "reason"]).join(status, on=CELL_KEY)
    if table["outcome"].isna().any():
        raise ValueError("a result belongs to a cell without a recorded outcome")
    if table["outcome"].ne("success").any():
        raise ValueError("a failed cell cannot carry a result")
    have = set(map(tuple, table[CELL_KEY].to_numpy()))
    bare = []
    for cell in map(tuple, expected_cells):
        if cell in have:
            continue
        outcome, reason = status.loc[cell]
        bare.append({**dict(zip(CELL_KEY, cell)), "endpoint": "NA", "metric": "NA", "outcome": outcome,
                     "reason": reason if outcome != "success" else "no endpoint was computed"})
    table = pd.concat([table, pd.DataFrame(bare, columns=SUMMARY_COLUMNS)], ignore_index=True) if bare else table
    table = table[SUMMARY_COLUMNS].sort_values([*CELL_KEY, "endpoint", "metric", "operating_point"], kind="stable")
    write_table(table.reset_index(drop=True), path)
    return table


def main():
    parser = argparse.ArgumentParser(description="Calibrate equal-FPR thresholds from null call tables.")
    parser.add_argument("--null-calls", nargs="+", required=True, help="one boundary table per null pair")
    parser.add_argument("--evaluable", nargs="+", required=True, help="matching evaluable BED files, same order")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    if len(args.null_calls) != len(args.evaluable):
        parser.error("--null-calls and --evaluable need the same number of files")
    pairs, rates = {}, []
    for calls_path, units_path in zip(args.null_calls, args.evaluable):
        calls = read_table(calls_path, "boundary")
        with open(units_path) as handle:
            n_units = sum(1 for _ in handle)
        pairs[calls_path] = (calls["score"].to_numpy(), n_units)
        rates.append({"pair": calls_path, **null_rate(calls, n_units)})
    rows = []
    for target in load_contract()["operating_points"]["equal_fpr"]["targets"]:
        result = calibrate_equal_fpr(pairs, target)
        result.pop("held_out_fpr")
        rows.append(result)
    write_table(pd.DataFrame(rows), args.out)
    write_table(pd.DataFrame(rates), f"{args.out}.pairs.tsv")


if __name__ == "__main__":
    main()
