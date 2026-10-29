#!/usr/bin/env python3
"""Score the pipeline's detections against the benchmark's ground truth.

What is being measured
----------------------
Akita perturbs DNA, never the Hi-C map: an edit at one coordinate changes the
predicted contacts of a whole neighbourhood. Task 6 turned each ctrl/pert pair
into an "affected region" truth set. This script asks whether the pipeline
found those regions.

A detection is a WINDOW, not a region
-------------------------------------
The pipeline's own output is a sliding-window score table, and every window in
it is a 102.4 kb (w25) patch that overlaps its neighbours by 80%. A truth
region is typically 80-300 kb, so five or six windows cover one region, and a
single top-ranked window can cover two nearby regions at once. That forces two
different units, and conflating them is a measured mistake, not a hypothetical:

    precision = hits / candidates      (CANDIDATE units, a candidate can miss)
    recall    = regions found / regions (REGION units, a region counts once)

``score_detections`` therefore counts truth regions once each, no matter how
many windows cover them, and reports candidates separately. On bench20 the
naive region-per-candidate count produced ``tp=2, fp=-1`` for a query that
returned ONE window: precision above 1 is the tell.

Two detectors, both real
------------------------
* ``topk`` -- rank the windows by one metric and take the k highest. This is
  the only rule with any resolving power at w25: on a real perturbation
  ``tw_pvalue < 0.05`` fires on 49 of 49 windows (measured on
  ``L00000__ctcf_delete``: the maximum p over its windows is 0.005), so a
  significance cut is constant and cannot rank. ``topk`` uses MSE, whose range
  on the same comparison is 9.6e-06 to 1.31 against a same-locus null
  background median of 0.066.
* ``tw`` -- the pipeline's configured significance rule (``tw_pvalue < alpha``).
  On a real perturbation it is uninformative; on ``identity`` it is not, because
  the pair is bit-identical (MSE exactly 0, p exactly 1). Table 4 reports it
  because a control whose FPR is 0 when the two arms are identical is a real
  statement about the pipeline, and its 49-of-49 behaviour on a real
  perturbation belongs next to it.

The denominators
----------------
Every class x scale cell reports recall over ITS OWN denominator. At 300 loci
``ctcf_delete`` has 26 eligible loci, not 300 -- only 26 loci carry a CTCF site
that the ±100 kb search radius reaches -- so a cell that says n=26 is right and
a cell that says n=300 is wrong. Nothing is pooled across classes, and a class
that was interrupted (fewer comparison directories than the index declares) is
marked ``partial`` with both numbers visible rather than silently reported as if
it were complete.

Class roles
-----------
``SCORED_CLASSES`` = ctcf_insert, ctcf_delete, random_delete -- tables 1-3.
``identity`` -- table 4 only, the false-positive control.
``random_insert`` -- the unscored null pool that feeds the KNN background. It
must never enter tables 1-3: a class used as both background and test has its
own metric vector among its k nearest neighbours and inflates its own p-values.

What table 3 measures
---------------------
``--knn-dir`` supplies the KNN stage's ``*_knn_enriched.tsv`` files. Table 3
reports affected-window overlap rates within empirical P-value bins. These
rates describe enrichment, not posterior false-discovery probabilities. With
no KNN outputs it reports ``status=awaiting_knn_stage`` and empty measurements.

Optional final candidate unions are scored in two separate CSVs using
``--candidate-dir``. Index eligibility includes loci containing sequence Ns;
this evaluator applies no sequence-N exclusion.
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
AKITA = os.path.dirname(HERE)
REPO = os.path.dirname(AKITA)

#: The three scored classes. Tables 1-3 read nothing else.
SCORED_CLASSES = ("ctcf_insert", "ctcf_delete", "random_delete")

#: False-positive control. Table 4 only.
CONTROL_CLASS = "identity"

#: Unscored null pool that feeds the KNN background. Never scored.
NULL_CLASS = "random_insert"

TABLES = ("table1_class_scale.csv", "table2_effect_auroc.csv",
          "table3_calibration.csv", "table4_null_fpr.csv")

#: The pipeline's per-window metric columns that can be ranked. MSE, SSIM,
#: Spearman and NCC are written by ``compare_gaussian_smoothed_windows.py``;
#: ``tw_statistic`` by the TW step. ``tw_score`` is the KNN stage's derived
#: ``-log10(p)`` and does not exist in the merged metrics, so it is not listed.
METRIC_COLUMNS = ("MSE", "SSIM", "Spearman", "NCC", "tw_statistic", "EC", "IB", "SP")

# Production KNN output contains derived change scores, not the raw metrics.
KNN_SCORE_COLUMNS = ("MSE", "d_SSIM", "d_Spearman", "tw_score", "d_NCC")

#: Direction in which a metric means "more changed". A top-k detector on a
#: metric listed as False takes the k SMALLEST values.
HIGHER_MEANS_CHANGED = {"MSE": True, "SSIM": False, "Spearman": False,
                        "NCC": False, "tw_statistic": True, "EC": True,
                        "IB": True, "SP": True}

#: Effect-size bins for table 2, in ``row_effect_max`` units.
#:
#: The floor is the truth derivation's own absolute bar, imported rather than
#: restated: ``groundtruth.build`` cannot emit a region below ``min_effect``, so
#: a bin that opened any higher would silently discard regions the truth
#: module is willing to produce. It was 0.05, which dropped 33 of bench20's 980
#: ``random_delete`` windows (truth effects 0.0409-0.0463) out of both the
#: positive and the negative set without a word. Measured over the 44 bench20
#: truth files, the 100 regions run 0.0400-0.4682.
#:
#: ``table2_effect_auroc`` reports ``n_unbinned`` for each class cell anyway:
#: raising the floor again, or a future truth derivation that emits something
#: outside the bins, must surface as a number rather than as a smaller n.
EFFECT_BIN_FLOOR = 0.02          # == groundtruth.build(min_effect=0.02)
EFFECT_BIN_EDGES = (EFFECT_BIN_FLOOR, 0.10, 0.15, 0.20, 0.30, float("inf"))

DEFAULT_PAD_BP = 50000


# ---------------------------------------------------------------------------
# Interval geometry
# ---------------------------------------------------------------------------

def _as_intervals(frame, what):
    """Normalise the pipeline's ``window_start/window_end`` to ``start/end``."""
    if "start" not in frame.columns and "window_start" in frame.columns:
        frame = frame.rename(columns={"window_start": "start",
                                      "window_end": "end"})
    return frame


def _clean_intervals(frame, what):
    """A ``chrom/start/end`` frame with integer half-open coordinates."""
    frame = _as_intervals(frame, what)
    need = {"chrom", "start", "end"}
    missing = need.difference(frame.columns)
    if missing:
        raise ValueError(f"{what} missing columns: {sorted(missing)}")
    out = frame[["chrom", "start", "end"]].copy()
    out["start"] = pd.to_numeric(out["start"], errors="coerce")
    out["end"] = pd.to_numeric(out["end"], errors="coerce")
    out = out.dropna(subset=["start", "end"])
    out["start"] = out["start"].astype(np.int64)
    out["end"] = out["end"].astype(np.int64)
    out["chrom"] = out["chrom"].astype(str)
    return out[out["end"] > out["start"]].reset_index(drop=True)


def pad_regions(truth, pad_bp):
    """Every truth region widened by ``pad_bp`` on each side, floored at 0.

    The pad is part of the definition, not a convenience: a window grid cannot
    align with a region derived on bins, so a window that stops one window
    short of a region must still count. The truth derivation pads its own bins
    for the same reason (``groundtruth.build(pad_bins=2)``).
    """
    out = truth.copy()
    out["start"] = (out["start"] - int(pad_bp)).clip(lower=0)
    out["end"] = out["end"] + int(pad_bp)
    return out


def _overlap_pairs(cand, truth):
    """``(candidate_index, truth_index)`` for every overlapping pair."""
    pairs = []
    for chrom, cg in cand.groupby("chrom", sort=False):
        tg = truth[truth["chrom"] == chrom]
        if tg.empty:
            continue
        t_start = tg["start"].to_numpy()
        t_end = tg["end"].to_numpy()
        t_idx = tg.index.to_numpy()
        for ci, c_start, c_end in zip(cg.index, cg["start"].to_numpy(),
                                      cg["end"].to_numpy()):
            hit = np.where((c_start < t_end) & (c_end > t_start))[0]
            for h in hit:
                pairs.append((int(ci), int(t_idx[h])))
    return pairs


# ---------------------------------------------------------------------------
# The scorer
# ---------------------------------------------------------------------------

def score_detections(candidates, truth, pad_bp=DEFAULT_PAD_BP):
    """Precision/recall of one comparison's detections against its truth.

    Parameters
    ----------
    candidates : DataFrame
        Detections, with ``chrom, start, end`` (extra columns ignored).
    truth : DataFrame
        Affected regions, with ``chrom, start, end``; may be empty. An empty
        truth is a REAL case -- a scored locus on which nothing changed -- and
        is not the same as "not scored", which is a missing file.
    pad_bp : int
        Widening applied to each truth region, in base pairs.

    Returns
    -------
    dict
        ``tp`` -- candidates that overlap at least one padded region.
        ``fp`` -- candidates that overlap none.
        ``fn`` -- truth regions no candidate overlaps.
        ``precision`` = tp / (tp + fp); ``recall`` = (regions - fn) / regions;
        ``f1`` = harmonic mean. Undefined ratios are 0.0, never 1.0 and never
        NaN: a run that detected nothing must not read as a perfect score.
        ``n_candidates``, ``n_truth_regions`` and ``n_regions_found`` are
        carried so a caller aggregating across loci never has to re-derive the
        denominators.

    Notes
    -----
    **tp and fp are in CANDIDATE units; fn is in REGION units.** A candidate
    that covers two regions is one true positive and zero false negatives; a
    region covered by six windows is found once. Using ``tp`` as the recall
    numerator (the usual confusion-matrix arithmetic) is what produced a
    measured ``fp=-1`` on a single-window query, so recall is computed from
    the region count instead and the two units are named in the return value.
    """
    cand = _clean_intervals(pd.DataFrame(candidates), "candidates")
    reg = _clean_intervals(pd.DataFrame(truth), "truth")
    padded = pad_regions(reg, pad_bp)

    pairs = _overlap_pairs(cand, padded)
    hit_cand = {ci for ci, _ in pairs}
    hit_region = {ti for _, ti in pairs}

    tp = len(hit_cand)
    fp = len(cand) - tp
    n_regions = len(reg)
    n_found = len(hit_region)
    fn = n_regions - n_found

    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = n_found / n_regions if n_regions else 0.0
    f1 = (2 * precision * recall / (precision + recall)
          if (precision + recall) else 0.0)
    return {"tp": int(tp), "fp": int(fp), "fn": int(fn),
            "precision": float(precision), "recall": float(recall),
            "f1": float(f1),
            "n_candidates": int(len(cand)), "n_truth_regions": int(n_regions),
            "n_regions_found": int(n_found)}


# ---------------------------------------------------------------------------
# Ranking metrics
# ---------------------------------------------------------------------------

def auroc(scores, labels):
    """Area under the ROC curve, ties counted as half.

    Computed from the Mann-Whitney U statistic rather than by integrating a
    staircase: with a handful of windows per locus, a tie at the top is common
    (the identity pair's MSE is exactly 0 everywhere), and a threshold sweep
    would credit it to whichever class happened to come first.
    """
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels, dtype=float)
    ok = np.isfinite(scores) & np.isfinite(labels)
    scores, labels = scores[ok], labels[ok]
    pos = labels == 1
    n_pos = int(pos.sum())
    n_neg = int((~pos).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(scores, kind="mergesort")
    sorted_scores = scores[order]
    ranks = np.empty(len(scores), dtype=float)
    i = 0
    while i < len(scores):
        j = i
        while j + 1 < len(scores) and sorted_scores[j + 1] == sorted_scores[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    u = ranks[pos].sum() - n_pos * (n_pos + 1) / 2.0
    return float(u / (n_pos * n_neg))


def build_detections(metrics, detector, metric="MSE", k=3, alpha=0.05):
    """Turn one comparison's window metrics into a ``chrom/start/end`` frame.

    ``topk`` keeps the ``k`` windows with the most extreme value of ``metric``,
    taking the smallest when ``HIGHER_MEANS_CHANGED[metric]`` is False (SSIM,
    Spearman and NCC all fall as two windows diverge). ``tw`` applies the
    pipeline's own significance cut, ``tw_pvalue < alpha``; a NaN p-value never
    fires, because a window that could not be compared is not evidence.

    Returns the kept rows with ``window_start/window_end`` renamed to
    ``start/end`` and the metric columns preserved for table 2.
    """
    if detector == "topk":
        if metric not in metrics.columns:
            raise ValueError(f"metric {metric!r} not in {list(metrics.columns)}")
        if metric not in HIGHER_MEANS_CHANGED:
            raise ValueError(f"no direction known for metric {metric!r}; "
                             f"add it to HIGHER_MEANS_CHANGED")
        ascending = not HIGHER_MEANS_CHANGED[metric]
        keep = metrics.sort_values(metric, ascending=ascending,
                                   kind="mergesort").head(int(k))
    elif detector == "tw":
        if "tw_pvalue" not in metrics.columns:
            raise ValueError("metrics have no tw_pvalue column")
        p = pd.to_numeric(metrics["tw_pvalue"], errors="coerce")
        keep = metrics[p.notna() & (p < alpha)]
    else:
        raise ValueError(f"unknown detector {detector!r} "
                         f"(expected 'topk' or 'tw')")
    out = keep.copy()
    out = out.rename(columns={"window_start": "start", "window_end": "end"})
    return out.reset_index(drop=True)


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------

def _check_scored(records, where):
    """Only the three scored classes may reach tables 1-3."""
    classes = {str(r["perturbation"]) for r in records}
    bad = classes - set(SCORED_CLASSES)
    if bad:
        raise AssertionError(
            f"{where}: non-scored class(es) in the scored set: {sorted(bad)}. "
            f"{NULL_CLASS} is the KNN background pool and {CONTROL_CLASS} is "
            "the false-positive control; neither is a positive example.")


def table1_class_scale(records, expected_loci=None):
    """Precision/recall/F1 per ``perturbation x scale``, over its own n.

    ``records`` is a list of dicts as returned by ``_score_one`` (score counts
    plus ``scale, perturbation, locus, detector``). Counts are summed WITHIN a
    class only; pooling would let a class with 20 loci outvote one with 4, and
    at 300 loci would pretend ``ctcf_delete``'s 26 loci are 300.

    ``expected_loci`` -- ``{scale: {class: n}}`` from the simulation index.
    When a class has fewer scored loci than the index declares (an interrupted
    run), the cell is marked ``partial`` and both numbers are kept, because a
    recall computed over 4 of 20 loci is a different claim from one over 20.
    """
    if not records:
        return pd.DataFrame(columns=[
            "perturbation", "scale", "detector", "detector_kind", "n_loci",
            "n_loci_expected", "status", "n_candidates_hit",
            "n_candidates_miss", "n_regions_missed", "n_candidates",
            "n_truth_regions", "n_regions_found", "precision", "recall", "f1"])
    _check_scored(records, "table1")
    rows = []
    frame = pd.DataFrame(records)
    for (cls, scale, det), grp in frame.groupby(
            ["perturbation", "scale", "detector"], sort=True):
        # ``score_detections`` returns these three as tp/fp/fn (the brief
        # mandates the dict keys), but they are NOT a confusion matrix: tp and
        # fp count CANDIDATES, fn counts REGIONS. On the CSV they are renamed,
        # because a reader applying textbook tp/(tp+fn) got 0.5 where recall is
        # 0.6 -- it looks like arithmetic, and it is not.
        hit = int(grp["tp"].sum())
        miss = int(grp["fp"].sum())
        regions_missed = int(grp["fn"].sum())
        regions = int(grp["n_truth_regions"].sum())
        found = int(grp["n_regions_found"].sum())
        precision = hit / (hit + miss) if (hit + miss) else 0.0
        recall = found / regions if regions else 0.0
        f1 = (2 * precision * recall / (precision + recall)
              if (precision + recall) else 0.0)
        expected = None
        if expected_loci:
            expected = (expected_loci.get(scale, {}) or {}).get(cls)
        status = "complete"
        if expected is not None and len(grp) < int(expected):
            status = "partial"
        kinds = set(grp.get("detector_kind", pd.Series(dtype=str)).dropna())
        if len(kinds) > 1:
            raise AssertionError(f"detector {det!r} has mixed kinds: {kinds}")
        kind = kinds.pop() if kinds else DETECTOR_KIND.get(det, "")
        rows.append({
            "perturbation": cls, "scale": scale, "detector": det,
            "detector_kind": kind,
            "n_loci": int(len(grp)),
            "n_loci_expected": "" if expected is None else int(expected),
            "status": status,
            "n_candidates_hit": hit, "n_candidates_miss": miss,
            "n_regions_missed": regions_missed,
            "n_candidates": int(grp["n_candidates"].sum()),
            "n_truth_regions": regions, "n_regions_found": found,
            "precision": precision, "recall": recall, "f1": f1,
        })
    return pd.DataFrame(rows).sort_values(
        ["scale", "perturbation", "detector"]).reset_index(drop=True)


def effect_bin(value, edges=EFFECT_BIN_EDGES):
    """``"[lo,hi)"`` label for an effect size, or NaN when there is none."""
    if value is None or not np.isfinite(value):
        return np.nan
    for lo, hi in zip(edges[:-1], edges[1:]):
        if lo <= value < hi:
            return f"[{lo:.2f},{hi:.2f})" if np.isfinite(hi) else f"[{lo:.2f},inf)"
    return np.nan


def table2_effect_auroc(windows, metrics=METRIC_COLUMNS):
    """AUROC of each metric, stratified by the truth region's effect size.

    ``windows`` is one row per scored window with its metrics, the
    ``truth_effect`` of the region it covers (``NaN`` when it covers none), and
    ``scale/perturbation/locus``. Positives are windows inside a region, binned
    by that region's ``row_effect_max``; negatives are the same comparison's
    windows outside every padded region. A bin with no positive contributes no
    row -- an AUROC over zero positives is not a weaker number, it is not a
    number, and emitting 0.5 for it would hide that.

    Stratifying is the point: a large rearrangement is easier to see than a
    small one, and an AUROC averaged over both describes neither.
    """
    cols = ["scale", "perturbation", "effect_bin", "metric", "n_pos", "n_neg",
            "auroc", "direction", "n_unbinned"]
    frame = windows if isinstance(windows, pd.DataFrame) else pd.DataFrame(windows)
    if frame.empty:
        return pd.DataFrame(columns=cols)
    _check_scored(frame.to_dict("records"), "table2")
    frame = frame.copy()
    frame["truth_effect"] = pd.to_numeric(frame.get("truth_effect"),
                                          errors="coerce")
    frame["effect_bin"] = [effect_bin(v) for v in frame["truth_effect"]]
    rows = []
    for (scale, cls), grp in frame.groupby(["scale", "perturbation"], sort=True):
        neg = grp[grp["truth_effect"].isna()]
        n_neg = int(len(neg))
        if n_neg == 0:
            continue
        pos_all = grp[grp["truth_effect"].notna()]
        # A window inside a region whose effect falls outside every bin is
        # neither a positive nor a negative. Counting it here means a floor
        # that drops data can never do so quietly.
        n_unbinned = int(pos_all["effect_bin"].isna().sum())
        if n_unbinned:
            rows.append({"scale": scale, "perturbation": cls,
                         "effect_bin": "unbinned", "metric": "",
                         "n_pos": 0, "n_neg": n_neg, "auroc": np.nan,
                         "direction": "", "n_unbinned": n_unbinned})
        for label, pos in pos_all.dropna(subset=["effect_bin"]).groupby(
                "effect_bin", sort=True):
            mixed = pd.concat([pos, neg], ignore_index=True)
            labels = np.r_[np.ones(len(pos)), np.zeros(n_neg)]
            for metric in metrics:
                if metric not in mixed.columns:
                    continue
                scores = pd.to_numeric(mixed[metric], errors="coerce").to_numpy()
                # Report every metric AS A CHANGE SCORE, so 0.5 is "no
                # information" and >0.5 is "separates". Taken raw, SSIM scores
                # 0.024 on the strong ctcf_delete bin -- which reads as a
                # broken metric when it is in fact the second-best one, seen
                # backwards. The sign is applied, and recorded.
                if not HIGHER_MEANS_CHANGED.get(metric, True):
                    scores = -scores
                value = auroc(scores, labels)
                if not np.isfinite(value):
                    continue
                rows.append({"scale": scale, "perturbation": cls,
                             "effect_bin": label, "metric": metric,
                             "n_pos": int(len(pos)), "n_neg": n_neg,
                             "auroc": value,
                             "direction": ("higher" if HIGHER_MEANS_CHANGED.get(
                                 metric, True) else "lower"),
                             "n_unbinned": n_unbinned})
    return pd.DataFrame(rows, columns=cols)


def table3_calibration(windows, bins=(0.0, 0.01, 0.05, 0.1, 0.2, 0.5, 1.0)):
    """Truth overlap rate stratified by the KNN empirical P-value.

    This measures enrichment of affected windows among small P-values. An
    empirical P-value is not a posterior probability of a false call, so these
    overlap rates do not establish false-discovery calibration.

    ``windows`` must already carry ``empirical_pvalue`` and ``truth_effect``;
    ``write_tables`` builds them from ``*_knn_enriched.tsv``. With no KNN output
    anywhere -- today's state -- the table is one row marked
    ``awaiting_knn_stage`` with the measurement columns empty. That marker is
    deliberately not a zero and not a 0.5: it says no measurement was made.
    """
    cols = ["scale", "perturbation", "metric", "bin_lo", "bin_hi", "n_windows",
            "n_hits", "observed_hit_rate", "status"]
    if not windows:
        return pd.DataFrame([{"scale": "", "perturbation": "", "metric": "",
                              "bin_lo": np.nan, "bin_hi": np.nan,
                              "n_windows": 0, "n_hits": 0,
                              "observed_hit_rate": np.nan,
                              "status": "awaiting_knn_stage"}], columns=cols)
    frame = pd.DataFrame(windows)
    _check_scored(frame.to_dict("records"), "table3")
    rows = []
    for (scale, cls, metric), grp in frame.groupby(
            ["scale", "perturbation", "metric"], sort=True):
        p = pd.to_numeric(grp["empirical_pvalue"], errors="coerce")
        hit = pd.to_numeric(grp["truth_effect"], errors="coerce").notna()
        for lo, hi in zip(bins[:-1], bins[1:]):
            in_bin = p.notna() & (p >= lo) & ((p <= hi) if hi == bins[-1] else (p < hi))
            n = int(in_bin.sum())
            if n == 0:
                continue
            n_hits = int(hit[in_bin].sum())
            rows.append({"scale": scale, "perturbation": cls, "metric": metric,
                         "bin_lo": lo, "bin_hi": hi, "n_windows": n,
                         "n_hits": n_hits,
                         "observed_hit_rate": n_hits / n, "status": "scored"})
    return pd.DataFrame(rows, columns=cols)


def table4_null_fpr(identity_metrics, detector="tw", alpha=0.05, metric="MSE",
                    k=3, detectors=None):
    """False-positive rate of the detector on the ``identity`` control.

    ``identity_metrics`` is ``{scale: {comparison: metrics_frame}}``. A pair
    whose two arms are the same sequence has no change, so every window it
    flags is a false alarm BY CONSTRUCTION -- which is what makes this the
    cleanest number in the benchmark. Any other class here is a bug, and is
    refused.

    Read with care: identity's arms are bit-identical (measured MSE over all 49
    w25 windows: exactly 0.0, ``tw_pvalue`` exactly 1.0), so the FPR is 0 by
    construction rather than by the detector's discrimination. The same rule
    applied to a real perturbation fires on every window (49 of 49 at w25),
    which is recorded in table 1 next to it.

    ``detectors`` -- the full spec list; when given, one row per scale x
    detector. Otherwise the single ``detector/alpha/metric/k`` is scored.
    """
    if detectors is None:
        detectors = ({"label": detector, "detector": detector,
                      "metric": metric, "k": k, "alpha": alpha},)
    rows = []
    for spec in detectors:
        for scale, comparisons in sorted(identity_metrics.items()):
            flagged = 0
            total = 0
            for name, metrics in sorted(comparisons.items()):
                if CONTROL_CLASS not in str(name):
                    raise AssertionError(
                        f"table4: {name!r} is not an {CONTROL_CLASS} "
                        "comparison; the false-positive control must stay the "
                        "control")
                det = build_detections(metrics, detector=spec["detector"],
                                       metric=spec["metric"], k=spec["k"],
                                       alpha=spec["alpha"])
                flagged += int(len(det))
                total += int(len(metrics))
            rows.append({"perturbation": CONTROL_CLASS, "scale": scale,
                         "detector": spec["label"],
                         "alpha": spec["alpha"], "k": spec["k"],
                         "n_windows": total, "n_flagged": flagged,
                         "fpr": (flagged / total) if total else 0.0})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Discovery: what exists on disk
# ---------------------------------------------------------------------------

def truth_index(truth_dir):
    """``{(locus, class): path}`` for every truth file.

    The file's EXISTENCE is the statement "this pair was scored". A file with a
    header and no rows is a scored pair on which nothing changed -- every
    detection there is a false positive -- and is kept.
    """
    out = {}
    for path in sorted(glob.glob(os.path.join(truth_dir, "*__*.tsv"))):
        stem = os.path.basename(path)[:-len(".tsv")]
        if "__" not in stem:
            continue
        locus, cls = stem.split("__", 1)
        if cls not in SCORED_CLASSES:
            continue
        out[(locus, cls)] = path
    return out


def load_truth(path):
    """One truth TSV as ``chrom/start/end``, keeping ``row_effect_max``.

    The effect column is what table 2 stratifies on, so it must survive this
    read: dropping it here left every window with a NaN effect and table 2 came
    out empty on a run where all 44 truth files carried the column.
    """
    frame = pd.read_csv(path, sep="\t")
    if frame.empty:
        return pd.DataFrame(columns=["chrom", "start", "end", "row_effect_max"])
    frame = _as_intervals(frame, path)
    need = {"chrom", "start", "end"}
    missing = need.difference(frame.columns)
    if missing:
        raise ValueError(f"{path} missing columns: {sorted(missing)}")
    frame = frame.copy()
    frame["start"] = pd.to_numeric(frame["start"], errors="coerce")
    frame["end"] = pd.to_numeric(frame["end"], errors="coerce")
    frame = frame.dropna(subset=["start", "end"])
    frame = frame[frame["end"] > frame["start"]]
    frame["start"] = frame["start"].astype(np.int64)
    frame["end"] = frame["end"].astype(np.int64)
    frame["chrom"] = frame["chrom"].astype(str)
    if "row_effect_max" not in frame.columns:
        frame["row_effect_max"] = np.nan
    frame["row_effect_max"] = pd.to_numeric(frame["row_effect_max"],
                                            errors="coerce")
    return frame[["chrom", "start", "end", "row_effect_max"]].reset_index(drop=True)


def discover_scales(run_root, scales=None):
    """``{scale: window_compare_dir}`` for every scale that has window metrics.

    The scale root is ``<run_root>/window_scales/r*/`` -- the resolution is part
    of the path, and bench.yaml pins it to 4096, so a hardcoded ``r4096`` would
    be wrong the first time a run used another resolution. A scale with no
    ``window_compare`` directory is not an error: it is a stage that has not
    run, which is today's state for w50-w125.
    """
    out = {}
    for root in sorted(glob.glob(os.path.join(run_root, "window_scales", "r*"))):
        for entry in sorted(os.listdir(root)):
            base = os.path.join(root, entry, "window_compare")
            if not os.path.isdir(base):
                continue
            if scales is not None and entry not in scales:
                continue
            out[entry] = base
    return out


def comparison_metrics(compare_dir):
    """``{comparison: metrics_frame}`` for one scale's ``window_compare``."""
    out = {}
    for entry in sorted(os.listdir(compare_dir)):
        path = os.path.join(compare_dir, entry, f"{entry}_window_pair_metrics.tsv")
        if os.path.isfile(path):
            out[entry] = pd.read_csv(path, sep="\t")
    return out


def expected_loci(index_path):
    """``{scale: {class: n}}`` from the simulation index.

    The index carries no scale column (the same simulations are scored at every
    scale), so the count is per class and is applied to each scale. For
    ``ctcf_delete`` the index already says 26 at 300 loci, because a locus
    without a reachable CTCF site never got a pair -- the honest denominator is
    the one in the index, not the intended 300.
    """
    if not os.path.isfile(index_path):
        return {}
    frame = pd.read_csv(index_path, sep="\t")
    if "perturbation" not in frame.columns or "locus_id" not in frame.columns:
        return {}
    counts = (frame[frame["perturbation"].isin(SCORED_CLASSES)]
              .groupby("perturbation")["locus_id"].nunique().to_dict())
    return {"*": {str(k): int(v) for k, v in counts.items()}}


def _expected_for(expected, scale, cls):
    if not expected:
        return None
    if scale in expected:
        return expected[scale].get(cls)
    return (expected.get("*") or {}).get(cls)


# ---------------------------------------------------------------------------
# Per-comparison scoring
# ---------------------------------------------------------------------------

def _score_one(metrics, truth, scale, cls, locus, detector, metric, k, alpha,
               pad_bp):
    det = build_detections(metrics, detector=detector, metric=metric, k=k,
                           alpha=alpha)
    rec = score_detections(det, truth, pad_bp=pad_bp)
    rec.update({"scale": scale, "perturbation": cls, "locus": locus,
                "detector": detector})
    return rec


def _window_rows(metrics, truth, scale, cls, locus, pad_bp):
    """One row per window, carrying the effect of the region it covers.

    ``truth_effect`` is the maximum ``row_effect_max`` over the padded regions
    the window overlaps, and ``NaN`` when it overlaps none. Using ``max`` rather
    than a mean is deliberate: a window on the edge of two regions should be
    labelled by the stronger of them, because it is the one it is most likely
    to have been triggered by.
    """
    metrics = _as_intervals(metrics, "metrics")
    det = _clean_intervals(metrics, "metrics")

    # The effect is carried THROUGH the same cleaning step that drops rows, not
    # looked up afterwards. Reading ``row_effect_max`` off the raw frame and
    # reindexing the two independently was only safe because ``load_truth``
    # happens to pre-clean: a degenerate truth row (``end <= start``) would
    # vanish from the regions but not from the effect column, and every window
    # after it would report the NEXT region's effect. Filtering one frame keeps
    # the two attached by construction.
    reg = _as_intervals(truth, "truth").copy()
    need = {"chrom", "start", "end"}
    missing = need.difference(reg.columns)
    if missing:
        raise ValueError(f"truth missing columns: {sorted(missing)}")
    reg["start"] = pd.to_numeric(reg["start"], errors="coerce")
    reg["end"] = pd.to_numeric(reg["end"], errors="coerce")
    reg = reg.dropna(subset=["start", "end"])
    reg = reg[reg["end"] > reg["start"]]
    reg["start"] = reg["start"].astype(np.int64)
    reg["end"] = reg["end"].astype(np.int64)
    reg["chrom"] = reg["chrom"].astype(str)
    reg["row_effect_max"] = (pd.to_numeric(reg["row_effect_max"],
                                           errors="coerce")
                             if "row_effect_max" in reg.columns else np.nan)
    reg = reg[["chrom", "start", "end", "row_effect_max"]].reset_index(drop=True)
    effect = reg["row_effect_max"]
    padded = pad_regions(reg, pad_bp)

    pairs = {}
    for ci, ti in _overlap_pairs(det, padded):
        pairs.setdefault(ci, []).append(ti)
    frame = metrics.reset_index(drop=True).copy()
    values = []
    for i in range(len(frame)):
        idx = pairs.get(i, [])
        vals = [effect.iloc[t] for t in idx]
        vals = [v for v in vals if pd.notna(v)]
        values.append(max(vals) if vals else np.nan)
    frame["truth_effect"] = values
    frame["scale"] = scale
    frame["perturbation"] = cls
    frame["locus"] = locus
    return frame


def _knn_windows(knn_dir, scale, comparison, labelled_windows):
    """Join production KNN scores to this comparison's window truth labels."""
    if not knn_dir:
        return []
    path = os.path.join(knn_dir, scale, "knn_empirical_pvalue", comparison,
                        f"{comparison}_knn_enriched.tsv")
    if not os.path.isfile(path):
        raise FileNotFoundError(f"missing requested KNN file: {path}")
    frame = pd.read_csv(path, sep="\t")
    keys = ["chrom", "window_start", "window_end"]
    p_columns = [f"{metric}_empirical_pvalue" for metric in KNN_SCORE_COLUMNS]
    missing = set(keys + p_columns).difference(frame.columns)
    if missing:
        raise ValueError(f"{path} missing columns: {sorted(missing)}")
    labels = labelled_windows.rename(columns={"start": "window_start", "end": "window_end"})
    labels = labels[keys + ["truth_effect", "scale", "perturbation", "locus"]]
    frame = frame.merge(labels, on=keys, how="outer", validate="one_to_one", indicator=True)
    if not frame["_merge"].eq("both").all():
        raise ValueError(f"{path}: incomplete KNN coordinate coverage against comparison metrics")
    frame = frame.drop(columns="_merge")
    rows = []
    for metric in KNN_SCORE_COLUMNS:
        column = f"{metric}_empirical_pvalue"
        for rec in frame.to_dict("records"):
            rows.append(dict(rec, metric=metric,
                             empirical_pvalue=rec[column]))
    return rows


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

DEFAULT_RUN_ROOT = os.path.join(AKITA, "runs")
DEFAULT_TRUTH = os.path.join(AKITA, "results", "truth")
DEFAULT_OUT = os.path.join(AKITA, "results", "scores")
DEFAULT_INDEX = os.path.join(AKITA, "results", "bench20", "index.tsv")


#: The detectors every table is built for, in report order.
#:
#: ``tw@0.05`` is the pipeline's own configured detection and the only one
#: whose precision/recall has a fixed operating point. ``topk MSE k=N`` is the
#: ranking rule, reported at four k so the precision/recall trade-off is
#: visible instead of hidden behind one arbitrary cut. Both are real: the tw
#: rule is what the pipeline ships, the topk rule is what its numbers can
#: support at this window count.
DETECTORS = (
    {"label": "tw@0.05", "detector": "tw", "metric": "MSE", "k": 3,
     "alpha": 0.05, "kind": "operating_point"},
    {"label": "topk_MSE_k1", "detector": "topk", "metric": "MSE", "k": 1,
     "alpha": 0.05, "kind": "ranking"},
    {"label": "topk_MSE_k3", "detector": "topk", "metric": "MSE", "k": 3,
     "alpha": 0.05, "kind": "ranking"},
    {"label": "topk_MSE_k5", "detector": "topk", "metric": "MSE", "k": 5,
     "alpha": 0.05, "kind": "ranking"},
    {"label": "topk_MSE_k10", "detector": "topk", "metric": "MSE", "k": 10,
     "alpha": 0.05, "kind": "ranking"},
)

#: What each detector IS, written into table 1 so the CSV is readable alone.
#:
#: ``operating_point`` -- a fixed threshold on the pipeline's own statistic. On
#: this data it fires on every window of every real comparison (49 of 49 at
#: w25), so its recall is 1.0 by construction. Comparing it to a ``ranking``
#: rule on f1 and concluding it wins is the mistake this column prevents.
#: ``ranking`` -- a rule that ranks windows and takes the top k, so it pays a
#: known false-positive floor (exactly k of 49 on the identity null).
DETECTOR_KIND = {"tw": "operating_point", "topk": "ranking"}


def collect(run_root, truth_dir, scales=None, detectors=DETECTORS,
            pad_bp=DEFAULT_PAD_BP, knn_dir=None):
    """Score every available comparison under every detector.

    A comparison with a metrics file but no truth file is NOT scored: the truth
    directory is the list of scored pairs, and ``random_insert`` is absent from
    it by design (see ``groundtruth.UNSCORED``).

    Returns ``records`` (one per detector x locus), ``windows`` (one frame per
    locus, detector-independent, for table 2), ``calibration`` rows, and the
    ``identity`` comparisons kept aside for table 4.
    """
    truth = truth_index(truth_dir)
    found = discover_scales(run_root, scales=scales)
    if not found:
        raise SystemExit(
            f"no window_compare directories under {run_root}/window_scales; "
            "nothing has been run yet")

    records = []
    windows = []
    calibration = []
    identity = {}
    for scale, compare_dir in sorted(found.items()):
        comparisons = comparison_metrics(compare_dir)
        identity[scale] = {name: m for name, m in comparisons.items()
                           if CONTROL_CLASS in name}
        for name, metrics in sorted(comparisons.items()):
            parts = name.split("__")
            if len(parts) < 2:
                continue
            locus, cls = parts[0], parts[1]
            if cls not in SCORED_CLASSES:
                continue
            path = truth.get((locus, cls))
            if path is None:
                continue
            reg = load_truth(path)
            for spec in detectors:
                rec = _score_one(metrics, reg, scale, cls, locus,
                                 spec["detector"], spec["metric"], spec["k"],
                                 spec["alpha"], pad_bp)
                rec["detector"] = spec["label"]
                rec["detector_kind"] = spec.get("kind",
                                                DETECTOR_KIND.get(spec["detector"], ""))
                records.append(rec)
            labelled = _window_rows(metrics, reg, scale, cls, locus, pad_bp)
            windows.append(labelled)
            calibration.extend(_knn_windows(knn_dir, scale, name, labelled))

    return {"records": records, "windows": windows,
            "calibration": calibration, "identity": identity}


def candidate_union_tables(candidate_dir, truth_dir, index_path, pad_bp=DEFAULT_PAD_BP):
    """Score complete final unions separately from sliding-window detectors.

    The index specifies the eligible locus/class pairs, including identity
    controls. Header-only union files mean zero calls; absent files are errors.
    No sequence-N exclusion is applied: eligibility comes directly from index.
    """
    if not index_path or not os.path.isfile(index_path):
        raise FileNotFoundError("candidate scoring requires an existing simulation index")
    index = pd.read_csv(index_path, sep="\t")
    required = {"locus_id", "perturbation", "arm"}
    missing = required.difference(index.columns)
    if missing:
        raise ValueError(f"candidate index missing columns: {sorted(missing)}")
    selected = index[index["perturbation"].isin((*SCORED_CLASSES, CONTROL_CLASS))]
    expected = set()
    for key, group in selected.groupby(["locus_id", "perturbation"]):
        if sorted(group["arm"].tolist()) != ["ctrl", "pert"]:
            raise ValueError(f"candidate index has missing or duplicate arms for {key}")
        expected.add(tuple(map(str, key)))
    if not expected:
        raise ValueError("candidate index missing scored and identity comparisons")

    found = {}
    for path in sorted(glob.glob(os.path.join(candidate_dir, "*", "candidate_union.tsv"))):
        parts = os.path.basename(os.path.dirname(path)).split("__")
        if len(parts) < 2 or parts[1] not in (*SCORED_CLASSES, CONTROL_CLASS):
            continue
        key = tuple(parts[:2])
        if key in found:
            raise ValueError(f"duplicate candidate comparison for {key}")
        if key not in expected:
            raise ValueError(f"candidate comparison {key} missing from simulation index")
        found[key] = path
    absent = sorted(expected.difference(found))
    if absent:
        raise FileNotFoundError(f"missing candidate_union.tsv for {len(absent)} comparisons: {absent[:3]}")

    truth = truth_index(truth_dir)
    records = []
    n_identity = n_identity_flagged = identity_candidates = 0
    for (locus, cls), path in sorted(found.items()):
        frame = pd.read_csv(path, sep="\t")
        keys = ["chrom", "region_start", "region_end"]
        missing = set(keys).difference(frame.columns)
        if missing:
            raise ValueError(f"{path} missing columns: {sorted(missing)}")
        if frame.duplicated(keys).any() or ("region_id" in frame and frame["region_id"].duplicated().any()):
            raise ValueError(f"{path} has duplicate candidate regions")
        coordinates = frame[["region_start", "region_end"]].apply(pd.to_numeric, errors="coerce")
        if (frame["chrom"].isna().any() or
                not np.isfinite(coordinates.to_numpy(dtype=float)).all() or
                (coordinates % 1).ne(0).any().any() or
                coordinates["region_start"].lt(0).any() or
                coordinates["region_end"].le(coordinates["region_start"]).any()):
            raise ValueError(f"{path} has invalid candidate coordinates")
        candidates = frame[keys].rename(columns={"region_start": "start", "region_end": "end"})
        if cls == CONTROL_CLASS:
            n_identity += 1
            n_identity_flagged += int(not candidates.empty)
            identity_candidates += len(candidates)
            continue
        if (locus, cls) not in truth:
            raise FileNotFoundError(f"missing truth for candidate comparison {(locus, cls)}")
        rec = score_detections(candidates, load_truth(truth[(locus, cls)]), pad_bp=pad_bp)
        rec.update(scale="multiscale", perturbation=cls, locus=locus, detector="candidate_union")
        records.append(rec)

    counts = expected_loci(index_path).get("*", {})
    scores = table1_class_scale(records, expected_loci={"multiscale": counts})
    scores = scores.drop(columns=["scale", "detector", "detector_kind"])
    null = pd.DataFrame([dict(perturbation=CONTROL_CLASS, n_loci=n_identity,
                              n_loci_expected=n_identity, n_loci_flagged=n_identity_flagged,
                              n_candidates=identity_candidates,
                              fpr=n_identity_flagged / n_identity if n_identity else np.nan,
                              fpr_unit="locus", status="complete")])
    return scores, null


def write_tables(run_root, truth_dir, out_dir, scales=None, detectors=DETECTORS,
                 pad_bp=DEFAULT_PAD_BP, knn_dir=None, index=None, candidate_dir=None):
    """Write four window tables and, when requested, two separate union tables."""
    data = collect(run_root, truth_dir, scales=scales, detectors=detectors,
                   pad_bp=pad_bp, knn_dir=knn_dir)
    expected = expected_loci(index) if index else {}
    if expected:
        # The index count is per class; apply it to every scale actually scored.
        scales_seen = sorted({r["scale"] for r in data["records"]})
        expected = {s: expected.get("*", {}) for s in scales_seen}

    t1 = table1_class_scale(data["records"], expected_loci=expected)
    windows = (pd.concat(data["windows"], ignore_index=True)
               if data["windows"] else pd.DataFrame())
    t2 = table2_effect_auroc(windows)
    t3 = table3_calibration(data["calibration"])
    t4 = table4_null_fpr(data["identity"], detectors=detectors)

    tables = list(zip(TABLES, (t1, t2, t3, t4)))
    if candidate_dir is not None:
        union, null = candidate_union_tables(candidate_dir, truth_dir, index, pad_bp=pad_bp)
        tables.extend([("candidate_union_scores.csv", union),
                       ("candidate_union_null_fpr.csv", null)])

    os.makedirs(out_dir, exist_ok=True)
    paths = []
    for name, frame in tables:
        path = os.path.join(out_dir, name)
        frame.to_csv(path, index=False)
        paths.append(path)
    return paths


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", default=DEFAULT_RUN_ROOT,
                    help="pipeline run root holding window_scales/r*")
    ap.add_argument("--truth", default=DEFAULT_TRUTH,
                    help="directory of <locus>__<class>.tsv truth files")
    ap.add_argument("--out", default=DEFAULT_OUT,
                    help="output directory for the four CSVs")
    ap.add_argument("--index", default=DEFAULT_INDEX,
                    help="simulation index TSV, for the per-class denominators")
    ap.add_argument("--scales", nargs="*", default=None,
                    help="window scales (default: every one with metrics)")
    ap.add_argument("--detector", choices=("tw", "topk", "both", "all"),
                    default="all",
                    help="'tw': only the pipeline's significance rule; "
                         "'topk': only the ranking rule at --k; 'both': the two; "
                         "'all' (default): tw plus topk at k=1,3,5,10")
    ap.add_argument("--metric", default="MSE",
                    help="metric ranked by the topk detector")
    ap.add_argument("--k", type=int, default=3,
                    help="windows kept by the topk detector when --detector is "
                         "'topk' or 'both'")
    ap.add_argument("--alpha", type=float, default=0.05,
                    help="tw_pvalue threshold for the tw detector")
    ap.add_argument("--pad-bp", type=int, default=DEFAULT_PAD_BP,
                    help="widening applied to each truth region")
    ap.add_argument("--knn-dir", default=None,
                    help="root of knn_empirical_pvalue outputs (table 3); "
                         "without outputs table 3 is marked awaiting_knn_stage")
    ap.add_argument("--candidate-dir", default=None,
                    help="optional multiscale/r* root; require complete candidate_union.tsv "
                         "files from --index and write two separate union score tables")
    args = ap.parse_args(argv)

    if args.detector == "all":
        detectors = DETECTORS
    elif args.detector == "both":
        detectors = [DETECTORS[0],
                     {"label": f"topk_{args.metric}_k{args.k}",
                      "detector": "topk", "metric": args.metric,
                      "k": args.k, "alpha": args.alpha}]
    else:
        detectors = [{"label": (f"tw@{args.alpha}"
                                if args.detector == "tw"
                                else f"topk_{args.metric}_k{args.k}"),
                      "detector": args.detector, "metric": args.metric,
                      "k": args.k, "alpha": args.alpha}]

    paths = write_tables(run_root=args.run, truth_dir=args.truth,
                         out_dir=args.out, scales=args.scales,
                         detectors=detectors, pad_bp=args.pad_bp,
                         knn_dir=args.knn_dir, index=args.index,
                         candidate_dir=args.candidate_dir)
    for path in paths:
        frame = pd.read_csv(path)
        print(f"[ok] {os.path.basename(path)}: {len(frame)} rows -> {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
