"""Detection scoring and the four benchmark tables.

Five properties are load-bearing, and each is pinned here rather than trusted:

1. A detection that lands on a truth region is a true positive, and a detection
   that lands on nothing is a false positive -- including when the truth is
   empty (a scored locus where nothing changed has NO true positives, and every
   detection there is a false alarm; that is the whole point of scoring it).

2. A truth region is counted ONCE, however many sliding windows cover it. At
   w25 a window is 102.4 kb on a 20.48 kb step, so one 123 kb truth region is
   covered by five or six windows. Counting a TP per window would report recall
   above 1 on a single region, and on bench20 the top-ranked window routinely
   spans two nearby regions (measured: k=1 gives 2 region hits against 4 truth
   regions on ``L00000__ctcf_insert``). Precision is therefore over CANDIDATES
   and recall over REGIONS; the two units are different and the docstring says
   so instead of hiding it.

3. Every class x scale cell reports recall over ITS OWN denominator. At 300
   loci ``ctcf_delete`` has 26 eligible loci, not 300; a cell with n=26 must say
   n=26. Nothing is pooled across classes or across loci with different truth.

4. ``random_insert`` is the unscored null pool that feeds the KNN background
   and must never enter tables 1-3; ``identity`` is the false-positive control
   and appears only in table 4.

5. Table 3's calibration needs the KNN stage's empirical p-values, which do not
   exist yet. The table is emitted MARKED as awaiting that stage, never filled
   with numbers that were not measured.
"""
import math
import os
import sys

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from akita_perturb.scripts import evaluate as ev  # noqa: E402


def _truth(rows):
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def _cand(rows):
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def _record(**kw):
    """One per-locus scoring record with every field the tables read."""
    base = dict(scale="w25", perturbation="ctcf_insert", locus="L00000",
                detector="tw", tp=1, fp=0, fn=0, n_candidates=1,
                n_truth_regions=1, n_regions_found=1,
                precision=1.0, recall=1.0, f1=1.0)
    base.update(kw)
    return base


# ---------------------------------------------------------------------------
# score_detections -- the brief's two named tests, verbatim in substance
# ---------------------------------------------------------------------------

def test_exact_hit():
    cand = pd.DataFrame([{"chrom": "chr1", "start": 100, "end": 200}])
    truth = pd.DataFrame([{"chrom": "chr1", "start": 120, "end": 180}])
    r = ev.score_detections(cand, truth)
    assert r["tp"] == 1 and r["fp"] == 0 and r["fn"] == 0


def test_empty_truth_counts_as_false_positive():
    cand = pd.DataFrame([{"chrom": "chr1", "start": 100, "end": 200}])
    truth = pd.DataFrame(columns=["chrom", "start", "end"])
    r = ev.score_detections(cand, truth)
    assert r["fp"] == 1 and r["precision"] == 0.0


# ---------------------------------------------------------------------------
# Padding, units, and boundary behaviour
# ---------------------------------------------------------------------------

def test_padding_is_what_turns_a_near_miss_into_a_hit():
    """A candidate 40 kb short of the truth hits only with pad_bp >= 40 kb.

    ``pad_bp`` exists because a detector's window grid cannot align with an
    affected region: the truth is derived on bins, the detector reports
    windows, and a window that stops one window short of a region is still a
    detection of that region. Without padding it is a double miss (a false
    positive AND a false negative).
    """
    cand = _cand([{"chrom": "chr1", "start": 100_000, "end": 160_000}])
    truth = _truth([{"chrom": "chr1", "start": 200_000, "end": 300_000}])
    bare = ev.score_detections(cand, truth, pad_bp=0)
    assert bare["tp"] == 0 and bare["fp"] == 1 and bare["fn"] == 1
    padded = ev.score_detections(cand, truth, pad_bp=50_000)
    assert padded["tp"] == 1 and padded["fp"] == 0 and padded["fn"] == 0


def test_a_region_is_counted_once_however_many_windows_cover_it():
    """Twelve overlapping windows over one region: recall is 1.0, not 10x1.

    Recall counts REGIONS found; precision counts CANDIDATES. Conflating them
    is what produced a measured tp=2 / fp=-1 on bench20's single-window query.
    """
    truth = _truth([{"chrom": "chr1", "start": 1000, "end": 5000}])
    cand = _cand([{"chrom": "chr1", "start": s, "end": s + 2000}
                  for s in range(0, 6000, 500)])
    # pad_bp=0 keeps the two windows beyond the region's right edge MISSES;
    # at the default 50 kb they (correctly) count as hits and the test would
    # no longer separate the two units.
    r = ev.score_detections(cand, truth, pad_bp=0)
    assert r["fn"] == 0 and r["recall"] == 1.0
    assert r["tp"] == 10 and r["fp"] == 2       # candidates, not regions
    assert r["n_candidates"] == 12
    assert r["precision"] == pytest.approx(10 / 12)


def test_a_candidate_straddling_two_regions_is_one_detection():
    truth = _truth([{"chrom": "chr1", "start": 1000, "end": 2000},
                    {"chrom": "chr1", "start": 3000, "end": 4000}])
    cand = _cand([{"chrom": "chr1", "start": 500, "end": 5000}])
    r = ev.score_detections(cand, truth)
    assert r["tp"] == 1 and r["fp"] == 0 and r["fn"] == 0
    assert r["recall"] == 1.0 and r["precision"] == 1.0


def test_a_detection_on_another_chromosome_never_hits():
    cand = _cand([{"chrom": "chr2", "start": 100, "end": 200}])
    truth = _truth([{"chrom": "chr1", "start": 100, "end": 200}])
    r = ev.score_detections(cand, truth)
    assert r["tp"] == 0 and r["fp"] == 1 and r["fn"] == 1


def test_mixed_case_precision_recall_f1():
    truth = _truth([{"chrom": "chr1", "start": 0, "end": 100},
                    {"chrom": "chr1", "start": 1000, "end": 1100}])
    cand = _cand([{"chrom": "chr1", "start": 50, "end": 60},     # hits region 1
                  {"chrom": "chr1", "start": 1050, "end": 1060},  # hits region 2
                  {"chrom": "chr1", "start": 5000, "end": 6000}])  # miss
    # pad_bp=0: the third candidate is meant to MISS, and a 50 kb pad would
    # reach region 2's right edge at 1100.
    r = ev.score_detections(cand, truth, pad_bp=0)
    assert (r["tp"], r["fp"], r["fn"]) == (2, 1, 0)
    assert r["precision"] == pytest.approx(2 / 3)
    assert r["recall"] == 1.0
    assert r["f1"] == pytest.approx(2 * (2 / 3) * 1.0 / (2 / 3 + 1.0))


def test_no_candidates_and_no_truth_is_all_zero_not_a_perfect_score():
    r = ev.score_detections(_cand([]), _truth([]))
    assert (r["tp"], r["fp"], r["fn"]) == (0, 0, 0)
    assert r["precision"] == 0.0 and r["recall"] == 0.0 and r["f1"] == 0.0


# ---------------------------------------------------------------------------
# AUROC for table 2
# ---------------------------------------------------------------------------

def test_auroc_perfect_and_reversed():
    scores = [1.0, 2.0, 3.0, 4.0]
    labels = [0, 0, 1, 1]
    assert ev.auroc(scores, labels) == 1.0
    assert ev.auroc(list(reversed(scores)), labels) == 0.0


def test_auroc_ties_count_as_half():
    assert ev.auroc([1.0, 1.0], [0, 1]) == 0.5


def test_auroc_is_nan_when_one_class_is_absent():
    assert math.isnan(ev.auroc([1.0, 2.0], [1, 1]))
    assert math.isnan(ev.auroc([], []))


# ---------------------------------------------------------------------------
# Detector construction from the pipeline's own window metrics
# ---------------------------------------------------------------------------

def _metrics():
    return pd.DataFrame([
        {"chrom": "chr1", "window_id": 0, "window_start": 0,
         "window_end": 1000, "MSE": 0.01, "tw_pvalue": 0.9},
        {"chrom": "chr1", "window_id": 1, "window_start": 500,
         "window_end": 1500, "MSE": 0.50, "tw_pvalue": 1e-9},
        {"chrom": "chr1", "window_id": 2, "window_start": 1000,
         "window_end": 2000, "MSE": 0.20, "tw_pvalue": 0.001},
    ])


def test_topk_detector_takes_the_k_highest_metric():
    det = ev.build_detections(_metrics(), detector="topk", metric="MSE", k=2)
    assert list(det["window_id"]) == [1, 2]
    assert list(det["start"]) == [500, 1000]
    assert list(det["end"]) == [1500, 2000]


def test_threshold_detector_uses_the_pipeline_significance_rule():
    det = ev.build_detections(_metrics(), detector="tw", alpha=0.05)
    assert list(det["window_id"]) == [1, 2]
    # A NaN p-value is not a call: the identity pair writes NaN tw_statistic
    # with p=1.0, and anything that cannot be compared must never fire.
    m = _metrics()
    m.loc[2, "tw_pvalue"] = float("nan")
    det = ev.build_detections(m, detector="tw", alpha=0.05)
    assert list(det["window_id"]) == [1]


def test_unknown_detector_is_an_error_not_a_silent_empty_set():
    with pytest.raises(ValueError):
        ev.build_detections(_metrics(), detector="magic")


# ---------------------------------------------------------------------------
# Table 1 -- per-class denominators, never pooled
# ---------------------------------------------------------------------------

def test_table1_reports_each_class_over_its_own_denominator():
    records = [
        # ctcf_delete: 2 loci, one region each, one perfect and one all-miss.
        _record(perturbation="ctcf_delete", locus="L00000", tp=1, fp=0, fn=0,
                n_candidates=1, n_truth_regions=1, n_regions_found=1,
                precision=1.0, recall=1.0, f1=1.0),
        _record(perturbation="ctcf_delete", locus="L00003", tp=0, fp=1, fn=1,
                n_candidates=1, n_truth_regions=1, n_regions_found=0,
                precision=0.0, recall=0.0, f1=0.0),
        # ctcf_insert: 1 locus, one region, hit.
        _record(perturbation="ctcf_insert", locus="L00001", tp=1, fp=1, fn=0,
                n_candidates=2, n_truth_regions=1, n_regions_found=1,
                precision=0.5, recall=1.0, f1=2 / 3),
    ]
    t = ev.table1_class_scale(records).set_index("perturbation")
    d = t.loc["ctcf_delete"]
    assert d["n_loci"] == 2 and d["n_truth_regions"] == 2
    assert d["recall"] == pytest.approx(0.5)      # 1 of ITS 2 regions
    assert d["precision"] == pytest.approx(0.5)   # 1 hit of 2 candidates
    i = t.loc["ctcf_insert"]
    assert i["n_loci"] == 1 and i["recall"] == pytest.approx(1.0)
    assert i["precision"] == pytest.approx(0.5)


def test_table1_keeps_a_small_class_small():
    """A class with n=1 must report n=1, not borrow another class's loci."""
    records = [_record(perturbation="ctcf_delete", locus="L00000")]
    records += [_record(perturbation="ctcf_insert", locus=f"L{i:05d}")
                for i in range(20)]
    t = ev.table1_class_scale(records).set_index("perturbation")
    assert t.loc["ctcf_delete", "n_loci"] == 1
    assert t.loc["ctcf_insert", "n_loci"] == 20


def test_table1_refuses_the_unscored_null_pool():
    with pytest.raises(AssertionError):
        ev.table1_class_scale([_record(perturbation="random_insert")])


def test_table1_refuses_the_identity_control():
    with pytest.raises(AssertionError):
        ev.table1_class_scale([_record(perturbation="identity")])


def test_table1_marks_a_partially_scored_class_instead_of_hiding_it():
    records = [_record(locus="L00000"), _record(locus="L00001")]
    t = ev.table1_class_scale(records, expected_loci={"w25": {"ctcf_insert": 3}})
    row = t.iloc[0]
    assert row["n_loci"] == 2 and row["n_loci_expected"] == 3
    assert row["status"] == "partial"


# ---------------------------------------------------------------------------
# Table 2 -- AUROC stratifying on the truth effect size
# ---------------------------------------------------------------------------

def test_table2_auroc_by_effect_bin():
    rows = []
    # Two true positives at strong effect, well above two null windows.
    rows += [dict(scale="w25", perturbation="ctcf_insert", locus="L1",
                  chrom="chr1", window_start=0, window_end=1000,
                  MSE=0.90, truth_effect=0.30)]
    rows += [dict(scale="w25", perturbation="ctcf_insert", locus="L1",
                  chrom="chr1", window_start=500, window_end=1500,
                  MSE=0.80, truth_effect=0.28)]
    rows += [dict(scale="w25", perturbation="ctcf_insert", locus="L1",
                  chrom="chr1", window_start=2000, window_end=3000,
                  MSE=0.01, truth_effect=float("nan"))]
    rows += [dict(scale="w25", perturbation="ctcf_insert", locus="L1",
                  chrom="chr1", window_start=2500, window_end=3500,
                  MSE=0.02, truth_effect=float("nan"))]
    t = ev.table2_effect_auroc(pd.DataFrame(rows), metrics=("MSE",))
    # 0.28 and 0.30 fall either side of the [0.20,0.30) edge, so the two
    # positives land in different bins and each is scored against the same two
    # null windows. Both separate perfectly.
    assert set(t["effect_bin"]) == {"[0.20,0.30)", "[0.30,inf)"}
    assert (t["n_pos"] == 1).all() and (t["n_neg"] == 2).all()
    assert np.allclose(t["auroc"].to_numpy(dtype=float), 1.0)

    # Both positives in ONE bin: the bin covers them together.
    both = [dict(r, truth_effect=0.28) for r in rows[:2]] + rows[2:]
    t2 = ev.table2_effect_auroc(pd.DataFrame(both), metrics=("MSE",))
    assert len(t2) == 1 and t2.iloc[0]["n_pos"] == 2
    assert t2.iloc[0]["n_neg"] == 2 and t2.iloc[0]["auroc"] == pytest.approx(1.0)


def test_table2_reports_every_metric_as_a_change_score():
    """A metric where LOW means changed must score like one where HIGH does.

    SSIM, Spearman and NCC all fall as two maps diverge. Left raw, the
    strongest ctcf_delete bin scored SSIM 0.024 -- which reads as a broken
    metric when it is the second-best one seen backwards. The applied sign is
    recorded in ``direction`` so the number can be undone.
    """
    rows = [
        dict(scale="w25", perturbation="ctcf_insert", locus="L1", chrom="chr1",
             window_start=0, window_end=1000, MSE=0.90, SSIM=0.10,
             truth_effect=0.30),
        dict(scale="w25", perturbation="ctcf_insert", locus="L1", chrom="chr1",
             window_start=500, window_end=1500, MSE=0.80, SSIM=0.20,
             truth_effect=0.28),
        dict(scale="w25", perturbation="ctcf_insert", locus="L1", chrom="chr1",
             window_start=2000, window_end=3000, MSE=0.01, SSIM=0.99,
             truth_effect=float("nan")),
        dict(scale="w25", perturbation="ctcf_insert", locus="L1", chrom="chr1",
             window_start=2500, window_end=3500, MSE=0.02, SSIM=0.98,
             truth_effect=float("nan")),
    ]
    t = ev.table2_effect_auroc(pd.DataFrame(rows), metrics=("MSE", "SSIM"))
    by = {(r["metric"], r["effect_bin"]): r for r in t.to_dict("records")}
    mse = by[("MSE", "[0.30,inf)")]
    assert mse["auroc"] == pytest.approx(1.0)
    assert mse["direction"] == "higher"
    # Smaller SSIM = more changed, so the same pair ranks perfectly.
    ssim = by[("SSIM", "[0.20,0.30)")]
    assert ssim["auroc"] == pytest.approx(1.0)
    assert ssim["direction"] == "lower"


def test_table2_never_invents_a_bin_with_no_positives():
    rows = [dict(scale="w25", perturbation="ctcf_insert", locus="L1",
                 chrom="chr1", window_start=0, window_end=1000,
                 MSE=0.01, truth_effect=float("nan"))]
    assert ev.table2_effect_auroc(pd.DataFrame(rows), metrics=("MSE",)).empty


# ---------------------------------------------------------------------------
# Table 3 -- calibration, built but honestly marked as awaiting the KNN stage
# ---------------------------------------------------------------------------

def test_calibration_is_marked_awaiting_when_no_knn_output_exists():
    t = ev.table3_calibration([])
    assert len(t) == 1
    assert t.iloc[0]["status"] == "awaiting_knn_stage"
    assert pd.isna(t.iloc[0]["observed_hit_rate"])


def test_calibration_bins_predicted_pvalues_and_reports_observed_rates():
    # Ten windows: the five with tiny predicted p all hit; of the five with
    # large p, one hits. A calibrated score would put the hit rate near the
    # bin's own p value; this one separates, which is what the table reports.
    windows = []
    for i in range(5):
        windows.append(dict(scale="w25", perturbation="ctcf_insert",
                            locus="L1", chrom="chr1", window_start=i * 100,
                            window_end=i * 100 + 100, metric="MSE",
                            empirical_pvalue=0.001 + i * 0.001,
                            truth_effect=0.3))
    for i in range(5):
        windows.append(dict(scale="w25", perturbation="ctcf_insert",
                            locus="L1", chrom="chr1", window_start=1000 + i * 100,
                            window_end=1100 + i * 100, metric="MSE",
                            empirical_pvalue=0.6,
                            truth_effect=0.3 if i == 0 else float("nan")))
    t = ev.table3_calibration(windows)
    assert "status" in t.columns
    assert set(t["status"]) == {"scored"}
    small = t[t["bin_lo"] < 0.01].iloc[0]
    assert small["n_windows"] == 5 and small["observed_hit_rate"] == pytest.approx(1.0)
    large = t[t["bin_lo"] >= 0.5].iloc[0]
    assert large["n_windows"] == 5 and large["observed_hit_rate"] == pytest.approx(0.2)


# ---------------------------------------------------------------------------
# Table 4 -- the identity false-positive control
# ---------------------------------------------------------------------------

def test_table4_reports_flagged_windows_over_all_identity_windows():
    identity = {"w25": {"L00000__identity__ctrl_vs_pert": _metrics()}}
    # Windows 1 and 2 have p < 0.05; window 0 does not.
    t = ev.table4_null_fpr(identity, detector="tw", alpha=0.05)
    row = t.iloc[0]
    assert row["perturbation"] == "identity"
    assert row["n_windows"] == 3 and row["n_flagged"] == 2
    assert row["fpr"] == pytest.approx(2 / 3)


def test_table4_is_zero_when_the_control_is_flat():
    flat = _metrics()
    flat["tw_pvalue"] = 1.0
    t = ev.table4_null_fpr({"w25": {"L00000__identity__ctrl_vs_pert": flat}},
                           detector="tw", alpha=0.05)
    assert t.iloc[0]["fpr"] == 0.0


def test_table4_never_reads_a_scored_class():
    with pytest.raises(AssertionError):
        ev.table4_null_fpr({"w25": {"L00000__ctcf_insert__ctrl_vs_pert": _metrics()}},
                           detector="tw", alpha=0.05)


# ---------------------------------------------------------------------------
# End-to-end on the artifacts that exist: bench20 at w25
# ---------------------------------------------------------------------------

BENCH = os.path.join(os.path.dirname(HERE), "results", "bench20")
RUNS = os.path.join(os.path.dirname(HERE), "runs")
TRUTH = os.path.join(os.path.dirname(HERE), "results", "truth")

have_bench = pytest.mark.skipif(
    not (os.path.isfile(os.path.join(BENCH, "index.tsv"))
         and os.path.isdir(TRUTH)),
    reason="bench20 index or truth not generated")


@have_bench
def test_end_to_end_writes_four_tables_with_the_scored_classes_only():
    import tempfile

    truth = ev.truth_index(TRUTH)
    assert set(truth) and {c for _, c in truth} == set(ev.SCORED_CLASSES)

    scales = ev.discover_scales(RUNS, scales=["w25"])
    assert "w25" in scales

    with tempfile.TemporaryDirectory() as tmp:
        out = ev.write_tables(run_root=RUNS, truth_dir=TRUTH, out_dir=tmp,
                              scales=["w25"])
        names = {os.path.basename(p) for p in out}
        assert names == {"table1_class_scale.csv", "table2_effect_auroc.csv",
                         "table3_calibration.csv", "table4_null_fpr.csv"}

        t1 = pd.read_csv(os.path.join(tmp, "table1_class_scale.csv"))
        assert set(t1["perturbation"]) == set(ev.SCORED_CLASSES)
        assert "random_insert" not in set(t1["perturbation"])
        assert "identity" not in set(t1["perturbation"])
        # Each class carries the count it was actually scored over: 4 loci for
        # ctcf_delete on bench20, 20 for the others -- never a shared 20.
        by_class = t1.groupby("perturbation")["n_loci"].max().to_dict()
        assert by_class["ctcf_delete"] == 4
        assert by_class["ctcf_insert"] == 20
        # Every detector gets its own row per class cell.
        assert set(t1["detector"]) == {d["label"] for d in ev.DETECTORS}

        t2 = pd.read_csv(os.path.join(tmp, "table2_effect_auroc.csv"))
        assert not t2.empty and set(t2["direction"]) == {"higher", "lower"}

        t3 = pd.read_csv(os.path.join(tmp, "table3_calibration.csv"))
        assert set(t3["status"]) == {"awaiting_knn_stage"}

        t4 = pd.read_csv(os.path.join(tmp, "table4_null_fpr.csv"))
        by_det = t4.set_index("detector")
        # The significance rule never fires on a pair whose two arms are the
        # same sequence: 49 windows x 20 loci, MSE exactly 0, p exactly 1.
        assert by_det.loc["tw@0.05", "fpr"] == 0.0
        # A top-k detector ALWAYS returns k windows per comparison, so on a
        # null it must flag exactly k of them. That is the floor any top-k
        # operating point pays and the reason table 1 reads it beside recall.
        n_comparisons = 20           # identity loci in bench20
        for k in (1, 3, 5, 10):
            row = by_det.loc[f"topk_MSE_k{k}"]
            assert row["n_flagged"] == k * n_comparisons
            assert row["fpr"] == pytest.approx(k * n_comparisons /
                                               row["n_windows"])


@have_bench
def test_end_to_end_is_deterministic():
    import tempfile

    with tempfile.TemporaryDirectory() as a, tempfile.TemporaryDirectory() as b:
        ev.write_tables(run_root=RUNS, truth_dir=TRUTH, out_dir=a,
                        scales=["w25"])
        ev.write_tables(run_root=RUNS, truth_dir=TRUTH, out_dir=b,
                        scales=["w25"])
        for name in ("table1_class_scale.csv", "table2_effect_auroc.csv",
                     "table4_null_fpr.csv"):
            with open(os.path.join(a, name)) as fa, open(os.path.join(b, name)) as fb:
                assert fa.read() == fb.read()
