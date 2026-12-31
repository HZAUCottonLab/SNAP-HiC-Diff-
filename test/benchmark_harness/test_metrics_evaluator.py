import numpy as np
import pandas as pd
import pytest

from benchmark import metrics_evaluator as metrics
from benchmark.resampling import block_labels, bootstrap_mean
from benchmark.schema import read_table

SIZES = {"chr1": 100_000_000, "chr2": 15_000_000}


def calls(scores, called=None, **extra):
    scores = np.asarray(scores, float)
    order = np.argsort(np.argsort(-scores, kind="stable"), kind="stable") + 1
    return pd.DataFrame({"tool": "TADCompare", "chrom": "chr1", "point_bp": np.arange(len(scores)) * 2_000_000 + 10000,
                         "score": scores, "rank": order, "pvalue": np.nan, "direction": "weakened_in_B",
                         "called_default": True if called is None else called, **extra})


def test_blocks_follow_the_contract():
    labels = block_labels(["chr1", "chr1", "chr2", "chr2"], [0, 5_000_000, 0, 14_000_000], SIZES)
    assert labels.tolist() == ["chr1:0", "chr1:1", "chr2:0", "chr2:0"]


def test_bootstrap_interval_covers_block_effects_and_needs_two_blocks():
    """Loci of one block share an effect; an interval that ignored blocks would cover far less often."""
    rng, blocks, covered = np.random.default_rng(1), np.repeat(np.arange(40), 10), []
    for _ in range(300):
        values = 0.5 + rng.normal(0, 1, 40)[blocks] + rng.normal(0, 1, 400)
        result = bootstrap_mean(values, blocks)
        covered.append(result["ci_low"] < 0.5 < result["ci_high"])
    assert 0.90 <= np.mean(covered) <= 0.98
    alone = bootstrap_mean([1.0, 2.0], ["x", "x"])
    assert alone["value"] == 1.5 and np.isnan(alone["ci_low"])


def test_short_lists_are_flagged_and_never_padded():
    sets = metrics.operating_sets(calls([5, 4, 3, 2], [True, True, False, True]), top_k=5, threshold=3.0)
    chosen, note = sets["top_5"]
    assert chosen["score"].tolist() == [5, 4, 2] and note == {"n": 3, "requested": 5, "shortage": True}
    assert sets["equal_fpr"][0]["score"].tolist() == [5, 4, 3]
    assert len(sets["unfiltered"][0]) == 3


def test_min_n_ignores_the_ablation_and_chess():
    tables = {"SNAP-HiC-Diff": calls(range(9)), "TADCompare": calls(range(6)), "CHESS": calls(range(2)),
              "cooltools_delta_BS": calls(range(3))}
    assert metrics.min_n(tables) == 6


def test_equal_fpr_is_the_smallest_threshold_that_meets_the_target():
    rng = np.random.default_rng(0)
    pairs = {name: (rng.exponential(1, 500), 10_000) for name in "abcdef"}
    result = metrics.calibrate_equal_fpr(pairs, 0.001)
    rate = lambda t: np.mean([(scores >= t).sum() / n for scores, n in pairs.values()])
    assert rate(result["threshold"]) <= 0.001 < rate(np.nextafter(result["threshold"], -np.inf)) + 1 / 60_000
    every = np.sort(np.concatenate([scores for scores, _ in pairs.values()]))
    below = every[every < result["threshold"]].max()
    assert rate(below) > 0.001
    assert len(result["held_out_fpr"]) == 6
    assert result["held_out_min"] <= result["held_out_mean"] <= result["held_out_max"]


def test_a_tool_with_tied_top_scores_cannot_reach_the_target():
    result = metrics.calibrate_equal_fpr({"a": ([300.0] * 50, 1000), "b": ([300.0] * 40, 1000)}, 0.001)
    assert not result["eligible"] and np.isnan(result["threshold"])


def test_threshold_transfer_needs_the_same_context():
    context = {"tool": "TADCompare", "track": "unified_20kb", "species": "human", "protocol": "Hi-C",
               "cis_contacts": 100}
    assert metrics.transfer_threshold({"threshold": 2.0}, context, {**context, "cis_contacts": 109}) == 2.0
    for change in ({"species": "mouse"}, {"protocol": "Micro-C"}, {"tool": "CHESS"}, {"cis_contacts": 150}):
        with pytest.raises(ValueError):
            metrics.transfer_threshold({"threshold": 2.0}, context, {**context, **change})


def test_direction_consistency_drops_unresolved_and_subtracts_background():
    table = calls(range(20))
    table["direction"] = ["weakened_in_B"] * 12 + ["strengthened_in_B"] * 4 + ["unresolved"] * 4
    result = metrics.direction_consistency(table, SIZES, ["weakened_in_B", "strengthened_in_B", "unresolved"])
    assert result["value"] == 0.75 and result["n"] == 16 and result["n_unresolved"] == 4
    assert result["minus_background"] == 0.25
    with pytest.raises(ValueError, match="no boundary direction"):
        metrics.direction_consistency(table.assign(tool="CHESS"), SIZES)


def test_average_precision_matches_scikit_learn_with_ties():
    average_precision_score = pytest.importorskip("sklearn.metrics").average_precision_score
    rng = np.random.default_rng(5)
    for _ in range(20):
        labels, scores = rng.random(60) < 0.3, rng.integers(0, 8, 60).astype(float)
        assert metrics.average_precision(labels, scores) == pytest.approx(average_precision_score(labels, scores))


def test_average_precision_equals_the_legacy_formula_without_ties():
    rng = np.random.default_rng(6)
    for n in (5, 60, 2000):
        labels, scores = rng.random(n) < 0.3, rng.permutation(n) / 7
        labels[0] = True
        assert abs(metrics.average_precision(labels, scores) - metrics.average_precision_legacy(labels, scores)) < 1e-15


def test_boundaries_without_a_call_are_one_tied_group():
    scores, orders = np.full(4, -np.inf), ([1, 1, 0, 0], [0, 0, 1, 1], [1, 0, 1, 0])
    assert [metrics.average_precision(np.array(labels, bool), scores) for labels in orders] == [0.5, 0.5, 0.5]
    legacy = [metrics.average_precision_legacy(np.array(labels, bool), scores) for labels in orders]
    assert legacy[0] > legacy[2] > legacy[1]                                # the order of the file decided


@pytest.mark.parametrize("missed", [0, 25])
def test_average_precision_does_not_depend_on_the_order_of_ties(missed):
    rng = np.random.default_rng(7)
    labels, scores = rng.random(80) < 0.4, rng.integers(0, 6, 80).astype(float)
    scores[:missed] = -np.inf
    first = metrics.average_precision(labels, scores)
    for _ in range(20):
        order = rng.permutation(80)
        assert metrics.average_precision(labels[order], scores[order]) == first
    groups = [scores >= value for value in np.unique(scores)[::-1]]           # the definition, group by group
    recall = np.array([0, *(labels[g].sum() / labels.sum() for g in groups)])
    assert first == pytest.approx(sum(np.diff(recall) * [labels[g].mean() for g in groups]), abs=1e-12)


def test_average_precision_refuses_nan_and_needs_a_positive():
    with pytest.raises(ValueError, match="without NaN"):
        metrics.average_precision(np.array([True, False]), np.array([1.0, np.nan]))
    assert np.isnan(metrics.average_precision(np.zeros(3, bool), np.arange(3.0)))


def test_near_peaks_matches_brute_force_with_nested_peaks():
    rng = np.random.default_rng(2)
    start = rng.integers(0, 90_000, 30)
    peaks = pd.DataFrame({"chrom": "chr1", "start": start, "end": start + rng.integers(1, 20_000, 30)})
    points = pd.DataFrame({"chrom": "chr1", "point_bp": rng.integers(0, 120_000, 200)})
    brute = [bool(((peaks["start"] <= p + 500) & (peaks["end"] > p - 500)).any()) for p in points["point_bp"]]
    assert metrics.near_peaks(points, peaks, 500).tolist() == brute


def test_cobound_auprc_and_top_k_enrichment():
    baseline = pd.DataFrame({"chrom": "chr1", "point_bp": np.arange(10) * 2_000_000 + 10000})
    peaks = pd.DataFrame({"chrom": "chr1", "start": [0, 2_000_000], "end": [20000, 2_020_000]})
    ranked = calls([9, 8, 1, 1])
    result = metrics.cobound_auprc(baseline, ranked, peaks, peaks)
    assert result == {"auprc": 1.0, "auprc_legacy": 1.0, "prevalence": 0.2, "n": 10}
    units = pd.DataFrame({"chrom": "chr1", "start": np.arange(0, 20_000_000, 20000)}).assign(
        end=lambda frame: frame["start"] + 20000)
    enrichment = metrics.top_k_peak_enrichment(ranked, units, peaks, 2, SIZES)
    assert enrichment["value"] == pytest.approx(1 / enrichment["background_share"])


def summary_inputs():
    cells = [(tool, "c", "null", "unified_20kb") for tool in ("DiffDomain", "CHESS")]
    outcomes = pd.DataFrame([dict(zip(metrics.CELL_KEY, cell)) for cell in cells])
    outcomes["outcome"], outcomes["reason"] = ["success", "timeout"], ["", "timeout: limits 86400 s"]
    result = {**dict(zip(metrics.CELL_KEY, cells[0])), "endpoint": "E1", "metric": "FDP_null", "value": 0.01}
    return cells, outcomes, result


def test_summary_keeps_failed_cells(tmp_path):
    cells, outcomes, result = summary_inputs()
    metrics.write_summary([result], outcomes, cells, tmp_path / "s.tsv")
    table = read_table(tmp_path / "s.tsv").set_index("tool")
    assert table.loc["CHESS", "outcome"] == "timeout" and np.isnan(table.loc["CHESS", "value"])
    assert table.loc["DiffDomain", "value"] == 0.01


def test_summary_refuses_silent_gaps_composites_and_scored_failures(tmp_path):
    cells, outcomes, result = summary_inputs()
    path = tmp_path / "s.tsv"
    with pytest.raises(ValueError, match="without a recorded outcome"):
        metrics.write_summary([result], outcomes, [*cells, ("SNAP", "c", "null", "unified_20kb")], path)
    with pytest.raises(ValueError, match="no composite"):
        metrics.write_summary([{**result, "endpoint": "overall"}], outcomes, cells, path)
    with pytest.raises(ValueError, match="failed cell"):
        metrics.write_summary([{**result, "tool": "CHESS"}], outcomes, cells, path)
    assert not path.exists()


def test_e4_uses_the_union_tier_at_the_primary_flank():
    table = pd.DataFrame({"tier": ["G1_4_union", "G1_4_union", "G1_sequence"], "flank_bp": [0, 20000, 20000],
                          "log2_obs_exp": [5.0, 1.0, 2.0], "obs_exp_ci_low": [9.0, 1.2, 1.6],
                          "obs_exp_ci_high": [20, 2.5, 5], "n_queries": 50, "odds_ratio": 2.2})
    first, second = metrics.e4_rows(table)
    assert first["value"] == 1.0 and first["ci_low"] == pytest.approx(np.log2(1.2)) and second["value"] == 2.2
    assert metrics.gap_fails(table) and not metrics.gap_fails(table.iloc[:2])


def test_the_resolution_control_does_not_set_min_n():
    tables = {"TADCompare": pd.DataFrame({"called_default": [True] * 5}),
              "cooltools_delta_IS_4kb": pd.DataFrame({"called_default": [True]})}
    assert metrics.min_n(tables) == 5


def test_the_whole_genome_universe_never_fails_the_gap_endpoint():
    row = {"tier": "G1_4_union", "flank_bp": 20000}
    table = pd.DataFrame([{**row, "universe": "tool_evaluable", "obs_exp_ci_low": 1.2},
                          {**row, "universe": "whole_genome", "obs_exp_ci_low": 3.0}])
    assert not metrics.gap_fails(table)
    table["obs_exp_ci_low"] = [3.0, 1.2]
    assert metrics.gap_fails(table)
