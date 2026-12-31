"""Locus-level FDR against replicate null pairs: one fold, two folds, guards and provenance."""
import copy
from itertools import permutations
import json
from pathlib import Path
import shutil
import sys

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import boundary_strength_state as strength
import knn_background as kb
import locus_fdr as lf
import thin_cool

BIN = 20_000
DOWN, UP = lf.DIRECTIONS
P1 = np.array([.001, .002, .2, 1, 1, .04])
P2 = np.array([.002, .001, .001, .003, 1, .03])


def pair(name, n_bins=100, calls=(), units=None):
    """``calls`` are (chrom, bin, signed score); ``n_bins`` is a number (chr1) or {chrom: number}."""
    n_bins = {"chr1": n_bins} if isinstance(n_bins, int) else n_bins
    evaluable = {chrom: np.ones(n, dtype=bool) for chrom, n in n_bins.items()}
    evaluable.update(units or {})
    scores = {chrom: np.full((n, 2), -np.inf) for chrom, n in n_bins.items()}
    for chrom, index, value in calls:
        scores[chrom][index, int(value > 0)] = abs(value)
    return lf.PairScores(name, evaluable, scores)


def noise_pairs(n_pairs, n_bins, rng, site_scale=None, prefix="n"):
    """Every bin called in one direction with a normal score."""
    site_scale = np.ones(n_bins) if site_scale is None else site_scale
    result = []
    for number in range(n_pairs):
        value = site_scale * rng.standard_normal(n_bins)
        scores = np.full((n_bins, 2), -np.inf)
        scores[np.arange(n_bins), (value > 0).astype(int)] = np.abs(value)
        result.append(lf.PairScores(f"{prefix}{number}", {"chr1": np.ones(n_bins, dtype=bool)}, {"chr1": scores}))
    return result


def quiet_pairs(n_pairs, n_bins=100, score=1.0):
    return [pair(f"n{i}", n_bins, [("chr1", 0, score)]) for i in range(n_pairs)]


# ── q-values ─────────────────────────────────────────────────────────────────

def test_golden_vectors():
    np.testing.assert_allclose(lf.adafilter_qvalues(P1, P2), [.003, .003, .25, 1, 1, .2 / 3])
    np.testing.assert_allclose(lf.bh_qvalues(np.maximum(P1, P2)), [.006, .006, .3, 1, 1, .08])


def adafilter_by_definition(p1, p2):
    low, high = np.minimum(p1, p2), np.maximum(p1, p2)
    return np.array([min(min(1, (low <= t).sum() * t / (high <= t).sum()) for t in high[high >= own]) for own in high])


def test_qvalues_follow_the_definition_with_ties_and_any_order():
    rng = np.random.default_rng(2)
    for _ in range(30):
        p1, p2 = rng.integers(1, 21, (2, 40)) / 20 * rng.choice([1, .1], (2, 40))
        q = lf.adafilter_qvalues(p1, p2)
        np.testing.assert_allclose(q, adafilter_by_definition(p1, p2))
        order = rng.permutation(40)
        np.testing.assert_allclose(lf.adafilter_qvalues(p1[order], p2[order]), q[order])
        high = np.maximum(p1, p2)
        for values in (q, lf.bh_qvalues(high)):
            assert (np.diff(values[np.argsort(high, kind="stable")]) >= -1e-15).all()
            assert all(np.ptp(values[high == t]) == 0 for t in np.unique(high))
        assert (q <= lf.bh_qvalues(high) + 1e-15).all() and (q >= high - 1e-15).all()


@pytest.mark.parametrize("bad", [np.nan, 0.0, -0.1, 1.0001])
def test_invalid_p_values_are_errors(bad):
    with pytest.raises(ValueError):
        lf.adafilter_qvalues(np.array([.5, bad]), np.array([.5, .5]))
    with pytest.raises(ValueError):
        lf.bh_qvalues(np.array([bad]))
    with pytest.raises(ValueError):
        lf.adafilter_qvalues(np.array([.5]), np.array([.5, .5]))


def test_no_units_gives_an_empty_table_with_a_status():
    assert len(lf.adafilter_qvalues(np.empty(0), np.empty(0))) == 0
    none = pair("q", 5, units={"chr1": np.zeros(5, dtype=bool)})
    for frame in (lf.single_fold_locus_fdr(none, quiet_pairs(3, 5)),
                  lf.two_fold_adafilter_fdr(none, none, quiet_pairs(3, 5)),
                  lf.two_fold_conservative_fdr(none, none, quiet_pairs(3, 5))):
        assert frame.empty and frame.attrs["status"] == "no_evaluable_units" and frame.attrs["M_c"] == 0


# ── one fold ─────────────────────────────────────────────────────────────────

def test_single_fold_golden_values_keep_uncalled_bins_in_the_denominator():
    query = pair("q", 100, [("chr1", 10, 5.0), ("chr1", 20, -3.0), ("chr1", 30, 1.0)])
    nulls = [pair("a", 100, [("chr1", 1, 4.0), ("chr1", 2, -2.0)]), pair("b", 99, [("chr1", 3, 1.0)])]
    frame = lf.single_fold_locus_fdr(query, nulls).set_index("start")
    np.testing.assert_allclose(frame.loc[[10 * BIN, 20 * BIN, 30 * BIN], "p1"], np.array([1, 2, 4]) / 399)
    np.testing.assert_allclose(frame.loc[[10 * BIN, 20 * BIN, 30 * BIN], "q"], [.501253, .501253, .668338], atol=1e-6)
    assert frame["direction"].tolist() == [UP, DOWN, UP]
    assert frame.attrs["M_c"] == 100 and frame.attrs["n_null_units"] == 398


def test_floor_uses_directed_units():
    assert lf.floor_q(10, 2 * 199) == pytest.approx(20 / 399) and lf.floor_q(10, 2 * 199) > 0.05
    assert lf.floor_q(100, 2 * 20 * 100) <= 0.05 < lf.floor_q(100, 2 * 19 * 100)


# ── fold 2 neighbourhood ─────────────────────────────────────────────────────

def test_dilation_reaches_one_bin_and_stops_at_the_ends():
    low = -np.inf
    np.testing.assert_array_equal(lf.dilate_within_chrom(np.array([low, 3, low, low, 5])), [3, 3, 3, 5, 5])
    np.testing.assert_array_equal(lf.dilate_within_chrom(np.array([2.0])), [2])
    np.testing.assert_array_equal(lf.dilate_within_chrom(np.array([7, low, low, low])), [7, 7, low, low])
    both = lf.dilate_within_chrom(np.array([[1, low], [low, 4], [low, low]]))
    np.testing.assert_array_equal(both, [[1, 4], [1, 4], [low, 4]])


def support_of(fold1_call, fold2_call, n_bins=50, units=None):
    fold1, fold2 = pair("f1", n_bins, [fold1_call]), pair("f2", n_bins, [fold2_call], units)
    chroms = {"chr1": 50, "chr2": 50} if isinstance(n_bins, dict) else 50
    nulls = [pair(f"n{i}", chroms, [("chr1", 5, 1.0)]) for i in range(21)]
    frame = lf.two_fold_adafilter_fdr(fold1, fold2, nulls)
    row = frame[frame["score_1"] > 0]
    assert len(row) == 1
    return row.iloc[0]


@pytest.mark.parametrize("shift, supported", [(-2, False), (-1, True), (0, True), (1, True), (2, False)])
def test_fold2_supports_a_neighbour_with_the_same_sign_only(shift, supported):
    row = support_of(("chr1", 20, 5.0), ("chr1", 20 + shift, 5.0))
    assert (row["p2"] < 1) == supported
    assert (row["fold2_match_start"] == (20 + shift) * BIN) if supported else pd.isna(row["fold2_match_start"])
    assert support_of(("chr1", 20, 5.0), ("chr1", 20 + shift, -5.0))["p2"] == 1


def test_chromosome_ends_never_touch():
    sizes = {"chr1": 50, "chr2": 50}
    assert support_of(("chr1", 49, 5.0), ("chr2", 0, 5.0), sizes)["p2"] == 1
    assert support_of(("chr2", 0, 5.0), ("chr1", 49, 5.0), sizes)["p2"] == 1
    row = support_of(("chr2", 0, 5.0), ("chr2", 1, 5.0), sizes)
    assert row["p2"] < 1 and row["fold2_match_start"] == BIN       # chromosome coordinates


def test_a_bin_that_only_fold_2_evaluates_still_lends_its_score_but_is_no_unit():
    units = {"chr1": np.ones(50, dtype=bool)}
    units["chr1"][20] = False
    fold1 = pair("f1", 50, [("chr1", 21, 5.0)], units)
    frame = lf.two_fold_adafilter_fdr(fold1, pair("f2", 50, [("chr1", 20, 5.0)]), quiet_pairs(21, 50))
    assert frame.attrs["M_c"] == 49 and 20 * BIN not in set(frame["start"])
    assert frame.set_index("start").loc[21 * BIN, "p2"] < 1


def test_the_fold_2_null_is_dilated_like_the_query():
    nulls = [pair(f"n{i}", 50, [("chr1", 10, 2.0), ("chr1", 0, -2.0)]) for i in range(21)]
    fold = pair("f", 50, [("chr1", 20, 2.0)])
    row = lf.two_fold_adafilter_fdr(fold, fold, nulls).set_index("start").loc[20 * BIN]
    assert row["p1"] == pytest.approx((1 + 21 * 2) / (1 + 21 * 100))
    assert row["p2"] == pytest.approx((1 + 21 * (3 + 2)) / (1 + 21 * 100))     # 3 bins inside, 2 at the end


def test_match_position_ties_and_sharing():
    fold1 = pair("f1", 50, [("chr1", 20, 9.0), ("chr1", 21, 9.0), ("chr1", 30, 9.0), ("chr1", 40, -9.0)])
    fold2 = pair("f2", 50, [("chr1", 20, 8.0), ("chr1", 29, 8.0), ("chr1", 31, 8.0), ("chr1", 40, -8.0), ("chr1", 41, -8.0)])
    frame = lf.two_fold_adafilter_fdr(fold1, fold2, quiet_pairs(40, 50))
    own = frame[frame["score_1"] > 0].set_index("start")
    assert (own["fold2_match_start"] // BIN).tolist() == [20, 20, 29, 40]      # itself, then left, then right
    assert own["fold2_match_shared"].tolist() == [True, True, False, False]
    assert not frame.loc[~(frame["score_1"] > 0), "fold2_match_shared"].any()
    confirmed = frame[frame["q"] <= 0.05]
    assert lf.merge_adjacent_bins(confirmed).nunique() == 3 and set(own.index) == set(confirmed["start"])


def test_a_fold_2_only_signal_counts_in_the_filter():
    fold1 = pair("f1", 1000, [("chr1", 10, 5.0)])
    alone, busy = [pair("f2", 1000, [("chr1", 10, 5.0), *more]) for more in
                   ([], [("chr1", 100 + 10 * i, 5.0) for i in range(30)])]
    q = [lf.two_fold_adafilter_fdr(fold1, f, quiet_pairs(21, 1000)).set_index("start").loc[10 * BIN, "q"] for f in (alone, busy)]
    assert q[1] > q[0]


def test_adjacent_means_the_next_bin_of_the_same_chromosome_and_direction():
    rows = [("chr1", 0, UP), ("chr1", 1, UP), ("chr1", 4, DOWN), ("chr1", 3, UP), ("chr2", 5, DOWN), ("chr2", 6, DOWN)]
    frame = pd.DataFrame([(c, b * BIN, d) for c, b, d in rows], columns=["chrom", "start", "direction"],
                         index=[9, 7, 5, 3, 1, 0])
    for order in (frame, frame.sample(frac=1, random_state=1)):
        locus = lf.merge_adjacent_bins(order)
        assert locus.index.equals(order.index) and locus.nunique() == 4
        assert locus[9] == locus[7] and locus[1] == locus[0]
    assert lf.merge_adjacent_bins(frame.iloc[:0]).empty


# ── dependence between null pairs ────────────────────────────────────────────

def dense(values, chrom="chr1"):
    return pd.DataFrame({"chrom": chrom, "start": np.arange(len(values)) * BIN, "abs_delta_bs": np.abs(values)})


def test_bin_correlation_sees_a_shared_site_scale():
    rng = np.random.default_rng(1)
    independent = lf.compute_cross_pair_bin_corr([dense(rng.standard_normal(3000)) for _ in range(8)])
    assert abs(independent["rho"]) < 0.03 and independent["n_pairs"] == 28
    scale = np.exp(rng.normal(0, 1, 3000))
    shared = lf.compute_cross_pair_bin_corr([dense(scale * rng.standard_normal(3000)) for _ in range(8)])
    assert shared["rho"] >= 0.25 and shared["q10"] <= shared["rho"] <= shared["q90"]
    assert lf.choose_method(shared["rho"], 0.0)[0] == "max_p_bh"


def test_bin_correlation_uses_common_bins_and_reports_what_it_cannot_compute():
    rng = np.random.default_rng(1)
    a, b = dense(rng.standard_normal(1500)), dense(rng.standard_normal(1500))
    with pytest.raises(ValueError, match="1000"):
        lf.compute_cross_pair_bin_corr([a.iloc[:1200], b.iloc[300:]])
    result = lf.compute_cross_pair_bin_corr([a, b, dense(np.ones(1500))])
    assert result["rho"] is None and result["n_undefined"] == 2


@pytest.mark.parametrize("rho, pseudo, method", [
    (0.2499, 0.10, "adafilter"), (0.25, 0.0, "max_p_bh"), (0.0, 0.1001, "max_p_bh"), (None, 0.0, "max_p_bh"),
    (np.nan, 0.0, "max_p_bh"), (0.0, None, "max_p_bh"), (0.3, 0.5, "max_p_bh")])
def test_either_check_switches_to_the_conservative_method(rho, pseudo, method):
    chosen, reasons = lf.choose_method(rho, pseudo)
    assert chosen == method and bool(reasons) == (method == "max_p_bh")
    assert len(reasons) == (2 if (rho, pseudo) == (0.3, 0.5) else int(method == "max_p_bh"))


def test_pseudo_two_fold_check_equals_the_plain_procedure_over_ordered_pairs():
    rng = np.random.default_rng(6)
    nulls = noise_pairs(7, 60, rng, np.exp(rng.normal(0, 1, 60)))
    for null in nulls[:3]:
        null.units["chr1"][rng.integers(0, 60, 8)] = False
        null.scores["chr1"][~null.units["chr1"]] = -np.inf
    hits = [bool((lf.two_fold_adafilter_fdr(a, b, [n for n in nulls if n is not a and n is not b])["q"] <= 0.3).any())
            for a, b in permutations(nulls, 2)]
    result = lf.pseudo_two_fold_null_check(nulls, alpha=0.3)
    assert result["n_combinations"] == 42 and result["n_hits"] == sum(hits) and 0 < sum(hits) < 42
    assert result["f_pseudo"] == pytest.approx(np.mean(hits))
    assert lf.pseudo_two_fold_null_check(nulls[::-1], alpha=0.3) == result
    assert lf.pseudo_two_fold_null_check(nulls[:2])["f_pseudo"] is None


def test_equal_noise_keeps_adafilter_and_uneven_noise_falls_back():
    """The site scales are too weak for rho but not for the pseudo two-fold error rate."""
    n_bins, outcome = 3000, {}
    for name, spread in (("equal", 0.0), ("uneven", 0.45)):
        rng = np.random.default_rng([31, int(spread * 100)])
        scale = np.exp(rng.normal(0, spread, n_bins))
        nulls = noise_pairs(21, n_bins, rng, scale)
        rho = lf.compute_cross_pair_bin_corr([dense(n.scores["chr1"].max(axis=1)) for n in nulls])["rho"]
        pseudo = lf.pseudo_two_fold_null_check(nulls)["f_pseudo"]
        errors = {method: 0 for method in ("adafilter", "max_p_bh")}
        for _ in range(20):
            folds = noise_pairs(2, n_bins, rng, scale)
            errors["adafilter"] += (lf.two_fold_adafilter_fdr(*folds, nulls)["q"] <= 0.05).any()
            errors["max_p_bh"] += (lf.two_fold_conservative_fdr(*folds, nulls)["q"] <= 0.05).any()
        outcome[name] = rho, pseudo, errors, lf.choose_method(rho, pseudo)[0]
    rho, pseudo, errors, method = outcome["equal"]
    assert abs(rho) < 0.05 and pseudo <= 0.10 and method == "adafilter" and errors["adafilter"] <= 3, outcome
    rho, pseudo, errors, method = outcome["uneven"]
    assert rho < 0.25 and pseudo > 0.10 and method == "max_p_bh", outcome
    assert errors["max_p_bh"] <= 1 < errors["adafilter"], outcome


# ── leave-one-out gate ───────────────────────────────────────────────────────

def test_leave_one_out_gate():
    rng = np.random.default_rng(3)
    nulls = noise_pairs(24, 2500, rng)
    gate = lf.loo_calibration_check(nulls)
    assert gate["status"] == "pass" and gate["max_R"] <= 3 and gate["sum_R"] <= 4 and gate["Q"] <= 1.25
    assert gate["r"] == 100 and gate["floor_ok"] is True and set(gate["R_b"]) == {n.pair_id for n in nulls}
    loud = nulls[5]
    nulls[5] = lf.PairScores(loud.pair_id, loud.units, {"chr1": loud.scores["chr1"] * 2})
    gate = lf.loo_calibration_check(nulls)
    assert gate["status"] == "fail" and any(reason.startswith("Q=") for reason in gate["reasons"])


def test_gate_counts_loci_not_bins_and_needs_enough_calls():
    nulls = [pair(f"n{i}", 200, [("chr1", b, 1 + b / 100) for b in range(0, 60, 2)]) for i in range(23)]
    wide = pair("wide", 200, [("chr1", b, 1 + b / 100) for b in range(0, 60, 2)] + [("chr1", 100 + i, 9.0) for i in range(5)])
    gate = lf.loo_calibration_check([*nulls, wide])
    assert gate["R_b"]["wide"] == 1 and gate["r"] == 30
    gate = lf.loo_calibration_check(quiet_pairs(24))
    assert gate["status"] == "not_evaluable" and gate["Q"] is None


@pytest.mark.parametrize("n_pairs, query_bins, label, reason", [
    (20, 100, "provisional", "B=20"), (21, 100, "confirmatory", None), (21, 110, "provisional", "floor")])
def test_label_needs_21_pairs_and_the_floor(n_pairs, query_bins, label, reason):
    loo = {"status": "pass", "floor_ok": True}
    result, reasons = lf.result_label("confirmatory", n_pairs, lf.floor_q(query_bins, 2 * 100 * n_pairs), loo)
    assert result == label and (not reasons if reason is None else any(reason in r for r in reasons))
    assert lf.result_label("exploratory", n_pairs, 0.0, loo)[0] == "exploratory"
    for broken in ({"status": "fail", "floor_ok": True}, {"status": "not_evaluable", "floor_ok": True},
                   {"status": "pass", "floor_ok": False}):
        assert lf.result_label("confirmatory", 21, 0.04, broken)[0] == "provisional"


# ── files ────────────────────────────────────────────────────────────────────

SIZES = {"chr1": 20_000_000, "chr2": 5_010_000}


def write_pair(folder, name, calls, drop=()):
    """``calls`` are (chrom, bin, delta_bs). Returns the calls and evaluable paths."""
    folder.mkdir(exist_ok=True)
    units = pd.DataFrame([(c, s, min(s + BIN, size)) for c, size in SIZES.items() for s in range(0, size, BIN)])
    units = units[[(c, s // BIN) not in set(drop) for c, s in zip(units[0], units[1])]]
    units.to_csv(folder / f"{name}.bed", sep="\t", index=False, header=False)
    frame = pd.DataFrame([(c, b * BIN, abs(d), "unresolved", d) for c, b, d in calls],
                         columns=["chrom", "start", "score", "direction", "delta_bs"])
    frame.assign(track="unified_20kb").to_csv(folder / f"{name}.tsv", sep="\t", index=False, na_rep="NA")
    return folder / f"{name}.tsv", folder / f"{name}.bed"


def test_load_pair_splits_by_the_sign_of_delta(tmp_path):
    calls = [("chr1", 3, -0.4), ("chr1", 4, 0.2), ("chr2", 250, 0.7), ("chr1", 9, 0.0), ("chr1", 10, np.nan)]
    loaded = lf.load_pair("x", *write_pair(tmp_path, "x", calls, drop=[("chr1", 0)]), SIZES)
    assert loaded.scores["chr1"][3].tolist() == [0.4, -np.inf] and loaded.scores["chr1"][4].tolist() == [-np.inf, 0.2]
    assert loaded.scores["chr2"].shape == (251, 2) and loaded.scores["chr2"][250, 1] == 0.7      # short last bin
    assert np.isinf(loaded.scores["chr1"][[9, 10]]).all()
    assert not loaded.units["chr1"][0] and loaded.units["chr1"][1:].all() and loaded.units["chr1"].dtype == bool


def test_load_pair_keeps_the_best_call_of_a_bin(tmp_path):
    loaded = lf.load_pair("x", *write_pair(tmp_path, "x", [("chr1", 3, -0.4), ("chr1", 3, 0.6)]), SIZES)
    assert loaded.scores["chr1"][3].tolist() == [-np.inf, 0.6]


def test_load_pair_rejects_what_does_not_belong(tmp_path):
    with pytest.raises(ValueError, match="evaluable"):
        lf.load_pair("x", *write_pair(tmp_path, "x", [("chr1", 3, 1.0)], drop=[("chr1", 3)]), SIZES)
    calls, bed = write_pair(tmp_path, "y", [("chr1", 3, 1.0)])
    with pytest.raises(ValueError, match="chr2"):
        lf.load_pair("y", calls, bed, {"chr1": SIZES["chr1"]})
    table = pd.read_csv(calls, sep="\t")
    for column, value, message in (("start", 4000, "20 kb"), ("track", "native_4kb", "unified_20kb")):
        table.assign(**{column: value}).to_csv(tmp_path / "bad.tsv", sep="\t", index=False)
        with pytest.raises(ValueError, match=message):
            lf.load_pair("y", tmp_path / "bad.tsv", bed, SIZES)
    bed.write_text("")
    pd.read_csv(calls, sep="\t").iloc[:0].to_csv(calls, sep="\t", index=False)
    assert not lf.load_pair("y", calls, bed, SIZES).units["chr1"].any()


def test_dense_track_is_the_largest_change_of_each_bin(tmp_path):
    size, scales = 80 * 4000 + 100, range(10)
    rng = np.random.default_rng(0)
    arrays = [rng.normal(0, 0.3, (81, 10)) for _ in "ab"]
    arrays[0][40, :5] = np.nan                     # too few scales: not evaluable
    paths = []
    for name, values in zip("ab", arrays):
        rows = [("chr1", b * 4000, 32000 + 1000 * s, values[b, s]) for b in range(81) for s in scales]
        paths.append(tmp_path / f"{name}.tsv")
        pd.DataFrame(rows, columns=["chrom", "viewpoint", "IS_distance", "IS"]).to_csv(paths[-1], sep="\t", index=False, na_rep="NA")
    track = lf.dense_delta_bs(*paths, {"chr1": size})
    change = {b: abs(strength.boundary_strength(arrays[1], b) - strength.boundary_strength(arrays[0], b))
              for b in range(81) if strength.evaluable(arrays[0], b) and strength.evaluable(arrays[1], b)}
    expected = pd.Series(change).groupby(lambda b: b // 5 * BIN).max()
    assert 40 not in change and track["start"].tolist() == expected.index.tolist()
    np.testing.assert_allclose(track["abs_delta_bs"], expected)
    (tmp_path / "sizes").write_text(f"chr1\t{size}\n")
    command = ["dense-track", "--is-a", *map(str, paths[:1]), "--is-b", str(paths[1]),
               "--chrom-sizes", str(tmp_path / "sizes"), "--out", str(tmp_path / "x.dense.tsv.gz")]
    lf.main(command)
    np.testing.assert_allclose(pd.read_csv(tmp_path / "x.dense.tsv.gz", sep="\t")["abs_delta_bs"], expected)
    with pytest.raises(FileExistsError):
        lf.main(command)


def test_repository_null_pairs():
    table = lf.read_null_pairs(REPO / "config/confirmatory_null_pairs.tsv",
                               kb.read_sample_units(REPO / "config/benchmark_sample_units.tsv"))
    tuning = set(table.loc[table["role"].eq("tuning"), "unit"])
    assert tuning == {"L211", "L113", "H1436", "L289", "H1406", "H1394"}
    calibration = set(table.loc[table["role"].eq("calibration"), "unit"])
    assert len(calibration) == 26 and {"H1398", "L134"} <= calibration
    assert not {"L284", "L302", "L328", "L027"} & (tuning | calibration)
    assert len(calibration - {"H1398", "L134"}) == 24


# ── command line ─────────────────────────────────────────────────────────────

TARGET = 300_000_000


class Project:
    """22 calibration pairs (one belongs to the query accession Q), 1 tuning pair T, two query folds."""

    def __init__(self, root):
        self.root, rng = root, np.random.default_rng(12)
        names = [f"C{i:02d}" for i in range(21)] + ["Q", "R", "T"]
        self.samples = [f"{name}_rep{rep}" for name in names for rep in (1, 2)] + ["Q"]
        self.write_units()
        self.write_depth()
        (root / "sizes.tsv").write_text("".join(f"{c}\t{s}\n" for c, s in SIZES.items()))
        rows, manifest = [], []
        for name in names[:22] + ["T"]:
            strong = rng.choice(1000, 60, replace=False)
            noise = rng.normal(0, 0.3, 60)
            calls = [("chr1", b, s) for b, s in zip(strong, noise + np.copysign(0.3, noise))]     # calls have a minimum effect
            paths = write_pair(root / "null", name, calls)
            track = pd.concat([dense(rng.standard_normal(1000)), dense(rng.standard_normal(251), "chr2")])
            track.to_csv(root / "null" / f"{name}.dense.tsv.gz", sep="\t", index=False)
            rows.append((f"{name}_null", f"{name}_rep1", f"{name}_rep2", "tuning" if name == "T" else "calibration"))
            manifest.append((f"{name}_null", *(f"null/{path.name}" for path in paths), f"null/{name}.dense.tsv.gz"))
        self.rows, self.manifest = rows, manifest
        self.write_tables()
        for fold in (1, 2):
            write_pair(root, f"f{fold}", [("chr1", 500 + fold, 5.0), ("chr1", 700, -4.0), ("chr1", 900, 0.01 * fold)])

    def write_units(self, merged=("Q",)):
        pd.DataFrame([(s, s.split("_")[0], "x", "Hi-C", "merged" if s in merged else "1", "NA") for s in self.samples],
                     columns=kb.SAMPLE_UNIT_COLUMNS).to_csv(self.root / "units.tsv", sep="\t", index=False)

    def write_depth(self, **changes):
        table = []
        for sample in self.samples:
            record = {"sample_id": sample, "cis_contacts": TARGET, "evaluable_mb": 2000.0, "is_merged": sample == "Q",
                      "target_cis": TARGET, "relative_error": 0.0, **changes.get(sample, {})}
            path = self.root / f"{sample}.depth.json"
            path.write_text(json.dumps(record))
            table.append((*(record[key] for key in kb.DEPTH_COLUMNS[:4]), path.name))
        pd.DataFrame(table, columns=kb.DEPTH_COLUMNS).to_csv(self.root / "depth.tsv", sep="\t", index=False)

    def write_tables(self, manifest=None, rows=None):
        pd.DataFrame(rows or self.rows, columns=["pair_id", "sample_a", "sample_b", "role"]).to_csv(
            self.root / "pairs.tsv", sep="\t", index=False)
        pd.DataFrame(manifest or self.manifest[:22], columns=["pair_id", "calls", "evaluable", "dense_track"]).to_csv(
            self.root / "manifest.tsv", sep="\t", index=False)

    def calibrate(self, out="cal.json", exclude="Q,R"):
        lf.main([str(v) for v in ("calibrate", "--null-manifest", self.root / "manifest.tsv", "--null-pairs",
                 self.root / "pairs.tsv", *self.common(), "--exclude-accessions", exclude, "--target-cis", TARGET,
                 "--out", self.root / out)])
        return json.loads((self.root / out).read_text())

    def use_ready(self):
        (self.root / "ready.json").rename(self.root / "cal.json")

    def common(self):
        return ("--sample-units", self.root / "units.tsv", "--depth-table", self.root / "depth.tsv",
                "--chrom-sizes", self.root / "sizes.tsv")

    def query(self, command, prefix, role="confirmatory", a="Q", b="R", cal="cal.json", samples=None, scoring="rep2"):
        folds = [1, 2] if command == "two-fold" else [1]
        parts = [command, "--calibration", self.root / cal, "--analysis-role", role, "--out-prefix", self.root / prefix, *self.common()]
        parts += ["--sample-a", *(samples or [f"{a}_rep{f}" for f in folds]), "--sample-b", *(f"{b}_rep{f}" for f in folds)]
        if command == "single":
            parts += ["--calls", self.root / "f1.tsv", "--evaluable", self.root / "f1.bed",
                      "--calling-fold", "rep1", "--scoring-fold", scoring]
        else:
            for f in folds:
                parts += [f"--calls-{f}", self.root / f"f{f}.tsv", f"--evaluable-{f}", self.root / f"f{f}.bed"]
        lf.main([str(part) for part in parts])
        table = pd.read_csv(self.root / f"{prefix}.locus_fdr.tsv", sep="\t")
        return table, json.loads((self.root / f"{prefix}.locus_fdr.json").read_text())


@pytest.fixture(scope="module")
def template(tmp_path_factory):
    """The files, and one calibration that the query tests share."""
    made = Project(tmp_path_factory.mktemp("template"))
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(lf, "git_state", lambda: {"commit": "c0ffee", "uncommitted_changes": False})
        made.calibrate("ready.json")
    return made


@pytest.fixture
def project(template, tmp_path, monkeypatch):
    """A fresh copy; the manifest paths are relative to the manifest."""
    monkeypatch.setattr(lf, "git_state", lambda: {"commit": "c0ffee", "uncommitted_changes": False})
    shutil.copytree(template.root, tmp_path / "project")
    mine = copy.copy(template)
    mine.root = tmp_path / "project"
    ready = mine.root / "ready.json"
    ready.write_text(ready.read_text().replace(str(template.root), str(mine.root)))
    return mine


COLUMNS = ("comparison chrom start end direction score_1 score_2 p1 p2 p_max q method confirmed locus_id "
           "fold2_match_start fold2_match_shared calling_fold scoring_fold heldout_compatible label").split()


def test_calibrate_then_two_fold_then_single(project):
    calibration = project.calibrate()
    assert calibration["B"] == 21 and calibration["excluded_units"] == ["Q", "R"]
    assert calibration["removed_pairs"] == ["Q_null"] and calibration["missing_pairs"] == []
    assert calibration["method"] == "adafilter" and calibration["fallback_reasons"] == []
    assert calibration["loo"]["status"] == "pass", calibration["loo"]
    table, report = project.query("two-fold", "two")
    assert table.columns.tolist() == COLUMNS
    hits = table[table["confirmed"]]
    assert (hits["start"] // BIN).tolist() == [501, 700] and hits["direction"].tolist() == [UP, DOWN]
    assert hits["fold2_match_start"].tolist() == [502 * BIN, 700 * BIN] and hits["locus_id"].nunique() == 2
    assert table.loc[~table["confirmed"], "locus_id"].isna().all()
    assert set(table["label"]) == {"confirmatory"} and not table["heldout_compatible"].any()
    assert (table["comparison"] == "Q_vs_R").all() and (table["end"] - table["start"] == BIN).all()
    assert report["label"] == "confirmatory" and report["label_reasons"] == [] and report["heldout_compatible"] is False
    assert report["M_c"] == 1251 and report["n_units"] == 2502 and report["n_null_units"] == 2 * 21 * 1251
    assert report["n_confirmed_bins"] == 2 and report["n_confirmed_loci"] == 2
    assert report["commit"] == "c0ffee" and report["uncommitted_changes"] is False and report["target_cis"] == TARGET
    assert len(report["calibration_pairs"]) == 21 and report["method"] == "adafilter"
    assert report["rho"] == calibration["rho"] and report["f_pseudo"] == calibration["f_pseudo"]
    assert report["calibration_sha256"] == kb.sha256(project.root / "cal.json")
    assert report["tuning_units"] == ["T"] and report["tuning_check"] == "pass" and set(report["loo"]["R_b"]) == set(report["M_b"])
    assert report["depth"]["Q_rep1"] == {"cis_contacts": TARGET, "relative_error": 0.0}
    assert report["swapped_folds"]["n_confirmed_loci"] == 2
    table, report = project.query("single", "one")
    assert table.columns.tolist() == COLUMNS and report["heldout_compatible"] is True and table["heldout_compatible"].all()
    assert table[["score_2", "p2", "fold2_match_start", "fold2_match_shared"]].isna().all(axis=None)
    assert set(table["calling_fold"]) == {"rep1"} and set(table["scoring_fold"]) == {"rep2"}
    assert report["method"] == "bh" and (table.loc[table["confirmed"], "start"] // BIN).tolist() == [501, 700]
    with pytest.raises(FileExistsError):
        project.query("single", "one")
    with pytest.raises(FileExistsError):
        project.calibrate()


def test_fallback_is_recorded_and_used(project, monkeypatch):
    monkeypatch.setattr(lf, "pseudo_two_fold_null_check", lambda nulls: {"f_pseudo": 0.2, "n_hits": 84, "n_combinations": 420})
    calibration = project.calibrate()
    assert calibration["method"] == "max_p_bh" and "f_pseudo=0.2" in calibration["fallback_reasons"][0]
    table, report = project.query("two-fold", "two")
    assert set(table["method"]) == {"max_p_bh"} and report["fallback_reasons"] == calibration["fallback_reasons"]


def test_twenty_pairs_give_a_provisional_label(project):
    project.write_tables(rows=project.rows[1:], manifest=project.manifest[1:22])
    assert project.calibrate()["B"] == 20
    table, report = project.query("two-fold", "two")
    assert set(table["label"]) == {"provisional"} and any("B=20" in reason for reason in report["label_reasons"])


def test_a_calibration_pair_left_out_of_the_manifest_is_visible(project):
    project.write_tables(manifest=project.manifest[1:22])
    assert project.calibrate()["missing_pairs"] == ["C00_null"]
    assert any("C00_null" in reason for reason in project.query("two-fold", "two")[1]["label_reasons"])


def test_a_tuning_query_is_confirmatory_never_and_exploratory_openly(project):
    project.use_ready()
    for command in ("single", "two-fold"):
        with pytest.raises(ValueError, match=r"ERROR\[TUNING_LEAK\].*T"):
            project.query(command, "leak", a="T")
        assert not list(project.root.glob("leak*"))
        table, report = project.query(command, f"open_{command}", role="exploratory", a="T")
        assert set(table["label"]) == {"exploratory"} and report["tuning_check"] == "leak"


def test_a_tuning_pair_never_calibrates(project):
    project.write_tables(manifest=project.manifest)
    with pytest.raises(ValueError, match=r"ERROR\[TUNING_LEAK\].*T_null"):
        project.calibrate()
    assert not (project.root / "cal.json").exists()


def test_the_query_accession_may_not_stay_in_the_pool(project):
    project.calibrate(exclude="R")
    for role in ("confirmatory", "exploratory"):
        with pytest.raises(ValueError, match="Q"):
            project.query("two-fold", "two", role=role)


def test_changed_null_files_and_code_are_detected(project, monkeypatch):
    calibration = project.calibrate()
    path = Path(calibration["files"][0]["path"])
    original = path.read_text()
    path.write_text(original + "\n")
    with pytest.raises(ValueError, match="changed since"):
        project.query("two-fold", "two")
    path.write_text(original)
    (project.root / "old.json").write_text(json.dumps({**calibration, "code_sha256": "0"}))
    with pytest.raises(ValueError, match="another version"):
        project.query("two-fold", "two", cal="old.json")


def test_pooled_or_off_target_samples_are_not_confirmatory(project):
    project.use_ready()
    with pytest.raises(ValueError, match=r"ERROR\[DEPTH_SUPPORT\].*pooled"):
        project.query("single", "one", samples=["Q"])
    assert project.query("single", "open", role="exploratory", samples=["Q"])[1]["label"] == "exploratory"
    project.write_depth(R_rep1={"target_cis": 200_000_000})
    with pytest.raises(ValueError, match=r"ERROR\[DEPTH_SUPPORT\] R_rep1"):
        project.query("two-fold", "two")
    project.write_depth(C03_rep2={"relative_error": 0.02})
    with pytest.raises(ValueError, match=r"ERROR\[DEPTH_SUPPORT\] C03_rep2"):
        project.calibrate("again.json")


def test_folds_must_be_two_different_replicates_of_one_comparison(project):
    project.use_ready()
    with pytest.raises(ValueError, match="fold"):
        project.query("two-fold", "two", samples=["Q_rep1", "Q_rep1"])
    with pytest.raises(ValueError, match="fold"):
        project.query("two-fold", "two", samples=["Q_rep1", "C01_rep2"])
    with pytest.raises(ValueError, match="fold must differ"):
        project.query("single", "one", scoring="rep1")


@pytest.mark.parametrize("state", [True, None])
def test_uncommitted_code_is_not_confirmatory(project, monkeypatch, state):
    project.use_ready()
    monkeypatch.setattr(lf, "git_state", lambda: {"commit": "c0ffee", "uncommitted_changes": state})
    with pytest.raises(ValueError, match="uncommitted"):
        project.query("two-fold", "two")
    assert project.query("two-fold", "open", role="exploratory")[1]["uncommitted_changes"] is state


def test_locus_fdr_on_a_node_without_git(project, tmp_path, monkeypatch):
    """git_state itself runs here: unknown code is exploratory only, a clean provenance file is confirmatory."""
    commit = "0123456789abcdef0123456789abcdef01234567"
    monkeypatch.setattr(lf, "git_state", thin_cool.git_state)
    (tmp_path / "empty").mkdir()
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    monkeypatch.delenv("SNAP_CODE_PROVENANCE", raising=False)
    project.use_ready()
    with pytest.raises(ValueError, match="uncommitted"):
        project.query("two-fold", "unknown")
    report = project.query("two-fold", "open", role="exploratory")[1]
    assert report["commit"] is None and report["uncommitted_changes"] is None

    source = tmp_path / "provenance.json"
    monkeypatch.setenv("SNAP_CODE_PROVENANCE", str(source))
    source.write_text(json.dumps({"commit": commit, "uncommitted_changes": True}))
    with pytest.raises(ValueError, match="uncommitted"):
        project.query("two-fold", "dirty")
    source.write_text(json.dumps({"commit": commit, "uncommitted_changes": False}))
    calibration = project.calibrate("node.json")
    assert calibration["commit"] == commit and calibration["uncommitted_changes"] is False
    for command in ("two-fold", "single"):
        report = project.query(command, command, cal="node.json")[1]
        assert report["analysis_role"] == "confirmatory"
        assert report["commit"] == report["calibration_commit"] == commit and report["uncommitted_changes"] is False
