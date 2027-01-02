"""Stage 0 of the ranking plan, on synthetic values only."""
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest

from benchmark import metrics_evaluator as me, rank_ceiling as r
import ebmg_gls_caller as ebmg


# ── Ties and losses ──────────────────────────────────────────────────────────

def test_loss_split_by_hand():
    truth = np.array([1, 0, 1, 0, 1, 0], bool)
    score = np.array([2, 2, 1, 0, -np.inf, -np.inf])
    # thresholds: 2 -> 1/2; 1 -> 2/3; -inf -> 3/6
    row = r.loss_split(truth, score)
    assert row["AP"] == pytest.approx((1 / 2 + 2 / 3 + 1 / 2) / 3)
    assert row["missing"] == pytest.approx(1 - (2 / 3 + 1 / 3 * 1 / 2))
    # positive first inside the tie: 1/1, 2/3, 3/6
    assert row["ties"] == pytest.approx((1 - 1 / 2) / 3)
    assert row["order"] == pytest.approx((1 - 2 / 3) / 3)
    assert row["AP"] + row["missing"] + row["order"] + row["ties"] == pytest.approx(1)


def test_equal_labels_in_a_tie_cost_nothing():
    row = r.loss_split(np.array([0, 1, 1], bool), np.array([2., 1, 1]))
    assert row["AP"] == pytest.approx(2 / 3) and row["ties"] == pytest.approx(0)
    assert row["order"] == pytest.approx(1 / 3) and row["missing"] == pytest.approx(0)
    # one tie with two positives and one negative: split 2/2, grouped 2/3
    row = r.loss_split(np.array([1, 0, 1], bool), np.zeros(3))
    assert row["ties"] == pytest.approx(1 / 3) and row["order"] == pytest.approx(0)
    rng = np.random.default_rng(11)
    for _ in range(300):
        n = rng.integers(3, 30)
        truth, score = rng.random(n) < .5, np.where(rng.random(n) < .3, -np.inf, rng.integers(0, 4, n))
        truth[0] = True
        row = r.loss_split(truth, score)
        assert min(row["missing"], row["order"], row["ties"]) > -1e-12
        assert row["AP"] + row["missing"] + row["order"] + row["ties"] == pytest.approx(1)


def test_ties_do_not_depend_on_row_order():
    rng = np.random.default_rng(0)
    truth = rng.random(400) < .4
    score = np.where(rng.random(400) < .5, -np.inf, rng.integers(0, 5, 400))
    rows = []
    for order in (np.arange(400), np.argsort(~truth, kind="stable"), np.argsort(truth, kind="stable")):
        rows.append(pd.Series(r.loss_split(truth[order], score[order])))
    for row in rows[1:]:
        np.testing.assert_allclose(row, rows[0], atol=1e-12)
    assert r.loss_split(truth, np.zeros(400))["AP"] == pytest.approx(truth.mean())     # one tie is prevalence
    assert r.loss_split(truth, np.full(400, -np.inf))["ties"] == pytest.approx(0)      # no call is missing, not tied


def test_replay_stops_on_a_small_difference(monkeypatch):
    truth = np.array([1, 0, 1, 0], bool)
    scores = {tool: np.array([3., 2, 1, 0]) for tool in r.f.TOOLS}
    monkeypatch.setitem(r.SITES, ("RAD21", "call_rep1"), (4, 2))
    good = {tool: me.average_precision(truth, s) for tool, s in scores.items()}
    assert len(r.replay("RAD21", "call_rep1", truth, scores, good)) == 8
    with pytest.raises(ValueError, match="replay mismatch"):
        r.replay("RAD21", "call_rep1", truth, scores, good | {"TADCompare": good["TADCompare"] + 1e-8})
    with pytest.raises(ValueError, match="sites"):
        r.replay("RAD21", "call_rep1", truth[:3], scores, good)


def test_intervals_match_the_archived_method(monkeypatch):
    """Same draws and limits as the figure code that wrote the archive, and a small difference stops the run."""
    rng = np.random.default_rng(12)
    truth, blocks = rng.random(300) < .4, np.repeat(np.arange(30), 10)
    scores = {tool: np.where(rng.random(300) < .4, -np.inf, rng.normal(size=300)) for tool in r.f.TOOLS}
    draws = r.u2.block_draws
    monkeypatch.setattr(r.u2, "block_draws", lambda n, iterations=None: draws(n, 60))
    archive = pd.DataFrame(r.f.ap_intervals(truth, scores, blocks)).assign(split="call_rep1")
    strength = {name: rng.normal(size=300) for name in r.FLOORS}
    table = r.compare(truth, scores | strength, scores | strength, blocks, np.repeat(np.arange(10), 30))
    r.check_intervals("call_rep1", table, archive)
    archive.loc[archive.reference.eq("absolute") & archive.tool.eq("TADCompare"), "ci_high"] += 1e-8
    with pytest.raises(ValueError, match="ci_high differs"):
        r.check_intervals("call_rep1", table, archive)


# ── Replicates ───────────────────────────────────────────────────────────────

def manifest(split, a, b):
    return {"split": split, "inputs": {"A": {"uri": f"/x/{a}.mcool::/resolutions/4000"},
                                       "B": {"uri": f"/x/{b}.mcool::/resolutions/4000"}}}


def test_swapped_replicates_stop():
    ut, iaa = "HCT116_RAD21_UT.4DN1.bio", "HCT116_RAD21_IAA6h.4DN2.bio"
    r.check_manifest(manifest("call_rep1", ut + "1", iaa + "1"), "RAD21", "call_rep1")
    r.check_manifest(manifest("null", ut + "1", ut + "2"), "RAD21", "null")
    for split, a, b in [("call_rep1", ut + "2", iaa + "2"), ("call_rep1", iaa + "1", ut + "1"),
                        ("call_rep1", ut + "1", iaa + "2"), ("null", ut + "2", ut + "1")]:
        with pytest.raises(ValueError, match="expected"):
            r.check_manifest(manifest(split, a, b), "RAD21", split)
    with pytest.raises(ValueError, match="manifest is for"):
        r.check_manifest(manifest("call_rep2", ut + "1", iaa + "1"), "RAD21", "call_rep1")


def test_other_untreated_is_never_the_calling_replicate():
    assert r.other_untreated("RAD21", "call_rep1") == "HCT116_RAD21_UT_bio2"
    assert r.other_untreated("RAD21", "call_rep2") == "HCT116_RAD21_UT_bio1"
    assert r.other_untreated("Nora", "call_rep1") == "mESC_CTCF_UT_bio2"


def test_insulation_of_another_sample_stops(tmp_path, monkeypatch):
    monkeypatch.setitem(r.IS_ROOT, "RAD21", tmp_path)
    path = tmp_path / "HCT116_RAD21_UT_bio1.call_rep1.legacy_zero_nan_IS.tsv"
    path.write_text("x\n")
    sidecar = dict(sample="HCT116_RAD21_UT_bio2", mask_mode="legacy_zero_nan", table_sha256=r.sha256(path))
    (tmp_path / (path.name + ".mask.json")).write_text(json.dumps(sidecar))
    with pytest.raises(ValueError, match="sidecar"):
        r.read10("RAD21", "HCT116_RAD21_UT_bio1", "call_rep1", {"chr1": 4000})


# ── Lookup ───────────────────────────────────────────────────────────────────

def test_windows_cover_twenty_kb_and_keep_missing():
    base = pd.DataFrame({"chrom": ["chr1", "chr1", "chr2"], "point_bp": [10_000, 50_000, 30_000]})
    track = {"chr1": np.array([1., 5, 2, 9]), "chr2": np.array([np.nan, np.nan, np.nan])}
    assert r.direct(track, base, 20_000).tolist() == [1, 2, -np.inf]
    assert r.best(track, base, 20_000).tolist() == [5, 9, -np.inf]
    fine = {"chr1": np.arange(40.), "chr2": np.arange(40.)}
    assert r.direct(fine, base, 4_000).tolist() == [2, 12, 7]       # the 4 kb bin centred on the site
    assert r.best(fine, base, 4_000).tolist() == [7, 17, 12]        # centres up to +20 kb


def strength10(values):
    """Ten-scale strength as ``read10`` derives it from insulation, with the same mask."""
    bs, share = ebmg.boundary_strength_track(values)
    return np.where(share >= ebmg.strength.MIN_FLANK_FINITE, bs, np.nan)


def maps(rng, n20=150):
    """One chromosome with a strength minimum every 10 bins at 20 kb and dense ten-scale values."""
    fine = rng.normal(0, .1, (n20 * 5, len(ebmg.SCALES)))
    bs = np.full(n20, np.nan)
    bs[5::10] = np.linspace(.1, 1.5, len(bs[5::10]))
    return {"bs": {"chr1": bs}, "is": {"chr1": rng.normal(size=n20)},
            "is10": {"chr1": fine}, "bs10": {"chr1": strength10(fine)}}


def sites_of(n20):
    return pd.DataFrame({"chrom": "chr1", "point_bp": np.arange(n20) * 20_000 + 10_000})


def edited(side, first, last, change):
    """A copy with changed insulation in 4 kb bins [first, last) and the strength that follows from it."""
    values = side["is10"]["chr1"].copy()
    values[first:last] += change
    return side | {"is10": {"chr1": values}, "bs10": {"chr1": strength10(values)}}


def test_missing_minimum_of_b_is_named_not_hidden():
    rng = np.random.default_rng(1)
    a, b = maps(rng), maps(rng)
    b["bs"]["chr1"][5] = np.nan
    base = pd.DataFrame({"chrom": "chr1", "point_bp": np.flatnonzero(np.isfinite(a["bs"]["chr1"])) * 20_000 + 10_000})
    scores = r.change_scores(a, b, base)
    assert scores["abs_dBS20_fill0_direct"][0] == pytest.approx(a["bs"]["chr1"][5])
    assert scores["abs_dBS20_unscored_direct"][0] == -np.inf
    assert all(not np.isnan(s).any() for s in scores.values())


def test_strength_of_the_other_replicate_is_looked_up_there():
    rng = np.random.default_rng(13)
    a, other = maps(rng), maps(rng)
    shifted = np.full(150, np.nan)
    shifted[6::10] = 2.                             # every minimum of the other replicate sits one bin further right
    other["bs"] = {"chr1": shifted}
    base = sites_of(150).iloc[5::10]
    scores = r.static_scores(a, other, base)
    assert (scores["BS_A20_other_direct"] == -np.inf).all() and (scores["BS_A20_other_max"] == 2).all()
    np.testing.assert_array_equal(scores["BS_A20_direct"], a["bs"]["chr1"][5::10])


def test_a_treated_candidate_never_reaches_the_untreated_control():
    base = pd.DataFrame({"chrom": "chr1", "start": [0, 200_000], "point_bp": [10_000, 210_000]})
    treated = pd.DataFrame({"chrom": "chr1", "point_bp": [10_000, 210_000], "bs_a": [.3, .4], "bs_b": [9., 9.]})
    null = pd.DataFrame({"chrom": "chr1", "point_bp": [10_000], "bs_a": [.5], "bs_b": [.6]})
    for split, expected in (("call_rep1", .5), ("call_rep2", .6)):      # bio1 is A of the null table, bio2 is B
        pair, twin = r.table_strength("RAD21", split, treated, null, base)
        for name in pair:
            assert pair[name].tolist() == [.3, .4] and twin[name].tolist() == [expected, -np.inf]


@pytest.mark.parametrize("ds", ["RAD21", "Nora"])
def test_every_twin_comes_from_the_other_untreated_map(monkeypatch, ds):
    """Real scoring behind stubbed readers: each sample has its own map and each split its own call table."""
    rng = np.random.default_rng(16)
    base = sites_of(400).iloc[5::10].reset_index(drop=True)
    samples = {name: maps(rng, 400) for split in ("call_rep1", "call_rep2", "null") for name in r.expected_samples(ds, split)}
    near = base.point_bp.to_numpy()[:2]
    tables = {split: pd.DataFrame({"chrom": "chr1", "point_bp": near, "bs_a": [value, value], "bs_b": [9., 9.]})
              for split, value in (("call_rep1", .3), ("call_rep2", .4))}
    tables["null"] = pd.DataFrame({"chrom": "chr1", "point_bp": near[:1], "bs_a": [.5], "bs_b": [.6]})
    level = {"call_rep1": 1., "call_rep2": 2., "null": 3.}

    def read20(path, sizes):
        side = samples[r.expected_samples(ds, path.parts[-5])["AB".index(path.name.split(".")[1])]]
        return {key: side[key] for key in ("bs", "is")}
    monkeypatch.setattr(r.f, "sizes_for", lambda name: {"chr1": 400 * r.BIN})
    monkeypatch.setattr(r, "read20", read20)
    monkeypatch.setattr(r, "read10", lambda d, sample, split, sizes: {key: samples[sample][key] for key in ("is10", "bs10")})
    monkeypatch.setattr(r, "universe", lambda *a: (base, np.zeros(40, bool), np.arange(40).astype(str)))
    monkeypatch.setattr(r, "tool_scores", lambda d, split, b: ({"tool": np.full(40, level[split])}, tables[split]))
    result = r.load_dataset(ds)
    assert set(result) == {fold for fold in r.FOLDS if fold[0] == ds}
    for (_, split), data in result.items():
        a, b = (samples[name] for name in r.expected_samples(ds, split))
        other = samples[r.other_untreated(ds, split)]
        treated, untreated = tables[split].bs_a[0], {"call_rep1": .5, "call_rep2": .6}[split]
        for name in ("bs_a_4kb_table_direct", "bs_a_4kb_table_max"):
            assert data["scores"][name][:3].tolist() == [treated, treated, -np.inf]
            assert data["null"][name][:3].tolist() == [untreated, -np.inf, -np.inf]
        for key, side in (("scores", b), ("null", other)):
            np.testing.assert_allclose(data[key]["abs_dIS20_direct"], np.abs(side["is"]["chr1"] - a["is"]["chr1"])[5::10])
        for key, expected in zip(("scores", "null"), r.candidate1(a, b, other, base)):
            np.testing.assert_array_equal(data[key]["candidate1_max"], expected["candidate1_max"])
        for key, side in (("x", b), ("x_null", other)):
            for got, expected in zip(data[key], r.features(a, side, base)):
                np.testing.assert_array_equal(got, expected)
        assert (data["scores"]["tool"] == level[split]).all() and (data["null"]["tool"] == 3).all()


# ── Candidate 1 ──────────────────────────────────────────────────────────────

def same_training(fold, before, after):
    """The edit left insulation and strength alone in the training bins of this fold, and they are not all missing."""
    train = r.held_out({"chr1": len(before["bs10"]["chr1"])})[fold][2]
    for key in ("is10", "bs10"):
        np.testing.assert_array_equal(before[key]["chr1"][train], after[key]["chr1"][train])
    assert np.isfinite(before["bs10"]["chr1"][train]).sum() > 600


def test_candidate_is_zero_without_change_and_sees_one():
    rng, base = np.random.default_rng(2), sites_of(400)
    a, other = maps(rng, 400), maps(rng, 400)
    pair, null = r.candidate1(a, a, other, base)
    assert set(pair) == set(null) == {"candidate1_max", "candidate1_pooled_max"}
    for name in pair:
        assert pair[name].max() == 0 and null[name].max() > 0
    changed, again = r.candidate1(a, edited(a, 500, 503, 3.), other, base)
    for name in pair:
        assert 99 <= changed[name].argmax() <= 101                      # 4 kb bins 500-502 lie in 20 kb bin 100
        np.testing.assert_array_equal(again[name], null[name])          # the treated map cannot move the null


def test_candidate_variance_is_held_out_up_to_the_midpoint():
    """A louder null map from the very midpoint on must not reach the calibration of that same half."""
    rng, base = np.random.default_rng(3), sites_of(400)
    a, b, other = (maps(rng, 400) for _ in range(3))
    before, _ = r.candidate1(a, b, other, base)
    louder = edited(other, 1000, 2000, rng.normal(0, 2, (1000, len(ebmg.SCALES))))
    same_training(1, other, louder)
    after, _ = r.candidate1(a, b, louder, base)
    for name in before:
        np.testing.assert_allclose(after[name][200:], before[name][200:], rtol=1e-9)
        inner = slice(20, 200)
        assert np.median(after[name][inner]) < np.median(before[name][inner])


def test_one_calibration_covers_the_search_window_of_a_site():
    """The best bin of site 199 lies past the midpoint, but the site belongs to the first half."""
    rng, base = np.random.default_rng(10), sites_of(400)
    a, other = maps(rng, 400), maps(rng, 400)
    b = edited(a, 1001, 1002, 5.)
    before, _ = r.candidate1(a, b, other, base)
    louder = edited(other, 0, 600, rng.normal(0, 2, (600, len(ebmg.SCALES))))      # trains the second half only
    same_training(0, other, louder)
    after, _ = r.candidate1(a, b, louder, base)
    for name in before:
        assert before[name][199] > 10 * before[name][198]           # only a search past bin 1000 finds the change
        assert after[name][199] == pytest.approx(before[name][199], rel=1e-9)
        assert after[name][200] < .5 * before[name][200]


def test_variance_folds_share_no_support():
    (own1, seen1, train1), (own2, seen2, train2) = r.held_out({"chr2": 2000})
    assert (own1 ^ own2).all()
    for seen, train in ((seen1, train1), (seen2, train2)):
        distance = np.abs(np.subtract.outer(np.flatnonzero(seen), np.flatnonzero(train))).min()
        assert distance > 2 * r.C1_SUPPORT and train.sum() > 600
    assert r.C1_SUPPORT == 76 + 75
    masks = r.held_out({"chr1": 3, "chr2": 2})
    assert [m[0].tolist() for m in masks] == [[True] * 3 + [False] * 2, [False] * 3 + [True] * 2]
    assert all((own == ~train).all() and (own == seen).all() for own, seen, train in masks)


# ── Cross-fitting ────────────────────────────────────────────────────────────

def test_no_label_or_feature_reaches_its_own_chromosome():
    rng = np.random.default_rng(4)
    chroms = np.tile(np.repeat(["chr1", "chr2", "chr3", "chr4"], 60), 2)        # both replicates
    x, truth = rng.normal(size=(480, 4)), rng.random(480) < .4
    here = chroms == "chr2"
    score, = r.cross_fit(x, truth, chroms)
    flipped, = r.cross_fit(x, np.where(here, ~truth, truth), chroms)
    np.testing.assert_array_equal(score[here], flipped[here])
    assert not np.allclose(score[~here], flipped[~here])
    moved = x.copy()
    moved[np.flatnonzero(here)[0]] += 50                            # a training statistic would move with it
    shifted, = r.cross_fit(moved, truth, chroms)
    np.testing.assert_array_equal(score[here][1:], shifted[here][1:])


def test_replicates_of_a_chromosome_share_a_fold():
    """Random labels with near-identical replicates: chance when grouped, memorised when the replicates are split."""
    rng = np.random.default_rng(5)
    chrom = np.repeat([f"chr{i}" for i in range(1, 9)], 25)
    x, truth = rng.normal(size=(200, 150)), rng.random(200) < .5
    both, labels = np.vstack([x, x]), np.tile(truth, 2)
    grouped, = r.cross_fit(both, labels, np.tile(chrom, 2))
    leaked, = r.cross_fit(both, labels, np.concatenate([np.char.add(chrom, "_rep1"), np.char.add(chrom, "_rep2")]))
    assert me.average_precision(labels, leaked) > .9
    assert me.average_precision(labels, grouped) < .7


def test_add_rankers_joins_replicates_by_chromosome(monkeypatch):
    rng, seen = np.random.default_rng(6), []
    monkeypatch.setattr(r, "cross_fit", lambda x, t, c, *more: seen.append(list(c)) or [np.zeros(len(x))] * (1 + len(more)))
    folds = {key: dict(truth=rng.random(40) < .5, base=pd.DataFrame({"chrom": np.repeat(["chr1", "chr2"], 20)}),
                       x=(rng.normal(size=(40, 2)), rng.normal(size=(40, 3))), scores={}, null={},
                       x_null=(rng.normal(size=(40, 2)), rng.normal(size=(40, 3)))) for key in r.FOLDS}
    r.add_rankers(folds)
    assert all(set(c) == {"chr1", "chr2"} and len(c) == 80 for c in seen) and len(seen) == 3
    nora = folds["Nora", "call_rep1"]
    assert nora["null"]["ridge_static"] is nora["scores"]["ridge_static"]
    assert set(nora["scores"]) == {"ridge_change", "ridge_change_static", "ridge_static"}
    first = {name: score.copy() for name, score in nora["scores"].items()}
    nora["truth"] = ~nora["truth"]                  # Nora labels train nothing
    r.add_rankers(folds)
    for name, score in first.items():
        np.testing.assert_array_equal(nora["scores"][name], score)


# ── Within-decile check ──────────────────────────────────────────────────────

def test_static_scores_never_pass_the_decile_check():
    rng = np.random.default_rng(7)
    n = 4000
    strength, signal = rng.gamma(2, .3, n), rng.normal(size=n)
    truth = rng.random(n) < 1 / (1 + np.exp(-(3 * (strength - .6) + 1.5 * signal)))
    other = strength + rng.normal(0, .1, n)
    sharper = strength + .3 * signal                # untreated, but better than both floors: only its twin can stop it
    scores = {"BS_A20_direct": strength, "BS_A20_other_direct": other, "log_strength": np.log(strength),
              "sharper_static": sharper, "fractional_loss": .8 * strength, r.f.BS: signal}
    null = scores | {"fractional_loss": .1 * strength, r.f.BS: rng.normal(size=n)}
    strata, edges = r.decile_codes(strength)
    assert np.bincount(strata).tolist() == [400] * 10 and len(edges) == 9
    table = r.compare(truth, scores, null, np.repeat(np.arange(80), 50), strata, iterations=100)
    verdict = r.decile_check(table).set_index("score")
    assert verdict.passes.to_dict() == {name: name == r.f.BS for name in scores}
    assert verdict.loc["sharper_static", "minus_BS_A20_direct"]     # without the twin this one would have passed
    gap = table[table.score.eq("sharper_static") & table.quantity.eq("minus_UT_vs_UT")]
    assert (gap[["value", "ci_low", "ci_high"]] == 0).all().all()
    with pytest.raises(ValueError, match="twin"):
        r.compare(truth, scores, {}, np.repeat(np.arange(80), 50), strata, iterations=2)


def test_untreated_strength_cannot_pass_even_with_a_gap():
    rng = np.random.default_rng(14)
    truth, n = rng.random(2000) < .5, 2000
    scores = {name: rng.normal(size=n) for name in r.FLOORS} | {"bs_a_4kb_table_max": truth + 0., "change": truth + 0.}
    null = scores | {"bs_a_4kb_table_max": rng.normal(size=n), "change": rng.normal(size=n)}
    table = r.compare(truth, scores, null, np.repeat(np.arange(40), 50), np.arange(n) % 10, iterations=60)
    verdict = r.decile_check(table).set_index("score")
    assert verdict.passes["change"] and not verdict.passes["bs_a_4kb_table_max"]


def test_lost_draws_block_a_pass():
    """One positive in one decile: about a third of the draws lose it, and those draws must not vanish silently."""
    rng, n = np.random.default_rng(15), 2000
    strata = np.arange(n) % 10
    truth = (rng.random(n) < .5) & (strata != 0)
    truth[10] = True
    scores = {name: rng.normal(size=n) for name in r.FLOORS} | {"change": truth + 0.}
    null = scores | {"change": rng.normal(size=n)}
    table = r.compare(truth, scores, null, np.repeat(np.arange(40), 50), strata, iterations=200)
    row = r.decile_check(table).set_index("score").loc["change"]
    assert row["minus_BS_A20_direct"] and row["finite_share"] < .8
    assert not row["enough_draws"] and not row["passes"]


def test_normalised_ap_and_empty_strata():
    truth = np.array([1, 0, 1, 0], bool)
    assert r.normalised(truth, np.zeros(4)) == pytest.approx(0)
    assert r.normalised(truth, truth.astype(float)) == pytest.approx(1)
    assert np.isnan(r.normalised(np.ones(3, bool), np.arange(3.)))
    assert np.isnan(r.within_deciles(truth, np.zeros(4), np.zeros(4, int)))


def test_claims_name_the_definition_before_judging():
    names = set(r.STATIC_CLAIMS) | set(r.DBS_VARIANTS)
    points = {(k, kind, n): .1 for k in r.FOLDS for kind in ("pair", "null") for n in names}
    rows = lambda: {x["score"]: x["verdict"] for x in r.claims(points) if x["claim"] == "abs_dBS_UT_vs_UT"}
    assert set(rows().values()) == {"definition not identified"}
    for fold, value in r.DBS_CLAIM.items():
        points[fold, "pair", "abs_dBS10_max"] = value
    assert rows()["abs_dBS10_max"] == "refuted" and rows()["abs_dBS10_direct"] == "other definition"
    points[r.FOLDS[0], "null", "abs_dBS10_max"] = .58634
    assert rows()["abs_dBS10_max"] == "confirmed"


# ── Output ───────────────────────────────────────────────────────────────────

def test_sealed_and_existing_folders_are_refused(tmp_path):
    for name in r.SEALED:
        with pytest.raises(ValueError, match="sealed"):
            r.new_folder(tmp_path / name / "x")
    assert r.new_folder(tmp_path / "new/a").is_dir()
    with pytest.raises(FileExistsError):
        r.new_folder(tmp_path / "new/a")


def test_a_failed_run_is_never_complete(tmp_path, monkeypatch):
    def fail(out, workers):
        raise ValueError("ci_low differs")
    monkeypatch.setattr(r.socket, "gethostname", lambda: "node")
    monkeypatch.setattr(r, "INPUTS", set())
    monkeypatch.setattr(r, "part_a", fail)
    with pytest.raises(ValueError, match="differs"):
        r.main(["--out", str(tmp_path / "bad")])
    assert not (tmp_path / "bad/COMPLETE").exists()
    monkeypatch.setattr(r, "part_a", lambda out, workers: None)
    r.main(["--out", str(tmp_path / "good")])
    assert (tmp_path / "good/COMPLETE").exists()


@pytest.fixture
def frozen(tmp_path):
    """A hand-made frozen copy around the real driver; needs no git."""
    source = Path(r.__file__).with_name("rank_ceiling.sh")
    root = tmp_path / "frozen"
    target = root / "code/scripts/benchmark"
    target.mkdir(parents=True)
    shutil.copy(source, target)
    (target / "other.py").write_text("x = 1\n")
    files = sorted(p.relative_to(root / "code") for p in (root / "code").rglob("*") if p.is_file())
    (root / "code.sha256").write_text("".join(f"{r.sha256(root / 'code' / p)}  ./{p}\n" for p in files))
    (root / "code_provenance.json").write_text(json.dumps(
        {"commit": "0" * 40, "manifest_sha256": r.sha256(root / "code.sha256")}) + "\n")
    return target, lambda: subprocess.run(["bash", str(target / "rank_ceiling.sh"), "verify"], capture_output=True, text=True)


def test_frozen_copy_is_checked(frozen):
    target, verify = frozen
    assert verify().returncode == 0
    (target / "link.py").symlink_to(target / "other.py")
    assert verify().returncode == 3 and "link was added" in verify().stderr


@pytest.mark.parametrize("name, text", [("other.py", "x = 2\n"), ("extra.py", ""), ("../../../code.sha256", "")])
def test_changed_or_extra_file_stops(frozen, name, text):
    target, verify = frozen
    (target / name).write_text(text)
    assert verify().returncode == 3


def test_freeze_needs_the_approved_commit():
    driver = Path(r.__file__).with_name("rank_ceiling.sh")
    for args in ([], ["--dry-run"], ["HEAD"], ["4771b5a"]):
        run = subprocess.run(["bash", str(driver), "freeze", *args], capture_output=True, text=True)
        assert run.returncode == 2 and "approved commit" in run.stderr
