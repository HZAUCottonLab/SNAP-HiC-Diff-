"""Stage 0 of the ranking plan, on synthetic values only."""
import json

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


def maps(rng, n20=150, damp=1., noise=0.):
    """One 3 Mb chromosome with a strength minimum every 10 bins at 20 kb and dense ten-scale values."""
    n10 = n20 * 5
    bs = np.full(n20, np.nan)
    bs[5::10] = damp * np.linspace(.1, 1.5, len(bs[5::10]))
    is10 = rng.normal(0, .1, (n10, len(ebmg.SCALES))) + noise
    return {"bs": {"chr1": bs}, "is": {"chr1": rng.normal(size=n20)}, "is10": {"chr1": is10},
            "bs10": {"chr1": rng.normal(.2, .1, n10)}}


def test_missing_minimum_of_b_is_named_not_hidden():
    rng = np.random.default_rng(1)
    a, b = maps(rng), maps(rng)
    b["bs"]["chr1"][5] = np.nan
    base = pd.DataFrame({"chrom": "chr1", "point_bp": np.flatnonzero(np.isfinite(a["bs"]["chr1"])) * 20_000 + 10_000})
    scores = r.change_scores(a, b, base)
    assert scores["abs_dBS20_fill0_direct"][0] == pytest.approx(a["bs"]["chr1"][5])
    assert scores["abs_dBS20_unscored_direct"][0] == -np.inf
    assert all(not np.isnan(s).any() for s in scores.values())


# ── Candidate 1 ──────────────────────────────────────────────────────────────

def test_candidate_is_zero_without_change_and_sees_one(monkeypatch):
    rng = np.random.default_rng(2)
    a, other = maps(rng), maps(rng)
    pair, null = r.candidate1(a, a, other)
    assert np.nanmax(pair["chr1"]) == 0 and np.nanmax(null["chr1"]) > 0
    changed = {k: {c: v.copy() for c, v in track.items()} for k, track in a.items()}
    changed["is10"]["chr1"][300:303] += 3
    pair, again = r.candidate1(a, changed, other)
    assert 295 <= np.nanargmax(pair["chr1"]) <= 307
    np.testing.assert_array_equal(again["chr1"], null["chr1"])      # the treated map cannot move the null


def test_candidate_variance_is_held_out():
    """Changing the null map on one half must leave the scale of that same half untouched."""
    rng = np.random.default_rng(3)
    a, b, other = maps(rng), maps(rng), maps(rng)
    before, _ = r.candidate1(a, b, other)
    louder = {k: {c: v.copy() for c, v in track.items()} for k, track in other.items()}
    louder["is10"]["chr1"][460:] += rng.normal(0, 2, louder["is10"]["chr1"][460:].shape)
    after, _ = r.candidate1(a, b, louder)
    np.testing.assert_allclose(after["chr1"][375:], before["chr1"][375:])   # second half is scaled by the first
    assert np.nanmedian(after["chr1"][:375]) < np.nanmedian(before["chr1"][:375])
    groups = r.held_out_groups({"chr1": 3, "chr2": 2})
    assert groups.tolist() == [0, 0, 0, 1, 1]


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


# ── Draft endpoint HC ────────────────────────────────────────────────────────

def test_hc_is_off_by_default(capsys):
    assert not r.parse(["--out", "x"]).hc_prevalence and r.parse(["--out", "x"]).hc_score is None
    for extra in (["--hc-prevalence"], ["--hc-score", "s"], ["--hc-prevalence", "--hc-approved-by", " "],
                  ["--hc-cell-mismatched-null"], ["--hc-prevalence", "--hc-score", "s", "--hc-approved-by", "x"]):
        with pytest.raises(SystemExit):
            r.parse(["--out", "x", *extra])
    assert r.parse(["--out", "x", "--hc-prevalence", "--hc-approved-by", "owner"]).hc_prevalence


def test_hc_cut_weights_pairs_equally_or_stays_undecided():
    big, small = np.zeros(10_000), np.arange(1., 101)
    assert r.hc_cut({"a": big, "b": small}) == 90           # half the weight is the small pair: its own 90th percentile
    assert np.isnan(r.hc_cut({"a": big}))
    assert np.isnan(r.hc_cut({"a": big, "b": small[:99]}))
    assert np.isnan(r.hc_cut({"a": big, "b": np.where(small > 50, np.nan, small)}))


def test_hc_label_keeps_undecided_apart():
    strata = np.repeat(np.arange(10), 120)
    change = np.tile(np.r_[np.full(60, -2.), np.full(58, .5), 1., np.nan], 10)
    cuts = np.ones(10)
    label, eligible, usable = r.hc_label(change, strata, cuts)
    assert label.sum() == 600 and eligible.sum() == 1190 and usable == list(range(10))    # equal to the cut is no change
    assert r.hc_status(cuts, usable) == "usable" and r.hc_status(cuts, usable[:5]) == "not judged"
    cuts[3] = np.nan
    label, eligible, usable = r.hc_label(change, strata, cuts)
    assert not eligible[strata == 3].any() and 3 not in usable and r.hc_status(cuts, usable) == "undecided"


def test_hc_holdout_and_null_libraries():
    for calling in r.HC_FOLDS:
        r.hc_check_libraries(calling, tuple(r.HC_NULL))
    with pytest.MonkeyPatch.context() as patch:
        patch.setitem(r.HC_FOLDS, "call_rep1", "call_rep1")
        with pytest.raises(ValueError, match="leakage"):
            r.hc_check_libraries("call_rep1", ())
        patch.setitem(r.HC_FOLDS, "call_rep1", "call_rep2")
        patch.setitem(r.HC_NULL, "own", (("HCT116_RAD21_UT_bio2", "x"),))
        with pytest.raises(ValueError, match="leakage"):
            r.hc_check_libraries("call_rep1", ("own",))


@pytest.fixture
def hc_inputs(tmp_path, monkeypatch):
    """Two folds of 3,000 sites on chr1 with a real change at every second one; tool tables are opaque bytes."""
    n, rng = 3000, np.random.default_rng(8)
    sizes = {"chr1": n * r.BIN}
    strength = rng.permutation(np.linspace(.01, 2, n))
    base = pd.DataFrame({"chrom": "chr1", "start": np.arange(n) * r.BIN})
    base["point_bp"] = base.start + r.BIN // 2
    change = np.where(np.arange(n) % 2, 5., .01)
    change[0] = np.nan
    opened = []
    for split in r.HC_FOLDS:
        folder = tmp_path / "human/runs" / split / "main"
        folder.mkdir(parents=True)
        rep = split[-1]
        (folder / "manifest.json").write_text(json.dumps(manifest(
            split, f"HCT116_RAD21_UT.4DN.bio{rep}", f"HCT116_RAD21_IAA6h.4DN.bio{rep}")))
    (tmp_path / "calls.tsv").write_text("opaque\n")
    monkeypatch.setattr(r.f, "HUMAN", tmp_path / "human")
    monkeypatch.setattr(r.f, "sizes_for", lambda ds: sizes)
    monkeypatch.setattr(r.f, "cell", lambda *a, **k: tmp_path / "calls.tsv")
    monkeypatch.setattr(r, "universe", lambda *a: (base, None, np.repeat(np.arange(60), 50).astype(str)))
    monkeypatch.setattr(r, "read20", lambda path, s: {"bs": {"chr1": strength}})
    monkeypatch.setattr(r, "hc_change", lambda folder, s, uris: opened.append((str(folder), uris)) or {"chr1": change})
    null = pd.DataFrame({"chrom": "chr1", "point_bp": base.point_bp, "strength": strength, "change": rng.random(n)})
    monkeypatch.setattr(r, "hc_null_pair", lambda *a: null)
    return tmp_path, opened, change


def test_hc_stage_one_reads_no_score(hc_inputs, monkeypatch):
    tmp_path, opened, _ = hc_inputs

    def refuse(*args, **kwargs):
        raise AssertionError("stage 1 read a tool score")
    for owner, name in ((r.f, "calls_for"), (r.schema, "read_table"), (r.u2, "boundary_scores"), (r, "tool_scores")):
        monkeypatch.setattr(owner, name, refuse)
    out = tmp_path / "stage1"
    out.mkdir()
    r.hc_prevalence(out, "owner", True)
    record = json.loads((out / "hc_record.json").read_text())
    assert record["status"] == {"call_rep1": "usable", "call_rep2": "usable"}
    assert ["call_rep2" in opened[0][0], "call_rep1" in opened[1][0]] == [True, True]      # the other replicate's pair
    assert all("bio2" in uri for uri in opened[0][1])
    table = pd.read_csv(out / "hc_prevalence.tsv", sep="\t")
    assert len(table) == 20 and table.usable.all() and table.no_contrast.sum() == 2
    assert not (out / "hc_scores.tsv").exists()


def test_hc_without_a_matched_null_opens_no_matrix(hc_inputs):
    tmp_path, opened, _ = hc_inputs
    out = tmp_path / "strict"
    out.mkdir()
    r.hc_prevalence(out, "owner", False)
    assert set(json.loads((out / "hc_record.json").read_text())["status"].values()) == {"undecided"}
    assert not opened and not (out / "hc_prevalence.tsv").exists()


def test_hc_stage_two_keeps_misses_and_refuses_changes(hc_inputs, monkeypatch):
    tmp_path, _, change = hc_inputs
    real = np.nan_to_num(change)
    sparse = np.where((real > 1) & (np.arange(3000) % 4 == 1), real, -np.inf)
    monkeypatch.setattr(r, "tool_scores", lambda ds, split, base: ({"perfect": real, "sparse": sparse}, None))
    draws = r.u2.block_draws
    monkeypatch.setattr(r.u2, "block_draws", lambda n, iterations=None: draws(n, 50))
    stage1, out = tmp_path / "stage1", tmp_path / "stage2"
    stage1.mkdir(), out.mkdir()
    r.hc_prevalence(stage1, "owner", True)
    with pytest.raises(ValueError, match="not a finished"):
        r.hc_score(out, stage1)
    (stage1 / "COMPLETE").touch()
    r.hc_score(out, stage1)
    table = pd.read_csv(out / "hc_scores.tsv", sep="\t").set_index(["calling", "score", "quantity"])
    value = table["value"]
    assert value["call_rep1", "perfect", "absolute"] == pytest.approx(1)
    assert .4 < value["call_rep1", "sparse", "absolute"] < .8       # half of the positives are misses, not dropped
    assert abs(value["call_rep1", "BS_A20", "absolute"]) < .15
    assert pd.read_csv(out / "hc_scores_per_decile.tsv", sep="\t").query("score == 'sparse'").unscored.gt(0).all()
    (tmp_path / "calls.tsv").write_text("changed\n")
    again = tmp_path / "again"
    again.mkdir()
    with pytest.raises(ValueError, match="changed after the labels"):
        r.hc_score(again, stage1)


def test_simultaneous_limits_are_wider_and_skip_constant_columns():
    rng = np.random.default_rng(9)
    draws = np.column_stack([rng.normal(size=(2000, 5)), np.zeros(2000)])
    low, high = r.simultaneous(np.zeros(6), draws)
    assert (high[:5] > 2.2).all() and (low[:5] < -2.2).all() and np.isnan(high[5])


# ── Output ───────────────────────────────────────────────────────────────────

def test_sealed_and_existing_folders_are_refused(tmp_path):
    for name in r.SEALED:
        with pytest.raises(ValueError, match="sealed"):
            r.new_folder(tmp_path / name / "x")
    assert r.new_folder(tmp_path / "new/a").is_dir()
    with pytest.raises(FileExistsError):
        r.new_folder(tmp_path / "new/a")
