"""Checks of the rule that decides which pairs of other species join the cotton background. No scheduler and no git."""
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import shutil
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import multispecies_admission as admission      # noqa: E402

SUBMIT = "config/dsub_submit_multispecies_background.sh"
KNN = yaml.safe_load((REPO / "config/config.yaml").read_text())["knn_empirical_pvalue"]
PLAN = yaml.safe_load((REPO / "config/multispecies_background.yaml").read_text())
RULE = {**PLAN["admission"], "scales": ["w50"], "cores": 2}      # one scale; the limits are the real ones
METRICS, CHROM = KNN["score_columns"], admission.pilot.CHROM


def windows(rng, pair, noise=1.0, shift=0.0, n=400):
    """Windows that do not overlap. The five scores grow with the covariate EC and with ``noise``."""
    x = rng.normal(size=(n, 3)) + shift
    level = 0.02 * noise * np.exp(0.3 * x[:, 0])
    score = {m: np.abs(rng.normal(size=n)) * level for m in ("MSE", "SSIM", "Spearman", "NCC")}
    start = np.arange(n) * 200_000
    return pd.DataFrame({
        "chrom": CHROM, "window_id": np.arange(n), "window_start": start, "window_end": start + 200_000,
        "sample_a": pair["sample_a"], "sample_b": pair["sample_b"], "EC": x[:, 0], "IB": x[:, 1], "SP": x[:, 2],
        "MSE": score["MSE"],
        **{m: 1 - score[m] for m in ("SSIM", "Spearman", "NCC")}, "tw_pvalue": 0.5,
        "tw_statistic": np.abs(rng.normal(size=n)) * level, "joint_valid_fraction": 1.0, "comparison": pair["pair_id"]})


def pair_of(name, species, **changes):
    return dict(pair_id=name, species=species, unit=name, sample_a=f"{name}_1", sample_b=f"{name}_2",
                independence_group=name, reference=species == "cotton", **changes)


def production(frame, pool):
    """The p-values of the KNN step itself, with the windows, as in a table knn_enriched."""
    from compute_knn_empirical_pvalue import compute_knn_pvalues, derive_scores
    from knn_background import dynamic_k
    pool = derive_scores(pool.reset_index(drop=True), KNN["derive_scores"])
    found = compute_knn_pvalues(derive_scores(frame, KNN["derive_scores"]), pool, dynamic_k(len(pool), KNN["knn_k"]), 1,
                                METRICS, os.devnull)
    found = found[0] if isinstance(found, tuple) else found
    return pd.concat([frame[admission.KEYS], pd.DataFrame(found)[[f"{m}_empirical_pvalue" for m in METRICS]]], axis=1)


def write(frame, *place):
    path = admission.pilot.pair_file(*place)
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False)


def toy_run(tmp_path, noises, n, rule, score=True):
    """A finished run with cotton pairs of these noise factors and four foreign pairs, and its admission folder."""
    rng, outdir, enriched = np.random.default_rng(1), tmp_path / "run", ("knn_enriched", "knn_empirical_pvalue")
    foreign = dict(same={}, noisy=dict(noise=2.0), quiet=dict(noise=0.5), far=dict(shift=12.0))
    settings = {"cotton": {f"c{i:02}": dict(noise=noise) for i, noise in enumerate(noises)}, "moss": foreign}
    groups, counted = [], []
    for species, own in settings.items():
        group = SimpleNamespace(species=species, pairs=[pair_of(name, species) for name in own], out=outdir / species,
                                finished=species == "cotton", before=tmp_path / "before", chroms=[CHROM],
                                lengths={CHROM: n * 200_000})
        tables = {}
        for pair in group.pairs:
            tables[pair["pair_id"]] = frame = windows(rng, pair, n=n, **own[pair["pair_id"]])
            frame.loc[5, "NCC"] = np.nan            # no p-value there, and not in the pool
            for scale in admission.pilot.SCALES:
                write(frame if scale in rule["scales"] else frame[:1], group.out, scale, pair)
            for scale in rule["scales"]:
                write(frame, group.out, scale, pair, "covariates")
                write(frame[admission.KEYS].assign(window_size_bp=200_000, step_size_bp=200_000), group.out, scale, pair,
                      *enriched)
                counted.append(dict(species=species, pair_id=pair["pair_id"], windows=n, complete=n - 1, used=n - 1,
                                    scale=scale))
        for pair in group.pairs if group.finished else []:
            if not score:
                write(tables[pair["pair_id"]], group.before, rule["scales"][0], pair, *enriched)
                continue
            pool = pd.concat([frame for name, frame in tables.items() if name != pair["pair_id"]])
            # Numbers as they come back from the file.
            path = admission.pilot.pair_file(group.out, rule["scales"][0], pair)
            write(production(pd.read_csv(path, sep="\t"), pool[admission.ms.complete_rows(pool)]), group.before,
                  rule["scales"][0], pair, *enriched)
        groups.append(group)
    pd.DataFrame([dict(sample_id=p[s], exclusion_unit=p["unit"], species=p["species"], protocol="x", bio_rep=1,
                       library_ids="NA") for g in groups for p in g.pairs for s in ("sample_a", "sample_b")]
                 ).to_csv(outdir / "sample_units.tsv", sep="\t", index=False)
    (outdir / "summary").mkdir()
    pd.DataFrame(counted).to_csv(outdir / "summary/pool_composition.tsv", sep="\t", index=False)
    (outdir / "logs/dsub").mkdir(parents=True)
    (outdir / "logs/dsub/submitted.tsv").write_text("7\tfinal\t\n8\tfinal\t\n9\treport\t\n")
    (outdir / "logs/dsub/final_7.log").write_text("    EXIT_CODE:                  1\n")
    (outdir / "logs/dsub/final_8.log").write_text("    EXIT_CODE:                  0\n")
    run = dict(outdir=str(outdir), reference_species="cotton", admission=rule)
    admission.folder_of(run).mkdir()
    return run, groups


def run_on_toy_data(tmp_path, noises, n, rule):
    """The whole job."""
    run, groups = toy_run(tmp_path, noises, n, rule)
    outdir, out = Path(run["outdir"]), admission.folder_of(run)
    before = {path: path.stat().st_mtime_ns for path in outdir.rglob("*")}
    admission.run_admission(run, groups)
    assert before == {path: path.stat().st_mtime_ns for path in outdir.rglob("*")}      # the run is only read
    return SimpleNamespace(out=out, run=run, groups=groups, cotton=groups[0].pairs,
                           paths=admission.tables_of(groups, ["w50"]), readouts=pd.read_csv(out / "readouts.tsv", sep="\t"),
                           verdicts=pd.read_csv(out / "verdicts.tsv", sep="\t", keep_default_na=False,
                                                na_values={"S": ["", "nan"], "change": ["", "nan"]}))


@pytest.fixture(scope="module")
def judged(tmp_path_factory):
    """21 cotton pairs, whose noise differs by up to 20%, and four foreign ones."""
    return run_on_toy_data(tmp_path_factory.mktemp("admission"), np.linspace(0.8, 1.2, 21), 400, RULE)


def test_only_the_pair_like_cotton_passes(judged):
    readouts, verdicts = judged.readouts, judged.verdicts
    got = verdicts[verdicts["design"].eq("matched")].set_index("pair_id")
    assert got.loc[["same", "noisy", "quiet"], "verdict"].tolist() == ["pass", "fail", "fail"]
    assert got.loc["far", "verdict"] in ("not_used", "not_estimable")
    e5 = readouts[readouts["design"].eq("matched")].groupby("pair_id")["E5"].mean()
    assert np.isnan(got.loc["far", "S"]) and got.loc["far", "change_within"] == "yes"
    assert e5["noisy"] > 1.5 and e5["quiet"] < 0.6 and 0.7 < e5["same"] < 1.3
    # The limits are the 19th smallest cotton values, so at most two cotton pairs lie above each of them.
    cotton = got[got["reference"]]
    assert len(cotton) == 21 and (cotton["S"] > cotton["S_limit"]).sum() == 2
    assert (cotton["change"] > cotton["change_limit"]).sum() == 2


def test_the_p_values_are_those_of_the_production_step(judged):
    out, paths = judged.out, judged.paths
    got = admission.score(out, "w50", ("c03", str(paths["w50", "c03"]), "c03"), ["c04"], ["noisy"], ["noisy"], KNN)
    pool = pd.read_csv(out / "pool/w50.tsv", sep="\t")
    pool = pool[(pool["reference"] | pool["pair_id"].eq("noisy")) & ~pool["pair_id"].isin(["c03", "c04"])]
    pool = pool[admission.ms.complete_rows(pool)]
    wanted = production(pd.read_csv(paths["w50", "c03"], sep="\t"), pool)[[f"{m}_empirical_pvalue" for m in METRICS]]
    assert got["n"] == 20 * 399 and np.isnan(got["p"]).sum() == 1
    np.testing.assert_allclose(got["p"], wanted, rtol=0, atol=1e-12)


def test_no_pair_is_in_its_own_background(judged, monkeypatch):
    out, paths, cotton, foreign = judged.out, judged.paths, [p["pair_id"] for p in judged.cotton], ["same", "noisy"]
    for design, candidates in admission.trial_plan(cotton, foreign).items():
        for candidate, trials in candidates.items():
            assert len(trials) == (20 if candidate in cotton else 21)
            assert candidate not in [query for query, _, _ in trials]
            sizes = set()
            for trial in trials:
                before, after = ({*cotton} - {trial[0], removed} | ({added} - {None})
                                 for removed, added in admission.backgrounds(candidate, trial))
                assert after - before == {candidate} and before < after and trial[0] not in after
                sizes.add((len(before), len(after)))
            assert sizes == {(20, 21) if design == "ordered" and candidate in foreign else (19, 20)}
    # What the scoring function really searches.
    seen = []
    real = admission.scaled_features
    monkeypatch.setattr(admission, "scaled_features", lambda x, background: seen.append(len(x)) or real(x, background))
    found = admission.score(out, "w50", ("c00", str(paths["w50", "c00"]), "c00"), [], [], ["c01"], KNN)
    assert found["n"] == 20 * 399 == seen[0]
    with pytest.raises(ValueError):
        admission.score(out, "w50", ("c00", str(paths["w50", "c00"]), "c00"), [], [], ["c00"], KNN)


def table_for(foreign, cotton=1.1):
    """Readouts with 21 cotton pairs, E5 from 1 to ``cotton``, and one foreign pair."""
    rows = [dict(design="matched", pair_id=f"c{i}", species="cotton", reference=True, scale=scale, metric=metric,
                 use=1.0, expected_extreme=50.0, E5=e5, mean_abs_change=0.001 * i)
            for i, e5 in enumerate(np.linspace(1, cotton, 21)) for scale in ("w25", "w50") for metric in "ab"]
    return pd.DataFrame(rows + [{**row, "pair_id": "x", "species": "moss", "reference": False, "E5": 1.0,
                                 "mean_abs_change": 0.0, **foreign} for row in rows[:4]])


@pytest.mark.parametrize("foreign, verdict", [
    ({}, "pass"), (dict(E5=1.2), "fail"), (dict(E5=1 / 1.2), "fail"), (dict(mean_abs_change=0.0185), "fail"),
    (dict(E5=0.0), "fail"),                                      # never extreme: too quiet, not missing
    (dict(use=0.29), "not_used"), (dict(use=0.0, E5=np.nan, expected_extreme=0.0), "not_used"),
    (dict(expected_extreme=8.9), "not_estimable"), (dict(E5=np.nan), "not_estimable"),
    (dict(mean_abs_change=np.nan), "not_estimable")])
def test_every_verdict(foreign, verdict):
    got = admission.decide(table_for(foreign), PLAN["admission"], ["a", "b"]).set_index("pair_id").loc["x"]
    assert got["verdict"] == verdict
    if foreign.get("E5") == 0:
        assert np.isinf(got["S"])
    assert got["change_limit"] == pytest.approx(0.018)


def test_one_missing_readout_is_enough_for_no_verdict():
    table = table_for({})
    last = table.index[-1]
    for broken in (table.drop(last), table.assign(E5=table["E5"].where(table.index != last))):
        got = admission.decide(broken, PLAN["admission"], ["a", "b"]).set_index("pair_id").loc["x"]
        assert (got["verdict"], got["missing"]) == ("not_estimable", "w50:b") and "w50:b" in got["reason"]
        assert np.isnan(got["S"]) and got["S_within"] == "unknown"
    whole_scale = table[~(table["pair_id"].eq("x") & table["scale"].eq("w50"))]
    got = admission.decide(whole_scale, PLAN["admission"], ["a", "b"]).set_index("pair_id").loc["x"]
    assert (got["verdict"], got["missing"]) == ("not_estimable", "w50:a,w50:b")


def test_a_label_does_not_hide_a_noisy_pair():
    for own, verdict in ((dict(expected_extreme=5.0), "not_estimable"), (dict(use=0.2), "not_used")):
        table = admission.decide(table_for({**own, "E5": 4.0}), PLAN["admission"], ["a", "b"])
        got = table.set_index("pair_id").loc["x"]
        assert (got["verdict"], got["S"], got["S_within"], got["change_within"]) == (verdict, 2.0, "no", "yes")
        table = pd.concat([table, table.assign(design="ordered")])
        text = admission.summary({"admission": PLAN["admission"]}, table,
                                 table_for(own).assign(split5=0.0, split1=0.0), None)
        assert "2.000（超过）" in text and admission.VERDICT[verdict] in text


def test_a_yardstick_that_cannot_be_estimated_stops_the_job():
    for change in (dict(E5=np.nan), dict(expected_extreme=8.9)):
        broken = table_for({})
        broken.loc[broken["pair_id"].eq("c4"), list(change)] = list(change.values())
        with pytest.raises(ValueError, match="yardstick cannot be estimated.*c4"):
            admission.decide(broken, PLAN["admission"], ["a", "b"])
    broken = table_for({})
    broken.loc[broken["pair_id"].isin(["c0", "c1", "c2"]), "E5"] = 0
    with pytest.raises(ValueError, match="limit of S is not finite"):
        admission.decide(broken, PLAN["admission"], ["a", "b"])
    with pytest.raises(ValueError, match="21 cotton pairs"):
        admission.decide(broken[broken["pair_id"] != "c5"], PLAN["admission"], ["a", "b"])


def test_equal_values_at_the_edge_share_the_places():
    found = np.array([[5., 3, 3, 3, 1, 0], [6, 5, 4, 3, 2, 1], [2, 2, 2, 2, 2, 2]])
    owners = np.array([[0, 0, 1, 1, 2, 2], [0, 1, 1, 0, 0, 0], [0, 0, 0, 1, 1, 2]])
    edge = np.sort(found, axis=1)[:, -2]
    counts, shared = admission.extreme_counts(found, owners, edge, 2, 3)
    np.testing.assert_allclose(counts, [(1 + 1 / 3) + 1 + 1, 2 / 3 + 1 + 2 / 3, 1 / 3])
    assert shared == 2 and counts.sum() == pytest.approx(6)
    order = np.array([4, 2, 0, 5, 1, 3])
    again, _ = admission.extreme_counts(found[:, order], owners[:, order], edge, 2, 3)
    assert (again == counts).all()


def test_the_order_of_the_background_changes_nothing(tmp_path):
    """With rounded scores, so that many of them are equal."""
    rng, frames = np.random.default_rng(3), []
    for i in range(7):
        pair = pair_of(f"c{i}", "cotton")
        frame = windows(rng, pair).assign(pair_id=pair["pair_id"], reference=True)
        frames.append(frame.round({"MSE": 2, "SSIM": 2, "Spearman": 2, "NCC": 2, "tw_statistic": 2}))
    pool, got = pd.concat(frames, ignore_index=True), []
    frames[0].to_csv(tmp_path / "query.tsv", sep="\t", index=False)
    for name, table in (("a", pool), ("b", pool.sample(frac=1, random_state=1))):
        (tmp_path / name / "pool").mkdir(parents=True)
        table.to_csv(tmp_path / name / "pool/w50.tsv", sep="\t", index=False)
        pd.DataFrame([dict(sample_id=f"c{i}_{s}", exclusion_unit=f"c{i}", species="cotton", protocol="x", bio_rep=s,
                           library_ids="NA") for i in range(7) for s in (1, 2)]
                     ).to_csv(tmp_path / name / "sample_units.tsv", sep="\t", index=False)
        got.append(admission.score(tmp_path / name, "w50", ("c0", str(tmp_path / "query.tsv"), "c0"), [], [],
                                   ["c1", "c4"], KNN))
    first, second = got
    assert (first["split"] > 100).all() and (first["split"] == second["split"]).all()
    assert (first["p"] == second["p"]).all()
    for name in ("c1", "c4"):
        a, b = first["pairs"][name], second["pairs"][name]
        assert (a["e5"] == b["e5"]).all() and (a["e1"] == b["e1"]).all() and a["e5"].min() > 0
        assert sorted(a["used"]) == sorted(b["used"])


def test_the_rule_is_the_registered_one():
    rule = PLAN["admission"]
    assert (rule["scales"], rule["cotton_pairs"], rule["pass_rank"], rule["min_use"], rule["min_expected_extreme"]) == (
        ["w25", "w50"], 21, 19, 0.30, 9)


def test_the_comparison_with_all_passed_pairs_and_the_summary(judged):
    assert "有 1 对通过：same" in (judged.out / "summary.md").read_text()
    shares = pd.read_csv(judged.out / "together_shares.tsv", sep="\t")
    assert len(shares) == 21 * 2 * 5
    assert shares.groupby("background")["n_background"].unique().map(list).to_dict() == {
        "cotton_only": [7980], "cotton_and_passed": [8379]}
    none = judged.verdicts.assign(verdict="fail")
    text = admission.summary(judged.run, none, judged.readouts, None)
    assert "并列值" in text and "近似标准误" in text
    assert "有 0 对通过。背景池只用棉花" in text and "棉花加全部通过的配对" not in text


def test_other_p_values_than_the_finished_run_stop_the_job():
    keys = pd.DataFrame(dict(chrom=["1"] * 3, window_id=[0, 1, 2], window_start=[0, 5, 10], window_end=[5, 10, 15],
                             comparison="x"))
    p, metrics = np.array([[0.1], [np.nan], [0.3]]), ["a"]
    finished = keys.assign(chrom=1, a_empirical_pvalue=p[:, 0])
    admission.check_production(keys, p, finished[::-1], metrics, "x")          # joined by window, not by position
    wrong_p = [p + 1e-9, np.array([[0.1], [0.2], [0.3]]), np.array([[0.1], [np.nan], [np.nan]])]
    cases = [(keys, q, finished) for q in wrong_p]
    cases += [(keys, p, finished[:2]), (keys[:2], p[:2], finished), (keys, p, finished.assign(window_id=[0, 1, 3])),
              (keys, p, pd.concat([finished, finished[:1]]))]
    for case in cases:
        with pytest.raises(RuntimeError, match="differ|twice"):
            admission.check_production(*case, metrics, "x")


def test_only_a_finished_run_with_whole_tables_is_read(tmp_path):
    run, groups = toy_run(tmp_path, np.ones(2), 60, RULE, score=False)
    admission.check_source(run, groups)
    outdir, pair = Path(run["outdir"]), groups[1].pairs[0]
    table, scored, before = (admission.pilot.pair_file(groups[1].out, "w50", pair, *kind) for kind in (
        (), ("knn_enriched", "knn_empirical_pvalue"), ("covariates",)))
    counted, log = outdir / "summary/pool_composition.tsv", outdir / "logs/dsub/final_8.log"

    def refused(path, change, message):
        old = path.read_text()
        path.write_text(change(old))
        with pytest.raises((ValueError, RuntimeError, FileNotFoundError), match=message):
            admission.check_source(run, groups)
        path.write_text(old)

    def cut(text):
        return "".join(text.splitlines(keepends=True)[:-1])
    refused(table, cut, "not the number of windows")
    refused(table, lambda text: cut(text) + text.splitlines()[1] + "\n", "there twice|not the number")
    refused(scored, cut, "a window is missing")
    refused(before, cut, "a window is missing")
    refused(table, lambda text: text.replace("\t5\t1000000\t", "\t5\t1000001\t"), "a window is missing")
    refused(log, lambda text: text.replace("0", "1"), "no record of success")
    refused(log, lambda text: "", "no record of success")
    refused(counted, lambda text: "", "files are missing")
    refused(outdir / "logs/dsub/submitted.tsv", lambda text: text + "10\tfinal\t\n", "no record of success")
    for path in (table, scored, before):        # a wrong position that all tables share
        path.write_text(path.read_text().replace("\t5\t1000000\t", "\t5\t1000001\t"))
    with pytest.raises(ValueError, match="positions"):
        admission.check_source(run, groups)


def test_a_stopped_job_leaves_nothing_that_looks_finished(tmp_path, monkeypatch):
    run, groups = toy_run(tmp_path, np.ones(2), 60, RULE, score=False)
    out = admission.folder_of(run)
    monkeypatch.setattr(admission, "judge_candidates", lambda *_: 1 / 0)
    with pytest.raises(ZeroDivisionError):
        admission.run_admission(run, groups)
    assert [path.name for path in out.iterdir()] == ["unfinished"]
    with pytest.raises(FileExistsError):                    # not a second time in the same folder
        admission.run_admission(run, groups)
    with pytest.raises(FileExistsError, match="--attempt 2"):
        admission.check_folder(run, 1)
    admission.check_folder(run, 2)
    with pytest.raises(FileNotFoundError, match="no attempt 2"):
        admission.check_folder(run, 3)
    second = admission.folder_of(run, 2)
    (second / "unfinished").mkdir(parents=True)
    for name in ("readouts.tsv", "summary.md", "verdicts.tsv"):
        (second / "unfinished" / name).write_text(name)
    moved, real = [], os.rename
    monkeypatch.setattr(os, "rename", lambda a, b: moved.append(Path(b).name) or real(a, b))
    admission.publish(second, second / "unfinished")
    assert moved == ["readouts.tsv", "summary.md", "verdicts.tsv", "SUCCESS.json"]
    for attempt in (1, 2, 3):
        with pytest.raises(FileExistsError, match="already finished"):
            admission.check_folder(run, attempt)


@pytest.fixture
def script(tmp_path):
    """The submission script in a copy of the repository, with outputs in tmp_path and a dsub that records its calls."""
    shutil.copytree(REPO / "config", tmp_path / "repo/config")
    shutil.copytree(REPO / "scripts", tmp_path / "repo/scripts", ignore=shutil.ignore_patterns("__pycache__"))
    plan = tmp_path / "repo/config/multispecies_background.yaml"
    plan.write_text(plan.read_text().replace("/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/outputs", str(tmp_path)))
    stub, calls = tmp_path / "stub", tmp_path / "stub/calls"
    stub.mkdir()
    (stub / "dsub").write_text(f"#!/bin/sh\necho \"$@\" >> {calls}\necho 'Submit job <41> successfully.'\n")
    (stub / "dsub").chmod(0o755)

    def call(*arguments):
        return subprocess.run(["bash", str(tmp_path / "repo" / SUBMIT), *arguments], text=True, capture_output=True,
                              env={"PATH": f"{stub}:/usr/bin:/bin", "HOME": str(tmp_path)})
    return SimpleNamespace(call=call, calls=calls, folder=tmp_path)


def test_no_wrong_command_line_reaches_dsub(script):
    good = {"--dry-run": ["first_scope"], "--test": ["unit"], "--sample": ["import_test", "Arabidopsis_WT_bio1"],
            "--md5": ["second_scope"], "--admit": ["first_scope"], "--submit": ["first_scope"],
            "--resubmit": ["first_scope", "5400", "final"], "--on-node": ["unit"]}
    wrong = [[], [""], [" "], ["first_scope"], ["--nothing", "first_scope"], ["--dry-run --submit", "first_scope"],
             ["--test unit --dry-run"], ["--test", "unit --dry-run"], ["--test", "unit", "--dry-run"], ["--tes", "unit"],
             ["--admit", "first_scope", "--sry-run"], ["--admit", "first_scope", "--dry-run", "--attempt", "2"],
             ["--admit", "first_scope", "--attempt"], ["--admit", "first_scope", "--attempt", "1"],
             ["--admit", "first_scope", "--attempt", "two"], ["--admit", "first_scope", "--attempt", "2", "--submit"],
             ["--resubmit", "first_scope", "soon", "final"], ["--resubmit", "first_scope", "5400"]]
    for mode, rest in good.items():
        wrong += [[" ".join([mode, *rest])], [mode, " ".join([*rest, "--dry-run"])], [mode, *rest, "surplus"],
                  [mode, *rest, ""], [mode, *rest, " "], [mode, "no_such_run", *rest[1:]], [mode, "", *rest[1:]],
                  [f"{mode} ", *rest]]
        wrong += [[mode]] if mode != "--test" else []       # --test alone means all parts
    names = {path.name for path in script.folder.iterdir()}
    with ThreadPoolExecutor(4) as pool:
        for arguments, done in zip(wrong, pool.map(lambda arguments: script.call(*arguments), wrong)):
            assert done.returncode == 2 and done.stderr, (arguments, done.stdout, done.stderr)
    assert not script.calls.exists() and {path.name for path in script.folder.iterdir()} == names


def test_only_a_complete_run_and_a_new_folder_are_admitted(script):
    out = script.folder / "multispecies_bg_first_scope"
    for options in ((), ("--dry-run",)):
        done = script.call("--admit", "first_scope", *options)
        assert done.returncode == 1 and "is incomplete" in done.stderr and "dsub" not in done.stdout
    (script.folder / "multispecies_bg_first_scope_admission").mkdir()
    for options in ((), ("--dry-run",)):
        done = script.call("--admit", "first_scope", *options)
        assert done.returncode == 1 and "use --attempt 2" in done.stderr
        done = script.call("--admit", "first_scope", "--attempt", "2", *options)
        assert done.returncode == 1 and "is incomplete" in done.stderr
    assert not script.calls.exists() and not out.exists()


@pytest.mark.parametrize("options, folder", [((), "admission"), (("--attempt", "2"), "admission_2")])
def test_the_admission_job(script, options, folder):
    """With a program that finds nothing wrong."""
    (script.folder / "repo/scripts/multispecies_admission.py").write_text(
        "import sys, pathlib\n"
        f"pathlib.Path({str(script.folder)!r}, 'asked').open('a').write(' '.join(sys.argv[1:]) + '\\n')\n")
    out = script.folder / f"multispecies_bg_first_scope_{folder}"
    done = script.call("--admit", "first_scope", *options, "--dry-run")
    assert done.returncode == 0 and "at most 4.00 core-hours" in done.stdout and not script.calls.exists()
    assert f"{out}/code/scripts/multispecies_admission.py run first_scope --attempt {(options or (0, 1))[1]}" in done.stdout
    (out / "logs/dsub").mkdir(parents=True)
    done = script.call("--admit", "first_scope", *options)
    assert done.returncode == 0, done.stderr
    calls = script.calls.read_text().splitlines()
    assert len(calls) == 1 and "-T 1800" in calls[0] and "cpu=8" in calls[0] and str(out) in calls[0]
    assert [line.split()[0] for line in (script.folder / "asked").read_text().splitlines()] == ["check", "prepare"]
