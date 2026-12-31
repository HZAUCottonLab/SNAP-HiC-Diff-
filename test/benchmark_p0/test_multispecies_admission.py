"""Checks of the rule that decides which pairs of other species join the cotton background. No scheduler and no git."""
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
# One scale and every fourth window, so that the test is short; the limits are the real ones.
RULE = {**PLAN["admission"], "scales": ["w50"], "query_step": {"w50": 4}, "cores": 2}


def windows(rng, pair, noise=1.0, shift=0.0, n=400):
    """Windows that do not overlap. The five scores grow with the covariate EC and with ``noise``."""
    x = rng.normal(size=(n, 3)) + shift
    level = 0.02 * noise * np.exp(0.3 * x[:, 0])
    score = {m: np.abs(rng.normal(size=n)) * level for m in ("MSE", "SSIM", "Spearman", "NCC")}
    start = np.arange(n) * 200_000
    return pd.DataFrame({
        "chrom": "1", "window_start": start, "window_end": start + 200_000, "sample_a": pair["sample_a"],
        "sample_b": pair["sample_b"], "EC": x[:, 0], "IB": x[:, 1], "SP": x[:, 2], "MSE": score["MSE"],
        **{m: 1 - score[m] for m in ("SSIM", "Spearman", "NCC")}, "tw_pvalue": 0.5,
        "tw_statistic": np.abs(rng.normal(size=n)) * level, "comparison": pair["pair_id"]})


def pair_of(name, species, **changes):
    return dict(pair_id=name, species=species, unit=name, sample_a=f"{name}_1", sample_b=f"{name}_2",
                independence_group=name, reference=species == "cotton", **changes)


def run_on_toy_data(tmp_path, noises, n, rule):
    """The whole job on cotton pairs with these noise factors and four foreign pairs."""
    rng, outdir = np.random.default_rng(1), tmp_path / "run"
    foreign = dict(same={}, noisy=dict(noise=2.0), quiet=dict(noise=0.5), far=dict(shift=12.0))
    settings = {"cotton": {f"c{i:02}": dict(noise=noise) for i, noise in enumerate(noises)}, "moss": foreign}
    groups = []
    for species, own in settings.items():
        pairs = [pair_of(name, species) for name in own]
        groups.append(SimpleNamespace(species=species, pairs=pairs, out=outdir / species, finished=False, chroms=["1"]))
        for pair in pairs:
            path = admission.pilot.pair_file(outdir / species, "w50", pair)
            path.parent.mkdir(parents=True)
            windows(rng, pair, n=n, **own[pair["pair_id"]]).to_csv(path, sep="\t", index=False)
    pd.DataFrame([dict(sample_id=p[s], exclusion_unit=p["unit"], species=p["species"], protocol="x", bio_rep=1,
                       library_ids="NA") for g in groups for p in g.pairs for s in ("sample_a", "sample_b")]
                 ).to_csv(outdir / "sample_units.tsv", sep="\t", index=False)
    run = dict(outdir=str(outdir), reference_species="cotton", admission=rule)
    out = admission.folder_of(run)
    out.mkdir()
    before = {path: path.stat().st_mtime_ns for path in outdir.rglob("*")}
    admission.run_admission(run, groups)
    assert before == {path: path.stat().st_mtime_ns for path in outdir.rglob("*")}      # the run is only read
    return SimpleNamespace(out=out, run=run, cotton=groups[0].pairs, paths=admission.tables_of(groups, ["w50"]),
                           readouts=pd.read_csv(out / "readouts.tsv", sep="\t"),
                           verdicts=pd.read_csv(out / "verdicts.tsv", sep="\t"))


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
    assert e5["noisy"] > 1.5 and e5["quiet"] < 0.6 and 0.7 < e5["same"] < 1.3
    # The limits are the 19th smallest cotton values, so at most two cotton pairs lie above each of them.
    cotton = got[got["reference"]]
    assert len(cotton) == 21 and (cotton["S"] > cotton["S_limit"]).sum() == 2
    assert (cotton["change"] > cotton["change_limit"]).sum() == 2


def test_the_p_values_are_those_of_the_production_step(judged):
    from compute_knn_empirical_pvalue import compute_knn_pvalues, derive_scores
    from knn_background import dynamic_k
    out, paths = judged.out, judged.paths
    got = admission.score(out, "w50", ("c03", str(paths["w50", "c03"]), "c03"), ["c04"], ["noisy"], ["noisy"], 1, KNN)
    pool = pd.read_csv(out / "pool/w50.tsv", sep="\t")
    pool = pool[(pool["reference"] | pool["pair_id"].eq("noisy")) & ~pool["pair_id"].isin(["c03", "c04"])]
    pool = derive_scores(pool.reset_index(drop=True), KNN["derive_scores"])
    frame = derive_scores(pd.read_csv(paths["w50", "c03"], sep="\t"), KNN["derive_scores"])
    k = dynamic_k(len(pool), KNN["knn_k"])
    wanted = compute_knn_pvalues(frame, pool, k, 1, KNN["score_columns"], os.devnull)
    wanted = wanted[0] if isinstance(wanted, tuple) else wanted
    wanted = np.column_stack([wanted[f"{m}_empirical_pvalue"] for m in KNN["score_columns"]])
    assert (got["n"], got["k"]) == (20 * 400, k)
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
    found = admission.score(out, "w50", ("c00", str(paths["w50", "c00"]), "c00"), [], [], ["c01"], 4, KNN)
    assert found["n"] == 20 * 400 == seen[0]
    with pytest.raises(ValueError):
        admission.score(out, "w50", ("c00", str(paths["w50", "c00"]), "c00"), [], [], ["c00"], 4, KNN)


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
    (dict(expected_extreme=8.9), "not_estimable"), (dict(E5=np.nan), "not_estimable")])
def test_every_verdict(foreign, verdict):
    got = admission.decide(table_for(foreign), PLAN["admission"]).set_index("pair_id").loc["x"]
    assert got["verdict"] == verdict
    if foreign.get("E5") == 0:
        assert np.isinf(got["S"])
    assert got["change_limit"] == pytest.approx(0.018)


def test_a_yardstick_without_values_lets_nothing_pass():
    broken = table_for({})
    broken.loc[broken["pair_id"].isin(["c0", "c1", "c2"]), "E5"] = 0
    assert admission.decide(broken, PLAN["admission"]).set_index("pair_id").loc["x", "verdict"] == "not_estimable"
    with pytest.raises(ValueError, match="21 cotton pairs"):
        admission.decide(broken[broken["pair_id"] != "c5"], PLAN["admission"])


def test_the_rule_is_the_registered_one():
    rule = PLAN["admission"]
    assert (rule["scales"], rule["cotton_pairs"], rule["pass_rank"], rule["min_use"], rule["min_expected_extreme"]) == (
        ["w25", "w50"], 21, 19, 0.30, 9)


def test_the_comparison_with_all_passed_pairs_and_the_summary(judged):
    assert "有 1 对通过：same" in (judged.out / "summary.md").read_text()
    shares = pd.read_csv(judged.out / "together_shares.tsv", sep="\t")
    assert len(shares) == 21 * 2 * 5
    assert shares.groupby("background")["n_background"].unique().map(list).to_dict() == {
        "cotton_only": [8000], "cotton_and_passed": [8400]}
    none = judged.verdicts.assign(verdict="fail")
    text = admission.summary(judged.run, none, judged.readouts, None)
    assert "有 0 对通过。背景池只用棉花" in text and "棉花加全部通过的配对" not in text


def test_other_p_values_than_the_finished_run_stop_the_job():
    metrics, p = ["a"], np.array([[0.1], [np.nan]])
    enriched = pd.DataFrame({"a_empirical_pvalue": [0.1, 0.7, np.nan, 0.7]})
    admission.check_production(p, enriched, 2, metrics, "x")
    for wrong in (p + 1e-9, np.array([[0.1], [0.2]]), p[:1]):
        with pytest.raises(RuntimeError, match="differ"):
            admission.check_production(wrong, enriched, 2, metrics, "x")


def test_a_job_is_refused_if_the_folder_exists_or_a_table_is_missing(tmp_path):
    import multispecies_background as ms
    shutil.copytree(REPO / "config", tmp_path / "repo/config")
    shutil.copytree(REPO / "scripts", tmp_path / "repo/scripts", ignore=shutil.ignore_patterns("__pycache__"))
    plan = tmp_path / "repo/config/multispecies_background.yaml"
    plan.write_text(plan.read_text().replace("/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/outputs", str(tmp_path)))
    stub, out = tmp_path / "stub", tmp_path / "multispecies_bg_first_scope"
    stub.mkdir()
    (stub / "dsub").write_text(f"#!/bin/sh\ntouch {stub}/called\n")
    (stub / "dsub").chmod(0o755)

    def admit(*options):
        return subprocess.run(["bash", str(tmp_path / "repo" / SUBMIT), "--admit", "first_scope", *options], text=True,
                              capture_output=True, env={"PATH": f"{stub}:/usr/bin:/bin", "HOME": str(tmp_path)})
    run, groups = ms.load("first_scope")
    tables = [Path(str(path).replace(run["outdir"], str(out)))
              for path in admission.tables_of(groups, admission.pilot.SCALES).values()]
    assert len(tables) == 23 * 5 and all(out in path.parents for path in tables)
    for path in [out / "sample_units.tsv", *tables[:-1]]:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("x\n")
    done = admit()
    assert done.returncode == 1 and "1 of 116 files are missing" in done.stderr
    tables[-1].parent.mkdir(parents=True, exist_ok=True)
    tables[-1].write_text("")                   # an empty table is not a finished one
    assert "1 of 116 files are missing" in admit("--dry-run").stdout
    tables[-1].write_text("x\n")
    done = admit("--dry-run")
    assert done.returncode == 0 and "would be refused" not in done.stdout and "at most 2.00 core-hours" in done.stdout
    assert "multispecies_admission.py run first_scope" in done.stdout
    assert not Path(f"{out}_admission").exists()
    Path(f"{out}_admission").mkdir()
    done = admit()
    assert done.returncode == 1 and "already exists" in done.stderr
    assert admit("--sry-run").returncode == 2 and not (stub / "called").exists()
    done = subprocess.run(["bash", str(tmp_path / "repo" / SUBMIT), "--test", "unit", "--dry-run"], text=True,
                          capture_output=True, env={"PATH": f"{stub}:/usr/bin:/bin", "HOME": str(tmp_path)})
    assert done.returncode == 2 and "unknown part: --dry-run" in done.stderr and not (stub / "called").exists()
