"""Synthetic checks for the repeats of stage C without some accessions. No scheduler, no git, no real matrices."""
from collections import Counter
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
SUBMIT = REPO / "config/dsub_submit_hc04_a01_clean_pool.sh"
HEADER = "accession\treason\tevidence\tdecision_date\n"


def test_runs_have_the_registered_pairs():
    import hc04_a01 as pilot
    import hc04_a01_rerun as rerun
    _, everyone = pilot.load_plan()
    for name, roles in (("positive_control", {"tuning": 6, "calibration": 26}),
                        ("drop10", {"tuning": 4, "calibration": 18}),
                        ("drop10_h1410", {"tuning": 4, "calibration": 17}),
                        ("size_control", {"tuning": 4, "calibration": 18})):
        settings, pairs, rows, source, _ = rerun.load_run(name)
        assert Counter(p["role"] for p in pairs) == roles and set(rows) == set(rerun.samples_of(pairs))
        assert source.name == pilot.RUN_NAME and Path(settings["outdir"]).name != pilot.RUN_NAME
        units = {p["unit"] for p in pairs}
        if name == "positive_control":
            assert pairs == everyone
        if name == "drop10":
            assert {p["unit"] for p in pairs if p["role"] == "tuning"} == {"H1394", "H1406", "H1436", "L113"}
            assert {"H1398", "H1410"} <= units
        if name == "drop10_h1410":
            assert "H1410" not in units


@pytest.mark.parametrize("text, problem", [
    (HEADER, "need rows"), ("accession\treason\nL134\tx\n", "need rows"),
    (HEADER + "L134\tx\t\t2026-12-31\n", "need rows"),
    (HEADER + "L999\tx\ty\tz\n", "L999"), (HEADER + 2 * "L134\tx\ty\tz\n", "L134")])
def test_a_faulty_exclusion_table_is_refused(tmp_path, text, problem):
    import hc04_a01_rerun as rerun
    (tmp_path / "table.tsv").write_text(text)
    with pytest.raises(ValueError, match=problem):
        rerun.excluded_accessions([tmp_path / "table.tsv"], {"L134", "L158"})
    assert rerun.excluded_accessions([], {"L134"}) == set()


def snapshot(folder):
    return {str(p.relative_to(folder)): (p.stat().st_size, p.stat().st_mtime_ns, p.read_bytes())
            for p in sorted(folder.rglob("*")) if p.is_file()}


@pytest.fixture
def linked(tmp_path):
    """A small finished run of two pairs, and the new folder whose files are linked to it."""
    import hc04_a01 as pilot
    import hc04_a01_rerun as rerun
    settings, pairs = pilot.load_plan()
    rows, pairs = pilot.read_inventory(settings, pairs), pairs[:2]
    rows = {s: rows[s] for s in rerun.samples_of(pairs)}
    source, out = tmp_path / "source", tmp_path / "out"
    settings = {**settings, "outdir": str(out), "cpu": {**settings["cpu"], "final": 4}}
    for name in rerun.upstream_files(pairs):
        (source / name).parent.mkdir(parents=True, exist_ok=True)
        (source / name).write_text(f"source {name}\n")
    for p in pairs:
        for scale in pilot.SCALES:
            pd.DataFrame([dict(comparison=p["pair_id"], sample_a=p["sample_a"], sample_b=p["sample_b"],
                               chrom=pilot.CHROM)]).to_csv(pilot.pair_file(source, scale, p), sep="\t", index=False)
    (source / "summary").mkdir()
    pd.DataFrame([dict(sample_id=s, converged=True) for s in [*rows, "other_rep1"]]).to_csv(
        source / "summary/A_ice_convergence.tsv", sep="\t", index=False)
    before = snapshot(source)
    (out / "tmp").mkdir(parents=True)
    (out / "code").symlink_to(REPO, target_is_directory=True)
    files = rerun.link_upstream(settings, pairs, rows, source)
    pilot.write_table(rerun.input_table({str(source / f): read for f, read in files.items()}), out / "inputs.tsv")
    return pilot, rerun, settings, pairs, source, out, before


def test_only_stage_c_runs_and_its_writes_stay_out_of_the_source(linked):
    pilot, rerun, settings, pairs, source, out, before = linked
    ice = pd.read_csv(out / "summary/A_ice_convergence.tsv", sep="\t")
    assert list(ice["sample_id"]) == rerun.samples_of(pairs)
    with rerun.guarded(settings, source):
        pilot.write_pools(settings, pairs)
        rerun.check_rules(settings, pairs)
        targets = [pilot.union_file(out, p) for p in pairs]
        command, run, environment, _ = pilot.planned_rules(settings, "final", "final", targets)
        text = subprocess.run([*command, "-n", "--", *map(str, targets)], cwd=run, env=environment,
                              capture_output=True, text=True, check=True).stdout
        written = {path for line in re.findall(r"^ +(?:output|log|benchmark): (.*)$", text, re.M)
                   for path in re.sub(r" \(.*?\)", "", line).split(", ")}
        # 5 scales: one validation, and KNN and Meltron per pair; one union per pair.
        assert len(written) > 5 * 2 * 2 and {str(t) for t in targets} <= written
        for path in map(Path, written):
            assert path.is_absolute() and path.is_relative_to(out)
            path.parent.mkdir(parents=True, exist_ok=True)
            assert not path.is_symlink() and path.resolve().is_relative_to(out.resolve())
            path.write_text("written by stage C")       # a plain write would follow a link
    # The programs replace a file; even at a linked path that changes only the link.
    link = out / "depth_table.tsv"
    assert link.is_symlink()
    pilot.write_table(pd.DataFrame({"a": [1]}), link)
    assert not link.is_symlink() and snapshot(source) == before
    assert not any(p.is_symlink() for p in out.glob("background/*/*"))
    checksums = pd.read_csv(out / "summary/input_checksums.tsv", sep="\t")
    # Read by stage C: the depth table, two files per sample, one table per pair and scale.
    assert len(checksums) == 1 + 2 * 4 + 5 * 2 and list(checksums.columns) == ["path", "size", "mtime_ns", "sha256"]


def test_a_folder_link_or_a_changed_source_stops_the_job(linked):
    _, rerun, settings, pairs, source, out, _ = linked
    rerun.check_links(out, source)
    trap = out / "multiscale"
    trap.symlink_to(source, target_is_directory=True)
    with pytest.raises(RuntimeError, match="unexpected link"):
        rerun.check_links(out, source)
    trap.unlink()
    trap.symlink_to(source / "depth_table.tsv")         # a registered file at another place
    with pytest.raises(RuntimeError, match="unexpected link"):
        rerun.check_links(out, source)
    trap.unlink()
    with pytest.raises(RuntimeError, match="source files"):
        with rerun.guarded(settings, source):
            (source / "depth_table.tsv").write_text("changed")


def test_an_existing_folder_is_refused(tmp_path, monkeypatch):
    import hc04_a01_rerun as rerun
    runs = yaml.safe_load(rerun.RUNS.read_text())
    for name, run in runs["runs"].items():
        run["outdir"] = str(tmp_path / name)
    (tmp_path / "runs.yaml").write_text(yaml.safe_dump(runs))
    monkeypatch.setattr(rerun, "RUNS", tmp_path / "runs.yaml")
    (tmp_path / "drop10_h1410").mkdir()
    with pytest.raises(FileExistsError, match="drop10_h1410"):
        rerun.prepare(["drop10", "drop10_h1410"])
    assert not (tmp_path / "drop10").exists() and not list((tmp_path / "drop10_h1410").iterdir())


def test_the_size_control_scores_like_the_program_on_a_reduced_pool(tmp_path):
    """Five pairs of 600 windows; two are drawn out, and the scored pair leaves its own accession out."""
    import hc04_a01 as pilot
    import hc04_a01_rerun as rerun
    _, pairs = pilot.load_plan()
    pairs, scale, generator = pairs[:5], "w25", np.random.default_rng(0)
    for p in pairs:
        n = 600
        frame = pd.DataFrame({name: generator.random(n) for name in
                              ("EC", "IB", "SP", "MSE", "SSIM", "Spearman", "tw_statistic", "tw_pvalue", "NCC")})
        frame = frame.assign(chrom=pilot.CHROM, window_id=[str(i) for i in range(n)], window_start=range(n),
                             window_end=range(1, n + 1), comparison=p["pair_id"], sample_a=p["sample_a"],
                             sample_b=p["sample_b"], joint_valid_fraction=1.0)
        frame.loc[3, "MSE"] = np.nan
        frame.loc[5, "EC"] = np.nan
        path = pilot.pair_file(tmp_path, scale, p)
        path.parent.mkdir(parents=True)
        frame.to_csv(path, sep="\t", index=False)

    def pool(chosen, path):
        pilot.write_table(pd.concat([pilot.read_pair(pilot.pair_file(tmp_path, scale, p), p) for p in chosen]), path)
        return path
    pool(pairs, pilot.pool_file(tmp_path, scale))
    query, removed = pairs[1], frozenset(p["unit"] for p in pairs[3:])
    subprocess.run([sys.executable, "-B", REPO / "scripts/compute_knn_empirical_pvalue.py", "--comparison",
                    query["pair_id"], "--input", pilot.pair_file(tmp_path, scale, query), "--background",
                    pool(pairs[:3], tmp_path / "reduced.tsv"), "--sample-units", pilot.UNITS,
                    "--exclude-accessions", query["unit"], "--background-json", tmp_path / "audit.json",
                    "--calibration-diagnostics", "--out", tmp_path / "scored.tsv", "--log", tmp_path / "log",
                    "--config", REPO / "config/config.yaml", "--resolution-bp", "4000", "--window-bins", "25",
                    "--step-bins", "5", "--n-jobs", "2"], check=True, capture_output=True)
    scores = rerun.score(tmp_path, scale, query, removed)
    program = pd.read_csv(tmp_path / "scored.tsv", sep="\t", dtype=str, keep_default_na=False)[list(scores.columns)]
    assert scores.to_csv(index=False) == program.to_csv(index=False)
    shares = pd.DataFrame(rerun.control_task(tmp_path, scale, query, 1, removed, float("inf")))
    assert len(shares) == 5 * 2 and shares.loc[shares["metric"] == "MSE", "n_finite"].eq(598).all()
    assert rerun.control_task(tmp_path, scale, query, 1, removed, 0) is None


def test_draws_are_fixed_by_their_seed():
    import hc04_a01_rerun as rerun
    units = {f"U{i}" for i in range(32)}
    seeds = yaml.safe_load(rerun.RUNS.read_text())["size_control_seeds"]
    draws = [rerun.draw(units, 10, seed) for seed in seeds]
    assert len(set(draws)) == len(seeds) and all(len(d) == 10 and d < units for d in draws)
    assert draws == [rerun.draw(sorted(units, reverse=True), 10, seed) for seed in seeds]


def test_the_table_holds_the_registered_read_outs():
    import hc04_a01_rerun as rerun

    def shares(values, **keys):
        return pd.DataFrame([dict(scale=scale, pair_id=pair, metric="MSE", threshold=limit, rate=value, **keys)
                             for scale in ("w25", "w50") for limit in (0.05, 0.001) for pair, value in values.items()])
    before, after = {"a": 0.02, "b": 0.10, "c": 0.30}, {"a": 0.04, "b": 0.05, "c": 0.06}
    runs = {"before": (shares(before), pd.Series(before)), "drop10": (shares(after), pd.Series(after)),
            "drop10_h1410": (shares({"a": 0.05, "b": 0.07}), pd.Series({"a": 0.05, "b": 0.07}))}
    sets = {"3": (["a", "b", "c"], ["before", "drop10"]),
            "2": (["a", "b"], ["before", "drop10", "drop10_h1410"])}
    control = pd.concat([shares(before, draw=1), shares(after, draw=2), shares({**after, "b": 0.045}, draw=3)])
    table = rerun.comparison(runs, sets, control)
    # Per set: 2 thresholds, 2 scales, 4 statistics; and for the coverage 3 statistics and every pair.
    assert len(table) == 2 * 16 + (3 + 3) + (3 + 2) and list(table["pairs"].unique()) == ["3", "2"]
    first = table[(table["pairs"] == "3") & (table["readout"] == "share p<=0.05") & (table["scale"] == "w25")]
    first = first.set_index("statistic")
    assert first["before"].to_dict() == pytest.approx(
        {"median": 0.10, "sd": np.std([0.02, 0.10, 0.30], ddof=1), "max": 0.30, "pairs>=0.10": 2})
    assert first["drop10"].to_dict() == pytest.approx({"median": 0.05, "sd": 0.01, "max": 0.06, "pairs>=0.10": 0})
    assert first.loc["median", ["draws_min", "draws_median", "draws_max", "draws_below", "draws_equal",
                                "n_draws"]].tolist() == pytest.approx([0.045, 0.05, 0.10, 1, 1, 3])
    small = table[(table["pairs"] == "2") & (table["readout"] == "coverage")].set_index("statistic")
    assert small.loc["median", ["before", "drop10", "drop10_h1410"]].tolist() == pytest.approx([0.06, 0.045, 0.06])
    assert "n_draws" not in rerun.comparison(runs, sets).columns


def test_dry_run_stays_within_ten_core_hours_and_writes_nothing():
    import hc04_a01_rerun as rerun
    runs = yaml.safe_load(rerun.RUNS.read_text())["runs"]
    existed = {name: Path(run["outdir"]).exists() for name, run in runs.items()}
    done = subprocess.run(["bash", str(SUBMIT), "--dry-run"], check=True, capture_output=True, text=True,
                          env={**os.environ, "PATH": "/usr/bin:/bin"})
    *lines, last = done.stdout.splitlines()
    jobs = {job[job.index("-n") + 1]: job for job in map(shlex.split, lines)}
    assert list(jobs) == [f"hc04a01_{n}" for n in
                          ("clean_pool_test", "drop10", "drop10_h1410", "size_control", "compare")]
    hours = {name: int(job[job.index("-R") + 1].removeprefix("cpu=")) * int(job[job.index("-T") + 1]) / 3600
             for name, job in jobs.items()}
    assert hours["hc04a01_clean_pool_test"] <= 1 and sum(hours.values()) <= 10
    assert f"{sum(hours.values()):.2f} allocated" in last
    assert jobs["hc04a01_compare"][jobs["hc04a01_compare"].index("-D") + 1] == \
        "10000002=SUCCEEDED&&10000003=SUCCEEDED&&10000004=SUCCEEDED"
    folders = ("positive_control", "drop10", "drop10_h1410", "size_control", "size_control")
    for folder, job in zip(folders, jobs.values()):
        assert job[job.index("-o") + 1].startswith(runs[folder]["outdir"] + "/logs/dsub/")
        assert f"{runs[folder]['outdir']}/code/" in job[-1]
    assert existed == {name: Path(run["outdir"]).exists() for name, run in runs.items()}
    for arguments in ([], ["--submit", "--test"], ["--sumbit"]):
        assert subprocess.run(["bash", str(SUBMIT), *arguments], capture_output=True).returncode == 2
