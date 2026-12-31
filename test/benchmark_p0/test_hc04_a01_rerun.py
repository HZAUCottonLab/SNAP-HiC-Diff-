"""Synthetic checks for the repeats of stage C without some accessions. No scheduler, no git, no real matrices."""
from collections import Counter
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import socket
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
                        ("size_control", {"tuning": 4, "calibration": 18}),
                        ("compare", {"tuning": 4, "calibration": 18})):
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


def test_a_failed_job_still_checks_the_source(linked):
    _, rerun, settings, _, source, _, _ = linked
    with pytest.raises(ZeroDivisionError):
        with rerun.guarded(settings, source):
            1 / 0
    with pytest.raises(RuntimeError, match="source files") as caught:
        with rerun.guarded(settings, source):
            (source / "depth_table.tsv").write_text("changed")
            1 / 0
    assert isinstance(caught.value.__context__, ZeroDivisionError)


def test_an_existing_folder_is_refused(tmp_path, monkeypatch):
    import hc04_a01_rerun as rerun
    runs = yaml.safe_load(rerun.RUNS.read_text())
    for name, run in runs["runs"].items():
        run["outdir"] = str(tmp_path / name)
    (tmp_path / "runs.yaml").write_text(yaml.safe_dump(runs))
    monkeypatch.setattr(rerun, "RUNS", tmp_path / "runs.yaml")
    monkeypatch.setattr(rerun, "require_passed", lambda commit: None)
    monkeypatch.setattr(rerun.pilot, "git", lambda *command: "abc")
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
    query, removed = pairs[1], [p["unit"] for p in pairs[3:]]
    subprocess.run([sys.executable, "-B", REPO / "scripts/compute_knn_empirical_pvalue.py", "--comparison",
                    query["pair_id"], "--input", pilot.pair_file(tmp_path, scale, query), "--background",
                    pool(pairs[:3], tmp_path / "reduced.tsv"), "--sample-units", pilot.UNITS,
                    "--exclude-accessions", query["unit"], "--background-json", tmp_path / "audit.json",
                    "--calibration-diagnostics", "--out", tmp_path / "scored.tsv", "--log", tmp_path / "log",
                    "--config", REPO / "config/config.yaml", "--resolution-bp", "4000", "--window-bins", "25",
                    "--step-bins", "5", "--n-jobs", "2"], check=True, capture_output=True)
    scores, size = rerun.score(tmp_path, scale, query, removed)
    audit = json.loads((tmp_path / "audit.json").read_text())
    assert size == dict(n_background=audit["n_valid"], n_background_pairs=audit["remaining_pairs"], k=audit["k"])
    assert size["n_background_pairs"] == 2
    program = pd.read_csv(tmp_path / "scored.tsv", sep="\t", dtype=str, keep_default_na=False)[list(scores.columns)]
    assert scores.to_csv(index=False) == program.to_csv(index=False)
    rows = pd.DataFrame(rerun.control_task(tmp_path, scale, query, 1, removed, float("inf")))
    assert len(rows) == 5 * 2 and rows.loc[rows["metric"] == "MSE", "n_finite"].eq(598).all()
    assert rows["removed"].eq(",".join(removed)).all() and rows["k"].eq(audit["k"]).all()
    assert rerun.control_task(tmp_path, scale, query, 1, removed, 0) is None


def test_every_scored_pair_keeps_21_background_pairs():
    import hc04_a01 as pilot
    import hc04_a01_rerun as rerun
    units = {p["unit"] for p in pilot.load_plan()[1]}
    seeds = yaml.safe_load(rerun.RUNS.read_text())["size_control_seeds"]
    scored = [p["unit"] for p in rerun.load_run("size_control")[1]]
    drawn = set()
    for seed in seeds:
        order = rerun.dropped(units, None, 32, seed)
        drawn.add(tuple(order[:10]))
        assert set(order) == units
        for own in scored:
            removed = rerun.dropped(units, own, 10, seed)
            assert len(units - {own, *removed}) == 21 and own not in removed
            assert removed == [u for u in order[:11] if u != own][:10]      # one order for all pairs of a draw
            assert removed == rerun.dropped(sorted(units, reverse=True), own, 10, seed)
    assert len(drawn) == len(seeds) == 19


def test_attainable_share_follows_the_rounding_of_k():
    import hc04_a01_rerun as rerun
    # w25 with all pairs, drop10 and drop10_h1410: at most 2, 1 and 0 background windows above the observed value.
    assert [round(rerun.attainable(k, 0.001) * (k + 1)) - 1 for k in (3056, 2086, 1988)] == [2, 1, 0]
    for k in (999, 1000, 1036, 1988, 2086, 3056):
        p = np.arange(1, k + 2) / (k + 1)               # every value a p-value can take, equally often
        assert [rerun.attainable(k, limit) for limit in (0.05, 0.001)] == [(p <= 0.05).mean(), (p <= 0.001).mean()]
    frame = pd.DataFrame({"knn_valid_k": [1999, 1999, 1999, 0],
                          "MSE_empirical_pvalue": [1 / 2000, 2 / 2000, 0.5, np.nan]})
    size = dict(n_background=99950, n_background_pairs=21, k=1999)
    row = rerun.shares(frame, dict(pair_id="a"), size)[1]
    assert (row["threshold"], row["count"], row["n_finite"], row["attainable"]) == (0.001, 2, 3, 0.001)
    assert row["share/attainable"] == pytest.approx(2 / 3 / 0.001)
    with pytest.raises(ValueError, match="number of neighbours"):
        rerun.shares(frame, {}, {**size, "k": 2000})
    with pytest.raises(ValueError, match="no finite value"):
        rerun.shares(frame.assign(MSE_empirical_pvalue=np.nan), {}, size)


def test_only_the_same_windows_are_compared():
    import hc04_a01_rerun as rerun
    frame = pd.DataFrame(dict(chrom="HC04_A01", window_id=[1, 2, 3], window_start=[0, 10, 20], window_end=[10, 20, 30],
                              comparison="a", MSE_empirical_pvalue=[0.1, np.nan, 0.2],
                              d_NCC_empirical_pvalue=[0.1, 0.3, 0.2]))
    rerun.require_same_windows(frame, frame.assign(MSE_empirical_pvalue=[0.5, np.nan, 0.6]), "x")
    for other in (frame.iloc[:2], frame.iloc[:0], frame.assign(window_start=[0, 10, 21]),
                  frame.assign(MSE_empirical_pvalue=[0.1, 0.2, np.nan]), frame.drop(columns="d_NCC_empirical_pvalue")):
        with pytest.raises(RuntimeError, match="x: no windows"):
            rerun.require_same_windows(frame, other, "x")
    for empty in (frame.iloc[:0], frame.assign(MSE_empirical_pvalue=np.nan)):
        with pytest.raises(RuntimeError, match="x: no windows"):
            rerun.require_same_windows(empty, empty, "x")


@pytest.fixture
def passed(tmp_path, monkeypatch):
    """The folder of a test job whose positive control reported every expected result as identical."""
    import hc04_a01 as pilot
    import hc04_a01_rerun as rerun
    runs = yaml.safe_load(rerun.RUNS.read_text())
    for name, run in runs["runs"].items():
        run["outdir"] = str(tmp_path / name)
    (tmp_path / "runs.yaml").write_text(yaml.safe_dump(runs))
    monkeypatch.setattr(rerun, "RUNS", tmp_path / "runs.yaml")
    settings, pairs, *_ = rerun.load_run("positive_control")
    out = Path(settings["outdir"])
    pilot.write_table(pd.DataFrame(dict(result=rerun.control_items(pairs[0]), identical=True)),
                      out / "summary/positive_control.tsv")
    (out / pilot.PROVENANCE).write_text('{"commit": "abc", "uncommitted_changes": false}')
    return rerun, settings, pairs, out


def test_real_runs_need_the_marker_of_the_same_commit(passed, monkeypatch):
    rerun, settings, pairs, out = passed
    assert len(rerun.control_items(pairs[0])) == 18
    monkeypatch.setattr(rerun.pilot, "git", lambda *command: "abc")
    with pytest.raises(RuntimeError, match="has not passed"):
        rerun.prepare(["drop10"])
    rerun.mark_passed(settings, pairs)
    rerun.require_passed("abc")
    with pytest.raises(RuntimeError, match="passed at commit abc, but HEAD is def"):
        rerun.require_passed("def")
    monkeypatch.setattr(rerun.pilot, "git", lambda *command: "def")
    with pytest.raises(RuntimeError, match="HEAD is def"):
        rerun.prepare(["drop10", "drop10_h1410", "compare"])
    assert not (out.parent / "drop10").exists()


@pytest.mark.parametrize("change", [
    lambda lines: [], lambda lines: lines[:1], lambda lines: lines[:-1], lambda lines: [*lines[:-1], lines[-2]],
    lambda lines: [*lines, lines[-1]], lambda lines: [*lines[:-1], lines[-1].replace("True", "False")],
    lambda lines: [*lines[:-1], lines[-1].removesuffix("\tTrue")]])
def test_an_incomplete_or_failed_control_gives_no_marker(passed, change):
    rerun, settings, pairs, out = passed
    table = out / "summary/positive_control.tsv"
    table.write_text("".join(line + "\n" for line in change(table.read_text().splitlines())))
    with pytest.raises((RuntimeError, pd.errors.EmptyDataError)):
        rerun.mark_passed(settings, pairs)
    assert not (out / rerun.MARKER).exists()


def test_snakemake_itself_is_limited_to_stage_c(monkeypatch, tmp_path):
    import hc04_a01 as pilot
    import hc04_a01_rerun as rerun
    calls = []
    monkeypatch.setattr(pilot, "planned_rules", lambda *args: (["snakemake", "-p"], tmp_path, {}, set()))
    monkeypatch.setattr(pilot, "check_shell", lambda settings, stage: None)
    monkeypatch.setattr(pilot.subprocess, "run", lambda command, **options: calls.append(command))
    pilot.snakemake({}, "final", "final", ["target"], rerun.STAGE_C)
    pilot.snakemake({}, "final", "final", ["target"])
    assert calls == [["snakemake", "-p", "--allowed-rules", *sorted(rerun.STAGE_C), "--", "target"],
                     ["snakemake", "-p", "--", "target"]]


def program(path, text="#!/bin/sh\n"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    path.chmod(0o755)
    return str(path)


@pytest.fixture
def wrong_shell(tmp_path, monkeypatch):
    """A home whose .bashrc puts other programs first, as conda init does; nothing leads bash to it yet."""
    for name in ("python", "Rscript"):
        program(tmp_path / "wrong" / name)
    (tmp_path / ".bashrc").write_text(f'export PATH="{tmp_path}/wrong:$PATH"\n')
    monkeypatch.setenv("HOME", str(tmp_path))
    for name in [n for n in os.environ if n.startswith(("SSH_", "BASH_FUNC_")) or n in ("BASH_ENV", "ENV", "SHLVL")]:
        monkeypatch.delenv(name)
    return tmp_path


@pytest.mark.parametrize("bad", [
    {"SSH_CLIENT": "x"}, {"SSH_CLIENT": "x", "SHLVL": "0"}, {"BASH_ENV": ".bashrc", "SHLVL": "3"},
    {"BASH_FUNC_python%%": "() { :; }"}, "socket"])
def test_the_submitting_shell_cannot_change_the_programs(wrong_shell, monkeypatch, bad):
    """Fails with commit 319a8c6, whose main runs took Python and R from the conda base."""
    import hc04_a01 as pilot
    settings = {"outdir": str(wrong_shell / "out"), "snaphic": str(wrong_shell / "right"), "cworld": "/none"}
    expected = [program(wrong_shell / "right/bin/python"), program(wrong_shell / "out/bin/Rscript")]
    for name, value in (bad.items() if bad != "socket" else ()):
        monkeypatch.setenv(name, str(wrong_shell / value) if name == "BASH_ENV" else value)
    with socket.create_server(("127.0.0.1", 0)) as server, socket.create_connection(server.getsockname()) as stdin:
        found = subprocess.run(["/bin/bash", "-c", "command -v python Rscript"], capture_output=True, text=True,
                               stdin=stdin if bad == "socket" else subprocess.DEVNULL,
                               env=pilot.environment(settings, "final")).stdout.split()
    assert found == expected


def test_a_wrong_shell_stops_before_the_first_step(wrong_shell, monkeypatch, capsys):
    import hc04_a01 as pilot
    settings, out = pilot.load_plan()[0], wrong_shell / "out"
    settings = {**settings, "outdir": str(out)}
    rscript = out / "bin/Rscript"
    (out / "tmp").mkdir(parents=True)
    program(rscript, f'#!/bin/sh\nexec {settings["meltron"]}/bin/Rscript "$@"\n')
    pilot.check_shell(settings, "final")
    assert f"{settings['snaphic']}/bin/python" in capsys.readouterr().out
    pilot.check_shell(settings, "is")
    right = pilot.environment
    monkeypatch.setattr(pilot, "environment", lambda *args: {**right(*args), "BASH_ENV": str(wrong_shell / ".bashrc")})
    for call in (lambda: pilot.check_shell(settings, "final"), lambda: pilot.snakemake(settings, "final", "final", [])):
        with pytest.raises(RuntimeError, match="wrong/python"):
            call()
    monkeypatch.setattr(pilot, "environment", right)
    program(rscript, "#!/bin/sh\necho 'there is no package called dplyr' >&2\nexit 1\n")
    with pytest.raises(RuntimeError, match="no package called dplyr"):
        pilot.check_shell(settings, "final")


def test_draws_of_another_commit_need_the_same_code_and_inputs(tmp_path, monkeypatch):
    """A copy of this code stands for the finished size control; every change that touches a draw is refused."""
    import hc04_a01 as pilot
    import hc04_a01_rerun as rerun
    pairs = [dict(pair_id=name, unit=name) for name in "abc"]
    everyone = [*pairs, *(dict(pair_id=f"x{i}", unit=f"x{i}") for i in range(10))]
    folder, values = tmp_path / "control", {"a": 0.02, "b": 0.10, "c": 0.30}
    (tmp_path / "input").write_text("data")
    config = yaml.safe_load(rerun.RUNS.read_text())
    config["runs"]["size_control"].update(outdir=str(folder), commit="abc")
    (tmp_path / "runs.yaml").write_text(yaml.safe_dump(config))
    for name in [*rerun.DRAW_FILES, *rerun.DRAW_DEFINITIONS, "config/hc04_a01_clean_pool.yaml"]:
        (folder / "code" / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(REPO / name, folder / "code" / name)
    monkeypatch.setattr(rerun, "RUNS", tmp_path / "runs.yaml")
    monkeypatch.setattr(rerun, "size_control_files", lambda *args: [tmp_path / "input"])
    (folder / pilot.PROVENANCE).write_text('{"commit": "abc"}')
    inputs = rerun.input_table({str(tmp_path / "input"): True})
    pilot.write_table(inputs, folder / "inputs.tsv")
    pilot.write_table(inputs.drop(columns="read").assign(sha256=rerun.sha256(tmp_path / "input")),
                      folder / "summary/input_checksums.tsv")
    units = {p["unit"] for p in everyone}
    draw = shares(values, draw=1)
    draw["removed"] = [",".join(rerun.dropped(units, unit, 10, 1)) for unit in draw["pair_id"]]
    pilot.write_table(draw, rerun.draw_file(folder, 1))

    def accept():
        return rerun.accept_draws(shares(values), pairs, everyone, tmp_path)
    draws, record = accept()
    assert list(draws) == [1] and record["draws_commit"] == "abc" and list(record["sha256"]) == ["1"]
    program_copy = folder / "code/scripts/hc04_a01_rerun.py"
    for path, old, new, message in (
            (program_copy, "def check_rules(", "# a comment\ndef check_rules(", None),
            (program_copy, "permutation(sorted(units))", "permutation(list(units))", "dropped"),
            (program_copy, "THRESHOLDS = (0.05", "THRESHOLDS = (0.04", "THRESHOLDS"),
            (folder / "code/scripts/knn_background.py", "n // 50", "n // 40", "knn_background.py"),
            (folder / "code/config/hc04_a01_clean_pool.yaml", "[w25, w50]", "[w25]", "size_control_scales"),
            (folder / "summary/input_checksums.tsv", rerun.sha256(tmp_path / "input"), "0", "source files"),
            (folder / pilot.PROVENANCE, "abc", "def", "registered commit"),
            (rerun.draw_file(folder, 1), ",".join(rerun.dropped(units, "a", 10, 1)), "x1", "other accessions")):
        text = path.read_text()
        assert old in text
        path.write_text(text.replace(old, new))
        if message is None:
            accept()
        else:
            with pytest.raises(RuntimeError, match=message):
                accept()
        path.write_text(text)
    accept()


def shares(values, k=1999, **keys):
    """Shares of three finite counts per 200 windows, as read_run and the draws give them."""
    rows = [dict(scale=scale, pair_id=pair, metric="MSE", threshold=limit, count=round(value * 200), n_finite=200,
                 share=value, n_background=50 * k, n_background_pairs=2, k=k, attainable=limit, **keys)
            for scale in ("w25", "w50") for limit in (0.05, 0.001) for pair, value in values.items()]
    return pd.DataFrame(rows).assign(**{"share/attainable": lambda t: t["share"] / t["attainable"]})


def coverage(values):
    return pd.DataFrame(dict(pair_id=list(values), covered_bp=0, chrom_bp=1, coverage=list(values.values())))


def test_the_table_holds_the_registered_read_outs():
    import hc04_a01_rerun as rerun
    before, after = {"a": 0.02, "b": 0.10, "c": 0.30}, {"a": 0.04, "b": 0.05, "c": 0.06}
    fewer = {"a": 0.05, "b": 0.07}
    runs = {"before": (shares(before, 2999), coverage(before)), "drop10": (shares(after), coverage(after)),
            "drop10_h1410": (shares(fewer), coverage(fewer))}
    sets = {"3": (["a", "b", "c"], ["before", "drop10"]), "2": (["a", "b"], ["before", "drop10", "drop10_h1410"])}
    # The order of the pairs in a table does not matter, also not for exact ties of the SD.
    draws = {1: shares(before), 2: shares(dict(reversed(after.items()))), 3: shares({**after, "b": 0.045})}
    table = rerun.comparison(runs, sets, draws, 19)
    # Per set, 2 scales: k; per threshold 4 statistics of the share, 3 of the ratio, 1 attainable share. Then the
    # coverage, 3 statistics and every pair.
    assert len(table) == 2 * 2 * (1 + 2 * 8) + (3 + 3) + (3 + 2) and list(table["pairs"].unique()) == ["3", "2"]
    assert not table.duplicated(["pairs", "readout", "scale", "metric", "statistic"]).any()

    def part(pairs, readout):
        chosen = table[(table["pairs"] == pairs) & (table["readout"] == readout) & table["scale"].isin(["w25", "all"])]
        return chosen.set_index("statistic")
    first = part("3", "share p<=0.05")
    assert first["before"].to_dict() == pytest.approx(
        {"median": 0.10, "sd": np.std([0.02, 0.10, 0.30], ddof=1), "max": 0.30, "pairs>=0.10": 2})
    assert first["drop10"].to_dict() == pytest.approx({"median": 0.05, "sd": 0.01, "max": 0.06, "pairs>=0.10": 0})
    columns = ["draws_min", "draws_median", "draws_max", "draws_below", "draws_equal", "drop10_rank"]
    assert first.loc["median", columns].tolist() == pytest.approx([0.045, 0.05, 0.10, 1, 1, 2])
    assert first["draws_equal"].tolist()[:3] == [1, 1, 2] and first["draws"].eq("3/19").all()
    assert part("3", "share/attainable p<=0.05").loc["max", ["before", "drop10"]].tolist() == pytest.approx([6, 1.2])
    assert part("3", "k").loc["median", ["before", "drop10"]].tolist() == [2999, 1999]
    # The draws match the pool of drop10 only, so they do not stand next to drop10_h1410.
    assert table.loc[table["pairs"] == "2", "draws"].isna().all()
    assert part("2", "coverage").loc["median", ["before", "drop10", "drop10_h1410"]].tolist() == pytest.approx(
        [0.06, 0.045, 0.06])
    assert "draws" not in rerun.comparison(runs, sets, {}, 19).columns


def test_finished_draws_stay_usable_after_a_kill(tmp_path, monkeypatch):
    """The job dies in its third draw: the first two are on disk as a whole, and nothing of the third."""
    import hc04_a01_rerun as rerun
    pairs = [dict(pair_id=name, unit=name) for name in "abc"]
    everyone = [*pairs, *(dict(pair_id=f"x{i}", unit=f"x{i}") for i in range(10))]
    values = {"a": 0.02, "b": 0.10, "c": 0.30}

    def task(source, scale, pair, seed, removed, stop):
        assert len(removed) == 10 and pair["unit"] not in removed
        if seed == 3 and pair["unit"] == "c":
            raise KeyboardInterrupt
        table = shares(values, draw=seed, removed=",".join(removed))
        return table[(table["scale"] == scale) & (table["pair_id"] == pair["pair_id"])].to_dict("records")
    monkeypatch.setattr(rerun, "control_task", task)
    monkeypatch.setattr(rerun, "guarded", lambda *args: rerun.contextlib.nullcontext())
    with pytest.raises(KeyboardInterrupt):
        rerun.size_control({"outdir": str(tmp_path)}, pairs, everyone, tmp_path, 1, 100)
    assert sorted(p.name for p in (tmp_path / "summary/draws").iterdir()) == ["seed_01.tsv", "seed_02.tsv"]
    before = shares(values)
    draws = rerun.read_draws(tmp_path, range(1, 20), before, 2)
    assert list(draws) == [1, 2] and draws[1]["removed"].str.split(",").str.len().eq(10).all()
    assert draws[1]["share"].tolist() == pytest.approx([0.02, 0.02, 0.10, 0.10, 0.30, 0.30] * 2)
    for wrong, n in ((before, 21), (before.assign(n_finite=199), 2), (before.iloc[:-1], 2)):
        with pytest.raises(RuntimeError, match="draw with other pairs"):
            rerun.read_draws(tmp_path, range(1, 20), wrong, n)
    assert rerun.read_draws(tmp_path / "none", range(1, 20), before, 2) == {}


def test_dry_run_stays_within_ten_core_hours_and_writes_nothing():
    import hc04_a01_rerun as rerun
    runs = yaml.safe_load(rerun.RUNS.read_text())["runs"]
    existed = {name: Path(run["outdir"]).exists() for name, run in runs.items()}
    done = subprocess.run(["bash", str(SUBMIT), "--dry-run"], check=True, capture_output=True, text=True,
                          env={**os.environ, "PATH": "/usr/bin:/bin"})
    *lines, last = done.stdout.splitlines()
    jobs = {job[job.index("-n") + 1]: job for job in map(shlex.split, lines)}
    assert list(jobs) == [f"hc04a01_{n}" for n in
                          ("clean_pool_test", "drop10", "drop10_h1410", "compare")]
    hours = {name: int(job[job.index("-R") + 1].removeprefix("cpu=")) * int(job[job.index("-T") + 1]) / 3600
             for name, job in jobs.items()}
    assert hours["hc04a01_clean_pool_test"] <= 0.67
    total = sum(hours.values()) + (4 * (189 + 184) + 8 * (234 + 221 + 507)) / 3600       # with the finished jobs
    assert total <= 10 and f"{total:.2f} allocated" in last
    assert jobs["hc04a01_compare"][jobs["hc04a01_compare"].index("-D") + 1] == \
        "10000002=SUCCEEDED&&10000003=SUCCEEDED"
    folders = ("positive_control", "drop10", "drop10_h1410", "compare")
    for folder, job in zip(folders, jobs.values()):
        assert job[job.index("-o") + 1].startswith(runs[folder]["outdir"] + "/logs/dsub/")
        assert f"{runs[folder]['outdir']}/code/" in job[-1]
    assert existed == {name: Path(run["outdir"]).exists() for name, run in runs.items()}
    for arguments in ([], ["--submit", "--test"], ["--sumbit"]):
        assert subprocess.run(["bash", str(SUBMIT), *arguments], capture_output=True).returncode == 2
