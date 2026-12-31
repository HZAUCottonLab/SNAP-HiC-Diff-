"""Gate U2: wiring of both arms, the dry run, and the isolation of the auxiliary arm. No cooler, and a fake dsub and git."""
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "scripts"), str(Path(__file__).parent)]
from benchmark import metrics_evaluator as me, v31_human as v31, v31_u2_mouse as u2  # noqa: E402
from benchmark.contract import load_contract  # noqa: E402
from test_v31_human import qc_report  # noqa: E402

RULES = load_contract()["v3_1_validation"]["gate_U2"]
TARGETS = {"primary_deep": 13_537_913, "aux_lowdepth": 4_239_281}
ARCHIVE = u2.PROJECT / "outputs/confirm_v1_1_6"
SIZES = {"chr2": 60_000_000}


def text(command):
    return [str(part) for part in command]


def value(command, option):
    return text(command)[text(command).index(option) + 1]


# ── design ───────────────────────────────────────────────────────────────────

def test_the_arms_are_those_of_the_contract():
    assert {name: plan.target for name, plan in u2.ARMS.items()} == TARGETS
    assert [name for name, plan in u2.ARMS.items() if plan.gates] == ["primary_deep"]
    for name, plan in u2.ARMS.items():
        own = RULES["arms"][name]
        assert own["target_cis"] == plan.target and own["queries"] == {k: list(v) for k, v in plan.queries.items()}
    assert u2.SHALLOW not in u2.ARMS["primary_deep"].samples and u2.SHALLOW in u2.ARMS["aux_lowdepth"].samples
    assert [len(plan.samples) for plan in u2.ARMS.values()] == [9, 9]
    assert u2.DEFAULT_ROOT.parts[-2:] == ("outputs", "v3_1_u2_mouse_v1_2_1")
    assert (u2.WAIVER, u2.TARGET_PROTOCOL) == (RULES["cross_protocol_waiver"]["id"], RULES["cross_protocol_waiver"]["to"])
    assert u2.PEAKS == {name: own["file"] for name, own in RULES["peaks"].items()}


def test_the_chess_reference_is_the_pair_of_the_contract(tmp_path):
    assert RULES["chess_reference_pair"] == "G1E-ER4_midG1_bio1_bio2"
    assert u2.CHESS_PAIR == u2.TUNING[RULES["chess_reference_pair"]] == ("G1E-ER4_midG1_bio1", "G1E-ER4_midG1_bio2")
    for name in u2.ARMS:
        assert u2.chess_reference(u2.Arm(name, tmp_path)).name == "CHESS.reference.G1E-ER4_midG1_bio1_vs_G1E-ER4_midG1_bio2.null.tsv"


def test_the_cells_of_the_gate_job_fit_its_cores():
    arm = u2.Arm("primary_deep", "/none")
    side_by_side = [u2.cell_command(arm, split, group, "abc") for split in arm.queries for group in ("main", "v2")]
    assert sum(int(value(command, "--cpus")) for command in side_by_side) <= u2.GATE_CPUS
    assert f"\nGATE_CPUS={u2.GATE_CPUS} " in (REPO / "scripts/benchmark/v31_u2_mouse.sh").read_text()


@pytest.mark.parametrize("kept", ["v3_1_human", "confirm_v1_1_6"])
def test_folders_that_are_only_read_are_refused(tmp_path, kept):
    with pytest.raises(ValueError, match="only read"):
        u2.Arm("primary_deep", tmp_path / kept / "new")


@pytest.mark.parametrize("name", TARGETS)
def test_every_command_of_an_arm_has_its_depth_and_stays_in_its_folder(tmp_path, monkeypatch, name):
    import call_is_change_loci as call
    import ebmg_v31_caller
    from benchmark import run_pilot
    arm, target = u2.Arm(name, tmp_path), str(TARGETS[name])
    other = str(tmp_path / next(n for n in TARGETS if n != name))
    fit, thin = u2.fit_command(arm), u2.thin_command(arm, arm.plan.samples[0])
    assert value(fit, "--cross-protocol-waiver") == u2.WAIVER and value(fit, "--target-protocol") == "Dilution Hi-C"
    assert value(fit, "--pair-qc").endswith("pair_qc.tuning.json")
    commands = [fit, thin]
    with pytest.raises(FileNotFoundError):              # every option is known; only the tables are missing
        ebmg_v31_caller.main(text(fit)[2:])
    for split, (a, b) in arm.queries.items():
        command = u2.call_command(arm, split)
        monkeypatch.setattr(sys, "argv", text(command)[1:])
        args = call.parse_args()
        assert args.caller_mode == "v3_1_1d" and list(args.samples) == [a, b] and str(args.target_cis) == target
        commands.append(command)
        for group in ("main", "v2"):
            command = u2.cell_command(arm, split, group, "abc")
            args = run_pilot.parse_args(text(command)[2:])
            assert str(args.target_depth) == target and args.cool_a == arm.raw(a) and args.cool_b == arm.raw(b)
            commands.append(command)
    assert all(value(c, "--target-depth" if "--target-depth" in text(c) else "--target-cis") == target for c in commands)
    assert not any(other in part for command in commands for part in text(command))


def test_options_of_thinning_and_depth_matching_exist(tmp_path):
    arm = u2.Arm("primary_deep", tmp_path)
    for command, words in ((u2.thin_command(arm, arm.plan.samples[0]), ["thin"]),
                           (u2.matched_command(u2.holdout_pair(arm), tmp_path, 5, arm), [])):
        shown = subprocess.run([*text(command)[:2], *words, "--help"], capture_output=True, text=True)
        assert shown.returncode == 0, shown.stderr
        assert {part for part in text(command) if part.startswith("--")} <= set(re.findall(r"--[a-z][a-z-]*", shown.stdout))


def test_the_held_out_pair_is_the_other_replicate(tmp_path):
    pairs = {name: u2.holdout_pair(u2.Arm(name, tmp_path)) for name in TARGETS}
    assert pairs == {"primary_deep": u2.REPLICATES["call_rep2"], "aux_lowdepth": u2.REPLICATES["call_rep1"]}
    assert u2.HOLDOUT_TARGET == TARGETS["aux_lowdepth"]


# ── dry run ──────────────────────────────────────────────────────────────────

@pytest.fixture
def data(tmp_path):
    """Empty matrices with a true-looking summary, peaks with their checksums, and the annotation files."""
    folder, mm10 = tmp_path / "data", tmp_path / "mm10"
    folder.mkdir()
    mm10.mkdir()
    rows = []
    for sample in u2.LIBRARIES:
        path = Path(u2.raw(sample, data=folder).split("::")[0])
        path.touch()
        depth = {"G1E-ER4_midG1_bio1": 13_537_913, u2.SHALLOW: 4_239_281}.get(sample, 20_000_000)
        rows += [(path.name, r, c, depth if c == "chr2" else 1000, True) for r in u2.RESOLUTIONS for c in ("chr1", "chr2")]
    pd.DataFrame(rows, columns=["mcool", "resolution_bp", "chrom", "cis_contacts", "cis_only_ice_converged"]
                 ).to_csv(folder / "PREPROCESS_SUMMARY.tsv", sep="\t", index=False)
    for name in u2.PEAKS.values():
        (folder / name).write_text(f"chr2\t1\t2\t{name}\n")
    pd.DataFrame([(name, hashlib.sha256((folder / name).read_bytes()).hexdigest()) for name in u2.PEAKS.values()],
                 columns=["file", "sha256"]).to_csv(folder / "BED_SUMMARY.tsv", sep="\t", index=False)
    for name in u2.MM10:
        (mm10 / name).touch()
    return folder, mm10


def dry_run(root, *folders):
    u2.main(["--dry-run", "--root", str(root), *(("--data", str(folders[0]), "--annotation", str(folders[1])) if folders else ())])


def test_the_dry_run_prints_both_arms_and_writes_nothing(tmp_path, data, capsys):
    dry_run(tmp_path / "new", *data)
    shown = capsys.readouterr().out
    assert "primary_deep: chr2, 13537913 cis contacts, decides gate U2" in shown
    assert "aux_lowdepth: chr2, 4239281 cis contacts, auxiliary" in shown and "dry run passed" in shown
    for step in ("qc_tuning", "qc_null", "fit_null", "call_call_rep1", "call_call_rep2", "cell_null_lowdepth_v2"):
        assert f"  {step}\t" in shown
    assert not (tmp_path / "new").exists()


def test_the_dry_run_stops_on_a_missing_file_a_changed_peak_list_or_another_depth(tmp_path, data):
    folder, _ = data
    peaks, summary = folder / u2.PEAKS["CTCF"], folder / "PREPROCESS_SUMMARY.tsv"
    kept, table = peaks.read_text(), summary.read_text()
    peaks.write_text("chr2\t5\t6\n")
    with pytest.raises(ValueError, match="BED_SUMMARY"):
        dry_run(tmp_path / "new", *data)
    peaks.write_text(kept)
    summary.write_text(table.replace("13537913", "13537912"))
    with pytest.raises(ValueError, match="13537912 cis contacts, not 13537913"):
        dry_run(tmp_path / "new", *data)
    summary.write_text(table.replace("4239281\tTrue", "4239281\tFalse"))
    with pytest.raises(ValueError, match="ICE did not converge"):
        dry_run(tmp_path / "new", *data)
    summary.write_text(table)
    (folder / u2.raw(u2.SHALLOW).split("::")[0].rsplit("/", 1)[1]).rename(folder / "moved")
    with pytest.raises(SystemExit, match="1 inputs are missing"):
        dry_run(tmp_path / "new", *data)


@pytest.mark.skipif(not u2.DATA.is_dir(), reason="the mouse data are not on this machine")
def test_the_dry_run_passes_on_the_real_metadata(tmp_path, capsys):
    dry_run(tmp_path / "new")
    assert "dry run passed" in capsys.readouterr().out and not (tmp_path / "new").exists()


# ── steps ────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("step", ["thin", "prepare", "caller", "cells", "evaluate"])
def test_steps_refuse_the_login_node_and_code_without_a_commit(tmp_path, monkeypatch, step):
    import code_provenance
    arguments = [step, "primary_deep", *(["mESC_CTCF_UT_bio1"] if step == "thin" else []), "--root", str(tmp_path / "new")]
    monkeypatch.setattr(u2.os, "uname", lambda: SimpleNamespace(nodename="cli-ARM-01"))
    with pytest.raises(SystemExit, match="compute nodes only"):
        u2.main(arguments)
    monkeypatch.setattr(u2.os, "uname", lambda: SimpleNamespace(nodename="node1"))
    monkeypatch.setattr(code_provenance, "git_state", lambda: {"commit": None, "uncommitted_changes": None})
    with pytest.raises(SystemExit, match="no clean commit"):
        u2.main(arguments)
    assert not (tmp_path / "new").exists()


@pytest.mark.parametrize("which", ["tuning", "null"])
def test_a_pair_that_fails_qc_stops_before_fit_and_calls(tmp_path, monkeypatch, which):
    arm, ran = u2.Arm("primary_deep", tmp_path), []

    def fake(commands, folder, tolerate=False):
        ran.extend(commands)
        for own in ("tuning", "null"):
            qc_report(arm.out, own, *(("fail", 0.7) if own == which else ()))
        return []
    monkeypatch.setattr(v31, "run_all", fake)
    with pytest.raises(ValueError, match=r"ERROR\[PAIR_QC\] P: fail"):
        u2.caller(arm)
    assert sorted(ran) == ["qc_null", "qc_tuning"]


@pytest.mark.parametrize("name", TARGETS)
@pytest.mark.parametrize("failed, error, message", [
    (["holdout"], SystemExit, "held-out matrices failed, see .*holdout.log"),
    (["holdout", "chess_matched"], SystemExit, "held-out matrices failed"),
    ([], ValueError, r"ERROR\[MATCHED_DEPTH\].*holdout.*lacks depth.json")])       # ended well, but wrote nothing
def test_failed_held_out_matrices_stop_the_arm_before_any_cell(tmp_path, monkeypatch, name, failed, error, message):
    arm, ran = u2.Arm(name, tmp_path), []

    def fake(commands, folder, tolerate=False):
        ran.append(sorted(commands))
        return failed
    monkeypatch.setattr(v31, "clean_commit", lambda: "c" * 40)
    monkeypatch.setattr(v31, "run_all", fake)
    with pytest.raises(error, match=message):
        u2.cells(arm)
    assert ran == [["chess_matched", "holdout"]]
    with pytest.raises(ValueError, match=r"ERROR\[MATCHED_DEPTH\].*holdout"):
        u2.evaluate(arm, 1)
    assert not (arm.out / "evaluation").exists()


def test_boundary_scores_rank_as_the_evaluator_does():
    rng = np.random.default_rng(5)
    own = lambda n: pd.DataFrame({"chrom": "chr2", "point_bp": rng.integers(0, 3_000_000, n) // 20000 * 20000 + 10000})
    base, calls = own(80).drop_duplicates(ignore_index=True), own(60).assign(score=rng.normal(size=60))
    beds = [own(40).assign(start=lambda t: t["point_bp"], end=lambda t: t["point_bp"] + 200) for _ in range(2)]
    truth = me.near_peaks(base, beds[0], 40000) & me.near_peaks(base, beds[1], 40000)
    assert 0 < truth.sum() < len(base)
    found = me.average_precision(truth, u2.boundary_scores(base, calls, 40000))
    assert found == me.cobound_auprc(base, calls, *beds, tolerance=40000)["auprc"]


def test_paired_differences_of_equal_and_unequal_scores():
    truth, blocks = np.arange(60) % 3 == 0, [f"chr2:{k // 6}" for k in range(60)]
    good, bad = np.linspace(0, .5, 60) + truth, np.linspace(0, .5, 60) - truth
    assert u2.auprc_difference(truth, good, good, blocks) == {"value": 0, "ci_low": 0, "ci_high": 0}
    assert u2.auprc_difference(truth, good, bad, blocks)["ci_low"] > 0
    calls = pd.DataFrame({"chrom": "chr2", "point_bp": np.arange(12) * 5_000_000 + 10000})
    assert u2.count_difference(calls, calls, SIZES) == {"value": 0, "ci_low": 0, "ci_high": 0}
    assert u2.count_difference(calls, calls.head(0), SIZES) == {"value": 12, "ci_low": 12, "ci_high": 12}


# ── isolation of the auxiliary arm ───────────────────────────────────────────

def guard(root, name, code):
    u2.main(["guard", "aux_lowdepth", name, "--root", str(root), "--", sys.executable, "-c", code])


def status(root):
    u2.main(["status", "aux_lowdepth", "--root", str(root)])
    return json.loads((root / "aux_lowdepth/gate_U2/aux_status.json").read_text())


@pytest.mark.parametrize("message, expected", [
    ("ERROR[PAIR_QC] G1E-ER4_midG1_bio1_bio2: fail (decay_log2 = 0.7 exceeds 0.65)", "qc_blocked"),
    ("ERROR[ICE_NOT_CONVERGED] chr2", "qc_blocked"), ("RuntimeError: ICE did not converge on chr2", "qc_blocked"),
    ("KeyError: 'x'", "failed")])
def test_a_failure_of_the_auxiliary_arm_is_recorded_and_stays_there(tmp_path, message, expected):
    verdict = tmp_path / "primary_deep/gate_U2/verdict.tsv"
    verdict.parent.mkdir(parents=True)
    verdict.write_text("primary\n")
    before = verdict.stat().st_mtime_ns
    guard(tmp_path, "thin", "pass")
    guard(tmp_path, "caller", f"raise SystemExit({message!r})")          # returns: the job ends with success
    guard(tmp_path, "cells", f"open({str(tmp_path / 'ran')!r}, 'w')")
    record = status(tmp_path)
    assert record["status"] == expected and record["target_cis"] == TARGETS["aux_lowdepth"]
    assert [own["step"] for own in record["failures"]] == ["caller"] and message in record["failures"][0]["errors"]
    outcome = {p.stem: json.loads(p.read_text())["outcome"] for p in (tmp_path / "aux_lowdepth/steps").glob("*.json")}
    assert outcome == {"thin": "done", "caller": "failed", "cells": "skipped"} and not (tmp_path / "ran").exists()
    assert [str(p.relative_to(tmp_path)) for p in (tmp_path / "primary_deep").rglob("*") if p.is_file()] == [
        "primary_deep/gate_U2/verdict.tsv"]
    assert verdict.read_text() == "primary\n" and verdict.stat().st_mtime_ns == before


def test_the_error_is_also_found_in_a_log_that_the_step_names(tmp_path):
    (tmp_path / "fit_null.log").write_text("ValueError: ERROR[TUNING_OUTLIER] max/median 1.6\n")
    guard(tmp_path, "caller", f"raise SystemExit('failed, see {tmp_path}/fit_null.log')")
    assert status(tmp_path)["status"] == "qc_blocked"


def test_the_auxiliary_arm_is_completed_only_with_a_verdict(tmp_path):
    guard(tmp_path, "evaluate", "pass")
    record = status(tmp_path)
    assert record["status"] == "failed" and "stopped from outside" in record["note"]
    qc_report(tmp_path / "aux_lowdepth/gate_U2", "tuning")
    (tmp_path / "aux_lowdepth/gate_U2/verdict.tsv").write_text("x\n")
    record = status(tmp_path)
    assert record["status"] == "completed" and record["pair_qc"]["tuning"]["pairs"]["P"]["status"] == "pass"


@pytest.mark.parametrize("arguments", [["guard", "primary_deep", "caller", "--", "false"], ["status", "primary_deep"]])
def test_the_primary_arm_cannot_be_guarded(tmp_path, arguments):
    cut = arguments.index("--") if "--" in arguments else len(arguments)
    with pytest.raises(ValueError, match="decides the gate"):
        u2.main([*arguments[:cut], "--root", str(tmp_path), *arguments[cut:]])


# ── shell driver ─────────────────────────────────────────────────────────────

@pytest.fixture
def shell(tmp_path):
    """The shell driver in a frozen folder, with a fake dsub that numbers its jobs and the host name of a login node."""
    root, tools, sent = tmp_path / "new", tmp_path / "bin", tmp_path / "sent.tsv"
    for folder in (root / "code/scripts/benchmark", root / "primary_deep/driver", root / "logs", tools):
        folder.mkdir(parents=True)
    (root / "code_provenance.json").write_text("{}")
    script = shutil.copy(REPO / "scripts/benchmark/v31_u2_mouse.sh", root / "code/scripts/benchmark")
    for name, body in (("dsub", f'(IFS="\t"; echo "$*") >> {sent}; echo "Submit job <$((1000 + $(wc -l < {sent})))> successfully."'),
                       ("hostname", "echo cli-test")):
        (tools / name).write_text(f"#!/bin/bash\n{body}\n")
        (tools / name).chmod(0o755)
    env = {**os.environ, "PATH": f"{tools}:{os.environ['PATH']}"}
    return root, sent, lambda *step: subprocess.run(["bash", str(script), *step], env=env, capture_output=True, text=True)


def test_the_two_chains_share_no_dependency_and_only_the_auxiliary_one_is_guarded(shell):
    root, sent, run = shell
    result = run("chain")
    assert result.returncode == 0, result.stderr
    ids = pd.read_csv(root / "chain.tsv", sep="\t", header=None, names=["name", "id"], dtype=str)
    jobs = [line.split("\t") for line in sent.read_text().splitlines()]
    assert len(jobs) == len(ids) == 25 + 26 and ids["name"].is_unique
    names = dict(zip(ids["id"], ids["name"]))
    asked = {name: job[job.index("-R") + 1] for job, name in zip(jobs, ids["name"])}
    assert asked["P_gate"] == asked["A_gate"] == "cpu=48,mem=240000MB"
    for wanted in asked.values():
        cpu, memory = map(int, re.fullmatch(r"cpu=(\d+),mem=(\d+)MB", wanted).groups())
        assert memory == 5000 * cpu
    for job, name in zip(jobs, ids["name"]):
        wanted = re.findall(r"(\d+)=(\w+)", job[job.index("-D") + 1]) if "-D" in job else []
        command = job[job.index("bash") + 1:]
        assert bool(wanted) == (not name.endswith("_rundir")), name
        assert {state for _, state in wanted} <= {"SUCCEEDED" if name[0] == "P" else "ENDED"}
        assert {names[number][0] for number, _ in wanted} <= {name[0]}
        assert ("guard" in command) == (name[0] == "A" and name not in ("A_gate", "A_status"))
        assert not any(("aux_lowdepth" if name[0] == "P" else "primary_deep") in part for part in command)
    assert ids["name"].iloc[-1] == "A_status" and jobs[-1][-1] == "status" and jobs[-2][-1] == "aux-gate"
    for prefix, plan in zip("PA", u2.ARMS.values()):
        for step in ("thin", "is"):
            found = ids["name"][ids["name"].str.match(f"{prefix}_{step}_(G1E|mESC)")].str.replace(f"{prefix}_{step}_", "", regex=False)
            assert sorted(found) == sorted(plan.samples)
    assert run("chain").returncode == 2 and len(sent.read_text().splitlines()) == len(jobs)


def test_the_dry_run_goes_to_a_compute_node(shell):
    root, sent, run = shell
    assert run("dry-submit").returncode == 0
    job, = [line.split("\t") for line in sent.read_text().splitlines()]
    assert job[job.index("-R") + 1] == "cpu=4,mem=20000MB" and job[-1] == "dry-run" and not (root / "chain.tsv").exists()


@pytest.mark.parametrize("step", [("dry-run",), ("manifest", "primary_deep"), ("gate", "primary_deep"), ("aux-gate",), ("guard", "x", "true")])
def test_the_jobs_refuse_the_login_node(shell, step):
    result = shell[2](*step)
    assert result.returncode == 2 and "compute nodes only" in result.stderr


@pytest.mark.skipif(not (ARCHIVE / "driver/env.sh").is_file(), reason="the archived drivers are not on this machine")
def test_freeze_adapts_the_archived_drivers_for_both_arms(tmp_path):
    root, repo, tools, commit = tmp_path / "frozen", tmp_path / "repo", tmp_path / "bin", "b" * 40
    for folder in (repo / "scripts/benchmark", tools):
        folder.mkdir(parents=True)
    script = shutil.copy(REPO / "scripts/benchmark/v31_u2_mouse.sh", repo / "scripts/benchmark")
    (tools / "git").write_text(f'#!/bin/bash\ncase "$3" in archive) tar -C {REPO} -c scripts config docs ;; '
                               f'rev-parse) echo {commit} ;; status) ;; *) exit 9 ;; esac\n')       # compute nodes have no git
    (tools / "git").chmod(0o755)
    env = {**os.environ, "PATH": f"{tools}:{os.environ['PATH']}", "ROOT": str(root), "ARCHIVE": str(ARCHIVE),
           "PYTHONDONTWRITEBYTECODE": "1"}
    freeze = lambda: subprocess.run(["bash", str(script), "freeze"], env=env, capture_output=True, text=True)
    result = freeze()
    assert result.returncode == 0, result.stderr
    assert json.loads((root / "code_provenance.json").read_text()) == {"commit": commit, "uncommitted_changes": False}
    for name, plan in u2.ARMS.items():
        arm = u2.Arm(name, root)
        result = subprocess.run([sys.executable, "human_rundir.py", "main"], cwd=arm.root / "driver", env=env, capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
        run = arm.root / "gate_b_human/run/main"
        assert yaml.safe_load((run / "config/config.yaml").read_text())["depth_matching"]["target_cis_contacts"] == plan.target
        assert yaml.safe_load((run / "config/chroms.yaml").read_text()) == {"chroms": ["chr2"]}
        manifest = pd.read_csv(run / "data/manifest.tsv", sep="\t")
        assert list(manifest["sample_id"]) == plan.samples and set(manifest["assembly"]) == {"mm10"}
        wanted = [path for pair in u2.TUNING.values() for path in v31.meltron(arm.results, "_vs_".join(pair))]
        for split in plan.queries:
            wanted += [*v31.meltron(arm.results, arm.query_name(split)), arm.loci(split, u2.V2),
                       arm.results / f"multiscale/r4000/{arm.query_name(split)}/candidate_union.tsv"]
        listed = (arm.root / "gate_b_human/run/tune/t_u2.txt").read_text().split()
        assert sorted(listed) == sorted(str(Path(path).relative_to(arm.results.parent)) for path in wanted)
    assert freeze().returncode == 2
