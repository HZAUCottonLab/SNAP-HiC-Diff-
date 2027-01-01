"""Gate U1 is finished from the upstream jobs of contract v1.2.3: a tiny upstream tree, a fake dsub, and on a compute
node the real Snakemake plan on links to the real upstream results."""
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))

from benchmark import v31_human as v31, v31_resume as resume  # noqa: E402

RESUMED = v31.OUTPUTS / "v3_1_human_v1_2_4"          # sealed: the finished resume, with the code that did it
HUMAN, MOUSE = v31.OUTPUTS / "v3_1_human_v1_2_3", v31.OUTPUTS / "v3_1_u2_mouse_v1_2_3"
ARCHIVE = v31.OUTPUTS / "confirm_v1_1_6"
RESUME_COMMIT = "356db0a6366bdd2500ce25bd78a17db278f2f2a3"          # contract v1.2.4
NEW = "d" * 40
OLD_TIME = 1_700_000_000
IS_TABLE = "gate_b_human/run/main/results/IS/K562_bio1/K562_bio1_IS.tsv"


def write(path, text="x\n", age=0):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    os.utime(path, (OLD_TIME + age, OLD_TIME + age))
    return path


def chain(folder, table, names, first):
    write(folder / table, "".join(f"{name}\t{n}\n" for n, name in enumerate(names, first)))
    for n, name in enumerate(names, first):
        if name not in ("U1_meltron", "U1_gate"):
            write(folder / f"logs/{name}_{n}.out", "Job execution succeeded\n")


def provenance(folder, commit):
    write(folder / "code_provenance.json", json.dumps({"commit": commit, "uncommitted_changes": False}))


@pytest.fixture
def case(tmp_path, monkeypatch):
    """(gate, human upstream, mouse upstream): finished upstream folders and a fresh frozen folder."""
    out = tmp_path / "p/outputs"
    root, human, mouse = out / "new", out / "human", out / "mouse"
    for folder in (human, mouse, mouse / "primary_deep"):
        provenance(folder, resume.COMMIT)
    chain(human, "chain.tsv", [*(f"U1_step{n}" for n in range(25)), "U1_meltron", "U1_gate"], 100)
    chain(human, "gate_R.job.tsv", ["R_gate"], 200)
    chain(mouse, "chain.tsv", [*(f"P_step{n}" for n in range(24)), "P_gate"], 300)
    write(human / "driver/env.sh", f"export O={human}\n")
    write(human / "driver/human.py")
    write(human / "driver.sha256", "".join(
        f"{hashlib.sha256((human / name).read_bytes()).hexdigest()}  {name}\n" for name in ("driver/env.sh", "driver/human.py")))
    tier, chroms = v31.decide_tier([{"sample": s, "chrom": c, "converged": True} for s, c in v31.U1_CASES])
    write(human / v31.U1_PREFLIGHT, json.dumps({
        "commit": resume.COMMIT, "tier": tier, "chromosomes": chroms, "excluded": [], "max_iters": v31.U1_MAX_ITERS,
        "target_cis": v31.TARGETS["U1"], "seed": v31.U1_SEED, "cases": [{"sample": s, "chrom": c, "converged": True} for s, c in v31.U1_CASES]}))
    for name in ("gate_R/evaluation/verdict.tsv", "gate_b_human/run/main/data/manifest.tsv", IS_TABLE):
        write(human / name)
    write(human / "gate_b_human/run/main/results/.snakemake/locks/0.input.lock")
    (human / "gate_b_human/run/main/results/empty").mkdir()
    background = write(human / "gate_b_human/background/w25.tsv", "row\n")
    write(human / "gate_b_human/background/summary.tsv", f"scale\tsha256\nw25\t{hashlib.sha256(background.read_bytes()).hexdigest()}\n")
    write(human / "gate_b_human/run/tune/t_final.txt", age=100)
    write(human / "gate_b_human/run/tune/results/partial.tsv", age=200)
    write(mouse / "u2_preflight.json")
    write(mouse / "driver.sha256")
    for name in ("gate_U2/verdict.tsv", "gate_b_human/run/main/results/IS.tsv", "driver/env.sh"):
        write(mouse / "primary_deep" / name)
    for folder, age, rule in ((human, 0, "old\n"), (root, 5000, "new\n")):
        write(folder / "code/scripts/thin_cool.py", age=age)
        write(folder / "code/rules/knn_empirical_pvalue.smk", rule, age)
    provenance(root, NEW)
    write(root / "driver/env.sh", f"export O={root}\n", 5000)
    write(root / "driver/human.py", age=5000)
    write(root / "gate_b_human/run/tune/t_u1.txt", age=5000)
    monkeypatch.setattr(v31, "clean_commit", lambda: NEW)
    return v31.Gate("U1", root, out / "archive"), human, mouse


def snapshot(*folders):
    """Everything that a write, a new hard link or a changed time would alter."""
    return {str(path): (s.st_ino, s.st_nlink, s.st_size, s.st_mtime_ns, s.st_ctime_ns)
            for folder in folders for path in [folder, *folder.rglob("*")] for s in [path.lstat()]}


def test_the_finished_files_are_linked_with_their_times_and_nothing_upstream_changes(case):
    gate, human, mouse = case
    before = snapshot(human, mouse)
    resume.tail(gate, human, mouse)
    assert snapshot(human, mouse) == before
    link = gate.root / IS_TABLE
    assert link.is_symlink() and os.readlink(link) == str(human / IS_TABLE)
    assert link.lstat().st_mtime_ns == link.stat().st_mtime_ns == (human / IS_TABLE).stat().st_mtime_ns
    results = gate.root / "gate_b_human/run/main/results"
    assert results.is_dir() and not results.is_symlink() and (results / "empty").is_dir()
    assert not list(gate.root.rglob("*.lock")) and not (gate.root / "gate_b_human/run/tune/results").exists()
    # unchanged code gets its upstream time, or Snakemake would take every upstream result for outdated
    assert (gate.root / "code/scripts/thin_cool.py").stat().st_mtime == OLD_TIME
    assert (gate.root / "code/rules/knn_empirical_pvalue.smk").stat().st_mtime == OLD_TIME + 5000
    record = resume.read_record(gate.root)
    assert (record["commit"], record["upstream_commit"]) == (NEW, resume.COMMIT)
    assert record["changed_code"] == ["rules/knn_empirical_pvalue.smk"] and record["jobs_with_success"] == {"U1": 25, "R": 1, "U2": 25}
    assert gate.chroms == v31.CHROMS                # the preflight of the upstream commit is accepted through the record
    with pytest.raises(ValueError, match="already has"):
        resume.tail(gate, human, mouse)


def test_a_dry_run_writes_nothing(case, capsys):
    gate, human, mouse = case
    before = snapshot(gate.root, human, mouse)
    resume.tail(gate, human, mouse, dry_run=True)
    assert snapshot(gate.root, human, mouse) == before and "nothing was written" in capsys.readouterr().out


def break_code(gate, human, mouse):
    write(gate.root / "code/scripts/thin_cool.py", "other\n")


def add_code(gate, human, mouse):
    write(gate.root / "code/scripts/new.py")


def break_log(gate, human, mouse):
    write(human / "logs/U1_step1_101.out", "Job execution failed\n")


def lose_job(gate, human, mouse):
    lines = (mouse / "chain.tsv").read_text().splitlines(keepends=True)
    write(mouse / "chain.tsv", "".join(lines[1:]))


def second_r(gate, human, mouse):
    chain(human, "gate_R.job.tsv", ["R_gate", "R_gate2"], 200)


def repeat_id(gate, human, mouse):
    write(human / "chain.tsv", (human / "chain.tsv").read_text().replace("U1_step1\t101", "U1_step1\t100"))
    write(human / "logs/U1_step1_100.out", "Job execution succeeded\n")


def share_id(gate, human, mouse):
    chain(human, "gate_R.job.tsv", ["R_gate"], 100)


def break_u2(gate, human, mouse):
    provenance(mouse, "e" * 40)


def break_driver(gate, human, mouse):
    write(human / "driver/human.py", "other\n")


def late_file(gate, human, mouse):
    write(human / IS_TABLE, age=101)


def finished_u1(gate, human, mouse):
    (human / "gate_U1").mkdir()


def unfinished_r(gate, human, mouse):
    (human / "gate_R/evaluation/verdict.tsv").unlink()


def other_preflight(gate, human, mouse):
    write(human / v31.U1_PREFLIGHT, (human / v31.U1_PREFLIGHT).read_text().replace(resume.COMMIT, "e" * 40))


@pytest.mark.parametrize("change, message", [
    (break_code, "upstream jobs changed: scripts/thin_cool.py"), (add_code, "upstream jobs changed: scripts/new.py"),
    (break_log, "U1_step1 101 .* no record of success"),
    (lose_job, "24 finished jobs instead of 25"), (second_r, "2 finished jobs instead of 1"), (repeat_id, "a job or an id twice"),
    (share_id, "two gates name the same job id"), (break_u2, "not frozen from the clean commit"),
    (break_driver, "changed after its freeze"), (late_file, "newer than the stopped run"), (finished_u1, "already run upstream"),
    (unfinished_r, "gate is not finished"), (other_preflight, "does not fit this run: commit")])
def test_a_doubtful_upstream_folder_is_refused_before_anything_is_written(case, change, message):
    gate, human, mouse = case
    change(gate, human, mouse)
    before = snapshot(gate.root, human, mouse)
    with pytest.raises(ValueError, match=message):
        resume.tail(gate, human, mouse)
    assert snapshot(gate.root, human, mouse) == before


def test_the_output_may_not_lie_in_an_upstream_folder(case):
    gate, human, mouse = case
    for upstream in (gate.root, gate.root.parent, gate.root / "inside"):
        with pytest.raises(ValueError, match="must not contain each other"):
            resume.tail(gate, upstream, mouse)


def test_the_hash_table_covers_all_reused_files_and_shows_no_content(case, capsys):
    gate, human, mouse = case
    write(human / "gate_R/evaluation/verdict.tsv", "SECRET\n")
    resume.tail(gate, human, mouse)
    resume.seal(gate, 2)
    table = gate.root / resume.TABLE
    rows = {row["path"]: row for row in csv.DictReader(table.open(), delimiter="\t")}
    for path in (human / IS_TABLE, human / "gate_R/evaluation/verdict.tsv", mouse / "primary_deep/gate_U2/verdict.tsv", human / v31.U1_PREFLIGHT):
        assert rows[str(path)]["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
        assert int(rows[str(path)]["bytes"]) == path.stat().st_size and int(rows[str(path)]["mtime_ns"]) == path.stat().st_mtime_ns
    assert {row["role"] for row in rows.values()} == {"U1_upstream", "U1_driver", "gate_R", "gate_U2", "U2_upstream", "U2_driver", "record"}
    text = table.read_text()
    resume.verify(gate, 2)
    assert "SECRET" not in capsys.readouterr().out + text
    with pytest.raises(ValueError, match="never written again"):
        resume.seal(gate, 2)
    assert table.read_text() == text and not list(gate.root.glob(".*partial"))


def same_size(gate, human):
    write(human / "gate_R/evaluation/verdict.tsv", "y\n")               # same size and time, one other byte


@pytest.mark.parametrize("change, message", [
    (lambda gate, human: (gate.root / resume.TABLE).unlink(), f"has no {resume.TABLE}"),
    (lambda gate, human: (gate.root / resume.RECORD).unlink(), f"has no {resume.RECORD}"),
    (same_size, "reused file changed"),
    (lambda gate, human: (gate.root / resume.TABLE).open("a").write("\n"), "reused file changed"),
    (lambda gate, human: None, None)], ids=["no_table", "no_record", "same_size", "edited_table", "equal"])
def test_the_second_job_only_compares(case, change, message):
    gate, human, mouse = case
    resume.tail(gate, human, mouse)
    resume.seal(gate, 2)
    change(gate, human)
    before = snapshot(gate.root, human, mouse)
    if message is None:
        resume.verify(gate, 2)
    else:
        with pytest.raises(ValueError, match=message):
            resume.verify(gate, 2)
    assert snapshot(gate.root, human, mouse) == before


def test_a_replaced_link_or_a_wrong_background_is_refused(case):
    gate, human, mouse = case
    resume.tail(gate, human, mouse)
    write(human / "gate_b_human/background/w25.tsv", "raw\n")
    with pytest.raises(ValueError, match="w25.tsv differs from its summary"):
        resume.seal(gate, 2)
    (gate.root / IS_TABLE).unlink()
    write(gate.root / IS_TABLE)
    with pytest.raises(ValueError, match="no longer the link"):
        resume.seal(gate, 2)
    assert not (gate.root / resume.TABLE).exists()


def test_a_changed_preflight_or_commit_voids_the_record(case):
    gate, human, mouse = case
    resume.tail(gate, human, mouse)
    provenance(gate.root, "e" * 40)
    with pytest.raises(ValueError, match="does not fit this folder: commit"):
        gate.chroms
    provenance(gate.root, NEW)
    (gate.root / v31.U1_PREFLIGHT).write_text((gate.root / v31.U1_PREFLIGHT).read_text() + "\n")
    with pytest.raises(ValueError, match="does not fit this folder: preflight_sha256"):
        gate.chroms


def test_only_the_unfinished_jobs_may_be_planned(case):
    gate = case[0]
    plan = lambda jobs: write(gate.root / "gate_b_human/run/tune/dryrun.t_u1.txt", "Building DAG of jobs...\nJob stats:\njob    count\n---  ---\n"
                              + "".join(f"{name}    {n}\n" for name, n in jobs.items()) + f"total    {sum(jobs.values())}\n\n")
    plan(resume.PLAN)
    resume.check_plan(gate)
    for jobs in ({**resume.PLAN, "sliding_window": 1}, {**resume.PLAN, "knn_empirical_pvalue": 24}):
        plan(jobs)
        with pytest.raises(ValueError, match="Snakemake plans"):
            resume.check_plan(gate)
    write(gate.root / "gate_b_human/run/tune/dryrun.t_u1.txt", "Nothing to be done.\n")
    with pytest.raises(ValueError, match="Snakemake plans"):
        resume.check_plan(gate)


def test_the_command_line_asks_for_both_upstream_folders(tmp_path):
    common = ["--root", str(tmp_path / "new"), "--archive", str(tmp_path / "p/outputs/archive")]
    for arguments in (["u1-resume-tail", "U1", *common, "--upstream-root", "x"], ["u1-resume-seal", "R", *common],
                      ["prepare", "U1", *common, "--upstream-root", "x", "--u2-upstream-root", "y"]):
        with pytest.raises(SystemExit) as stopped:
            v31.main(arguments)
        assert stopped.value.code == 2


# ── the two jobs ─────────────────────────────────────────────────────────────

def fake_tools(folder, **tools):
    folder.mkdir()
    for name, text in tools.items():
        (folder / name).write_text(f"#!/bin/bash\n{text}\n")
        (folder / name).chmod(0o755)
    env = {**os.environ, "PATH": f"{folder}:{os.environ['PATH']}", "PYTHONDONTWRITEBYTECODE": "1"}
    env.pop("ROOT", None)
    return env


def fake_dsub(log):
    """Keeps one line per submission and answers with the ids 101, 102, ..."""
    return f'printf "%s\\t" "$@" >> {log}; echo >> {log}; echo "Submit job <$((100 + $(wc -l < {log})))> successfully."'


def check_two_jobs(root, log):
    script = f"{root}/code/scripts/benchmark/v31_human.sh"
    first, second = [line.rstrip("\t").split("\t") for line in log.read_text().splitlines()]
    assert first[-3:] == ["bash", script, "u1-resume-job"] and "cpu=8,mem=40000MB" in first and "-D" not in first
    assert second[-3:] == ["bash", script, "u1-resume-gate"] and "cpu=48,mem=240000MB" in second
    assert second[second.index("-D") + 1] == "101=SUCCEEDED"
    assert (root / "chain.tsv").read_text() == "U1_meltron\t101\nU1_gate\t102\n"


def test_exactly_two_jobs_are_submitted_once(case, tmp_path):
    gate, human, mouse = case
    root, log = gate.root, tmp_path / "dsub.log"
    (root / "code/scripts/benchmark").mkdir()
    script = shutil.copy(REPO / "scripts/benchmark/v31_human.sh", root / "code/scripts/benchmark")
    env = fake_tools(tmp_path / "bin", dsub=fake_dsub(log), hostname="echo cli-test")
    run = lambda *step: subprocess.run(["bash", str(script), *step], env=env, capture_output=True, text=True)
    result = run("u1-resume-submit")
    assert result.returncode == 2 and "run u1-resume-freeze first" in result.stderr
    (root / "code/scripts/benchmark/v31_human.sh").unlink()
    resume.tail(gate, human, mouse)
    shutil.copy(REPO / "scripts/benchmark/v31_human.sh", script)
    python = tmp_path / "env/bin/python"
    python.parent.mkdir(parents=True)
    python.write_text(f'#!/bin/bash\nexec {sys.executable} "$@"\n')
    python.chmod(0o755)
    (root / "driver/env.sh").write_text(f"export SNAPENV={tmp_path}/env\n")
    (root / "driver/human.py").write_text(f"import sys\nsys.path.insert(0, {str(REPO / 'scripts')!r})\nfrom benchmark import v31_human as v31\n"
                                          f"CHROMS = v31.read_preflight({str(root)!r})['chromosomes']\n")
    shown = run("u1-resume-submit", "--dry-run")
    lines = [line for line in shown.stderr.splitlines() if line.startswith("dsub ")]
    assert shown.returncode == 0 and len(lines) == 2 and "ID_OF_U1_meltron=SUCCEEDED" in lines[1], shown.stderr
    assert not log.exists() and not (root / "chain.tsv").exists()
    assert run("u1-resume-submit", "--now").returncode == 2 and not log.exists()
    for step in ("u1-chain", "r-submit"):           # neither the upstream jobs nor gate R again
        refused = run(step)
        assert refused.returncode == 2 and "resumes gate U1 only" in refused.stderr
    result = run("u1-resume-submit")
    assert result.returncode == 0 and "U1 uses 21 chromosomes" in result.stderr, result.stderr
    check_two_jobs(root, log)
    assert run("u1-resume-submit").returncode == 2 and len(log.read_text().splitlines()) == 2
    result = run("u1-resume-job")
    assert result.returncode == 2 and "compute nodes only" in result.stderr


def test_the_shell_driver_names_the_same_upstream_commit():
    text = (REPO / "scripts/benchmark/v31_human.sh").read_text()
    assert f"UPSTREAM_COMMIT={resume.COMMIT} " in text
    assert "outputs/v3_1_human_v1_2_3}" in text and "outputs/v3_1_u2_mouse_v1_2_3}" in text


def shell_copy(tmp_path, place):
    """The shell driver and the file it sources at ``place``/scripts/benchmark, beside a code_provenance.json. Its default
    folders lie in tmp_path/project. A real freeze takes the whole commit."""
    text = (REPO / "scripts/benchmark/v31_human.sh").read_text()
    assert text.count(f"\nPROJECT={v31.OUTPUTS.parent}\n") == 1
    script = write(tmp_path / place / "scripts/benchmark/v31_human.sh",
                   text.replace(f"\nPROJECT={v31.OUTPUTS.parent}\n", f"\nPROJECT={tmp_path}/project\n"))
    shutil.copy(REPO / "scripts/benchmark/job_tmpdir.sh", script.parent)
    write((tmp_path / place).parent / "code_provenance.json", "{}")
    return script


def shell(script, env, *step, **extra):
    return subprocess.run(["bash", str(script), *step], env={**env, **{key: str(value) for key, value in extra.items()}},
                          capture_output=True, text=True)


@pytest.mark.parametrize("place", ["export/repo", "frozen/code"])       # the copy of run_full_pytest.sh, and a frozen one
def test_the_freeze_refuses_an_output_inside_an_upstream_folder(tmp_path, place):
    script = shell_copy(tmp_path, place)
    (tmp_path / "human").mkdir()
    write(tmp_path / "frozen/driver/env.sh")
    env = fake_tools(tmp_path / "bin", git=f"touch {tmp_path}/git_was_called; exit 127")
    folders = {"UPSTREAM": tmp_path / "human", "U2_UPSTREAM": tmp_path / "mouse"}
    for used in (script, REPO / "scripts/benchmark/v31_human.sh"):
        for root in ("human/new", "mouse/deep/new", "human"):
            result = shell(used, env, "u1-resume-freeze", ROOT=tmp_path / root, **folders)
            assert result.returncode == 2 and "only read" in result.stderr, result.stderr
    result = shell(script, env, "freeze", ROOT=tmp_path / "human")
    assert result.returncode == 2 and f"{tmp_path}/human exists already" in result.stderr
    assert not (tmp_path / "git_was_called").exists() and not list((tmp_path / "human").iterdir()) and not (tmp_path / "mouse").exists()


def test_a_freeze_never_takes_the_folder_around_it_and_needs_git(tmp_path):
    script = shell_copy(tmp_path, "frozen/code")
    write(tmp_path / "frozen/driver/env.sh")
    env = fake_tools(tmp_path / "bin", git="exit 127")
    default = tmp_path / "project/outputs/v3_1_human_v1_2_4"
    result = shell(script, env, "u1-resume-freeze", UPSTREAM=default.parent)
    assert result.returncode == 2 and "only read" in result.stderr
    assert shell(script, env, "freeze").returncode != 0 and not default.exists()
    default.mkdir(parents=True)
    result = shell(script, env, "freeze")
    assert result.returncode == 2 and f"{default} exists already" in result.stderr


def test_only_a_frozen_copy_finds_its_own_root(tmp_path):
    env = fake_tools(tmp_path / "bin", dsub="exit 9")
    for place in ("frozen/code", "export/repo"):
        script, root = shell_copy(tmp_path, place), (tmp_path / place).parent
        for name in (resume.RECORD, "chain.tsv"):
            write(root / name)
        # with these two files the step stops at the finished submission if it looks into ``root``, and before that anywhere else
        ask = lambda **extra: shell(script, env, "u1-resume-submit", **extra).stderr
        assert "run u1-resume-freeze first" in ask()                    # no driver/env.sh yet
        write(root / "driver/env.sh")
        assert ("not submitted twice" if place == "frozen/code" else "run u1-resume-freeze first") in ask()
        assert "run u1-resume-freeze first" in ask(ROOT=tmp_path / "other")
        if place == "frozen/code":
            assert "not submitted twice" in ask(ROOT="") and "not submitted twice" in ask(ROOT=root)


@pytest.mark.parametrize("step, present, checked", [
    ("u1-resume-gate", (), True), ("u1-resume-gate", (resume.RECORD, resume.TABLE), True), ("U1", (resume.RECORD,), True),
    ("U1", (resume.TABLE,), True), ("U1", (), False), ("R", (), False)])
def test_a_resumed_gate_starts_with_the_check(tmp_path, step, present, checked):
    script, root, log = shell_copy(tmp_path, "frozen/code"), tmp_path / "frozen", tmp_path / "steps"
    env = fake_tools(tmp_path / "bin", hostname="echo agent-test",
                     python=f'echo "$2${{3:+ $3}}" >> {log}; [ "$2" != "${{FAIL:-}}" ]')
    env["SNAP_TMP_BASE"] = str(tmp_path)
    write(root / "driver/env.sh", f"export SNAPENV={tmp_path} BENCH={tmp_path}/bin\n")
    for name in present:
        write(root / name)
    name = "R" if step == "R" else "U1"
    steps = [f"{part} {name}" for part in ("prepare", "caller", "cells", "evaluate")]
    probe = ["import hictkpy"]                                          # job_tmpdir.sh asks the environment before any step
    result = shell(script, env, step)
    assert result.returncode == 0, result.stderr
    assert log.read_text().splitlines() == probe + ["u1-resume-verify U1"] * checked + steps
    log.unlink()
    assert (shell(script, env, step, FAIL="u1-resume-verify").returncode != 0) is checked
    assert log.read_text().splitlines() == probe + (["u1-resume-verify U1"] if checked else steps)
    assert not list(tmp_path.glob("v31_gate_*"))


@pytest.mark.parametrize("name", ["scripts/call_is_change_loci.py", "scripts/benchmark/adapters/base.py",
                                  "scripts/benchmark/adapters/chess_adapter.py",
                                  "scripts/benchmark/adapters/snap_adapter.py", "scripts/benchmark/v31_u2_mouse.sh"])
def test_code_of_later_versions_may_not_resume_the_gate(tmp_path, name):
    """Files changed after contract v1.2.4. None of them may ever join MAY_DIFFER."""
    for folder in ("new", "old"):
        for part in (name, "docs/a.md"):
            write(tmp_path / folder / "code" / part, f"{folder}\n" if part != name else "same\n")
    assert resume.changed_code(tmp_path / "new", tmp_path / "old") == (["docs/a.md"], [name])
    write(tmp_path / "new/code" / name, "changed\n")
    with pytest.raises(ValueError, match=rf"ERROR\[U1_RESUME\] code of the upstream jobs changed: {name}"):
        resume.changed_code(tmp_path / "new", tmp_path / "old")


@pytest.mark.skipif(os.uname().nodename.startswith("cli-") or not (HUMAN / "chain.tsv").is_file() or not (MOUSE / "chain.tsv").is_file()
                    or not (RESUMED / "code_provenance.json").is_file()
                    or "/.snakemake/conda/" not in sys.prefix,
                    reason="needs a compute node, the results of v1.2.3 and v1.2.4 and the workflow environment")
def test_the_real_plan_holds_the_57_unfinished_jobs_only(tmp_path):
    """The whole preparation on the real upstream results, in a temporary folder: freeze, link, submit to a fake dsub, plan.

    It runs on a copy of the sealed code that resumed the gate. Later commits change the caller and the adapters, and
    v31_resume.py has to refuse them on these results; test_code_of_later_versions_may_not_resume_the_gate checks that.
    """
    root, stage, log = tmp_path / "resumed", tmp_path / "stage", tmp_path / "dsub.log"
    assert json.loads((RESUMED / "code_provenance.json").read_text()) == {"commit": RESUME_COMMIT, "uncommitted_changes": False}
    shutil.copytree(RESUMED / "code", stage, symlinks=True)
    env = fake_tools(tmp_path / "bin", dsub=fake_dsub(log),
                     git=f'case "$3" in archive) [ "$4" = HEAD ] && tar -C {stage} -c . || tar -C {HUMAN}/code -c . ;; '
                         f'rev-parse) echo {NEW} ;; status) ;; *) exit 9 ;; esac')
    env = {**env, "ROOT": str(root), "ARCHIVE": str(ARCHIVE), "XDG_CACHE_HOME": str(tmp_path / "cache")}
    env.pop("SNAP_CODE_PROVENANCE", None)

    def run(*command, **extra):
        result = subprocess.run([str(part) for part in command], env={**env, **extra}, capture_output=True, text=True)
        assert result.returncode == 0, (result.stdout + result.stderr)[-3000:]
        return result.stdout
    watched = [*(HUMAN / name for name in resume.LINKED), RESUMED / "code"]
    before = snapshot(*watched)
    run("bash", stage / "scripts/benchmark/v31_human.sh", "u1-resume-freeze")
    frozen = root / "code/scripts/benchmark"
    run("bash", frozen / "v31_human.sh", "u1-resume-submit")
    check_two_jobs(root, log)
    # u1-resume-job without its hashing of 170 GB and without the run itself
    run("bash", root / "driver/run.sh", "SNAPENV", "human_rundir.py", "tune")
    run("bash", root / "driver/snap.sh", "tune", "t_u1.txt", "--dry-run", "-p", GATE="gate_b_human", MAXJOBS="8")
    run(sys.executable, frozen / "v31_human.py", "u1-resume-plan", "U1", "--root", root, "--archive", ARCHIVE,
        SNAP_CODE_PROVENANCE=str(root / "code_provenance.json"))
    tune = root / "gate_b_human/run/tune"
    plan = (tune / "dryrun.t_u1.txt").read_text()
    assert plan.count("--downsampled-background") == resume.PLAN["knn_empirical_pvalue"] == 25
    assert not [path for path in (tune / ".snakemake").rglob("*.lock")] and len(log.read_text().splitlines()) == 2
    assert snapshot(*watched) == before
