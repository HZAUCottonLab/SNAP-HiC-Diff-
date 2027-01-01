"""Development runs M0-M3: nothing sealed or unexposed is touched, and a blocked pair never looks like a good one."""
import os
from pathlib import Path
import subprocess
import sys

import pandas as pd
import pytest

from benchmark import v32_dev as dev
from benchmark.contract import load_contract
from benchmark.adapters import chess_adapter
from benchmark.runner import ToolFailure

REPO = Path(__file__).resolve().parents[2]
SHELL = REPO / "scripts/benchmark/v32_dev.sh"
TAU = {"bs": 1.0, "short": 1.2, "medium": 1.0, "long": 1.0}


@pytest.mark.parametrize("name", ["confirm_v1_1_6", "v3_1_human_v1_2_3", "v3_1_human_v1_2_4", "v3_1_u2_mouse_v1_2_3"])
def test_sealed_folders_take_no_output(name):
    for root in (dev.OUTPUTS / name, dev.OUTPUTS / name / "again"):
        with pytest.raises(ValueError, match=r"ERROR\[SEALED\]"):
            dev.refuse_sealed(root)
        done = subprocess.run(["bash", str(SHELL), "submit", "--dry-run"], env={**os.environ, "ROOT": str(root)}, capture_output=True, text=True)
        assert done.returncode == 2 and "ERROR[SEALED]" in done.stderr
    assert name in load_contract()["v3_2_validation"]["development"]["sealed"]
    assert dev.refuse_sealed(dev.DEFAULT_ROOT) == dev.DEFAULT_ROOT.resolve()


def test_unexposed_data_are_refused():
    dev.check_exposed("U2", ["chr2"], ["a/nora.mcool"])
    for gate, chroms, paths in (("U2", ["chr2", "chr1"], []), ("U2", [], []), ("R", ["chr2", "chrY"], []),
                                ("U2", ["chr2"], ["data/c2_mouse_microc_x/a.mcool"]), ("U1", ["chr1"], ["H1_Micro-C.mcool"])):
        with pytest.raises(ValueError, match=r"ERROR\[UNEXPOSED\]"):
            dev.check_exposed(gate, chroms, paths)


def test_the_arms_differ_in_mask_and_caller_as_registered():
    arms = load_contract()["v3_2_validation"]["development"]["arms"]
    assert {arm: (own["is"], own["caller"]) for arm, own in arms.items()} == {arm: (dev.MASKS[arm], dev.CALLERS[arm]) for arm in dev.MASKS}


@pytest.mark.parametrize("verdicts, expected", [
    (["pass", "pass"], "pass"), (["pass", "qc_blocked"], "qc_blocked"), (["qc_blocked", "fail"], "fail"),
    (["undecidable", "qc_blocked"], "qc_blocked"), (["pass", "undecidable"], "undecidable"), ([], "undecidable")])
def test_a_blocked_pair_never_gives_a_pass(verdicts, expected):
    assert dev.overall(verdicts) == expected


def test_tau_of_a_perturbation_may_exceed_the_null_by_a_tenth():
    record = lambda **tau: {"status": "success", "calibration": {"tau": {**TAU, **tau}, "hat_tau": {**TAU, **tau}}}
    rows = dev.tau_ratios({"null": record(), "p1": record(short=1.32), "p2": record(long=1.11)}, ["p1", "p2"], "null", 1.10 + 1e-12)
    assert [row[:2] for row in rows] == [("p1", "pass"), ("p2", "fail")] and rows[1][2]["ratio"]["long"] == 1.11
    blocked = {"status": "qc_blocked", "calibration": None}           # as block_all writes it
    for records in ({"null": blocked, "p1": record()}, {"null": record(), "p1": blocked}):
        assert dev.tau_ratios(records, ["p1"], "null", 1.10)[0][1] == "qc_blocked"


@pytest.mark.parametrize("share, before, verdict", [(0.78, 0.787, "pass"), (0.777, 0.787, "pass"), (0.776, 0.787, "fail"), (0.74, 0.745, "fail")])
def test_retention_has_a_floor_and_a_largest_drop(share, before, verdict):
    limits = load_contract()["v3_2_validation"]["development"]["limits"]
    assert dev.retention(share, before, limits["R6_floor"]["U2"], limits["R6_max_drop"])[0] == verdict


def test_the_legacy_check_sees_a_changed_value_and_a_changed_gap(tmp_path):
    rows = pd.DataFrame({"chrom": "chr1", "viewpoint": [0, 4000, 8000], "IS_distance": 32000, "IS": [0.1, None, 0.3]})
    def verdict(**cells):
        for name, table in (("old", rows), ("new", rows.assign(**cells))):
            table.to_csv(tmp_path / name, sep="\t", index=False)
        return dev.compare_legacy(tmp_path / "new", tmp_path / "old", ["chr1"])["verdict"]
    assert verdict() == verdict(IS=[0.10005, None, 0.3]) == "pass"
    assert verdict(IS=[0.1002, None, 0.3]) == verdict(IS=[0.1, 0.0, 0.3]) == "fail"


def fake(folder, **programs):
    folder.mkdir()
    for name, body in programs.items():
        (folder / name).write_text(f"#!/bin/bash\n{body}\n")
        (folder / name).chmod(0o755)
    return {**os.environ, "PATH": f"{folder}:{os.environ['PATH']}"}


def test_the_dry_run_prints_three_jobs_and_sends_none(tmp_path):
    env = {**fake(tmp_path / "bin", dsub=f"touch {tmp_path}/sent", hostname="echo cli-test"), "ROOT": str(tmp_path / "dev")}
    run = lambda *step: subprocess.run(["bash", str(SHELL), *step], env=env, capture_output=True, text=True)
    done = run("submit", "--dry-run")
    lines = done.stdout.splitlines()
    assert done.returncode == 0 and len(lines) == 3 and all(line.startswith("dsub ") and "mem=240000MB" in line for line in lines)
    assert [line.split()[-1] for line in lines] == ["R", "U1", "U2"]
    assert run("submit").returncode == 2 and run("job", "R").returncode == 2        # not frozen; not on a login node
    run("freeze", "--dry-run")                             # refused on a dirty tree, and never writes
    assert run("freeze", "--other").returncode == 2
    assert not (tmp_path / "sent").exists() and not (tmp_path / "dev").exists()


# ── TMPDIR ───────────────────────────────────────────────────────────────────

def job_tmpdir(python, **env):
    script = f'source {REPO}/scripts/benchmark/job_tmpdir.sh; set -e; job_tmpdir unit {python}; echo "$TMPDIR"; test -d "$TMPDIR"'
    return subprocess.run(["bash", "-c", script], env={**os.environ, **env}, capture_output=True, text=True)


def test_a_job_gets_its_own_folder_and_leaves_none(tmp_path):
    done = job_tmpdir("", TMPDIR="/tmp/oacp-2019/absent", SNAP_TMP_BASE=str(tmp_path))
    assert done.returncode == 0, done.stderr
    assert Path(done.stdout.strip()).parent == tmp_path and not list(tmp_path.iterdir())


def test_a_job_stops_early_without_a_folder_or_hictkpy(tmp_path):
    (tmp_path / "file").touch()
    done = job_tmpdir("", SNAP_TMP_BASE=str(tmp_path / "file"))
    assert done.returncode == 3 and "ERROR[TMPDIR]" in done.stderr
    done = job_tmpdir("/bin/false", SNAP_TMP_BASE=str(tmp_path))
    assert done.returncode == 3 and "ERROR[HICTKPY]" in done.stderr


def test_chess_makes_an_absent_tmpdir_and_names_what_is_missing(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "hictkpy", type(sys)("hictkpy"))
    monkeypatch.setenv("TMPDIR", str(tmp_path / "absent/deeper"))
    chess_adapter.preflight()
    assert (tmp_path / "absent/deeper").is_dir()
    (tmp_path / "file").touch()
    monkeypatch.setenv("TMPDIR", str(tmp_path / "file/below"))
    with pytest.raises(ToolFailure, match="cannot be written"):
        chess_adapter.preflight()
    monkeypatch.setenv("TMPDIR", str(tmp_path))
    monkeypatch.setitem(sys.modules, "hictkpy", None)
    with pytest.raises(ToolFailure, match="needs hictkpy"):
        chess_adapter.preflight()


def test_every_compute_step_that_may_run_chess_makes_its_tmpdir():
    for name in ("scripts/benchmark/v31_human.sh", "scripts/benchmark/v31_u2_mouse.sh", "scripts/benchmark/v32_dev.sh", "test/run_full_pytest.sh"):
        text = (REPO / name).read_text()
        assert 'job_tmpdir.sh"' in text and '"$BENCH/python"' in text, name
