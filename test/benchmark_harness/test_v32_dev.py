"""Development runs M0-M6: nothing sealed or unexposed is touched, and a blocked pair never looks like a good one."""
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from benchmark import r5_exact, schema, v32_dev as dev
from benchmark.contract import load_contract
from benchmark.adapters import chess_adapter
from benchmark.runner import ToolFailure
import pair_masked_is as masked_is

REPO = Path(__file__).resolve().parents[2]
SHELL = REPO / "scripts/benchmark/v32_dev.sh"
TAU = {"bs": 1.0, "short": 1.2, "medium": 1.0, "long": 1.0}


@pytest.mark.parametrize("name", ["confirm_v1_1_6", "v3_1_human_v1_2_3", "v3_1_human_v1_2_4", "v3_1_u2_mouse_v1_2_3", "v3_2_dev_v1_3_0"])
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
    assert {arm: own["variant"] for arm, own in arms.items() if "variant" in own} == dev.VARIANTS
    assert load_contract()["v3_2_validation"]["development"]["tau_ratio_arms"] == list(dev.TAU_ARMS)
    assert load_contract()["v3_2_validation"]["development"]["output"] == f"outputs/{dev.DEFAULT_ROOT.name}"


def test_the_limits_are_those_of_v1_3_0():
    rules = load_contract()["v3_2_validation"]
    assert rules["tau_ratio"]["max"] == 1.10 and rules["development"]["limits"] == {
        "null_call_rate": 0.010, "R6_floor": {"R": 0.85, "U1": 0.85, "U2": 0.75}, "R6_max_drop": 0.01, "A1_gain_over_v2": 0.03,
        "A1_max_loss_to_M0": 0.01, "ATA_noninferiority": -0.03, "tau_ratio": 1.10}


TRACEBACK = """Traceback (most recent call last):
  File "ebmg_v32_caller.py", line 300, in reference_of
    raise ValueError(f"ERROR[REFERENCE_QC] a reference pair has no noise scale: {' | '.join(blocked)}")
"""


@pytest.mark.parametrize("end, expected", [
    ("ValueError: ERROR[REFERENCE_QC] a reference pair has no noise scale: T0: 499 quiet differences, 500 needed",
     "ERROR[REFERENCE_QC] a reference pair has no noise scale: T0: 499 quiet differences, 500 needed"),
    ("ValueError: ERROR[TUNING_OUTLIER] t_j", "ERROR[TUNING_OUTLIER] t_j"),
    ("MemoryError", None), ("KeyError: 'bs'", None), ("numpy.linalg.LinAlgError: ERROR[REFERENCE_QC]", None), ("ValueError: other", None), ("", None)])
def test_only_the_final_exception_gives_a_reason(end, expected):
    """The source line of a raise holds the same words; it once entered the reasons of a blocked arm."""
    assert dev.tuning_error(TRACEBACK + end + "\n") == expected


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
    assert run("freeze", "--other").returncode == 2
    assert not (tmp_path / "sent").exists() and not (tmp_path / "dev").exists()


@pytest.mark.parametrize("changes, code", [("", 0), (" M scripts/x.py", 2)])
def test_the_dry_run_of_freeze_succeeds_on_a_clean_tree_and_writes_nothing(tmp_path, changes, code):
    """git is a stand-in, because compute nodes have none."""
    commit, root = "0123456789abcdef0123456789abcdef01234567", tmp_path / "dev"
    git = f"""echo "$@" >> {tmp_path}/git.log
case "$*" in *"status --porcelain"*) printf '%s' '{changes}' ;; *"rev-parse HEAD"*) echo {commit} ;; *) exit 9 ;; esac"""
    env = {**fake(tmp_path / "bin", git=git, dsub=f"touch {tmp_path}/sent"), "ROOT": str(root)}
    done = subprocess.run(["bash", str(SHELL), "freeze", "--dry-run"], env=env, capture_output=True, text=True)
    assert done.returncode == code, done.stderr
    if code == 0:
        assert done.stdout.strip() == f"would freeze {commit} in {root}"
    else:
        assert "uncommitted changes" in done.stderr and "would freeze" not in done.stdout
    assert not root.exists() and not (tmp_path / "sent").exists() and "archive" not in (tmp_path / "git.log").read_text()


# ── R5 on the declared grid ──────────────────────────────────────────────────

def gaps_of(gate):
    """A table as the gap jobs leave it: every declared cell, one part that is only shown, and the extra native operating point."""
    rows = pd.DataFrame(sorted(r5_exact.expected_keys(gate, "snap_upgrade")), columns=r5_exact.KEY).assign(
        observed=0, expected=1.0, obs_exp_ci_low=np.nan)
    extra = [rows.head(1).assign(tier="G4_ice_nan.both")]
    if gate != "U2":
        extra.append(rows[rows["track"].eq(r5_exact.NATIVE)].assign(operating_point="count_of_M0"))
    return pd.concat([rows, *extra], ignore_index=True)


@pytest.mark.parametrize("gate", ["R", "U1", "U2"])
def test_r5_of_an_arm_needs_every_declared_cell(gate):
    gaps = gaps_of(gate)
    assert dev.judge_r5(gate, gaps)["verdict"].eq("pass").all()
    partial = [gaps.drop(index=0), gaps[gaps["split"].ne(gaps["split"].iloc[0])], pd.DataFrame()]
    if gate != "U2":
        native = gaps["track"].eq(r5_exact.NATIVE)
        partial += [gaps[~native], gaps[~(native & gaps["split"].eq(gaps["split"].iloc[0]))]]
    for rows in partial:
        with pytest.raises(ValueError, match=r"ERROR\[R5_GRID\]"):
            dev.judge_r5(gate, rows)


def test_an_upgrade_without_a_native_verdict_is_refused():
    for gate in ("R", "U1"):
        with pytest.raises(ValueError, match=r"ERROR\[R5_GRID\].*native_4kb"):
            dev.upgrade_verdict(gate, ["pass"], [])
        assert dev.upgrade_verdict(gate, ["pass"], ["fail"]) == "fail" and dev.upgrade_verdict(gate, ["pass"], ["pass"]) == "pass"
        assert dev.upgrade_verdict(gate, ["pass", "qc_blocked"], []) == "qc_blocked"
    assert dev.upgrade_verdict("U2", ["pass"], []) == "pass"           # gate U2 never had that track


# ── exit codes and provenance ────────────────────────────────────────────────

SAMPLES, SPLIT = ("HAP1_bio2", "HAP1_bio3"), "call_rep1"


def write_arm(tmp_path, monkeypatch, arm="M3", blocked=False, code=None, rows=None, sidecar=None, drop=(), record=None):
    """One finished cell of an arm on disk. The options spoil one witness each."""
    monkeypatch.setattr(dev.v31, "CHROMS", ("chr1",))
    view = dev.arm_of("R", arm, tmp_path / "dev", tmp_path / "outputs")
    view.queries = {SPLIT: SAMPLES}
    tables, hashes = view.tables(SPLIT, SAMPLES), {}
    tables[0].parent.mkdir(parents=True)
    for side, sample in zip("ab", SAMPLES):
        cool, = map(Path, view.balanced(view.results, sample))          # hashed, never opened
        cool.parent.mkdir(parents=True, exist_ok=True)
        cool.write_text(f"matrix of {sample}\n")
        hashes[side] = [masked_is.sha256(cool)]
    for side, sample, table in zip("ab", SAMPLES, tables):
        table.write_text(f"IS of {sample}\n")
        own = {"schema": masked_is.SCHEMA, "mask_mode": dev.MASKS[arm], "rules": masked_is.rules(), "pair": SPLIT, "side": side, "sample": sample,
               "chroms": ["chr1"], "cool_sha256": hashes, "table_sha256": masked_is.sha256(table), **(sidecar or {})}
        masked_is.sidecar(table).write_text(json.dumps({key: value for key, value in own.items() if key not in drop}))
    expected = 4 if blocked else 0
    loci = view.loci(SPLIT)
    loci.parent.mkdir(parents=True)
    if not blocked:
        loci.write_text("loci\n")
    inputs = {} if blocked else {str(table.resolve()): masked_is.sha256(table) for table in tables}
    stated = {"status": "qc_blocked" if blocked else "success", "variant": dev.VARIANTS[arm]} if arm in dev.VARIANTS else {}          # v3.1 writes neither
    own = {"caller_mode": dev.CALLERS[arm], **stated, "inputs": inputs, **(record or {})}
    loci.with_suffix(".ebmg.json").write_text(json.dumps({key: value for key, value in own.items() if key not in drop}))
    comparison, split = view.harness_name(SPLIT)
    for track in schema.TRACK_BP:
        schema.record_outcome(view.cell(SPLIT) / "calls/outcomes.tsv", {
            **dict.fromkeys(schema.OUTCOME_COLUMNS, "x"), "tool": "SNAP-HiC-Diff", "comparison": comparison, "split": split, "track": track,
            "outcome": "qc_blocked" if blocked else "success", "exit_code": expected, "reason": "tau_bs" if blocked else "", **(rows or {})})
    view.record_exit(SPLIT, expected if code is None else code)
    return view


def test_agreeing_witnesses_give_the_outcome(tmp_path, monkeypatch):
    for arm in dev.NEW_ARMS:
        assert write_arm(tmp_path / arm, monkeypatch, arm).status(SPLIT) == ("success", "")
    assert write_arm(tmp_path / "blocked", monkeypatch, blocked=True).status(SPLIT) == ("qc_blocked", "tau_bs")


@pytest.mark.parametrize("options", [
    dict(blocked=True, code=0), dict(blocked=True, code=1), dict(blocked=True, code=-9), dict(code=4), dict(code=1), dict(code=137),
    dict(blocked=True, rows={"exit_code": 1}), dict(blocked=True, rows={"exit_code": 0}), dict(rows={"exit_code": 4}),
    dict(blocked=True, code=0, rows={"outcome": "success", "exit_code": 0}),          # only the run record says that the pair is blocked
    dict(code=4, rows={"outcome": "qc_blocked", "exit_code": 4, "reason": "r"}),        # a block that the caller never made
    dict(record={"status": "error"}), dict(record={"status": "qc_blocked"}), dict(record={"status": None}), dict(drop=("status",)),
    dict(blocked=True, record={"status": "success"}), dict(blocked=True, drop=("status",)),
    dict(arm="M1", record={"status": "error"}), dict(arm="M2", record={"status": "qc_blocked"}), dict(arm="M2", record={"status": None}),
    dict(arm="M1", blocked=True), dict(arm="M1", blocked=True, record={"status": "qc_blocked"}),                # v3.1 never blocks
    dict(rows={"comparison": "HAP1"}), dict(rows={"split": "call_rep2"}), dict(rows={"split": "null"}), dict(rows={"tool": "TADCompare"}),
])
def test_an_exit_code_that_disagrees_stops_the_evaluation(tmp_path, monkeypatch, options):
    view = write_arm(tmp_path, monkeypatch, **options)
    with pytest.raises(ValueError, match=r"ERROR\[EXIT_CODE\]"):
        view.status(SPLIT)


@pytest.mark.parametrize("blocked", [False, True])
@pytest.mark.parametrize("spoil", [
    lambda rows: rows.assign(outcome=[rows["outcome"][0], np.nan]), lambda rows: rows.assign(outcome=[np.nan, rows["outcome"][1]]),
    lambda rows: rows.assign(outcome=[rows["outcome"][0], ""]), lambda rows: rows.assign(exit_code=[rows["exit_code"][0], np.nan]),
    lambda rows: rows.assign(outcome=[rows["outcome"][0], "error"]), lambda rows: rows.assign(exit_code=[rows["exit_code"][0], 1]),
    lambda rows: rows.assign(track=[rows["track"][0], np.nan]), lambda rows: rows.iloc[[0, 0]], lambda rows: rows.iloc[[0, 1, 1]],
    lambda rows: rows.head(0), lambda rows: rows.head(1),
    lambda rows: pd.concat([rows, rows.head(1).assign(tool="SNAP-HiC-Diff_1D")]),
    lambda rows: pd.concat([rows, rows.head(1).assign(split="call_rep2")])])
def test_every_row_of_the_outcomes_counts(tmp_path, monkeypatch, blocked, spoil):
    view = write_arm(tmp_path, monkeypatch, blocked=blocked)
    path = view.cell(SPLIT) / "calls/outcomes.tsv"
    spoil(schema.read_table(path)).to_csv(path, sep="\t", index=False, na_rep="NA")
    with pytest.raises(ValueError, match=r"ERROR\[EXIT_CODE\]"):
        view.status(SPLIT)


@pytest.mark.parametrize("arm", dev.NEW_ARMS)
def test_sidecars_that_agree_on_wrong_matrices_stop_the_evaluation(tmp_path, monkeypatch, arm):
    with pytest.raises(ValueError, match=r"ERROR\[IS_MASK\].*matrices of this query"):
        write_arm(tmp_path / "sidecars", monkeypatch, arm, sidecar={"cool_sha256": {"a": ["0" * 64], "b": ["1" * 64]}}).status(SPLIT)
    view = write_arm(tmp_path / "matrix", monkeypatch, arm)
    Path(view.balanced(view.results, SAMPLES[1])[0]).write_text("another matrix\n")
    with pytest.raises(ValueError, match=r"ERROR\[IS_MASK\].*matrices of this query"):
        view.status(SPLIT)


def test_a_failed_or_absent_cell_is_no_outcome(tmp_path, monkeypatch):
    with pytest.raises(ValueError, match=r"ERROR\[EXIT_CODE\]"):
        write_arm(tmp_path / "error", monkeypatch, code=1, rows={"outcome": "error", "exit_code": 1, "reason": "r"}).status(SPLIT)
    view = write_arm(tmp_path / "half", monkeypatch)
    path = view.cell(SPLIT) / "calls/outcomes.tsv"
    schema.write_table(schema.read_table(path).head(1), path)
    with pytest.raises(ValueError, match=r"ERROR\[EXIT_CODE\].*native_4kb.*needed"):
        view.status(SPLIT)
    (view.cell(SPLIT) / "exit_code.json").unlink()
    with pytest.raises(FileNotFoundError):
        view.status(SPLIT)


@pytest.mark.parametrize("arm", dev.NEW_ARMS)
@pytest.mark.parametrize("sidecar, text", [
    ({"mask_mode": "legacy_zero_nan"}, "mask_mode legacy_zero_nan"), ({"pair": "call_rep2"}, "pair call_rep2"),
    ({"sample": "K562_bio1"}, "sample K562_bio1"), ({"side": "b"}, "side b, a needed"), ({"chroms": ["chr2"]}, "no chromosome chr1"),
    ({"chroms": ["chr1", "chrX"]}, "unexpected chromosome chrX"), ({"chroms": ["chr1", "chr1"]}, "repeated chromosome chr1"),
    ({"rules": {**masked_is.rules(), "resolution_bp": 10_000}}, "rules"), ({"schema": "pair_masked_is/1"}, "schema"),
    ({"table_sha256": "0"}, "was changed")])
def test_tables_of_another_mode_pair_or_sample_are_refused(tmp_path, monkeypatch, arm, sidecar, text):
    with pytest.raises(ValueError, match=rf"ERROR\[IS_MASK\].*{text}"):
        write_arm(tmp_path, monkeypatch, arm, sidecar=sidecar).status(SPLIT)


@pytest.mark.parametrize("name", masked_is.FIELDS)
def test_a_sidecar_without_one_field_is_refused(tmp_path, monkeypatch, name):
    with pytest.raises(ValueError, match=rf"ERROR\[IS_MASK\].*does not state {name}"):
        write_arm(tmp_path, monkeypatch, "M2", drop=(name,)).status(SPLIT)


def test_tables_of_m2_cannot_serve_m1(tmp_path, monkeypatch):
    """The same bytes and sidecars under the file names of the other arm."""
    m2, m1 = write_arm(tmp_path, monkeypatch, "M2"), dev.arm_of("R", "M1", tmp_path / "dev", tmp_path / "outputs")
    for old, new in zip(m2.tables(SPLIT, SAMPLES), m1.tables(SPLIT, SAMPLES)):
        new.write_bytes(old.read_bytes())
        masked_is.sidecar(new).write_bytes(masked_is.sidecar(old).read_bytes())
    with pytest.raises(ValueError, match="mask_mode bilateral_valid_mask, single_na needed"):
        m1.check_tables(SPLIT, SAMPLES)


@pytest.mark.parametrize("record", [{"inputs": {}}, {"caller_mode": "v3_1_1d"}, {"variant": "second_order"}, {"variant": None}])
def test_a_call_of_other_tables_or_another_caller_is_refused(tmp_path, monkeypatch, record):
    with pytest.raises(ValueError, match=r"ERROR\[PROVENANCE\]"):
        write_arm(tmp_path, monkeypatch, record=record).status(SPLIT)


@pytest.mark.parametrize("arm", dev.VARIANTS)
def test_an_arm_of_v3_2_names_its_pair_and_its_variant(arm):
    own = dev.arm_of("U1", arm, dev.DEFAULT_ROOT)
    command, fit = dev.call_command(own, "K562"), dev.fit_command(own)
    assert command[command.index("--is-pair") + 1] == "K562" and fit[fit.index("--variant") + 1] == dev.VARIANTS[arm]
    assert "--is-pair" not in dev.call_command(dev.arm_of("U1", "M2", dev.DEFAULT_ROOT), "K562")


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
