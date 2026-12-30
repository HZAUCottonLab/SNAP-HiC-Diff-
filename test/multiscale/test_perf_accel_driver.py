"""The expected files of the pair job, and the comparison of test outcomes by name."""
from collections import Counter
from pathlib import Path
import json
import subprocess
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import perf_accel_stage_a as driver
from perf_accel_stage_a import compare_suites, pair_files


def test_every_file_of_the_pair_is_listed_once():
    files, folders = pair_files(dict(pair_id="a_vs_b", sample_a="a", sample_b="b"))
    assert len(files) == len(set(files)) == 86
    kinds = Counter("window_compare" if "/window_compare/" in f else f.split("/")[0] for f in files)
    assert kinds == {"expected": 4, "oe": 2, "window_scales": 60, "window_compare": 20}
    assert {str(Path(f).parent) for f in files} == set(folders)


def test_suites_are_compared_by_name():
    before = {"a": ["passed", ""], "b": ["failed", "x"], "c": ["error", ""], "d": ["skipped", ""]}
    assert compare_suites(before, {**before, "e": ["passed", ""]})["ok"]
    # As many failures as before, but another test.
    swapped = compare_suites(before, {**before, "a": ["failed", "y"], "b": ["passed", ""]})
    assert not swapped["ok"] and swapped["only_after_is_bad"] == ["a"] and swapped["only_before_is_bad"] == ["b"]
    assert swapped["changed_status"] == {"a": ["passed", "failed", "y"], "b": ["failed", "passed", ""]}
    assert compare_suites(before, {k: v for k, v in before.items() if k != "a"})["gone"] == ["a"]
    assert compare_suites(before, {**before, "e": ["error", ""]})["new_tests_bad"] == ["e"]


GOOD = dict(files_expected=86, files_compared=86, files_different=0)


def test_controls_are_registered_pairs_with_their_own_time_limits():
    registered = {p["pair_id"] for p in driver.r2_run.load_plan()[1]}
    assert set(driver.CONTROLS) <= registered and driver.PAIR not in driver.CONTROLS
    assert {name: driver.ALL_JOBS[name] for name in driver.CONTROLS} == {
        "L319_rep1_vs_rep2": (4, 20, 3000), "H1409_rep1_vs_rep2": (4, 20, 5400), "L227_rep1_vs_rep2": (4, 20, 3000)}
    assert sum(driver.core_hours(*driver.ALL_JOBS[name]) for name in driver.CONTROLS) == pytest.approx(12.67, abs=0.01)


@pytest.mark.parametrize("change, failing", [
    ({}, None), (dict(files_different=1), "identical"), (dict(files_compared=85), "identical"),
    (dict(peak=18000.5), "peak_mb"), (dict(wall=1656.5), "workflow_wall_s"), (dict(job=1988), "charged_core_hours")])
def test_each_criterion_fails_by_itself(change, failing):
    # L319: 1104 s with 12 cores, so 1656 s of workflow and 0.6 * 12 / 4 * 1104 = 1987.2 s of a job with 4 cores.
    numbers = dict(wall=1656, peak=18000, job=1987) | {k: v for k, v in change.items() if k not in GOOD}
    comparison = GOOD | {k: v for k, v in change.items() if k in GOOD}
    result = driver.pair_criteria("L319_rep1_vs_rep2", comparison, numbers["wall"], numbers["peak"], numbers["job"])
    assert [name for name, c in result["criteria"].items() if not c["ok"]] == ([failing] if failing else [])
    assert result["ok"] == (failing is None)


def test_pair_on_a_busy_node_is_held_to_the_median():
    result = driver.pair_criteria("H1409_rep1_vs_rep2", GOOD, 1756, 15000, 1000)
    assert result["criteria"]["workflow_wall_s"] == {"ok": False, "value": 1756, "limit": 1755}


def test_peak_counts_processes_together():
    child = "import time; x = bytearray(80 * 2**20); time.sleep(3)"
    code = f"import subprocess, sys; p = [subprocess.Popen([sys.executable, '-c', {child!r}]) for _ in range(2)]; " \
           "[q.wait() for q in p]"
    result, peak = driver.with_peak(lambda: subprocess.run([sys.executable, "-c", code], check=True), interval=0.2)
    assert result.returncode == 0 and 160 <= peak < 400


@pytest.mark.parametrize("exit_code, memory, summary, ok", [
    (0, 15300, True, True), (0, 18001, True, False), (137, 15300, True, False), (137, 20000, False, False)])
def test_judge_uses_the_numbers_of_the_scheduler(tmp_path, exit_code, memory, summary, ok):
    name, top = "L227_rep1_vs_rep2", tmp_path / driver.CONTROL
    for folder in ("logs", "summary"):
        (top / folder).mkdir(parents=True)
    assert driver.judge(tmp_path, [name]) == 1 and not list((top / "summary").iterdir())
    (top / f"logs/{name}_123.log").write_text(
        f"    EXIT_CODE:   {exit_code}\n    MEM_MAX:   9\n    MRUN_TIME:   1700\n    MEM_MAX_SUM:   {memory}\n")
    if summary:
        (top / f"summary/{name}.json").write_text(json.dumps({**GOOD, "ok": True, "workflow": {"wall_s": 1400}}))
    assert driver.judge(tmp_path, [name]) == (0 if ok else 1)
    assert json.loads((top / f"summary/{name}.final.json").read_text())["ok"] is ok
