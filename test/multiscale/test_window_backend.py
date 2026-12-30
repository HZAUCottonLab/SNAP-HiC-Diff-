"""Choice of the backend of gap QC and sliding windows, records, mixed folders and interrupted runs."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import window_backend
from cworld_is_backend import InvalidRecord, MixedBackendError
from cworld_is_config import ConfigError
from window_backend import STEPS, check_output_root, covered_files, done_path, parse_backend, publish, record_path

DETAILS = {"parameters": {"resolution": 4000}, "inputs": {}, "code": {"commit": None}}
BOTH = pytest.mark.parametrize("step", ["gap_qc", "sliding_window"])


@pytest.fixture(autouse=True)
def no_waiting(monkeypatch):
    monkeypatch.setattr(window_backend, "SECOND_LOOK_S", 0)


def contents(step, value="x"):
    return {suffix: f"{value}{suffix}\n".encode() for suffix in STEPS[step][1]}


def fast_results(root, step, sample="s", chroms=("c",), scales=("w25", "w50"), value="x", done=True):
    for scale in scales:
        for chrom in chroms:
            publish(root / scale, step, sample, chrom, contents(step, value), DETAILS)
        if done:
            mark(root, step, sample, scale)


def mark(root, step, sample="s", scale="w25"):
    path = root / scale / "logs" / STEPS[step][0] / f"{sample}.done"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.touch()


def reference_results(root, step, sample="s", chrom="c", scale="w25", done=True):
    folder = root / scale / "windows" / sample
    folder.mkdir(parents=True, exist_ok=True)
    for suffix, text in contents(step).items():
        (folder / f"{sample}__{chrom}{suffix}").write_bytes(text)
    if done:
        mark(root, step, sample, scale)


def refused(root, step, backend, *words):
    with pytest.raises(MixedBackendError, match="new output folder") as error:
        check_output_root(root, step, backend)
    assert all(word in str(error.value) for word in (f"{step}.backend", *words)), error.value


@BOTH
def test_missing_key_is_reference_and_everything_unknown_is_an_error(step):
    for config in ({}, {step: {}}, {step: None}, {step: {"backend": "reference"}}):
        assert parse_backend(config, step) == "reference"
    assert parse_backend({step: {"backend": "fast"}}, step) == "fast"
    for wrong in ("Fast", "", None, True, 1, ["fast"], "banded"):
        with pytest.raises(ConfigError, match=step):
            parse_backend({step: {"backend": wrong}}, step)
    for wrong in ({"backnd": "fast"}, {"backend": "fast", "x": 1}, "fast", ["fast"]):
        with pytest.raises(ConfigError, match=step):
            parse_backend({step: wrong}, step)


@BOTH
def test_each_backend_accepts_an_empty_root_and_its_own_results(tmp_path, step):
    for backend in ("reference", "fast"):
        check_output_root(tmp_path / "none", step, backend)
    reference_results(tmp_path / "old", step)
    check_output_root(tmp_path / "old", step, "reference")
    fast_results(tmp_path / "new", step, chroms=("c", "d"))
    check_output_root(tmp_path / "new", step, "fast")
    check_output_root(tmp_path / "new", step, "fast", "s")
    assert not list((tmp_path / "new").glob("*/windows/*/*backend*")), "records stay out of the folder of the results"


@BOTH
def test_each_backend_refuses_the_results_of_the_other(tmp_path, step):
    reference_results(tmp_path / "old", step)
    refused(tmp_path / "old", step, "fast", "no valid record")
    fast_results(tmp_path / "new", step)
    refused(tmp_path / "new", step, "reference", ".backend.json")
    check_output_root(tmp_path / "old", step, "fast", "another_sample")


def test_the_two_steps_are_independent(tmp_path):
    fast_results(tmp_path, "gap_qc")
    reference_results(tmp_path, "sliding_window")
    check_output_root(tmp_path, "gap_qc", "fast")
    check_output_root(tmp_path, "sliding_window", "reference")
    refused(tmp_path, "gap_qc", "reference")
    refused(tmp_path, "sliding_window", "fast")


@BOTH
def test_fast_refuses_any_single_result_of_unknown_origin(tmp_path, step):
    reference_results(tmp_path / "old", step)
    paths = sorted(path for path in (tmp_path / "old").rglob("*") if path.is_file())
    assert len(paths) == len(STEPS[step][1]) + 1
    for number, path in enumerate(paths):
        copy = tmp_path / str(number) / path.relative_to(tmp_path / "old")
        copy.parent.mkdir(parents=True)
        copy.write_bytes(path.read_bytes())
        refused(tmp_path / str(number), step, "fast", path.name)


@BOTH
def test_a_record_vouches_only_for_its_own_files(tmp_path, step):
    fast_results(tmp_path, step, scales=("w25",))
    reference_results(tmp_path, step, chrom="d", done=False)
    refused(tmp_path, step, "fast", "s__d")
    fast_results(tmp_path / "2", step, scales=("w25",))
    reference_results(tmp_path / "2", step, sample="t")
    refused(tmp_path / "2", step, "fast", "t.done")
    fast_results(tmp_path / "3", step, scales=("w25",))
    reference_results(tmp_path / "3", step, scale="w50")
    refused(tmp_path / "3", step, "fast", "w50")


@pytest.mark.parametrize("text", ["", "{}", "[]", "not json", '{"backend": "fast"}', '{"backend": "reference"}'])
def test_a_record_without_valid_content_does_not_count(tmp_path, text):
    reference_results(tmp_path, "gap_qc")
    record_path(tmp_path / "w25", "gap_qc", "s").write_text(text)
    refused(tmp_path, "gap_qc", "fast", "backend.json")
    refused(tmp_path, "gap_qc", "reference")


@pytest.mark.parametrize("key, value", [("backend", "banded"), ("contract", "gap-window-v0"), ("step", "sliding_window"),
                                        ("sample", "t"), ("scale", "w50"), ("chroms", {}), ("chroms", [])])
def test_every_part_of_a_record_is_checked(tmp_path, key, value):
    fast_results(tmp_path, "gap_qc", scales=("w25",))
    path = record_path(tmp_path / "w25", "gap_qc", "s")
    path.write_text(json.dumps({**json.loads(path.read_text()), key: value}))
    refused(tmp_path, "gap_qc", "fast", key)


@BOTH
def test_a_record_has_to_match_its_files(tmp_path, step):
    fast_results(tmp_path, step, scales=("w25",))
    path = next((tmp_path / "w25/windows/s").glob("*"))
    text = path.read_bytes()
    path.write_bytes(text + b"more")
    refused(tmp_path, step, "fast", "size")
    path.write_bytes(text.swapcase())                       # the same size
    check_output_root(tmp_path, step, "fast")
    with pytest.raises(InvalidRecord, match="content"):
        covered_files(tmp_path / "w25", step, "s", contents=True)
    path.unlink()                                           # the step is marked as done
    refused(tmp_path, step, "fast", "missing")


def test_a_chromosome_without_windows_has_a_record_without_files(tmp_path):
    publish(tmp_path / "w25", "sliding_window", "s", "tiny", {}, DETAILS)
    mark(tmp_path, "sliding_window")
    check_output_root(tmp_path, "sliding_window", "fast")
    with pytest.raises(ValueError):
        publish(tmp_path / "w25", "sliding_window", "s", "c", {"_ln_oe.h5": b"x"}, DETAILS)


@BOTH
def test_a_repeated_run_replaces_files_and_record(tmp_path, step):
    fast_results(tmp_path, step, chroms=("c", "d"), scales=("w25",))
    fast_results(tmp_path, step, chroms=("c",), scales=("w25",), value="longer")
    covered_files(tmp_path / "w25", step, "s", contents=True)
    folder = tmp_path / "w25/windows/s"
    for suffix, text in contents(step, "longer").items():
        assert (folder / f"s__c{suffix}").read_bytes() == text
    for suffix, text in contents(step).items():
        assert (folder / f"s__d{suffix}").read_bytes() == text


@BOTH
def test_a_file_that_a_running_job_is_publishing_is_not_an_error(tmp_path, step, monkeypatch):
    reference_results(tmp_path, step, done=False)
    monkeypatch.setattr(window_backend.time, "sleep", lambda _: fast_results(tmp_path, step, scales=("w25",)))
    check_output_root(tmp_path, step, "fast")


def killed_at(moment, action):
    """Run `action` in a child that dies, without any cleaning up, at the given write, flush, removal or rename."""
    child = os.fork()
    if child == 0:
        count = [0]

        def dying(function):
            def call(*args, **kwargs):
                count[0] += 1
                if count[0] == moment:
                    os._exit(9)
                return function(*args, **kwargs)
            return call
        for name in ("replace", "fsync", "unlink"):
            setattr(os, name, dying(getattr(os, name)))
        try:
            action()
        finally:
            os._exit(0)
    return os.waitstatus_to_exitcode(os.waitpid(child, 0)[1]) == 9


@BOTH
@pytest.mark.parametrize("before", [False, True])
def test_a_run_killed_at_any_moment_leaves_only_whole_files_and_can_be_repeated(tmp_path, step, before):
    moment, whole = 0, {value: contents(step, value) for value in ("old", "newer")}
    while True:
        moment += 1
        root = tmp_path / str(moment)
        if before:
            fast_results(root, step, scales=("w25",), value="old", done=False)
        if not killed_at(moment, lambda: fast_results(root, step, scales=("w25",), value="newer", done=False)):
            break
        for path in (root / "w25/windows/s").glob("[!.]*"):
            suffix = path.name.removeprefix("s__c")
            assert path.read_bytes() in (whole["old"][suffix], whole["newer"][suffix])
        check_output_root(root, step, "fast")               # nothing without a record
        fast_results(root, step, scales=("w25",), value="newer")
        covered_files(root / "w25", step, "s", contents=True)
        check_output_root(root, step, "fast")
    assert moment > 2 * len(STEPS[step][1]) + 2


def test_an_error_leaves_no_temporary_files(tmp_path, monkeypatch):
    fast_results(tmp_path, "gap_qc", scales=("w25",), value="old")

    def full_disk(_):
        raise OSError("No space left on device")
    monkeypatch.setattr(window_backend.os, "fsync", full_disk)
    with pytest.raises(OSError):
        fast_results(tmp_path, "gap_qc", scales=("w25",), value="new")
    names = sorted(path.name for path in (tmp_path / "w25/windows/s").iterdir())
    assert names == ["s__c_gaps.tsv", "s__c_window_qc.tsv"]
    monkeypatch.undo()
    covered_files(tmp_path / "w25", "gap_qc", "s", contents=True)


@BOTH
@pytest.mark.parametrize("fails", [False, True])
def test_the_reference_is_refused_as_soon_as_a_fast_program_has_started(tmp_path, step, fails):
    """Before there is any record: otherwise both could start in one empty folder."""
    try:
        with window_backend.writing(tmp_path, step, "s", ["w25"]):
            refused(tmp_path, step, "reference", ".lock")
            if fails:
                raise KeyError
            publish(tmp_path / "w25", step, "s", "c", contents(step), DETAILS)
    except KeyError:
        assert not done_path(tmp_path / "w25", step, "s").exists()
    refused(tmp_path, step, "reference", ".lock" if fails else ".backend.json")
    check_output_root(tmp_path, {"gap_qc": "sliding_window", "sliding_window": "gap_qc"}[step], "reference")
    check_output_root(tmp_path, step, "fast")


def test_fast_gap_qc_sees_a_reference_job_by_its_log(tmp_path):
    """The rule of the reference opens this log when a job starts; the fast rule writes its log somewhere else."""
    log = tmp_path / "w25/logs/gap_qc/s.log"
    log.parent.mkdir(parents=True)
    log.touch()
    refused(tmp_path, "gap_qc", "fast", "s.log")
    with pytest.raises(MixedBackendError), window_backend.writing(tmp_path, "gap_qc", "s", ["w25"]):
        pass


@BOTH
def test_done_is_not_made_when_a_published_file_is_gone(tmp_path, step):
    with pytest.raises(InvalidRecord, match="missing"):
        with window_backend.writing(tmp_path, step, "s", ["w25", "w50"]):
            fast_results(tmp_path, step, done=False)
            next((tmp_path / "w50/windows/s").glob("*")).unlink()
    assert not list(tmp_path.rglob("*.done"))


# ── the workflow ─────────────────────────────────────────────────────────────

SCALES = ("w25", "w50", "w75", "w100", "w125")


def dry_run(tmp_path, sections):
    work, out = tmp_path / "work", tmp_path / "out"
    for folder in (work / "data", work / "config", out / "logs/convert_to_mcool"):
        folder.mkdir(parents=True, exist_ok=True)
    (work / "Snakefile").write_bytes((REPO / "Snakefile").read_bytes())
    (work / "config/benchmark_sample_units.tsv").symlink_to(REPO / "config/benchmark_sample_units.tsv")
    for name in ("scripts", "rules", "env"):
        (work / name).symlink_to(REPO / name)
    settings = yaml.safe_load((REPO / "config/config.yaml").read_text())
    settings.update(outdir=str(out), tmpdir=str(tmp_path / "tmp"), **sections)
    settings["tad"]["enabled"] = settings["is_boundary_annotation"]["enabled"] = False
    settings["locus_heatmap"]["enabled"] = False
    (work / "config/config.yaml").write_text(yaml.safe_dump(settings))
    (work / "config/chroms.yaml").write_text("chroms: [HC04_A01, HC04_A02]\n")
    rows = "sample_id\tcool_uri\tassembly\n"
    for sample in "st":
        (work / f"data/{sample}.mcool").touch()
        rows += f"{sample}\t{work}/data/{sample}.mcool\tHC04\n"
    for table in ("manifest.tsv", "manifest_mcool.tsv"):
        (work / "data" / table).write_text(rows)
    (work / "data/window_compare_pairs.yaml").write_text("comparisons: []\n")
    targets = [str(out / f"window_scales/r4000/{scale}/logs/windows/{sample}.done") for scale in SCALES for sample in "st"]
    done = subprocess.run(["snakemake", "-n", "-p", "--rerun-triggers", "mtime", "--configfile", "config/config.yaml",
                           "--", *targets], cwd=work, capture_output=True, text=True)
    return done.returncode, done.stdout + done.stderr


FAST = {"backend": "fast"}


@pytest.mark.parametrize("sections, gap_rule, gap_jobs, window_script", [
    ({}, "compute_gap_qc", 10, "sliding_window.py"),
    ({"gap_qc": FAST}, "compute_gap_qc_fast", 2, "sliding_window.py"),
    ({"sliding_window": FAST}, "compute_gap_qc", 10, "sliding_window_fast.py"),
    ({"gap_qc": FAST, "sliding_window": FAST}, "compute_gap_qc_fast", 2, "sliding_window_fast.py")])
def test_each_step_plans_the_program_of_its_backend(tmp_path, sections, gap_rule, gap_jobs, window_script):
    code, plan = dry_run(tmp_path, sections)
    assert code == 0, plan
    counts = dict(re.findall(r"^(\w*(?:gap_qc|sliding_window)\w*)\s+(\d+)\s*$", plan, re.M))
    assert counts == {gap_rule: str(gap_jobs), "sliding_window": "10"}, plan[-3000:]
    assert len(re.findall(rf"python \S*/{re.escape(window_script)} ", plan)) == 10
    threads = re.findall(r"^checkpoint sliding_window:.*?(?=^\s*$)", plan, re.M | re.S)
    assert len(threads) == 10
    assert all(("threads:" in block) == ("sliding_window" not in sections) for block in threads)
    # The fast programs make .done while they hold their lock; the shell must not make it again afterwards.
    touched = [len(re.findall(rf"^\s*touch \S*/logs/{folder}/", plan, re.M)) for folder in ("gap_qc", "windows")]
    assert touched == [0 if step in sections else 10 for step in STEPS], plan[-3000:]


def test_the_workflow_stops_on_an_invalid_backend_and_on_a_mixed_folder(tmp_path):
    code, plan = dry_run(tmp_path / "a", {"gap_qc": {"backend": "banded"}})
    assert code != 0 and "gap_qc.backend" in plan
    for number, step in enumerate(STEPS):
        reference_results(tmp_path / str(number) / "out/window_scales/r4000", step)
        code, plan = dry_run(tmp_path / str(number), {step: FAST})
        assert code != 0 and "new output folder" in plan
        fast_results(tmp_path / f"{number}f" / "out/window_scales/r4000", step)
        code, plan = dry_run(tmp_path / f"{number}f", {})
        assert code != 0 and "new output folder" in plan
