"""Actual staged Snakefile + launcher recovery with tiny fake science kernels.

Run on a compute node. This checks scheduling/recovery, not scientific equivalence.
"""
import importlib.util
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

import pytest

PROJECT = Path(__file__).resolve().parents[2]
WORKFLOW_PYTHON = PROJECT / ".snakemake/tad-staged-workflow-20261012/bin/python"

# Inject only scientific execution in a private copy of the real stage runner.
# All manifest validation, producer fingerprints, plan_resume, publication,
# launcher argument construction and Snakefile are the actual implementation.
FAKE_SCIENCE = r'''
def fixture_record(work, name="actual.txt", text="fixture\n"):
    work.mkdir(parents=True, exist_ok=True)
    path = work / name
    path.write_text(text)
    return artifact(path)

def fixture_worker(spec, work):
    run, kind = spec["run"], spec["kind"]
    with (Path(run["run_root"]).parent / "executed.jsonl").open("a") as log:
        log.write(json.dumps({"stage": kind, "chrom": spec.get("chrom"),
                              "items": [item["id"] for item in spec.get("items", [])]}) + "\n")
    record = fixture_record(work)
    result = {"artifacts": [record]}
    if kind == "prepare":
        # Model the real settings snapshot contract, without science imports.
        if json.loads(Path(run["settings_path"]).read_text()) != run["settings"]:
            raise ValueError("settings differ from supplied settings snapshot")
        run = dict(run)
        stat = Path(run["input_uri"]).stat()
        run.update(source_hashes=source_records(run["code_dir"]),
                   reference_source_hashes=source_records(run["reference_code_dir"]),
                   settings_inputs=[artifact(run["settings_path"])],
                   input_identity={"path": run["input_uri"], "stat": [stat.st_size, stat.st_mtime_ns]})
        validate_plan(run)
        result["run"] = run
    elif kind == "build-windows":
        result["items"] = []
        for item in spec["items"]:
            prefix = item["id"] + "_" + run["sample"] + "_" + run["tags"][0]
            bed = fixture_record(work, prefix + "final.bed")
            counts = fixture_record(work, prefix + "finalpvalues.counts")
            result["artifacts"].extend([bed, counts])
            result["items"].append(dict(item, status="built", bed=bed["path"], counts=counts["path"]))
    elif kind == "qc":
        result["settings"] = run["settings"]
    elif kind == "max-gamma":
        result["max_gamma"] = {run["sample"]: [0.1]}
    elif kind == "gps-mmcp":
        result.update(communities=[], item=spec["item"])
    elif kind == "hsvm-order":
        result["community_order"] = []
    elif kind == "hsvm":
        result["master_files"] = [record["path"]]
    elif kind == "collect":
        for field, leaf in (("bed", "tads.bed"), ("bedpe", "tads.bedpe"), ("boundaries", "boundaries.bed")):
            item = fixture_record(work, leaf, "same final scientific fixture\n")
            result[field] = item["path"]
            result["artifacts"].append(item)
    return result

launch_worker = fixture_worker
def map_workers(specs, work, threads):
    return [fixture_worker(spec, work / str(index)) for index, spec in enumerate(specs)]
'''


@pytest.fixture
def workflow_case(tmp_path):
    assert not platform.node().lower().startswith(("cli-", "login")), "run recovery tests in a compute job"
    assert WORKFLOW_PYTHON.is_file(), "configured Snakemake interpreter is required"
    fixture = tmp_path / "project"
    for directory in ("scripts", "rules", "tmp", "logs", "results", "code"):
        (fixture / directory).mkdir(parents=True)
    for name in ("tad_staged.smk", "tad_staged_core.smk"):
        shutil.copyfile(PROJECT / "rules" / name, fixture / "rules" / name)
    shutil.copyfile(PROJECT / "scripts/tad_staged_config.py", fixture / "scripts/tad_staged_config.py")
    shutil.copyfile(PROJECT / "scripts/tad_staged_cluster.py", fixture / "scripts/tad_staged_cluster.py")
    for name in ("tad_window_inputs.py", "run_3dnetmod.py", "tad_boundaries.py", "benchmark_3dnetmod_staged.py"):
        shutil.copyfile(PROJECT / "scripts" / name, fixture / "scripts" / name)
    runner = fixture / "scripts/run_3dnetmod_staged.py"
    original = (PROJECT / "scripts/run_3dnetmod_staged.py").read_text()
    runner.write_text(original.replace('if __name__ == "__main__":', FAKE_SCIENCE + '\nif __name__ == "__main__":'))
    (fixture / "code/kernel.py").write_text("# frozen tiny fake scientific kernel\n")
    (fixture / "code/gen_louvain_100_seeds.txt").write_text("1\n")
    settings = {"processors": "1", "gamma_step": "0.01"}
    settings_path = fixture / "settings.json"
    settings_path.write_text(json.dumps(settings))
    input_path = fixture / "input.mcool"
    input_path.write_text("tiny fake input; Cooler is never imported\n")
    root = fixture / "results/run"
    manifest = fixture / "incoming.json"
    chroms = ["HC04_A06", "HC04_A07"]
    run = {"run_root": str(root), "input_uri": str(input_path), "sample": "S", "signal": "raw",
           "resolution": 4000, "settings": settings, "settings_path": str(settings_path),
           "tags": ["P", "G", "M", "H"], "code_dir": str(fixture / "code"),
           "reference_code_dir": str(fixture / "code"), "chrom_order": chroms,
           "chrom_sizes": dict.fromkeys(chroms, 10000), "validation_trace": False,
           "science_python": sys.executable, "workflow_python": str(WORKFLOW_PYTHON),
           "superregions": [{"id": chrom + ".1", "chrom": chrom, "windows": [{}]} for chrom in chroms],
           "batches": [{"id": chrom + "-0000", "chrom": chrom, "superregions": [chrom + ".1"], "cpus": 1} for chrom in chroms]}
    manifest.write_text(json.dumps(run))
    env = os.environ.copy()
    env.update(PYTHONDONTWRITEBYTECODE="1", TAD_BENCHMARK_TIMING="1")
    yield fixture, manifest, root, env


def launch(case):
    fixture, manifest, root, env = case
    result = subprocess.run([sys.executable, "-B", str(fixture / "scripts/tad_staged_cluster.py"), "launch",
        "--mode", "paired", "--manifest", str(manifest), "--output", str(root)],
        cwd=fixture, env=env, text=True, capture_output=True, timeout=180)
    assert result.returncode == 0, result.stdout + result.stderr
    return json.loads(next(line for line in result.stderr.splitlines() if '"resume_preflight"' in line))["resume_preflight"]


def completed(root):
    return {str(path.relative_to(root)): (path.read_bytes(), path.stat().st_mtime_ns)
            for path in root.glob("*/**/manifest.json") if "attempts" not in path.parts}


def scientific_files(root):
    return {leaf: (root / "collect" / leaf).read_bytes() for leaf in ("tads.bed", "tads.bedpe", "boundaries.bed")}


def stages_since(case, offset):
    path = case[0] / "results/executed.jsonl"
    return [json.loads(line) for line in path.read_text().splitlines()[offset:]]


def test_actual_launcher_no_change_skips_science_and_direct_entry_requires_preflight(workflow_case):
    case = workflow_case
    launch(case)
    before = completed(case[2])
    offset = len(stages_since(case, 0))
    check = launch(case)
    assert check["force_targets"] == [] and stages_since(case, offset) == []
    assert completed(case[2]) == before
    fixture, manifest, root, env = case
    direct = subprocess.run([str(WORKFLOW_PYTHON), "-m", "snakemake", "-s", str(fixture / "rules/tad_staged.smk"),
        "--config", "manifest=" + str(manifest), "output_dir=" + str(root), "--cores", "1"],
        cwd=fixture, env=env, text=True, capture_output=True, timeout=30)
    assert direct.returncode != 0 and "resume preflight is required" in direct.stderr


def test_resume_preflight_hashes_each_artifact_once_is_read_only_and_cpu_identity_stays_scientific(workflow_case, monkeypatch):
    case = workflow_case
    launch(case)
    fixture, manifest, root, _ = case
    spec = importlib.util.spec_from_file_location("fixture_resume", fixture / "scripts/run_3dnetmod_staged.py")
    staged = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(staged)
    hashes = {}
    original_hash = staged.sha256
    def counted(path):
        key = str(Path(path).resolve())
        hashes[key] = hashes.get(key, 0) + 1
        return original_hash(path)
    monkeypatch.setattr(staged, "sha256", counted)
    before = completed(root)
    check = staged.plan_resume(manifest, root)
    assert check["force_targets"] == [] and completed(root) == before
    assert hashes and max(hashes.values()) == 1
    assert json.loads(manifest.read_text())["input_uri"] not in hashes
    raw = json.loads(manifest.read_text())
    raw["batches"][0]["cpus"] = 2
    manifest.write_text(json.dumps(raw))
    hashes.clear()
    assert staged.plan_resume(manifest, root)["force_targets"] == []


def test_corrupt_prepared_plan_selects_only_prepare_and_never_expands_invalid_tasks(workflow_case):
    case = workflow_case
    launch(case)
    fixture, manifest, root, _ = case
    expected_final = scientific_files(root)
    prep = root / "prepare/manifest.json"
    payload = json.loads(prep.read_text())
    old_work = Path(payload["work_dir"])
    old_attempt = {path: (path.read_bytes(), path.stat().st_mtime_ns)
                   for path in old_work.rglob("*") if path.is_file()}
    offset = len(stages_since(case, 0))
    del payload["run"]["batches"][0]["chrom"]
    prep.write_text(json.dumps(payload))
    spec = importlib.util.spec_from_file_location("fixture_corrupt_plan", fixture / "scripts/run_3dnetmod_staged.py")
    staged = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(staged)
    before = completed(root)
    check = staged.plan_resume(manifest, root)
    assert check["force_targets"] == [str(prep)]
    assert len(check["reasons"]) == 1 and check["reasons"][0]["stage"] == "prepare"
    assert completed(root) == before
    restarted = launch(case)
    assert restarted["force_targets"] == [str(prep)]
    rebuilt = staged.verify_manifest(prep)
    staged.validate_plan(rebuilt["run"])
    assert rebuilt["work_dir"] != str(old_work)
    stages = [row["stage"] for row in stages_since(case, offset)]
    expected = {"prepare": 1, "build-windows": 2, "qc": 2, "max-gamma": 2,
                "gps-mmcp": 2, "hsvm-order": 1, "hsvm": 2, "collect": 1}
    assert {stage: stages.count(stage) for stage in set(stages)} == expected
    assert scientific_files(root) == expected_final
    for path, evidence in old_attempt.items():
        assert (path.read_bytes(), path.stat().st_mtime_ns) == evidence
    offset = len(stages_since(case, 0))
    before = completed(root)
    assert launch(case)["force_targets"] == [] and stages_since(case, offset) == []
    assert completed(root) == before


def test_fresh_actual_snakefile_dryrun_requires_no_receipt_or_scientific_hashing(workflow_case):
    fixture, manifest, root, env = workflow_case
    runner = fixture / "scripts/run_3dnetmod_staged.py"
    marker = fixture / "hash-calls.txt"
    forbidden = ("\ndef forbidden_dryrun_hash(*args, **kwargs):\n"
                 "    Path(" + repr(str(marker)) + ").write_text('unexpected science hash')\n"
                 "    raise AssertionError('fresh dry-run must not hash scientific files')\n"
                 "sha256 = checked_hash = artifact = plan_resume = forbidden_dryrun_hash\n")
    runner.write_text(runner.read_text().replace('if __name__ == "__main__":',
                                               forbidden + '\nif __name__ == "__main__":'))
    result = subprocess.run([str(WORKFLOW_PYTHON), "-m", "snakemake", "--snakefile", str(fixture / "rules/tad_staged.smk"),
        "--config", "manifest=" + str(manifest), "output_dir=" + str(root), "science_python=" + sys.executable,
        "--dry-run", "--cores", "1"], cwd=fixture, env=env, text=True, capture_output=True, timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "Fresh dry-run only" in result.stdout + result.stderr
    assert not marker.exists() and not (fixture / "results/executed.jsonl").exists()
    assert not (root / "prepare/manifest.json").exists() and not (root / "resume-checks").exists()


def test_fresh_actual_snakefile_execution_rejects_before_scientific_workers_without_receipt(workflow_case):
    fixture, manifest, root, env = workflow_case
    result = subprocess.run([str(WORKFLOW_PYTHON), "-m", "snakemake", "--snakefile", str(fixture / "rules/tad_staged.smk"),
        "--config", "manifest=" + str(manifest), "output_dir=" + str(root), "science_python=" + sys.executable,
        "--cores", "1"], cwd=fixture, env=env, text=True, capture_output=True, timeout=60)
    assert result.returncode != 0 and "resume preflight is required before execution" in result.stdout + result.stderr
    assert not (fixture / "results/executed.jsonl").exists()
    assert not (root / "prepare/manifest.json").exists() and not (root / "resume-checks").exists()


def test_fresh_actual_snakefile_no_hooks_rejects_without_receipt_before_workers(workflow_case):
    fixture, manifest, root, env = workflow_case
    result = subprocess.run([str(WORKFLOW_PYTHON), "-m", "snakemake", "--snakefile", str(fixture / "rules/tad_staged.smk"),
        "--config", "manifest=" + str(manifest), "output_dir=" + str(root), "science_python=" + sys.executable,
        "--no-hooks", "--cores", "1"], cwd=fixture, env=env, text=True, capture_output=True, timeout=60)
    assert result.returncode != 0 and "resume preflight is required" in result.stdout + result.stderr
    assert not (fixture / "results/executed.jsonl").exists()
    assert not (root / "prepare/manifest.json").exists() and not (root / "resume-checks").exists()


@pytest.mark.parametrize("damage", ["final", "paired", "completion", "settings"])
def test_actual_project_dag_repairs_exact_producer_and_preserves_unrelated_batches(workflow_case, damage):
    case = workflow_case
    fixture, manifest, root, env = case
    launch(case)
    expected_final = scientific_files(root)
    before = completed(root)
    unaffected = root / "build/HC04_A07-0000/manifest.json"
    unaffected_payload = json.loads(unaffected.read_text())
    unaffected_artifacts = {item["path"]: (Path(item["path"]).read_bytes(), Path(item["path"]).stat().st_mtime_ns)
                            for item in unaffected_payload["artifacts"]}
    offset = len(stages_since(case, 0))
    if damage == "final":
        (root / "collect/boundaries.bed").unlink()
        producer = root / "collect/manifest.json"
    elif damage == "paired":
        built = json.loads((root / "build/HC04_A06-0000/manifest.json").read_text())
        Path(built["result"]["items"][0]["counts"]).unlink()
        producer = root / "build/HC04_A06-0000/manifest.json"
    elif damage == "completion":
        producer = root / "gps-mmcp/HC04_A06-0000/manifest.json"
        producer.unlink()
    else:
        raw = json.loads(manifest.read_text())
        raw["settings"]["gamma_step"] = "0.02"
        Path(raw["settings_path"]).write_text(json.dumps(raw["settings"]))
        manifest.write_text(json.dumps(raw))
        producer = root / "prepare/manifest.json"
    check = launch(case)
    assert check["force_targets"] == [str(producer)]
    assert scientific_files(root) == expected_final
    executed = stages_since(case, offset)
    expected = {"final": {"collect"}, "paired": {"build-windows", "qc", "max-gamma", "gps-mmcp", "hsvm-order", "hsvm", "collect"},
                "completion": {"gps-mmcp", "hsvm-order", "hsvm", "collect"},
                "settings": {"prepare", "build-windows", "qc", "max-gamma", "gps-mmcp", "hsvm-order", "hsvm", "collect"}}[damage]
    assert {item["stage"] for item in executed} == expected
    if damage != "settings":
        after = completed(root)
        for name in ("build/HC04_A07-0000/manifest.json", "qc/HC04_A07/manifest.json",
                     "max-gamma/HC04_A07/manifest.json", "gps-mmcp/HC04_A07-0000/manifest.json"):
            assert after[name] == before[name]
        for path, evidence in unaffected_artifacts.items():
            assert (Path(path).read_bytes(), Path(path).stat().st_mtime_ns) == evidence
    offset = len(stages_since(case, 0))
    assert launch(case)["force_targets"] == [] and stages_since(case, offset) == []


def test_settings_changed_without_new_snapshot_cannot_silently_complete(workflow_case):
    case = workflow_case
    launch(case)
    fixture, manifest, root, env = case
    raw = json.loads(manifest.read_text())
    Path(raw["settings_path"]).write_text('{"processors":"1","gamma_step":"changed"}')
    result = subprocess.run([sys.executable, "-B", str(fixture / "scripts/tad_staged_cluster.py"), "launch",
        "--mode", "paired", "--manifest", str(manifest), "--output", str(root)],
        cwd=fixture, env=env, text=True, capture_output=True, timeout=180)
    assert result.returncode != 0
    assert not (root / "prepare/manifest.json").exists()
    assert "settings differ" in (root / "logs/prepare.log").read_text()
