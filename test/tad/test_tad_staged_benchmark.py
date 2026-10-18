"""Crop and experiment accounting tests; run on a compute node."""
from pathlib import Path
import sys

import cooler
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from benchmark_3dnetmod_staged import (allocated_core_hours, crop_mcool,
    elapsed_seconds, safe_output, execution_env, export_sources, REFERENCE_COMMIT, REPO,
    install_scientific_trace)


def tiny_mcool(tmp_path, order=("HC04_A06", "HC04_A07")):
    bins = pd.DataFrame({"chrom": [chrom for chrom in order for _ in range(4)],
                         "start": [0, 4000, 8000, 12000] * len(order),
                         "end": [4000, 8000, 12000, 16000] * len(order),
                         "weight": np.arange(1., 4. * len(order) + 1.)})
    # Selected bins 0,1,4,5; bin1 and bin5 have no stored contacts.
    pixels = pd.DataFrame({"bin1_id": [0, 0, 0, 3, 4, 4],
                           "bin2_id": [0, 3, 4, 7, 4, 7],
                           "count": np.array([11, 12, 13, 14, 15, 16], dtype=np.int32)})
    path = tmp_path / "source.mcool"
    uri = f"{path}::/resolutions/4000"
    cooler.create_cooler(uri, bins, pixels, ordered=True, dtypes={"count": np.int32})
    return uri


@pytest.mark.parametrize("order", [("HC04_A06", "HC04_A07"), ("HC04_A07", "HC04_A06")])
def test_crop_preserves_empty_bins_trans_diagonal_and_integer_counts(tmp_path, order):
    source = tiny_mcool(tmp_path, order)
    result = crop_mcool(source, tmp_path / "cropped.mcool",
        [("HC04_A06", 0, 8000), ("HC04_A07", 0, 8000)])
    cropped = cooler.Cooler(result["input_uri"])
    bins = cropped.bins()[:]
    pixels = cropped.pixels()[:]
    assert len(bins) == 4
    assert list(bins.chrom.astype(str)) == [order[0], order[0], order[1], order[1]]
    assert bins.start.tolist() == [0, 4000, 0, 4000]
    assert bins.end.tolist() == [4000, 8000, 4000, 8000]
    assert bins.weight.tolist() == [1., 2., 5., 6.]
    assert pixels[["bin1_id", "bin2_id"]].values.tolist() == [[0, 0], [0, 2], [2, 2]]
    assert pixels["count"].tolist() == [11, 13, 15]
    assert pixels["count"].dtype == np.dtype("int32")
    assert result["bin_mapping"] == [{"old": 0, "new": 0}, {"old": 1, "new": 1},
                                      {"old": 4, "new": 2}, {"old": 5, "new": 3}]
    assert result["balanced"] is False
    assert len(result["blocks"]) == 3
    assert result["blocks"][1]["pixels"] == 1


def test_crop_refuses_output_overwrite(tmp_path):
    source = tiny_mcool(tmp_path)
    target = tmp_path / "output.mcool"
    regions = [("HC04_A06", 0, 8000), ("HC04_A07", 0, 8000)]
    crop_mcool(source, target, regions)
    before = target.read_bytes()
    with pytest.raises(FileExistsError):
        crop_mcool(source, target, regions)
    assert target.read_bytes() == before


@pytest.mark.parametrize("end", [40000, 7000])
def test_crop_rejects_short_or_unaligned_source(tmp_path, end):
    source = tiny_mcool(tmp_path)
    with pytest.raises(ValueError):
        crop_mcool(source, tmp_path / "output.mcool", [("HC04_A06", 0, end)])
    assert not (tmp_path / "output.mcool").exists()


def test_allocated_cost_counts_parallel_jobs_without_summing_completion_time():
    jobs = [{"allocated_cpus": 4, "requested_cpus": 2, "start": 10., "end": 110.},
            {"allocated_cpus": 4, "requested_cpus": 4, "start": 10., "end": 110.},
            {"allocated_cpus": 1, "requested_cpus": 1, "start": 0., "end": 120.}]
    assert allocated_core_hours(jobs) == pytest.approx(920 / 3600)
    assert allocated_core_hours(jobs, field="requested_cpus") == pytest.approx(720 / 3600)
    assert elapsed_seconds({"first_submission": 0., "all_targets_finished": 120.}) == 120.


def test_old_account_is_never_a_writable_output():
    with pytest.raises(ValueError):
        safe_output("/share/home/xhhuang24/project/PanTE/new-result")


def test_runtime_paths_and_scientific_imports_are_isolated(tmp_path):
    env = execution_env(tmp_path / "reference", tmp_path / "run")
    assert env["PYTHONPATH"] == str(tmp_path / "reference")
    assert env["OPENBLAS_NUM_THREADS"] == "1"
    for key in ("TMPDIR", "MPLCONFIGDIR", "XDG_CACHE_HOME"):
        assert Path(env[key]).is_relative_to(tmp_path)


def test_reference_snapshot_is_git_original_and_candidate_provenance_is_separate(tmp_path):
    import hashlib
    import subprocess
    current = tmp_path / "current/scripts/python3_3dnetmod"
    current.mkdir(parents=True)
    (current / "genlouvain.py").write_text("# changed candidate marker\n")
    (current / "gen_louvain_100_seeds.txt").write_text("1\n2\n")
    snapshots = export_sources(tmp_path / "sources", current_root=tmp_path / "current")
    original = subprocess.check_output(["git", "show", REFERENCE_COMMIT + ":scripts/python3_3dnetmod/genlouvain.py"], cwd=REPO)
    assert (Path(snapshots["reference"]["path"]) / "genlouvain.py").read_bytes() == original
    assert snapshots["reference"]["sha256"]["genlouvain.py"] == hashlib.sha256(original).hexdigest()
    assert (Path(snapshots["current"]["path"]) / "genlouvain.py").read_text() == "# changed candidate marker\n"
    assert all(Path(name).suffix in (".py", ".txt") for name in snapshots["reference"]["sha256"])


def test_trace_records_seed_mapping_without_consuming_randomness(tmp_path, monkeypatch):
    import json
    code = tmp_path / "code"
    code.mkdir()
    path = code / "assign_communities_gen_louvain.py"
    source = (
        "def assign_sorted_communities_gen_louvain(A, P, num_part, resolution, seeds, seed_count):\n"
        "    ci = np.random.randint(1, 4, (num_part, len(A)))\n"
        "    q = np.arange(num_part, dtype=np.float64)\n"
        "    return ci, q, (seed_count + num_part) % len(seeds)\n"
    )
    path.write_text(source)
    namespace = {"np": np}
    exec(compile(source, str(path), "exec"), namespace)
    function = namespace["assign_sorted_communities_gen_louvain"]
    args = (np.eye(3), np.zeros((3, 3)), 2, 1.5, [11, 22, 33], 2)
    np.random.seed(77)
    original = function(*args)
    expected_state = np.random.get_state()
    np.random.seed(77)
    monkeypatch.setenv("PY3_CODEDIR", str(code))
    previous = sys.getprofile()
    try:
        install_scientific_trace(tmp_path / "science-trace")
        observed = function(*args)
    finally:
        sys.setprofile(previous)
    for left, right in zip(original[:2], observed[:2]):
        np.testing.assert_array_equal(left, right)
    actual_state = np.random.get_state()
    assert actual_state[0] == expected_state[0]
    np.testing.assert_array_equal(actual_state[1], expected_state[1])
    assert actual_state[2:] == expected_state[2:]
    indexes = list((tmp_path / "science-trace").glob("*.json"))
    assert len(indexes) == 1
    records = json.loads(indexes[0].read_text())["records"]
    assert records[0]["value"]["seeds"] == [11, 22, 33]
    assert records[0]["value"]["seed_start"] == 2
    assert records[0]["value"]["seed_end"] == 1
    assert records[0]["value"]["gamma"] == 1.5
    assert records[1]["kind"] == "exact" and records[2]["kind"] == "diagnostic"


def test_actual_trace_directory_with_json_and_npy_publishes_and_compares(tmp_path, monkeypatch):
    """Exercise the publication path that previously decoded .npy as JSON."""
    import json
    from benchmark_3dnetmod_staged import publish_scientific_inventory, compare_runs
    code = tmp_path / "code"
    code.mkdir()
    path = code / "assign_communities_gen_louvain.py"
    source = (
        "def assign_sorted_communities_gen_louvain(A, P, num_part, resolution, seeds, seed_count):\n"
        "    return np.ones((num_part, len(A))), np.arange(num_part, dtype=np.float64), 0\n"
    )
    namespace = {"np": np}
    exec(compile(source, str(path), "exec"), namespace)
    monkeypatch.setenv("PY3_CODEDIR", str(code))
    manifest = {"chrom_order": ["A06"], "sample": "s", "tags": ["tag"], "superregions": [],
                "regions": [["A06", 0, 8000]], "resolution": 4000, "signal": "raw", "validation_trace": True}
    arms = []
    for arm in ("R", "N"):
        output = tmp_path / arm
        previous = sys.getprofile()
        try:
            install_scientific_trace(output / "science-trace")
            namespace["assign_sorted_communities_gen_louvain"](np.eye(2), np.zeros((2, 2)), 2, 1.5, [11, 22], 0)
        finally:
            sys.setprofile(previous)
        final = output / "final"
        final.mkdir()
        for name in ("tads.bed", "tads.bedpe", "boundaries.bed"):
            (final / name).write_text("A06\t0\t4000\n")
        index = publish_scientific_inventory(output, manifest)
        payload = json.loads(index.read_text())
        assert any(row.get("format") == "npy" for row in payload["records"])
        assert list((output / "science-trace").glob("*.npy"))
        assert payload["coverage_contract"]["complete"] is False
        arms.append(output)
    assert compare_runs(*arms)["status"] == "EXACT_PASS"
    array = next((arms[1] / "science-trace").glob("*.Ci.npy"))
    array.unlink()
    with pytest.raises(ValueError, match="missing scientific artifact"):
        publish_scientific_inventory(arms[1], manifest)


def test_trace_early_filters_preserve_all_tiny_scientific_records_and_array_bytes(tmp_path, monkeypatch):
    import inspect
    import json
    import benchmark_3dnetmod_staged as bench
    code = tmp_path / "code"
    code.mkdir()
    monkeypatch.setenv("PY3_CODEDIR", str(code))
    science = '''
class Noise:
    def __init__(self):
        self.value = len([1, 2])
class MatrixMake:
    def __init__(self, start, stop, first, last, number, region, logged, stride, overlap, qnorm, final_start):
        Noise()
        self.Heatmap = np.eye(2, dtype=np.float64)
def genlouvain(A, P, seed):
    return np.array([1, 2], dtype=np.int64), np.float64(seed / 100)
def assign_sorted_communities_gen_louvain(A, P, num_part, resolution, seeds, seed_count):
    partitions, qualities = [], []
    for seed in seeds[:num_part]:
        ci, q = genlouvain(A, P, seed)
        partitions.append(ci)
        qualities.append(q)
    return np.asarray(partitions), np.asarray(qualities), seed_count + num_part
'''
    namespace = {"np": np}
    exec(compile(science, str(code / "fixture.py"), "exec"), namespace)
    # Reconstruct precisely the former gate ordering. The recording body is
    # shared byte-for-byte, so this compares before/after complete trace output.
    source = inspect.getsource(bench.install_scientific_trace)
    new_gate = '''        if event not in {"call", "return"}:
            return
        name = frame.f_code.co_name
        if name not in observed:
            return
        if name == "__init__" and type(frame.f_locals.get("self")).__name__ != "MatrixMake":
            return
        if Path(frame.f_code.co_filename).resolve().parent != code_dir:
            return
'''
    old_gate = '''        name = frame.f_code.co_name
        if name not in observed or Path(frame.f_code.co_filename).resolve().parent != code_dir:
            return
        if name == "__init__" and type(frame.f_locals.get("self")).__name__ != "MatrixMake":
            return
'''
    assert new_gate in source
    baseline_namespace = dict(bench.__dict__)
    exec(compile(source.replace(new_gate, old_gate), "baseline-trace.py", "exec"), baseline_namespace)
    snapshots = []
    for name, installer in (("before", baseline_namespace["install_scientific_trace"]), ("after", bench.install_scientific_trace)):
        directory = tmp_path / name
        previous = sys.getprofile()
        try:
            installer(directory)
            namespace["MatrixMake"](0, 1, 0, 1, 1, "HiCHC04_A06", False, 1, 0, False, 0)
            result = namespace["assign_sorted_communities_gen_louvain"](np.eye(2), np.zeros((2, 2)), 2, 0.1, [11, 22], 0)
        finally:
            sys.setprofile(previous)
        np.testing.assert_array_equal(result[0], [[1, 2], [1, 2]])
        payloads = {}
        for path in directory.glob("*.json"):
            payload = json.loads(path.read_text())
            for row in payload["records"]:
                if "path" in row:
                    row["path"] = Path(row["path"]).name
            payloads[path.name] = payload
        arrays = {path.name: path.read_bytes() for path in directory.glob("*.npy")}
        assert len(payloads) == 4 and len(arrays) == 7
        snapshots.append((payloads, arrays))
    assert snapshots[0] == snapshots[1]


def test_trace_rejected_c_events_and_foreign_init_never_resolve_paths(tmp_path, monkeypatch):
    from types import SimpleNamespace
    import benchmark_3dnetmod_staged as bench
    monkeypatch.setenv("PY3_CODEDIR", str(tmp_path))
    previous = sys.getprofile()
    try:
        profiler = bench.install_scientific_trace(tmp_path / "trace")
    finally:
        sys.setprofile(previous)
    calls = []
    def forbidden_path(value):
        calls.append(value)
        raise AssertionError("rejected profile event reached path resolution")
    monkeypatch.setattr(bench, "Path", forbidden_path)
    frame = SimpleNamespace(f_code=SimpleNamespace(co_name="calculate_modularity", co_filename="unused"), f_locals={})
    for event in ("c_call", "c_return", "c_exception"):
        profiler(frame, event, None)
    frame.f_code.co_name = "__init__"
    frame.f_locals = {"self": object()}
    for event in ("call", "return"):
        profiler(frame, event, None)
    assert calls == []


def test_original_planner_executes_frozen_process4_not_candidate(tmp_path):
    from benchmark_3dnetmod_staged import original_window_plan
    code = tmp_path / "original"
    code.mkdir()
    (code / "slice_genomic_coordinates_genomewide_majregv.py").write_text(
        "raise RuntimeError('module imports must never execute')\n"
        "def process4(element):\n"
        "    chrom = element[0]\n"
        "    data = MatrixMake('counts', 'bed', 1, 3, 1, 3, 1, 'HiC' + chrom, 'False', 2, 0, 'False', 0, 1)\n"
        "    data.save(chrom + '.1_tag_sample00001_heatmap.csv', 'counts', 'bed')\n"
        "    return chrom, 2\n")
    groups = original_window_plan(code, "HC04_A06", 3, {"overlap": "0", "stride": "2", "logged": "False"})
    assert [group["id"] for group in groups] == ["HC04_A06.1", "HC04_A06.2"]
    assert groups[0]["windows"][0]["number"] == 1
    assert groups[1]["windows"] == []


def identity_manifest():
    return {"science_python": sys.executable, "workflow_python": sys.executable,
            "runtimes": {"science": {"packages": {"numpy": "same"}}, "workflow": {"packages": {"snakemake": "same"}}},
            "source_hashes": {"reference": "source", "candidate": "source"}, "execution_hashes": {},
            "wrapper_hashes": {}, "settings_sha256": "settings", "input_hashes": {"mcool": "input"}, "config_sha256": "config"}


def test_identity_binds_effective_command_and_actual_runtimes(monkeypatch):
    import benchmark_3dnetmod_staged as bench
    manifest = identity_manifest()
    monkeypatch.setattr(bench, "runtime_info", lambda _, science=False: manifest["runtimes"]["science" if science else "workflow"])
    baseline = bench.execution_identity(manifest, [sys.executable, "validated", "{mode}"])
    assert baseline != bench.execution_identity(manifest, [sys.executable, "different-science", "{mode}"])
    monkeypatch.setattr(bench, "runtime_info", lambda _, science=False: {"packages": {"numpy": "changed"}})
    with pytest.raises(ValueError, match="runtime changed"):
        bench.execution_identity(manifest, [sys.executable, "validated", "{mode}"])


def test_only_explicit_scheduler_arguments_can_differ(monkeypatch):
    import benchmark_3dnetmod_staged as bench
    manifest = identity_manifest()
    monkeypatch.setattr(bench, "runtime_info", lambda _, science=False: manifest["runtimes"]["science" if science else "workflow"])
    manifest["scheduling_only_args"] = [["--executor", "cluster-generic"]]
    assert bench.execution_identity(manifest, [sys.executable]) == bench.execution_identity(manifest, [sys.executable, "--executor", "cluster-generic"])
    manifest["scheduling_only_args"] = [["--config", "different-settings"]]
    with pytest.raises(ValueError, match="scheduling-only"):
        bench.execution_identity(manifest, [sys.executable])


def passing_verification(experiment, identity):
    from benchmark_3dnetmod_staged import sha256
    return {"status": "EXACT_PASS", "instrumentation_complete": True,
            "experiment_sha256": sha256(experiment), "execution_identity": identity,
            "coverage_contracts": [{"complete": True, "required_tasks": ["science"], "original_plan": ["window"]}] * 2,
            "persistent_tasks": ["tads.bed", "tads.bedpe", "boundaries.bed", "coverage"]}


def test_cluster_compute_finalizer_requires_actual_arm_inventory(tmp_path, monkeypatch):
    from argparse import Namespace
    import benchmark_3dnetmod_staged as bench
    import tad_staged_cluster as cluster
    monkeypatch.setattr(cluster, "REPO", tmp_path)
    manifest = identity_manifest()
    experiment = tmp_path / "experiment.json"
    bench.write_json(experiment, manifest)
    identity = {"validated": True}
    bench.write_json(tmp_path / "comparison.json", passing_verification(experiment, identity))
    clone = tmp_path / "clone.json"
    bench.write_json(clone, manifest)
    output = tmp_path / "results/R1"
    output.mkdir(parents=True)
    monkeypatch.setattr(bench, "verify_frozen_sources", lambda _: None)
    monkeypatch.setattr(bench, "execution_identity", lambda *_: identity)
    monkeypatch.setattr(bench, "publish_scientific_inventory", lambda *_: None)
    monkeypatch.setattr(bench, "require_compute_node", lambda: None)
    evidence = tmp_path / "science-complete.json"
    with pytest.raises(FileNotFoundError, match="scientific.json"):
        cluster.compute_finalize(Namespace(command="finalize-arm", experiment=experiment,
            manifest=clone, output=output, evidence=evidence))
    assert not evidence.exists()


def test_public_cluster_cli_routes_only_to_login_orchestrator(tmp_path, monkeypatch):
    import benchmark_3dnetmod_staged as bench
    import tad_staged_cluster as cluster
    from test_tad_staged_cluster import controlled_receipt_fixture
    calls = []
    monkeypatch.setattr(cluster, "cli", lambda argv: calls.append(argv) or 0)
    experiment = tmp_path / "experiment.json"
    bench.write_json(experiment, identity_manifest())
    controlled_report = controlled_receipt_fixture(experiment, passing_verification(experiment, {"validated": True}))
    argv = ["cluster", "--experiment", str(experiment), "--controlled-report", str(controlled_report)]
    assert bench.cli(argv) == 0
    assert calls == [["run", "--experiment", str(experiment), "--controlled-report", str(controlled_report)]]
    with pytest.raises(ValueError, match="overrides are forbidden"):
        bench.cli([*argv, "--candidate-command", "different-launcher"])
    assert len(calls) == 1


def test_public_cluster_rejects_allocated_compute_controller(tmp_path, monkeypatch):
    import benchmark_3dnetmod_staged as bench
    import tad_staged_cluster as cluster
    from test_tad_staged_cluster import controlled_receipt_fixture
    monkeypatch.setattr(cluster.platform, "node", lambda: "compute-test")
    experiment = tmp_path / "experiment.json"
    bench.write_json(experiment, identity_manifest())
    controlled_report = controlled_receipt_fixture(experiment, passing_verification(experiment, {"validated": True}))
    with pytest.raises(RuntimeError, match="unallocated login"):
        bench.cli(["cluster", "--experiment", str(experiment), "--controlled-report", str(controlled_report)])


def test_internal_compute_cluster_route_has_been_removed(tmp_path):
    from argparse import Namespace
    from benchmark_3dnetmod_staged import run_experiment
    with pytest.raises(ValueError, match="login-node orchestrator"):
        run_experiment(Namespace(command="cluster", experiment=tmp_path / "absent.json", candidate_command=None))


def test_timing_different_launcher_stops_before_trial_creation(tmp_path, monkeypatch):
    import json
    from argparse import Namespace
    import benchmark_3dnetmod_staged as bench
    manifest = identity_manifest()
    experiment = tmp_path / "experiment.json"
    experiment.write_text(json.dumps(manifest))
    (tmp_path / "comparison.json").write_text(json.dumps(passing_verification(experiment, {"command": "verified"})))
    monkeypatch.setattr(bench, "verify_frozen_sources", lambda _: None)
    monkeypatch.setattr(bench, "execution_identity", lambda *_: {"command": "changed"})
    with pytest.raises(ValueError, match="identity changed"):
        bench.run_experiment(Namespace(command="paired", experiment=experiment, candidate_command=["changed"]))
    assert not (tmp_path / "paired").exists()


def test_inventory_requires_verified_full_persistent_set_and_real_final_files(tmp_path):
    import json
    from benchmark_3dnetmod_staged import require_scientific_inventory
    records = [{"task": name, "value": "same", "kind": "exact"} for name in ("tads.bed", "tads.bedpe", "boundaries.bed", "coverage")]
    (tmp_path / "scientific.json").write_text(json.dumps({"records": records}))
    with pytest.raises(ValueError, match="coverage differs"):
        require_scientific_inventory(tmp_path, approved={"persistent_tasks": [row["task"] for row in records] + [["preprocess", "missing-window"]]})
    records[0] = {"task": "tads.bed", "path": "missing.bed", "format": "bytes", "kind": "exact"}
    (tmp_path / "scientific.json").write_text(json.dumps({"records": records}))
    with pytest.raises(ValueError, match="missing scientific artifact"):
        require_scientific_inventory(tmp_path)


def test_report_is_read_only_and_explicit_output_preserves_evidence(tmp_path):
    import json
    from benchmark_3dnetmod_staged import report_experiment
    experiment = tmp_path / "experiment.json"
    experiment.write_text("{}")
    existing = tmp_path / "report.json"
    existing.write_text("original evidence")
    assert report_experiment(experiment)["performance_status"] == "INVALID_OR_INCOMPLETE"
    assert existing.read_text() == "original evidence"
    with pytest.raises(FileExistsError):
        report_experiment(experiment, existing)
    with pytest.raises(ValueError, match="output must be"):
        report_experiment("/share/home/xhhuang24/project/PanTE/experiment.json")
    with pytest.raises(FileNotFoundError):
        report_experiment(tmp_path / "absent-experiment.json")
    saved = tmp_path / "report-v2.json"
    report_experiment(experiment, saved)
    assert json.loads(saved.read_text())["performance_status"] == "INVALID_OR_INCOMPLETE"


@pytest.mark.parametrize("mode", ["paired", "cluster"])
def test_failed_last_pair_with_all_measurements_never_reports_accepted_speedup(tmp_path, mode):
    import json
    import benchmark_3dnetmod_staged as bench
    experiment = tmp_path / "experiment.json"
    experiment.write_text("{}")
    identity = {"launcher": "validated"}
    bench.write_json(tmp_path / "comparison.json", passing_verification(experiment, identity))
    for arm in ("R", "N"):
        for index in (1, 2, 3):
            measurement = {"arm": arm, "repeat": index, "wall_seconds": 20 if arm == "R" else 10,
                           "allocated_core_hours": 1}
            if mode == "paired":
                bench.write_json(tmp_path / "timings" / f"{arm}{index}.json", measurement)
            else:
                measurement.update(jobs=[{"allocated_cpus": 1, "requested_cpus": 1, "start": 0, "end": measurement["wall_seconds"]}], first_submission=0, all_targets_finished=measurement["wall_seconds"])
                bench.write_json(tmp_path / "cluster" / f"{arm}{index}" / "resources.json", measurement)
    for index in (1, 2, 3):
        comparison = {"repeat": index, "status": "FAIL" if index == 3 else "EXACT_PASS",
                      "persistent_coverage_complete": True, "execution_identity": identity}
        path = tmp_path / f"paired-comparison-{index}.json" if mode == "paired" else tmp_path / "cluster" / f"comparison-{index}.json"
        bench.write_json(path, comparison)
    report = bench.report_experiment(experiment)
    assert report["performance_status"] == "INVALID_OR_INCOMPLETE"
    assert not report[mode + "_valid"]
    assert not any("speedup" in key for key in report)
    assert report[mode + "_comparisons"][-1]["status"] == "FAIL"
    assert len(report["runs" if mode == "paired" else "cluster_runs"]) == 6


def test_third_python_or_changed_path_launcher_cannot_reuse_identity(tmp_path, monkeypatch):
    import benchmark_3dnetmod_staged as bench
    manifest = identity_manifest()
    monkeypatch.setattr(bench, "runtime_info", lambda _, science=False: manifest["runtimes"]["science" if science else "workflow"])
    other = tmp_path / "python-other"
    other.symlink_to(sys.executable)
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(ValueError, match="not an approved"):
        bench.execution_identity(manifest, ["python-other", "different.py"])
    with pytest.raises(ValueError, match="unavailable"):
        bench.execution_identity(manifest, ["missing-launcher"])


def test_runtime_probe_preserves_requested_virtualenv_symlink(tmp_path, monkeypatch):
    import json
    import benchmark_3dnetmod_staged as bench
    python = tmp_path / "env/bin/python"
    python.parent.mkdir(parents=True)
    python.symlink_to(sys.executable)
    observed = []
    def probe(command, **kwargs):
        observed.append(command[0])
        return json.dumps({"executable": command[0], "packages": {}})
    monkeypatch.setattr(bench.subprocess, "check_output", probe)
    assert bench.runtime_info(python)["executable"] == str(python)
    assert observed == [str(python)]


def test_inline_final_names_do_not_replace_actual_final_targets(tmp_path):
    import json
    import benchmark_3dnetmod_staged as bench
    records = [{"task": name, "kind": "exact", "value": "not a file"} for name in
               ("tads.bed", "tads.bedpe", "boundaries.bed", "coverage")]
    (tmp_path / "scientific.json").write_text(json.dumps({"records": records}))
    with pytest.raises(ValueError, match="real hashed files"):
        bench.require_scientific_inventory(tmp_path)


@pytest.mark.parametrize("target", ["tads.bed", "tads.bedpe", "boundaries.bed"])
@pytest.mark.parametrize("fault", ["mixed-missing", "mixed-existing", "corrupted"])
def test_final_file_hashes_cannot_be_bypassed_with_inline_values(tmp_path, target, fault):
    import benchmark_3dnetmod_staged as bench
    records = []
    for name in ("tads.bed", "tads.bedpe", "boundaries.bed"):
        path = tmp_path / name
        path.write_text("A06\t0\t4000\n")
        records.append({"task": name, "kind": "exact", "path": str(path), "format": "bytes", "sha256": bench.sha256(path)})
    row = next(row for row in records if row["task"] == target)
    if fault.startswith("mixed"):
        row["value"] = "same"
        if fault == "mixed-missing":
            row["path"] = str(tmp_path / "missing" / target)
    else:
        (tmp_path / target).write_text("A06\t4000\t8000\n")
    records.append({"task": "coverage", "kind": "exact", "value": {"planned": "complete"}})
    bench.write_json(tmp_path / "scientific.json", {"records": records})
    with pytest.raises(ValueError, match="mix inline|hash changed"):
        bench.require_scientific_inventory(tmp_path)


def test_reference_wrapper_contents_are_bound_to_approved_identity(monkeypatch):
    import benchmark_3dnetmod_staged as bench
    manifest = identity_manifest()
    monkeypatch.setattr(bench, "runtime_info", lambda _, science=False: manifest["runtimes"]["science" if science else "workflow"])
    before = bench.execution_identity(manifest, [sys.executable, "candidate.py"])
    original_hash = bench.sha256
    monkeypatch.setattr(bench, "sha256", lambda path: "changed-reference-wrapper" if Path(path).resolve() == Path(bench.__file__).resolve() else original_hash(path))
    after = bench.execution_identity(manifest, [sys.executable, "candidate.py"])
    assert before["launcher_files"] == after["launcher_files"]
    assert before != after
    assert before["reference_launcher_files"] != after["reference_launcher_files"]


def test_reference_cluster_runtime_cannot_differ_from_verified_original(monkeypatch):
    import benchmark_3dnetmod_staged as bench
    manifest = identity_manifest()
    manifest["reference_cluster_command"] = ["different-python", "different-science.py", "{manifest}", "{output}"]
    monkeypatch.setattr(bench, "runtime_info", lambda _, science=False: manifest["runtimes"]["science" if science else "workflow"])
    with pytest.raises(ValueError, match="reference cluster launcher"):
        bench.execution_identity(manifest, [sys.executable, "candidate.py"])


def test_every_trial_rechecks_identity_before_measured_work(tmp_path, monkeypatch):
    import json
    from argparse import Namespace
    import benchmark_3dnetmod_staged as bench
    manifest = identity_manifest()
    experiment = tmp_path / "experiment.json"
    experiment.write_text(json.dumps(manifest))
    identity = {"command": "verified"}
    bench.write_json(tmp_path / "comparison.json", passing_verification(experiment, identity))
    monkeypatch.setattr(bench, "verify_frozen_sources", lambda _: None)
    observed = iter([identity, {"command": "changed-before-first-trial"}])
    monkeypatch.setattr(bench, "execution_identity", lambda *_: next(observed))
    measured = []
    monkeypatch.setattr(bench, "measured_run", lambda *_: measured.append(True))
    with pytest.raises(ValueError, match="changed during experiment"):
        bench.run_experiment(Namespace(command="paired", experiment=experiment, candidate_command=[sys.executable]))
    assert not measured
    assert not (tmp_path / "paired/R1").exists()


def test_incomplete_coverage_manifest_is_reported_not_a_keyerror():
    from benchmark_3dnetmod_staged import scientific_coverage
    coverage = scientific_coverage([], {"chrom_order": ["A06"], "sample": "s", "tags": ["tag"], "superregions": []})
    assert not coverage["complete"]
    assert "missing scientific settings for coverage contract" in coverage["errors"]


def test_login_cluster_stops_before_next_arm_when_science_proof_is_missing(tmp_path, monkeypatch):
    from argparse import Namespace
    import benchmark_3dnetmod_staged as bench
    import tad_staged_cluster as cluster
    from test_tad_staged_cluster import controlled_receipt_fixture, observation_project_fixture
    observation_project_fixture(tmp_path, monkeypatch)
    monkeypatch.setattr(cluster, "REPO", tmp_path)
    monkeypatch.setattr(cluster.platform, "node", lambda: "cli-test")
    monkeypatch.setattr(cluster, "static_preflight", lambda _: None)
    monkeypatch.setattr(cluster, "runtime_env", lambda *_: {})
    template = [str(tmp_path / "scripts/run_tad_staged_benchmark.sh"), "{mode}", "{manifest}", "{output}"]
    manifest = identity_manifest()
    manifest["candidate_command"] = template
    experiment = tmp_path / "results/experiment/experiment.json"
    bench.write_json(experiment, manifest)
    identity = {"scientific_template": template}
    bench.write_json(experiment.parent / "comparison.json", passing_verification(experiment, identity))
    controlled_report = controlled_receipt_fixture(experiment, passing_verification(experiment, identity))
    submitted = []
    jobs = {}
    def submit(command, cpus, control, logs, **kwargs):
        submitted.append((command, cpus))
        if "preflight" in command:
            from datetime import datetime, timezone
            evidence = Path(command[command.index("--evidence") + 1])
            bench.write_json(evidence, {"status": "EXECUTION_IDENTITY_PASS", "execution_identity": identity,
                "experiment_sha256": bench.sha256(experiment), "recorded_utc": datetime.now(timezone.utc).isoformat()})
        job_id = str(len(submitted))
        jobs[job_id] = {"jobId": job_id, "state": "SUCCEEDED", "cpus": cpus,
                        "start": int(job_id) * 10, "end": int(job_id) * 10 + 1}
        control.mkdir(parents=True, exist_ok=True)
        (control / "job.sh").write_text(cluster.shell_script(command, kwargs.get("env", {})))
        bench.write_json(control / "job.json", {"job_id": job_id})
        return job_id
    monkeypatch.setattr(cluster, "submit_job", submit)
    monkeypatch.setattr(cluster, "wait_for_job", lambda job_id, **kwargs: jobs[job_id])
    def resource(job, *, role, **kwargs):
        return {"job_id": job["jobId"], "role": role, "allocated_cpus": job["cpus"],
                "requested_cpus": job["cpus"], "start": job["start"], "end": job["end"], "raw_scheduler": job}
    def resources(arm, repeat, job, logs):
        return {"arm": arm, "repeat": repeat, "first_submission": 1, "all_targets_finished": 2,
                "jobs": [resource(job, role="reference")], "observations": [], "submission_ledger": None}
    monkeypatch.setattr(cluster, "collect_arm_resources", resources)
    monkeypatch.setattr(cluster, "resource_record", resource)
    with pytest.raises(FileNotFoundError, match="science-complete.json"):
        cluster.orchestrate(Namespace(experiment=experiment, controlled_report=controlled_report, poll_seconds=1, timeout_seconds=10))
    assert [cpus for command, cpus in submitted] == [1, 20, 1]
    assert (experiment.parent / "cluster/R1/resources.json").is_file()
    assert not (experiment.parent / "cluster/N1").exists()


# ---------------------------------------------------------------------------
# Task 3: the manifest is built from configuration alone, so a whole-genome
# input needs no crop and no genome shape is assumed anywhere in code.
# ---------------------------------------------------------------------------
def whole_genome_config(tmp_path, **overrides):
    import yaml
    value = {"base_config": "config/config-yjwang25.yaml",
             "sample": "X", "signal": "raw", "resolution": 4000, "whole_genome": True,
             "source_uri": "PLACEHOLDER::/resolutions/4000",
             "total_cpus": 37, "controller_cpus": 1, "batch_cpus": 36, "batch_size": 10**6}
    value.update(overrides)
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text(yaml.safe_dump(value))
    return cfg


def test_prepare_accepts_whole_genome_without_crop(tmp_path, monkeypatch):
    import benchmark_3dnetmod_staged as bench
    import tad_staged_cluster as cluster
    monkeypatch.setattr(cluster, "TOTAL_CPU_BUDGET", 37)
    monkeypatch.setattr(cluster, "CONTROLLER_CPUS", 1)
    manifest = bench.prepare_manifest_only(whole_genome_config(tmp_path))
    # The source URI is consumed verbatim: nothing was cropped or written.
    assert manifest["input_uri"] == "PLACEHOLDER::/resolutions/4000"
    assert "input_provenance" not in manifest or manifest["input_provenance"] is None
    assert manifest["whole_genome"] is True
    assert manifest["batch_cpus"] == 36 and manifest["batch_size"] == 10**6
    assert not (tmp_path / "inputs").exists()


def test_prepare_does_not_assume_a_genome_size(tmp_path, monkeypatch):
    import benchmark_3dnetmod_staged as bench
    import tad_staged_cluster as cluster
    monkeypatch.setattr(cluster, "TOTAL_CPU_BUDGET", 37)
    monkeypatch.setattr(cluster, "CONTROLLER_CPUS", 1)
    # Three chromosomes of an arbitrary size and naming: the shape comes from
    # the mcool, not from any config key, and no region list is written. The
    # count is 3 rather than the fixture's old 2, so a hardcoded value cannot pass.
    source = tiny_mcool(tmp_path, order=("scaffold_1", "scaffold_2", "scaffold_3"))
    manifest = bench.prepare_manifest_only(whole_genome_config(tmp_path, source_uri=source))
    assert manifest["chrom_order"] == ["scaffold_1", "scaffold_2", "scaffold_3"]
    assert manifest["input_identity"]["n_chroms"] == 3
    assert "regions" not in manifest


@pytest.mark.parametrize("branch", ["region", "whole_genome"])
def test_prepare_rejects_batch_cpus_outside_the_worker_budget(tmp_path, monkeypatch, branch):
    import benchmark_3dnetmod_staged as bench
    import tad_staged_cluster as cluster
    import yaml
    monkeypatch.setattr(cluster, "TOTAL_CPU_BUDGET", 37)
    monkeypatch.setattr(cluster, "CONTROLLER_CPUS", 1)
    base = {"base_config": "config/config-yjwang25.yaml",
            "sample": "X", "signal": "raw", "resolution": 4000,
            "total_cpus": 37, "controller_cpus": 1, "batch_size": 10**6}
    if branch == "region":
        base["regions"] = [["scaffold_1", 0, 16000]]
    else:
        base.update(whole_genome=True, source_uri="PLACEHOLDER::/resolutions/4000")
    # 37 workers would over-subscribe the 36 the budget leaves for the R arm.
    for value, expected in ((37, "batch_cpus=37"), (0, "batch_cpus=0")):
        cfg = tmp_path / f"{branch}-{value}.yaml"
        cfg.write_text(yaml.safe_dump(dict(base, batch_cpus=value)))
        with pytest.raises(ValueError) as error:
            bench.prepare_manifest_only(cfg)
        assert expected in str(error.value)
    # A quoted YAML string must keep the useful message, not raise TypeError.
    cfg = tmp_path / f"{branch}-quoted.yaml"
    cfg.write_text(yaml.safe_dump(dict(base, batch_cpus="36")))
    with pytest.raises(ValueError, match="batch_cpus='36' must be an integer"):
        bench.prepare_manifest_only(cfg)


# ---------------------------------------------------------------------------
# Task 4: the R arm runs the frozen original sources in STAGES order, on the
# configured processor count, with no crop anywhere in the whole-genome path.
# ---------------------------------------------------------------------------
def reference_manifest(tmp_path):
    return {"schema_version": 1, "whole_genome": True, "sample": "X", "signal": "raw",
            "resolution": 4000, "chrom_order": ["scaffold_1"],
            "code_dir": str(tmp_path / "cand"), "reference_code_dir": str(tmp_path / "ref"),
            "settings_path": str(tmp_path / "s.txt"), "science_python": "/usr/bin/python3",
            "batch_cpus": 36, "batch_size": 10**6,
            "input_uri": "unused::/resolutions/4000",
            "settings": {"bed_file": "X.bed", "counts_file_1": "X.raw.interactions"}}


def test_reference_stage_commands_are_pure_and_ordered(tmp_path):
    import benchmark_3dnetmod_staged as bench
    settings = tmp_path / "settings.txt"
    commands = bench.reference_stage_commands(reference_manifest(tmp_path), settings)
    # No cooler, no output directory and no compute node were needed.
    assert [Path(command[1]).name for command in commands] == list(bench.STAGES)
    assert all(command[1].startswith(str(tmp_path / "ref")) for command in commands)
    assert all(command[2] == str(settings) for command in commands)
    assert [command[0] for command in commands] == ["/usr/bin/python3"] * 3


def test_reference_runs_frozen_original_with_configured_processors(tmp_path, monkeypatch):
    import benchmark_3dnetmod_staged as bench
    executed = []
    monkeypatch.setattr(bench, "require_compute_node", lambda: None)
    monkeypatch.setattr(bench, "_run_command",
                        lambda command, cwd, env, log, **kw: executed.append((command, log)))

    # A spy, not an equality re-check: re-deriving the expectation from the same
    # helper would pass even if run_reference kept its own inline copy of the
    # commands. Only a call through the helper proves delegation.
    delegations = []
    real_commands = bench.reference_stage_commands

    def spy_then_delegate(*args, **kwargs):
        delegations.append(args)
        return real_commands(*args, **kwargs)

    monkeypatch.setattr(bench, "reference_stage_commands", spy_then_delegate)
    # The final-output helpers are imported inside run_reference, so patch the
    # modules they come from; the module-level inventory call is patched here.
    import run_3dnetmod
    import tad_boundaries
    monkeypatch.setattr(bench, "publish_scientific_inventory", lambda *_, **__: None)
    monkeypatch.setattr(run_3dnetmod, "collect_final_calls", lambda *_, **__: None)
    monkeypatch.setattr(tad_boundaries, "read_tads", lambda *_, **__: [])
    monkeypatch.setattr(tad_boundaries, "boundaries_from_tads", lambda *_, **__: [])
    monkeypatch.setattr(tad_boundaries, "merge_intervals", lambda *_, **__: [])
    monkeypatch.setattr(tad_boundaries, "write_resolution_boundaries", lambda *_, **__: None)

    class FakeCooler:
        chromsizes = pd.Series({"scaffold_1": 16000})

        def extent(self, chrom):
            return (0, 16000)

    monkeypatch.setattr(cooler, "Cooler", lambda *_, **__: FakeCooler())
    monkeypatch.setattr("tad_from_mcool.write_bed_from_bins", lambda *_, **__: 0)
    monkeypatch.setattr("tad_from_mcool.write_interactions", lambda *_, **__: None)
    monkeypatch.setattr("tad_from_mcool.iter_pixels_as_triples", lambda *_, **__: [])

    names = ["3DNetMod_preprocess.py.log", "3DNetMod_GPS_MMCP.py.log", "3DNetMod_HSVM.py.log"]
    manifest = reference_manifest(tmp_path)
    out = tmp_path / "out"
    (tmp_path / "s.txt").write_text("processors\t36\n")
    bench.run_reference(manifest, out)

    # Exactly one delegation, with the arguments run_reference actually has.
    assert delegations == [(manifest, out / "settings.txt", out, False)]
    commands = [command for command, _ in executed]
    stages = [Path(command[1]).name for command in commands]
    assert stages == ["3DNetMod_preprocess.py", "3DNetMod_GPS_MMCP.py", "3DNetMod_HSVM.py"]
    assert all(command[1].startswith(str(tmp_path / "ref")) for command in commands)
    assert [Path(log).name for _, log in executed] == names
    # The settings file is copied verbatim: the R arm sees the configured count.
    assert (out / "settings.txt").read_text() == "processors\t36\n"

    # Instrumentation is where the log name stops coinciding with the command
    # path: every driver is this runner file, so a log derived from command[1]
    # would collapse three logs into one name. Stage-derived names keep them
    # distinct, in STAGES order.
    executed.clear()
    delegations.clear()
    traced = tmp_path / "traced"
    bench.run_reference(dict(manifest, experiment_path=str(tmp_path / "exp")), traced, instrumentation=True)
    assert delegations == [(dict(manifest, experiment_path=str(tmp_path / "exp")),
                            traced / "settings.txt", traced, True)]
    assert [Path(log).name for _, log in executed] == names
    assert [Path(command[1]).name for command, _ in executed] == [Path(bench.__file__).name] * 3


def test_prepare_still_rejects_a_config_outside_the_cpu_budget(tmp_path, monkeypatch):
    import benchmark_3dnetmod_staged as bench
    import tad_staged_cluster as cluster
    monkeypatch.setattr(cluster, "TOTAL_CPU_BUDGET", 20)
    monkeypatch.setattr(cluster, "CONTROLLER_CPUS", 1)
    with pytest.raises(ValueError, match="must match the 20-CPU budget"):
        bench.prepare_manifest_only(whole_genome_config(tmp_path))


# ---------------------------------------------------------------------------
# Task 5: the verify run keeps the complete comparison.json at its old path and
# additionally writes a per-chromosome shard view beside it.
# ---------------------------------------------------------------------------
def stub_verify_run(tmp_path, monkeypatch, records, chrom_order):
    """Run verify against stub inventories; returns (experiment, bench, Namespace)."""
    import json
    from argparse import Namespace
    import benchmark_3dnetmod_staged as bench
    manifest = {**identity_manifest(), "chrom_order": chrom_order,
                "code_dir": str(tmp_path / "cand"), "reference_code_dir": str(tmp_path / "ref"),
                "settings": {"gamma_step": "0.1"}, "sample": "X",
                "tags": ["tag", "gps", "mmcp", "hsvm"]}
    experiment = tmp_path / "results/experiment/experiment.json"
    bench.write_json(experiment, manifest)
    identity = {"scientific_template": [sys.executable]}

    monkeypatch.setattr(bench, "verify_frozen_sources", lambda _: None)
    monkeypatch.setattr(bench, "execution_identity", lambda *_: identity)
    def fake_run(command, cwd, env, log, **kwargs):
        # Both the arm directories and their inventories are what the
        # comparison reads, so the stub writes the real record shape.
        for arm in ("R1", "N1"):
            output = tmp_path / "results/experiment/verify" / arm
            output.mkdir(parents=True, exist_ok=True)
            bench.write_json(output / "scientific.json", {"schema_version": 2, "records": records})
    monkeypatch.setattr(bench, "_run_command", fake_run)
    monkeypatch.setattr(bench, "execution_env", lambda *_, **__: {})
    monkeypatch.setattr(bench, "publish_scientific_inventory", lambda *_, **__: None)
    monkeypatch.setattr(bench, "require_scientific_inventory",
                        lambda *_, **__: {"records": records,
                                          "science_runtimes": [manifest["runtimes"]["science"]]})
    monkeypatch.setattr(bench, "scientific_coverage", lambda *_, **__: {
        "complete": True, "required_tasks": ["task"], "original_plan": ["window"]})

    bench.run_experiment(Namespace(command="verify", experiment=experiment, candidate_command=None))
    return experiment, bench


def test_verify_writes_shards_alongside_the_complete_comparison(tmp_path, monkeypatch):
    import json
    from test_tad_staged_comparison import sharded_arm
    experiment, bench = stub_verify_run(
        tmp_path, monkeypatch, sharded_arm("HC04_A06", "HC04_A07"), ["HC04_A06", "HC04_A07"])

    root = experiment.parent
    comparison = json.loads((root / "comparison.json").read_text())
    # Every field the gates read stays in the aggregate; per-task detail moves to
    # the shards, because at whole-genome scale it is ~26 GB (spec 5A).
    count = len(sharded_arm("HC04_A06", "HC04_A07"))
    assert comparison["status"] == "EXACT_PASS"
    assert comparison["reference_tasks"] == count
    assert comparison["candidate_tasks"] == count
    assert comparison["comparison_count"] == count
    assert "comparisons" not in comparison
    assert "numeric_errors" not in comparison
    assert comparison["detail_location"] == str(root / "shards")
    assert comparison["shard_summary"]["status"] == "EXACT_PASS"
    assert comparison["shard_summary"]["total_reference_tasks"] == count
    assert (root / "shards" / "comparison-HC04_A06.json").is_file()
    assert (root / "shards" / "comparison-HC04_A07.json").is_file()
    assert (root / "shards" / "comparison-global.json").is_file()
    summary = json.loads((root / "shards" / "comparison-summary.json").read_text())
    assert sorted(summary["shards"]) == ["HC04_A06", "HC04_A07", "global"]
    # Still readable by the report path that consumes comparison.json.
    assert bench.report_experiment(experiment)["comparison"]["status"] == "EXACT_PASS"


def test_a_failing_shard_is_persisted_as_a_failing_aggregate(tmp_path, monkeypatch):
    import json
    from test_tad_staged_comparison import sharded_arm
    # HC04_A07 is planned but this inventory only carries HC04_A06 and the
    # global products, so its shard is MISSING and the run must not survive
    # with a green comparison.json on disk.
    with pytest.raises(ValueError, match="sharded comparison failed"):
        stub_verify_run(tmp_path, monkeypatch, sharded_arm("HC04_A06"), ["HC04_A06", "HC04_A07"])
    import benchmark_3dnetmod_staged as bench
    experiment = tmp_path / "results/experiment/experiment.json"

    root = experiment.parent
    comparison = json.loads((root / "comparison.json").read_text())
    # The summary rolls the missing chromosome up to FAIL, and the aggregate
    # agrees with it, so nothing downstream can read this file as an approval.
    assert comparison["shard_summary"]["status"] == "FAIL"
    summary = json.loads((root / "shards" / "comparison-summary.json").read_text())
    assert summary["shards"]["HC04_A07"]["status"] == "MISSING"
    assert comparison["status"] == "FAIL"
    assert comparison["first_divergence"] == {
        "reason": "a per-chromosome shard failed", "task": "HC04_A07"}
    # The failing run still leaves evidence rather than nothing.
    assert (root / "shards" / "comparison-HC04_A07.json").is_file()
    assert bench.report_experiment(experiment)["comparison"]["status"] == "FAIL"
