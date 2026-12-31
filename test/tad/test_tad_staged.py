"""Stage contracts; scientific integration runs belong on compute nodes."""
import ast
import importlib.util
import json
import os
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("staged", ROOT / "scripts/run_3dnetmod_staged.py")
staged = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = staged
SPEC.loader.exec_module(staged)


def test_manifest_rejects_missing_and_modified_artifacts(tmp_path):
    output = tmp_path / "result.txt"
    with pytest.raises(ValueError):
        staged.publish_manifest(tmp_path / "manifest.json", {"artifacts": []})
    output.write_text("a")
    item = staged.artifact(output)
    path = tmp_path / "manifest.json"
    staged.publish_manifest(path, {"artifacts": [item]})
    staged.verify_manifest(path)
    output.write_text("b")
    with pytest.raises(ValueError, match="hash"):
        staged.verify_manifest(path)


def test_manifest_does_not_publish_missing_upstream(tmp_path):
    with pytest.raises(ValueError):
        staged.publish_manifest(tmp_path / "manifest.json", {
            "artifacts": [{"path": str(tmp_path / "absent"), "sha256": "x"}]
        })
    assert not (tmp_path / "manifest.json").exists()


def test_partition_batch_validation_and_underscored_chromosomes():
    run = {"chrom_order": ["HC04_A06", "HC04_A07"],
           "superregions": [{"id": "HC04_A06.1", "chrom": "HC04_A06"}],
           "batches": [{"id": "b1", "chrom": "HC04_A06", "superregions": ["HC04_A06.1"], "cpus": 1}]}
    staged.validate_plan(run)
    run["batches"].append(dict(run["batches"][0], id="b2"))
    with pytest.raises(ValueError, match="exactly once"):
        staged.validate_plan(run)


def test_cpu_change_does_not_change_scientific_fingerprint():
    data = {"settings": {"processors": "1", "gamma_step": "0.01"},
            "batches": [{"id": "a", "cpus": 1}], "total_cpus": 20}
    original = staged.scientific_fingerprint(data)
    data["settings"]["processors"] = "4"
    data["batches"][0]["cpus"] = 4
    assert staged.scientific_fingerprint(data) == original
    data["settings"]["gamma_step"] = "0.02"
    assert staged.scientific_fingerprint(data) != original


def test_hsvm_global_rotation_preserves_original_even_nonempty():
    # Extract only the pure helper so the login-node/static test does not import NumPy.
    source = ROOT / "scripts/staged_backend/python3_3dnetmod/3DNetMod_HSVM.py"
    tree = ast.parse(source.read_text())
    function = next(node for node in tree.body if isinstance(node, ast.FunctionDef)
                    and node.name == "ordered_community_files")
    namespace = {}
    exec(compile(ast.Module(body=[function], type_ignores=[]), str(source), "exec"), namespace)
    order = namespace["ordered_community_files"]
    lengths = {"a": 4, "b": 4, "c": 1}
    assert order(["b", "a"], lengths.__getitem__) == ["b", "a"]
    assert order(["c", "a", "b"], lengths.__getitem__) == ["b", "c", "a"]
    assert order([], lengths.__getitem__) == []


def test_rejects_invalid_stage_before_input_reads(tmp_path):
    with pytest.raises(ValueError):
        staged.run_stage("invalid", tmp_path / "absent", tmp_path, 1)
    with pytest.raises(ValueError):
        staged.run_stage("prepare", tmp_path / "absent", tmp_path, 0)


def test_login_resume_preflight_refuses_before_reading_scientific_inputs(tmp_path, monkeypatch):
    monkeypatch.setattr(staged.platform, "node", lambda: "cli-ARM-01")
    with pytest.raises(RuntimeError, match="compute node"):
        staged.plan_resume(tmp_path / "absent.json", tmp_path / "run")


@pytest.mark.parametrize("entry", staged.STAGES + ("worker-spec",))
def test_direct_scientific_stage_and_worker_cli_reject_login_before_input_reads(tmp_path, monkeypatch, entry):
    monkeypatch.setattr(staged.platform, "node", lambda: "cli-ARM-01")
    missing = tmp_path / "absent.json"
    output = tmp_path / "run"
    if entry == "worker-spec":
        args = ["--worker-spec", str(missing)]
    else:
        with pytest.raises(RuntimeError, match="compute node"):
            staged.run_stage(entry, missing, output, 1)
        args = ["--stage", entry, "--manifest", str(missing), "--output-dir", str(output)]
    with pytest.raises(RuntimeError, match="compute node"):
        staged.cli(args)
    assert not output.exists()


def test_seed_trace_wrapper_has_no_random_calls():
    tree = ast.parse((ROOT / "scripts/run_3dnetmod_staged.py").read_text())
    function = next(node for node in tree.body if isinstance(node, ast.FunctionDef)
                    and node.name == "install_validation_trace")
    calls = [ast.unparse(node.func) for node in ast.walk(function) if isinstance(node, ast.Call)]
    assert not any("random" in name or "seed(" in name for name in calls)


def test_manifest_recursive_verification(tmp_path):
    value = tmp_path / "upstream.txt"
    value.write_text("initial")
    upstream = tmp_path / "upstream.json"
    staged.publish_manifest(upstream, {"artifacts": [staged.artifact(value)]})
    downstream = tmp_path / "downstream.json"
    result = tmp_path / "result.txt"
    result.write_text("ok")
    staged.publish_manifest(downstream, {"artifacts": [staged.artifact(result)],
                                      "upstream": [staged.artifact(upstream)]})
    value.write_text("changed")
    with pytest.raises(ValueError):
        staged.verify_manifest(downstream)


def test_partition_requires_both_paired_files(tmp_path):
    run = {"sample": "S", "tags": ["P", "G", "M", "H"],
           "superregions": [{"id": "HC04_A06.1", "chrom": "HC04_A06", "windows": [{}]}]}
    bed = tmp_path / "HC04_A06.1_S_Pfinal.bed"
    bed.write_text("bed")
    item = {"id": "HC04_A06.1", "chrom": "HC04_A06", "status": "built", "bed": str(bed)}
    with pytest.raises(ValueError, match="paired"):
        staged.validate_build_items([item], run, [staged.artifact(bed)])
    item["status"] = "empty"
    with pytest.raises(ValueError, match="nonempty"):
        staged.validate_build_items([item], run, [])


def test_manifest_resume_changed_inputs_and_failed_attempt(tmp_path, monkeypatch):
    code = tmp_path / "code"
    code.mkdir()
    source = code / "kernel.py"
    source.write_text("# frozen source\n")
    (code / "gen_louvain_100_seeds.txt").write_text("1\n")
    settings_file = tmp_path / "settings.txt"
    settings_file.write_text("settings\n")
    input_file = tmp_path / "input.mcool"
    input_file.write_bytes(b"small fake input; never imported as Cooler")
    root = tmp_path / "run"
    raw = {"input_uri": str(input_file), "sample": "S", "signal": "raw", "resolution": 4000,
           "settings": {"processors": "1", "gamma_step": "0.01"}, "settings_path": str(settings_file),
           "tags": ["P", "G", "M", "H"], "code_dir": str(code), "reference_code_dir": str(code),
           "run_root": str(root)}
    incoming = tmp_path / "incoming.json"
    incoming.write_text(json.dumps(raw))
    calls = []
    def fake(spec, work):
        calls.append(spec)
        work.mkdir(parents=True)
        product = work / "actual.json"
        product.write_text("{}")
        run = dict(spec["run"], chrom_order=["HC04_A06"],
                   superregions=[{"id": "HC04_A06.1", "chrom": "HC04_A06", "windows": []}],
                   batches=[{"id": "HC04_A06-0000", "chrom": "HC04_A06",
                             "superregions": ["HC04_A06.1"], "cpus": 1}],
                   source_hashes=staged.source_records(code), settings_inputs=[staged.artifact(settings_file)])
        stat = input_file.stat()
        run["input_identity"] = {"path": str(input_file), "stat": [stat.st_size, stat.st_mtime_ns]}
        staged.validate_plan(run)
        return {"run": run, "artifacts": [staged.artifact(product)]}
    monkeypatch.setattr(staged, "launch_worker", fake)
    destination = root / "prepare"
    success = staged.run_stage("prepare", incoming, destination, 1)
    original = success.read_bytes()
    assert staged.run_stage("prepare", incoming, destination, 4).read_bytes() == original
    assert len(calls) == 1
    # Changed settings content invalidates reuse even if the manifest stays equal.
    settings_file.write_text("changed\n")
    staged.run_stage("prepare", incoming, destination, 1)
    assert len(calls) == 2
    # A changed source invalidates the task, and failure removes stale success.
    source.write_text("# changed source\n")
    def fail(spec, work):
        raise RuntimeError("intentional failure")
    monkeypatch.setattr(staged, "launch_worker", fail)
    with pytest.raises(RuntimeError, match="intentional"):
        staged.run_stage("prepare", incoming, destination, 1)
    assert not success.exists()


def test_manifest_changed_upstream_is_not_silently_reused(tmp_path):
    value = tmp_path / "source.py"
    value.write_text("before")
    record = staged.artifact(value)
    input_path = tmp_path / "input.mcool"
    input_path.write_text("unchanged")
    stat = input_path.stat()
    run = {"source_hashes": [record], "settings_inputs": [],
           "input_identity": {"path": str(input_path), "stat": [stat.st_size, stat.st_mtime_ns]}}
    staged.verify_run_sources(run)
    value.write_text("after")
    with pytest.raises(ValueError, match="rerun prepare"):
        staged.verify_run_sources(run)


def test_hsvm_uses_fresh_original_driver_settings(tmp_path, monkeypatch):
    seen = []
    run = {"sample": "S", "tags": ["P", "G", "M", "H"], "resolution": 4000,
           "code_dir": str(tmp_path), "settings": {"badregionfilter": "False", "chaosfilter": "False",
                                                    "final_consistent_domains": "True", "scale": "genomewide"}}
    def hsvm(settings, communities, sample, tag, preprocess, chrom):
        seen.append(dict(settings))
        path = tmp_path / "HSVM/variance_thresholded_communities/merged/Merged_Communities_HC04_A06S_H.txt"
        path.parent.mkdir(parents=True)
        path.write_text("# empty scientific output\n")
    def consistent(*args):
        path = tmp_path / "FINAL_DOMAIN_CALLS/S_genomewide_H_master_consistent_domains.txt"
        path.parent.mkdir()
        path.write_text("")
    monkeypatch.setitem(sys.modules, "load_community_dict", SimpleNamespace(load_community_dict=lambda _: {"r": []}))
    monkeypatch.setitem(sys.modules, "hierarchical_spatial_variance_minimization", SimpleNamespace(HSVM=hsvm))
    monkeypatch.setitem(sys.modules, "write_consistent_communities", SimpleNamespace(write_consistent_communities=consistent))
    spec = {"kind": "hsvm", "run": run, "chrom": "HC04_A06", "threads": 1, "inputs": [],
            "communities": [{"path": "mocked", "superregion": "HC04_A06.1"}]}
    result = staged.scientific_worker(spec, tmp_path)
    assert seen[0]["badregionfilter"] == "False"
    assert result["status"] == "computed"
    assert result["master_files"]


@pytest.mark.parametrize("threads", [1, 2, 4])
def test_partition_worker_order_and_cpu_bound(tmp_path, monkeypatch, threads):
    launches = []
    def fake(spec, directory):
        launches.append((spec, directory))
        return {"results": [{"index": task["index"], "result": task["spec"]["id"]}
                            for task in reversed(spec["tasks"])]}
    monkeypatch.setattr(staged, "launch_worker", fake)
    run = {"code_dir": str(tmp_path)}
    tasks = [{"kind": "gps-mmcp", "run": run, "threads": 1, "id": index} for index in range(4)]
    assert staged.map_workers(tasks, tmp_path, threads) == list(range(4))
    assert len(launches) == 1
    batch, _ = launches[0]
    assert batch["workers"] == min(threads, len(tasks))
    assert len({task["directory"] for task in batch["tasks"]}) == len(tasks)


def test_partition_persistent_workers_reuse_cache_and_isolate_tasks(tmp_path, monkeypatch):
    """Exercise the real fork boundary; science is replaced by a small input probe."""
    from functools import lru_cache
    import multiprocessing
    from types import ModuleType
    monkeypatch.setattr(staged, "verify_run_sources", lambda run: None)
    monkeypatch.setattr(sys, "path", list(sys.path))

    reads = multiprocessing.get_context("fork").Value("i", 0)
    active = multiprocessing.get_context("fork").Value("i", 0)
    maximum = multiprocessing.get_context("fork").Value("i", 0)
    helper = ModuleType("tad_window_inputs")
    @lru_cache(maxsize=1)
    def chromosome(*args):
        with reads.get_lock():
            reads.value += 1
        return ("immutable", os.getpid())
    helper._chromosome_input = chromosome
    helper._window_module = lambda _: None
    monkeypatch.setitem(sys.modules, "tad_window_inputs", helper)
    kernel = ModuleType("batch_probe_kernel")
    kernel.__file__ = str(tmp_path / "probe.py")
    kernel.OUTDIR = "original-output"
    monkeypatch.setitem(sys.modules, "batch_probe_kernel", kernel)
    original_profile = sys.getprofile()
    def science(spec, work):
        import time
        assert sys.getprofile() is original_profile
        with active.get_lock():
            active.value += 1
            maximum.value = max(maximum.value, active.value)
        try:
            cache = chromosome("input", "HC04_A06", "raw", None, "{}")
            trace = work / "science-trace"
            trace.mkdir()
            (trace / "trace.json").write_text(str(spec["id"]))
            sys.setprofile(lambda *args: None)
            output = work / "input" / "probe.json"
            output.parent.mkdir()
            payload = {"id": spec["id"], "pid": os.getpid(), "cache": cache,
                       "cwd": os.getcwd(), "env": os.environ["PY3_OUTDIR"], "binding": kernel.OUTDIR}
            output.write_text(json.dumps(payload))
            print("task", spec["id"])
            time.sleep(0.01)
            return dict(payload, artifacts=[staged.artifact(output)])
        finally:
            with active.get_lock():
                active.value -= 1
    monkeypatch.setattr(staged, "scientific_worker", science)
    run = {"code_dir": str(tmp_path), "settings": {}, "input_uri": "input", "signal": "raw"}
    tasks = [{"index": i, "directory": str(tmp_path / ("task-%05d" % i)),
              "spec": {"kind": "build-windows", "run": run, "threads": 1, "id": i,
                       "items": [{"chrom": "HC04_A06"}]}} for i in range(4)]
    result = staged.batch_worker({"kind": "task-batch", "run": run, "workers": 2, "tasks": tasks})
    values = [item["result"] for item in result["results"]]
    assert [value["id"] for value in values] == list(range(4))
    assert values[0]["pid"] == values[1]["pid"]
    assert values[2]["pid"] == values[3]["pid"] != values[0]["pid"]
    assert reads.value == 1
    assert 1 <= maximum.value <= 2
    for value in values:
        directory = tmp_path / ("task-%05d" % value["id"])
        assert value["cwd"] == value["env"] == value["binding"] == str(directory)
        assert value["cache"][1] == os.getpid()  # inherited read-only preload
        assert (directory / "science-trace/trace.json").read_text() == str(value["id"])
        assert (directory / "worker.log").read_text().strip() == "task " + str(value["id"])
        assert json.loads((directory / "result.json").read_text())["id"] == value["id"]


def test_partition_task_cleanup_after_failure(tmp_path, monkeypatch):
    from types import ModuleType
    monkeypatch.setattr(staged, "verify_run_sources", lambda run: None)
    kernel = ModuleType("cleanup_probe_kernel")
    kernel.__file__ = str(tmp_path / "probe.py")
    kernel.OUTDIR = "original-output"
    monkeypatch.setitem(sys.modules, kernel.__name__, kernel)
    original_cwd, original_profile = os.getcwd(), sys.getprofile()
    original_env, original_path = dict(os.environ), list(sys.path)
    def fail(spec, work):
        assert kernel.OUTDIR == str(work)
        sys.setprofile(lambda *args: None)
        raise RuntimeError("intentional failure")
    monkeypatch.setattr(staged, "scientific_worker", fail)
    task = {"index": 0, "directory": str(tmp_path / "task"),
            "spec": {"kind": "gps-mmcp", "run": {"code_dir": str(tmp_path)}, "threads": 1}}
    with pytest.raises(RuntimeError, match="intentional failure"):
        staged.execute_task_chunk([task])
    assert os.getcwd() == original_cwd and sys.getprofile() is original_profile
    assert dict(os.environ) == original_env and sys.path == original_path
    assert kernel.OUTDIR == "original-output"
    assert not (tmp_path / "task/result.json").exists()


def test_partition_failed_batch_does_not_publish_manifest(tmp_path, monkeypatch):
    run = {"run_root": str(tmp_path / "run"), "sample": "S", "tags": ["P", "G", "M", "H"],
           "chrom_order": ["HC04_A06"], "code_dir": str(tmp_path), "settings": {},
           "input_uri": "input", "signal": "raw",
           "superregions": [{"id": "HC04_A06.1", "chrom": "HC04_A06", "windows": []},
                            {"id": "HC04_A06.2", "chrom": "HC04_A06", "windows": []}],
           "batches": [{"id": "b1", "chrom": "HC04_A06", "cpus": 1,
                        "superregions": ["HC04_A06.1", "HC04_A06.2"]}]}
    incoming = tmp_path / "run.json"
    incoming.write_text(json.dumps(run))
    prepare = staged.stage_directory(run, "prepare")
    prepare.mkdir(parents=True)
    evidence = prepare / "run.json"
    evidence.write_text(json.dumps(run))
    staged.publish_manifest(prepare / "manifest.json", {
        "stage": "prepare", "fingerprint": "prepared", "artifacts": [staged.artifact(evidence)]})
    monkeypatch.setattr(staged, "verify_run_sources", lambda run: None)
    def fail(spec, directory):
        assert spec["kind"] == "task-batch" and len(spec["tasks"]) == 2
        directory.mkdir(parents=True)
        # Earlier partial task outputs are evidence only, never a stage success.
        partial = Path(spec["tasks"][0]["directory"])
        partial.mkdir()
        (partial / "result.json").write_text("{}")
        raise RuntimeError("second task failed")
    monkeypatch.setattr(staged, "launch_worker", fail)
    output = staged.stage_directory(run, "build-windows", batch_id="b1")
    with pytest.raises(RuntimeError, match="second task failed"):
        staged.run_stage("build-windows", incoming, output, 1, batch_id="b1")
    assert not (output / "manifest.json").exists()


def test_seed_trash_observer_restored_for_reused_tasks(tmp_path, monkeypatch):
    """An exception must not leave the observer chained into the next group."""
    run = {"sample": "S", "tags": ["P", "G", "M", "H"], "code_dir": str(tmp_path),
           "settings": {"scale": "genomewide"}}
    original = lambda *args: 0
    mmcp = SimpleNamespace(trash_community_removal=original)
    monkeypatch.setitem(sys.modules, "modularity_maximization_consensus_partition", mmcp)
    def collective(args):
        assert mmcp.trash_community_removal is not original
        assert mmcp.trash_community_removal() == 0
        raise RuntimeError("science failed")
    monkeypatch.setitem(sys.modules, "ThreeDNetMod_GPS_MMCP_per_chr", SimpleNamespace(collective=collective))
    monkeypatch.setattr(sys, "path", list(sys.path))
    spec = {"kind": "gps-mmcp", "run": run, "chrom": "HC04_A06", "threads": 1,
            "inputs": [], "item": {"id": "HC04_A06.1"}, "max_gamma": 3.2}
    for index in range(2):
        work = tmp_path / str(index)
        work.mkdir()
        with pytest.raises(RuntimeError, match="science failed"):
            staged.scientific_worker(spec, work)
        assert mmcp.trash_community_removal is original


def test_partition_real_window_batch_reads_once_and_preserves_pairs(tmp_path, monkeypatch):
    """Numerical integration; only execute on a compute node."""
    import multiprocessing
    window_spec = importlib.util.spec_from_file_location(
        "window_test_fixture", ROOT / "test/tad/test_tad_window_inputs.py")
    fixture = importlib.util.module_from_spec(window_spec)
    window_spec.loader.exec_module(fixture)
    inputs = fixture.inputs
    uri = fixture.make_cooler(tmp_path, size=752)
    settings = {"region_size": "150", "overlap": "100", "logged": "True"}
    groups = inputs.plan_windows("HC04_A06", 752, settings)[:4]
    assert len(groups) == 4
    inputs._chromosome_input.cache_clear()
    reads = multiprocessing.get_context("fork").Value("i", 0)
    cursors = multiprocessing.get_context("fork").Value("i", 0)
    original_read, original_cursors = inputs._read_pixels, inputs._window_cursors
    def read(*args, **kwargs):
        with reads.get_lock():
            reads.value += 1
        return original_read(*args, **kwargs)
    def cursor(*args, **kwargs):
        with cursors.get_lock():
            cursors.value += 1
        return original_cursors(*args, **kwargs)
    monkeypatch.setattr(inputs, "_read_pixels", read)
    monkeypatch.setattr(inputs, "_window_cursors", cursor)
    monkeypatch.setattr(sys, "path", list(sys.path))
    stat = Path(uri).stat()
    run = {"code_dir": str(ROOT / "scripts/staged_backend/python3_3dnetmod"), "settings": settings,
           "input_uri": uri, "sample": "sample", "signal": "raw", "resolution": 4000,
           "tags": ["tag", "gps", "mmcp", "hsvm"], "retain_matrices": True,
           "source_hashes": [], "settings_inputs": [],
           "input_identity": {"path": uri, "stat": [stat.st_size, stat.st_mtime_ns]}}
    tasks = [{"index": index, "directory": str(tmp_path / ("task-%05d" % index)),
              "spec": {"kind": "build-windows", "run": run, "threads": 1, "items": [group]}}
             for index, group in enumerate(groups)]
    result = staged.batch_worker({"kind": "task-batch", "run": run, "workers": 2, "tasks": tasks})
    assert reads.value == cursors.value == 1
    for record, group in zip(result["results"], groups):
        actual = record["result"]["items"][0]
        expected = inputs.build_superregion(group, run, tmp_path / "sequential")
        assert actual["id"] == expected["id"] and actual["status"] == expected["status"]
        if actual["status"] != "empty":
            for key in ("counts", "bed"):
                assert Path(actual[key]).read_bytes() == Path(expected[key]).read_bytes()
            for new, old in zip(actual["matrices"], expected["matrices"]):
                assert new["number"] == old["number"]
                assert Path(new["path"]).read_bytes() == Path(old["path"]).read_bytes()
    assert reads.value == cursors.value == 1


def test_partition_batch_propagates_worker_exception(tmp_path, monkeypatch):
    monkeypatch.setattr(staged, "verify_run_sources", lambda run: None)
    monkeypatch.setattr(sys, "path", list(sys.path))
    def fail(spec, work):
        raise RuntimeError("original task failure")
    monkeypatch.setattr(staged, "scientific_worker", fail)
    run = {"code_dir": str(tmp_path)}
    tasks = [{"index": index, "directory": str(tmp_path / ("task-%05d" % index)),
              "spec": {"kind": "gamma-candidate", "run": run, "threads": 1}}
             for index in range(2)]
    with pytest.raises(RuntimeError, match="original task failure"):
        staged.batch_worker({"kind": "task-batch", "run": run, "workers": 2, "tasks": tasks})
    assert not any(Path(task["directory"]).joinpath("result.json").exists() for task in tasks)


def test_gamma_candidate_creates_task_local_diagnostic_directory(tmp_path, monkeypatch):
    work = tmp_path / "candidate"
    work.mkdir()
    seen = []
    def determine(element):
        diagnostic = work / "GPS/gamma_dynamic_range/Real_random_modularity.txt"
        # The original function unconditionally opens this without mkdir.
        diagnostic.write_text("#Gamma\tReal_Q\tRandom_Q\tMean_diffs\n")
        seen.append(element)
        return 3.2
    monkeypatch.setitem(sys.modules, "determine_max_gamma_per_region",
                        SimpleNamespace(determine_max_gamma_per_region=determine))
    monkeypatch.setattr(sys, "path", list(sys.path))
    run = {"sample": "S", "tags": ["P", "G", "M", "H"], "code_dir": str(tmp_path),
           "settings": {"scale": "genomewide"}}
    result = staged.scientific_worker({"kind": "gamma-candidate", "run": run, "threads": 1,
                                     "inputs": [], "element": [{}, "HC04_A06.1"]}, work)
    assert result["gamma"] == 3.2 and seen[0][0]["processors"] == "1"
    assert any("Real_random_modularity" in item["path"] for item in result["artifacts"])


@pytest.mark.parametrize("present", [False, True])
def test_hsvm_present_empty_communities_preserve_original_products(tmp_path, monkeypatch, present):
    calls = []
    run = {"sample": "S", "tags": ["P", "G", "M", "H"], "code_dir": str(tmp_path),
           "settings": {"scale": "genomewide", "badregionfilter": "False", "chaosfilter": "False",
                        "final_consistent_domains": "False"}}
    def hsvm(settings, communities, sample, tag, preprocess, chrom):
        calls.append(communities)
        for name in ("variance_thresholds/Variance_thresholds_HC04_A06S_H.txt",
                     "variance_thresholded_communities/unmerged/Communities_HC04_A06S_H.txt",
                     "variance_thresholded_communities/merged/Merged_Communities_HC04_A06S_H.txt"):
            target = tmp_path / "HSVM" / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text("# original empty-community product\n")
    monkeypatch.setitem(sys.modules, "load_community_dict", SimpleNamespace(load_community_dict=lambda _: {}))
    monkeypatch.setitem(sys.modules, "hierarchical_spatial_variance_minimization", SimpleNamespace(HSVM=hsvm))
    monkeypatch.setattr(sys, "path", list(sys.path))
    spec = {"kind": "hsvm", "run": run, "chrom": "HC04_A06", "threads": 1, "inputs": [],
            "communities": [{"path": "header-only", "superregion": "HC04_A06.1"}] if present else []}
    result = staged.scientific_worker(spec, tmp_path)
    assert calls == ([{}] if present else [])
    assert result["status"] == ("computed" if present else "no-candidates")
    assert len([item for item in result["artifacts"] if "/HSVM/" in item["path"]]) == (3 if present else 0)


@pytest.mark.parametrize("changed", ["source", "upstream"])
def test_partition_early_invalidation_removes_only_own_success(tmp_path, monkeypatch, changed):
    source = tmp_path / "kernel.py"
    source.write_text("# source\n")
    input_path = tmp_path / "input.mcool"
    input_path.write_text("fixture, never opened as Cooler")
    stat = input_path.stat()
    group = {"id": "HC04_A06.1", "chrom": "HC04_A06", "windows": []}
    run = {"run_root": str(tmp_path / "run"), "sample": "S", "tags": ["P", "G", "M", "H"],
           "chrom_order": ["HC04_A06"], "code_dir": str(tmp_path), "settings": {},
           "source_hashes": [staged.artifact(source)], "settings_inputs": [],
           "input_identity": {"path": str(input_path), "stat": [stat.st_size, stat.st_mtime_ns]},
           "superregions": [group], "batches": [{"id": "b1", "chrom": "HC04_A06", "cpus": 1,
                                                "superregions": [group["id"]]}]}
    incoming = tmp_path / "incoming.json"
    incoming.write_text(json.dumps(run))
    prepare = staged.stage_directory(run, "prepare")
    prepare.mkdir(parents=True)
    evidence = prepare / "evidence.txt"
    evidence.write_text("unchanged")
    upstream = staged.publish_manifest(prepare / "manifest.json", {
        "stage": "prepare", "fingerprint": "prepared", "artifacts": [staged.artifact(evidence)]})
    def worker(spec, directory):
        directory.mkdir(parents=True)
        result = {"items": [dict(group, status="empty")], "artifacts": []}
        return {"results": [{"index": 0, "result": result}]}
    monkeypatch.setattr(staged, "launch_worker", worker)
    output = staged.stage_directory(run, "build-windows", batch_id="b1")
    success = staged.run_stage("build-windows", incoming, output, 1, batch_id="b1")
    state = Path(json.loads(success.read_text())["work_dir"]) / "stage-result.json"
    previous = state.read_bytes()
    (source if changed == "source" else evidence).write_text("changed")
    with pytest.raises(ValueError):
        staged.run_stage("build-windows", incoming, output, 1, batch_id="b1")
    assert not success.exists()
    assert state.read_bytes() == previous and upstream.exists()


def test_staged_backend_isolated_and_provides_the_production_hooks(monkeypatch):
    """Check the actual producer, planner and worker bindings without running science."""
    import yaml
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    from staged_backend import tad_from_mcool
    from tad_config import parse_tad_settings
    from tad_window_inputs import _default_code_dir, _window_module
    from prepare_tad_staged import producer_inputs

    config = yaml.safe_load((ROOT / "config/config.yaml").read_text())
    legacy = parse_tad_settings(config)
    assert legacy.method == "legacy"
    assert legacy.code_dir == "scripts/python3_3dnetmod"
    config["tad"]["method"] = "staged"
    code = Path(parse_tad_settings(config).code_dir)
    assert code == ROOT / "scripts/staged_backend/python3_3dnetmod"
    assert code == Path(_default_code_dir())
    assert callable(_window_module(str(code)).window_plan)
    assert callable(tad_from_mcool.global_scale_artifact)
    for records in (producer_inputs(), staged.source_records(code, production=True)):
        paths = {Path(r["path"]) for r in records}
        assert Path(tad_from_mcool.__file__) in paths
        assert ROOT / "scripts/tad_from_mcool.py" not in paths
    for module, function, keywords in (
        ("find_max_gamma", "find_max_gamma", {"candidate_mapper"}),
        ("3DNetMod_HSVM", "ordered_community_files", {"files"}),
        ("remove_chaos_communities", "remove_chaos_communities", {"community_files", "chaos_inputs"}),
    ):
        tree = ast.parse((code / (module + ".py")).read_text())
        signature = next(node.args for node in tree.body
                         if isinstance(node, ast.FunctionDef) and node.name == function)
        assert keywords <= {arg.arg for arg in signature.args + signature.kwonlyargs}
