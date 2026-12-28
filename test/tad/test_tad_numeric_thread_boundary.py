"""Compute-only numeric boundary probes; scientific correctness is tested elsewhere.

These tests keep the real runner, launch_worker, map_workers, worker CLI and fork
pool. Tiny scientific modules replace computation, never process orchestration.
"""
import importlib.util
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import textwrap

import pytest

ROOT = Path(__file__).resolve().parents[2]
KEYS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
EXPECTED = dict.fromkeys(KEYS, "1")


@pytest.fixture(autouse=True)
def compute_only(monkeypatch):
    if platform.node().lower().startswith(("cli-", "login")):
        pytest.skip("numeric boundary runtime probes require a compute node")
    # Module import changes process state; restore it after each fixture case.
    for key in KEYS:
        if key in os.environ:
            monkeypatch.setenv(key, os.environ[key])
        else:
            monkeypatch.delenv(key, raising=False)


def hostile_env(value):
    env = os.environ.copy()
    env.update(dict.fromkeys(KEYS, str(value)), PYTHONDONTWRITEBYTECODE="1")
    return env


def load_runner():
    spec = importlib.util.spec_from_file_location(
        "numeric_boundary_runner", ROOT / "scripts/run_3dnetmod_staged.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("inherited", [2, 5, 19])
@pytest.mark.parametrize("entry", ["runner", "producer-scale"])
def test_import_entry_clamps_before_first_numeric_import(tmp_path, inherited, entry):
    # Stop at import dispatch, before loading any actual numeric dependency.
    # The producer uses its real _scale entry; no compute-node guard is mocked.
    program = '''
import builtins, json, os, sys
sys.path.insert(0, sys.argv[1])
keys = json.loads(sys.argv[2])
entry = sys.argv[3]
original = builtins.__import__
class BoundaryObserved(BaseException):
    pass
def checked_import(name, *args, **kwargs):
    if name.split(".")[0] in ("numpy", "scipy", "cooler", "numexpr"):
        print(json.dumps({"first_numeric_import": name,
                          "env": {key: os.environ.get(key) for key in keys}}))
        raise BoundaryObserved()
    return original(name, *args, **kwargs)
builtins.__import__ = checked_import
try:
    if entry == "runner":
        import run_3dnetmod_staged
        import numpy
    else:
        import prepare_tad_staged
        prepare_tad_staged._scale("unused.mcool", "S", 4000, "unused.json")
except BoundaryObserved:
    pass
else:
    raise AssertionError("numeric boundary was not reached")
'''
    result = subprocess.run(
        [sys.executable, "-c", program, str(ROOT / "scripts"), json.dumps(KEYS), entry],
        cwd=tmp_path, env=hostile_env(inherited), text=True, capture_output=True,
        check=True, timeout=30)
    observed = json.loads(result.stdout)
    assert observed["env"] == EXPECTED
    assert observed["first_numeric_import"] == ("numpy" if entry == "runner" else "cooler")


@pytest.mark.parametrize("inherited", [2, 5, 19])
def test_worker_env_reclamps_all_five_without_changing_quota(tmp_path, monkeypatch, inherited):
    runner = load_runner()
    for key in KEYS:
        monkeypatch.setenv(key, str(inherited))
    run = {"code_dir": str(tmp_path), "batch_cpus": inherited, "total_cpus": 20}
    before = dict(run)
    env = runner.worker_env(run, tmp_path)
    assert {key: env.get(key) for key in KEYS} == EXPECTED
    assert run == before
    assert {key: os.environ.get(key) for key in KEYS} == dict.fromkeys(KEYS, str(inherited))


def probe_code(directory):
    """Replace only numeric/scientific work, preserving real process boundaries."""
    directory.mkdir()
    modules = {
        "numpy.py": '''
import json, os
from pathlib import Path
KEYS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
IMPORT_ENV = {key: os.environ.get(key) for key in KEYS}
IMPORT_PID = os.getpid()
def observe():
    return {"env": {key: os.environ.get(key) for key in KEYS},
            "import_env": IMPORT_ENV, "import_pid": IMPORT_PID,
            "pid": os.getpid(), "ppid": os.getppid()}
Path("numeric-import-%s.json" % IMPORT_PID).write_text(json.dumps(observe()))
''',
        "tad_window_inputs.py": '''
import json
from pathlib import Path
from numpy import observe
def _chromosome_input(*args):
    Path("preload.json").write_text(json.dumps(observe()))
def _window_module(*args):
    pass
def build_superregion(item, run, work):
    return {"id": item["id"], "probe": observe()}
''',
        "find_max_gamma.py": '''
import json
from pathlib import Path
from numpy import observe
def find_max_gamma(settings, gps, pre, samples, chrom, candidate_mapper):
    Path("max-gamma-probe.json").write_text(json.dumps(observe()))
    values = candidate_mapper([({}, "region-0"), ({}, "region-1")])
    return {samples[0]: values}
''',
        "determine_max_gamma_per_region.py": '''
import json
from pathlib import Path
from numpy import observe
def determine_max_gamma_per_region(element):
    Path("GPS/gamma_dynamic_range", element[1] + ".json").write_text(json.dumps(observe()))
    return 1.0
''',
        "modularity_maximization_consensus_partition.py": '''
from numpy import observe
def trash_community_removal(*args, **kwargs):
    return -1
''',
        "ThreeDNetMod_GPS_MMCP_per_chr.py": '''
import json
from pathlib import Path
from numpy import observe
def collective(args):
    identifier, settings, sample, gps, mmcp, pre, gamma, chrom = args
    leaf = "Communities_" + identifier + sample + "_" + mmcp + ".txt"
    Path("MMCP/unique_communities/results_files", leaf).write_text(json.dumps(observe()))
''',
    }
    for name, source in modules.items():
        (directory / name).write_text(textwrap.dedent(source).lstrip())


def assert_probe(probe):
    assert probe["env"] == EXPECTED
    assert probe["import_env"] == EXPECTED


@pytest.mark.parametrize("inherited", [2, 5, 19])
def test_real_launcher_candidate_and_batch_fork_inheritance(tmp_path, monkeypatch, inherited):
    runner = load_runner()
    code = tmp_path / "probe-code"
    probe_code(code)
    source = tmp_path / "input.identity"
    source.write_text("probe input identity; never opened by a numeric library")
    stat = source.stat()
    run = {"code_dir": str(code), "settings": {"scale": "1"}, "sample": "S",
           "tags": ["P", "G", "M", "H"], "input_uri": str(source), "signal": "raw",
           "source_hashes": [runner.artifact(path) for path in sorted(code.iterdir())],
           "settings_inputs": [], "input_identity": {"path": str(source),
                                                     "stat": [stat.st_size, stat.st_mtime_ns]}}
    # Mimic an outer workflow override after the controller module was imported.
    for key in KEYS:
        monkeypatch.setenv(key, str(inherited))
    parent = os.getpid()
    gamma_dir = tmp_path / "gamma"
    result = runner.launch_worker({"kind": "max-gamma", "run": run, "chrom": "chr1",
                                   "threads": inherited, "inputs": []}, gamma_dir)
    assert result["status"] == "computed"
    gamma = json.loads((gamma_dir / "max-gamma-probe.json").read_text())
    assert_probe(gamma)
    assert gamma["pid"] != parent and gamma["ppid"] == parent
    candidate_coordinator = gamma_dir / "candidates/batch-worker"
    coordinator_spec = json.loads((candidate_coordinator / "worker.json").read_text())
    assert coordinator_spec["kind"] == "task-batch" and coordinator_spec["workers"] == 2
    candidates = [json.loads(path.read_text()) for path in
                  sorted((gamma_dir / "GPS/gamma_dynamic_range").glob("region-*.json"))]
    assert len(candidates) == 2
    for candidate in candidates:
        assert_probe(candidate)
        assert candidate["pid"] not in (parent, gamma["pid"])
        assert candidate["ppid"] not in (parent, gamma["pid"])
    assert len({candidate["ppid"] for candidate in candidates}) == 1

    work = tmp_path / "build"
    specs = [{"kind": "build-windows", "run": run, "threads": 1,
              "items": [{"id": "region-%s" % index, "chrom": "chr1"}]} for index in range(2)]
    built = runner.map_workers(specs, work, inherited)
    preload = json.loads((work / "batch-worker/preload.json").read_text())
    assert_probe(preload)
    assert preload["ppid"] == parent and preload["pid"] != parent
    assert [item["items"][0]["id"] for item in built] == ["region-0", "region-1"]
    for item in built:
        probe = item["items"][0]["probe"]
        assert_probe(probe)
        assert probe["ppid"] == preload["pid"] and probe["pid"] != preload["pid"]
        assert probe["import_pid"] == preload["pid"]  # Real preload shared across fork.

    gps_dir = tmp_path / "gps"
    specs = [{"kind": "gps-mmcp", "run": run, "threads": 1, "chrom": "chr1",
              "inputs": [], "item": {"id": "region-%s" % index}, "max_gamma": 1.0}
             for index in range(2)]
    gps = runner.map_workers(specs, gps_dir, inherited)
    observations = [json.loads(Path(item["communities"][0]).read_text()) for item in gps]
    assert len(observations) == 2
    for probe in observations:
        assert_probe(probe)
        assert probe["pid"] != parent and probe["ppid"] != parent
        assert probe["import_pid"] == probe["pid"]  # First numeric import inside GPS fork.
    assert len({probe["ppid"] for probe in observations}) == 1
    assert {key: os.environ.get(key) for key in KEYS} == dict.fromkeys(KEYS, str(inherited))
