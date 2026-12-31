"""Real main/standalone DAG integration with tiny substituted science.

COMPUTE NODE ONLY. These checks exercise workflow construction, checkpoint
expansion, identity isolation, producer choice, CPU declarations and recovery.
They do not validate algorithms, HDF input semantics or Donau resource release.
Run against a private assembled source package, after production-prep approval.
"""
import fcntl
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys

import pytest
import yaml

PROJECT = Path(__file__).resolve().parents[2]
WORKFLOW_PYTHON = PROJECT / ".snakemake/tad-staged-workflow-20261012/bin/python"

# Substitute only the expensive preparation/science in the private test copy.
# The real stage orchestration, resume checks, input adapters and rules are used.
PRODUCER = r'''
import json
from pathlib import Path
from run_3dnetmod_staged import artifact, write_json, source_records, sha256

def validate_production(run, checks=None, full_content=True):
    path = Path(run["input_uri"])
    stat = path.stat()
    return dict(path=str(path), sha256=sha256(path), stat=[stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns])

def bound_bad_region(run):
    return None

if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser()
    parser.add_argument("command")
    for name in ("mcool", "sample", "resolution", "output", "config", "signal", "scale-artifact", "run-root", "settings-output"):
        parser.add_argument("--" + name)
    args = parser.parse_args()
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    if args.command == "scale":
        write_json(output, {"fixture_scale": str(Path(args.mcool).resolve()), "resolution": int(args.resolution)})
    else:
        import yaml
        cfg = yaml.safe_load(Path(args.config).read_text())
        settings = {"processors": "20", "gamma_step": "0.01"}
        write_json(args.settings_output, settings)
        chroms = ["HC04_A06", "HC04_A07"]
        run = dict(purpose="production", sample=args.sample, signal=args.signal, resolution=int(args.resolution),
            run_root=str(Path(args.run_root).resolve()), input_uri=str(Path(args.mcool).resolve()),
            code_dir=cfg["tad"]["code_dir"], reference_code_dir=cfg["tad"]["code_dir"],
            settings=settings, settings_path=args.settings_output, tags=["P", "G", "M", "H"],
            producer_inputs=[], settings_inputs=[artifact(args.settings_output), artifact(args.config)],
            chrom_order=chroms, chrom_sizes=dict.fromkeys(chroms, 10000), validation_trace=False,
            superregions=[{"id": chrom + ".1", "chrom": chrom, "windows": [{}]} for chrom in chroms],
            batches=[{"id": chrom + "-0000", "chrom": chrom, "superregions": [chrom + ".1"], "cpus": 1} for chrom in chroms])
        if args.signal == "balanced":
            run["scale_artifact"] = artifact(args.scale_artifact)
            run["scale_receipt"] = artifact(args.scale_artifact + ".receipt.json")
            run["settings_inputs"] += [run["scale_artifact"], run["scale_receipt"]]
        run["source_identity"] = validate_production(run)
        run["source_hashes"] = source_records(run["code_dir"], production=True)
        write_json(output, run)
    write_json(str(output) + ".receipt.json", artifact(output))
'''

BOUNDARIES = r'''
from argparse import ArgumentParser
from pathlib import Path
parser = ArgumentParser()
parser.add_argument("mode")
for name in ("tad", "mcool", "resolution", "sample", "signal", "output", "chrom-resolution"):
    parser.add_argument("--" + name)
parser.add_argument("--inputs", nargs="+")
args = parser.parse_args()
sources = [args.tad] if args.mode == "extract" else args.inputs
output = Path(args.output)
output.parent.mkdir(parents=True, exist_ok=True)
output.write_bytes(b"".join(Path(source).read_bytes() for source in sources))
'''


def load_runner(path):
    # Keep the private producer resolvable for actual plan_resume imports.
    sys.path.insert(0, str(path.parent))
    for name in ("prepare_tad_staged", "tad_staged_config", "run_3dnetmod_staged"):
        sys.modules.pop(name, None)
    spec = importlib.util.spec_from_file_location("actual_fixture_stage_runner", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def main_case(tmp_path):
    previous_path = list(sys.path)
    names = ("prepare_tad_staged", "tad_staged_config", "run_3dnetmod_staged")
    previous_modules = {name: sys.modules.get(name) for name in names}
    assert not platform.node().lower().startswith(("cli-", "login")), "run native DAG tests in a reviewed compute job"
    assert WORKFLOW_PYTHON.is_file()
    fixture = tmp_path / "project"
    for name in ("scripts", "rules", "config", "data", "code", "results", "tmp", "logs", "env"):
        (fixture / name).mkdir(parents=True)
    shutil.copyfile(PROJECT / "Snakefile", fixture / "Snakefile")
    for name in ("SNAP-HiC-Diff.yaml", "tad.yaml"):
        shutil.copyfile(PROJECT / "env" / name, fixture / "env" / name)
    # Bounded source list from the real main entry, not a scan of result/data trees.
    for name in re.findall(r'include: "(rules/[^\"]+)"', (PROJECT / "Snakefile").read_text()):
        shutil.copyfile(PROJECT / name, fixture / name)
    for name in ("tad_staged_core.smk", "tad_staged.smk"):
        shutil.copyfile(PROJECT / "rules" / name, fixture / "rules" / name)
    for name in ("cworld_is_config.py", "window_scale_config.py", "tad_config.py", "tad_d_config.py", "tad_errors.py",
                 "is_boundary_config.py", "is_boundary_errors.py", "is_change_config.py",
                 "knn_screen.py", "knn_background.py", "locus_heatmap_config.py", "locus_heatmap_workflow.py",
                 "locus_heatmap_tracks.py", "locus_heatmap_common.py", "convert_cworld_IS_to_meltron_IS.py",
                 "tad_staged_config.py", "tad_from_mcool.py", "tad_window_inputs.py", "run_3dnetmod.py", "benchmark_3dnetmod_staged.py"):
        shutil.copyfile(PROJECT / "scripts" / name, fixture / "scripts" / name)
    shutil.copytree(PROJECT / "scripts/staged_backend", fixture / "scripts/staged_backend")
    spec = importlib.util.spec_from_file_location("recovery_fixture_text", PROJECT / "test/tad/test_tad_staged_workflow_recovery.py")
    recovery = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(recovery)
    fake = recovery.FAKE_SCIENCE.replace('source_records(run["code_dir"])', 'source_records(run["code_dir"], production=True)')
    fake = fake.replace('settings_inputs=[artifact(run["settings_path"])],', 'settings_inputs=run["settings_inputs"],')
    fake = fake.replace('"same final scientific fixture\\n"', 'run["sample"] + ":" + run["signal"] + ":" + str(run["resolution"]) + "\\n"')
    runner = fixture / "scripts/run_3dnetmod_staged.py"
    original = (PROJECT / "scripts/run_3dnetmod_staged.py").read_text()
    runner.write_text(original.replace('if __name__ == "__main__":', fake + '\nif __name__ == "__main__":'))
    (fixture / "scripts/prepare_tad_staged.py").write_text(PRODUCER)
    (fixture / "scripts/tad_boundaries.py").write_text(BOUNDARIES)
    # Keep the real main non-TAD rule; substitute only its external HDF reader.
    (fixture / "scripts/validate_inputs.py").write_text(
        "from argparse import ArgumentParser\nfrom pathlib import Path\n"
        "p = ArgumentParser()\n"
        "for name in ('input', 'output', 'log'): p.add_argument('--' + name)\n"
        "a = p.parse_args()\nPath(a.output).write_bytes(Path(a.input).read_bytes())\n")
    (fixture / "code/kernel.py").write_text("# tiny substituted kernel\n")
    (fixture / "code/gen_louvain_100_seeds.txt").write_text("1\n")
    (fixture / "input.mcool").write_text("tiny fixture; no HDF/scientific imports\n")
    manifest = "sample_id\tcool_uri\n" + "".join(sample + "\t" + str(fixture / "input.mcool") + "\n" for sample in ("S1", "S2"))
    (fixture / "data/manifest.tsv").write_text(manifest)
    (fixture / "data/manifest_mcool.tsv").write_text(manifest)
    cfg = yaml.safe_load((PROJECT / "config/config.yaml").read_text())
    cfg.update(manifest="data/manifest.tsv", outdir=str(fixture / "results/public"), tmpdir=str(fixture / "tmp"))
    cfg["tad"].update(method="staged", run_root=str(fixture / "results/runs"), code_dir=str(fixture / "code"))
    # Only invocation YAML changes across phase/preflight/recovery invocations.
    production_config = fixture / "config/production-science.yaml"
    production_config.write_text(yaml.safe_dump(cfg))
    config_path = fixture / "config/invocation.yaml"
    lease_path, lock_path = fixture / "lease.json", fixture / "lease.lock"
    nonce = "fixture-controller-nonce"
    lease_path.write_text(json.dumps(dict(nonce=nonce, project=str(fixture), state="active", controller_cpus=1, worker_cpus=19)))
    lock = lock_path.open("w")
    fcntl.flock(lock, fcntl.LOCK_EX)
    cfg["tad_staged"] = dict(phase="preparation", root=str(fixture / "results/runs/staged"),
        science_python=sys.executable, production_config=str(production_config), launch_nonce=nonce,
        run_keys=["/".join((sample, signal, label)) for sample in ("S1", "S2")
                  for signal in ("raw", "balanced") for label in ("4kb", "20kb")],
        controller_lease=dict(receipt=str(lease_path), lock=str(lock_path), nonce=nonce))
    config_path.write_text(yaml.safe_dump(cfg))
    # The real main default file must leave method absent; CLI invocation selects
    # staged explicitly. Removing invocation.method then genuinely tests legacy.
    default_config = dict(cfg, tad=dict(cfg["tad"]))
    default_config["tad"].pop("method")
    (fixture / "config/config.yaml").write_text(yaml.safe_dump(default_config))
    (fixture / "config/chroms.yaml").write_text("chroms: [HC04_A06, HC04_A07]\n")
    env = os.environ.copy()
    env.update(TAD_LAUNCH_NONCE=nonce, PYTHONDONTWRITEBYTECODE="1", TAD_BENCHMARK_TIMING="1")
    case = dict(root=fixture, config=cfg, config_path=config_path, production_config=production_config,
        production_identity=(production_config.read_bytes(), production_config.stat().st_mtime_ns),
        env=env, runner=load_runner(runner))
    assert_production_snapshot(case)
    yield case
    assert (production_config.read_bytes(), production_config.stat().st_mtime_ns) == case["production_identity"]
    lock.close()
    sys.path[:] = previous_path
    for name, module in previous_modules.items():
        if module is None:
            sys.modules.pop(name, None)
        else:
            sys.modules[name] = module


def run_main(case, target="tads_all", *options, tad_budget=19, cores=19):
    resources = ["--resources", "tad_cpu=" + str(tad_budget)] if tad_budget is not None else []
    return subprocess.run([str(WORKFLOW_PYTHON), "-m", "snakemake", "--snakefile", str(case["root"] / "Snakefile"),
        "--configfile", str(case["config_path"]), "--cores", str(cores), *resources, "--local-cores", "1",
        target, *options], cwd=case["root"], env=case["env"], text=True, capture_output=True, timeout=300)


def require_ok(result):
    assert result.returncode == 0, result.stdout + result.stderr


def assert_production_snapshot(case):
    snapshot = case["production_config"]
    assert snapshot != case["config_path"]
    assert (snapshot.read_bytes(), snapshot.stat().st_mtime_ns) == case["production_identity"]
    assert yaml.safe_load(snapshot.read_text())["tad"] == case["config"]["tad"]
    assert case["config"]["tad_staged"]["production_config"] == str(snapshot)


def save_config(case):
    case["config_path"].write_text(yaml.safe_dump(case["config"]))
    # Legacy-selection checks intentionally change tad; all production phases do not.
    if case["config"]["tad"].get("method") == "staged" and "tad_staged" in case["config"]:
        assert_production_snapshot(case)


def prepare(case):
    assert_production_snapshot(case)
    require_ok(run_main(case, "tad_staged_inputs_all"))
    assert_production_snapshot(case)
    snapshot = case["production_config"]
    digest = hashlib.sha256(snapshot.read_bytes()).hexdigest()
    for key in case["config"]["tad_staged"]["run_keys"]:
        manifest = Path(case["config"]["tad_staged"]["root"]) / key / "input/manifest.json"
        bound = json.loads(manifest.read_text())["settings_inputs"]
        assert any(item["path"] == str(snapshot) and item["sha256"] == digest for item in bound)
        assert not any(item["path"] == str(case["config_path"]) for item in bound)


def plan_science(case):
    assert_production_snapshot(case)
    cfg = case["config"]["tad_staged"]
    cfg.update(phase="science", resume={})
    targets = []
    for sample in ("S1", "S2"):
        for signal in ("raw", "balanced"):
            for label in ("4kb", "20kb"):
                key = "/".join((sample, signal, label))
                root = Path(cfg["root"]) / key
                receipt = case["runner"].plan_resume(root / "input/manifest.json", root)
                path = case["root"] / "tmp" / (key.replace("/", "-") + ".json")
                path.write_text(json.dumps(receipt))
                cfg["resume"][key] = dict(plan=str(path), nonce=receipt["nonce"])
                targets.extend(receipt["force_targets"])
    save_config(case)
    assert_production_snapshot(case)
    return targets


def science(case):
    targets = plan_science(case)
    options = ["--forcerun", *targets] if targets else []
    result = run_main(case, "tads_all", *options)
    require_ok(result)
    assert_production_snapshot(case)
    return result, targets


@pytest.mark.parametrize("no_hooks", [False, True])
@pytest.mark.parametrize("standard_resources", [False, True])
@pytest.mark.parametrize("file_target", [False, True])
def test_staged_main_non_tad_execution_keeps_existing_launch_resources(main_case, no_hooks, standard_resources, file_target):
    case = main_case
    cfg = case["config"]["tad_staged"]
    cfg.update(phase="science", launch_nonce="", controller_lease={})
    case["env"].pop("TAD_LAUNCH_NONCE")
    save_config(case)
    # Preexisting conversion outputs keep the real main dependency chain current.
    detect = Path(case["config"]["outdir"]) / "logs/convert_to_mcool"
    detect.mkdir(parents=True)
    (detect / "detect_manifest.tsv").write_text("sample_id\taction\nS1\tSKIP\nS2\tSKIP\n")
    for sample in ("S1", "S2"):
        (detect / (sample + ".converted")).write_text("converted fixture\n")
    manifest = case["root"] / "data/manifest_mcool.tsv"
    manifest.write_bytes((case["root"] / "data/manifest.tsv").read_bytes())
    output = Path(case["config"]["outdir"]) / "validated/manifest.validated.tsv"
    target = str(output) if file_target else "validate_inputs"
    options = (["--no-hooks"] if no_hooks else []) + (["--resources", "mem_mb=128"] if standard_resources else [])
    result = run_main(case, target, *options, tad_budget=None, cores=2)
    require_ok(result)
    assert output.read_bytes() == manifest.read_bytes()
    assert "validate_inputs" in result.stdout + result.stderr
    assert not Path(cfg["root"]).exists()


@pytest.mark.parametrize("no_hooks", [False, True])
@pytest.mark.parametrize("phase", ["preparation", "science"])
@pytest.mark.parametrize("missing", ["lease", "budget", "wrong-budget"])
def test_native_tad_jobs_reject_missing_lease_or_shared_budget(main_case, no_hooks, phase, missing):
    case = main_case
    cfg = case["config"]["tad_staged"]
    options = ["--no-hooks"] if no_hooks else []
    if phase == "science":
        prepare(case)
        targets = plan_science(case)
        options += ["--forcerun", *targets] if targets else []
        target = str(Path(case["config"]["outdir"]) / "tads/S1.4kb.raw.3dnetmod.bed")
    else:
        # A concrete output path also exercises invocation without a TAD target name.
        target = str(Path(cfg["root"]) / "S1/raw/4kb/input/manifest.json")
    budget = 19
    if missing == "lease":
        cfg["launch_nonce"] = ""
        case["env"].pop("TAD_LAUNCH_NONCE")
        expected = "controller launch nonce is required"
    else:
        budget = None if missing == "budget" else 18
        expected = "--resources tad_cpu=19" if missing == "budget" else "shared 19-CPU worker budget"
    save_config(case)
    denied = run_main(case, target, *options, tad_budget=budget)
    assert denied.returncode != 0 and expected in denied.stdout + denied.stderr
    assert not Path(target).exists()
    assert not list(Path(cfg["root"]).glob("*/*/*/prepare/manifest.json"))


def test_normal_tad_dry_run_does_not_require_execution_lease_or_budget(main_case):
    case = main_case
    case["config"]["tad_staged"]["launch_nonce"] = ""
    case["env"].pop("TAD_LAUNCH_NONCE")
    save_config(case)
    result = run_main(case, "tad_staged_inputs_all", "--dry-run", tad_budget=None)
    require_ok(result)
    assert not Path(case["config"]["tad_staged"]["root"]).exists()
    # Hook-disabled TAD parameter validation is a separate, stricter path.
    denied = run_main(case, "tad_staged_inputs_all", "--dry-run", "--no-hooks", tad_budget=None)
    assert denied.returncode != 0 and "controller launch nonce is required" in denied.stdout + denied.stderr


@pytest.mark.parametrize("mode", ["remote", "subprocess"])
@pytest.mark.parametrize("phase", ["preparation", "science"])
def test_spawned_native_worker_keeps_lease_without_controller_global_budget(main_case, mode, phase):
    case = main_case
    cfg = case["config"]["tad_staged"]
    root = Path(cfg["root"]) / "S1/raw/4kb"
    if phase == "science":
        prepare(case)
        plan_science(case)
        target, rule = root / "prepare/manifest.json", "tad_staged_prepare"
    else:
        target, rule = root / "input/manifest.json", "tad_staged_production_manifest"
    # Actual internal worker modes carry one job's CPU; no controller forcerun union.
    result = run_main(case, str(target), "--mode", mode, "--no-hooks", "--allowed-rules", rule,
        tad_budget=1, cores=1)
    require_ok(result)
    assert target.is_file()
    assert_production_snapshot(case)


@pytest.mark.parametrize("no_hooks", [False, True])
def test_completed_tad_parameter_validation_distinguishes_hooks_from_execution(main_case, no_hooks):
    case = main_case
    prepare(case)
    science(case)
    assert plan_science(case) == []
    cfg = case["config"]["tad_staged"]
    cfg["launch_nonce"] = ""
    case["env"].pop("TAD_LAUNCH_NONCE")
    save_config(case)
    options = ["--no-hooks"] if no_hooks else []
    result = run_main(case, "tads_all", *options, tad_budget=None)
    if no_hooks:
        # Existing metadata can expand params before needrun/onstart is reached.
        assert result.returncode != 0 and "controller launch nonce is required" in result.stdout + result.stderr
    else:
        require_ok(result)
        assert "Nothing to be done" in result.stdout + result.stderr
    assert_production_snapshot(case)


def test_real_main_selects_one_producer_and_default_legacy(main_case):
    case = main_case
    cfg = case["config"]
    cfg["tad"].pop("method")
    save_config(case)
    result = run_main(case, "tads_all", "--list-rules")
    require_ok(result)
    names = set(result.stdout.splitlines())
    assert {"prepare_tad", "call_tad", "extract_tad_boundaries", "merge_tad_boundaries", "tads_all"}.issubset(names)
    assert "publish_staged_tad" not in names and "tad_build_windows" not in names
    cfg["tad"]["method"] = "staged"
    cfg["tad_staged"]["phase"] = "science"
    save_config(case)
    result = run_main(case, "tads_all", "--list-rules")
    require_ok(result)
    names = set(result.stdout.splitlines())
    assert {"publish_staged_tad", "tad_build_windows", "tad_hsvm_order"}.issubset(names)
    assert "call_tad" not in names and "prepare_tad" not in names


def test_native_preparation_is_separate_and_shares_original_source_scale(main_case):
    case = main_case
    result = run_main(case, "tad_staged_inputs_all", "--list-rules")
    require_ok(result)
    names = set(result.stdout.splitlines())
    assert {"tad_staged_global_scale", "tad_staged_production_manifest"}.issubset(names)
    assert "tad_build_windows" not in names and "extract_tad_boundaries" not in names
    denied = run_main(case, "tads_all", "--dry-run")
    assert denied.returncode != 0
    prepare(case)
    cfg = case["config"]["tad_staged"]
    scales = list((Path(cfg["root"]) / "scales").glob("*/*/scale.json"))
    assert len(scales) == 2  # same full source across both samples, one per resolution
    assert not list(Path(cfg["root"]).glob("*/*/*/prepare/manifest.json"))


def test_actual_main_multirun_isolation_shared_cpu_and_public_recovery(main_case):
    case = main_case
    prepare(case)
    executed, _ = science(case)
    out = Path(case["config"]["outdir"])
    cfg = case["config"]["tad_staged"]
    for sample in ("S1", "S2"):
        for signal in ("raw", "balanced"):
            for resolution in (4000, 20000):
                label = str(resolution // 1000) + "kb"
                assert (out / "tads" / f"{sample}.{label}.{signal}.3dnetmod.bed").read_text() == f"{sample}:{signal}:{resolution}\n"
                root = Path(cfg["root"]) / sample / signal / label
                order = json.loads((root / "hsvm-order/manifest.json").read_text())
                assert len(order["upstream"]) == 3  # prepare + every run-local MMCP batch
                assert all(str(root) in item["path"] for item in order["upstream"])
                for chrom in ("HC04_A06", "HC04_A07"):
                    hsvm = json.loads((root / "hsvm" / chrom / "manifest.json").read_text())
                    assert any(item["path"] == str(root / "hsvm-order/manifest.json") for item in hsvm["upstream"])
    # No new scientific task on a no-change restart.
    before = {str(path): path.stat().st_mtime_ns for path in Path(cfg["root"]).glob("*/*/*/collect/manifest.json")}
    _, targets = science(case)
    assert targets == []
    assert before == {str(path): path.stat().st_mtime_ns for path in Path(cfg["root"]).glob("*/*/*/collect/manifest.json")}
    # A missing public file must schedule its publisher, not all scientific stages.
    target = out / "tads/S1.4kb.raw.3dnetmod.bedpe"
    expected = target.read_bytes()
    target.unlink()
    science(case)
    assert target.read_bytes() == expected
    assert before == {str(path): path.stat().st_mtime_ns for path in Path(cfg["root"]).glob("*/*/*/collect/manifest.json")}
    # Inspect real generated DAG job properties, rather than source regex claims.
    seen = set()
    blocks = re.split(r"\n(?:localcheckpoint|checkpoint|localrule|rule) ", executed.stdout + executed.stderr)
    for block in blocks:
        if re.match(r"(?:tad_|publish_staged_tad|extract_tad_boundaries|merge_tad_boundaries)", block):
            seen.add(block.split(":", 1)[0])
            threads = re.search(r"threads: (\d+)", block)
            cpu = re.search(r"tad_cpu=(\d+)", block)
            assert cpu, block
            assert int(cpu.group(1)) == (int(threads.group(1)) if threads else 1), block
    assert {"tad_staged_prepare", "tad_build_windows", "tad_qc", "tad_max_gamma", "tad_gps_mmcp",
            "tad_hsvm_order", "tad_hsvm", "tad_collect", "publish_staged_tad",
            "extract_tad_boundaries", "merge_tad_boundaries"}.issubset(seen)


def test_missing_receipt_and_omitted_concrete_forcerun_fail_before_science(main_case):
    case = main_case
    prepare(case)
    case["config"]["tad_staged"]["phase"] = "science"
    save_config(case)
    denied = run_main(case)
    assert denied.returncode != 0 and "resume preflight is required" in denied.stdout + denied.stderr
    denied = run_main(case, "tads_all", "--no-hooks")
    assert denied.returncode != 0 and "resume preflight is required" in denied.stdout + denied.stderr
    assert_production_snapshot(case)
    science(case)
    # Refresh every leaf after the first execution; other keys must not retain
    # the initial full-repair plans when this launch repairs just one leaf.
    assert plan_science(case) == []
    cfg = case["config"]["tad_staged"]
    root = Path(cfg["root"]) / "S1/raw/4kb"
    broken = root / "build/HC04_A06-0000/manifest.json"
    broken.unlink()
    leaf = case["runner"].plan_resume(root / "input/manifest.json", root)
    path = case["root"] / "tmp/repair.json"
    path.write_text(json.dumps(leaf))
    cfg["resume"]["S1/raw/4kb"] = dict(plan=str(path), nonce=leaf["nonce"])
    save_config(case)
    denied = run_main(case)
    assert denied.returncode != 0 and "concrete --forcerun" in denied.stdout + denied.stderr
    assert not broken.exists()
    denied = run_main(case, "tads_all", "--no-hooks")
    assert denied.returncode != 0 and "concrete --forcerun" in denied.stdout + denied.stderr
    assert not broken.exists()
    require_ok(run_main(case, "tads_all", "--no-hooks", "--forcerun", *leaf["force_targets"]))
    assert broken.is_file()
    assert_production_snapshot(case)


def test_actual_main_legacy_reuse_needs_current_readonly_validation_and_no_staged_history(main_case):
    case = main_case
    cfg = case["config"]["tad_staged"]
    cfg.update(phase="science", legacy_reuse={})
    out = Path(case["config"]["outdir"])
    # Synthetic, compute-local read-only validation receipts exercise the DAG
    # consumption contract. They make no claim about historical source content.
    for key in cfg["run_keys"]:
        sample, signal, label = key.split("/")
        outputs = [out / "tads" / f"{sample}.{label}.{signal}.3dnetmod.{suffix}" for suffix in ("bed", "bedpe")]
        for path in outputs:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("already completed legacy fixture\n")
        ready = out / "tad_prepare" / f"{sample}.{label}.{signal}.ready"
        ready.parent.mkdir(parents=True, exist_ok=True)
        ready.write_text(f"sample={sample}\nsignal={signal}\nmcool={case['root'] / 'input.mcool'}\n")
        bound = [*outputs, case["root"] / "input.mcool", ready]
        records = []
        for path in bound:
            stat = path.stat()
            records.append(dict(path=str(path), sha256=case["runner"].sha256(path),
                                stat=[stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns]))
        receipt = case["root"] / "tmp" / (key.replace("/", "-") + "-legacy.json")
        receipt.write_text(json.dumps(dict(kind="legacy-reuse", nonce=cfg["launch_nonce"], run_key=key,
            effective_tad=case["config"]["tad"], mcool=str(case["root"] / "input.mcool"),
            outputs=list(map(str, outputs)), ready_flag=str(ready), identity=records)))
        cfg["legacy_reuse"][key] = str(receipt)
        boundary = out / "tad_boundaries" / f"{sample}.{label}.{signal}.boundaries.bed"
        boundary.parent.mkdir(parents=True, exist_ok=True)
        boundary.write_text("already completed legacy boundary\n")
    for sample in ("S1", "S2"):
        for signal in ("raw", "balanced"):
            (out / "tad_boundaries" / f"{sample}.multires.{signal}.boundaries.bed").write_text("legacy merged\n")
    save_config(case)
    before = {str(path): (path.read_bytes(), path.stat().st_mtime_ns) for path in out.glob("tads/*")}
    result = run_main(case)
    require_ok(result)
    assert "Nothing to be done" in result.stdout + result.stderr
    assert before == {str(path): (path.read_bytes(), path.stat().st_mtime_ns) for path in out.glob("tads/*")}
    assert not Path(cfg["root"]).exists()  # no new scale/settings/checkpoint/provenance
    changed = out / "tads/S1.4kb.raw.3dnetmod.bed"
    changed.write_text("changed after read-only validation\n")
    denied = run_main(case)
    assert denied.returncode != 0 and "changed after validation" in denied.stdout + denied.stderr


def test_actual_standalone_adapter_keeps_arbitrary_manifest_runroot(main_case):
    case = main_case
    prepare(case)
    production = Path(case["config"]["tad_staged"]["root"]) / "S1/raw/4kb/input/manifest.json"
    run = json.loads(production.read_text())
    arbitrary = case["root"] / "results/arbitrary-original-benchmark-root"
    run["run_root"] = str(arbitrary)
    source = case["root"] / "tmp/standalone-input.json"
    source.write_text(json.dumps(run))
    receipt = case["runner"].plan_resume(source, arbitrary)
    plan = case["root"] / "tmp/standalone-plan.json"
    plan.write_text(json.dumps(receipt))
    env = dict(case["env"], TAD_RESUME_NONCE=receipt["nonce"])
    result = subprocess.run([str(WORKFLOW_PYTHON), "-m", "snakemake", "--snakefile", str(case["root"] / "rules/tad_staged.smk"),
        "--config", "manifest=" + str(source), "output_dir=" + str(arbitrary), "science_python=" + sys.executable,
        "resume_plan=" + str(plan), "resume_nonce=" + receipt["nonce"], "--cores", "19", "--resources", "tad_cpu=19",
        "--forcerun", *receipt["force_targets"]], cwd=case["root"], env=env, text=True, capture_output=True, timeout=300)
    require_ok(result)
    assert (arbitrary / "collect/tads.bed").read_text() == "S1:raw:4000\n"
    assert not (arbitrary / "S1/raw/4kb").exists()
