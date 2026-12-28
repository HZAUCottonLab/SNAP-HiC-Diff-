"""Single-manifest adapter for the same native core used by the main workflow."""
import json
from pathlib import Path
import sys
import os

PROJECT = Path(workflow.basedir).parent.resolve()
sys.path.insert(0, str(PROJECT / "scripts"))
from run_3dnetmod_staged import prepare_dependencies
from tad_staged_cluster import worker_budget
from tad_staged_config import check_resume, force_targets_applied, manifest_binding, owned_root, run_key, STAGE_DIRS

# Only this standalone adapter has a single manifest; the core has none.
_standalone_root = owned_root(config["output_dir"], PROJECT)
_standalone_source = Path(config["manifest"]).resolve()
_standalone_run = json.loads(_standalone_source.read_text())
_standalone_key = run_key(_standalone_run["sample"], _standalone_run["signal"],
                          str(int(_standalone_run["resolution"]) // 1000) + "kb")
manifest_binding(_standalone_source, _standalone_root, _standalone_key)
TAD_STAGED_PATTERN = str(_standalone_root)
TAD_STAGED_PYTHON = config.get("science_python", str(PROJECT / ".snakemake/tad-staged-validation-20261012/bin/python"))
TAD_STAGED_RUNNER = str(PROJECT / "scripts/run_3dnetmod_staged.py")
TAD_STAGED_GAMMA_CPUS = int(config.get("gamma_cpus", 5))
# Worker core ceiling; the launcher renders the same budget into --cores/--resources.
TAD_STAGED_WORKER_BUDGET = int(config.get("worker_budget", worker_budget("cluster")))
if not 1 <= TAD_STAGED_GAMMA_CPUS <= TAD_STAGED_WORKER_BUDGET:
    raise ValueError(f"gamma_cpus must be within the shared {TAD_STAGED_WORKER_BUDGET}-CPU worker budget")
resume_path = config.get("resume_plan")
hooks_disabled = getattr(getattr(workflow, "execution_settings", None), "no_hooks", False) or "--no-hooks" in sys.argv
historical = any((_standalone_root / name).exists() for name in STAGE_DIRS)
if resume_path:
    if config.get("resume_nonce") != os.environ.get("TAD_RESUME_NONCE"):
        raise ValueError("resume receipt does not match this launch; use the staged launcher")
    _standalone_resume = check_resume(resume_path, config.get("resume_nonce"), _standalone_source, _standalone_root)
elif historical or hooks_disabled:
    raise ValueError("compute-node resume preflight is required; use the staged launcher")
else:
    print("Fresh dry-run only: the staged launcher must perform compute-node resume preflight before execution.")


def tad_staged_run_dir(wc):
    return _standalone_root


def tad_staged_run_wildcards(wc):
    return {}


def tad_staged_bind(value, wc):
    if (run_key(value["sample"], value["signal"], str(int(value["resolution"]) // 1000) + "kb") != _standalone_key
            or Path(value["run_root"]).resolve() != _standalone_root):
        raise ValueError("prepared run does not match standalone manifest")


def tad_staged_manifest(wc):
    return str(_standalone_source)


def tad_staged_dependencies(wc):
    return prepare_dependencies(_standalone_run) + [str(PROJECT / "scripts/tad_staged_config.py"),
        str(PROJECT / "rules/tad_staged_core.smk"), str(PROJECT / "rules/tad_staged.smk")]


onstart:
    if not resume_path:
        raise ValueError("compute-node resume preflight is required before execution; use the staged launcher")
    check_resume(resume_path, config.get("resume_nonce"), _standalone_source, _standalone_root)
    force_targets_applied(_standalone_resume, sys.argv)


rule all:
    input:
        str(_standalone_root / "collect/manifest.json"),
        str(_standalone_root / "collect/tads.bed"),
        str(_standalone_root / "collect/tads.bedpe"),
        str(_standalone_root / "collect/boundaries.bed")
    default_target: True


include: "tad_staged_core.smk"
