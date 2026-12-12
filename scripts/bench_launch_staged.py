#!/usr/bin/env python3
"""Launch the N arm as one tiny controller plus one Donau job per rule.

This is the normal Snakemake cluster-generic flow the benchmark is meant to
measure: the controller runs on its own 1-CPU allocation and dispatches every
rule instance through `config/dsub_submit_tad.sh`, which appends each
submission to a ledger so the per-stage cost can be read back afterwards.

The controller performs the same resume preflight the staged launcher does,
because `rules/tad_staged.smk` refuses to start without its receipt.
"""
from argparse import ArgumentParser
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

import tad_staged_cluster as cluster


def require_compute_node():
    if platform.node().lower().startswith(("cli-", "login")):
        raise RuntimeError("the staged controller must run on a compute allocation")


def resume_receipt(manifest, manifest_path, output, env):
    """Run the reviewed resume preflight and persist its receipt."""
    result = subprocess.run(
        [str(manifest.get("science_python", cluster.SCIENCE_PYTHON)), "-B",
         str(REPO / "scripts/run_3dnetmod_staged.py"), "--stage", "resume-check",
         "--manifest", str(manifest_path), "--output-dir", str(output)],
        cwd=REPO, env=env, text=True, capture_output=True, check=True)
    resume = json.loads(result.stdout)
    receipt = Path(output) / "resume-checks" / (resume["nonce"] + ".json")
    receipt.parent.mkdir(parents=True, exist_ok=True)
    receipt.write_text(json.dumps(resume, indent=2) + "\n", encoding="utf-8")
    return receipt, resume


def workflow_interpreter(manifest):
    """Pick the interpreter that can actually run Snakemake.

    The experiment config need not name a workflow interpreter; when it does
    not, `prepare` records the science interpreter, which has no Snakemake.
    Probing here keeps that config omission from stranding the controller.
    """
    configured = str(manifest.get("workflow_python") or "")
    candidates = [path for path in (configured, str(cluster.WORKFLOW_PYTHON)) if path]
    for path in candidates:
        probe = subprocess.run([path, "-c", "import snakemake"], capture_output=True)
        if probe.returncode == 0:
            return path
    raise RuntimeError("no configured interpreter can import snakemake: " + ", ".join(candidates))


def snakemake_command(manifest, manifest_path, output, receipt, resume, threads):
    # The cluster-generic plugin appends its own quoted "{jobscript}" to the
    # submit command, and "{jobscript}" is not a formattable wildcard. Naming it
    # here would either raise on formatting or pass the path twice.
    submit = "bash " + str(REPO / "config/dsub_submit_tad.sh") + " {threads} {rule}"
    status = "bash " + str(REPO / "config/dsub_status.sh")
    command = [
        workflow_interpreter(manifest), "-m", "snakemake",
        "--snakefile", str(REPO / "rules/tad_staged.smk"),
        "--config", f"manifest={manifest_path}", f"output_dir={output}",
        f"science_python={manifest.get('science_python', cluster.SCIENCE_PYTHON)}",
        f"resume_plan={receipt}", f"resume_nonce={resume['nonce']}",
        "--cores", str(threads), "--resources", f"tad_cpu={cluster.worker_budget('cluster')}",
        "--local-cores", str(cluster.CONTROLLER_CPUS),
        "--latency-wait", "60", "--scheduler", "greedy",
        "--executor", "cluster-generic", "--jobs", str(cluster.worker_budget("cluster")),
        "--cluster-generic-submit-cmd", submit,
        "--cluster-generic-status-cmd", status,
    ]
    if resume["force_targets"]:
        command += ["--forcerun", *resume["force_targets"]]
    return command


def main(argv=None):
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=cluster.worker_budget("cluster"))
    parser.add_argument("--dry-run", action="store_true",
                        help="render the job plan without submitting any Donau job")
    args = parser.parse_args(argv)
    require_compute_node()

    manifest_path = args.manifest.resolve()
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    output = args.output.resolve()
    if Path(manifest["run_root"]).resolve() != output:
        raise ValueError("manifest.run_root must match --output")

    logs = cluster.owned_output(
        Path(os.environ["TAD_CLUSTER_LOG_DIR"]) if os.environ.get("TAD_CLUSTER_LOG_DIR")
        else REPO / "logs/3dnetmod-snakemake-10mb" / output.parent.parent.name / "cluster" / output.name)
    logs.mkdir(parents=True, exist_ok=True)
    env = cluster.runtime_env(REPO / "tmp/3dnetmod-staged/cluster-runtime" / output.parent.name / output.name)
    env["TAD_CLUSTER_LOG_DIR"] = str(logs)
    env["TAD_BENCHMARK_TIMING"] = "1"

    receipt, resume = resume_receipt(manifest, manifest_path, output, env)
    env["TAD_RESUME_NONCE"] = resume["nonce"]
    print(json.dumps({"resume_preflight": {"receipt": str(receipt),
        "seconds": resume["preflight_seconds"], "force_targets": resume["force_targets"],
        "ledger": str(logs / "submissions.tsv")}}), file=sys.stderr, flush=True)

    command = snakemake_command(manifest, manifest_path, output, receipt, resume, args.threads)
    if args.dry_run:
        command.append("--dry-run")
    return subprocess.run(command, cwd=REPO, env=env).returncode


if __name__ == "__main__":
    raise SystemExit(main())
