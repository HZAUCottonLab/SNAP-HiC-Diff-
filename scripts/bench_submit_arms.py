#!/usr/bin/env python3
"""Submit the two benchmark arms and record their scheduler cost.

Arm R is one 37-CPU Donau job running the frozen original drivers.
Arm N is one 1-CPU controller job; Snakemake dispatches every rule through
`--executor cluster-generic` as its own Donau job, so the N arm occupies many
allocations at once and each rule's cost is recorded separately.

Nothing here decides which arm is better. It submits, waits, and writes
`resources.jsonl` next to the arm output; comparison reads that afterwards.

Usage:
    python scripts/bench_submit_arms.py --root results/<exp>/<root> --repeat 1
"""
from argparse import ArgumentParser
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

import tad_staged_cluster as cluster

ARMS = ("R", "N")


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def arm_manifest(experiment, root, arm, repeat):
    """Clone the prepared manifest so this arm writes into its own tree."""
    base = read_json(experiment)
    output = root / f"{arm}{repeat}"
    clone = dict(base, run_root=str(output), experiment_path=str(root / f"{arm}{repeat}.json"),
                 validation_trace=False)
    write_json(root / f"{arm}{repeat}.json", clone)
    return clone, output


def arm_command(manifest, arm, manifest_path, output):
    if arm == "R":
        return [str(manifest["science_python"]), str(REPO / "scripts/benchmark_3dnetmod_staged.py"),
                "reference", "--experiment", str(manifest_path), "--output-dir", str(output)]
    return [str(manifest["workflow_python"]), "-B", str(REPO / "scripts/bench_launch_staged.py"),
            "--manifest", str(manifest_path), "--output", str(output),
            "--threads", str(cluster.worker_budget("cluster"))]


def arm_cpus(arm):
    """R takes the whole budget; N's controller is one core and its workers ask for their own."""
    return cluster.reference_cpus() if arm == "R" else cluster.CONTROLLER_CPUS


def arm_env(manifest, arm, root, output):
    env = cluster.runtime_env(root / ".runtime" / output.name)
    env["TAD_BENCHMARK_TIMING"] = "1"
    if arm == "N":
        env["TAD_CLUSTER_LOG_DIR"] = str(cluster.owned_output(
            REPO / "logs/3dnetmod-snakemake-10mb" / root.name / "cluster" / output.name))
    return env


def collect(manifest, arm, root_job, logs, root, output_name):
    """Read every allocation this arm held, including the dispatched N workers.

    The worker ledger is written by `submit_tad_job.py` under
    `TAD_CLUSTER_LOG_DIR`, which `arm_env` points at the project log tree, not
    at the Donau stage-log directory this function also receives.
    """
    rows = [dict(root_job, role="reference" if arm == "R" else "controller")]
    ledger = (cluster.owned_output(REPO / "logs/3dnetmod-snakemake-10mb" / root.name
                                   / "cluster" / output_name / "submissions.tsv")
              if arm == "N" else Path(logs) / "submissions.tsv")
    if arm == "N" and ledger.is_file():
        for line in ledger.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            job_id, cpus, rule, _wrapper = line.split("\t")
            job = cluster.query_job(job_id)
            rows.append(dict(job, role=rule, requested_cpus=int(cpus)))
    return rows


def usage_row(job):
    """Flatten the Donau fields the comparison needs; keep the raw packet beside it."""
    usage = job.get("totalResUsage") or {}
    groups = job.get("resGroups") or [{}]
    nodes = [item for group in groups for item in group.get("nodeResUsages", [])]
    requested = sum(int(group.get("resReq", {}).get("cpu", 0)) for group in groups)
    return {
        "job_id": str(job.get("jobId")), "role": job.get("role"), "state": job.get("state"),
        "requested_cpus": requested, "nodes": [item.get("execNode") for item in nodes],
        "submit_utc": job.get("createTime"), "start_utc": job.get("startTime"), "end_utc": job.get("endTime"),
        "cpu_seconds": float(usage.get("userCpuTimeTotal", 0.)) + float(usage.get("systemCpuTimeTotal", 0.)),
        "wallclock_seconds": usage.get("wallclockDurationTotal"),
        "mem_max_mb": max([float(item.get("memMax", 0.)) for item in nodes]
                          or [float(usage.get("memMaxTotal", 0.))]),
        "mem_avg_mb": max([float(item.get("memAvg", 0.)) for item in nodes]
                          or [float(usage.get("memAvgTotal", 0.))]),
        "raw_scheduler": job,
    }


def run_arm(experiment, root, arm, repeat, *, interval, timeout, job_id=None, reuse=False):
    manifest, output = arm_manifest(experiment, root, arm, repeat)
    manifest_path = root / f"{arm}{repeat}.json"
    control = root / "control" / arm
    logs = root / "logs" / arm
    env = arm_env(manifest, arm, root, output)
    command = arm_command(manifest, arm, manifest_path, output)
    if job_id is None:
        job_id = cluster.submit_job(command, arm_cpus(arm), control, logs, env=env)
        print(f"[{arm}{repeat}] submitted job {job_id} ({arm_cpus(arm)} cpus)", flush=True)
    else:
        print(f"[{arm}{repeat}] reusing completed job {job_id}", flush=True)
    job = cluster.query_job(job_id) if reuse else cluster.wait_for_job(job_id, interval=interval, timeout=timeout)
    print(f"[{arm}{repeat}] job {job_id} ended {job['state']}", flush=True)
    rows = collect(manifest, arm, job, logs, root, output.name)
    path = root / f"{arm}{repeat}-resources.jsonl"
    with path.open("w", encoding="utf-8") as handle:
        for row in rows:
            handle.write(json.dumps(usage_row(row), ensure_ascii=False) + "\n")
    write_json(root / f"{arm}{repeat}-job.json", {
        "arm": arm, "repeat": repeat, "job_id": job_id, "state": job["state"],
        "resources": str(path), "allocations": len(rows),
        "recorded_utc": datetime.now(timezone.utc).isoformat()})
    return job, rows


def main(argv=None):
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument("--arms", nargs="+", choices=ARMS, default=list(ARMS))
    parser.add_argument("--poll-seconds", type=int, default=120)
    parser.add_argument("--timeout-seconds", type=int, default=1500000)
    args = parser.parse_args(argv)

    root = cluster.owned_output((REPO / args.root) if not args.root.is_absolute() else args.root)
    experiment = root / "experiment.json"
    if not experiment.is_file():
        raise RuntimeError(f"prepare must produce {experiment} first")
    from benchmark_3dnetmod_staged import verify_frozen_sources
    verify_frozen_sources(read_json(experiment))

    failed = []
    for arm in args.arms:
        job, _rows = run_arm(experiment, root, arm, args.repeat,
                             interval=args.poll_seconds, timeout=args.timeout_seconds)
        if job["state"] != "SUCCEEDED":
            failed.append(f"{arm}{args.repeat}:{job['state']}")
    if failed:
        raise RuntimeError("arms did not all succeed; evidence retained: " + ", ".join(failed))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
