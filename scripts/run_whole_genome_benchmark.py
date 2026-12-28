#!/usr/bin/env python3
"""Resumable driver for the L128 whole-genome R/N benchmark (plan Task 7).

Stages run in dependency order; each stage's evidence file gates the next.
Heavy work is submitted to the Donau `arm` queue through the reviewed
tad_staged_cluster submission path, which is idempotent per task hash, so a
re-run after an interruption re-attaches to the same job instead of
resubmitting. Nothing here encodes a genome shape: chromosome and
superregion counts come from the prepared manifest.

Stages:
  disk      compute-node disk/scale preflight for the prepared experiment
  prepare   freeze sources, render settings, write experiment.json
  verify    instrumented R1+N1 run producing comparison.json and shards
  paired    six timed runs (R1 N1 N2 R2 R3 N3) producing timings/*.json
  summary   render docs/performance/3dnetmod-whole-genome-benchmark-results.md
"""
from argparse import ArgumentParser
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys
import time

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

import tad_staged_cluster as cluster

STAGES = ("prepare", "disk", "verify", "paired", "summary")


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def submit(stage, command, cpus, root, control_root, *, interval, timeout):
    """Submit one stage job and block until it finishes or times out.

    Control and log directories sit beside the experiment root, never inside
    it: `prepare` refuses a non-empty experiment directory.
    """
    control = control_root / stage
    logs = control_root / (stage + "-logs")
    control.mkdir(parents=True, exist_ok=True)
    logs.mkdir(parents=True, exist_ok=True)
    marker = control / "done.json"
    if marker.is_file():
        done = read_json(marker)
        if done.get("status") == "SUCCEEDED":
            print(f"[{stage}] already complete: {marker}", flush=True)
            return done
        raise RuntimeError(f"[{stage}] prior attempt recorded {done.get('status')}; inspect, do not retry silently")
    env = cluster.runtime_env(control / "runtime")
    env["TAD_TOTAL_CPU_BUDGET"] = str(cluster.TOTAL_CPU_BUDGET)
    env["TAD_CONTROLLER_CPUS"] = str(cluster.CONTROLLER_CPUS)
    job_id = cluster.submit_job(command, cpus, control, logs, env=env)
    record = {"stage": stage, "job_id": job_id, "command": [str(item) for item in command],
              "cpus": cpus, "submitted_utc": datetime.now(timezone.utc).isoformat()}
    write_json(control / "driver-job.json", record)
    print(f"[{stage}] submitted job {job_id} ({cpus} cpus); waiting", flush=True)
    job = cluster.wait_for_job(job_id, interval=interval, timeout=timeout)
    write_json(control / "driver-result.json", dict(record, job=job))
    if job["state"] not in {"SUCCEEDED"}:
        raise RuntimeError(f"[{stage}] job {job_id} ended {job['state']}; evidence retained in {control}")
    write_json(marker, {"status": "SUCCEEDED", "job_id": job_id,
                        "finished_utc": datetime.now(timezone.utc).isoformat()})
    return {"status": "SUCCEEDED", "job_id": job_id, "job": job}


def disk_command(experiment, output):
    """Report free space and the prepared experiment's scale on a compute node.

    Resolution, chromosome set and bin count come from the manifest and the
    input mcool, so this works unchanged for any genome.
    """
    probe = (
        "import json,shutil,sys;"
        "from pathlib import Path;"
        "import cooler;"
        "manifest=json.loads(Path(sys.argv[1]).read_text());"
        "uri=manifest['input_uri'];"
        "clr=cooler.Cooler(uri);"
        "resolution=int(manifest['resolution']);"
        "bins=int(int(clr.chroms()[:]['length'].sum())//resolution);"
        "print(json.dumps({'free_bytes':shutil.disk_usage(str(Path.cwd())).free,"
        "'resolution':resolution,'bin_count':bins,"
        "'chromosome_count':len(clr.chroms())}))"
    )
    return [str(output["science_python"]), "-c", probe, str(experiment)]


def summary_rows(timings):
    rows = []
    for row in sorted(timings, key=lambda item: (item["arm"], item["repeat"])):
        wall = float(row["wall_seconds"])
        cpu = float(row["cpu_seconds"])
        rows.append({"arm": row["arm"], "repeat": row["repeat"],
                     "wall_seconds": wall, "cpu_seconds": cpu,
                     "active_cores": cpu / wall if wall else None,
                     "allocated_core_hours": row.get("allocated_core_hours"),
                     "peak_rss_kb": row.get("peak_rss_kb"),
                     "requested_cpus": row.get("requested_cpus")})
    return rows


def render_summary(experiment, root, output):
    timings = [read_json(path) for path in sorted((root / "timings").glob("*.json"))]
    if not timings:
        raise RuntimeError("no timings recorded; run the paired stage first")
    comparison = read_json(root / "comparison.json") if (root / "comparison.json").is_file() else {}
    rows = summary_rows(timings)
    lines = ["# L128 whole-genome 3DNetMod R/N benchmark", "",
             f"Experiment: `{experiment}`", "",
             f"Scientific gate: `{comparison.get('status')}` "
             f"(missing={comparison.get('missing_tasks')}, extra={comparison.get('extra_tasks')}, "
             f"first_divergence={comparison.get('first_divergence')})", "",
             "| arm | repeat | wall (s) | CPU seconds | active cores | allocated core-hours | peak RSS (kB) | requested cpus |",
             "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for row in rows:
        active = "n/a" if row["active_cores"] is None else f"{row['active_cores']:.2f}"
        lines.append("| {} | {} | {:.1f} | {:.1f} | {} | {} | {} | {} |".format(
            row["arm"], row["repeat"], row["wall_seconds"], row["cpu_seconds"], active,
            row["allocated_core_hours"], row["peak_rss_kb"], row["requested_cpus"]))
    lines += ["", "CPU seconds use the GNU time process-tree reading. R's value covers the whole run; "
              "arm N's covers its workers. A ratio of the two compares different bases.", ""]
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(lines), encoding="utf-8")
    return output


def main(argv=None):
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=REPO / "config/tad-whole-genome-l128.yaml")
    parser.add_argument("--root", type=Path, required=True,
                        help="experiment root under results/, e.g. results/3dnetmod-whole-genome-l128/20261018-v1")
    parser.add_argument("--stages", nargs="+", choices=STAGES, default=["disk", "prepare", "verify", "paired"])
    parser.add_argument("--poll-seconds", type=int, default=60)
    parser.add_argument("--timeout-seconds", type=int, default=259200)
    args = parser.parse_args(argv)

    root = cluster.owned_output((REPO / args.root) if not args.root.is_absolute() else args.root)
    experiment = root / "experiment.json"
    control_root = cluster.owned_output(root.parent / (root.name + "-driver"))
    control_root.mkdir(parents=True, exist_ok=True)
    science_python = cluster.SCIENCE_PYTHON
    benchmark = REPO / "scripts/benchmark_3dnetmod_staged.py"

    for stage in args.stages:
        if stage == "prepare":
            command = [str(science_python), str(benchmark), "prepare",
                       "--config", str(args.config), "--experiment", str(experiment)]
            submit("prepare", command, 1, root, control_root, interval=args.poll_seconds, timeout=args.timeout_seconds)
        elif stage == "disk":
            if not experiment.is_file():
                raise RuntimeError("prepare must produce experiment.json before the disk preflight")
            submit("disk", disk_command(experiment, {"science_python": science_python}), 1, root, control_root,
                   interval=args.poll_seconds, timeout=args.timeout_seconds)
        elif stage == "verify":
            command = [str(science_python), str(benchmark), "verify", "--experiment", str(experiment)]
            submit("verify", command, cluster.TOTAL_CPU_BUDGET, root, control_root,
                   interval=args.poll_seconds, timeout=args.timeout_seconds)
        elif stage == "paired":
            command = [str(science_python), str(benchmark), "paired", "--experiment", str(experiment)]
            submit("paired", command, cluster.TOTAL_CPU_BUDGET, root, control_root,
                   interval=args.poll_seconds, timeout=args.timeout_seconds)
        elif stage == "summary":
            destination = REPO / "docs/performance/3dnetmod-whole-genome-benchmark-results.md"
            print(render_summary(experiment, root, destination), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
