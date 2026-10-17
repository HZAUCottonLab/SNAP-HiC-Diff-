#!/usr/bin/env python3
"""Donau R/N orchestration. Login-node commands use the standard library only.

`run` submits/waits on the unallocated login host. Actual scientific validation
and reporting execute in separate compute jobs, after timed jobs have finished.
`launch` executes the candidate inside its reviewed allocation. N reserves one
controller and shares the remainder (worker budget) across remote stage jobs;
R runs alone in a single total-budget job. Budgets come from the environment so
any genome can request the cores its experiment config declares.
"""
from argparse import ArgumentParser
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shlex
import subprocess
import sys
import time

REPO = Path(__file__).resolve().parents[1]
SCIENCE_PYTHON = REPO / ".snakemake/tad-staged-validation-20261012/bin/python"
WORKFLOW_PYTHON = REPO / ".snakemake/tad-staged-workflow-20261012/bin/python"
LEGACY_LIB = "/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.snakemake/conda/0f154afb31ac5d520a1306810f9ef08b_/lib"
LIVE = {"PENDING", "WAITING", "RUNNING", "SUSPENDED", "STOPPED"}
FAILED = {"FAILED", "CANCELED", "CANCELLED", "ENDED"}
SEQUENCE = (("R", 1), ("N", 1), ("N", 2), ("R", 2), ("R", 3), ("N", 3))
# Global CPU budget, including the controller. Defaults keep the 20-CPU pilot.
TOTAL_CPU_BUDGET = int(os.environ.get("TAD_TOTAL_CPU_BUDGET", "20"))
CONTROLLER_CPUS = int(os.environ.get("TAD_CONTROLLER_CPUS", "1"))


def worker_budget(mode):
    """Worker-core ceiling for a launch mode; cluster reserves the controller."""
    if mode == "cluster":
        return TOTAL_CPU_BUDGET - CONTROLLER_CPUS
    return TOTAL_CPU_BUDGET


def accepts_worker_cpus(cpus):
    return 1 <= int(cpus) <= worker_budget("cluster")


def reference_cpus():
    """R runs alone, so it may take the whole budget rather than one core less."""
    return TOTAL_CPU_BUDGET


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def digest(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def owned_output(path):
    path = Path(path).resolve()
    if not any(root in path.parents for root in (REPO / "results", REPO / "tmp", REPO / "logs")):
        raise ValueError("output must be in this account's project results/tmp/logs: " + str(path))
    return path


def runtime_env(runtime_dir):
    env = os.environ.copy()
    env["PATH"] = f"{REPO}/tmp/3dnetmod-staged/tools/bin:/opt/batch/cli/bin:/usr/bin:/bin"
    env["LD_LIBRARY_PATH"] = env.get("TAD_RUNTIME_LD_LIBRARY_PATH", LEGACY_LIB)
    env["TAD_RUNTIME_LD_LIBRARY_PATH"] = env["LD_LIBRARY_PATH"]
    env.update(PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[key] = "1"
    for key, leaf in (("TMPDIR", "tmp"), ("XDG_CACHE_HOME", "cache"), ("MPLCONFIGDIR", "matplotlib")):
        path = owned_output(Path(runtime_dir) / leaf)
        path.mkdir(parents=True, exist_ok=True)
        env[key] = str(path)
    return env


def shell_script(command, env):
    lines = ["#!/usr/bin/env bash", "set -euo pipefail", "cd -- " + shlex.quote(str(REPO))]
    keys = ("PATH", "LD_LIBRARY_PATH", "TAD_RUNTIME_LD_LIBRARY_PATH", "PYTHONDONTWRITEBYTECODE", "PYTHONNOUSERSITE", "OMP_NUM_THREADS",
            "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
            "TMPDIR", "XDG_CACHE_HOME", "MPLCONFIGDIR", "TAD_CLUSTER_LOG_DIR", "TAD_BENCHMARK_TIMING", "TAD_RESUME_NONCE", "TAD_LAUNCH_NONCE", "TAD_PRODUCTION_LAUNCH",
            "TAD_TOTAL_CPU_BUDGET", "TAD_CONTROLLER_CPUS")
    for key in keys:
        if key in env:
            lines.append("export " + key + "=" + shlex.quote(str(env[key])))
    # The child re-imports this module; without these it silently falls back to
    # the pilot default and rejects every worker sized for the current budget.
    lines.append(f"export TAD_TOTAL_CPU_BUDGET={shlex.quote(str(TOTAL_CPU_BUDGET))}")
    lines.append(f"export TAD_CONTROLLER_CPUS={shlex.quote(str(CONTROLLER_CPUS))}")
    lines.append("exec " + shlex.join(list(map(str, command))))
    return "\n".join(lines) + "\n"


def run_text(command):
    return subprocess.check_output(list(map(str, command)), text=True)


def jobs_from_reply(payload):
    """Validate every complete Donau packet before returning its ordered rows."""
    if isinstance(payload, str):
        decoder = json.JSONDecoder()
        packets, offset = [], 0
        while offset < len(payload):
            if payload[offset] in " \t\r\n":
                offset += 1
                continue
            packet, offset = decoder.raw_decode(payload, offset)
            packets.append(packet)
        if not packets:
            raise ValueError("empty Donau reply")
    else:
        packets = [payload]
    result = []
    for payload in packets:
        if not isinstance(payload, dict) or payload.get("code") != "success":
            raise ValueError("Donau did not return successful job details")
        errors = payload.get("errorData", {})
        if not isinstance(errors, (dict, list)) or errors:
            raise ValueError("Donau did not return successful job details")
        data = payload.get("data")
        if isinstance(data, list):
            rows = data
        elif isinstance(data, dict):
            errors = data.get("errorData", {})
            if not isinstance(errors, (dict, list)) or errors:
                raise ValueError("Donau did not return successful job details")
            rows = data.get("successData")
        else:
            raise ValueError("invalid Donau data envelope")
        if not isinstance(rows, list) or any(not isinstance(row, dict) for row in rows):
            raise ValueError("invalid Donau job records")
        result.extend(rows)
    return result


def query_job(job_id, runner=run_text):
    if not re.fullmatch(r"[0-9]+", str(job_id)):
        raise ValueError("invalid Donau job ID")
    rows = jobs_from_reply(runner(["djob", "-J", "-ll", str(job_id)]))
    matches = [row for row in rows if str(row.get("jobId")) == str(job_id)]
    if len(matches) != 1:
        raise ValueError("missing or duplicate Donau job detail")
    return matches[0]


def utc_seconds(value):
    if not isinstance(value, str) or value in {"", "-"}:
        raise ValueError("missing Donau UTC timestamp")
    parsed = datetime.fromisoformat(value.replace("Z", "+00:00"))
    if parsed.tzinfo is None or parsed.utcoffset().total_seconds() != 0:
        raise ValueError("Donau timestamp lacks UTC offset")
    return parsed.timestamp()


def resource_record(job, *, parent_job_id=None, role="worker", expected_cpus=None):
    """Parse the actual Donau schema. `coreHours` is preserved, never trusted."""
    if job["state"] != "SUCCEEDED":
        raise ValueError("resources require a successfully completed job: " + str(job["jobId"]))
    submitted, start, end = (utc_seconds(job[key]) for key in ("createTime", "startTime", "endTime"))
    if not submitted <= start <= end or job["queue"] != "arm":
        raise ValueError("invalid ARM queue or job timestamps")
    groups = job["resGroups"]
    if not groups or any(group.get("replica", 1) != 1 for group in groups):
        raise ValueError("only verified single-replica ARM allocations are supported")
    def cpu(value):
        if isinstance(value, bool) or int(value) != float(value) or int(value) < 1:
            raise ValueError("scheduler CPU fields must be positive integers")
        return int(value)
    requested = sum(cpu(group["resReq"]["cpu"]) for group in groups)
    allocated = sum(cpu(group["resAlloc"]["cpu"]) for group in groups)
    if requested < 1 or allocated < 1 or expected_cpus is not None and requested != expected_cpus:
        raise ValueError("scheduler CPU request differs from reviewed workload")
    usage = job["totalResUsage"]
    nodes = [item for group in groups for item in group.get("nodeResUsages", [])]
    return {"job_id": str(job["jobId"]), "job_name": job["jobName"], "role": role, "raw_scheduler": job,
        "parent_job_id": None if parent_job_id is None else str(parent_job_id),
        "queue": job["queue"], "state": job["state"], "submitted": submitted, "start": start, "end": end,
        "queue_seconds": start - submitted, "requested_cpus": requested, "allocated_cpus": allocated,
        "allocated_core_hours": allocated * (end - start) / 3600.,
        "requested_core_hours": requested * (end - start) / 3600.,
        "cpu_seconds": float(usage["userCpuTimeTotal"]) + float(usage["systemCpuTimeTotal"]),
        "mem_max_mb": max([float(item["memMax"]) for item in nodes] or [float(usage["memMaxTotal"])]),
        "reported_total_mem_max_mb": usage["memMaxTotal"], "mem_unit": "MB",
        "memory_requests_mb": [group["resReq"].get("mem") for group in groups],
        "memory_limits_mb": [group.get("resLimit", {}).get("mem") for group in groups],
        "nodes": [item["execNode"] for item in nodes], "task_exec_nodes": job["taskExecNodes"],
        "scheduler_wallclock_seconds": usage["wallclockDurationTotal"],
        "raw_coreHours_uninterpreted": usage.get("coreHours")}


def concurrency_timeline(jobs, cap=None):
    cap = TOTAL_CPU_BUDGET if cap is None else cap
    events = []
    for job in jobs:
        if job["end"] == job["start"]:
            continue
        events.extend([(job["start"], job["allocated_cpus"], job["job_id"]),
                       (job["end"], -job["allocated_cpus"], job["job_id"])])
    current, maximum, timeline = 0, 0, []
    for timestamp, delta, job_id in sorted(events, key=lambda event: (event[0], event[1])):
        current += delta
        maximum = max(maximum, current)
        timeline.append({"time": timestamp, "allocated_cpus": current, "job_id": job_id})
    if maximum > cap:
        raise ValueError(f"actual allocated CPU concurrency {maximum} exceeds {cap}")
    return {"maximum_allocated_cpus": maximum, "events": timeline, "cap": cap}


def wait_for_job(job_id, *, runner=run_text, sleep=time.sleep, interval=15, timeout=86400):
    deadline, unknown = time.monotonic() + timeout, 0
    while time.monotonic() < deadline:
        try:
            job = query_job(job_id, runner)
            state = job["state"]
            if state == "SUCCEEDED":
                return job
            if state in FAILED:
                raise RuntimeError(f"Donau job {job_id} failed: {state}")
            if state not in LIVE:
                raise ValueError("unknown Donau job state: " + str(state))
            unknown = 0
        except (ValueError, KeyError, subprocess.CalledProcessError):
            unknown += 1
            if unknown >= 3:
                raise RuntimeError(f"cannot establish job {job_id} state; no replacement submitted")
        sleep(interval)
    raise TimeoutError(f"job {job_id} still needs observation; no replacement submitted")


def acquire_submit_lock(lock, *, timeout=30, monotonic=time.monotonic, sleep=time.sleep):
    deadline = monotonic() + timeout
    while True:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            return
        except BlockingIOError:
            remaining = deadline - monotonic()
            if remaining <= 0:
                raise TimeoutError("submission lock unavailable after bounded wait; no job submitted")
            sleep(min(.05, remaining))


def submit_job(command, cpus, control, logs, *, runner=run_text, env=None, lock_timeout=30):
    """Submit/reuse one durable job identity. Lost replies cannot cause resubmit."""
    control, logs = owned_output(control), owned_output(logs)
    if isinstance(cpus, bool) or not isinstance(cpus, int) or not 1 <= cpus <= TOTAL_CPU_BUDGET:
        raise ValueError(f"CPU request must be an integer in 1..{TOTAL_CPU_BUDGET}")
    control.mkdir(parents=True, exist_ok=True)
    logs.mkdir(parents=True, exist_ok=True)
    env = env or runtime_env(control / "runtime")
    script = shell_script(command, env)
    task_hash = hashlib.sha256(script.encode() + str(cpus).encode()).hexdigest()
    name = "tad_cluster_" + task_hash[:20]
    with (control / "submit.lock").open("a") as lock:
        acquire_submit_lock(lock, timeout=lock_timeout)
        marker = control / "job.json"
        if marker.is_file():
            recorded = read_json(marker)
            if recorded["task_hash"] != task_hash:
                raise ValueError("existing job identity conflicts with command/resources")
            job = query_job(recorded["job_id"], runner)
            if job["state"] in FAILED:
                raise RuntimeError("previous failed job is retained; no automatic retry")
            if job["state"] not in LIVE | {"SUCCEEDED"}:
                raise RuntimeError("unknown existing job state; no duplicate submission")
            return recorded["job_id"]
        rows = jobs_from_reply(runner(["djob", "-J"]))
        matching = [row for row in rows if row.get("jobName") == name]
        if len(matching) > 1:
            raise ValueError("multiple scheduler jobs have this scientific task identity")
        if matching:
            job = matching[0]
            if job["state"] not in LIVE | {"SUCCEEDED"}:
                raise RuntimeError("same task previously failed or has unknown state")
            result = {"task_hash": task_hash, "job_id": str(job["jobId"]), "job_name": name}
            write_json(marker, result)
            return result["job_id"]
        intent = control / "submission-intent.json"
        if intent.exists():
            raise RuntimeError("prior submission has no confirmed ID; inspect scheduler, do not retry")
        wrapper = control / "job.sh"
        wrapper.write_text(script, encoding="utf-8")
        wrapper.chmod(0o750)
        dsub = ["dsub", "--cwd", str(REPO), "-n", name, "-q", "arm", "-aa", "-R", f"cpu={cpus}",
                "-o", str(logs / (name + "_%J.out")), "-s", str(wrapper)]
        review = {"task_hash": task_hash, "job_name": name, "dsub": dsub,
            "command": list(map(str, command)), "queue": "arm", "architecture": "ARM (-aa)",
            "cpus": cpus, "memory_policy": "ARM queue per-core limit; inspect actual resLimit.mem",
            "expected_runtime": "reviewed pilot budget: approximately 30 minutes per arm; measurements may differ",
            "input_paths": [str(command[index + 1]) for index, token in enumerate(command[:-1]) if str(token) in {"--experiment", "--manifest"}],
            "output_paths": [str(command[index + 1]) for index, token in enumerate(command[:-1]) if str(token) in {"--output", "--output-dir", "--evidence"}],
            "log_path": str(logs / (name + "_%J.out")), "script": str(wrapper),
            "created_utc": datetime.now(timezone.utc).isoformat()}
        if str(command[0]).endswith("run_tad_staged_benchmark.sh") and len(command) == 4:
            review["input_paths"].append(str(command[2]))
            review["output_paths"].append(str(command[3]))
        if env.get("TAD_PRODUCTION_LAUNCH"):
            production = read_json(env["TAD_PRODUCTION_LAUNCH"])
            review.update(expected_runtime=production["expected_runtime"],
                          input_paths=[production["config"], env["TAD_PRODUCTION_LAUNCH"]],
                          output_paths=[production["root"], production["directory"], production["logs"]])
        write_json(intent, review)
        print(json.dumps({"reviewed_submission": review}, ensure_ascii=False), file=sys.stderr, flush=True)
        reply = runner(dsub)
        match = re.search(r"<([0-9]+)>", reply)
        if not match:
            raise RuntimeError("unparseable Donau submission reply; do not resubmit")
        result = {"task_hash": task_hash, "job_id": match.group(1), "job_name": name, "reply": reply}
        write_json(marker, result)
        return result["job_id"]


def candidate_argv(manifest_path, output, mode, resume_path=None, resume=None):
    run = read_json(manifest_path)
    workflow_python = str(run.get("workflow_python", WORKFLOW_PYTHON))
    science_python = str(run.get("science_python", SCIENCE_PYTHON))
    if Path(run["run_root"]).resolve() != Path(output).resolve():
        raise ValueError("manifest.run_root must match output")
    command = [workflow_python, "-m", "snakemake", "--snakefile", str(REPO / "rules/tad_staged.smk"),
        "--config", f"manifest={Path(manifest_path).resolve()}", f"output_dir={Path(output).resolve()}",
        f"science_python={science_python}", "--cores", str(worker_budget(mode)),
        "--resources", f"tad_cpu={worker_budget('cluster')}", "--local-cores", str(CONTROLLER_CPUS),
        "--latency-wait", "60", "--scheduler", "greedy"]
    if mode == "cluster":
        submit = shlex.join([workflow_python, str(Path(__file__).resolve()), "submit-worker", "--cpus", "{threads}", "--rule", "{rule}", "--jobscript"])
        command += ["--executor", "cluster-generic", "--jobs", str(worker_budget("cluster")), "--cluster-generic-submit-cmd", submit,
                    "--cluster-generic-status-cmd", shlex.join(["/bin/bash", str(REPO / "config/dsub_status.sh")])]
    if resume is not None:
        # Insert config values before --cores; --config accepts multiple values.
        position = command.index("--cores")
        command[position:position] = [f"resume_plan={resume_path}", f"resume_nonce={resume['nonce']}"]
        if resume["force_targets"]:
            command += ["--forcerun", *resume["force_targets"]]
    return command


def launch(args):
    if platform.node().lower().startswith(("cli-", "login")):
        raise RuntimeError("candidate launch requires its reviewed compute allocation")
    output = owned_output(args.output)
    run = read_json(args.manifest)
    expected_trace = args.mode == "verify"
    if bool(run.get("validation_trace", False)) != expected_trace:
        raise ValueError("manifest instrumentation mode does not match launcher mode")
    env = runtime_env(REPO / "tmp/3dnetmod-staged/cluster-runtime" / output.parent.name / output.name)
    if args.mode != "verify":
        env["TAD_BENCHMARK_TIMING"] = "1"
    if args.mode == "cluster":
        logs = owned_output(env.get("TAD_CLUSTER_LOG_DIR", REPO / "logs/3dnetmod-snakemake-10mb" / output.parent.parent.name / "cluster" / output.name))
        logs.mkdir(parents=True, exist_ok=True)
        env["TAD_CLUSTER_LOG_DIR"] = str(logs)
    # Science interpreter is explicit: the controller's workflow venv has no
    # scientific dependencies. Keep hashing in this 1-CPU compute allocation.
    preflight = subprocess.run([str(run.get("science_python", SCIENCE_PYTHON)), "-B",
        str(REPO / "scripts/run_3dnetmod_staged.py"), "--stage", "resume-check", "--manifest", str(args.manifest),
        "--output-dir", str(output)], cwd=REPO, env=env, text=True, capture_output=True, check=True)
    resume = json.loads(preflight.stdout)
    env["TAD_RESUME_NONCE"] = resume["nonce"]
    resume_path = output / "resume-checks" / (resume["nonce"] + ".json")
    write_json(resume_path, resume)
    print(json.dumps({"resume_preflight": {"receipt": str(resume_path), "seconds": resume["preflight_seconds"],
        "force_targets": resume["force_targets"], "reasons": resume["reasons"]}}), file=sys.stderr, flush=True)
    subprocess.run(candidate_argv(args.manifest, output, args.mode, resume_path, resume), cwd=REPO, env=env, check=True)


STAGE_RULES = {"tad_staged_prepare": "prepare", "tad_build_windows": "build-windows", "tad_qc": "qc",
    "tad_max_gamma": "max-gamma", "tad_gps_mmcp": "gps-mmcp", "tad_hsvm_order": "hsvm-order",
    "tad_hsvm": "hsvm", "tad_collect": "collect"}


def require_controlled_pairs(base, experiment_hash, execution_identity):
    from report_tad_resources import scientific_gate
    if "science_gate" in base:
        if (base.get("experiment_sha256") != experiment_hash or base.get("execution_identity") != execution_identity or
            base.get("science_gate", {}).get("paired_valid") is not True or
            base.get("science_gate", {}).get("all_three_pair_comparisons_valid") is not True or
            not base.get("frozen_base_report_sha256") or not base.get("frozen_base_report")):
            raise ValueError("controlled compute resource report does not attest the full frozen three-pair science gate")
        return
    gate = scientific_gate(base, experiment_hash, base.get("runs", []))
    if not gate["paired_valid"] or base.get("comparison", {}).get("execution_identity") != execution_identity:
        raise ValueError("cluster submission requires all three controlled pairs for this frozen experiment/identity")


def observation_command(descriptor_path, binding_path, stream_path, child, workflow_python):
    return [str(workflow_python), "-B", str(REPO / "scripts/observe_tad_resources.py"), "cluster-run",
            "--descriptor", str(descriptor_path), "--binding", str(binding_path), "--output", str(stream_path),
            "--interval-seconds", "0.5", "--", *map(str, child)]


def prepare_root_observation(experiment, clone_path, arm, repeat, cpus, command, control, logs, env):
    from observe_tad_resources import immutable_json, open_new_output
    logs = owned_output(logs)
    logs.mkdir(parents=True, exist_ok=True)
    original = logs / "root-original-jobscript.sh"
    original_text = shell_script(command, env)
    if original.exists():
        if original.is_symlink() or original.read_text() != original_text:
            raise ValueError("root original command/environment changed")
    else:
        with open_new_output(original) as handle:
            handle.write(original_text)
    role = "reference" if arm == "R" else "controller"
    descriptor = {"schema_version": 2, "experiment": str(experiment), "experiment_sha256": digest(experiment),
        "arm_manifest": str(clone_path), "arm_manifest_sha256": digest(clone_path), "arm": arm, "repeat": repeat,
        "role": role, "rule": None, "stage": "reference-end-to-end" if arm == "R" else None,
        "chromosome": None, "batch": None, "requested_cpus": cpus, "parent_binding": None,
        "jobscript": str(original), "jobscript_sha256": digest(original), "child_argv": list(map(str, command)),
        "cwd": str(REPO), "observer_source_sha256": digest(REPO / "scripts/observe_tad_resources.py"),
        "properties": None, "inputs": [], "outputs": [], "dependencies": []}
    descriptor["observation_id"] = hashlib.sha256(json.dumps(descriptor, sort_keys=True).encode()).hexdigest()
    descriptor_path, binding = logs / "root-descriptor.json", logs / "root-binding.json"
    immutable_json(descriptor_path, descriptor)
    entry = {"descriptor": str(descriptor_path), "binding": str(binding), "stream": str(logs / "root-observations.jsonl"),
             "wrapper": str(control / "job.sh"), "observation_id": descriptor["observation_id"]}
    return observation_command(descriptor_path, binding, entry["stream"], command,
                               read_json(experiment)["workflow_python"]), entry


def bind_observation(entry, job_id, *, submitted_wrapper=None):
    from observe_tad_resources import publish_binding
    wrapper = Path(entry["wrapper"])
    binding = {"observation_id": entry["observation_id"], "descriptor_sha256": digest(entry["descriptor"]),
        "job_id": str(job_id), "reviewed_wrapper": str(wrapper), "reviewed_wrapper_sha256": digest(wrapper)}
    if submitted_wrapper is not None:
        binding.update(submitted_wrapper=str(submitted_wrapper), submitted_wrapper_sha256=digest(submitted_wrapper))
    publish_binding(entry["binding"], binding)


def worker_observation(snapshot, properties, source_hash, args, logs):
    from observe_tad_resources import immutable_json
    root_descriptor = logs / "root-descriptor.json"
    root = read_json(root_descriptor)
    parent_binding = logs / "root-binding.json"
    parent = read_json(parent_binding)
    if parent["descriptor_sha256"] != digest(root_descriptor) or parent["observation_id"] != root["observation_id"]:
        raise ValueError("worker parent controller identity conflict")
    if root["arm"] != "N" or root["role"] != "controller" or root["requested_cpus"] != 1:
        raise ValueError("worker requires the reviewed N1 controller")
    wildcards = properties.get("wildcards", {})
    if not isinstance(wildcards, dict) or any(not isinstance(k, str) or not isinstance(v, (str, int)) or
        isinstance(v, bool) for k, v in wildcards.items()):
        raise ValueError("unsupported reviewed wildcard schema")
    if args.rule not in STAGE_RULES:
        raise ValueError("unknown rule lacks reviewed stage attribution")
    descriptor = {"schema_version": 2, "experiment": root["experiment"], "experiment_sha256": root["experiment_sha256"],
        "arm_manifest": root["arm_manifest"], "arm_manifest_sha256": root["arm_manifest_sha256"],
        "arm": "N", "repeat": root["repeat"], "role": "stage-controller", "rule": args.rule,
        "stage": STAGE_RULES[args.rule], "wildcards": wildcards, "chromosome": wildcards.get("chrom"),
        "batch": wildcards.get("batch"), "requested_cpus": args.cpus, "parent_binding": str(parent_binding),
        "parent_job_id": parent["job_id"], "parent_observation_id": parent["observation_id"],
        "jobscript": str(snapshot), "jobscript_sha256": source_hash, "properties": properties,
        "inputs": properties.get("input", []), "outputs": properties["output"],
        "child_argv": ["bash", str(snapshot)], "cwd": str(REPO),
        "observer_source_sha256": digest(REPO / "scripts/observe_tad_resources.py")}
    # Batch chromosome attribution is allowed only through the explicitly named
    # small prepare manifest. No argv substrings or unrelated result scans.
    if descriptor["batch"] is not None and descriptor["chromosome"] is None:
        run = read_json(root["arm_manifest"])
        prepared = Path(run["run_root"]) / "prepare" / "run.json"
        rows = read_json(prepared)["batches"]
        matches = [row for row in rows if str(row["id"]) == str(descriptor["batch"])]
        if len(matches) != 1:
            raise ValueError("batch attribution missing/duplicated in reviewed prepared manifest")
        descriptor.update(chromosome=matches[0]["chrom"], prepared_manifest=str(prepared), prepared_manifest_sha256=digest(prepared))
    descriptor["observation_id"] = hashlib.sha256(json.dumps(descriptor, sort_keys=True).encode()).hexdigest()
    path = logs / ("worker-descriptor-" + descriptor["observation_id"] + ".json")
    immutable_json(path, descriptor)
    entry = {"descriptor": str(path), "binding": str(logs / ("worker-binding-" + descriptor["observation_id"] + ".json")),
        "stream": str(logs / ("worker-observations-" + descriptor["observation_id"] + ".jsonl")),
        "observation_id": descriptor["observation_id"]}
    return descriptor, entry


def publish_worker_submission(command, env, entry, logs, args):
    # Hold a small per-observation claim through adapter/outcome/binding. The
    # adapter's own output lock remains unchanged. A simultaneous late caller
    # rechecks the durable outcome, even if the first job is already terminal.
    lock_path = logs / ("worker-claim-" + entry["observation_id"] + ".lock")
    if lock_path.is_symlink():
        raise ValueError("symlink worker claim refused")
    with lock_path.open("a") as lock:
        acquire_submit_lock(lock, timeout=30)
        return _publish_worker_submission_locked(command, env, entry, logs, args)


def _publish_worker_submission_locked(command, env, entry, logs, args):
    from observe_tad_resources import immutable_json
    receipt = logs / ("worker-submitted-" + entry["observation_id"] + ".json")
    outcome = logs / ("worker-outcome-" + entry["observation_id"] + ".json")
    if outcome.exists():
        submitted = read_json(outcome)
        if submitted.get("reviewed_wrapper_sha256") != digest(entry["wrapper"]):
            raise ValueError("submitted worker wrapper conflict; no recovery submission")
        if not re.fullmatch(r"[0-9]+", submitted.get("job_id", "")):
            raise RuntimeError("worker reply was lost/malformed; inspect retained adapter evidence, never resubmit")
        job_id = submitted["job_id"]
        if query_job(job_id)["state"] not in LIVE | {"SUCCEEDED"}:
            raise RuntimeError("retained worker failed/unknown; no duplicate recovery")
    else:
        if receipt.exists():
            raise RuntimeError("prior adapter outcome unknown; retained intent forbids recovery submission")
        # Persist intent BEFORE the existing adapter is invoked. Lost replies are
        # resolved manually against its unchanged registry, never by retrying it.
        immutable_json(receipt, {"status": "adapter-intent", "reviewed_wrapper_sha256": digest(entry["wrapper"]),
                                 "command": command})
        result = subprocess.run(command, cwd=REPO, env=env, check=True, stdout=subprocess.PIPE, text=True)
        reply = result.stdout.strip()
        if not re.fullmatch(r"[0-9]+", reply):
            raise RuntimeError("adapter must return exactly one numeric job ID; retained intent forbids retry")
        job_id = reply
        # Separate immutable outcome preserves the submitted ID even when binding
        # publication fails. Keep the earlier intent as durable evidence.
        immutable_json(outcome, {"job_id": job_id, "reviewed_wrapper_sha256": digest(entry["wrapper"])})
    ledger = [line.split("\t") for line in (logs / "submissions.tsv").read_text().splitlines() if line.strip()]
    matches = [row for row in ledger if row[0] == job_id]
    if len(matches) != 1 or matches[0][1:3] != [str(args.cpus), args.rule]:
        raise ValueError("submitted ID must match exactly one adapter ledger row")
    bind_observation(entry, job_id, submitted_wrapper=matches[0][3])
    index = logs / ("worker-index-" + job_id + ".json")
    immutable_json(index, dict(entry, job_id=job_id))
    print(job_id, flush=True)


def submit_worker(args):
    source = Path(args.jobscript).resolve()
    if REPO not in source.parents or not source.is_file() or not accepts_worker_cpus(args.cpus):
        raise ValueError("invalid worker script or CPU request")
    reviewed_bytes = source.read_bytes()
    source_hash = hashlib.sha256(reviewed_bytes).hexdigest()
    properties = [line[len("# properties = "):] for line in reviewed_bytes.decode("utf-8").splitlines() if line.startswith("# properties = ")]
    if len(properties) != 1:
        raise ValueError("missing/duplicate Snakemake job properties")
    properties = json.loads(properties[0])
    if not isinstance(properties, dict):
        raise ValueError("invalid Snakemake job properties")
    outputs = properties.get("output")
    if not isinstance(outputs, list) or not outputs or any(not isinstance(value, str) or not value for value in outputs):
        raise ValueError("worker requires a nonempty declared output list")
    for value in outputs:
        owned_output(value)
    if int(properties["threads"]) != args.cpus or int(properties["resources"]["tad_cpu"]) != args.cpus:
        raise ValueError("worker CPU request must exactly match threads and tad_cpu")
    if not re.fullmatch(r"[A-Za-z0-9_]+", args.rule) or properties["rule"] != args.rule:
        raise ValueError("worker rule identity mismatch")
    logs = owned_output(os.environ["TAD_CLUSTER_LOG_DIR"])
    logs.mkdir(parents=True, exist_ok=True)
    snapshot = logs / ("jobscript_" + source_hash + ".sh")
    if snapshot.is_symlink() or snapshot.resolve().parent != logs:
        raise ValueError("unsafe worker jobscript snapshot path")
    try:
        with snapshot.open("xb") as handle:
            handle.write(reviewed_bytes)
            handle.flush()
            os.fsync(handle.fileno())
        snapshot.chmod(0o440)
    except FileExistsError:
        if snapshot.read_bytes() != reviewed_bytes:
            raise ValueError("conflicting immutable worker jobscript snapshot")
    env = runtime_env(logs / "worker-runtime" / source_hash[:20])
    if os.environ.get("TAD_PRODUCTION_LAUNCH"):
        from tad_staged_production import worker
        return worker(args, snapshot, properties, source_hash, logs, env)
    descriptor, entry = worker_observation(snapshot, properties, source_hash, args, logs)
    content = shell_script(observation_command(entry["descriptor"], entry["binding"], entry["stream"],
        descriptor["child_argv"], read_json(descriptor["experiment"])["workflow_python"]), env)
    header, body = content.split("\n", 1)
    # Preserve the exact reviewed properties line and adapter output identities.
    property_line = next(line for line in reviewed_bytes.decode("utf-8").splitlines() if line.startswith("# properties = "))
    content = header + "\n" + property_line + "\n" + body
    wrapper = logs / ("worker_" + hashlib.sha256(content.encode()).hexdigest() + ".sh")
    if wrapper.exists() and wrapper.read_text() != content:
        raise ValueError("conflicting worker environment identity")
    if not wrapper.exists():
        temporary = wrapper.with_name(wrapper.name + f".tmp-{os.getpid()}")
        temporary.write_text(content)
        temporary.replace(wrapper)
    wrapper.chmod(0o750)
    command = [str(REPO / "config/dsub_submit_tad.sh"), str(args.cpus), args.rule, str(wrapper)]
    print(json.dumps({"reviewed_worker_submission": {"rule": args.rule, "cpu": args.cpus,
        "queue": "arm", "architecture": "ARM (-aa)", "memory_request": "queue default, no explicit memory request",
        "expected_runtime": "pilot stage within reviewed approximately 30 minute arm budget",
        "input_paths": properties.get("input", []), "output_paths": properties.get("output", []),
        "script": str(wrapper), "jobscript_snapshot": str(snapshot), "jobscript_sha256": source_hash,
        "log_dir": str(logs), "command": command}}, ensure_ascii=False), file=sys.stderr, flush=True)
    entry["wrapper"] = str(wrapper)
    publish_worker_submission(command, env, entry, logs, args)


def compute_finalize(args):
    # No science imports occur before this compute-only branch.
    from benchmark_3dnetmod_staged import (require_compute_node, publish_scientific_inventory,
        require_scientific_inventory, compare_runs, execution_identity, verify_frozen_sources, PASS)
    require_compute_node()
    manifest = read_json(args.experiment)
    approved = read_json(args.experiment.parent / "comparison.json")
    verify_frozen_sources(manifest)
    template = manifest.get("candidate_command") or [str(REPO / "scripts/run_tad_staged_benchmark.sh"), "{mode}", "{manifest}", "{output}"]
    identity = execution_identity(manifest, template)
    if identity != approved["execution_identity"]:
        raise ValueError("cluster execution identity differs from verified launcher/runtime")
    if args.command == "preflight":
        from report_tad_resources import read_controlled_evidence
        controlled = read_controlled_evidence(read_json(args.controlled_report), digest(args.experiment), identity)
        require_controlled_pairs(controlled, digest(args.experiment), identity)
        if controlled["comparison"] != approved:
            raise ValueError("full science approval differs from controlled compute report")
        write_json(args.evidence, {"status": "EXECUTION_IDENTITY_PASS", "execution_identity": identity,
            "experiment_sha256": digest(args.experiment), "recorded_utc": datetime.now(timezone.utc).isoformat()})
    elif args.command == "finalize-arm":
        clone = read_json(args.manifest)
        output = owned_output(args.output)
        publish_scientific_inventory(output, clone)
        require_scientific_inventory(output, approved=approved)
        write_json(args.evidence, {"status": "PERSISTENT_COVERAGE_PASS", "execution_identity": identity,
                                  "inventory_sha256": digest(output / "scientific.json")})
    else:
        reference, candidate = args.experiment.parent / "cluster" / f"R{args.repeat}", args.experiment.parent / "cluster" / f"N{args.repeat}"
        require_scientific_inventory(reference, approved=approved)
        require_scientific_inventory(candidate, approved=approved)
        comparison = compare_runs(reference, candidate)
        comparison.update(repeat=args.repeat, persistent_coverage_complete=True, execution_identity=identity)
        write_json(args.evidence, comparison)
        publish_pair_status(args.evidence, comparison, args.experiment, identity, args.repeat)
        if comparison["status"] not in PASS:
            raise ValueError("cluster science differs; stop remaining submissions")


def publish_pair_status(comparison_path, comparison, experiment, identity, repeat):
    """Compute-only companion; unchanged full comparison is the authoritative file."""
    from observe_tad_resources import immutable_json
    from report_tad_resources import bound_full_evidence
    immutable_json(pair_status_path(comparison_path), {"schema_version": 1,
        "status": comparison["status"], "persistent_coverage_complete": comparison.get("persistent_coverage_complete"),
        "experiment_sha256": digest(experiment), "execution_identity": identity, "repeat": repeat,
        "full_comparison": bound_full_evidence(comparison_path)})


def pair_status_path(comparison_path):
    # Keep these receipts outside report_experiment's comparison-*.json glob.
    path = Path(comparison_path)
    return path.with_name("pair-status-" + path.name)


def require_pair_status(comparison_path, experiment_hash, identity, repeat):
    """Login: bounded companion and file metadata only; no full parse or hash."""
    from observe_tad_resources import read_json as read_small_json
    from report_tad_resources import file_metadata
    receipt = read_small_json(pair_status_path(comparison_path))
    full = receipt.get("full_comparison", {})
    if (receipt.get("schema_version") != 1 or receipt.get("status") not in {"EXACT_PASS", "NUMERIC_TOLERANCE_PASS"} or
        receipt.get("persistent_coverage_complete") is not True or receipt.get("repeat") != repeat or
        receipt.get("experiment_sha256") != experiment_hash or receipt.get("execution_identity") != identity or
        full.get("path") != str(Path(comparison_path).resolve()) or not re.fullmatch(r"[0-9a-f]{64}", full.get("sha256", "")) or
        file_metadata(comparison_path) != full.get("metadata")):
        raise ValueError("cluster pair lacks a current passing compute status/identity receipt")
    return receipt


def observed_wall_seconds(job):
    """Wall clock from an observed record, then scheduler timestamps, then the raw usage field."""
    if job.get("wall_seconds") is not None:
        return float(job["wall_seconds"])
    if job.get("start") is not None and job.get("end") is not None:
        # resource_record enforces submitted <= start <= end, so this is never negative.
        return float(job["end"]) - float(job["start"])
    wall = job.get("scheduler_wallclock_seconds")
    return 0. if wall is None else float(wall)


def summarize_costs(jobs):
    """Split CPU, wall and queue cost by role.

    `cpu_seconds` is the worker sum only, never the total. That is NOT the
    historical value: it used to be every job's CPU, including the root. The
    two arms now diverge, because the root is tagged by arm:
      * arm R: the root is `role="reference"`, which counts as a worker, so
        `cpu_seconds` still equals the old whole-run total;
      * arm N: the root is `role="controller"`, which is excluded, so
        `cpu_seconds` is smaller than any historical value for that arm.
    An R/N comparison of `cpu_seconds` compares different bases; label it
    rather than assuming it is a like-for-like ratio.
    """
    by_role, controller_cpu, worker_cpu = {}, 0., 0.
    for job in jobs:
        role = job.get("role", "worker")
        seconds = float(job.get("cpu_seconds", 0.))
        by_role[role] = by_role.get(role, 0.) + seconds
        if role == "controller":
            controller_cpu += seconds
        else:
            worker_cpu += seconds
    return {"controller_cpu_seconds": controller_cpu, "worker_cpu_seconds": worker_cpu,
        "cpu_seconds": worker_cpu, "cpu_seconds_by_role": by_role,
        "controller_wall_seconds": sum((observed_wall_seconds(job) for job in jobs if job.get("role") == "controller"), 0.),
        "queue_seconds_total": sum((float(job.get("queue_seconds", 0.)) for job in jobs), 0.)}


def collect_arm_resources(arm, repeat, root_job, logs, *, runner=run_text, sleep=time.sleep):
    jobs = [resource_record(root_job, role="reference" if arm == "R" else "controller", expected_cpus=reference_cpus() if arm == "R" else 1)]
    observations = [read_json(Path(logs) / ("root-index-" + str(root_job["jobId"]) + ".json"))]
    if arm == "N":
        submissions = Path(logs) / "submissions.tsv"
        rows = [line.split("\t") for line in submissions.read_text().splitlines() if line.strip()]
        if not rows or len({row[0] for row in rows}) != len(rows):
            raise ValueError("missing or duplicate staged worker scheduler IDs")
        for job_id, cpus, rule, wrapper in rows:
            job = wait_for_job(job_id, runner=runner, sleep=sleep)
            record = resource_record(job, parent_job_id=root_job["jobId"], role=rule, expected_cpus=int(cpus))
            if record["allocated_cpus"] > worker_budget("cluster"):
                raise ValueError(f"worker allocation exceeds the {worker_budget('cluster')}-core staged budget")
            jobs.append(record)
            entry = read_json(Path(logs) / ("worker-index-" + job_id + ".json"))
            descriptor = read_json(entry["descriptor"])
            binding = read_json(entry["binding"])
            if (entry["job_id"] != job_id or descriptor["requested_cpus"] != int(cpus) or descriptor["rule"] != rule or
                binding["submitted_wrapper"] != wrapper or binding["submitted_wrapper_sha256"] != digest(wrapper)):
                raise ValueError("adapter ledger/observation binding conflict")
            observations.append(entry)
            raw_path = Path(logs) / f"djob_{job_id}.json"
            write_json(raw_path, job)
            record["scheduler_evidence"] = str(raw_path)
    root_evidence = Path(logs) / ("djob_" + str(root_job["jobId"]) + ".json")
    write_json(root_evidence, root_job)
    jobs[0]["scheduler_evidence"] = str(root_evidence)
    timeline = concurrency_timeline(jobs)
    summary = {"schema_version": 1, "arm": arm, "repeat": repeat, "root_job_id": str(root_job["jobId"]),
        "controller_location": "unallocated login orchestration; N scheduler controller is separately allocated and reported under controller_*, not in cpu_seconds",
        "jobs": jobs, "observations": observations,
        "submission_ledger": str(Path(logs) / "submissions.tsv") if arm == "N" else None,
        "timeline": timeline, "first_submission": min(job["submitted"] for job in jobs),
        "all_targets_finished": max(job["end"] for job in jobs),
        "mem_unit": "MB", "peak_job_mem_max_mb": max(job["mem_max_mb"] for job in jobs)}
    summary.update(summarize_costs(jobs))
    summary["cpu_seconds_basis"] = (
        "whole-run total (root role=reference)" if arm == "R"
        else "worker-only (root role=controller, excluded from cpu_seconds)")
    return summary


def static_preflight(manifest):
    """Inspect small frozen files and permissions; never import science on login."""
    for key in ("science_python", "workflow_python"):
        path = Path(manifest[key])
        if not path.is_file() or not os.access(path, os.X_OK):
            raise ValueError("configured interpreter is not executable: " + str(path))
    source = Path(manifest["input_uri"].split("::", 1)[0])
    if not source.is_file() or not os.access(source, os.R_OK):
        raise ValueError("frozen shared input unavailable: " + str(source))
    if digest(manifest["settings_path"]) != manifest["settings_sha256"]:
        raise ValueError("frozen settings changed")
    for name, expected in manifest["execution_hashes"].items():
        if digest(REPO / name) != expected:
            raise ValueError("frozen execution source changed: " + name)
    for name, expected in manifest["wrapper_hashes"].items():
        if digest(REPO / "scripts" / name) != expected:
            raise ValueError("frozen wrapper changed: " + name)
    for snapshot in manifest["source_hashes"].values():
        for name, expected in snapshot["sha256"].items():
            if digest(Path(snapshot["path"]) / name) != expected:
                raise ValueError("frozen scientific source changed: " + name)


def cluster_arm_command(manifest, clone_path, output, arm):
    """Use exactly the reference/candidate launchers approved for this experiment."""
    defaults = {
        "R": ["{science_python}", "{project}/scripts/benchmark_3dnetmod_staged.py", "reference", "--experiment", "{manifest}", "--output-dir", "{output}"],
        "N": [str(REPO / "scripts/run_tad_staged_benchmark.sh"), "{mode}", "{manifest}", "{output}"]}
    values = dict(science_python=manifest["science_python"], workflow_python=manifest["workflow_python"],
                  project=REPO, mode="cluster", manifest=clone_path, output=output, threads=worker_budget("cluster"))
    expected = [arg.format(**values) for arg in defaults[arm]]
    template = manifest.get("reference_cluster_command" if arm == "R" else "candidate_command", defaults[arm])
    actual = [arg.format(**values) for arg in template]
    if actual != expected:
        raise ValueError("cluster arm must use the canonical reviewed " + arm + " launcher")
    return actual


def observe_prior_jobs(control_root, *, interval=15, timeout=86400):
    """Resolve previous submissions before starting a fresh attestation job."""
    for intent_path in sorted(Path(control_root).glob("*/submission-intent.json")):
        marker = intent_path.parent / "job.json"
        if marker.exists():
            continue
        intent = read_json(intent_path)
        rows = jobs_from_reply(run_text(["djob", "-J"]))
        matches = [row for row in rows if row.get("jobName") == intent["job_name"]]
        if len(matches) != 1 or matches[0]["state"] not in LIVE | {"SUCCEEDED"}:
            raise RuntimeError("unconfirmed prior submission must be resolved before a fresh preflight; no replacement")
        write_json(marker, {"task_hash": intent["task_hash"], "job_name": intent["job_name"], "job_id": str(matches[0]["jobId"])})
    recovered = []
    for marker in sorted(Path(control_root).glob("*/job.json")):
        recorded = read_json(marker)
        # Successful phases may be reused. Active/unknown/failed phases must be
        # resolved through the existing ID, never bypassed by a fresh preflight.
        job = wait_for_job(recorded["job_id"], interval=interval, timeout=timeout)
        name = marker.parent.name
        if name.startswith("preflight-"):
            role, cpus = "preflight", 1
        elif re.fullmatch(r"R[123]", name):
            role, cpus = "reference", reference_cpus()
        elif re.fullmatch(r"N[123]", name):
            role, cpus = "controller", 1
        elif re.fullmatch(r"[RN][123]-check", name):
            role, cpus = "validation", 1
        elif re.fullmatch(r"pair-[123]-check", name):
            role, cpus = "comparison", 1
        elif name == "report":
            role, cpus = "report", 1
        else:
            raise ValueError("unknown durable allocation phase; no job may be omitted: " + name)
        recovered.append(dict(resource_record(job, role=role, expected_cpus=cpus), submission_marker=str(marker)))
        if role == "controller":
            # Explicit small worker ledger, including interrupted arms for which
            # resources.json was never written. No scientific result discovery.
            experiment_root = Path(control_root).parent
            logs = REPO / "logs/3dnetmod-snakemake-10mb" / experiment_root.name / "cluster" / name
            ledger = logs / "submissions.tsv"
            if ledger.is_file():
                for row in worker_ledger(ledger):
                    worker_id, worker_cpus, rule, wrapper = row
                    worker_job = wait_for_job(worker_id, interval=interval, timeout=timeout)
                    recovered.append(dict(resource_record(worker_job, role=rule, expected_cpus=int(worker_cpus),
                        parent_job_id=recorded["job_id"]), submission_ledger=str(ledger), submitted_wrapper=wrapper))
    return merge_job_records([], recovered)


def worker_ledger(path):
    rows = []
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            if len(line) > 8 * 1024 * 1024 or len(rows) >= 20000:
                raise ValueError("bounded worker ledger capacity exceeded")
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 4 or not re.fullmatch(r"[0-9]+", fields[0]):
                raise ValueError("malformed durable worker allocation ledger")
            rows.append(fields)
    if len({row[0] for row in rows}) != len(rows):
        raise ValueError("duplicate durable worker allocation ID")
    return rows


def merge_job_records(existing, additions):
    by_id = {row["job_id"]: row for row in existing}
    for row in additions:
        previous = by_id.get(row["job_id"])
        if previous and any(previous.get(key) != row.get(key) for key in
            ("role", "start", "end", "requested_cpus", "allocated_cpus")):
            raise ValueError("conflicting recovered allocation identity: " + row["job_id"])
        by_id[row["job_id"]] = dict(previous or {}, **row)
    return sorted(by_id.values(), key=lambda row: (row["start"], row["job_id"]))


def completed_cluster_publication(control_root, recovered):
    paths = [Path(control_root) / leaf for leaf in ("all-job-timeline.json", "observation-index.json", "scheduler-index.json")]
    if not any(path.exists() for path in paths):
        return False
    if not all(path.is_file() for path in paths):
        raise RuntimeError("partial final evidence publication retained; inspect it before any new submission")
    timeline, observations, scheduler = [read_json(path) for path in paths]
    ids = {row["job_id"] for row in recovered}
    if (len(ids) != len(recovered) or ids != {row["job_id"] for row in timeline["jobs"]} or
        ids != {row["job_id"] for row in scheduler["jobs"]} or len(observations.get("arms", [])) != 6):
        raise ValueError("existing final publication conflicts with durable allocations; never overwrite or submit")
    merge_job_records(timeline["jobs"], recovered)
    return True


def publish_cluster_indices(control_root, all_jobs, arms, controlled_report, controlled_hash):
    from observe_tad_resources import immutable_json
    control_root = Path(control_root)
    all_jobs = merge_job_records([], all_jobs)
    scheduler_entries = [{"job_id": row["job_id"], "role": row["role"],
        "path": str(control_root / "scheduler-records" / (row["job_id"] + ".json"))} for row in all_jobs]
    payloads = {
        control_root / "all-job-timeline.json": {"jobs": all_jobs, "timeline": concurrency_timeline(all_jobs),
            "validation_and_report_accounting": "includes prior and current allocations once; separate from timed arm cost"},
        control_root / "observation-index.json": {"schema_version": 2, "arms": arms,
            "controlled_report": str(controlled_report), "controlled_report_sha256": controlled_hash,
            "control_root": str(control_root), "all_job_timeline": str(control_root / "all-job-timeline.json")},
        control_root / "scheduler-index.json": {"schema_version": 2, "jobs": scheduler_entries}}
    for entry, row in zip(scheduler_entries, all_jobs):
        payloads[Path(entry["path"])] = row["raw_scheduler"]
    # Validate EVERY existing immutable sidecar before creating any new one.
    # A completed rerun/partial conflict cannot replace the authoritative timeline.
    for path, payload in payloads.items():
        if path.exists() and (path.is_symlink() or read_json(path) != payload):
            raise ValueError("final immutable publication conflict: " + str(path))
    for path, payload in payloads.items():
        immutable_json(path, payload)


def orchestrate(args):
    if not platform.node().lower().startswith(("cli-", "login")):
        raise RuntimeError(f"use unallocated login orchestration; a compute orchestrator plus R{TOTAL_CPU_BUDGET} would exceed the cap")
    # Fresh preflights cannot run concurrently with another controller's R arm.
    # Hold one nonblocking project orchestration lock for the whole sequence.
    lock_root = owned_output(REPO / "logs/3dnetmod-snakemake-10mb/control")
    lock_root.mkdir(parents=True, exist_ok=True)
    with (lock_root / "orchestration.lock").open("a") as lock:
        acquire_submit_lock(lock, timeout=0)
        return _orchestrate_locked(args)


def _orchestrate_locked(args):
    if not platform.node().lower().startswith(("cli-", "login")):
        raise RuntimeError(f"use unallocated login orchestration; a compute orchestrator plus R{TOTAL_CPU_BUDGET} would exceed the cap")
    experiment = owned_output(args.experiment)
    manifest = read_json(experiment)
    from report_tad_resources import require_controlled_receipt
    from observe_tad_resources import read_json as read_small_json
    controlled_supplement = read_small_json(args.controlled_report)
    receipt = require_controlled_receipt(controlled_supplement, digest(experiment), controlled_supplement.get("execution_identity"))
    if Path(receipt["full_science_approval"]["path"]) != experiment.parent / "comparison.json":
        raise ValueError("controlled receipt names another experiment's scientific approval")
    approved = receipt["approved"]
    if approved.get("status") not in {"EXACT_PASS", "NUMERIC_TOLERANCE_PASS"} or not approved.get("instrumentation_complete") or approved.get("experiment_sha256") != digest(experiment):
        raise ValueError("cluster requires a complete passing verification of this exact experiment")
    static_preflight(manifest)
    candidate_template = manifest.get("candidate_command") or [str(REPO / "scripts/run_tad_staged_benchmark.sh"), "{mode}", "{manifest}", "{output}"]
    if approved.get("execution_identity", {}).get("scientific_template") != candidate_template:
        raise ValueError("cluster launcher template has not passed the original instrumented verification")
    # This passing controlled gate precedes even the first cluster preflight dsub.
    require_controlled_pairs(controlled_supplement, digest(experiment), approved["execution_identity"])
    for arm in ("R", "N"):
        cluster_arm_command(manifest, Path("MANIFEST"), Path("OUTPUT"), arm)
    control_root = owned_output(experiment.parent / "cluster-control")
    log_root = owned_output(REPO / "logs/3dnetmod-snakemake-10mb" / experiment.parent.name / "cluster")
    control_root.mkdir(parents=True, exist_ok=True)
    recovered = observe_prior_jobs(control_root, interval=args.poll_seconds, timeout=args.timeout_seconds)
    if completed_cluster_publication(control_root, recovered):
        return
    env = runtime_env(REPO / "tmp/3dnetmod-staged/cluster-orchestration" / experiment.parent.name)
    validated = set()
    all_jobs, observation_arms = recovered, []
    for arm, repeat in SEQUENCE:
        output = experiment.parent / "cluster" / f"{arm}{repeat}"
        clone_path = control_root / f"{arm}{repeat}.manifest.json"
        clone = dict(manifest, run_root=str(output), experiment_path=str(clone_path), validation_trace=False)
        if clone_path.exists() and read_json(clone_path) != clone:
            raise ValueError("existing cluster arm manifest changed")
        write_json(clone_path, clone)
        arm_logs = log_root / output.name
        arm_env = dict(env, TAD_CLUSTER_LOG_DIR=str(arm_logs), TAD_BENCHMARK_TIMING="1")
        # A fresh compute-node attestation must precede each timed submission.
        # Its unique identity prevents reuse of a prior successful runtime check.
        preflight_control = control_root / f"preflight-{arm}{repeat}-{time.time_ns()}-{os.getpid()}"
        preflight_evidence = preflight_control / "identity.json"
        preflight = [manifest["science_python"], str(Path(__file__).resolve()), "preflight", "--experiment", str(experiment),
                     "--controlled-report", str(args.controlled_report),
                     "--evidence", str(preflight_evidence)]
        preflight_id = submit_job(preflight, 1, preflight_control, log_root / preflight_control.name, env=env)
        preflight_job = wait_for_job(preflight_id, interval=args.poll_seconds, timeout=args.timeout_seconds)
        attestation = read_json(preflight_evidence)
        if attestation.get("status") != "EXECUTION_IDENTITY_PASS" or attestation.get("execution_identity") != approved["execution_identity"] or attestation.get("experiment_sha256") != digest(experiment):
            raise ValueError("fresh compute preflight did not confirm approved sources/input/runtime; timed arm stopped")
        preflight_record = resource_record(preflight_job, role="preflight", expected_cpus=1)
        preflight_record["submission_marker"] = str(preflight_control / "job.json")
        write_json(preflight_control / "resources.json", preflight_record)
        all_jobs = merge_job_records(all_jobs, [preflight_record])
        concurrency_timeline(all_jobs)
        command = cluster_arm_command(manifest, clone_path, output, arm)
        arm_cpus = reference_cpus() if arm == "R" else 1
        supervised, root_entry = prepare_root_observation(experiment, clone_path, arm, repeat, arm_cpus,
            command, control_root / output.name, arm_logs, arm_env)
        job_id = submit_job(supervised, arm_cpus, control_root / output.name, arm_logs, env=arm_env)
        bind_observation(root_entry, job_id)
        from observe_tad_resources import immutable_json
        immutable_json(arm_logs / ("root-index-" + job_id + ".json"), dict(root_entry, job_id=job_id))
        root_job = wait_for_job(job_id, interval=args.poll_seconds, timeout=args.timeout_seconds)
        write_json(control_root / output.name / "donau-root.json", root_job)
        resources = collect_arm_resources(arm, repeat, root_job, arm_logs)
        for row in resources["jobs"]:
            if row["job_id"] == job_id:
                row["submission_marker"] = str(control_root / output.name / "job.json")
            else:
                row["submission_ledger"] = str(arm_logs / "submissions.tsv")
        all_jobs = merge_job_records(all_jobs, resources["jobs"])
        concurrency_timeline(all_jobs)  # Also verifies no overlap between arms.
        write_json(output / "resources.json", resources)
        observation_arms.append({"arm": arm, "repeat": repeat, "resources": str(output / "resources.json"),
            "jobs": resources["observations"], "submission_ledger": resources["submission_ledger"],
            "arm_manifest": str(clone_path)})
        evidence = control_root / output.name / "science-complete.json"
        finalize = [manifest["science_python"], str(Path(__file__).resolve()), "finalize-arm", "--experiment", str(experiment),
            "--manifest", str(clone_path), "--output", str(output), "--evidence", str(evidence)]
        check_id = submit_job(finalize, 1, control_root / (output.name + "-check"), log_root / (output.name + "-check"), env=env)
        check_job = wait_for_job(check_id, interval=args.poll_seconds, timeout=args.timeout_seconds)
        validation_record = resource_record(check_job, role="validation", expected_cpus=1)
        validation_record["submission_marker"] = str(control_root / (output.name + "-check") / "job.json")
        write_json(control_root / output.name / "validation-job.json", validation_record)
        all_jobs = merge_job_records(all_jobs, [validation_record])
        concurrency_timeline(all_jobs)
        if read_json(evidence)["status"] != "PERSISTENT_COVERAGE_PASS":
            raise ValueError("arm scientific completion not confirmed")
        validated.add((arm, repeat))
        if ("R", repeat) in validated and ("N", repeat) in validated:
            comparison_path = experiment.parent / "cluster" / f"comparison-{repeat}.json"
            compare = [manifest["science_python"], str(Path(__file__).resolve()), "compare-pair", "--experiment", str(experiment), "--repeat", str(repeat), "--evidence", str(comparison_path)]
            compare_id = submit_job(compare, 1, control_root / f"pair-{repeat}-check", log_root / f"pair-{repeat}-check", env=env)
            compare_job = wait_for_job(compare_id, interval=args.poll_seconds, timeout=args.timeout_seconds)
            validation_record = resource_record(compare_job, role="comparison", expected_cpus=1)
            validation_record["submission_marker"] = str(control_root / f"pair-{repeat}-check" / "job.json")
            write_json(control_root / f"pair-{repeat}-validation-job.json", validation_record)
            all_jobs = merge_job_records(all_jobs, [validation_record])
            concurrency_timeline(all_jobs)
            require_pair_status(comparison_path, digest(experiment), approved["execution_identity"], repeat)
    report_path = experiment.parent / "cluster-report.json"
    command = [manifest["science_python"], str(Path(__file__).resolve()), "report", "--experiment", str(experiment), "--evidence", str(report_path)]
    report_id = submit_job(command, 1, control_root / "report", log_root / "report", env=env)
    report_job = wait_for_job(report_id, interval=args.poll_seconds, timeout=args.timeout_seconds)
    all_jobs = merge_job_records(all_jobs, [dict(resource_record(report_job, role="report", expected_cpus=1),
        submission_marker=str(control_root / "report/job.json"))])
    publish_cluster_indices(control_root, all_jobs, observation_arms, args.controlled_report, digest(args.controlled_report))


def parser():
    result = ArgumentParser(description=__doc__)
    commands = result.add_subparsers(dest="command", required=True)
    for name in ("run", "launch", "submit-worker", "preflight", "finalize-arm", "compare-pair", "report"):
        sub = commands.add_parser(name)
        if name in {"run", "preflight", "finalize-arm", "compare-pair", "report"}:
            sub.add_argument("--experiment", required=True, type=Path)
        if name in {"launch", "finalize-arm"}:
            sub.add_argument("--manifest", required=True, type=Path)
            sub.add_argument("--output", required=True, type=Path)
        if name == "launch":
            sub.add_argument("--mode", required=True, choices=("verify", "paired", "cluster"))
        if name == "run":
            sub.add_argument("--controlled-report", required=True, type=Path)
            sub.add_argument("--poll-seconds", type=int, default=15)
            sub.add_argument("--timeout-seconds", type=int, default=86400)
        if name == "preflight":
            sub.add_argument("--controlled-report", required=True, type=Path)
        if name == "submit-worker":
            sub.add_argument("--cpus", required=True, type=int)
            sub.add_argument("--rule", required=True)
            sub.add_argument("--jobscript", required=True)
        if name in {"preflight", "finalize-arm", "compare-pair", "report"}:
            sub.add_argument("--evidence", required=True, type=Path)
        if name == "compare-pair":
            sub.add_argument("--repeat", required=True, type=int, choices=(1, 2, 3))
    production = commands.add_parser("production-run")
    for name in ("config", "launch-dir", "root", "logs"):
        production.add_argument("--" + name, required=True, type=Path)
    production.add_argument("--run-keys", required=True, nargs="+")
    production.add_argument("--expected-runtime", required=True)
    production.add_argument("--poll-seconds", type=int, default=15)
    controller = commands.add_parser("production-controller")
    controller.add_argument("--launch", required=True, type=Path)
    worker = commands.add_parser("production-worker-exec")
    worker.add_argument("--launch", required=True, type=Path)
    worker.add_argument("--descriptor", required=True, type=Path)
    return result


def cli(argv=None):
    args = parser().parse_args(argv)
    if args.command.startswith("production-"):
        from tad_staged_production import run, controller, worker_execute
        {"production-run": run, "production-controller": controller, "production-worker-exec": worker_execute}[args.command](args)
    elif args.command == "launch":
        launch(args)
    elif args.command == "submit-worker":
        submit_worker(args)
    elif args.command in {"preflight", "finalize-arm", "compare-pair"}:
        compute_finalize(args)
    elif args.command == "report":
        from benchmark_3dnetmod_staged import require_compute_node, report_experiment
        require_compute_node()
        report_experiment(args.experiment, output=args.evidence)
    else:
        try:
            orchestrate(args)
        except Exception as error:
            write_json(owned_output(args.experiment.parent / f"failure-cluster-{time.time_ns()}.json"), {
                "command": "cluster", "error_type": type(error).__name__, "error": str(error),
                "recorded_utc": datetime.now(timezone.utc).isoformat()})
            raise
    return 0


if __name__ == "__main__":
    raise SystemExit(cli())
