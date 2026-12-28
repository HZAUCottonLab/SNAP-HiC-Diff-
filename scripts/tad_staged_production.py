"""Explicit selected-key production launch; the login supervisor owns the flock.

No scientific equivalence or benchmark acceptance is inferred from completion.
All content/HDF checks run inside the one-CPU controller allocation.
"""
import getpass
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import time
import uuid

import tad_staged_cluster as cluster
from submit_tad_job import atomic_marker
from tad_config import TAD_RESOLUTIONS

KEYS = tuple(
    f"H1394/{signal}/{resolution // 1000}kb"
    for signal in ("raw", "balanced") for resolution in TAD_RESOLUTIONS
)
EXTRA_RULES = {"tad_staged_global_scale", "tad_staged_production_manifest", "publish_staged_tad", "extract_tad_boundaries", "merge_tad_boundaries"}
TERMINAL = cluster.FAILED | {"SUCCEEDED"}


def immutable(path, value):
    from observe_tad_resources import immutable_json
    path = cluster.owned_output(path)
    immutable_json(path, value, roots=tuple(cluster.REPO / name for name in ("results", "tmp", "logs")))
    return path


def select_keys(keys):
    if not keys or len(keys) != len(set(keys)) or not set(keys) <= set(KEYS):
        raise ValueError("select only explicit H1394 keys from " + ", ".join(KEYS))
    return list(keys)


def lease_paths():
    # ponytail: one project/account TAD controller; parallel projects have own lock.
    root = cluster.owned_output(cluster.REPO / "logs/3dnetmod-staged/production-lease")
    root.mkdir(parents=True, exist_ok=True)
    return root / "lifetime.lock", root / "active.json"


def allocation(job, expected):
    if job.get("queue") != "arm" or job.get("user") != getpass.getuser() or Path(job.get("execPath", "")).resolve() != cluster.REPO:
        raise ValueError("scheduler owner/project/queue mismatch")
    groups = job.get("resGroups", [])
    if len(groups) != 1 or groups[0].get("replica", 1) != 1:
        raise ValueError("unverified resource group/replica allocation")
    group = groups[0]
    requested = group.get("resReq", {}).get("cpu")
    if isinstance(requested, bool) or float(requested) != expected:
        raise ValueError("actual scheduler request differs from reviewed CPU")
    allocated = float(group.get("resAlloc", {}).get("cpu", 0))
    if job["state"] in {"PENDING", "WAITING"} and allocated == 0:
        return expected
    if job["state"] in TERMINAL and allocated == 0 and job.get("startTime") in (None, "", "-"):
        return 0  # Scheduler-cancelled before allocation; terminal evidence retained.
    if allocated != expected:
        raise ValueError("scheduler allocation differs from request; stop further submissions")
    return expected


def recorded_jobs(launch):
    """Read durable intent, outcome, adapter marker AND ledger, including crash gaps."""
    logs, control = Path(launch["logs"]), Path(launch["directory"]) / "controller"
    ids, unknown, names = {}, [], set()
    marker, intent = control / "job.json", control / "submission-intent.json"
    if intent.exists():
        saved = cluster.read_json(intent)
        names.add(saved["job_name"])
        if not marker.exists():
            unknown.append(str(intent))
    if marker.exists():
        saved = cluster.read_json(marker)
        ids[saved["job_id"]] = 1
        names.add(saved["job_name"])
    for path in sorted(logs.glob("*.job")):
        text = path.read_text().strip()
        if text.startswith("{"):
            value = json.loads(text)
            names.add(value["name"])
            unknown.append(str(path))
        else:
            fields = text.split()
            if len(fields) != 3 or not fields[0].isdigit():
                raise ValueError("malformed adapter job marker")
            ids[fields[0]] = int(fields[1])
    for row in cluster.worker_ledger(logs / "submissions.tsv") if (logs / "submissions.tsv").exists() else []:
        ids[row[0]] = int(row[1])
    for path in sorted(logs.glob("production-intent-*.json")):
        outcome = path.with_name(path.name.replace("production-intent-", "production-outcome-"))
        if not outcome.exists():
            unknown.append(str(path))
        else:
            value = cluster.read_json(outcome)
            ids[value["job_id"]] = value["cpus"]
    return ids, unknown, names


def audit(launch, runner=cluster.run_text):
    ids, unknown, names = recorded_jobs(launch)
    listed = cluster.jobs_from_reply(runner(["djob", "-J"]))
    rows, orphans = {}, {}
    # Refuse any account/project TAD orphan, including benchmark allocations.
    for item in listed:
        name = item.get("jobName", "")
        if name.startswith("tad_") and str(item.get("jobId")) not in ids:
            job = cluster.query_job(str(item["jobId"]), runner)
            owner, project = job.get("user"), job.get("execPath")
            if not isinstance(owner, str) or not owner:
                raise ValueError("unverified orphan job owner")
            if owner != getpass.getuser():
                continue
            if not isinstance(project, str) or not Path(project).is_absolute():
                raise ValueError("unverified orphan job project")
            if Path(project).resolve() != cluster.REPO:
                continue
            orphans[str(job["jobId"])] = job
            if job.get("state") not in TERMINAL:
                unknown.append("unregistered live/unknown job " + str(job["jobId"]) + " " + name)
    for job_id, cpus in ids.items():
        job = cluster.query_job(job_id, runner)
        if job["state"] not in cluster.LIVE | TERMINAL:
            unknown.append("unknown job state " + job_id)
        allocation(job, cpus)
        rows[job_id] = job
    live = {key: row for key, row in rows.items() if row["state"] in cluster.LIVE}
    total = sum(ids[key] for key in live)
    if total > cluster.TOTAL_CPU_BUDGET:
        raise ValueError(f"actual live controller + worker allocations exceed {cluster.TOTAL_CPU_BUDGET}")
    return dict(jobs=rows, live=live, reserved_cpus=total, unresolved=unknown, orphans=orphans)


def require_lease(launch):
    from tad_staged_config import check_controller
    check_controller(launch["section"], cluster.REPO)
    value = cluster.read_json(launch["section"]["controller_lease"]["receipt"])
    if value.get("uid") != os.getuid() or value.get("directory") != launch["directory"] or value.get("launch_sha256") != cluster.digest(Path(launch["directory"]) / "launch.json"):
        raise ValueError("lease owner or immutable launch binding mismatch")
    return value


def reconcile_release(launch, filename="release.json"):
    """Same mutex as worker admission: no snapshot can precede an in-flight intent.

    Caller retains the project lifetime flock. A worker that got here first must
    finish recording its outcome (or leave uncertainty) before this audit. A late
    worker sees the released lease while holding this mutex and cannot submit.
    """
    with (Path(launch["logs"]) / "production-budget.lock").open("a") as lock:
        cluster.acquire_submit_lock(lock)
        lease_path = Path(launch["section"]["controller_lease"]["receipt"])
        receipt = cluster.read_json(lease_path)
        if receipt.get("directory") != launch["directory"] or receipt.get("launch_sha256") != cluster.digest(Path(launch["directory"]) / "launch.json"):
            raise ValueError("release lease/launch binding mismatch")
        state = audit(launch)
        atomic_marker(Path(launch["directory"]) / "last-audit.json", json.dumps(state) + "\n")
        if not state["live"] and not state["unresolved"]:
            release = immutable(Path(launch["directory"]) / filename, state)
            receipt.update(state="released", release=str(release))
            atomic_marker(lease_path, json.dumps(receipt) + "\n")
        return state


def drain(launch, interval):
    """Never drop a live lease on query failure, failed parent, or unknown intent.

    SIGKILL/host loss can close flock; retained active receipt then blocks takeover.
    Unknown intent requires explicit reconciliation; absence from djob is not proof.
    """
    while True:
        try:
            state = reconcile_release(launch)
            if not state["live"] and not state["unresolved"]:
                return state
        except BaseException as error:
            atomic_marker(Path(launch["directory"]) / "audit-error.json", json.dumps({"error": str(error), "time": time.time()}) + "\n")
        try:
            time.sleep(interval)
        except KeyboardInterrupt:
            continue  # Retain the lease; interruption cannot prove child release.


def run(args):
    keys = select_keys(args.run_keys)
    directory, root, logs = map(cluster.owned_output, (args.launch_dir, args.root, args.logs))
    if cluster.REPO / "logs" not in logs.parents:
        raise ValueError("adapter logs require project/logs")
    if any(path.exists() for path in (directory, logs)):
        raise ValueError("new launch and log directories are required; old receipts are retained")
    if args.poll_seconds < 1:
        raise ValueError("poll interval must be positive")
    config = Path(args.config).resolve()
    if not config.is_file():
        raise ValueError("missing scientific account configuration")
    lock_path, lease_path = lease_paths()
    with lock_path.open("a") as lock:
        cluster.acquire_submit_lock(lock, timeout=0)
        if lease_path.exists():
            previous = cluster.read_json(lease_path)
            previous_launch = cluster.read_json(Path(previous["directory"]) / "launch.json")
            observed = reconcile_release(previous_launch, "takeover-release.json")
            if observed["live"] or observed["unresolved"]:
                raise RuntimeError("previous workers/unknown submission still own this budget")
        directory.mkdir(parents=True)
        logs.mkdir(parents=True)
        nonce = uuid.uuid4().hex
        section = {"root": str(root), "run_keys": keys, "launch_nonce": nonce,
                   "controller_lease": {"receipt": str(lease_path), "lock": str(lock_path), "nonce": nonce},
                   "science_python": str(cluster.SCIENCE_PYTHON), "gamma_cpus": 5,
                   "production_config": str(directory / "science.json")}
        sources = {str(path): cluster.digest(path) for path in [config, cluster.REPO / "Snakefile", cluster.REPO / "rules/tad.smk", cluster.REPO / "rules/tad_staged_main.smk", cluster.REPO / "rules/tad_staged_core.smk", cluster.REPO / "config/config.yaml", cluster.REPO / "config/chroms.yaml", cluster.REPO / "config/dsub_submit_tad.sh", cluster.REPO / "config/dsub_status.sh", cluster.REPO / "data/manifest_mcool.tsv", *[cluster.REPO / "scripts" / name for name in ("tad_staged_cluster.py", "tad_staged_production.py", "tad_staged_public.py", "tad_staged_config.py", "prepare_tad_staged.py", "run_3dnetmod_staged.py", "submit_tad_job.py", "tad_boundaries.py", "observe_tad_resources.py")]]}
        launch = dict(directory=str(directory), logs=str(logs), config=str(config), root=str(root), section=section,
                      sources=sources, workflow_python=str(cluster.WORKFLOW_PYTHON), science_python=str(cluster.SCIENCE_PYTHON),
                      expected_runtime=args.expected_runtime, uid=os.getuid(), user=getpass.getuser())
        launch_path = immutable(directory / "launch.json", launch)
        receipt = dict(nonce=nonce, project=str(cluster.REPO), state="active", controller_cpus=cluster.CONTROLLER_CPUS,
                       worker_cpus=cluster.worker_budget("cluster"),
                       uid=os.getuid(), user=getpass.getuser(), directory=str(directory), lock=str(lock_path),
                       launch_sha256=cluster.digest(launch_path))
        atomic_marker(lease_path, json.dumps(receipt) + "\n")
        env = cluster.runtime_env(directory / "runtime")
        env.update(TAD_LAUNCH_NONCE=nonce, TAD_PRODUCTION_LAUNCH=str(launch_path), TAD_CLUSTER_LOG_DIR=str(logs))
        env.pop("TAD_BENCHMARK_TIMING", None)
        error = None
        try:
            command = [str(cluster.WORKFLOW_PYTHON), "-B", str(cluster.REPO / "scripts/tad_staged_cluster.py"), "production-controller", "--launch", str(launch_path)]
            before = audit(launch)
            if before["live"] or before["unresolved"]:
                raise RuntimeError("existing account/project TAD allocation prevents controller submission")
            cluster.submit_job(command, 1, directory / "controller", logs, env=env)
        except BaseException as caught:
            error = caught
            immutable(directory / "submission-failure.json", {"type": type(caught).__name__, "error": str(caught)})
        state = drain(launch, args.poll_seconds)
        if error:
            raise error
        if any(row["state"] != "SUCCEEDED" for row in state["jobs"].values()):
            raise RuntimeError("production job failed; actual terminal release is recorded")


def worker(args, snapshot, properties, source_hash, logs, env):
    launch = cluster.read_json(os.environ["TAD_PRODUCTION_LAUNCH"])
    if str(logs) != launch["logs"] or args.rule not in set(cluster.STAGE_RULES) | EXTRA_RULES:
        raise ValueError("unknown production rule or launch log registry")
    require_lease(launch)
    env.update(TAD_LAUNCH_NONCE=launch["section"]["launch_nonce"], TAD_PRODUCTION_LAUNCH=os.environ["TAD_PRODUCTION_LAUNCH"])
    env.pop("TAD_BENCHMARK_TIMING", None)
    worker_id = hashlib.sha256(json.dumps([launch["section"]["launch_nonce"], source_hash, properties], sort_keys=True).encode()).hexdigest()
    descriptor_path = logs / ("production-descriptor-" + worker_id + ".json")
    content = cluster.shell_script([launch["workflow_python"], "-B", str(cluster.REPO / "scripts/tad_staged_cluster.py"),
        "production-worker-exec", "--launch", os.environ["TAD_PRODUCTION_LAUNCH"], "--descriptor", str(descriptor_path)], env)
    header, body = content.split("\n", 1)
    content = header + "\n# properties = " + json.dumps(properties) + "\n" + body
    wrapper = logs / ("production-worker-" + worker_id + ".sh")
    if wrapper.exists():
        if wrapper.is_symlink() or wrapper.read_text() != content:
            raise ValueError("worker wrapper changed")
    else:
        with wrapper.open("x") as handle:
            handle.write(content)
            handle.flush()
            os.fsync(handle.fileno())
        wrapper.chmod(0o550)
    descriptor = dict(nonce=launch["section"]["launch_nonce"], jobscript=str(snapshot), jobscript_sha256=source_hash,
                      wrapper=str(wrapper), wrapper_sha256=hashlib.sha256(content.encode()).hexdigest(), properties=properties, cpus=args.cpus,
                      outcome=str(logs / ("production-outcome-" + worker_id + ".json")))
    immutable(descriptor_path, descriptor)
    # A separate submission mutex serializes budget check + adapter submission.
    # Do not hold the adapter's own submit.lock across invoking that adapter.
    with (logs / "production-budget.lock").open("a") as lock:
        cluster.acquire_submit_lock(lock)
        require_lease(launch)
        intent = logs / ("production-intent-" + worker_id + ".json")
        outcome = logs / ("production-outcome-" + worker_id + ".json")
        if outcome.exists():
            saved = cluster.read_json(outcome)
            if cluster.query_job(saved["job_id"])["state"] not in cluster.LIVE | {"SUCCEEDED"}:
                raise RuntimeError("retained worker failed; use a reviewed new launch")
            print(saved["job_id"], flush=True)
            return
        if intent.exists():
            raise RuntimeError("unknown prior worker outcome; no retry")
        state = audit(launch)
        if state["unresolved"] or state["reserved_cpus"] + args.cpus > cluster.TOTAL_CPU_BUDGET:
            raise RuntimeError("unknown intent or live allocations prohibit worker submission")
        controller = cluster.read_json(Path(launch["directory"]) / "controller/job.json")
        if controller["job_id"] not in state["live"]:
            raise RuntimeError("controller must retain its real one-CPU allocation")
        command = [str(cluster.REPO / "config/dsub_submit_tad.sh"), str(args.cpus), args.rule, str(wrapper)]
        immutable(intent, dict(descriptor, command=command, expected_runtime=launch["expected_runtime"],
                               queue="arm", architecture="ARM (-aa)", memory_policy="5120 MiB/core, verify actual allocation"))
        print(json.dumps({"reviewed_production_worker": cluster.read_json(intent)}), file=__import__("sys").stderr, flush=True)
        reply = subprocess.check_output(command, cwd=cluster.REPO, env=env, text=True).strip()
        if not reply.isdigit():
            raise RuntimeError("lost/malformed adapter response; retained intent blocks retry")
        rows = [row for row in cluster.worker_ledger(logs / "submissions.tsv") if row[0] == reply]
        if len(rows) != 1 or rows[0][1:3] != [str(args.cpus), args.rule]:
            raise ValueError("adapter ledger does not bind submitted worker")
        immutable(outcome, dict(job_id=reply, cpus=args.cpus, wrapper_sha256=cluster.digest(wrapper),
                               submitted_wrapper=rows[0][3], submitted_wrapper_sha256=cluster.digest(rows[0][3])))
        print(reply, flush=True)


def worker_execute(args):
    from observe_tad_resources import allocation_identity
    import platform
    if platform.node().lower().startswith(("cli-", "login")):
        raise RuntimeError("worker execution requires compute allocation")
    launch = cluster.read_json(args.launch)
    require_lease(launch)
    descriptor = cluster.read_json(args.descriptor)
    outcome = Path(descriptor["outcome"])
    for _ in range(120):
        if outcome.is_file():
            break
        time.sleep(1)
    bound = cluster.read_json(outcome)
    for path, sha in ((descriptor["jobscript"], descriptor["jobscript_sha256"]),
                      (descriptor["wrapper"], descriptor["wrapper_sha256"]),
                      (bound["submitted_wrapper"], bound["submitted_wrapper_sha256"])):
        if cluster.digest(path) != sha:
            raise ValueError("worker snapshot/wrapper changed after submission")
    job = cluster.query_job(bound["job_id"])
    allocation(job, descriptor["cpus"])
    allocation_identity(job, platform.node(), bound["job_id"], descriptor["cpus"], require_requested=True)
    if job.get("cmd") != bound["submitted_wrapper"]:
        raise ValueError("actual Donau command differs from durable adapter wrapper")
    if descriptor["properties"]["rule"] == "tad_staged_global_scale":
        label = descriptor["properties"]["wildcards"]["resolution_label"]
        estimate = cluster.read_json(Path(launch["directory"]) / "metadata.json")[str(int(label[:-2]) * 1000)]["estimated_bytes"]
        limit = float(job["resGroups"][0]["resLimit"]["mem"]) * 1024**2
        if descriptor["cpus"] != cluster.worker_budget("cluster") or limit < estimate:
            raise ValueError("actual scale CPU/memory quota does not cover reviewed full reduction")
    immutable(Path(descriptor["outcome"]).with_suffix(".allocation.json"), job)
    # Preserve inherited reviewed numeric limits; exec keeps one allocation lifetime.
    os.execv("/bin/bash", ["bash", descriptor["jobscript"]])


def phase_argv(launch, invocation, targets, force=()):
    budget = str(cluster.worker_budget("cluster"))
    command = [launch["workflow_python"], "-m", "snakemake", *map(str, targets),
               "--snakefile", str(cluster.REPO / "Snakefile"), "--configfile", launch["section"]["production_config"], str(invocation),
               "--cores", budget, "--resources", f"tad_cpu={budget}", "--local-cores", str(cluster.CONTROLLER_CPUS),
               "--jobs", budget, "--scheduler", "greedy",
               "--executor", "cluster-generic", "--latency-wait", "60", "--rerun-incomplete",
               "--set-threads", f"tad_staged_global_scale={budget}", "--set-resources", f"tad_staged_global_scale:tad_cpu={budget}",
               "--cluster-generic-submit-cmd", shlex.join([launch["workflow_python"], str(cluster.REPO / "scripts/tad_staged_cluster.py"), "submit-worker", "--cpus", "{threads}", "--rule", "{rule}", "--jobscript"]),
               "--cluster-generic-status-cmd", shlex.join(["/bin/bash", str(cluster.REPO / "config/dsub_status.sh")])]
    if force:
        command += ["--forcerun", *sorted(set(map(str, force)))]
    return command


def controller(args):
    if __import__("platform").node().lower().startswith(("cli-", "login")):
        raise RuntimeError("production controller requires compute allocation")
    launch = cluster.read_json(args.launch)
    require_lease(launch)
    # Controller marker may lag an extremely fast scheduler start; no workers yet.
    marker = Path(launch["directory"]) / "controller/job.json"
    for _ in range(60):
        if marker.exists():
            break
        time.sleep(1)
    job = cluster.query_job(cluster.read_json(marker)["job_id"])
    allocation(job, 1)
    from observe_tad_resources import allocation_identity
    allocation_identity(job, __import__("platform").node(), str(job["jobId"]), 1, require_requested=True)
    if job.get("cmd") != str(Path(launch["directory"]) / "controller/job.sh"):
        raise ValueError("actual controller command does not match durable submitted script")
    if job["state"] != "RUNNING":
        raise ValueError("controller allocation is not RUNNING")
    for path, expected in launch["sources"].items():
        if cluster.digest(path) != expected:
            raise ValueError("reviewed production source/config changed: " + path)
    env = cluster.runtime_env(Path(launch["directory"]) / "controller-runtime")
    env.update(TAD_LAUNCH_NONCE=launch["section"]["launch_nonce"], TAD_PRODUCTION_LAUNCH=str(Path(args.launch).resolve()), TAD_CLUSTER_LOG_DIR=launch["logs"])
    env.pop("TAD_BENCHMARK_TIMING", None)
    # Scientific interpreter performs metadata, preparation audit, real plan_resume
    # and public qualification. All subprocesses stay inside this one CPU.
    def compute(stage):
        subprocess.run([launch["science_python"], "-B", str(cluster.REPO / "scripts/tad_staged_public.py"), "--launch", str(args.launch), "--stage", stage], cwd=cluster.REPO, env=env, check=True)
    directory = Path(launch["directory"])
    try:
        compute("preparation")
        prepared = cluster.read_json(directory / "preparation.json")
        launch["section"]["production_config"] = prepared["science_config"]
        if prepared["keys"]:
            invocation = immutable(directory / "invoke-preparation.json", {"tad_staged": dict(launch["section"], phase="preparation", run_keys=prepared["keys"])})
            argv = phase_argv(launch, invocation, [str(Path(launch["root"]) / key / "input/manifest.json") for key in prepared["keys"]], prepared["force_targets"])
            immutable(directory / "argv-preparation.json", argv)
            subprocess.run(argv, cwd=cluster.REPO, env=env, check=True)
        compute("science")
        science = cluster.read_json(directory / "science-plan.json")
        invocation = immutable(directory / "invoke-science.json", {"tad_staged": dict(launch["section"], phase="science", resume=science["resume"], legacy_reuse=prepared["reuse"])})
        argv = phase_argv(launch, invocation, science["targets"], science["force_targets"])
        immutable(directory / "argv-science.json", argv)
        subprocess.run(argv, cwd=cluster.REPO, env=env, check=True)
        compute("verify")
    except BaseException as error:
        immutable(directory / "controller-failure.json", {"type": type(error).__name__, "error": str(error)})
        raise  # Login supervisor retains lease and drains every child, even here.
