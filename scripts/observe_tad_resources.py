#!/usr/bin/env python3
"""Supplemental Linux process-tree sampling; no science imports or env reads.

Run/watch only inside a reviewed compute allocation. JSONL retains samples, not
an exact lifecycle trace. Inherited argv/environment are never rewritten.
"""
import argparse
from collections import deque
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import pwd
import re
import resource
import signal
import tempfile
import subprocess
import time

MAX_LINE = 8 * 1024 * 1024
MAX_PROCESSES = 20000
IO_KEYS = ("read_bytes", "write_bytes", "rchar", "wchar", "syscr", "syscw", "cancelled_write_bytes")
R_DRIVERS = {"3DNetMod_preprocess.py": "preprocess", "3DNetMod_GPS_MMCP.py": "gps-mmcp",
             "3DNetMod_HSVM.py": "hsvm"}


def digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def read_json(path):
    with Path(path).open(encoding="utf-8") as handle:
        text = handle.read(MAX_LINE + 1)
    if len(text) > MAX_LINE:
        raise ValueError("metadata exceeds bounded input size")
    return json.loads(text)


def project_root():
    for directory in Path(__file__).resolve().parents:
        if (directory / "AGENTS.md").is_file() and (directory / "scripts/tad_staged_cluster.py").is_file():
            return directory
    raise ValueError("cannot identify current project; supply explicit output roots to the API")


def safe_new_output(path, roots=None):
    path = Path(os.path.abspath(path))
    if roots is None:
        repo = project_root()
        roots = [repo / name for name in ("results", "tmp", "logs")]
    roots = [Path(os.path.abspath(root)) for root in roots]
    if not any(root in path.parents for root in roots):
        raise ValueError("output must stay under reviewed current-account result/tmp/log roots")
    for component in [*reversed(path.parents), path]:
        if component.is_symlink():
            raise ValueError("symlink output component refused: " + str(component))
        if component.exists() and any(root == component or root in component.parents for root in roots):
            if component.stat().st_uid != os.getuid():
                raise ValueError("foreign-account output component refused: " + str(component))
    if path.exists():
        raise FileExistsError("refusing to overwrite evidence: " + str(path))
    return path


def open_new_output(path, roots=None):
    """Exclusive create; directory-fd traversal rejects raced symlink escapes."""
    path = safe_new_output(path, roots)
    path.parent.mkdir(parents=True, exist_ok=True)
    safe_new_output(path, roots)
    directory = os.open("/", os.O_RDONLY | os.O_DIRECTORY)
    try:
        for part in path.parent.parts[1:]:
            next_directory = os.open(part, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW, dir_fd=directory)
            os.close(directory)
            directory = next_directory
        if os.fstat(directory).st_uid != os.getuid():
            raise ValueError("foreign output parent refused")
        descriptor = os.open(path.name, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
                             0o600, dir_fd=directory)
        return os.fdopen(descriptor, "w", encoding="utf-8")
    finally:
        os.close(directory)


def emit(handle, payload):
    line = json.dumps(payload, separators=(",", ":"), allow_nan=False)
    if len(line) > MAX_LINE:
        raise ValueError("observation frame exceeds bounded line size")
    handle.write(line + "\n")
    handle.flush()


def parse_stat(text):
    # Linux comm is parenthesized and may contain spaces and closing parens.
    close = text.rfind(")")
    start = text.find("(")
    fields = text[close + 2:].split()
    if start < 1 or close <= start or len(fields) < 22:
        raise ValueError("malformed /proc/PID/stat")
    return {"pid": int(text[:start].strip()), "comm": text[start + 1:close],
            "state": fields[0], "ppid": int(fields[1]), "utime_ticks": int(fields[11]),
            "stime_ticks": int(fields[12]), "start_ticks": int(fields[19]),
            "rss_bytes": int(fields[21]) * os.sysconf("SC_PAGE_SIZE")}


def optional_text(path, limit=65536):
    try:
        with Path(path).open(encoding="utf-8", errors="replace") as handle:
            value = handle.read(limit + 1)
        if len(value) > limit:
            return None, "oversize"
        return value, None
    except OSError as error:
        return None, type(error).__name__


def read_io(path):
    text, error = optional_text(path)
    if error:
        return None, error
    try:
        values = dict(line.split(":", 1) for line in text.splitlines())
        return {key: int(values[key]) if key in values else None for key in IO_KEYS}, None
    except (ValueError, TypeError):
        return None, "malformed"


def read_process(pid, proc=Path("/proc"), include_pss=False):
    directory = Path(proc) / str(pid)
    text, error = optional_text(directory / "stat")
    if error:
        return None, error
    try:
        record = parse_stat(text)
    except (ValueError, IndexError):
        return None, "malformed_stat"
    record["errors"] = {}
    command, error = optional_text(directory / "cmdline")
    record["argv"] = None if error else [part for part in command.split("\0") if part]
    if error:
        record["errors"]["argv"] = error
    record["io"], error = read_io(directory / "io")
    record["io_semantics"] = "raw process plus waited-for children counters; non-additive across identities"
    if error:
        record["errors"]["io"] = error
    for field, filename in (("cgroup", "cgroup"), ("status", "status")):
        value, error = optional_text(directory / filename)
        if field == "status":
            record["cpu_affinity_list"] = next((line.split(":", 1)[1].strip() for line in (value or "").splitlines()
                                                if line.startswith("Cpus_allowed_list:")), None)
        else:
            record[field] = value
        if error:
            record["errors"][field] = error
    record["pss_bytes"] = None
    if include_pss:
        value, error = optional_text(directory / "smaps_rollup")
        match = re.search(r"^Pss:\s+(\d+) kB$", value or "", re.MULTILINE)
        record["pss_bytes"] = int(match[1]) * 1024 if match else None
        if error or not match:
            record["errors"]["pss"] = error or "missing_Pss"
    # Recheck identity after non-atomic proc reads; discard a reused PID's fields.
    final, error = optional_text(directory / "stat")
    if error:
        record["errors"]["final_stat"] = error
    elif parse_stat(final)["start_ticks"] != record["start_ticks"]:
        return None, "pid_reused_during_sample"
    return record, None


def verify_identity(pid, start_ticks, proc=Path("/proc")):
    text, error = optional_text(Path(proc) / str(pid) / "stat")
    if error:
        return error
    try:
        record = parse_stat(text)
    except (ValueError, IndexError):
        return "malformed_identity_stat"
    if record["pid"] != pid or record["start_ticks"] != start_ticks:
        return "parent_identity_changed"
    return None


def children(pid, proc=Path("/proc"), expected_start_ticks=None):
    """Only identified tasks' children: no scan of unrelated /proc PIDs."""
    result, errors = set(), []
    if expected_start_ticks is not None:
        error = verify_identity(pid, expected_start_ticks, proc)
        if error:
            return result, [error]
    try:
        tasks = list((Path(proc) / str(pid) / "task").iterdir())
    except OSError as error:
        return result, [type(error).__name__]
    for task in tasks:
        text, error = optional_text(task / "children")
        if error:
            errors.append(error)
        else:
            try:
                result.update(map(int, text.split()))
            except ValueError:
                errors.append("malformed_children")
    if expected_start_ticks is not None:
        error = verify_identity(pid, expected_start_ticks, proc)
        if error:
            return set(), errors + [error]
    return result, errors


def option(argv, flag):
    try:
        return argv[argv.index(flag) + 1]
    except (ValueError, IndexError):
        return None


def classify(argv, parent=None, root=False, root_context=None):
    if root_context is not None:
        return classify_cluster(argv, parent, root, root_context)
    inherited = {key: (parent or {}).get(key) for key in ("arm", "repeat", "stage")}
    value = dict(inherited, role="controller" if root else "unknown", method="ancestry")
    if argv is None:
        return value
    # Paired command paths are stable evidence; unrelated words R1/N1 are ignored.
    for argument in argv:
        match = re.search(r"/(?:paired|timings)/(R|N)([123])(?:/|$)", argument)
        match = match or re.search(r"/paired-(R|N)([123])\.json$", argument)
        if match:
            value.update(arm=match[1], repeat=int(match[2]), method="argv+ancestry")
    stage = option(argv, "--stage")
    if stage:
        value.update(arm="N", stage=stage, role="stage-controller", method="stage-argv+ancestry")
    elif "--worker-spec" in argv:
        value.update(arm="N", role="worker", method="worker-spec-argv+ancestry")
        # Specs are deliberately not read: argv+ancestor classify a worker's stage.
    else:
        driver = next((R_DRIVERS[Path(arg).name] for arg in argv if Path(arg).name in R_DRIVERS), None)
        if driver:
            fork_worker = ((parent or {}).get("arm") == "R" and (parent or {}).get("stage") == driver and
                           (parent or {}).get("role") in {"driver", "worker"})
            value.update(arm="R", stage=driver, role="worker" if fork_worker else "driver",
                         method="original-driver-argv+ancestry")
        elif (parent or {}).get("arm") == "R" and (parent or {}).get("role") in {"driver", "worker"}:
            value.update(role="worker")
    return value


def identity(record):
    return str(record["pid"]) + ":" + str(record["start_ticks"])


def capture_tree(root_pid, root_start_ticks, seen, *, proc=Path("/proc"), include_pss=False,
                 observer_pid=None, epoch=None, monotonic=None, max_processes=MAX_PROCESSES,
                 root_context=None):
    epoch = time.time() if epoch is None else epoch
    monotonic = time.monotonic() if monotonic is None else monotonic
    root_key = str(root_pid) + ":" + str(root_start_ticks)
    pending = deque([(root_pid, root_start_ticks, None, True)])
    # Already proven descendants remain owned if they outlive/reparent from root.
    pending.extend((item["pid"], item["start_ticks"], item.get("parent_identity"), False)
                   for key, item in seen.items() if key != root_key and not item.get("lost"))
    live, visited, losses, complete = {}, set(), [], True
    while pending:
        pid, expected, parent_key, is_root = pending.popleft()
        if pid == observer_pid or pid in visited:
            continue
        visited.add(pid)
        record, error = read_process(pid, proc, include_pss)
        key = str(pid) + ":" + str(expected) if expected is not None else None
        if record is None or expected is not None and record["start_ticks"] != expected:
            reason = error or "pid_reused"
            losses.append({"identity": key, "pid": pid, "reason": reason})
            if key in seen:
                seen[key]["lost"] = reason
            if reason not in {"FileNotFoundError", "ProcessLookupError", "pid_reused"}:
                complete = False
            continue
        key = identity(record)
        if expected is None:
            parent = live.get(parent_key)
            ownership_error = ("unproven_descendant" if parent is None or record["ppid"] != parent["pid"] else
                               verify_identity(parent["pid"], parent["start_ticks"], proc))
            if ownership_error:
                losses.append({"identity": key, "reason": ownership_error})
                complete = False
                continue
        if key not in seen and len(seen) >= max_processes:
            raise ValueError("bounded observed-process identity capacity exceeded")
        previous = seen.get(key)
        owner = live.get(parent_key) or seen.get(parent_key) or {}
        record.update(identity=key, parent_identity=parent_key, epoch=epoch, monotonic=monotonic,
                      classification=classify(record["argv"], owner.get("classification"), is_root, root_context))
        # A reparented known process keeps classification learned from proven ancestry.
        if previous and record["classification"]["arm"] is None:
            record["classification"] = previous["classification"]
        record["first_seen_monotonic"] = previous["first_seen_monotonic"] if previous else monotonic
        record["first_seen_epoch"] = previous["first_seen_epoch"] if previous else epoch
        record["cpu_delta_ticks"] = None if previous is None else (
            record["utime_ticks"] + record["stime_ticks"] - previous["utime_ticks"] - previous["stime_ticks"])
        record["cpu_progress"] = record["cpu_delta_ticks"] is not None and record["cpu_delta_ticks"] > 0
        seen[key] = record
        live[key] = record
        child_ids, errors = children(pid, proc, expected_start_ticks=record["start_ticks"])
        if errors:
            record["errors"]["children"] = errors
            complete = False
        pending.extend((child, None, key, False) for child in sorted(child_ids) if child not in visited)
    return {"type": "frame", "epoch": epoch, "monotonic": monotonic,
            "complete": complete, "processes": list(live.values()), "losses": losses}


def execution_nodes(value):
    """Accept one documented SCAU hostname string or an explicit node list.

    No undocumented comma/space-separated multi-node string grammar is assumed.
    None denotes absent evidence; an explicit empty list remains contradictory.
    """
    if value is None:
        return None
    values = [value] if isinstance(value, str) else value
    if not isinstance(values, list) or any(not isinstance(node, str) or
        not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", node) for node in values):
        raise ValueError("invalid scheduler execution nodes")
    return set(values)


def allocation_identity(job, host, job_id, required_cpus=20, completed=False, require_requested=False):
    states = {"SUCCEEDED"} if completed else {"RUNNING"}
    if str(job.get("jobId")) != str(job_id) or job.get("state") not in states or job.get("queue") != "arm":
        raise ValueError("wrong job identity/state/ARM queue")
    groups = job["resGroups"]
    if not groups or any(group.get("replica", 1) != 1 for group in groups):
        raise ValueError("unsupported replica allocation")
    def cpu(value):
        if isinstance(value, bool) or int(value) != float(value) or int(value) < 1:
            raise ValueError("invalid scheduler CPU")
        return int(value)
    requested = sum(cpu(group["resReq"]["cpu"]) for group in groups)
    allocated = sum(cpu(group["resAlloc"]["cpu"]) for group in groups)
    usage_nodes = execution_nodes([row["execNode"] for group in groups for row in group.get("nodeResUsages", [])])
    task_nodes = execution_nodes(job.get("taskExecNodes"))
    if usage_nodes and task_nodes is not None and usage_nodes != task_nodes:
        raise ValueError("contradictory scheduler execution node records")
    nodes = sorted(usage_nodes if usage_nodes else task_nodes or [])
    node_count = None
    if "taskExecNodesCount" in job:
        node_count = cpu(job["taskExecNodesCount"])
        if node_count != len(nodes):
            raise ValueError("scheduler execution node count disagrees with node evidence")
    if nodes != [host] or allocated != required_cpus:
        raise ValueError("observer requires the same single node reviewed actual CPU allocation")
    if require_requested and requested != required_cpus:
        raise ValueError("requested allocation differs from reviewed CPU request")
    return {"job_id": str(job_id), "requested_cpus": requested, "allocated_cpus": allocated,
            "nodes": nodes, "task_exec_nodes_count": node_count}


def scheduler_job(payload, job_id):
    if "jobId" in payload:
        return payload
    if payload.get("code") != "success" or payload.get("data", {}).get("errorData"):
        raise ValueError("scheduler reply unsuccessful")
    rows = [row for row in payload["data"]["successData"] if str(row.get("jobId")) == str(job_id)]
    if len(rows) != 1:
        raise ValueError("missing/duplicate scheduler job")
    return rows[0]


def overhead():
    usage = resource.getrusage(resource.RUSAGE_SELF)
    counters, error = read_io(Path("/proc") / str(os.getpid()) / "io")
    thread_counters, thread_error = read_io(Path("/proc") / str(os.getpid()) / "task" / str(os.getpid()) / "io")
    return {"user_cpu_seconds": usage.ru_utime, "system_cpu_seconds": usage.ru_stime,
            "raw_child_inclusive_proc_io": counters, "io_error": error,
            "own_main_thread_io": thread_counters, "own_main_thread_io_error": thread_error,
            "epoch": time.time(), "monotonic": time.monotonic()}


def observe(handle, root_pid, root_start_ticks, *, interval_seconds=.5, include_pss=False,
            max_seconds=None, child=None, started=None):
    if not math.isfinite(interval_seconds) or not .01 <= interval_seconds <= 30:
        raise ValueError("sampling interval must be 0.01 through 30 seconds")
    if max_seconds is not None and (not math.isfinite(max_seconds) or max_seconds <= 0):
        raise ValueError("max_seconds must be positive and finite")
    started = overhead() if started is None else started
    seen, frames, stop = {}, 0, "tree_finished"
    try:
        while True:
            frame = capture_tree(root_pid, root_start_ticks, seen, include_pss=include_pss,
                                 observer_pid=os.getpid())
            emit(handle, frame)
            frames += 1
            # poll reaps only this launcher-owned root, never a watched foreign child.
            if child is not None:
                child.poll()
            alive = [row for row in frame["processes"] if row["state"] not in {"Z", "X"}]
            if not alive:
                break
            if max_seconds is not None and time.monotonic() - started["monotonic"] >= max_seconds:
                stop = "duration_limit"
                break
            time.sleep(interval_seconds)
    except BaseException:
        stop = "observer_error"
        raise
    finally:
        # Stream identities individually: no giant final summary and no exit-counter fiction.
        for row in seen.values():
            emit(handle, {"type": "last_seen", "process": row,
                          "terminal_counters_exact": False})
        ended = overhead()
        def io_delta(field):
            if started.get(field) is None or ended.get(field) is None:
                return None
            return {key: None if started[field].get(key) is None or ended[field].get(key) is None else
                    ended[field][key] - started[field][key] for key in IO_KEYS}
        emit(handle, {"type": "finish", "stop": stop, "frames": frames, "seen_processes": len(seen),
                      "epoch": ended["epoch"], "monotonic": ended["monotonic"],
                      "observer_overhead": {"wall_seconds": ended["monotonic"] - started["monotonic"],
                          "cpu_seconds": ended["user_cpu_seconds"] + ended["system_cpu_seconds"] -
                          started["user_cpu_seconds"] - started["system_cpu_seconds"], "io": None,
                          "own_process_io_exact": None,
                          "own_main_thread_io_delta": io_delta("own_main_thread_io"),
                          "raw_child_inclusive_proc_io_delta": io_delta("raw_child_inclusive_proc_io"),
                          "own_lifetime_cpu_seconds_to_finish_sample": ended["user_cpu_seconds"] + ended["system_cpu_seconds"],
                          "raw_child_inclusive_proc_io_to_finish_sample": ended["raw_child_inclusive_proc_io"],
                          "own_main_thread_io_to_finish_sample": ended["own_main_thread_io"],
                          "semantics": "own CPU and main-thread-only IO; full-process own IO unknown. Raw /proc/PID/io may include reaped workload and must not be called observer IO; final write/teardown excluded"},
                      "sampling_losses": ["never-seen short-lived children unknown",
                          "own CPU after last sample unknown; own CPU counters are lower bounds",
                          "raw IO includes waited-for children; no additive tree or arm byte total",
                          "instantaneous memory peaks between frames may be missed",
                          "polling cannot provide exact stage boundaries or simultaneous execution"]})
    return stop


def immutable_json(path, payload, roots=None):
    """Publish complete bytes with an exclusive link, or verify exact reuse."""
    path = Path(os.path.abspath(path))
    if path.exists():
        if path.is_symlink() or path.stat().st_uid != os.getuid() or read_json(path) != payload:
            raise ValueError("conflicting immutable receipt: " + str(path))
        return
    safe_new_output(path, roots)
    path.parent.mkdir(parents=True, exist_ok=True)
    safe_new_output(path, roots)
    descriptor, temporary = tempfile.mkstemp(prefix=".receipt-", dir=path.parent)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            json.dump(payload, handle, sort_keys=True, allow_nan=False)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        # Recheck parent traversal immediately before publication. Receipts are
        # under an owned log directory, never under scientific outputs.
        safe_new_output(path, roots)
        try:
            os.link(temporary, path)
        except FileExistsError:
            if path.is_symlink() or read_json(path) != payload:
                raise ValueError("conflicting concurrent receipt")
        directory = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
        try:
            os.fsync(directory)
        finally:
            os.close(directory)
    finally:
        Path(temporary).unlink()


def publish_binding(path, payload, roots=None):
    if not re.fullmatch(r"[0-9]+", str(payload.get("job_id", ""))):
        raise ValueError("binding requires exactly one numeric scheduler ID")
    immutable_json(path, payload, roots)


def await_binding(path, observation_id, descriptor_sha256, timeout=120):
    if not math.isfinite(timeout) or not 0 < timeout <= 600:
        raise ValueError("binding wait must be positive, finite and bounded")
    deadline = time.monotonic() + timeout
    while True:
        try:
            binding = read_json(path)
        except FileNotFoundError:
            if time.monotonic() >= deadline:
                raise TimeoutError("post-submit binding absent; science not launched")
            time.sleep(min(.05, max(0, deadline - time.monotonic())))
            continue
        if (binding.get("observation_id") != observation_id or
            binding.get("descriptor_sha256") != descriptor_sha256 or
            not re.fullmatch(r"[0-9]+", str(binding.get("job_id", "")))):
            raise ValueError("post-submit binding identity/hash mismatch")
        return binding


def query_own_job(job_id):
    if not re.fullmatch(r"[0-9]+", str(job_id)):
        raise ValueError("invalid own scheduler ID")
    return json.loads(subprocess.check_output(["djob", "-J", "-ll", str(job_id)],
                                             text=True, timeout=30))


CONTEXT_KEYS = ("arm", "repeat", "job_id", "rule", "stage", "chromosome", "batch")


def classify_cluster(argv, parent, root, context):
    source = context if root else parent or context
    value = {key: source.get(key) for key in CONTEXT_KEYS}
    value.update(role=context.get("role", "unknown") if root else "unknown", method="validated-descriptor+owned-ancestry")
    if not argv:
        return value
    stage = option(argv, "--stage")
    driver = next((R_DRIVERS[Path(arg).name] for arg in argv if Path(arg).name in R_DRIVERS), None)
    runner = any(Path(arg).name == "run_3dnetmod_staged.py" for arg in argv)
    if context.get("role") == "reference" and "reference" in argv and any(
        Path(arg).name == "benchmark_3dnetmod_staged.py" for arg in argv):
        value["role"] = "serial-science"
    elif "snakemake" in argv and "-m" in argv:
        value["role"] = "controller" if context.get("role") == "controller" else "stage-controller"
    elif context.get("role") == "controller" and (Path(argv[0]).name in {"djob", "dsub"} or
        any(Path(arg).name in {"tad_staged_cluster.py", "submit_tad_job.py", "dsub_submit_tad.sh"} for arg in argv)):
        value["role"] = "controller"
    elif Path(argv[0]).name in {"bash", "sh"}:
        value["role"] = context.get("role", "unknown")
    elif stage and runner:
        if value["stage"] is not None and value["stage"] != stage:
            value.update(role="conflict", method="descriptor-stage-conflicts-with-argv")
        else:
            value.update(stage=stage, role="serial-science")
    elif "--worker-spec" in argv and runner:
        if (parent or {}).get("role") in {"dispatcher", "worker"}:
            value["role"] = "worker"
        else:
            value["role"] = "dispatcher" if value["stage"] in {"build-windows", "gps-mmcp"} else "serial-science"
            # Actual max-gamma: stage -> serial --worker-spec -> nested
            # --worker-spec task-batch -> fork Pool. The spec pathname is not
            # parsed/read; the two proven worker-spec ancestry levels bind it.
            if value["stage"] == "max-gamma" and (parent or {}).get("worker_spec_layer") == "serial-max-gamma":
                value["role"] = "dispatcher"
        if value["stage"] == "max-gamma" and value["role"] == "serial-science":
            value["worker_spec_layer"] = "serial-max-gamma"
    elif driver:
        value.update(stage=driver, role="worker" if (parent or {}).get("role") in {"driver", "worker", "serial-science"}
                     and (parent or {}).get("stage") == driver else "serial-science")
    elif (parent or {}).get("role") in {"dispatcher", "worker", "serial-science"}:
        value["role"] = "uncertain-worker"
    return value


def safe_emit(handle, payload):
    try:
        emit(handle, payload)
        return True
    except (OSError, ValueError, TypeError):
        return False


def surviving_descendants(seen, root_pid, root_start_ticks):
    """After root wait/poll, resample proven descendants, never stale root rows."""
    survivors, losses = [], []
    for previous in seen.values():
        if (previous["pid"], previous["start_ticks"]) == (root_pid, root_start_ticks):
            continue
        record, error = read_process(previous["pid"])
        if record is None or record["start_ticks"] != previous["start_ticks"]:
            losses.append({"pid": previous["pid"], "start_ticks": previous["start_ticks"],
                           "reason": error or "pid_reused_after_root_exit"})
        elif record["state"] not in {"Z", "X"}:
            survivors.append({"pid": record["pid"], "start_ticks": record["start_ticks"]})
    return survivors, losses


def supervise_child(handle, command, *, cwd, context, interval_seconds=.5, include_pss=False):
    """Wait/reap the original child despite collector faults; no retries/setsid.

    SIGTERM/SIGINT/SIGHUP forward to this Popen child only. Existing process
    groups remain intact. A group-delivered signal may already reach the child;
    forwarding adds no unrelated targets. Descendant termination is the original
    child's/scheduler's responsibility. SIGKILL cannot produce a closure.
    """
    if not command or not math.isfinite(interval_seconds) or not .01 <= interval_seconds <= 30:
        raise ValueError("invalid reviewed command/sampling interval")
    previous_handlers, pending_signals = {}, []
    child = None
    complete, seen, frames = True, {}, 0
    started = overhead()
    def forward(signum, frame):
        pending_signals.append(signum)
        if child is not None and child.poll() is None:
            try:
                child.send_signal(signum)
            except ProcessLookupError:
                pass
    for signum in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        previous_handlers[signum] = signal.signal(signum, forward)
    launch_before = {"epoch": time.time(), "monotonic": time.monotonic()}
    launch_after = None
    try:
        child = subprocess.Popen(command, cwd=cwd)
        launch_after = {"epoch": time.time(), "monotonic": time.monotonic()}
        for signum in pending_signals:
            if child.poll() is None:
                child.send_signal(signum)
        complete &= safe_emit(handle, {"type": "child_launch", "pid": child.pid,
            "before": launch_before, "after": launch_after, "command": command, "cwd": str(cwd),
            "context": context})
        try:
            record, error = read_process(child.pid)
        except Exception as error:
            record, error = None, type(error).__name__
        if record is None:
            if child.poll() is None:
                complete = False
                safe_emit(handle, {"type": "collector_failure", "reason": "running_child_identity_unavailable", "error": error})
            else:
                safe_emit(handle, {"type": "sampling_loss", "reason": "short_child_identity_unavailable", "error": error})
        else:
            complete &= safe_emit(handle, {"type": "root_identity", "pid": child.pid,
                                          "start_ticks": record["start_ticks"]})
            try:
                while True:
                    frame = capture_tree(child.pid, record["start_ticks"], seen,
                        include_pss=include_pss, observer_pid=os.getpid(), root_context=context)
                    emit(handle, frame)
                    frames += 1
                    complete &= frame["complete"]
                    if child.poll() is not None:
                        survivors, losses = surviving_descendants(seen, child.pid, record["start_ticks"])
                        if losses:
                            safe_emit(handle, {"type": "sampling_loss", "reason": "descendant_terminal_counters_unobserved",
                                               "losses": losses})
                        if survivors:
                            complete = False
                            safe_emit(handle, {"type": "collector_failure", "reason": "owned_descendants_outlive_jobscript",
                                               "proven_live_identities": survivors})
                        break
                    time.sleep(interval_seconds)
            except Exception as error:
                complete = False
                safe_emit(handle, {"type": "collector_failure", "reason": type(error).__name__, "error": str(error)})
        rc = child.wait()
    finally:
        # Sampling errors and output errors never orphan this exact original child.
        if child is not None:
            rc = child.wait()
            wait_return = {"epoch": time.time(), "monotonic": time.monotonic()}
            for row in seen.values():
                complete &= safe_emit(handle, {"type": "last_seen", "process": row, "terminal_counters_exact": False})
            complete &= safe_emit(handle, {"type": "child_wait", "returncode": rc, "wait_return": wait_return,
                "launch_before": launch_before, "launch_after": launch_after, "context": context,
                "signals_forwarded": pending_signals})
            ended = overhead()
            complete &= safe_emit(handle, {"type": "finish", "stop": "tree_finished" if complete else "observer_error",
                "frames": frames, "seen_processes": len(seen), "epoch": ended["epoch"], "monotonic": ended["monotonic"],
                "observer_overhead": {"cpu_seconds": ended["user_cpu_seconds"] + ended["system_cpu_seconds"] -
                    started["user_cpu_seconds"] - started["system_cpu_seconds"],
                    "own_lifetime_cpu_seconds_to_finish_sample": ended["user_cpu_seconds"] + ended["system_cpu_seconds"],
                    "wall_seconds": ended["monotonic"] - started["monotonic"],
                    "raw_child_inclusive_proc_io": ended["raw_child_inclusive_proc_io"],
                    "own_main_thread_io": ended["own_main_thread_io"], "own_process_io_exact": None},
                "sampling_losses": ["never-seen processes unknown", "last-seen CPU lower bound; terminal increments unknown",
                    "raw process IO non-additive; whole science bytes unknown", "sampled memory misses peaks"]})
            safe_emit(handle, {"type": "closure", "resource_complete": bool(complete), "child_returncode": rc,
                               "epoch": time.time(), "monotonic": time.monotonic()})
        for signum, handler in previous_handlers.items():
            signal.signal(signum, handler)
    return 128 - rc if rc < 0 else rc


def reference_cpus():
    """R runs alone, so its reviewed allocation is the whole global budget."""
    from tad_staged_cluster import reference_cpus as budget
    return budget()


def validate_descriptor(descriptor, command):
    if descriptor.get("schema_version") != 2 or descriptor.get("arm") not in {"R", "N"} or descriptor.get("repeat") not in {1, 2, 3}:
        raise ValueError("invalid cluster descriptor identity")
    cpus = descriptor["requested_cpus"]
    # Lazy import: this module is imported by launchers that must not read the
    # budget environment until a descriptor is actually validated.
    from tad_staged_cluster import TOTAL_CPU_BUDGET, worker_budget
    if isinstance(cpus, bool) or not isinstance(cpus, int) or not 1 <= cpus <= TOTAL_CPU_BUDGET:
        raise ValueError("invalid reviewed CPU allocation")
    if descriptor["role"] not in {"reference", "controller", "stage-controller"} or (
        descriptor["role"] == "reference" and (descriptor["arm"] != "R" or cpus != reference_cpus())) or (
        descriptor["role"] == "controller" and (descriptor["arm"] != "N" or cpus != 1)) or (
        descriptor["role"] == "stage-controller" and (descriptor["arm"] != "N" or cpus > worker_budget("cluster"))):
        raise ValueError("reviewed role/allocation conflict")
    if command != descriptor["child_argv"] or not Path(descriptor["cwd"]).is_absolute():
        raise ValueError("reviewed original command/cwd conflict")
    for path_key, hash_key in (("experiment", "experiment_sha256"), ("arm_manifest", "arm_manifest_sha256"),
                               ("jobscript", "jobscript_sha256")):
        if digest(descriptor[path_key]) != descriptor[hash_key]:
            raise ValueError("descriptor source changed: " + path_key)
    if digest(__file__) != descriptor["observer_source_sha256"]:
        raise ValueError("executed observer differs from frozen descriptor")


def cluster_run(args):
    host = platform.node()
    if host.lower().startswith(("cli-", "login")):
        raise ValueError("observer refuses login-node execution")
    descriptor = read_json(args.descriptor)
    command = args.command[1:] if args.command and args.command[0] == "--" else args.command
    validate_descriptor(descriptor, command)
    if not math.isfinite(args.interval_seconds) or not .01 <= args.interval_seconds <= 30:
        raise ValueError("invalid sampling interval")
    boot, error = optional_text("/proc/sys/kernel/random/boot_id")
    if error:
        raise ValueError("boot identity unavailable")
    with open_new_output(args.output) as handle:
        try:
            binding = await_binding(args.binding, descriptor["observation_id"], digest(args.descriptor),
                                    args.binding_timeout_seconds)
            if digest(binding["reviewed_wrapper"]) != binding["reviewed_wrapper_sha256"]:
                raise ValueError("bound reviewed wrapper hash changed")
            if descriptor.get("parent_binding"):
                parent = read_json(descriptor["parent_binding"])
                if parent["job_id"] != descriptor["parent_job_id"] or parent["observation_id"] != descriptor["parent_observation_id"]:
                    raise ValueError("controller parent binding changed")
            query_before = {"epoch": time.time(), "monotonic": time.monotonic()}
            raw = query_own_job(binding["job_id"])
            query_after = {"epoch": time.time(), "monotonic": time.monotonic()}
            raw_path = Path(str(args.output) + ".admission.json")
            immutable_json(raw_path, raw)
            own_job = scheduler_job(raw, binding["job_id"])
            submitted_wrapper = binding.get("submitted_wrapper", binding["reviewed_wrapper"])
            if (own_job.get("cmd") != submitted_wrapper or own_job.get("execPath") != descriptor["cwd"] or
                own_job.get("user") != pwd.getpwuid(os.getuid()).pw_name):
                raise ValueError("bound scheduler job does not execute this reviewed script/cwd/account")
            if "submitted_wrapper" in binding and digest(submitted_wrapper) != binding["submitted_wrapper_sha256"]:
                raise ValueError("actual submitted adapter wrapper changed")
            allocation = allocation_identity(own_job, host, binding["job_id"],
                                              descriptor["requested_cpus"], require_requested=True)
            context = {key: descriptor.get(key) for key in CONTEXT_KEYS}
            context.update(job_id=binding["job_id"], role=descriptor["role"])
            metadata = {"type": "ready", "schema_version": 2, "experiment": descriptor["experiment"],
                "experiment_sha256": descriptor["experiment_sha256"], "host": host, "boot_id": boot.strip(),
                "descriptor_sha256": digest(args.descriptor), "observation_id": descriptor["observation_id"],
                "binding_sha256": digest(args.binding), "scheduler": allocation, "context": context,
                "allocation_record": str(raw_path), "allocation_record_sha256": digest(raw_path),
                "allocation_query": {"argv": ["djob", "-J", "-ll", binding["job_id"]],
                    "before": query_before, "after": query_after, "method": "direct bound own-job query"},
                "jobscript_sha256": descriptor["jobscript_sha256"], "observer_source_sha256": digest(__file__),
                "observer_pid": os.getpid(), "interval_seconds": args.interval_seconds, "pss_requested": args.pss,
                "clock_ticks_per_second": os.sysconf("SC_CLK_TCK"), "epoch": time.time(), "monotonic": time.monotonic(),
                "cross_host_skew_bound_seconds": None, "clock_quality": "no verified inter-host skew bound"}
            emit(handle, metadata)
        except Exception as error:
            safe_emit(handle, {"type": "admission_failure", "error": type(error).__name__, "reason": str(error),
                               "science_launched": False, "epoch": time.time(), "monotonic": time.monotonic()})
            raise
        return supervise_child(handle, command, cwd=Path(descriptor["cwd"]), context=context,
                               interval_seconds=args.interval_seconds, include_pss=args.pss)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    for mode in ("run", "watch"):
        part = sub.add_parser(mode)
        part.add_argument("--experiment", required=True, type=Path)
        part.add_argument("--scheduler-job-id", required=True)
        part.add_argument("--allocation-json", required=True, type=Path)
        part.add_argument("--output", required=True, type=Path)
        part.add_argument("--interval-seconds", type=float, default=.5)
        part.add_argument("--max-seconds", type=float)
        part.add_argument("--pss", action="store_true")
        if mode == "watch":
            part.add_argument("--root-pid", required=True, type=int)
            part.add_argument("--root-start-ticks", required=True, type=int)
        else:
            part.add_argument("--cwd", required=True, type=Path)
            part.add_argument("command", nargs=argparse.REMAINDER)
    cluster = sub.add_parser("cluster-run")
    for flag in ("descriptor", "binding", "output"):
        cluster.add_argument("--" + flag, required=True, type=Path)
    cluster.add_argument("--interval-seconds", type=float, default=.5)
    cluster.add_argument("--binding-timeout-seconds", type=float, default=120)
    cluster.add_argument("--pss", action="store_true")
    cluster.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    if args.mode == "cluster-run":
        return cluster_run(args)
    if args.mode == "watch" and (args.root_pid < 1 or args.root_start_ticks < 1 or args.root_pid == os.getpid()):
        raise ValueError("watch requires a positive independent root identity")
    host = platform.node()
    if host.lower().startswith(("cli-", "login")):
        raise ValueError("observer refuses login-node execution")
    allocation = allocation_identity(scheduler_job(read_json(args.allocation_json), args.scheduler_job_id),
                                     host, args.scheduler_job_id)
    if not math.isfinite(args.interval_seconds) or not .01 <= args.interval_seconds <= 30:
        raise ValueError("invalid interval")
    if args.max_seconds is not None and (not math.isfinite(args.max_seconds) or args.max_seconds <= 0):
        raise ValueError("invalid duration")
    command = args.command if args.mode == "run" else None
    if command and command[0] == "--":
        command = command[1:]
    if args.mode == "run" and not command:
        raise ValueError("supply unchanged reviewed paired command after --")
    before = overhead()
    boot, error = optional_text("/proc/sys/kernel/random/boot_id")
    if error:
        raise ValueError("boot identity unavailable")
    with open_new_output(args.output) as handle:
        metadata = {"type": "header", "schema_version": 1, "experiment": str(args.experiment.resolve()),
                    "experiment_sha256": digest(args.experiment), "host": host, "boot_id": boot.strip(),
                    "scheduler": allocation, "allocation_record_sha256": digest(args.allocation_json),
                    "observer_source_sha256": digest(__file__), "observer_pid": os.getpid(),
                    "interval_seconds": args.interval_seconds,
                    "clock_ticks_per_second": os.sysconf("SC_CLK_TCK"), "pss_requested": args.pss,
                    "epoch": time.time(), "monotonic": time.monotonic(),
                    "cpu_semantics": "own utime+stime only; child-inclusive counters excluded",
                    "io_semantics": "raw /proc/PID/io includes waited-for children; non-additive storage/logical/call/cancellation counters"}
        # Header readiness is flushed before starting the unchanged workload.
        emit(handle, dict(metadata, type="ready", command=command))
        child = subprocess.Popen(command, cwd=args.cwd) if args.mode == "run" else None
        try:
            pid = child.pid if child else args.root_pid
            root, error = read_process(pid)
            expected = root["start_ticks"] if child and root else args.root_start_ticks if not child else None
            if root is None or root["start_ticks"] != expected:
                emit(handle, {"type": "finish", "stop": "root_identity_unavailable", "error": error})
                if child:
                    return child.wait()
                raise ValueError("watch root missing/reused")
            metadata.update(root_pid=pid, root_start_ticks=expected, root_argv=root["argv"], command=command)
            emit(handle, metadata)
            observe(handle, pid, expected, interval_seconds=args.interval_seconds, include_pss=args.pss,
                    max_seconds=args.max_seconds, child=child, started=before)
        except BaseException:
            if child is not None:
                try:
                    child.wait()
                except BaseException:
                    pass  # Keep the original observation failure primary.
            raise
        return child.wait() if child else 0


if __name__ == "__main__":
    raise SystemExit(main())
