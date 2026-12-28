#!/usr/bin/env python3
"""Submit/reuse one staged Donau job with a same-process registry lock."""
from contextlib import contextmanager
import errno
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

import tad_staged_cluster as cluster

PROJECT = Path(__file__).resolve().parents[1]
LIVE = {"RUNNING", "PENDING", "WAITING", "SUSPENDED", "STOPPED"}
TERMINAL = {"SUCCEEDED", "FAILED", "CANCELED", "CANCELLED", "ENDED"}


def owned_output(path):
    path = Path(path).resolve()
    return "legacy" not in path.parts and any(PROJECT / name in path.parents
                                               for name in ("results", "tmp", "logs"))


@contextmanager
def registry_lock(logs, timeout=30):
    """Acquire and release on this PID; scheduler children inherit no lock FD."""
    path = logs / "submit.lock"
    if path.resolve().parent != logs:
        raise ValueError("Unsafe submission registry lock path")
    with path.open("a") as handle:
        deadline = time.monotonic() + timeout
        while True:
            try:
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except OSError as error:
                if error.errno not in (errno.EAGAIN, errno.EACCES):
                    raise
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    raise RuntimeError("Submission registry is busy; no duplicate job submitted")
                time.sleep(min(0.05, remaining))
        try:
            yield
        finally:
            fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def scheduler(command):
    result = subprocess.run(command, cwd=PROJECT, text=True, capture_output=True,
                            close_fds=True, check=True)
    return result.stdout


def atomic_marker(path, value):
    descriptor, temporary = tempfile.mkstemp(prefix=path.name + ".tmp-", dir=path.parent)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            handle.write(value)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
        directory = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY)
        try:
            os.fsync(directory)
        finally:
            os.close(directory)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def submit(cpus, rule, script):
    if not re.fullmatch(r"[1-9][0-9]*", cpus) or not cluster.accepts_worker_cpus(int(cpus)):
        raise ValueError("Invalid staged TAD CPU request: " + cpus)
    if not re.fullmatch(r"[A-Za-z0-9_]+", rule):
        raise ValueError("Invalid staged TAD rule name")
    script = Path(script).resolve()
    if not script.is_file() or PROJECT not in script.parents or "legacy" in script.parts:
        raise ValueError("Job script must exist inside this account project")
    content = script.read_bytes()
    source = content.decode("utf-8")
    content_hash = hashlib.sha256(content).hexdigest()
    output_hash = content_hash  # compatibility for plain scripts without properties
    for line in source.splitlines():
        if line.startswith("# properties = "):
            properties = json.loads(line.split(" = ", 1)[1])
            if not isinstance(properties, dict):
                raise ValueError("Unsafe or missing staged job outputs")
            outputs = properties.get("output", [])
            if not isinstance(outputs, list) or not outputs:
                raise ValueError("Unsafe or missing staged job outputs")
            paths = [Path(value).resolve() for value in outputs]
            if any(not owned_output(path) for path in paths):
                raise ValueError("Unsafe or missing staged job outputs")
            output_hash = hashlib.sha256(json.dumps(sorted(map(str, paths))).encode()).hexdigest()
            break
    logs = Path(os.environ.get("TAD_CLUSTER_LOG_DIR", str(PROJECT / "logs/3dnetmod-staged/cluster"))).resolve()
    if PROJECT / "logs" not in logs.parents or "legacy" in logs.parts:
        raise ValueError("Submission logs must belong to this account project/logs")
    logs.mkdir(parents=True, exist_ok=True)
    marker = logs / (rule + "_" + output_hash + ".job")
    if marker.resolve().parent != logs:
        raise ValueError("Unsafe submission registry marker path")
    ledger = logs / "submissions.tsv"
    if ledger.resolve().parent != logs:
        raise ValueError("Unsafe submission ledger path")
    with registry_lock(logs):
        if marker.exists():
            previous_text = marker.read_text(encoding="utf-8")
            if previous_text.startswith("{"):
                intent = json.loads(previous_text)
                if not isinstance(intent, dict) or intent.get("status") != "submission-intent":
                    raise ValueError("Malformed prior submission registry marker")
                raise RuntimeError("Prior submission outcome is unknown; refusing duplicate submission")
            previous = previous_text.split()
            if (len(previous) != 3 or not re.fullmatch(r"[0-9]+", previous[0])
                    or not re.fullmatch(r"[1-9][0-9]*", previous[1])
                    or not re.fullmatch(r"[0-9a-f]{64}", previous[2])):
                raise ValueError("Malformed prior submission registry marker")
            job_id, previous_cpus, previous_hash = previous
            lines = scheduler(["djob", "--no-header", job_id]).splitlines()
            fields = lines[0].split() if lines else []
            state = fields[2] if len(fields) >= 3 and fields[0] == job_id else "UNKNOWN"
            if state in LIVE:
                if previous_cpus != cpus or previous_hash != content_hash:
                    raise RuntimeError("Live job already owns these outputs with different command/resources")
                return job_id
            if state not in TERMINAL:
                raise RuntimeError("Cannot establish prior job state; refusing duplicate submission")
        descriptor, wrapper_name = tempfile.mkstemp(prefix="wrapper_" + rule + "_", suffix=".sh", dir=logs)
        wrapper = Path(wrapper_name)
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            handle.write("#!/usr/bin/env bash\nset -euo pipefail\n")
            handle.write("export PYTHONDONTWRITEBYTECODE=1\n")
            handle.write("export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1\n")
            handle.write(source)
        wrapper.chmod(0o700)
        name = "tad_" + rule + "_" + wrapper.stem
        # Client failure cannot prove server rejection. Persist the unique
        # submission name before contacting Donau and never auto-clear an
        # unresolved intent; only a parsed job ID replaces this receipt.
        atomic_marker(marker, json.dumps({"status": "submission-intent", "name": name,
                      "cpus": cpus, "content_hash": content_hash, "output_identity": output_hash,
                      "rule": rule, "wrapper": str(wrapper)}, sort_keys=True) + "\n")
        reply = scheduler(["dsub", "--cwd", str(PROJECT), "-n", name, "-q", "arm", "-aa",
                           "-R", "cpu=" + cpus, "-o", str(logs / (name + "_%J.out")), "-s", str(wrapper)])
        found = re.search(r"<([0-9]+)>", reply)
        if found is None:
            raise RuntimeError("Cannot parse Donau job ID: " + reply.strip())
        job_id = found.group(1)
        atomic_marker(marker, job_id + " " + cpus + " " + content_hash + "\n")
        with ledger.open("a", encoding="utf-8") as handle:
            handle.write("\t".join((job_id, cpus, rule, str(wrapper))) + "\n")
        return job_id


def cli(argv=None):
    args = sys.argv[1:] if argv is None else argv
    try:
        if len(args) != 3:
            raise ValueError("Usage: dsub_submit_tad.sh CPU RULE SCRIPT")
        job_id = submit(*args)
    except subprocess.CalledProcessError as error:
        print((error.stderr or error.stdout or "Donau command failed").strip(), file=sys.stderr)
        return 1
    except (OSError, RuntimeError, ValueError, TypeError) as error:
        print(str(error), file=sys.stderr)
        return 2 if isinstance(error, (ValueError, TypeError)) else 1
    print(job_id)
    return 0


if __name__ == "__main__":
    raise SystemExit(cli())
