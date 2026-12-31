"""Run one external command under the contract limits and record what it cost."""
from dataclasses import dataclass
import os
from pathlib import Path
import shlex
import signal
import subprocess
import time

import psutil

from benchmark.contract import load_contract

POLL_SECONDS = 0.2
GRACE_SECONDS = 2.0


class ToolFailure(RuntimeError):
    def __init__(self, outcome, exit_code, reason):
        super().__init__(reason)
        self.outcome, self.exit_code, self.reason = outcome, exit_code, reason


@dataclass(frozen=True)
class Limits:
    wall_seconds: float
    rss_gb: float
    cpus: int

    @classmethod
    def from_contract(cls, cpus=None):
        raw = load_contract()["resolution_tracks"]["native_4kb"]["competitor_stress_test"][
            "limits_per_tool_and_chromosome"]
        return cls(raw["wall_hours"] * 3600, raw["peak_rss_gb"], min(cpus or raw["cpus"], raw["cpus"]))


def tool_environment(threads=1):
    """PATH of the benchmark environment and one BLAS thread unless asked for more."""
    root = Path(os.environ.get("DIFF_TAD_BENCH", load_contract()["environment"]["root"]))
    environment = dict(os.environ)
    environment["PATH"] = f"{root / 'py' / 'bin'}{os.pathsep}{environment.get('PATH', '')}"
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        environment[name] = str(threads)
    environment.pop("PYTHONPATH", None)
    return environment


def rscript():
    root = Path(os.environ.get("DIFF_TAD_BENCH", load_contract()["environment"]["root"]))
    return str(root / "r" / "bin" / "Rscript")


def _tree_usage(process, cpu):
    """Summed RSS of the process tree; ``cpu`` keeps the last CPU time seen per process."""
    rss = 0
    try:
        members = [process, *process.children(recursive=True)]
    except psutil.NoSuchProcess:
        return 0
    for member in members:
        try:
            with member.oneshot():
                times = member.cpu_times()
                cpu[member.pid] = times.user + times.system
                rss += member.memory_info().rss
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            continue
    return rss


def _end_group(process, grace=GRACE_SECONDS):
    """End every process of the session that ``process`` started, also after it has exited itself.

    Spawned workers and their resource tracker outlive a killed or careless parent. SIGTERM comes
    first; whatever ignores it is killed after the grace time.
    """
    for sent in (signal.SIGTERM, signal.SIGKILL):
        deadline = time.monotonic() + grace
        try:
            os.killpg(process.pid, sent)
            while time.monotonic() < deadline:
                process.poll()                       # a leader nobody waited for stays in the group
                os.killpg(process.pid, 0)
                time.sleep(0.02)
        except ProcessLookupError:                   # the group is empty
            break
    process.wait()


def run_command(command, log_path, limits, cwd=None):
    """Return the resource record; raise ToolFailure on timeout, memory limit, SIGKILL or a non-zero exit."""
    command = [str(part) for part in command]
    log_path = Path(log_path)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    started, peak, cpu, outcome = time.monotonic(), 0, {}, None
    with open(log_path, "a") as log:
        log.write(f"$ {shlex.join(command)}\n")
        log.flush()
        try:
            process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, cwd=cwd,
                                       env=tool_environment(), start_new_session=True)
        except OSError as error:
            raise _failure({"command": shlex.join(command), "wall_seconds": 0.0, "cpu_seconds": 0.0,
                            "peak_rss_gb": 0.0}, "error", 127, str(error)) from error
        watched = psutil.Process(process.pid)
        try:
            while process.poll() is None:
                peak = max(peak, _tree_usage(watched, cpu))
                if peak > limits.rss_gb * 1024 ** 3:
                    outcome = "oom"
                elif time.monotonic() - started > limits.wall_seconds:
                    outcome = "timeout"
                if outcome:
                    break
                time.sleep(POLL_SECONDS)
        finally:
            wall = time.monotonic() - started        # ending leftovers is not part of the cost
            _end_group(process)
    record = {"command": shlex.join(command), "wall_seconds": wall,
              "cpu_seconds": float(sum(cpu.values())), "peak_rss_gb": peak / 1024 ** 3}
    code = process.returncode
    if outcome is None and code in (-signal.SIGKILL, 128 + signal.SIGKILL):
        outcome = "oom"
        raise _failure(record, outcome, code, "killed by SIGKILL (memory limit, scheduler or login-node watchdog)")
    if outcome:
        raise _failure(record, outcome, code, f"{outcome}: limits {limits.wall_seconds:g} s, {limits.rss_gb:g} GB")
    if code:
        tail = " | ".join(log_path.read_text(errors="replace").strip().splitlines()[-3:])
        raise _failure(record, "error", code, f"exit {code}: {tail}"[:500])
    return record


def _failure(record, outcome, code, reason):
    failure = ToolFailure(outcome, code, reason)
    failure.record = record
    return failure
