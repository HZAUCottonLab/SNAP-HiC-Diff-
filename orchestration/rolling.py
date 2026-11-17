#!/usr/bin/env python3
"""Run disjoint comparison batches concurrently under one supervised job cap."""
import argparse
from collections import deque
from contextlib import ExitStack, closing
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import threading
import time
import uuid

import guard
import no_plots
from equivalent_cache import rerun_arguments

WORK = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(WORK / "scripts"))
import cohort_runner as runner
from cohort_provenance import bind_sources
from cohort_targets import stage_targets
from audit_cohort import audit_comparisons


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def pending_pairs(batch, config, without_plots=False):
    """Audit final comparison products; material caches remain presence-only."""
    frame = no_plots.audit_numerical(batch, config) if without_plots else audit_comparisons(batch, Path(config["outdir"]), config)
    complete = frame.status.eq("ready")
    if not without_plots:
        complete &= frame.figures_status.eq("ready")
    return list(frame.loc[~complete, "comparison"])


def require_sample_receipts(run, samples):
    """Reuse already accepted materials without rescanning their full payload inventory.

    Source identities/science are checked separately by bind_sources; individual
    comparison rules keep their existing input/provenance checks. The user has
    explicitly requested presence-only reuse of cached single-material products.
    """
    missing = [sample for sample in samples
               if not (Path(run) / "provenance/samples" / f"{sample}.json").is_file()]
    if missing:
        raise ValueError(f"Missing accepted sample records: {missing}")


class RecoveryBlocked(RuntimeError):
    """An inherited producer exhausted retries; its outputs cannot be accepted."""


def inherited_producers(root, excluded_rules=()):
    inherited = {}
    with closing(guard.connect(root)) as db:
        for row in db.execute("SELECT id,props,rule FROM jobs WHERE state IN ('PENDING','RUNNING','TERMINATING','FAILED')"):
            if row["rule"] in excluded_rules:
                continue
            comparison = json.loads(row["props"]).get("wildcards", {}).get("comparison", "*")
            inherited.setdefault(comparison, []).append(row["id"])
    return inherited


def recovery_state(root, inherited, comparisons):
    ids = list(inherited.get("*", []))
    for comparison in comparisons:
        ids.extend(inherited.get(comparison, []))
    if not ids:
        return "ready"
    with closing(guard.connect(root)) as db:
        states = [db.execute("SELECT state FROM jobs WHERE id=?", (job,)).fetchone()[0] for job in ids]
    if "FAILED" in states:
        return "failed"
    return "running" if any(state in guard.ACTIVE for state in states) else "ready"


def batch_workspace(root, work, batch, generation):
    """Fresh driver locks, shared durable metadata, preserved old worker paths."""
    root, work = Path(root), Path(work)
    cwd = root / "work" / generation / batch
    (cwd / ".snakemake").mkdir(parents=True, exist_ok=True)
    anchor = root / "work" / batch / ".snakemake"
    for name in ("metadata", "incomplete"):
        destination = anchor / name
        destination.mkdir(parents=True, exist_ok=True)
        link = cwd / ".snakemake" / name
        if not link.exists():
            link.symlink_to(destination, target_is_directory=True)
    for folder in ("config", "data", "env", "scripts"):
        destination = cwd / folder
        if not destination.exists() and (work / folder).exists():
            destination.symlink_to(work / folder, target_is_directory=True)
    return cwd


class Rolling:
    def __init__(self, run, root, without_plots=False, jobs_per_batch=250):
        self.run, self.root = Path(run).resolve(), Path(root).resolve()
        self.controller = runner.Controller(run)
        self.cache_arguments = rerun_arguments(self.run, WORK)
        self.config = self.controller.config
        self.without_plots = without_plots
        self.jobs_per_batch = jobs_per_batch
        self.completion_scope = no_plots.SCOPE if without_plots else "numerical_and_figures"
        self.env = {**os.environ, "COHORT_RUN_DIR": str(self.run), "CONDA_OFFLINE": "true",
                    "COHORT_INPUT_CHECK_MODE": "exists", "OMP_NUM_THREADS": "1",
                    "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
                    "NUMEXPR_MAX_THREADS": "256", "OMP_MAX_ACTIVE_LEVELS": "1",
                    "XDG_CACHE_HOME": str(self.run / "cache"), "MPLCONFIGDIR": str(self.run / "matplotlib")}
        self.processes = {}
        self.attempts = {}
        previous = self.root / "status.json"
        saved = json.loads(previous.read_text()) if previous.exists() else {}
        self.done = saved.get("complete_batches", [])
        if not without_plots and saved.get("completion_scope") == no_plots.SCOPE:
            self.done = []
        self.failed = []
        self.generation = uuid.uuid4().hex[:12]
        self.inherited = inherited_producers(self.root, no_plots.PLOT_RULES if without_plots else ())
        self.guard_stop = threading.Event()
        self.last_watch_success = time.time()

    def event(self, state, **details):
        record = {"time": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "state": state, **details}
        with (self.root / "events.jsonl").open("a") as handle:
            handle.write(json.dumps(record) + "\n")
        print(json.dumps(record), flush=True)

    def watch(self):
        while not self.guard_stop.is_set():
            try:
                guard.watch_once(self.root)
                self.last_watch_success = time.time()
            except Exception as error:
                # A query outage is never interpreted as job success/failure.
                self.event("watch-query-error", error=f"{type(error).__name__}: {error}")
            self.guard_stop.wait(20)

    def legacy_busy(self, batch):
        state = recovery_state(self.root, self.inherited, [p["name"] for p in runner.load_pairs(batch)])
        if state == "failed":
            raise RecoveryBlocked(f"Inherited producers exhausted retries in {batch.stem}")
        return state == "running"

    def launch(self, batch):
        label = "compare-" + batch.stem
        selected = pending_pairs(batch, self.config, self.without_plots)
        if not selected:
            self.done.append(batch.stem)
            self.event("batch-cached", batch=batch.stem)
            return False
        report = json.loads((self.run / "pilot_report.json").read_text())
        stat = os.statvfs(self.config["outdir"])
        runner.capacity_gate(report, self.controller.policy, len(runner.load_pairs(self.run / "pairs/all.yaml")),
                             stat.f_bavail * stat.f_frsize, stat.f_favail if stat.f_files else None)
        self.attempts[batch.stem] = self.attempts.get(batch.stem, 0) + 1
        snapshot, cfg = self.controller.snapshot(label, batch)
        cwd = batch_workspace(self.root, WORK, batch.stem, self.generation)
        targets = no_plots.numerical_targets(selected, cfg) if self.without_plots else stage_targets("compare", [], selected, cfg)
        prefix = os.environ.get("CONDA_PREFIX_DIR", str(WORK.parents[1] / ".snakemake/conda"))
        guard_cmd = f"{shlex.quote(sys.executable)} {shlex.quote(str(WORK / 'orchestration/guard.py'))} --root {shlex.quote(str(self.root))}"
        cmd = ["snakemake", "--snakefile", str(WORK / "Snakefile"), "--directory", str(cwd),
               "--executor", "cluster-generic", "--use-conda", "--conda-prefix", prefix,
               "--jobs", str(getattr(self, "jobs_per_batch", 250)), "--local-cores", "1", "--configfile", str(snapshot),
               "--rerun-incomplete", "--keep-going", "--latency-wait", "180",
               "--max-jobs-per-second", "2", "--max-status-checks-per-second", "10",
               "--cluster-generic-submit-cmd", guard_cmd + " submit {threads} {rulename}",
               "--cluster-generic-status-cmd", guard_cmd + " status",
               "--cluster-generic-cancel-cmd", guard_cmd + " cancel",
               "--cluster-generic-cancel-nargs", "100"]
        cmd += self.cache_arguments
        cpus = json.loads((self.run / "control/exists_only/comparison_cpu.json").read_text())
        cpus['compute_gap_qc'] = int((self.run / 'control/exists_only/gap_qc_cpu.txt').read_text())
        cmd += ["--set-threads", *[f"{name}={cpu}" for name, cpu in cpus.items()], "--", *targets]
        log = self.root / "logs" / f"{label}.{self.generation}.attempt{self.attempts[batch.stem]}.log"
        write_json(self.root / "commands" / f"{label}.json", cmd)
        with log.open("w") as handle:
            process = subprocess.Popen(cmd, cwd=cwd, env=self.env, stdout=handle, stderr=subprocess.STDOUT)
        self.processes[batch.stem] = (process, batch, selected, log)
        self.event("batch-started", batch=batch.stem, pairs=len(selected), attempt=self.attempts[batch.stem], log=str(log))
        return True

    def run_batches(self, batches, slots):
        queue = deque(batch for batch in batches if batch.stem not in self.done)
        self.event("rolling-started", slots=slots, global_job_ceiling=guard.policy(self.root)["active_limit"], batches=len(queue))
        watcher = threading.Thread(target=self.watch, daemon=True)
        watcher.start()
        try:
            while queue or self.processes:
                for name, (process, batch, selected, log) in list(self.processes.items()):
                    code = process.poll()
                    if code is None:
                        continue
                    del self.processes[name]
                    if code == 0:
                        self.event("batch-audit-started", batch=name)
                        audit = no_plots.audit_numerical(batch, self.config) if getattr(self, "without_plots", False) else audit_comparisons(batch, Path(self.config["outdir"]), self.config)
                        audit.to_csv(self.run / "status" / f"compare-{name}.tsv", sep="\t", index=False)
                        if audit.status.eq("ready").all() and (getattr(self, "without_plots", False) or audit.figures_status.eq("ready").all()):
                            self.done.append(name)
                            self.event("batch-complete", batch=name, pairs=len(audit))
                            continue
                        code = 1
                    self.event("batch-needs-retry", batch=name, returncode=code, log=str(log))
                    # Individual jobs already have bounded retries. Do not
                    # silently reuse partial files from an exhausted producer.
                    self.failed.append(name)
                    self.event("batch-needs-intervention", batch=name, log=str(log))
                # A failed observer must not keep admitting unmonitored jobs.
                if time.time() - self.last_watch_success < 180 and not (self.root / "submission_unresolved.json").exists():
                    blocked = []
                    while queue and len(self.processes) < slots:
                        batch = queue.popleft()
                        try:
                            busy = self.legacy_busy(batch)
                        except RecoveryBlocked as error:
                            self.failed.append(batch.stem)
                            self.event("batch-needs-intervention", batch=batch.stem, reason=str(error))
                            continue
                        if busy:
                            blocked.append(batch)
                            continue
                        self.launch(batch)
                    # Keep interrupted earlier work at the front. Rotating it
                    # to the tail would postpone recovery until all 452 batches.
                    queue.extendleft(reversed(blocked))
                with closing(guard.connect(self.root)) as db:
                    counts = dict(db.execute("SELECT state,count(*) FROM jobs GROUP BY state"))
                    failures = [dict(x) for x in db.execute("SELECT id,current_id,rule,attempt,reason FROM jobs WHERE state='FAILED'")]
                write_json(self.root / "status.json", {"time": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
                    "running_batches": list(self.processes), "queued_batches": len(queue), "complete_batches": self.done,
                    "failed_batches": self.failed, "jobs": counts, "terminal_failures": failures,
                    "last_watch_success": self.last_watch_success,
                    "generation": getattr(self, "generation", "test"),
                    "completion_scope": getattr(self, "completion_scope", "numerical_and_figures")})
                time.sleep(10)
        finally:
            self.guard_stop.set()
        if self.failed:
            raise RuntimeError(f"Batches still requiring intervention: {self.failed}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--slots", type=int, default=4)
    parser.add_argument("--jobs-per-batch", type=int, default=250)
    parser.add_argument("--batches", nargs="*")
    parser.add_argument("--no-plots", action="store_true", help="Complete numerical IS/TAD tables without generating or auditing figures")
    args = parser.parse_args()
    if not 1 <= args.slots <= 16 or not 1 <= args.jobs_per_batch <= 1600:
        raise ValueError("Use 1-16 independent batches and 1-1600 jobs per batch; the shared guard enforces the global ceiling")
    root = args.root.resolve()
    root.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        lock = stack.enter_context((root / "controller.lock").open("a"))
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        print(json.dumps({"state": "validating-frozen-cohort"}), flush=True)
        runner.validate_cohort(args.run_dir)
        runner.verify_execution(args.run_dir, WORK)
        sys.path.insert(0, str(args.run_dir / "control/exists_only"))
        import policy as cache_policy
        cache_policy.install(None)
        rolling = Rolling(args.run_dir, root, args.no_plots, args.jobs_per_batch)
        science_lock = stack.enter_context((Path(rolling.config["outdir"]) / ".cohort301.lock").open("a"))
        fcntl.flock(science_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        assert json.loads((args.run_dir / "pilot_report.json").read_text())["complete"]
        hashes = json.loads((root / "orchestration_hashes.json").read_text())
        for name, expected in hashes.items():
            if hashlib.sha256((WORK / "orchestration" / name).read_bytes()).hexdigest() != expected:
                raise ValueError(f"Changed orchestration source: {name}")
        if args.no_plots and not no_plots.PLOT_RULES.issubset(set(guard.policy(root).get("disabled_rules", []))):
            raise ValueError("No-plots mode requires the submission policy to disable all plot rules")
        bind_sources(args.run_dir, rolling.config)
        require_sample_receipts(args.run_dir, rolling.controller.samples)
        rolling.event("sample-baselines-reused", samples=len(rolling.controller.samples),
                      input_validation="existing accepted records; no payload inventory rescan")
        rolling.event("controller-recovery-ready", generation=rolling.generation,
                      previously_complete=rolling.done,
                      inherited_jobs=sum(len(v) for v in rolling.inherited.values()),
                      completion_scope=rolling.completion_scope)
        batches = sorted((args.run_dir / "pairs/batches").glob("b*.yaml"))
        if args.batches:
            batches = [p for p in batches if p.stem in args.batches]
        rolling.run_batches(batches, args.slots)
        if not args.batches:
            if args.no_plots:
                # Keep the original final source/material gates. The installed
                # run-local policy makes material checks presence-only.
                from audit_cohort import audit_samples
                bind_sources(args.run_dir, rolling.config)
                require_sample_receipts(args.run_dir, rolling.controller.samples)
                samples = audit_samples(args.run_dir / "manifest.tsv", Path(rolling.config["outdir"]),
                                        "inventory", rolling.config, False)
                samples.to_csv(args.run_dir / "status/samples-final.tsv", sep="\t", index=False)
                if not samples.status.eq("ready").all():
                    raise RuntimeError("Final material presence checks incomplete")
                result = no_plots.audit_numerical(args.run_dir / "pairs/all.yaml", rolling.config)
                result.to_csv(args.run_dir / "status/comparisons-numerical.tsv", sep="\t", index=False)
                no_plots.publish_numerical(args.run_dir, rolling.config, result)
                rolling.event("complete", completion_scope=rolling.completion_scope, figures_required=False)
                return
            import audit_cohort
            sys.argv = ["audit_cohort.py", "--run-dir", str(args.run_dir), "--stage", "final", "--deep"]
            if audit_cohort.main():
                raise RuntimeError("Final cohort audit incomplete")
        rolling.event("complete")


if __name__ == "__main__":
    main()
