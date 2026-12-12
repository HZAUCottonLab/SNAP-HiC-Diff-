#!/usr/bin/env python3
"""Persistent Donau job identities, bounded retries and idle-job supervision.

Only the submission identity is returned to Snakemake. Retry identities remain
in the journal, so a failed attempt cannot unblock downstream computations.
An explicit resource policy changes only CPU/thread arguments in new workers.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing, contextmanager
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sqlite3
import subprocess
import time
import uuid

from resources import resource_cpu, worker_cpu

ACTIVE = ("PENDING", "RUNNING", "TERMINATING")
TERMINAL_FAILURE = {"FAILED", "ENDED", "CANCELLED", "CANCELED"}


def connect(root):
    db = sqlite3.connect(Path(root) / "jobs.sqlite", timeout=120)
    db.row_factory = sqlite3.Row
    return db


@contextmanager
def transaction(root):
    db = connect(root)
    try:
        db.execute("BEGIN IMMEDIATE")
        yield db
        db.commit()
    except BaseException:
        db.rollback()
        raise
    finally:
        db.close()


def initialize(root, policy):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    for name in ("scripts", "logs"):
        (root / name).mkdir(exist_ok=True)
    (root / "policy.json").write_text(json.dumps(policy, indent=2) + "\n")
    with transaction(root) as db:
        db.execute("""CREATE TABLE IF NOT EXISTS jobs (
            id TEXT PRIMARY KEY, current_id TEXT NOT NULL, output_key TEXT NOT NULL,
            rule TEXT NOT NULL, cpu INTEGER NOT NULL, script TEXT NOT NULL,
            props TEXT NOT NULL, cwd TEXT NOT NULL, state TEXT NOT NULL,
            attempt INTEGER NOT NULL, created REAL NOT NULL, last_activity REAL NOT NULL,
            cpu_ticks REAL NOT NULL, progress TEXT NOT NULL, excluded TEXT NOT NULL,
            cancel_requested INTEGER NOT NULL DEFAULT 0, reason TEXT NOT NULL DEFAULT '',
            termination_requested REAL NOT NULL DEFAULT 0)""")
        db.execute("CREATE INDEX IF NOT EXISTS jobs_state ON jobs(state)")
        db.execute("CREATE INDEX IF NOT EXISTS jobs_outputs ON jobs(output_key)")
        db.execute("""CREATE TABLE IF NOT EXISTS events (
            sequence INTEGER PRIMARY KEY AUTOINCREMENT, time REAL NOT NULL,
            job_id TEXT NOT NULL, event TEXT NOT NULL, details TEXT NOT NULL)""")


def event(db, job, name, details):
    db.execute("INSERT INTO events(time,job_id,event,details) VALUES(?,?,?,?)",
               (time.time(), job, name, json.dumps(details, sort_keys=True)))


def policy(root):
    return json.loads((Path(root) / "policy.json").read_text())


def scheduler_rows(arguments):
    result = subprocess.run(["djob", "-J", *arguments], capture_output=True, text=True, timeout=90)
    text = result.stdout.strip()
    rows = []
    if result.returncode or not text:
        raise RuntimeError(f"djob unavailable: {result.stderr}")
    while text:
        packet, end = json.JSONDecoder().raw_decode(text)
        text = text[end:].strip()
        if packet.get("code") != "success":
            raise RuntimeError(f"djob query not authoritative: {packet.get('code')}")
        data = packet["data"]
        rows.extend(data if isinstance(data, list) else data.get("successData", []))
    return rows


def properties(script):
    for line in Path(script).read_text().splitlines():
        if line.startswith("# properties = "):
            return json.loads(line.removeprefix("# properties = "))
    raise ValueError("A Snakemake properties header is required")


def pin_worker(root, cpu, rule, script, settings):
    pinned = Path(root) / "scripts" / (uuid.uuid4().hex + ".sh")
    shutil.copy2(script, pinned)
    props = properties(pinned)
    effective_cpu = resource_cpu(settings, rule, props, cpu)
    if rule in settings.get("cpu_by_rule", {}) or rule in settings.get("cpu_by_rule_scale", {}):
        resized, props = worker_cpu(pinned.read_text(), rule, effective_cpu)
        pinned.write_text(resized)
    return effective_cpu, pinned, props


def progress_marker(props):
    markers = []
    for name in [*props.get("log", []), *props.get("output", [])]:
        try:
            stat = Path(name).stat()
            markers.append((name, stat.st_mtime_ns, stat.st_size))
        except FileNotFoundError:
            pass
    return json.dumps(markers)


def launch(root, rule, cpu, script, cwd, excluded):
    check_submission_latch(root)
    settings = policy(root)
    if rule in settings.get("disabled_rules", []):
        raise ValueError(f"Rule disabled by user-selected completion scope: {rule}")
    excluded = sorted(set(settings.get("excluded_nodes", [])).union(excluded))
    cmd = ["dsub", "--cwd", cwd, "-n", rule, "-q", "arm", "-aa", "-R", f"cpu={cpu}",
           "-T", str(settings.get("wall_timeout_seconds", 21600)),
           "-o", str(Path(root) / "logs" / f"{rule}_%J.out"),
           "-e", str(Path(root) / "logs" / f"{rule}_%J.err")]
    if excluded:
        cmd += ["-nl", " ".join("!" + node for node in excluded)]
    cmd += ["bash", script]
    # Persist before contacting the scheduler. If the response or the process
    # is lost, admission remains blocked until this intent is reconciled.
    latch = Path(root) / "submission_unresolved.json"
    latch.write_text(json.dumps({"time": time.time(), "cmd": cmd}) + "\n")
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    match = re.search(r"Submit job <(\d+)> successfully", result.stdout)
    if result.returncode or not match:
        raise RuntimeError(f"Ambiguous submission; admission blocked: {result.stdout} {result.stderr}")
    return match.group(1), cmd


def check_submission_latch(root):
    # Another submitter can acquire SQLite's writer lock just after the previous
    # identity commits and before its acknowledgement file is removed. Give
    # that acknowledgement a short grace period; never remove an unknown intent
    # here or submit another job while it remains unresolved.
    for _ in range(60):
        if not (Path(root) / "submission_unresolved.json").exists():
            return
        time.sleep(0.02)
    raise RuntimeError("Unreconciled submission intent; do not resubmit until scheduler identity is resolved")


def acknowledge_submission(root):
    # Called only after the durable job identity transaction commits.
    (Path(root) / "submission_unresolved.json").unlink()


def submit(root, cpu, rule, script):
    if not 1 <= cpu <= 128 or not re.fullmatch(r"[A-Za-z_][A-Za-z_0-9]*", rule):
        raise ValueError("Invalid rule or CPU allocation")
    if rule in policy(root).get("disabled_rules", []):
        raise ValueError(f"Rule disabled by user-selected completion scope: {rule}")
    props = properties(script)
    outputs = props.get("output", [])
    if not outputs:
        raise ValueError("Declared outputs are required for exclusive producer ownership")
    key = hashlib.sha256(json.dumps(sorted(map(str, outputs))).encode()).hexdigest()
    cwd = os.getcwd()
    prepared = None
    preparation_seconds = 0
    initial_marker = None
    encoded_props = None
    while True:
        settings = policy(root)
        prepare = False
        requested_lock = time.monotonic()
        with transaction(root) as db:
            lock_wait_seconds = time.monotonic() - requested_lock
            check_submission_latch(root)
            existing = db.execute("SELECT * FROM jobs WHERE output_key=? AND state IN ('PENDING','RUNNING','TERMINATING')", (key,)).fetchone()
            if existing:
                old = json.loads(existing["props"])
                if (existing["rule"] != rule or old.get("input") != props.get("input")
                        or old.get("params") != props.get("params")):
                    raise ValueError("Conflicting producers requested the same outputs")
                event(db, existing["id"], "attached-existing-producer", {"cwd": cwd})
                return existing["id"]
            active = db.execute("SELECT count(*) FROM jobs WHERE state IN ('PENDING','RUNNING','TERMINATING')").fetchone()[0]
            if active < settings.get("active_limit", 1000):
                desired_cpu = resource_cpu(settings, rule, props, cpu)
                if prepared is None or prepared[0] != desired_cpu:
                    prepare = True
                else:
                    effective_cpu, pinned, pinned_props = prepared
                    excluded = settings.get("excluded_nodes", [])
                    submitted_at = time.monotonic()
                    job, cmd = launch(root, rule, effective_cpu, str(pinned), cwd, excluded)
                    scheduler_seconds = time.monotonic() - submitted_at
                    now = time.time()
                    db.execute("""INSERT INTO jobs(id,current_id,output_key,rule,cpu,script,props,cwd,
                        state,attempt,created,last_activity,cpu_ticks,progress,excluded)
                        VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
                        (job, job, key, rule, effective_cpu, str(pinned), encoded_props, cwd,
                         "PENDING", 1, now, now, 0, initial_marker, json.dumps(excluded)))
                    event(db, job, "submitted", {"attempt":1, "actual_id":job, "cmd":cmd,
                        "scheduler_submit_seconds":scheduler_seconds,
                        "preparation_seconds":preparation_seconds,
                        "journal_wait_seconds":lock_wait_seconds,
                        "active_jobs_before_submit":active})
                    db.commit()
                    acknowledge_submission(root)
                    return job
        if prepare:
            # File copies, resource rewriting and output stats may be slow on
            # the shared filesystem. A slot/output owner is rechecked under
            # the writer lock before the native submission is allowed.
            preparing = time.monotonic()
            prepared = pin_worker(root, cpu, rule, script, settings)
            initial_marker = progress_marker(prepared[2])
            encoded_props = json.dumps(prepared[2])
            preparation_seconds = time.monotonic() - preparing
            continue
        time.sleep(2)


def cpu_seconds(detail):
    return sum(u.get("userCpuTime", 0) + u.get("systemCpuTime", 0)
               for group in detail.get("resGroups", []) for u in group.get("nodeResUsages", []))


def started_seconds(detail, now):
    value = detail.get("startTime", "-")
    return now if value == "-" else datetime.fromisoformat(value.replace("Z", "+00:00")).timestamp()


def idle_decision(record, detail, marker, now, settings):
    """Require both no CPU progress and no file progress, never queue age."""
    ticks = cpu_seconds(detail)
    changed = ticks > record["cpu_ticks"] or marker != record["progress"]
    last_activity = now if changed or record["state"] == "PENDING" else record["last_activity"]
    stalled = (detail["state"] == "RUNNING"
               and now - started_seconds(detail, now) >= settings.get("minimum_run_seconds", 1200)
               and now - last_activity >= settings.get("idle_seconds", 900))
    return stalled, last_activity, ticks


def terminate(job, force=False):
    if not re.fullmatch(r"\d+", job):
        raise ValueError("Termination requires an explicit numeric job identity")
    subprocess.run(["dkill", *(["--force", "-y"] if force else []), job], capture_output=True, text=True, check=True, timeout=60)


def update(root, record, detail):
    now = time.time()
    settings = policy(root)
    marker = progress_marker(json.loads(record["props"]))
    with transaction(root) as db:
        current = db.execute("SELECT * FROM jobs WHERE id=?", (record["id"],)).fetchone()
        if not current or current["current_id"] != detail["jobId"] or current["state"] not in ACTIVE:
            return
        record = dict(current)
        state = detail["state"]
        if state == "SUCCEEDED" and not record["cancel_requested"]:
            db.execute("UPDATE jobs SET state='SUCCEEDED' WHERE id=?", (record["id"],))
            event(db, record["id"], "succeeded", {"actual_id": detail["jobId"], "attempt": record["attempt"]})
        elif state in TERMINAL_FAILURE or (state == "SUCCEEDED" and record["cancel_requested"]):
            reason = detail.get("exitMessage") or state
            event(db, record["id"], "attempt-ended", {"actual_id": detail["jobId"], "state": state, "reason": reason})
            if record["cancel_requested"] or record["attempt"] >= settings.get("max_attempts", 3):
                db.execute("UPDATE jobs SET state='FAILED',reason=? WHERE id=?", (reason, record["id"]))
                return
            excluded = set(json.loads(record["excluded"]))
            nodes = detail.get("taskExecNodes") or detail.get("execNodes") or ""
            excluded.update(n for n in re.split(r"[,\s]+", nodes) if re.fullmatch(r"agent-ARM-\d+", n))
            # The preceding attempt is terminal before another producer starts.
            cpu, script, props = pin_worker(root, record["cpu"], record["rule"], record["script"], settings)
            new, cmd = launch(root, record["rule"], cpu, str(script), record["cwd"], excluded)
            db.execute("""UPDATE jobs SET current_id=?,state='PENDING',attempt=attempt+1,
                last_activity=?,cpu_ticks=0,progress=?,excluded=?,reason=?,cpu=?,script=?,props=? WHERE id=?""",
                (new, now, marker, json.dumps(sorted(excluded)), reason, cpu, str(script), json.dumps(props), record["id"]))
            event(db, record["id"], "retried", {"actual_id": new, "previous_id": detail["jobId"], "cmd": cmd})
            db.commit()
            acknowledge_submission(root)
        elif record["state"] == "TERMINATING":
            if now - record["termination_requested"] > 120:
                terminate(detail["jobId"], force=True)
                db.execute("UPDATE jobs SET termination_requested=? WHERE id=?", (now, record["id"]))
                event(db, record["id"], "termination-escalated", {"actual_id": detail["jobId"]})
        elif record["state"] != "TERMINATING":
            stalled, activity, ticks = idle_decision(record, detail, marker, now, settings)
            db.execute("UPDATE jobs SET state=?,last_activity=?,cpu_ticks=?,progress=? WHERE id=?",
                       ("RUNNING" if state == "RUNNING" else "PENDING", activity, ticks, marker, record["id"]))
            if stalled:
                terminate(detail["jobId"])
                db.execute("UPDATE jobs SET state='TERMINATING',termination_requested=?,reason='no CPU or log/output progress' WHERE id=?", (now, record["id"]))
                event(db, record["id"], "idle-termination-requested", {"actual_id": detail["jobId"], "idle_since": activity})


def _normal_update(db, record, detail, marker, now, settings):
    """Apply observed progress/normal completion; leave native actions to update."""
    current = db.execute("SELECT * FROM jobs WHERE id=?", (record["id"],)).fetchone()
    if not current or current['current_id'] != detail['jobId'] or current['state'] not in ACTIVE:
        return True
    current = dict(current)
    state = detail['state']
    if state == 'SUCCEEDED' and not current['cancel_requested']:
        db.execute("UPDATE jobs SET state='SUCCEEDED' WHERE id=?", (current['id'],))
        event(db, current['id'], 'succeeded', {'actual_id':detail['jobId'], 'attempt':current['attempt']})
        return True
    if state in TERMINAL_FAILURE or state == 'SUCCEEDED' or current['state'] == 'TERMINATING':
        return False
    stalled, activity, ticks = idle_decision(current, detail, marker, now, settings)
    if stalled:
        return False
    db.execute('UPDATE jobs SET state=?,last_activity=?,cpu_ticks=?,progress=? WHERE id=?',
               ('RUNNING' if state=='RUNNING' else 'PENDING', activity, ticks, marker, current['id']))
    return True


def watch_once(root):
    started = time.monotonic()
    with closing(connect(root)) as db:
        records = [dict(row) for row in db.execute("SELECT * FROM jobs WHERE state IN ('PENDING','RUNNING','TERMINATING')")]
    ids = [row["current_id"] for row in records]
    if not ids:
        return
    with ThreadPoolExecutor(max_workers=2) as pool:
        groups = pool.map(lambda chunk: scheduler_rows(["-l", *chunk]), [ids[i:i+100] for i in range(0, len(ids), 100)])
        details = {row["jobId"]: row for group in groups for row in group}
    queried = time.monotonic()
    with ThreadPoolExecutor(max_workers=8) as pool:
        markers = list(pool.map(lambda row: progress_marker(json.loads(row['props'])), records))
    marked = time.monotonic()
    actions = []
    settings = policy(root)
    # One durable commit for ordinary progress updates avoids thousands of
    # NFS journal/lock operations per scan. Network queries and file stats are
    # outside this short write transaction. Action paths recheck identity again.
    with transaction(root) as db:
        for record, marker in zip(records, markers):
            detail = details.get(record['current_id'])
            if detail is None:
                event(db, record["id"], "unresolved-status-retained", {"actual_id": record["current_id"]})
            elif not _normal_update(db, record, detail, marker, time.time(), settings):
                actions.append((record, detail))
    applied = time.monotonic()
    for record, detail in actions:
        update(root, record, detail)
    metrics = dict(time=time.time(), jobs=len(records), action_updates=len(actions),
                   query_seconds=queried-started, marker_seconds=marked-queried,
                   batch_update_seconds=applied-marked,
                   total_seconds=time.monotonic()-started)
    temporary = Path(root)/('.watch-metrics-'+uuid.uuid4().hex+'.tmp')
    temporary.write_text(json.dumps(metrics)+'\n')
    temporary.replace(Path(root)/'watch_metrics.json')


def status(root, job):
    with closing(connect(root)) as db:
        row = db.execute("SELECT state FROM jobs WHERE id=?", (job,)).fetchone()
    if row is None:
        raise ValueError(f"Unknown supervised job {job}")
    return {"SUCCEEDED": "success", "FAILED": "failed"}.get(row[0], "running")


def cancel(root, job):
    with transaction(root) as db:
        row = db.execute("SELECT * FROM jobs WHERE id=?", (job,)).fetchone()
        if row and row["state"] in ACTIVE:
            db.execute("UPDATE jobs SET cancel_requested=1,state='TERMINATING',termination_requested=? WHERE id=?", (time.time(), job))
            terminate(row["current_id"])
            event(db, job, "cancelled-by-owner", {"actual_id": row["current_id"]})


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    sub = parser.add_subparsers(dest="action", required=True)
    p = sub.add_parser("submit")
    p.add_argument("cpu", type=int); p.add_argument("rule"); p.add_argument("script")
    p = sub.add_parser("status"); p.add_argument("job")
    p = sub.add_parser("cancel"); p.add_argument("jobs", nargs="+")
    sub.add_parser("watch-once")
    args = parser.parse_args()
    if args.action == "submit":
        print(submit(args.root, args.cpu, args.rule, args.script))
    elif args.action == "status":
        print(status(args.root, args.job))
    elif args.action == "cancel":
        for job in args.jobs: cancel(args.root, job)
    else:
        watch_once(args.root)


if __name__ == "__main__":
    main()
