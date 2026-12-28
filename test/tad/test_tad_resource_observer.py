"""All execution is PENDING compute validation; never run this on login nodes."""
import io
import json
import os
from pathlib import Path
import select
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from unittest.mock import Mock, patch

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
sys.path.insert(0, str(SCRIPTS))
import observe_tad_resources as observer
import report_tad_resources as reporter


def proc_stat(pid, ppid=0, start=10, own=(3, 2), children=(900, 800), comm="a name ) (task)"):
    fields = ["0"] * 50
    fields[0], fields[1] = "S", str(ppid)
    fields[11], fields[12] = map(str, own)
    fields[13], fields[14] = map(str, children)
    fields[19], fields[21] = str(start), "4"
    return str(pid) + " (" + comm + ") " + " ".join(fields)


def fake_process(root, pid, ppid=0, start=10, own=(3, 2), child_pids=(), argv=None):
    directory = root / str(pid)
    directory.mkdir(exist_ok=True)
    (directory / "stat").write_text(proc_stat(pid, ppid, start, own))
    (directory / "cmdline").write_text("\0".join(argv or ["python", "unclassified.py"]) + "\0")
    (directory / "io").write_text("\n".join(key + ": 12" for key in observer.IO_KEYS))
    (directory / "status").write_text("Cpus_allowed_list:\t0-19\n")
    (directory / "cgroup").write_text("0::/jobs/123\n")
    (directory / "smaps_rollup").write_text("Pss: 8 kB\n")
    task = directory / "task" / str(pid)
    task.mkdir(parents=True, exist_ok=True)
    (task / "children").write_text(" ".join(map(str, child_pids)))


def scheduler_fixture(requested=20, allocated=20, host="arm-node", state="SUCCEEDED"):
    return {"jobId": "123", "jobName": "paired", "state": state, "queue": "arm",
        "createTime": "1970-01-01T00:01:20+00:00", "startTime": "1970-01-01T00:01:30+00:00",
        "endTime": "1970-01-01T00:02:10+00:00", "taskExecNodes": [host],
        "resGroups": [{"replica": 1, "resReq": {"cpu": requested}, "resAlloc": {"cpu": allocated},
                       "nodeResUsages": [{"execNode": host}]}],
        "totalResUsage": {"userCpuTimeTotal": 8, "systemCpuTimeTotal": 2, "coreHours": 999}}


def site_scheduler_fixture(state="SUCCEEDED"):
    """Actual parent-observed SCAU node-field representation, synthetic job data."""
    job = scheduler_fixture(host="agent-ARM-05", state=state)
    job.update(taskExecNodes="agent-ARM-05", taskExecNodesCount=1)
    return job


def process_fixture(pid, ticks, arm=None, repeat=None, role="controller", stage=None, start=10):
    return {"pid": pid, "start_ticks": start, "identity": f"{pid}:{start}", "ppid": 1,
        "utime_ticks": ticks, "stime_ticks": 0, "state": "S", "rss_bytes": 400,
        "pss_bytes": 200, "io": {key: 20 for key in observer.IO_KEYS}, "errors": {},
        "classification": {"arm": arm, "repeat": repeat, "role": role, "stage": stage}}


def make_evidence(root):
    def write(name, payload):
        path = root / name
        path.write_text(json.dumps(payload))
        return path
    experiment = write("experiment.json", {"frozen": "synthetic"})
    sha = observer.digest(experiment)
    identity = {"launcher": "unchanged"}
    base = {"performance_status": "VALID", "paired_valid": True,
        "comparison": {"status": "EXACT_PASS", "instrumentation_complete": True,
                       "experiment_sha256": sha, "execution_identity": identity},
        "paired_comparisons": [{"repeat": index, "status": "EXACT_PASS",
            "persistent_coverage_complete": True, "execution_identity": identity,
            "experiment_sha256": sha} for index in (1, 2, 3)], "failures": []}
    timings = []
    for index, (arm, repeat) in enumerate(reporter.ORDER):
        timings.append({"arm": arm, "repeat": repeat, "node": "arm-node", "start": 100 + index * 4,
            "end": 102 + index * 4, "wall_seconds": 2, "gnu_time_wall_seconds": 2,
            "cpu_seconds": 1, "filesystem_inputs": 5, "filesystem_outputs": 7, "peak_rss_kb": 50})
    timing_paths = [str(write(f"{row['arm']}{row['repeat']}.json", row)) for row in timings]
    base["runs"] = timings
    preflight_records = []
    for repeat in (1, 2, 3):
        run_root = root / "paired" / f"N{repeat}"
        receipt_dir = run_root / "resume-checks"
        receipt_dir.mkdir(parents=True)
        nonce = f"synthetic-{repeat}"
        receipt = receipt_dir / (nonce + ".json")
        receipt.write_text(json.dumps({"run_root": str(run_root), "manifest": str(root / f"paired-N{repeat}.json"),
                                      "nonce": nonce, "preflight_seconds": .25}))
        preflight_records.append({"arm": "N", "repeat": repeat, "receipt": str(receipt)})
    raw = write("scheduler.json", scheduler_fixture())
    scheduler_index = write("scheduler-index.json", {"outer_job_id": "123", "outer_job": str(raw)})
    observation_path = root / "observations.jsonl"
    header = {"type": "header", "experiment_sha256": sha, "observer_source_sha256": "source",
        "host": "arm-node", "boot_id": "boot", "root_pid": 1, "root_start_ticks": 10,
        "observer_pid": 999, "scheduler": {"job_id": "123", "requested_cpus": 20, "allocated_cpus": 20},
        "clock_ticks_per_second": 100, "interval_seconds": .5}
    rows, final = [header], {}
    for index in range(81):
        epoch = 90 + index * .5
        processes = [process_fixture(1, index)]
        for number, timing in enumerate(timings):
            if timing["start"] <= epoch <= timing["end"]:
                offset = int((epoch - timing["start"]) * 100)
                processes += [process_fixture(10 + 2 * number + extra, offset,
                    timing["arm"], timing["repeat"], "worker", "gps-mmcp") for extra in (0, 1)]
        for process in processes:
            final[process["identity"]] = process
        rows.append({"type": "frame", "epoch": epoch, "monotonic": epoch - 80,
                     "complete": True, "processes": processes, "losses": []})
    rows += [{"type": "last_seen", "process": row, "terminal_counters_exact": False} for row in final.values()]
    rows.append({"type": "finish", "stop": "tree_finished", "observer_overhead": {"cpu_seconds": .01, "wall_seconds": 40}})
    observation_path.write_text("".join(json.dumps(row) + "\n" for row in rows))
    return {"experiment": experiment, "base_report": write("base.json", base),
        "observations_index": write("observation-index.json", {"files": [str(observation_path)]}),
        "scheduler_index": scheduler_index, "timings_index": write("timing-index.json",
            {"files": timing_paths, "preflight_records": preflight_records})}


class TestProcOwnership(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)

    def tearDown(self):
        self.temporary.cleanup()

    def test_stat_comm_and_own_cpu_do_not_include_child_accounting(self):
        parsed = observer.parse_stat(proc_stat(123))
        self.assertEqual(parsed["comm"], "a name ) (task)")
        self.assertEqual(parsed["start_ticks"], 10)
        self.assertEqual(parsed["utime_ticks"] + parsed["stime_ticks"], 5)
        self.assertNotIn("cutime_ticks", parsed)

    def test_process_tree_excludes_unrelated_process_and_observer(self):
        fake_process(self.root, 1, child_pids=(2, 3))
        fake_process(self.root, 2, ppid=1)
        fake_process(self.root, 3, ppid=1)
        fake_process(self.root, 999, ppid=700)
        frame = observer.capture_tree(1, 10, {}, proc=self.root, observer_pid=3)
        self.assertEqual({p["pid"] for p in frame["processes"]}, {1, 2})
        self.assertEqual(sum(p["utime_ticks"] + p["stime_ticks"] for p in frame["processes"]), 10)

    def test_pid_reuse_and_exited_worker_keep_last_owned_counters(self):
        fake_process(self.root, 1, child_pids=(2,))
        fake_process(self.root, 2, ppid=1, own=(40, 7))
        seen = {}
        observer.capture_tree(1, 10, seen, proc=self.root, observer_pid=999)
        fake_process(self.root, 1, child_pids=())
        fake_process(self.root, 2, ppid=700, start=11, own=(1000, 1000))
        second = observer.capture_tree(1, 10, seen, proc=self.root, observer_pid=999)
        self.assertEqual(seen["2:10"]["utime_ticks"], 40)
        self.assertEqual(seen["2:10"]["lost"], "pid_reused")
        self.assertNotIn("2:11", seen)
        self.assertEqual(second["losses"][0]["reason"], "pid_reused")

    def test_parent_recycled_during_children_read_discards_discovery(self):
        fake_process(self.root, 1, child_pids=(2,))
        fake_process(self.root, 2, ppid=1)
        original = observer.optional_text
        def recycle_on_children_read(path, limit=65536):
            result = original(path, limit)
            if Path(path) == self.root / "1" / "task" / "1" / "children":
                fake_process(self.root, 1, start=11, child_pids=(2,))
            return result
        with patch.object(observer, "optional_text", side_effect=recycle_on_children_read):
            frame = observer.capture_tree(1, 10, {}, proc=self.root, observer_pid=999)
        self.assertEqual({p["pid"] for p in frame["processes"]}, {1})
        self.assertFalse(frame["complete"])
        self.assertIn("parent_identity_changed", frame["processes"][0]["errors"]["children"])

    def test_parent_recycled_after_discovery_refuses_new_child_admission(self):
        fake_process(self.root, 1, child_pids=(2,))
        fake_process(self.root, 2, ppid=1)
        original = observer.children
        def recycle_after_discovery(pid, proc, expected_start_ticks=None):
            result = original(pid, proc, expected_start_ticks)
            if pid == 1:
                fake_process(self.root, 1, start=11, child_pids=(2,))
            return result
        with patch.object(observer, "children", side_effect=recycle_after_discovery):
            frame = observer.capture_tree(1, 10, {}, proc=self.root, observer_pid=999)
        self.assertEqual({p["pid"] for p in frame["processes"]}, {1})
        self.assertFalse(frame["complete"])
        self.assertEqual(frame["losses"][0]["reason"], "parent_identity_changed")

    def test_gone_and_permission_and_missing_pss_are_unknown(self):
        missing, reason = observer.read_process(123, proc=self.root)
        self.assertIsNone(missing)
        self.assertEqual(reason, "FileNotFoundError")
        fake_process(self.root, 1)
        (self.root / "1" / "smaps_rollup").unlink()
        (self.root / "1" / "io").unlink()
        process, reason = observer.read_process(1, proc=self.root, include_pss=True)
        self.assertIsNone(reason)
        self.assertIsNone(process["pss_bytes"])
        self.assertIsNone(process["io"])
        with patch.object(observer, "optional_text", return_value=(None, "PermissionError")):
            process, reason = observer.read_process(1, proc=self.root)
        self.assertIsNone(process)
        self.assertEqual(reason, "PermissionError")

    def test_cpu_progress_and_classification_are_not_runnable_counts(self):
        parent = {"arm": "N", "repeat": 2, "stage": "hsvm", "role": "stage-controller"}
        worker = observer.classify(["python", "run_3dnetmod_staged.py", "--worker-spec", "/x/worker.json"], parent)
        self.assertEqual((worker["arm"], worker["repeat"], worker["stage"], worker["role"]), ("N", 2, "hsvm", "worker"))
        driver = observer.classify(["python", "/ref/3DNetMod_HSVM.py", "settings.txt"], {"repeat": 3})
        self.assertEqual(driver["role"], "driver")
        self.assertEqual(observer.classify(["python", "/ref/3DNetMod_HSVM.py"], driver)["role"], "worker")
        fake_process(self.root, 1)
        seen = {}
        observer.capture_tree(1, 10, seen, proc=self.root)
        second = observer.capture_tree(1, 10, seen, proc=self.root)
        self.assertFalse(second["processes"][0]["cpu_progress"])

    def test_safe_outputs_refuse_overwrite_foreign_and_symlink_escape(self):
        target = self.root / "new" / "sample.jsonl"
        with observer.open_new_output(target, [self.root]) as handle:
            handle.write("evidence\n")
        with self.assertRaises(FileExistsError):
            observer.open_new_output(target, [self.root])
        outside = self.root.parent / "not-reviewed-output.jsonl"
        with self.assertRaises(ValueError):
            observer.safe_new_output(outside, [self.root])
        (self.root / "escape").symlink_to(self.root.parent, target_is_directory=True)
        with self.assertRaises(ValueError):
            observer.safe_new_output(self.root / "escape" / "new.jsonl", [self.root])
        with patch.object(observer.os, "getuid", return_value=os.getuid() + 1):
            with self.assertRaises(ValueError):
                observer.safe_new_output(self.root / "foreign.jsonl", [self.root])

    def test_run_forwards_exact_reviewed_argv_without_env_override(self):
        command = ["/reviewed/python", "paired.py", "--seed", "untouched $(literal)", "--threads", "20"]
        class Child:
            pid = 50
            def wait(self):
                return 0
        child = Child()
        with patch.object(observer.platform, "node", return_value="agent-ARM-05"), \
             patch.object(observer, "read_json", return_value=site_scheduler_fixture(state="RUNNING")), \
             patch.object(observer, "open_new_output", return_value=io.StringIO()), \
             patch.object(observer, "digest", return_value="digest"), \
             patch.object(observer, "read_process", return_value=({"start_ticks": 10, "argv": command}, None)), \
             patch.object(observer, "observe") as observe, \
             patch.object(observer.subprocess, "Popen", return_value=child) as popen:
            result = observer.main(["run", "--experiment", "/input/experiment.json", "--scheduler-job-id", "123",
                "--allocation-json", "/input/allocation.json", "--output", "/output/new.jsonl",
                "--cwd", "/reviewed/cwd", "--", *command])
        self.assertEqual(result, 0)
        popen.assert_called_once_with(command, cwd=Path("/reviewed/cwd"))
        self.assertEqual(observe.call_args.args[1:3], (50, 10))

    def test_run_observation_failures_reap_owned_child_and_preserve_original_error(self):
        command = ["/reviewed/python", "paired.py", "space value", "$(literal);*"]
        for phase in ("root_read", "header", "capture", "frame", "finish", "root_finish", "interrupt", "cleanup_error"):
            with self.subTest(phase=phase):
                error = KeyboardInterrupt("sampling interrupted") if phase == "interrupt" else RuntimeError(phase)
                child = Mock(pid=50)
                child.wait.return_value = 7
                child.poll.return_value = None
                if phase == "cleanup_error":
                    child.wait.side_effect = OSError("wait cleanup failed")
                root = {"start_ticks": 10, "argv": command}
                read_effect = error if phase == "root_read" else None
                capture_effect = error if phase in {"capture", "interrupt", "cleanup_error"} else None
                original_emit = observer.emit
                def emit(handle, row):
                    if row["type"] == phase or (phase == "root_finish" and row["type"] == "finish"):
                        raise error
                    original_emit(handle, row)
                with patch.object(observer.platform, "node", return_value="agent-ARM-05"), \
                     patch.object(observer, "read_json", return_value=site_scheduler_fixture(state="RUNNING")), \
                     patch.object(observer, "open_new_output", return_value=io.StringIO()), \
                     patch.object(observer, "digest", return_value="digest"), \
                     patch.object(observer, "optional_text", return_value=("boot", None)), \
                     patch.object(observer, "read_process", return_value=(None if phase == "root_finish" else root, None),
                                  side_effect=read_effect), \
                     patch.object(observer, "capture_tree", return_value={"type": "frame", "processes": []},
                                  side_effect=capture_effect), \
                     patch.object(observer, "emit", side_effect=emit) as emitted, \
                     patch.dict(observer.os.environ, {"TAD_OBSERVER_TEST_MARK": "inherited"}), \
                     patch.object(observer.subprocess, "Popen", return_value=child) as popen:
                    with self.assertRaises(type(error)) as caught:
                        observer.main(["run", "--experiment", "/input/experiment.json", "--scheduler-job-id", "123",
                            "--allocation-json", "/input/allocation.json", "--output", "/output/new.jsonl",
                            "--cwd", "/reviewed/cwd", "--", *command])
                    self.assertEqual(observer.os.environ["TAD_OBSERVER_TEST_MARK"], "inherited")
                self.assertIs(caught.exception, error)
                child.wait.assert_called_once_with()
                popen.assert_called_once_with(command, cwd=Path("/reviewed/cwd"))
                child.send_signal.assert_not_called()
                finishes = [call.args[1] for call in emitted.call_args_list if call.args[1]["type"] == "finish"]
                if phase in {"capture", "frame", "interrupt", "cleanup_error"}:
                    self.assertEqual([row["stop"] for row in finishes], ["observer_error"])
                elif phase == "root_finish":
                    self.assertEqual([row["stop"] for row in finishes], ["root_identity_unavailable"])
                elif phase == "finish":
                    self.assertEqual(len(finishes), 1)  # Its write failed; the exception is never suppressed.
                else:
                    self.assertEqual(finishes, [])

    def test_run_normal_exit_and_watch_never_owns_external_process(self):
        command = ["/reviewed/python", "paired.py", "untouched $(literal)"]
        for mode, fail in (("run", False), ("watch", False), ("watch", True)):
            with self.subTest(mode=mode, fail=fail):
                child = Mock(pid=50)
                child.wait.return_value = 7
                output = io.StringIO()
                error = RuntimeError("external sampling failed")
                with patch.object(observer.platform, "node", return_value="agent-ARM-05"), \
                     patch.object(observer, "read_json", return_value=site_scheduler_fixture(state="RUNNING")), \
                     patch.object(observer, "open_new_output", return_value=output), \
                     patch.object(observer, "digest", return_value="digest"), \
                     patch.object(observer, "optional_text", return_value=("boot", None)), \
                     patch.object(observer, "read_process", return_value=({"start_ticks": 10, "argv": command}, None)) as read, \
                     patch.object(observer, "capture_tree", return_value={"type": "frame", "processes": []},
                                  side_effect=error if fail else None), \
                     patch.object(observer, "observe", wraps=observer.observe) as observe, \
                     patch.object(observer.subprocess, "Popen", return_value=child) as popen:
                    extra = ["--cwd", "/reviewed/cwd", "--", *command] if mode == "run" else ["--root-pid", "60", "--root-start-ticks", "10"]
                    argv = [mode, "--experiment", "/input/experiment.json", "--scheduler-job-id", "123",
                        "--allocation-json", "/input/allocation.json", "--output", "/output/new.jsonl", *extra]
                    if fail:
                        with self.assertRaises(RuntimeError) as caught:
                            observer.main(argv)
                        self.assertIs(caught.exception, error)
                    else:
                        rc = observer.main(argv)
                        self.assertEqual(rc, 7 if mode == "run" else 0)
                read.assert_called_once_with(50 if mode == "run" else 60)
                self.assertIs(observe.call_args.kwargs["child"], child if mode == "run" else None)
                if mode == "run":
                    popen.assert_called_once_with(command, cwd=Path("/reviewed/cwd"))
                    child.wait.assert_called_once_with()
                else:
                    popen.assert_not_called()
                    child.wait.assert_not_called()
                    child.poll.assert_not_called()

    def test_short_synthetic_tree_integration_compute_only(self):
        child_code = "import time; end=time.monotonic()+.22\nwhile time.monotonic()<end: pass\ntime.sleep(.10)"
        root_code = "import subprocess,sys,time; p=subprocess.Popen([sys.executable,'-c',sys.argv[1]]); time.sleep(.10); p.wait()"
        child = subprocess.Popen([sys.executable, "-c", root_code, child_code])
        try:
            root, error = observer.read_process(child.pid)
            self.assertIsNone(error)
            output = io.StringIO()
            stop = observer.observe(output, child.pid, root["start_ticks"], interval_seconds=.02,
                                    include_pss=True, max_seconds=3, child=child)
            child.wait(timeout=3)
            rows = [json.loads(line) for line in output.getvalue().splitlines()]
            final = [row["process"] for row in rows if row["type"] == "last_seen"]
            self.assertEqual(stop, "tree_finished")
            self.assertGreaterEqual(len(final), 2)
            self.assertTrue(any(p["pid"] != child.pid and p["utime_ticks"] > 0 for p in final))
            self.assertTrue(all(p["pid"] != os.getpid() for p in final))
            self.assertGreater(rows[-1]["observer_overhead"]["wall_seconds"], 0)
            self.assertFalse(any(row.get("terminal_counters_exact") for row in rows))
        finally:
            child.wait(timeout=3)

    def test_waited_child_io_is_raw_and_launcher_own_thread_io_is_separate_compute_only(self):
        payload = 128 * 1024
        child_code = ("import os,sys; f=open(sys.argv[1],'wb'); "
                      "f.write(b'x'*131072); f.flush(); os.fsync(f.fileno()); f.close(); "
                      "print('written',flush=True); "
                      "assert sys.stdin.readline().strip()=='release'")
        root_code = """import signal,subprocess,sys
def stop(signum, frame):
    raise SystemExit(128 + signum)
signal.signal(signal.SIGTERM, stop)
p = None
try:
    p = subprocess.Popen([sys.executable,'-c',sys.argv[1],sys.argv[2]],
                         stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
    assert p.stdout.readline().strip() == 'written'
    print(p.pid, flush=True)
    assert sys.stdin.readline().strip() == 'wait'
    p.stdin.write('release\\n'); p.stdin.flush(); p.wait(timeout=3)
    print('waited', flush=True)
    assert sys.stdin.readline().strip() == 'exit'
finally:
    if p is not None:
        try:
            if p.poll() is None:
                p.terminate()
            try:
                p.wait(timeout=3)
            except subprocess.TimeoutExpired:
                p.kill(); p.wait(timeout=3)
        finally:
            for stream in (p.stdin, p.stdout):
                try:
                    stream.close()
                except OSError:
                    pass
"""
        started = observer.overhead()
        child = subprocess.Popen([sys.executable, "-c", root_code, child_code,
                                  str(self.root / "child-written.bin")],
                                 stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True,
                                 start_new_session=True)
        def handshake():
            self.assertTrue(select.select([child.stdout], [], [], 3)[0], "fixture handshake timed out")
            line = child.stdout.readline().strip()
            self.assertTrue(line, "fixture exited before handshake")
            return line
        try:
            worker_pid = int(handshake())
            root, error = observer.read_process(child.pid)
            self.assertIsNone(error)
            worker, error = observer.read_process(worker_pid)
            self.assertIsNone(error)
            self.assertEqual(worker["ppid"], child.pid)
            self.assertGreaterEqual(worker["io"]["wchar"], payload)
            child.stdin.write("wait\n"); child.stdin.flush()
            self.assertEqual(handshake(), "waited")
            parent, error = observer.read_process(child.pid)
            self.assertIsNone(error)
            self.assertEqual(parent["start_ticks"], root["start_ticks"])
            self.assertGreaterEqual(parent["io"]["wchar"], payload)
            # A live sample proves raw waited-child IO; it is not a terminal sample.
            child.stdin.write("exit\n"); child.stdin.flush()
            deadline = time.monotonic() + 3
            while os.waitid(os.P_PID, child.pid, os.WEXITED | os.WNOWAIT | os.WNOHANG) is None:
                self.assertLess(time.monotonic(), deadline, "fixture exit timed out")
                time.sleep(.01)
            output = io.StringIO()
            observer.observe(output, child.pid, root["start_ticks"], interval_seconds=.02,
                             max_seconds=3, child=child, started=started)
            child.wait(timeout=3)
            rows = [json.loads(line) for line in output.getvalue().splitlines()]
            final = [row["process"] for row in rows if row["type"] == "last_seen"]
            zombie = next(row for row in final if row["pid"] == child.pid)
            self.assertEqual(zombie["state"], "Z")
            self.assertIsNone(zombie["io"])
            self.assertEqual(zombie["errors"]["io"], "PermissionError")
            self.assertTrue(all(row["terminal_counters_exact"] is False
                                for row in rows if row["type"] == "last_seen"))
            overhead = rows[-1]["observer_overhead"]
            self.assertIsNone(overhead["io"])
            self.assertIsNone(overhead["own_process_io_exact"])
            self.assertGreaterEqual(overhead["raw_child_inclusive_proc_io_delta"]["wchar"], payload)
            self.assertLess(overhead["own_main_thread_io_delta"]["wchar"], payload)
        finally:
            failed = sys.exc_info()[0] is not None
            cleanup_errors = []
            try:
                if child.returncode is None:
                    # Only this fixture session; includes a worker stalled before its handshake.
                    try:
                        os.killpg(child.pid, signal.SIGTERM)
                    except ProcessLookupError:
                        pass
                    try:
                        child.wait(timeout=3)
                    except subprocess.TimeoutExpired:
                        try:
                            os.killpg(child.pid, signal.SIGKILL)
                        except ProcessLookupError:
                            pass
                        child.wait(timeout=3)
            except (OSError, subprocess.TimeoutExpired) as error:
                cleanup_errors.append(error)
            finally:
                for stream in (child.stdin, child.stdout):
                    try:
                        stream.close()
                    except OSError as error:
                        cleanup_errors.append(error)
            if cleanup_errors and not failed:
                raise cleanup_errors[0]


class TestAdditiveReport(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.inputs = make_evidence(self.root)

    def tearDown(self):
        self.temporary.cleanup()

    def report(self):
        return reporter.build_report(**self.inputs)

    def test_overlapping_chromosome_intervals_are_clipped_union(self):
        intervals = reporter.union_intervals([(0, 8), (5, 12), (15, 19)], 3, 17)
        self.assertEqual(intervals, [(3, 12), (15, 17)])
        self.assertEqual(reporter.interval_seconds(intervals), 11)

    def test_all_three_values_cost_and_truthful_labels_preserve_base(self):
        before = self.inputs["base_report"].read_bytes()
        result = self.report()
        self.assertTrue(result["science_gate"]["paired_valid"])
        self.assertTrue(result["sampled_resource_coverage_valid"])
        self.assertFalse(result["task7_complete"])
        self.assertEqual(result["paired"]["R"]["primary_wall_seconds"], [2, 2, 2])
        self.assertEqual(result["median_primary_wall_ratio_R_over_N"], 1)
        self.assertEqual(result["outer_scheduler"]["allocated_core_hours"], 20 * 40 / 3600)
        self.assertEqual(result["outer_scheduler"]["non_arm_allocation_overhead_seconds"], 28)
        row = result["paired"]["N"]["all_three_runs"][0]
        self.assertIn("double counted", row["rss_semantics"])
        self.assertIn("includes waited-for children", row["io_semantics"])
        self.assertIsNone(row["arm_storage_and_logical_io_totals"])
        self.assertEqual(row["preflight_seconds"], .25)
        self.assertEqual(row["primary_wall_seconds"], 2)
        self.assertEqual(row["spawned_worker_count_observed"], 2)
        self.assertEqual(before, self.inputs["base_report"].read_bytes())

    def test_real_three_resume_receipts_preserve_full_controlled_admission(self):
        base = json.loads(self.inputs["base_report"].read_text())
        comparison = self.root / "comparison.json"
        comparison.write_text(json.dumps(base["comparison"]))
        records = json.loads(self.inputs["timings_index"].read_text())["preflight_records"]
        self.assertEqual({(row["arm"], row["repeat"]) for row in records}, {("N", 1), ("N", 2), ("N", 3)})
        preserved = [self.inputs["base_report"], comparison, self.inputs["experiment"],
                     *[Path(row["receipt"]) for row in records]]
        before = {path: path.read_bytes() for path in preserved}
        result = self.report()
        self.assertTrue(result["science_gate"]["paired_valid"])
        self.assertTrue(result["sampled_resource_coverage_valid"])
        admission = reporter.require_controlled_receipt(result, observer.digest(self.inputs["experiment"]),
                                                         base["comparison"]["execution_identity"])
        self.assertIs(admission, result["controlled_admission_receipt"])
        self.assertEqual(admission["gate"], result["science_gate"])
        self.assertEqual(admission["full_science_approval"], reporter.bound_full_evidence(comparison))
        self.assertEqual(admission["full_controlled_report"], reporter.bound_full_evidence(self.inputs["base_report"]))
        for row in result["paired"]["N"]["all_three_runs"]:
            record = next(record for record in records if record["repeat"] == row["repeat"])
            path = Path(record["receipt"])
            self.assertEqual(row["preflight_seconds"], .25)
            self.assertEqual(row["primary_wall_seconds"], 2)
            self.assertEqual(row["preflight_receipt"], {"path": str(path.resolve()), "sha256": observer.digest(path)})
        self.assertEqual(before, {path: path.read_bytes() for path in preserved})

    def test_controller_only_and_idle_workers_do_not_count_parallel_progress(self):
        path = self.root / "observations.jsonl"
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        for row in rows:
            if row["type"] == "frame":
                for process in row["processes"]:
                    process["state"] = "R"
                    process["utime_ticks"] = 0
            elif row["type"] == "last_seen":
                row["process"]["utime_ticks"] = 0
        path.write_text("".join(json.dumps(row) + "\n" for row in rows))
        result = self.report()
        row = result["paired"]["N"]["all_three_runs"][0]
        self.assertEqual(row["sampled_parallel_wall_fraction"], 0)
        self.assertEqual(row["cpu_progress_worker_count_observed"], 0)
        self.assertEqual(row["spawned_worker_count_observed"], 2)

    def test_missing_last_pair_or_prior_science_refuses_ratio_and_cluster(self):
        base_path = self.inputs["base_report"]
        base = json.loads(base_path.read_text())
        base["paired_comparisons"].pop()
        base_path.write_text(json.dumps(base))
        result = self.report()
        self.assertFalse(result["science_gate"]["paired_valid"])
        self.assertNotIn("median_primary_wall_ratio_R_over_N", result)
        with self.assertRaises(ValueError):
            reporter.require_paired_valid(result)
        base["comparison"]["instrumentation_complete"] = False
        base_path.write_text(json.dumps(base))
        self.assertFalse(self.report()["science_gate"]["prior_instrumented_science_valid"])

    def test_external_timings_must_match_frozen_base_report(self):
        path = self.root / "R1.json"
        timing = json.loads(path.read_text())
        timing["cpu_seconds"] = 999
        path.write_text(json.dumps(timing))
        result = self.report()
        self.assertFalse(result["science_gate"]["timings_match_frozen_base_report"])
        self.assertFalse(result["science_gate"]["paired_valid"])
        self.assertNotIn("median_primary_wall_ratio_R_over_N", result)

    def test_missing_scheduler_is_unknown_not_zero(self):
        (self.root / "scheduler.json").unlink()
        result = self.report()
        self.assertTrue(result["science_gate"]["paired_valid"])
        self.assertFalse(result["sampled_resource_coverage_valid"])
        self.assertIsNone(result["outer_scheduler"])
        self.assertIsNone(result["paired"]["R"]["all_three_runs"][0]["allocated_arm_core_hours"])

    def test_missing_resume_receipt_retains_primary_wall_and_reports_unknown_overhead(self):
        path = self.inputs["timings_index"]
        index = json.loads(path.read_text())
        index["preflight_records"] = []
        path.write_text(json.dumps(index))
        result = self.report()
        row = result["paired"]["N"]["all_three_runs"][0]
        self.assertFalse(result["sampled_resource_coverage_valid"])
        self.assertEqual(row["primary_wall_seconds"], 2)
        self.assertIsNone(row["preflight_seconds"])

    def test_missing_observations_never_manufacture_zero_counters(self):
        (self.root / "observations.jsonl").unlink()
        result = self.report()
        self.assertFalse(result["sampled_resource_coverage_valid"])
        row = result["paired"]["N"]["all_three_runs"][0]
        self.assertIsNone(row["peak_sampled_tree_rss_bytes"])
        self.assertIsNone(row["arm_storage_and_logical_io_totals"])
        self.assertEqual(row["io_raw_last_seen_by_identity"], [])
        self.assertIsNone(row["last_seen_cpu_seconds_lower_bound"])

    def test_requested_and_actual_allocation_costs_differ(self):
        job = scheduler_fixture(requested=19)
        record = reporter.scheduler_record(job, "123", "arm-node")
        self.assertEqual(record["requested_core_hours"], 19 * 40 / 3600)
        self.assertEqual(record["allocated_core_hours"], 20 * 40 / 3600)
        self.assertNotEqual(record["requested_core_hours"], record["allocated_core_hours"])
        self.assertEqual(record["raw_coreHours_uninterpreted"], 999)

    def test_node_and_actual_allocation_mismatch_refuse_resource_validity(self):
        for job in (scheduler_fixture(host="other-node"), scheduler_fixture(allocated=19)):
            (self.root / "scheduler.json").write_text(json.dumps(job))
            result = self.report()
            self.assertFalse(result["sampled_resource_coverage_valid"])
            self.assertIsNone(result["outer_scheduler"])

    def test_contradictory_node_sources_reject_launch_and_completed_report(self):
        for nodes in (["other-node"], ["arm-node", "other-node"], [], "other-node", "", "arm-node,other-node", "arm-node other-node"):
            job = scheduler_fixture()
            job["taskExecNodes"] = nodes
            with self.assertRaises(ValueError):
                reporter.scheduler_record(job, "123", "arm-node")
            job["state"] = "RUNNING"
            with self.assertRaises(ValueError):
                observer.allocation_identity(job, "arm-node", "123")
        job = scheduler_fixture()
        del job["taskExecNodes"]
        self.assertEqual(reporter.scheduler_record(job, "123", "arm-node")["nodes"], ["arm-node"])
        job = scheduler_fixture()
        del job["resGroups"][0]["nodeResUsages"]
        self.assertEqual(reporter.scheduler_record(job, "123", "arm-node")["nodes"], ["arm-node"])

    def test_actual_SCAU_running_string_plus_count_admits_same_allocation(self):
        job = site_scheduler_fixture(state="RUNNING")
        identity = observer.allocation_identity(job, "agent-ARM-05", "123")
        self.assertEqual(identity["nodes"], ["agent-ARM-05"])
        self.assertEqual(identity["task_exec_nodes_count"], 1)
        self.assertEqual(identity["allocated_cpus"], 20)

    def test_actual_SCAU_succeeded_string_plus_count_joins_full_report(self):
        (self.root / "scheduler.json").write_text(json.dumps(site_scheduler_fixture()))
        base_path = self.inputs["base_report"]
        base = json.loads(base_path.read_text())
        for row in base["runs"]:
            row["node"] = "agent-ARM-05"
            (self.root / f"{row['arm']}{row['repeat']}.json").write_text(json.dumps(row))
        base_path.write_text(json.dumps(base))
        path = self.root / "observations.jsonl"
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        rows[0]["host"] = "agent-ARM-05"
        path.write_text("".join(json.dumps(row) + "\n" for row in rows))
        result = self.report()
        self.assertTrue(result["science_gate"]["paired_valid"])
        self.assertTrue(result["sampled_resource_coverage_valid"])
        self.assertEqual(result["outer_scheduler"]["nodes"], ["agent-ARM-05"])
        self.assertEqual(result["outer_scheduler"]["task_exec_nodes_count"], 1)
        self.assertEqual(result["outer_scheduler"]["allocated_core_hours"], 20 * 40 / 3600)

    def test_present_scheduler_node_count_must_match_scalar_list_or_fallback(self):
        for nodes in ("agent-ARM-05", ["agent-ARM-05"], None):
            for count in (0, 2, True, 1.5):
                job = site_scheduler_fixture()
                job.update(taskExecNodes=nodes, taskExecNodesCount=count)
                with self.assertRaises(ValueError):
                    reporter.scheduler_record(job, "123", "agent-ARM-05")
                job["state"] = "RUNNING"
                with self.assertRaises(ValueError):
                    observer.allocation_identity(job, "agent-ARM-05", "123")
        for nodes in (["agent-ARM-05"], None):
            job = site_scheduler_fixture()
            job["taskExecNodes"] = nodes
            self.assertEqual(reporter.scheduler_record(job, "123", "agent-ARM-05")["task_exec_nodes_count"], 1)
    def test_parent_and_waited_child_io_raw_counters_never_become_arm_total(self):
        path = self.root / "observations.jsonl"
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        for row in rows:
            if row["type"] == "last_seen" and row["process"]["classification"].get("arm") == "R":
                row["process"]["io"]["wchar"] = 131072
        path.write_text("".join(json.dumps(row) + "\n" for row in rows))
        result = self.report()["paired"]["R"]["all_three_runs"][0]
        self.assertEqual([row["raw_proc_io"]["wchar"] for row in result["io_raw_last_seen_by_identity"]], [131072, 131072])
        self.assertIsNone(result["arm_storage_and_logical_io_totals"])
        self.assertIsNone(result["own_process_io_totals"])
        self.assertNotIn("io_last_seen_lower_bounds", result)

    def test_incomplete_unclassified_frame_overlaps_arm_and_refuses_coverage(self):
        path = self.root / "observations.jsonl"
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        for row in rows:
            if row["type"] == "frame" and row["epoch"] == 104.5:
                row["complete"] = False
                row["processes"] = [p for p in row["processes"] if p["pid"] == 1]
        path.write_text("".join(json.dumps(row) + "\n" for row in rows))
        result = self.report()
        summary = result["paired"]["N"]["all_three_runs"][0]
        self.assertEqual(summary["incomplete_frames"], 0)
        self.assertGreater(summary["global_incomplete_frames"], 0)
        self.assertFalse(result["sampled_resource_coverage_valid"])
        self.assertIn("global_frame_failure_overlaps_arm:N1", result["coverage_issues"])

    def test_prolonged_classification_loss_refuses_coverage_despite_closed_file(self):
        path = self.root / "observations.jsonl"
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        for row in rows:
            if row["type"] == "frame" and 100 < row["epoch"] < 102:
                row["processes"] = [p for p in row["processes"] if p["pid"] == 1]
        path.write_text("".join(json.dumps(row) + "\n" for row in rows))
        result = self.report()
        self.assertFalse(result["sampled_resource_coverage_valid"])
        self.assertIn("classification_loss_inside_arm:R1", result["coverage_issues"])
        self.assertIn("insufficient_contiguous_arm_coverage:R1", result["coverage_issues"])

    def test_streamed_repeated_errors_keep_bounded_categories_and_exact_occurrences(self):
        path = self.root / "repeated-gaps.jsonl"
        with (self.root / "observations.jsonl").open() as original:
            header = json.loads(original.readline())
        count = 5000
        with path.open("w") as handle:
            handle.write(json.dumps(header) + "\n")
            process = process_fixture(1, 0)
            for index in range(count):
                handle.write(json.dumps({"type": "frame", "epoch": 90 + index * 2,
                    "monotonic": 10 + index * 2, "complete": True,
                    "processes": [process], "losses": []}) + "\n")
            handle.write(json.dumps({"type": "last_seen", "process": process}) + "\n")
            handle.write(json.dumps({"type": "finish", "stop": "tree_finished"}) + "\n")
        summaries = {key: reporter.new_summary() for key in reporter.EXPECTED}
        result = reporter.accumulate_observations(path, summaries, observer.digest(self.inputs["experiment"]))
        self.assertEqual(result["issue_counts"]["sampling_gap"], count - 1)
        self.assertEqual(result["issue_occurrences_total"], count - 1)
        self.assertLessEqual(len(result["issues"]), 64)
        self.assertLessEqual(len(result["issue_counts"]), 64)

    def test_incomplete_frames_truncated_finish_and_clock_gap_refuse_coverage(self):
        path = self.root / "observations.jsonl"
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        for row in rows:
            if row["type"] == "frame" and row["epoch"] == 104.5:
                row["complete"] = False
                row["monotonic"] -= 3
        rows = [row for row in rows if row["type"] != "finish"]
        path.write_text("".join(json.dumps(row) + "\n" for row in rows))
        result = self.report()
        self.assertFalse(result["sampled_resource_coverage_valid"])
        self.assertIn("missing_or_incomplete_finish", result["coverage_issues"])
        self.assertIn("epoch_monotonic_clock_mismatch_or_nonmonotonic", result["coverage_issues"])


if __name__ == "__main__":
    unittest.main()
