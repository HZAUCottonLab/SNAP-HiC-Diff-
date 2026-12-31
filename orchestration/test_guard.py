"""State-machine regression tests; no scheduler or scientific data required."""
import json
from pathlib import Path
import tempfile
import threading
import unittest
from unittest.mock import patch
import guard


class GuardTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        guard.initialize(self.root, {"active_limit": 1000, "max_attempts": 3,
                                   "minimum_run_seconds": 20, "idle_seconds": 10})
        self.script = self.root / "worker.sh"
        self.props = {"rule": "worker", "input": [], "params": {},
                      "output": [str(self.root / "result")], "log": []}
        self.script.write_text("# properties = " + json.dumps(self.props) + "\nexit 0\n")
        self.launched = []

    def launch(self, *args):
        job = str(100 + len(self.launched))
        self.launched.append(job)
        (self.root / "submission_unresolved.json").write_text("{}")
        return job, ["dsub", job]

    def record(self):
        with guard.transaction(self.root) as db:
            return dict(db.execute("SELECT * FROM jobs WHERE id='100'").fetchone())

    def detail(self, state, identity="100", ticks=0):
        return {"jobId": identity, "state": state, "startTime": "2000-01-01T00:00:00Z",
                "taskExecNodes": "agent-ARM-26", "resGroups": [{"nodeResUsages": [
                    {"userCpuTime": ticks, "systemCpuTime": 0}]}]}

    def submit(self):
        return guard.submit(self.root, 1, "worker", self.script)

    def test_retry_preserves_identity_and_waits_for_terminal(self):
        with patch.object(guard, "launch", side_effect=self.launch), patch.object(guard, "terminate") as kill:
            self.assertEqual(self.submit(), "100")
            guard.update(self.root, self.record(), self.detail("RUNNING"))
            with guard.transaction(self.root) as db:
                db.execute("UPDATE jobs SET last_activity=0")
            guard.update(self.root, self.record(), self.detail("RUNNING"))
            self.assertEqual(self.record()["state"], "TERMINATING")
            self.assertEqual(len(self.launched), 1)
            kill.assert_called_once_with("100")
            guard.update(self.root, self.record(), self.detail("FAILED"))
            self.assertEqual(self.record()["current_id"], "101")
            self.assertEqual(guard.status(self.root, "100"), "running")
            guard.update(self.root, self.record(), self.detail("SUCCEEDED", "101"))
            self.assertEqual(guard.status(self.root, "100"), "success")

    def test_no_duplicate_producer_and_conflict_rejected(self):
        with patch.object(guard, "launch", side_effect=self.launch):
            self.assertEqual(self.submit(), self.submit())
            self.assertEqual(len(self.launched), 1)
            self.props["params"] = {"different_science": True}
            self.script.write_text("# properties = " + json.dumps(self.props))
            with self.assertRaises(ValueError):
                self.submit()

    def test_queue_age_and_cpu_progress_do_not_trigger_kill(self):
        record = {"cpu_ticks": 1, "progress": "same", "state": "RUNNING", "last_activity": 0}
        settings = {"minimum_run_seconds": 20, "idle_seconds": 10}
        self.assertFalse(guard.idle_decision(record, self.detail("PENDING", ticks=1), "same", 10000000000, settings)[0])
        self.assertFalse(guard.idle_decision(record, self.detail("RUNNING", ticks=2), "same", 10000000000, settings)[0])
        self.assertFalse(guard.idle_decision(record, self.detail("RUNNING", ticks=1), "new output", 10000000000, settings)[0])
        self.assertTrue(guard.idle_decision(record, self.detail("RUNNING", ticks=1), "same", 10000000000, settings)[0])

    def test_bounded_retry_and_no_false_success(self):
        with patch.object(guard, "launch", side_effect=self.launch):
            self.submit()
            for identity in ("100", "101", "102"):
                guard.update(self.root, self.record(), self.detail("FAILED", identity))
            self.assertEqual(len(self.launched), 3)
            self.assertEqual(guard.status(self.root, "100"), "failed")

    def test_cancel_never_retries(self):
        with patch.object(guard, "launch", side_effect=self.launch), patch.object(guard, "terminate"):
            self.submit()
            guard.cancel(self.root, "100")
            guard.update(self.root, self.record(), self.detail("FAILED"))
            self.assertEqual(len(self.launched), 1)
            self.assertEqual(guard.status(self.root, "100"), "failed")

    def test_query_outage_retains_job(self):
        with patch.object(guard, "launch", side_effect=self.launch):
            self.submit()
        with patch.object(guard, "scheduler_rows", side_effect=RuntimeError("unavailable")):
            with self.assertRaises(RuntimeError):
                guard.watch_once(self.root)
        self.assertEqual(guard.status(self.root, "100"), "running")

    def test_ambiguous_submission_blocks_another_submission(self):
        (self.root / "submission_unresolved.json").write_text("{}")
        with patch.object(guard, "launch") as launch:
            with self.assertRaises(RuntimeError):
                self.submit()
            launch.assert_not_called()

    def test_force_termination_is_noninteractive_and_explicitly_scoped(self):
        with patch.object(guard.subprocess, "run") as run:
            guard.terminate("100", force=True)
            self.assertEqual(run.call_args.args[0], ["dkill", "--force", "-y", "100"])
            with self.assertRaises(ValueError):
                guard.terminate("all", force=True)

    def test_committed_submitter_acknowledgement_gap_is_not_a_failure(self):
        latch = self.root / "submission_unresolved.json"
        latch.write_text("{}")
        timer = threading.Timer(0.03, latch.unlink)
        timer.start()
        with patch.object(guard, "launch", side_effect=self.launch):
            self.assertEqual(self.submit(), "100")
        timer.join()


if __name__ == "__main__":
    unittest.main()
