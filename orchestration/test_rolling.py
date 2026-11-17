"""Recovery ordering must not leave the interrupted first batch at the tail."""
import json
from pathlib import Path
import tempfile
import threading
import time
import unittest
from unittest.mock import Mock, patch
import pandas as pd
import guard
import rolling


class StopTest(Exception):
    pass


class RollingTests(unittest.TestCase):
    def test_twelve_batches_are_admitted_under_one_shared_guard(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            guard.initialize(root, {"active_limit": 1600})
            (root / "status").mkdir()
            job = rolling.Rolling.__new__(rolling.Rolling)
            job.root = job.run = root
            job.processes, job.done, job.failed = {}, [], []
            job.guard_stop = threading.Event()
            job.last_watch_success = time.time()
            job.event = Mock()
            job.legacy_busy = lambda batch: False

            def launch(batch):
                process = Mock()
                process.poll.return_value = None
                job.processes[batch.stem] = (process, batch, [], root / "log")

            job.launch = launch
            with patch.object(rolling.threading, "Thread"), patch.object(rolling.time, "sleep", side_effect=StopTest):
                with self.assertRaises(StopTest):
                    job.run_batches([Path(f"b{i:04d}.yaml") for i in range(1, 21)], 12)
            self.assertEqual(len(job.processes), 12)
            job.event.assert_any_call("rolling-started", slots=12, global_job_ceiling=1600, batches=20)

    def test_recovery_waits_for_previous_producer_before_accepting_partial_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            guard.initialize(root, {})
            script = root / "job.sh"
            props = {"input": [], "output": [str(root / "partial.tsv")],
                     "params": {}, "log": [], "wildcards": {"comparison": "A_vs_B"}}
            script.write_text("# properties = " + json.dumps(props))
            def submit(*args):
                (root / "submission_unresolved.json").write_text("{}")
                return "100", []
            with patch.object(guard, "launch", side_effect=submit):
                guard.submit(root, 1, "worker", script)
            inherited = rolling.inherited_producers(root)
            driver = rolling.Rolling.__new__(rolling.Rolling)
            driver.root, driver.inherited = root, inherited
            batch = root / "b0007.yaml"
            batch.write_text(json.dumps({"comparisons": [{"name": "A_vs_B"}]}))
            self.assertTrue(driver.legacy_busy(batch))
            self.assertEqual(rolling.recovery_state(root, inherited, ["A_vs_B"]), "running")
            self.assertEqual(rolling.recovery_state(root, inherited, ["C_vs_D"]), "ready")
            with guard.transaction(root) as db:
                db.execute("UPDATE jobs SET state='FAILED'")
            self.assertEqual(rolling.recovery_state(root, inherited, ["A_vs_B"]), "failed")
            with self.assertRaises(rolling.RecoveryBlocked):
                driver.legacy_busy(batch)
            with guard.transaction(root) as db:
                db.execute("UPDATE jobs SET state='SUCCEEDED'")
            self.assertEqual(rolling.recovery_state(root, inherited, ["A_vs_B"]), "ready")
            self.assertFalse(driver.legacy_busy(batch))

    def test_restart_preserves_incomplete_metadata_and_gives_driver_new_locks(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            original = root / "work/b0007/.snakemake"
            for name in ("metadata", "incomplete", "locks", "tmp.existing"):
                (original / name).mkdir(parents=True)
                (original / name / "marker").touch()
            first = rolling.batch_workspace(root, root, "b0007", "attempt_a")
            second = rolling.batch_workspace(root, root, "b0007", "attempt_b")
            self.assertNotEqual(first, second)
            for cwd in (first, second):
                self.assertTrue((cwd / ".snakemake/incomplete/marker").exists())
                self.assertTrue((cwd / ".snakemake/metadata/marker").exists())
                self.assertFalse((cwd / ".snakemake/locks/marker").exists())
            self.assertTrue((original / "tmp.existing/marker").exists())

    def test_material_receipts_are_checked_for_presence_without_payload_reads(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory) / "provenance/samples"
            base.mkdir(parents=True)
            (base / "A.json").touch()
            with patch.object(Path, "read_text", side_effect=AssertionError("No payload reads")):
                rolling.require_sample_receipts(Path(directory), ["A"])
                with self.assertRaisesRegex(ValueError, "B"):
                    rolling.require_sample_receipts(Path(directory), ["A", "B"])

    def test_legacy_recovery_precedes_next_batch_when_a_slot_opens(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            guard.initialize(root, {"active_limit": 1000})
            job = rolling.Rolling.__new__(rolling.Rolling)
            job.root = job.run = root
            (root / "status").mkdir()
            job.config = {"outdir": str(root)}
            job.processes, job.attempts = {}, {}
            job.done, job.failed = [], []
            job.guard_stop = threading.Event()
            job.last_watch_success = time.time()
            job.event = Mock()
            first_busy = [True]
            launches = []
            batches = [Path(f"b{i:04d}.yaml") for i in range(1, 8)]
            job.legacy_busy = lambda batch: batch.stem == "b0001" and first_busy[0]

            def launch(batch):
                launches.append(batch.stem)
                process = Mock()
                process.poll.return_value = None
                job.processes[batch.stem] = (process, batch, [], root / "log")
                job.attempts[batch.stem] = 1

            job.launch = launch
            sleeps = [0]

            def advance(_):
                sleeps[0] += 1
                if sleeps[0] == 1:
                    first_busy[0] = False
                    job.processes["b0002"][0].poll.return_value = 0
                else:
                    raise StopTest()

            audit = pd.DataFrame([{"status": "ready", "figures_status": "ready"}])
            with patch.object(rolling.threading, "Thread"), patch.object(rolling.time, "sleep", side_effect=advance), patch.object(rolling, "audit_comparisons", return_value=audit):
                with self.assertRaises(StopTest):
                    job.run_batches(batches, 4)
            self.assertEqual(launches, ["b0002", "b0003", "b0004", "b0005", "b0001"])

    def test_existing_invalid_figures_are_not_accepted_as_complete(self):
        audit = pd.DataFrame([
            {"comparison": "A_vs_B", "status": "ready", "figures_status": "invalid"},
            {"comparison": "A_vs_C", "status": "ready", "figures_status": "ready"}])
        with patch.object(rolling, "audit_comparisons", return_value=audit):
            self.assertEqual(rolling.pending_pairs(Path("batch"), {"outdir": "/unused"}), ["A_vs_B"])


if __name__ == "__main__":
    unittest.main()
