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
