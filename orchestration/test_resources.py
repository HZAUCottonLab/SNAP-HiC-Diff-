"""Resource overrides must change the real worker, not just its quota."""
import base64
import json
from pathlib import Path
import shlex
import tempfile
import unittest
from unittest.mock import patch

import guard
from resources import resource_cpu, worker_cpu


def worker(encoded=True):
    props = {"type": "single", "rule": "knn_empirical_pvalue", "threads": 32,
             "input": ["a b.tsv"], "output": ["out.tsv"], "params": {"knn_k": 10000}}
    token = "knn_empirical_pvalue=32"
    if encoded:
        token = "base64//" + base64.b64encode(token.encode()).decode()
    command = ["/env/python", "-m", "snakemake", "--cores", "128",
               "--target-jobs", "knn_empirical_pvalue:scale=w100,comparison=A_vs_B",
               "--configfiles", "/path/config with spaces.yaml", "--set-threads", token,
               "meltron_per_comparison=2", "--default-resources", "tmpdir='/tmp'"]
    text = "#!/bin/sh\n# properties = " + json.dumps(props) + "\n"
    text += "cd '/work with spaces' && " + shlex.join(command) + " && exit 0 || exit 1\n"
    return text, props


class ResourceTests(unittest.TestCase):
    def test_scale_policy_selects_memory_aware_knn_allocation(self):
        settings = {"cpu_by_rule": {"gaussian": 4}, "cpu_by_rule_scale": {
            "knn_empirical_pvalue": {"w25": 12, "w50": 8, "w75": 6, "w100": 4, "w125": 4}}}
        for scale, expected in settings["cpu_by_rule_scale"]["knn_empirical_pvalue"].items():
            self.assertEqual(resource_cpu(settings, "knn_empirical_pvalue", {"wildcards": {"scale": scale}}, 32), expected)
        self.assertEqual(resource_cpu(settings, "gaussian", {}, 8), 4)
        self.assertEqual(resource_cpu(settings, "unconfigured", {}, 2), 2)

    def test_unrecognized_scale_or_invalid_allocation_is_rejected(self):
        settings = {"cpu_by_rule_scale": {"knn_empirical_pvalue": {"w25": 12}}}
        with self.assertRaisesRegex(ValueError, "No CPU allocation"):
            resource_cpu(settings, "knn_empirical_pvalue", {"wildcards": {"scale": "unknown"}}, 32)
        for cpu in (True, 0, 129, "4"):
            with self.assertRaises(ValueError):
                resource_cpu({"cpu_by_rule": {"worker": cpu}}, "worker", {}, 32)

    def test_scale_specific_worker_and_retry_keep_the_same_allocation(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            guard.initialize(root, {"cpu_by_rule_scale": {"knn_empirical_pvalue": {"w100": 4}}})
            original, props = worker()
            props["wildcards"] = {"scale": "w100"}
            lines = original.splitlines(keepends=True)
            lines[1] = "# properties = " + json.dumps(props) + "\n"
            script = root / "worker.sh"
            script.write_text("".join(lines))
            allocations = []

            def launch(root, rule, cpu, script, cwd, excluded):
                allocations.append((cpu, guard.properties(script)["threads"]))
                (root / "submission_unresolved.json").touch()
                return str(100 + len(allocations)), []

            with patch.object(guard, "launch", side_effect=launch):
                identity = guard.submit(root, 32, props["rule"], script)
                with guard.transaction(root) as db:
                    row = dict(db.execute("SELECT * FROM jobs WHERE id=?", (identity,)).fetchone())
                guard.update(root, row, {"jobId": identity, "state": "FAILED"})
            self.assertEqual(allocations, [(4, 4), (4, 4)])

    def test_shared_ceiling_blocks_another_driver(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            guard.initialize(root, {"active_limit": 1})
            script = root / "worker.sh"
            text, props = worker()
            script.write_text(text)

            def launch(*args):
                (root / "submission_unresolved.json").touch()
                return "100", []

            with patch.object(guard, "launch", side_effect=launch) as calls:
                guard.submit(root, 32, props["rule"], script)
                script.write_text(text.replace('"out.tsv"', '"other.tsv"'))
                with patch.object(guard.time, "sleep", side_effect=RuntimeError("capacity blocked")):
                    with self.assertRaisesRegex(RuntimeError, "capacity blocked"):
                        guard.submit(root, 32, props["rule"], script)
                self.assertEqual(calls.call_count, 1)

    def test_real_worker_cores_threads_and_metadata_change_together(self):
        for encoded in (True, False):
            with self.subTest(encoded=encoded):
                original, props = worker(encoded)
                resized, actual = worker_cpu(original, props["rule"], 16)
                self.assertEqual(actual, {**props, "threads": 16})
                before = shlex.split(original.splitlines()[-1])
                after = shlex.split(resized.splitlines()[-1])
                expected = list(before)
                expected[expected.index("--cores") + 1] = "16"
                offset = expected.index("--set-threads") + 1
                token = "knn_empirical_pvalue=16"
                expected[offset] = "base64//" + base64.b64encode(token.encode()).decode() if encoded else token
                self.assertEqual(after, expected)

    def test_unknown_layout_and_mismatched_targets_are_rejected(self):
        text, _ = worker()
        for bad in (text.replace(" && exit 0 || exit 1", ""),
                    text.replace("--target-jobs knn_empirical_pvalue:", "--target-jobs another_rule:")):
            with self.assertRaises(ValueError):
                worker_cpu(bad, "knn_empirical_pvalue", 16)
        for cpu in (True, 0, 129, "16"):
            with self.assertRaises(ValueError):
                worker_cpu(text, "knn_empirical_pvalue", cpu)

    def test_submit_policy_overrides_stale_driver_arguments_and_survives_retry(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            guard.initialize(root, {"cpu_by_rule": {"knn_empirical_pvalue": 16}, "max_attempts": 3})
            script = root / "worker.sh"
            original, props = worker()
            script.write_text(original)
            calls = []

            def launch(root, rule, cpu, script, cwd, excluded):
                calls.append((cpu, guard.properties(script)["threads"]))
                (root / "submission_unresolved.json").touch()
                return str(100 + len(calls)), []

            with patch.object(guard, "launch", side_effect=launch):
                identity = guard.submit(root, 32, props["rule"], script)
                with guard.transaction(root) as db:
                    row = dict(db.execute("SELECT * FROM jobs WHERE id=?", (identity,)).fetchone())
                self.assertEqual(row["cpu"], 16)
                self.assertEqual(json.loads(row["props"])["threads"], 16)
                first_pinned = Path(row["script"])
                (root / "policy.json").write_text(json.dumps({"cpu_by_rule": {props["rule"]: 8}}))
                guard.update(root, row, {"jobId": identity, "state": "FAILED"})
                self.assertEqual(guard.properties(first_pinned)["threads"], 16)
                with guard.transaction(root) as db:
                    retried = dict(db.execute("SELECT * FROM jobs WHERE id=?", (identity,)).fetchone())
                self.assertEqual(retried["cpu"], 8)
                self.assertEqual(json.loads(retried["props"])["threads"], 8)
            self.assertEqual(calls, [(16, 16), (8, 8)])
            self.assertEqual(script.read_text(), original)


if __name__ == "__main__":
    unittest.main()
