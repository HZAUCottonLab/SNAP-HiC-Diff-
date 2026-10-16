"""All nine source-review regressions: compute-PENDING, synthetic evidence only."""
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import threading
import unittest
from types import SimpleNamespace
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
sys.path.insert(0, str(SCRIPTS))
import benchmark_3dnetmod_staged as benchmark
import observe_tad_resources as observer
import report_tad_resources as reporter
import tad_staged_cluster as cluster
from test_tad_resource_remote import cluster_fixture


class ReviewCallerRegressions(unittest.TestCase):
    def test_public_cluster_cli_forwards_exact_controlled_report_path(self):
        with patch.object(cluster, "cli", return_value=17) as run:
            rc = benchmark.cli(["cluster", "--experiment", "/approved/experiment.json",
                                "--controlled-report", "/approved/report with spaces.json"])
        self.assertEqual(rc, 17)
        run.assert_called_once_with(["run", "--experiment", "/approved/experiment.json",
                                     "--controlled-report", "/approved/report with spaces.json"])

    def test_public_cluster_caller_rejects_missing_receipt_before_any_submission(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            experiment = root / "results" / "trial" / "experiment.json"
            experiment.parent.mkdir(parents=True)
            experiment.write_text("{}")
            controlled = experiment.parent / "controlled-resource.json"
            controlled.write_text("{}")
            with patch.object(cluster, "REPO", root), \
                 patch.object(cluster.platform, "node", return_value="cli-ARM-01"), \
                 patch.object(cluster, "submit_job") as submit:
                with self.assertRaises(ValueError):
                    benchmark.cli(["cluster", "--experiment", str(experiment), "--controlled-report", str(controlled)])
                submit.assert_not_called()

    def test_post_pair_full_orchestration_reads_only_small_status_receipt(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            experiment = root / "results" / "trial" / "experiment.json"
            experiment.parent.mkdir(parents=True)
            command_template = [str(root / "scripts/run_tad_staged_benchmark.sh"), "{mode}", "{manifest}", "{output}"]
            manifest = {"science_python": "/pinned/science", "workflow_python": "/pinned/workflow",
                        "candidate_command": command_template}
            experiment.write_text(json.dumps(manifest))
            identity = {"scientific_template": command_template}
            controlled = experiment.parent / "controlled-resource.json"
            controlled.write_text(json.dumps({"execution_identity": identity}))
            approved = {"status": "EXACT_PASS", "instrumentation_complete": True,
                        "experiment_sha256": observer.digest(experiment), "execution_identity": identity}
            receipt = {"full_science_approval": {"path": str(experiment.parent / "comparison.json")}, "approved": approved}
            jobs, phases = {}, []
            def submit(command, cpus, control, logs, **kwargs):
                job_id = str(len(jobs) + 1)
                phases.append(list(command))
                Path(logs).mkdir(parents=True, exist_ok=True)
                Path(control).mkdir(parents=True, exist_ok=True)
                (Path(control) / "job.json").write_text(json.dumps({"job_id": job_id}))
                jobs[job_id] = {"jobId": job_id, "requested_cpus": cpus, "allocated_cpus": cpus,
                               "start": int(job_id) * 10, "end": int(job_id) * 10 + 1}
                if "--evidence" in command:
                    evidence = Path(command[command.index("--evidence") + 1])
                    evidence.parent.mkdir(parents=True, exist_ok=True)
                    if "preflight" in command:
                        evidence.write_text(json.dumps({"status": "EXECUTION_IDENTITY_PASS", "execution_identity": identity,
                                                       "experiment_sha256": approved["experiment_sha256"]}))
                    elif "finalize-arm" in command:
                        evidence.write_text(json.dumps({"status": "PERSISTENT_COVERAGE_PASS"}))
                    elif "compare-pair" in command:
                        comparison = {"status": "EXACT_PASS", "persistent_coverage_complete": True,
                                      "execution_identity": identity, "diagnostics": ["full unchanged evidence"]}
                        evidence.write_text(json.dumps(comparison))
                        cluster.publish_pair_status(evidence, comparison, experiment, identity, 1)
                return job_id
            def resource(job, *, role, expected_cpus=None, **kwargs):
                return {"job_id": job["jobId"], "role": role, "requested_cpus": job["requested_cpus"],
                        "allocated_cpus": job["allocated_cpus"], "start": job["start"], "end": job["end"], "raw_scheduler": job}
            def collect(arm, repeat, root_job, logs):
                return {"arm": arm, "repeat": repeat, "root_job_id": root_job["jobId"],
                        "jobs": [resource(root_job, role="reference" if arm == "R" else "controller")],
                        "observations": [], "submission_ledger": None}
            original_read, original_digest = cluster.read_json, cluster.digest
            forbidden = experiment.parent / "cluster/comparison-1.json"
            def read(path):
                if Path(path) == forbidden or Path(path) == experiment.parent / "comparison.json":
                    raise AssertionError("login parsed full comparison")
                return original_read(path)
            def digest(path):
                if Path(path) == forbidden:
                    raise AssertionError("login hashed full pair comparison")
                return original_digest(path)
            with patch.object(cluster, "REPO", root), patch.object(observer, "project_root", return_value=root), \
                 patch.object(cluster.platform, "node", return_value="cli-ARM-01"), \
                 patch.object(reporter, "require_controlled_receipt", return_value=receipt), \
                 patch.object(cluster, "require_controlled_pairs"), patch.object(cluster, "static_preflight"), \
                 patch.object(cluster, "cluster_arm_command", return_value=["unchanged-science"]), \
                 patch.object(cluster, "observe_prior_jobs", return_value=[]), patch.object(cluster, "runtime_env", return_value={}), \
                 patch.object(cluster, "SEQUENCE", (("R", 1), ("N", 1))), \
                 patch.object(cluster, "submit_job", side_effect=submit), \
                 patch.object(cluster, "wait_for_job", side_effect=lambda job_id, **kw: jobs[job_id]), \
                 patch.object(cluster, "resource_record", side_effect=resource), \
                 patch.object(cluster, "prepare_root_observation", return_value=(["supervised-unchanged-science"], {})), \
                 patch.object(cluster, "bind_observation"), patch.object(cluster, "collect_arm_resources", side_effect=collect), \
                 patch.object(cluster, "read_json", side_effect=read), patch.object(cluster, "digest", side_effect=digest):
                cluster._orchestrate_locked(SimpleNamespace(experiment=experiment, controlled_report=controlled,
                                                           poll_seconds=1, timeout_seconds=10))
            self.assertTrue(any("compare-pair" in command for command in phases))
            self.assertTrue(any("report" in command for command in phases))
            self.assertTrue(forbidden.is_file())
            self.assertTrue(cluster.pair_status_path(forbidden).is_file())
            self.assertEqual(list(forbidden.parent.glob("comparison-*.json")), [forbidden])

    def test_resume_recovers_old_and_new_preflights_and_publication_never_overwrites(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            control = root / "results/trial/cluster-control"
            for name, job_id in (("preflight-R1-old", "101"), ("preflight-R1-new", "102")):
                directory_path = control / name
                directory_path.mkdir(parents=True)
                (directory_path / "job.json").write_text(json.dumps({"job_id": job_id}))
            def wait(job_id, **kwargs):
                return {"jobId": job_id, "jobName": "fixture", "state": "SUCCEEDED", "cpus": 1}
            def resource(job, *, role, **kwargs):
                return {"job_id": job["jobId"], "role": role, "requested_cpus": 1,
                        "allocated_cpus": 1, "start": int(job["jobId"]), "end": int(job["jobId"]) + .5,
                        "raw_scheduler": job}
            with patch.object(cluster, "wait_for_job", side_effect=wait), \
                 patch.object(cluster, "resource_record", side_effect=resource):
                recovered = cluster.observe_prior_jobs(control)
            self.assertEqual({row["job_id"] for row in recovered}, {"101", "102"})
            with patch.object(observer, "project_root", return_value=root):
                cluster.publish_cluster_indices(control, recovered, [], root / "controlled.json", "a")
                before = (control / "all-job-timeline.json").read_bytes()
                modified = [dict(recovered[0], end=999), recovered[1]]
                with self.assertRaises(ValueError):
                    cluster.publish_cluster_indices(control, modified, [], root / "controlled.json", "a")
                self.assertEqual((control / "all-job-timeline.json").read_bytes(), before)

    def test_completed_rerun_returns_without_fresh_submission_and_retains_all_final_bytes(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            control = root / "results/trial/cluster-control"
            jobs = [{"job_id": "101", "role": "preflight", "requested_cpus": 1, "allocated_cpus": 1,
                     "start": 100, "end": 101, "raw_scheduler": {"jobId": "101"}}]
            arms = [{"arm": arm, "repeat": repeat} for arm, repeat in reporter.ORDER]
            with patch.object(observer, "project_root", return_value=root):
                cluster.publish_cluster_indices(control, jobs, arms, root / "controlled.json", "a")
            before = {name: (control / name).read_bytes() for name in
                      ("all-job-timeline.json", "observation-index.json", "scheduler-index.json")}
            with patch.object(cluster, "submit_job") as submit:
                self.assertTrue(cluster.completed_cluster_publication(control, jobs))
                submit.assert_not_called()
            self.assertEqual(before, {name: (control / name).read_bytes() for name in before})

    def test_pair_small_receipt_refuses_changed_full_file_without_hashing_or_parsing_it(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            experiment = root / "results/trial/experiment.json"
            experiment.parent.mkdir(parents=True)
            experiment.write_text("{}")
            full = experiment.parent / "cluster/comparison-1.json"
            full.parent.mkdir()
            comparison = {"status": "EXACT_PASS", "persistent_coverage_complete": True}
            full.write_text(json.dumps(comparison))
            with patch.object(observer, "project_root", return_value=root):
                cluster.publish_pair_status(full, comparison, experiment, {"frozen": True}, 1)
            sha = observer.digest(experiment)
            with patch.object(cluster, "read_json", side_effect=AssertionError("no full parse")), \
                 patch.object(cluster, "digest", side_effect=AssertionError("no full hash")):
                cluster.require_pair_status(full, sha, {"frozen": True}, 1)
                with full.open("a") as handle:
                    handle.write(" ")
                with self.assertRaises(ValueError):
                    cluster.require_pair_status(full, sha, {"frozen": True}, 1)


class ReviewLifecycleRegressions(unittest.TestCase):
    def test_exit_race_root_running_frame_is_normal_but_live_proven_descendant_fails(self):
        for survivor in (False, True):
            with self.subTest(survivor=survivor):
                output = io.StringIO()
                child = SimpleNamespace(pid=50, poll=lambda: 0, wait=lambda: 0)
                root = {"pid": 50, "start_ticks": 10, "state": "R"}
                descendant = {"pid": 51, "start_ticks": 20, "state": "R"}
                def capture(pid, start, seen, **kwargs):
                    if survivor:
                        seen["51:20"] = dict(descendant)
                    return {"type": "frame", "processes": [root] + ([descendant] if survivor else []),
                            "complete": True, "losses": []}
                with patch.object(observer.subprocess, "Popen", return_value=child), \
                     patch.object(observer, "read_process", side_effect=lambda pid, *a, **kw: (dict(root if pid == 50 else descendant), None)), \
                     patch.object(observer, "capture_tree", side_effect=capture):
                    observer.supervise_child(output, ["unchanged"], cwd=Path.cwd(), context={})
                rows = [json.loads(line) for line in output.getvalue().splitlines()]
                self.assertEqual(rows[-1]["resource_complete"], not survivor)
                self.assertEqual(any(row.get("reason") == "owned_descendants_outlive_jobscript" for row in rows), survivor)

    def test_nested_max_gamma_keeps_serial_parent_dispatcher_and_candidate_fork_workers(self):
        context = {"arm": "N", "repeat": 1, "job_id": "123", "rule": "tad_max_gamma",
                   "stage": "max-gamma", "role": "stage-controller"}
        serial = observer.classify(["python", "run_3dnetmod_staged.py", "--stage", "max-gamma"],
                                   context, root_context=context)
        leaf = observer.classify(["python", "run_3dnetmod_staged.py", "--worker-spec", "/job/max-gamma/spec.json"],
                                 serial, root_context=context)
        dispatcher = observer.classify(["python", "run_3dnetmod_staged.py", "--worker-spec", "/job/max-gamma/candidates/spec.json"],
                                       leaf, root_context=context)
        fork = observer.classify(["python", "run_3dnetmod_staged.py", "--worker-spec", "/job/max-gamma/candidates/spec.json"],
                                 dispatcher, root_context=context)
        self.assertEqual([serial["role"], leaf["role"], dispatcher["role"], fork["role"]],
                         ["serial-science", "serial-science", "dispatcher", "worker"])

    def test_simultaneous_worker_callers_use_one_adapter_even_when_first_job_terminal(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            logs = root / "logs"
            logs.mkdir()
            wrapper = logs / "reviewed.sh"
            wrapper.write_text("exit 0\n")
            final = logs / "adapter.sh"
            final.write_text("exit 0\n")
            descriptor = logs / "descriptor.json"
            descriptor.write_text("{}")
            entry = {"wrapper": str(wrapper), "descriptor": str(descriptor), "binding": str(logs / "binding.json"),
                     "observation_id": "obs", "stream": str(logs / "stream.jsonl")}
            entered, release = threading.Event(), threading.Event()
            failures = []
            def adapter(*args, **kwargs):
                entered.set()
                self.assertTrue(release.wait(2))
                (logs / "submissions.tsv").write_text("123\t1\ttad_collect\t" + str(final) + "\n")
                return SimpleNamespace(stdout="123\n")
            def call():
                try:
                    cluster.publish_worker_submission(["adapter"], {}, entry, logs, SimpleNamespace(cpus=1, rule="tad_collect"))
                except Exception as error:
                    failures.append(error)
            with patch.object(observer, "project_root", return_value=root), \
                 patch.object(cluster.subprocess, "run", side_effect=adapter) as submit, \
                 patch.object(cluster, "query_job", return_value={"state": "SUCCEEDED"}), \
                 patch.object(sys, "stdout", io.StringIO()):
                first = threading.Thread(target=call)
                first.start()
                self.assertTrue(entered.wait(2))
                second = threading.Thread(target=call)
                second.start()
                release.set()
                first.join(3)
                second.join(3)
                self.assertFalse(first.is_alive() or second.is_alive())
                self.assertEqual(submit.call_count, 1)
            self.assertEqual(failures, [])


class ReviewEvidenceRegressions(unittest.TestCase):
    def test_durable_preflight_omitted_from_both_generated_lists_still_blocks_global20(self):
        with tempfile.TemporaryDirectory() as directory:
            inputs = cluster_fixture(Path(directory))
            index = observer.read_json(inputs["observations_index"])
            missing = Path(index["control_root"]) / "preflight-R1-interrupted" / "job.json"
            missing.parent.mkdir()
            missing.write_text(json.dumps({"job_id": "99999"}))
            report = reporter.build_cluster_report(**inputs)
            self.assertFalse(report["acceptance_matrix"]["global20"])
            self.assertTrue(report["global20_timeline"]["partial"])
            self.assertTrue(any("durable_allocation" in issue for issue in report["coverage_issues"]))
    def test_physically_impossible_envelope_or_terminal_admission_binding_conflict_rejected(self):
        for change in ("duration", "cmd", "startTime"):
            with self.subTest(change=change), tempfile.TemporaryDirectory() as directory:
                inputs = cluster_fixture(Path(directory))
                index = observer.read_json(inputs["observations_index"])
                entry = index["arms"][1]["jobs"][1]
                stream_path = Path(entry["stream"])
                rows = [json.loads(line) for line in stream_path.read_text().splitlines()]
                if change == "duration":
                    for row in rows:
                        if row["type"] == "child_wait":
                            row["wait_return"]["epoch"] += 20
                            row["wait_return"]["monotonic"] += 20
                    template = next(row for row in rows if row["type"] == "frame")
                    insert = next(i for i, row in enumerate(rows) if row["type"] == "last_seen")
                    last = max(row["monotonic"] for row in rows if row["type"] == "frame")
                    extra = []
                    for n in range(1, 41):
                        frame = dict(template, epoch=last + n * .5, monotonic=last + n * .5)
                        extra.append(frame)
                    rows[insert:insert] = extra
                    stream_path.write_text("".join(json.dumps(row) + "\n" for row in rows))
                else:
                    admission_path = Path(rows[0]["allocation_record"])
                    admission = observer.read_json(admission_path)
                    admission[change] = "/different-submitted-script.sh" if change == "cmd" else "1970-01-01T00:00:00+00:00"
                    admission_path.write_text(json.dumps(admission))
                    rows[0]["allocation_record_sha256"] = observer.digest(admission_path)
                    stream_path.write_text("".join(json.dumps(row) + "\n" for row in rows))
                report = reporter.build_cluster_report(**inputs)
                self.assertFalse(report["sampled_resource_coverage_valid"])
                self.assertTrue(any("envelope" in issue or "admission" in issue for issue in report["coverage_issues"]))

    def test_missing_unknown_or_conflicting_scheduler_record_cannot_pass_global20_cell(self):
        for change in ("missing", "unknown", "conflict"):
            with self.subTest(change=change), tempfile.TemporaryDirectory() as directory:
                inputs = cluster_fixture(Path(directory))
                scheduler = observer.read_json(inputs["scheduler_index"])
                if change == "missing":
                    scheduler["jobs"].pop()
                    inputs["scheduler_index"].write_text(json.dumps(scheduler))
                elif change == "unknown":
                    raw_path = Path(scheduler["jobs"][0]["path"])
                    raw = observer.read_json(raw_path)
                    raw["state"] = "UNKNOWN"
                    raw_path.write_text(json.dumps(raw))
                else:
                    index = observer.read_json(inputs["observations_index"])
                    path = Path(index["all_job_timeline"])
                    ledger = observer.read_json(path)
                    ledger["jobs"][0]["allocated_cpus"] = 19
                    path.write_text(json.dumps(ledger))
                report = reporter.build_cluster_report(**inputs)
                self.assertFalse(report["acceptance_matrix"]["global20"])
                self.assertFalse(report["task7_complete"])
                self.assertTrue(report["global20_timeline"]["partial"])

    def test_cpu_progress_uses_ending_delta_not_next_idle_interval(self):
        samples = [{"monotonic": 0, "cpu_progress_workers": 0},
                   {"monotonic": .5, "cpu_progress_workers": 2},
                   {"monotonic": 1, "cpu_progress_workers": 0}]
        self.assertEqual(reporter.progress_intervals(samples, 0, 1), [(0, .5)])


if __name__ == "__main__":
    unittest.main()
