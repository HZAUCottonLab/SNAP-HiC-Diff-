"""Synthetic regressions: run ONLY on a reviewed compute node; no science claim."""
import io
import json
import os
import pwd
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import threading
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
sys.path.insert(0, str(SCRIPTS))
import observe_tad_resources as observer
import report_tad_resources as reporter
import tad_staged_cluster as cluster
from test_tad_resource_observer import scheduler_fixture, site_scheduler_fixture, make_evidence


def cluster_fixture(root):
    """Explicit complete ledger/descriptor/stream shape; all data are synthetic."""
    def write(name, payload):
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(payload))
        return path
    original = make_evidence(root)
    experiment = original["experiment"]
    manifest = {"execution_hashes": {"scripts/observe_tad_resources.py": observer.digest(observer.__file__),
        "scripts/report_tad_resources.py": observer.digest(reporter.__file__),
        "scripts/tad_staged_cluster.py": observer.digest(cluster.__file__)}}
    experiment.write_text(json.dumps(manifest))
    sha = observer.digest(experiment)
    controlled = json.loads(original["base_report"].read_text())
    controlled["comparison"]["experiment_sha256"] = sha
    for pair in controlled["paired_comparisons"]:
        pair["experiment_sha256"] = sha
    controlled_path = write("controlled-full.json", controlled)
    comparison_path = write("comparison.json", controlled["comparison"])
    gate = reporter.scientific_gate(controlled, sha, controlled["runs"])
    receipt = {"schema_version": 1, "experiment_sha256": sha,
        "execution_identity": controlled["comparison"]["execution_identity"], "approved": controlled["comparison"],
        "gate": gate, "full_science_approval": reporter.bound_full_evidence(comparison_path),
        "full_controlled_report": reporter.bound_full_evidence(controlled_path)}
    controlled_supplement = write("controlled-resource.json", {"frozen_base_report": str(controlled_path),
        "frozen_base_report_sha256": observer.digest(controlled_path), "experiment_sha256": sha,
        "execution_identity": controlled["comparison"]["execution_identity"],
        "science_gate": gate, "controlled_admission_receipt": receipt})
    arms, scheduler_entries, global_jobs, cluster_runs = [], [], [], []
    next_id = 1000
    for ordinal, (arm, repeat) in enumerate(reporter.ORDER):
        label = f"{arm}{repeat}"
        run_root = root / "cluster" / label
        arm_manifest = write(label + "/manifest.json", dict(manifest, run_root=str(run_root)))
        root_job_id = str(next_id)
        specs = [("reference" if arm == "R" else "controller", None, "reference-end-to-end" if arm == "R" else None,
                  20 if arm == "R" else 1, [], [])]
        if arm == "N":
            specs += [("stage-controller", "tad_staged_prepare", "prepare", 1, [], [str(run_root / "prepare/run.json")]),
                      ("stage-controller", "tad_collect", "collect", 1, [str(run_root / "prepare/run.json")], [str(run_root / "collect/manifest.json")])]
        entries, resource_jobs, ledger, parent_binding, parent_observation_id = [], [], [], None, None
        for index, (role, rule, stage, cpus, inputs, outputs) in enumerate(specs):
            job_id = str(next_id)
            next_id += 1
            props = {"rule": rule, "threads": cpus, "resources": {"tad_cpu": cpus}, "input": inputs,
                     "output": outputs, "wildcards": {}} if rule else None
            script = root / label / ("original-" + job_id + ".sh")
            script.write_text("#!/bin/bash\n" + ("# properties = " + json.dumps(props) + "\n" if props else "") + "exit 0\n")
            wrapper = root / label / ("wrapper-" + job_id + ".sh")
            wrapper.write_text("#!/bin/bash\nexit 0\n")
            descriptor = {"schema_version": 2, "experiment": str(experiment), "experiment_sha256": sha,
                "arm_manifest": str(arm_manifest), "arm_manifest_sha256": observer.digest(arm_manifest),
                "arm": arm, "repeat": repeat, "role": role, "rule": rule, "stage": stage,
                "chromosome": None, "batch": None, "requested_cpus": cpus,
                "jobscript": str(script), "jobscript_sha256": observer.digest(script),
                "child_argv": ["bash", str(script)], "cwd": str(root),
                "observer_source_sha256": observer.digest(observer.__file__), "properties": props,
                "inputs": inputs, "outputs": outputs, "parent_binding": parent_binding}
            if index:
                descriptor.update(parent_job_id=root_job_id, parent_observation_id=parent_observation_id)
            import hashlib
            descriptor["observation_id"] = hashlib.sha256(json.dumps(descriptor, sort_keys=True).encode()).hexdigest()
            desc_path = write(label + "/descriptor-" + job_id + ".json", descriptor)
            binding = {"observation_id": descriptor["observation_id"], "descriptor_sha256": observer.digest(desc_path),
                "job_id": job_id, "reviewed_wrapper": str(wrapper), "reviewed_wrapper_sha256": observer.digest(wrapper)}
            if index:
                binding.update(submitted_wrapper=str(wrapper), submitted_wrapper_sha256=observer.digest(wrapper))
                ledger.append("\t".join((job_id, str(cpus), rule, str(wrapper))))
            binding_path = write(label + "/binding-" + job_id + ".json", binding)
            if not index:
                write("cluster-control/" + label + "/job.json", {"job_id": job_id})
                parent_binding, parent_observation_id = str(binding_path), descriptor["observation_id"]
            start = 200 + ordinal * 20 + index * 3
            end = 210 + ordinal * 20 if index == 0 else start + 2
            raw = scheduler_fixture(requested=cpus, allocated=cpus)
            from datetime import datetime, timezone
            stamp = lambda x: datetime.fromtimestamp(x, timezone.utc).isoformat()
            raw.update(jobId=job_id, createTime=stamp(start - 1), startTime=stamp(start), endTime=stamp(end),
                       cmd=str(wrapper), execPath=str(root), user=pwd.getpwuid(os.getuid()).pw_name)
            raw_path = write(label + "/scheduler-" + job_id + ".json", raw)
            allocation = observer.allocation_identity(dict(raw, state="RUNNING"), "arm-node", job_id, cpus, require_requested=True)
            running_path = write(label + "/admission-" + job_id + ".json", dict(raw, state="RUNNING"))
            context = {key: descriptor.get(key) for key in observer.CONTEXT_KEYS}
            context.update(job_id=job_id, role=role)
            ready = {"type": "ready", "schema_version": 2, "descriptor_sha256": observer.digest(desc_path),
                "binding_sha256": observer.digest(binding_path), "observation_id": descriptor["observation_id"],
                "experiment_sha256": sha, "jobscript_sha256": observer.digest(script),
                "observer_source_sha256": observer.digest(observer.__file__), "host": "arm-node", "boot_id": "synthetic-boot",
                "allocation_query": {"argv": ["djob", "-J", "-ll", job_id]},
                "scheduler": allocation, "allocation_record": str(running_path), "allocation_record_sha256": observer.digest(running_path),
                "interval_seconds": .5, "clock_ticks_per_second": 100, "pss_requested": False, "observer_pid": 99999,
                "epoch": start + .1, "monotonic": start + .1}
            clock = lambda x: {"epoch": x, "monotonic": x}
            launch = {"type": "child_launch", "pid": 50, "command": descriptor["child_argv"], "cwd": str(root),
                      "before": clock(start + .2), "after": clock(start + .21)}
            rows = [ready, launch, {"type": "root_identity", "pid": 50, "start_ticks": int(job_id)}]
            process = {"pid": 50, "start_ticks": int(job_id), "state": "S", "classification": context,
                       "utime_ticks": 1, "stime_ticks": 0, "rss_bytes": 100, "pss_bytes": None, "io": {"wchar": 4}}
            t = start + .3
            while t < end - .1:
                rows.append({"type": "frame", "epoch": t, "monotonic": t, "complete": True,
                             "processes": [process], "losses": []})
                t += .5
            rows += [{"type": "last_seen", "process": process},
                     {"type": "child_wait", "returncode": 0, "wait_return": clock(end - .1)},
                     {"type": "finish", "stop": "tree_finished", "observer_overhead": {}},
                     {"type": "closure", "resource_complete": True, "child_returncode": 0}]
            stream = root / label / ("stream-" + job_id + ".jsonl")
            stream.write_text("".join(json.dumps(row) + "\n" for row in rows))
            entries.append({"job_id": job_id, "descriptor": str(desc_path), "binding": str(binding_path),
                            "stream": str(stream), "observation_id": descriptor["observation_id"]})
            actual = reporter.terminal_scheduler_record(raw, job_id)
            actual.update(role=role)
            scheduler_entries.append({"job_id": job_id, "role": role, "path": str(raw_path)})
            global_jobs.append(actual)
            resource_jobs.append(actual)
        ledger_path = root / label / "submissions.tsv"
        ledger_path.write_text("\n".join(ledger) + "\n")
        resources = {"arm": arm, "repeat": repeat, "root_job_id": root_job_id, "jobs": resource_jobs}
        resources_path = write(label + "/resources.json", resources)
        cluster_runs.append(resources)
        arms.append({"arm": arm, "repeat": repeat, "resources": str(resources_path), "jobs": entries,
                     "submission_ledger": str(ledger_path) if arm == "N" else None, "arm_manifest": str(arm_manifest)})
    base = dict(controlled, cluster_valid=True, cluster_runs=cluster_runs,
                cluster_comparisons=controlled["paired_comparisons"])
    base_path = write("cluster-full.json", base)
    global_path = write("all-job-timeline.json", {"jobs": global_jobs})
    observation_index = write("observation-index.json", {"arms": arms, "controlled_report": str(controlled_supplement),
        "controlled_report_sha256": observer.digest(controlled_supplement), "all_job_timeline": str(global_path),
        "control_root": str(root / "cluster-control")})
    scheduler_index = write("scheduler-index.json", {"jobs": scheduler_entries})
    return {"experiment": experiment, "base_report": base_path, "observations_index": observation_index,
            "scheduler_index": scheduler_index}


class RemoteAdmission(unittest.TestCase):
    def test_cluster_admission_wrong_id_script_hash_cpu_and_timeout_launch_no_science(self):
        for change in ("wrong_id", "wrong_script", "binding_hash", "cpu", "timeout"):
            with self.subTest(change=change), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                inputs = cluster_fixture(root)
                entry = observer.read_json(inputs["observations_index"])["arms"][1]["jobs"][1]
                descriptor = observer.read_json(entry["descriptor"])
                binding = observer.read_json(entry["binding"])
                rows = [json.loads(line) for line in Path(entry["stream"]).read_text().splitlines()]
                raw = observer.read_json(rows[0]["allocation_record"])
                if change == "wrong_id":
                    binding["job_id"] = "124"
                elif change == "wrong_script":
                    raw["cmd"] = "/same-host-wrong-allocation.sh"
                elif change == "binding_hash":
                    binding["descriptor_sha256"] = "wrong"
                elif change == "cpu":
                    raw["resGroups"][0]["resAlloc"]["cpu"] = 2
                if change == "timeout":
                    Path(entry["binding"]).unlink()
                else:
                    Path(entry["binding"]).write_text(json.dumps(binding))
                args = SimpleNamespace(descriptor=Path(entry["descriptor"]), binding=Path(entry["binding"]),
                    output=root / "tmp" / "rejected.jsonl", command=descriptor["child_argv"],
                    binding_timeout_seconds=.02, interval_seconds=.5, pss=False)
                with patch.object(observer.platform, "node", return_value="arm-node"), \
                     patch.object(observer, "project_root", return_value=root), \
                     patch.object(observer, "query_own_job", return_value=raw), \
                     patch.object(observer.subprocess, "Popen") as child:
                    with self.assertRaises((ValueError, TimeoutError)):
                        observer.cluster_run(args)
                    child.assert_not_called()
                evidence = [json.loads(line) for line in args.output.read_text().splitlines()]
                self.assertFalse(evidence[-1]["science_launched"])

    def test_successful_admission_forwards_exact_original_command_and_no_dsub(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            inputs = cluster_fixture(root)
            entry = observer.read_json(inputs["observations_index"])["arms"][1]["jobs"][1]
            descriptor = observer.read_json(entry["descriptor"])
            ready = json.loads(Path(entry["stream"]).read_text().splitlines()[0])
            raw = observer.read_json(ready["allocation_record"])
            args = SimpleNamespace(descriptor=Path(entry["descriptor"]), binding=Path(entry["binding"]),
                output=root / "tmp" / "admitted.jsonl", command=["--", *descriptor["child_argv"]],
                binding_timeout_seconds=.1, interval_seconds=.5, pss=False)
            with patch.object(observer.platform, "node", return_value="arm-node"), \
                 patch.object(observer, "project_root", return_value=root), \
                 patch.object(observer, "query_own_job", return_value=raw) as query, \
                 patch.object(observer, "supervise_child", return_value=9) as child:
                rc = observer.cluster_run(args)
            self.assertEqual(rc, 9)
            query.assert_called_once_with(entry["job_id"])
            self.assertEqual(child.call_args.args[1], descriptor["child_argv"])
            self.assertEqual(child.call_args.kwargs["cwd"], root)

    def test_binding_failure_retains_submitted_id_and_recovery_never_resubmits(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            logs = root / "logs"
            logs.mkdir()
            wrapper = logs / "reviewed.sh"
            wrapper.write_text("#!/bin/bash\nexit 0\n")
            final = logs / "adapter.sh"
            final.write_text(wrapper.read_text())
            (logs / "submissions.tsv").write_text("123\t1\ttad_collect\t" + str(final) + "\n")
            descriptor = logs / "descriptor.json"
            descriptor.write_text("{}")
            entry = {"wrapper": str(wrapper), "descriptor": str(descriptor), "binding": str(logs / "binding.json"),
                     "observation_id": "obs", "stream": str(logs / "stream.jsonl")}
            args = SimpleNamespace(cpus=1, rule="tad_collect")
            result = SimpleNamespace(stdout="123\n")
            with patch.object(observer, "project_root", return_value=root), \
                 patch.object(cluster.subprocess, "run", return_value=result) as submit, \
                 patch.object(cluster, "bind_observation", side_effect=OSError("binding failed")):
                with self.assertRaises(OSError):
                    cluster.publish_worker_submission(["adapter"], {}, entry, logs, args)
                self.assertEqual(submit.call_count, 1)
            outcome = logs / "worker-outcome-obs.json"
            self.assertEqual(observer.read_json(outcome)["job_id"], "123")
            with patch.object(observer, "project_root", return_value=root), \
                 patch.object(cluster, "query_job", return_value={"state": "RUNNING"}), \
                 patch.object(cluster.subprocess, "run") as submit, \
                 patch.object(sys, "stdout", io.StringIO()):
                cluster.publish_worker_submission(["adapter"], {}, entry, logs, args)
                cluster.publish_worker_submission(["adapter"], {}, entry, logs, args)
                submit.assert_not_called()
            self.assertEqual(observer.read_json(entry["binding"])["job_id"], "123")

    def test_lost_or_malformed_adapter_reply_retains_intent_and_forbids_duplicate(self):
        for reply in (None, "123\n124\n"):
            with tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                logs = root / "logs"
                logs.mkdir()
                wrapper = logs / "reviewed.sh"
                wrapper.write_text("exit 0\n")
                entry = {"wrapper": str(wrapper), "observation_id": "obs"}
                failure = subprocess.CalledProcessError(1, ["adapter"])
                with patch.object(observer, "project_root", return_value=root), \
                     patch.object(cluster.subprocess, "run", side_effect=failure if reply is None else None,
                                  return_value=SimpleNamespace(stdout=reply)) as submit:
                    with self.assertRaises((RuntimeError, subprocess.CalledProcessError)):
                        cluster.publish_worker_submission(["adapter"], {}, entry, logs, SimpleNamespace())
                    with self.assertRaises(RuntimeError):
                        cluster.publish_worker_submission(["adapter"], {}, entry, logs, SimpleNamespace())
                    self.assertEqual(submit.call_count, 1)

    def test_reviewed_variable_allocation_and_site_node_schema(self):
        for cpus in (1, 2, 19, 20):
            job = site_scheduler_fixture("RUNNING")
            job["resGroups"][0].update(resReq={"cpu": cpus}, resAlloc={"cpu": cpus})
            result = observer.allocation_identity(job, "agent-ARM-05", "123", cpus,
                                                  require_requested=True)
            self.assertEqual(result["allocated_cpus"], cpus)
            job["resGroups"][0]["resReq"]["cpu"] = cpus + 1
            with self.assertRaises(ValueError):
                observer.allocation_identity(job, "agent-ARM-05", "123", cpus,
                                             require_requested=True)

    def test_atomic_binding_is_idempotent_and_conflict_never_overwrites(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "binding.json"
            payload = {"observation_id": "x", "descriptor_sha256": "a", "job_id": "123",
                       "reviewed_wrapper_sha256": "b"}
            observer.publish_binding(path, payload, roots=[Path(directory)])
            observer.publish_binding(path, payload, roots=[Path(directory)])
            with self.assertRaises(ValueError):
                observer.publish_binding(path, dict(payload, job_id="124"), roots=[Path(directory)])
            self.assertEqual(observer.read_json(path), payload)

    def test_binding_wait_race_timeout_and_hash_mismatch(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "binding.json"
            payload = {"observation_id": "x", "descriptor_sha256": "a", "job_id": "123",
                       "reviewed_wrapper_sha256": "b"}
            def publish():
                time.sleep(.05)
                observer.publish_binding(path, payload, roots=[Path(directory)])
            thread = threading.Thread(target=publish)
            thread.start()
            got = observer.await_binding(path, "x", "a", timeout=.5)
            thread.join()
            self.assertEqual(got["job_id"], "123")
            with self.assertRaises(ValueError):
                observer.await_binding(path, "x", "wrong", timeout=.1)
            with self.assertRaises(TimeoutError):
                observer.await_binding(Path(directory) / "absent", "x", "a", timeout=.02)

    def test_only_exact_own_job_is_queried(self):
        job = scheduler_fixture(state="RUNNING", requested=2, allocated=2)
        with patch.object(observer.subprocess, "check_output", return_value=json.dumps(job)) as query:
            got = observer.query_own_job("123")
        self.assertEqual(got, job)
        query.assert_called_once_with(["djob", "-J", "-ll", "123"], text=True, timeout=30)
        with self.assertRaises(ValueError):
            observer.query_own_job("123;wrong")

    def test_context_keeps_dispatcher_serial_controller_and_uncertain_distinct(self):
        context = {"arm": "N", "repeat": 1, "job_id": "123", "rule": "tad_gps_batch",
                   "role": "stage-controller", "stage": "gps-mmcp", "chromosome": "chr1", "batch": "2"}
        dispatcher = observer.classify(["python", "run_3dnetmod_staged.py", "--worker-spec", "spec"],
                                       context, root_context=context)
        self.assertEqual(dispatcher["role"], "dispatcher")
        serial = observer.classify(["python", "run_3dnetmod_staged.py", "--stage", "gps-mmcp"],
                                   context, root_context=context)
        self.assertEqual(serial["role"], "serial-science")
        self.assertEqual(serial["chromosome"], "chr1")
        uncertain = observer.classify(["other"], dispatcher, root_context=context)
        self.assertEqual(uncertain["role"], "uncertain-worker")
        serial_spec = observer.classify(["python", "run_3dnetmod_staged.py", "--worker-spec", "spec"],
            dict(context, stage="qc"), root_context=dict(context, stage="qc"))
        self.assertEqual(serial_spec["role"], "serial-science")
        fork_worker = observer.classify(["python", "run_3dnetmod_staged.py", "--worker-spec", "spec"],
                                       dispatcher, root_context=context)
        self.assertEqual(fork_worker["role"], "worker")
        controller_context = dict(context, role="controller", rule=None, stage=None)
        helper = observer.classify(["python", "tad_staged_cluster.py", "submit-worker"],
                                   controller_context, root_context=controller_context)
        self.assertEqual(helper["role"], "controller")


class SupervisorLifecycle(unittest.TestCase):
    def test_direct_supervised_exact_argv_cwd_environment_outputs_and_exit(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            code = "import json,os,sys; print(json.dumps([sys.argv[1:],os.getcwd(),os.environ.get('TAD_TEST_MARK')])); sys.exit(7)"
            argv = [sys.executable, "-c", code, "space value", "$(literal);*"]
            env = dict(os.environ, TAD_TEST_MARK="selected nonsecret")
            direct = subprocess.run(argv, cwd=root, env=env, capture_output=True, text=True)
            wrapper = "import io,sys; import observe_tad_resources as o; sys.exit(o.supervise_child(io.StringIO(),sys.argv[1:],cwd='.',context={},interval_seconds=.02))"
            wrapped_env = dict(env, PYTHONPATH=str(SCRIPTS))
            supervised = subprocess.run([sys.executable, "-c", wrapper, *argv], cwd=root,
                                        env=wrapped_env, capture_output=True, text=True)
            self.assertEqual((direct.stdout, direct.stderr, direct.returncode),
                             (supervised.stdout, supervised.stderr, supervised.returncode))

    def test_collector_failure_waits_same_running_child_and_retains_failure(self):
        output = io.StringIO()
        child_argv = [sys.executable, "-c", "import time; time.sleep(.08); raise SystemExit(9)"]
        before = time.monotonic()
        with patch.object(observer, "capture_tree", side_effect=RuntimeError("collector broke")), \
             patch.object(observer.subprocess, "Popen", wraps=subprocess.Popen) as launch:
            rc = observer.supervise_child(output, child_argv, cwd=Path.cwd(), context={}, interval_seconds=.02)
        self.assertEqual(rc, 9)
        self.assertEqual(launch.call_count, 1)
        self.assertGreater(time.monotonic() - before, .07)
        rows = [json.loads(line) for line in output.getvalue().splitlines()]
        self.assertTrue(any(row["type"] == "collector_failure" for row in rows))
        self.assertEqual(rows[-1]["type"], "closure")
        self.assertFalse(rows[-1]["resource_complete"])

    def test_sigterm_forward_reaps_owned_child_without_process_group_signal(self):
        code = "import io,sys; import observe_tad_resources as o; sys.exit(o.supervise_child(sys.stdout,sys.argv[1:],cwd='.',context={},interval_seconds=.02))"
        child = subprocess.Popen([sys.executable, "-c", code, sys.executable, "-c", "import time; time.sleep(10)"],
                                 env=dict(os.environ, PYTHONPATH=str(SCRIPTS)), stdout=subprocess.PIPE, text=True)
        try:
            while True:
                line = child.stdout.readline()
                if json.loads(line)["type"] == "child_launch":
                    break
            child.send_signal(signal.SIGTERM)
            rows = [json.loads(line) for line in child.stdout]
            self.assertEqual(child.wait(timeout=3), 128 + signal.SIGTERM)
            closure = rows[-1]
            self.assertEqual(closure["type"], "closure")
            self.assertEqual(closure["child_returncode"], -signal.SIGTERM)
        finally:
            if child.poll() is None:
                child.kill()
            child.wait(timeout=3)
            child.stdout.close()


class PortableResourceEvidence(unittest.TestCase):
    """Tiny real files; simulated host stat views, real hashes and science gates."""
    metadata_fields = {"inode", "size", "mtime_ns", "ctime_ns"}

    def stat_view(self, device, frozen=None):
        original = Path.stat
        def stat(path, *args, **kwargs):
            actual = original(path, *args, **kwargs)
            values = {name: getattr(actual, name) for name in dir(actual) if name.startswith("st_")}
            values["st_dev"] = device
            if frozen and str(path) in frozen:
                for key, value in frozen[str(path)].items():
                    values[{"inode": "st_ino", "size": "st_size"}.get(key, "st_" + key)] = value
            return SimpleNamespace(**values)
        return patch.object(Path, "stat", new=stat)

    def controlled_fixture(self, root):
        inputs = make_evidence(root)
        base = observer.read_json(inputs["base_report"])
        (root / "comparison.json").write_text(json.dumps(base["comparison"]))
        result = reporter.build_report(**inputs)
        self.assertTrue(result["science_gate"]["paired_valid"])
        self.assertTrue(result["sampled_resource_coverage_valid"])
        return inputs, base, result

    def test_cross_host_controlled_receipt_retains_full_hashes_and_gates(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.stat_view(58):
                inputs, base, result = self.controlled_fixture(Path(directory))
            sha = observer.digest(inputs["experiment"])
            identity = base["comparison"]["execution_identity"]
            for key in ("full_science_approval", "full_controlled_report"):
                self.assertEqual(set(result["controlled_admission_receipt"][key]["metadata"]), self.metadata_fields)
            with self.stat_view(59):
                with patch.object(reporter, "load_base_report", side_effect=AssertionError("no full login parse")), \
                     patch.object(reporter, "digest", side_effect=AssertionError("no full login hash")):
                    reporter.require_controlled_receipt(result, sha, identity)
                self.assertEqual(reporter.read_controlled_evidence(result, sha, identity), base)
                self.assertTrue(reporter.scientific_gate(base, sha, base["runs"])["paired_valid"])

    def test_cross_host_cluster_report_retains_science_and_resource_gates(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.stat_view(58):
                inputs = cluster_fixture(Path(directory))
            with self.stat_view(59):
                result = reporter.build_cluster_report(**inputs)
            self.assertTrue(result["science_gate"]["valid"])
            self.assertTrue(result["sampled_resource_coverage_valid"], result["coverage_issues"])
            self.assertFalse(result["task7_complete"])

    def test_stable_full_evidence_keeps_exact_path_real_sha_and_portable_stat(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "evidence.json"
            path.write_text('{"full": true}')
            with self.stat_view(58):
                evidence = reporter.bound_full_evidence(path)
                metadata = reporter.file_metadata(path)
            with self.stat_view(59):
                self.assertEqual(evidence, reporter.bound_full_evidence(path))
                self.assertEqual(metadata, reporter.file_metadata(path))
            self.assertEqual(evidence["path"], str(path.resolve()))
            self.assertEqual(evidence["sha256"], observer.digest(path))
            self.assertEqual(set(metadata), self.metadata_fields)
            actual = path.stat()
            self.assertEqual(metadata, {"inode": actual.st_ino, "size": actual.st_size,
                                       "mtime_ns": actual.st_mtime_ns, "ctime_ns": actual.st_ctime_ns})

    def test_controlled_receipt_keeps_path_hash_identity_and_approval_admission(self):
        with tempfile.TemporaryDirectory() as directory:
            inputs, base, result = self.controlled_fixture(Path(directory))
            sha, identity = observer.digest(inputs["experiment"]), base["comparison"]["execution_identity"]
            for change in ("path", "sha", "experiment", "execution", "status", "instrumentation", "gate"):
                with self.subTest(change=change):
                    changed = json.loads(json.dumps(result))
                    receipt = changed["controlled_admission_receipt"]
                    if change == "path":
                        receipt["full_controlled_report"]["path"] = str(Path(directory) / "other.json")
                    elif change == "sha":
                        receipt["full_controlled_report"]["sha256"] = "0" * 64
                    elif change == "experiment":
                        receipt["experiment_sha256"] = "0" * 64
                    elif change == "execution":
                        receipt["execution_identity"] = {"different": True}
                    elif change == "status":
                        receipt["approved"]["status"] = "EXACT_FAIL"
                    elif change == "instrumentation":
                        receipt["approved"]["instrumentation_complete"] = False
                    else:
                        receipt["gate"]["paired_valid"] = False
                    with self.assertRaises(ValueError):
                        reporter.require_controlled_receipt(changed, sha, identity)

    def test_controlled_portable_metadata_missing_extra_or_changed_rejects(self):
        with tempfile.TemporaryDirectory() as directory:
            inputs, base, result = self.controlled_fixture(Path(directory))
            sha, identity = observer.digest(inputs["experiment"]), base["comparison"]["execution_identity"]
            for key in ("full_science_approval", "full_controlled_report"):
                for field in sorted(self.metadata_fields) + ["missing", "extra"]:
                    with self.subTest(evidence=key, field=field):
                        changed = json.loads(json.dumps(result))
                        metadata = changed["controlled_admission_receipt"][key]["metadata"]
                        if field == "missing":
                            metadata.pop("inode")
                        elif field == "extra":
                            metadata["device"] = 58
                        else:
                            metadata[field] += 1
                        with self.assertRaises(ValueError):
                            reporter.require_controlled_receipt(changed, sha, identity)

    def test_real_scientific_sha_change_rejects_even_when_portable_stat_matches(self):
        with tempfile.TemporaryDirectory() as directory:
            inputs, base, result = self.controlled_fixture(Path(directory))
            receipt = result["controlled_admission_receipt"]
            frozen = {receipt[key]["path"]: receipt[key]["metadata"] for key in
                      ("full_science_approval", "full_controlled_report")}
            path = Path(receipt["full_science_approval"]["path"])
            before = path.read_bytes()
            changed = before.replace(b"EXACT_PASS", b"EXACT_FAIL")
            self.assertNotEqual(before, changed)
            self.assertEqual(len(before), len(changed))
            path.write_bytes(changed)
            sha, identity = observer.digest(inputs["experiment"]), base["comparison"]["execution_identity"]
            with self.stat_view(59, frozen):
                reporter.require_controlled_receipt(result, sha, identity)
                with self.assertRaisesRegex(ValueError, "full evidence bytes changed"):
                    reporter.read_controlled_evidence(result, sha, identity)

    def test_full_controlled_gate_revalidation_rejects_invalid_pairs_timings_and_failures(self):
        for change in ("missing_pair", "extra_pair", "coverage", "timing", "failure"):
            with self.subTest(change=change), tempfile.TemporaryDirectory() as directory:
                inputs, base, result = self.controlled_fixture(Path(directory))
                if change == "missing_pair":
                    base["paired_comparisons"].pop()
                elif change == "extra_pair":
                    base["paired_comparisons"].append(dict(base["paired_comparisons"][0]))
                elif change == "coverage":
                    base["paired_comparisons"][0]["persistent_coverage_complete"] = False
                elif change == "timing":
                    base["runs"].pop()
                else:
                    base["failures"].append({"command": "paired"})
                inputs["base_report"].write_text(json.dumps(base))
                full = reporter.bound_full_evidence(inputs["base_report"])
                result["controlled_admission_receipt"]["full_controlled_report"] = full
                result["frozen_base_report_sha256"] = full["sha256"]
                with self.assertRaisesRegex(ValueError, "full comparison/controlled pair gate"):
                    reporter.read_controlled_evidence(result, observer.digest(inputs["experiment"]),
                                                     base["comparison"]["execution_identity"])

    def test_cross_host_cluster_pair_status_keeps_portable_identity_checks(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            results = root / "results"
            results.mkdir()
            experiment, path = root / "experiment.json", results / "comparison-1.json"
            experiment.write_text("{}")
            comparison = {"status": "EXACT_PASS", "persistent_coverage_complete": True}
            path.write_text(json.dumps(comparison))
            identity, sha = {"frozen": True}, observer.digest(experiment)
            with self.stat_view(58), patch.object(observer, "project_root", return_value=root):
                cluster.publish_pair_status(path, comparison, experiment, identity, 1)
            status_path = cluster.pair_status_path(path)
            original = observer.read_json(status_path)
            self.assertEqual(set(original["full_comparison"]["metadata"]), self.metadata_fields)
            with self.stat_view(59), \
                 patch.object(cluster, "read_json", side_effect=AssertionError("no full parse")), \
                 patch.object(cluster, "digest", side_effect=AssertionError("no full hash")):
                self.assertEqual(cluster.require_pair_status(path, sha, identity, 1), original)
                for field in sorted(self.metadata_fields) + ["missing", "extra"]:
                    with self.subTest(field=field):
                        changed = json.loads(json.dumps(original))
                        metadata = changed["full_comparison"]["metadata"]
                        if field == "missing":
                            metadata.pop("inode")
                        elif field == "extra":
                            metadata["device"] = 58
                        else:
                            metadata[field] += 1
                        status_path.write_text(json.dumps(changed))
                        with self.assertRaises(ValueError):
                            cluster.require_pair_status(path, sha, identity, 1)

    def test_bound_full_evidence_rejects_each_local_stat_change_during_real_hash(self):
        for field in ("st_dev", "st_ino", "st_size", "st_mtime_ns", "st_ctime_ns"):
            with self.subTest(field=field), tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / "evidence.json"
                path.write_text('{"full": true}')
                original_stat, original_digest, changed = Path.stat, reporter.digest, False
                def stat(target, *args, **kwargs):
                    actual = original_stat(target, *args, **kwargs)
                    values = {name: getattr(actual, name) for name in dir(actual) if name.startswith("st_")}
                    if target == path and changed:
                        values[field] += 1
                    return SimpleNamespace(**values)
                def digest(target):
                    nonlocal changed
                    sha = original_digest(target)
                    changed = True
                    return sha
                with patch.object(Path, "stat", new=stat), patch.object(reporter, "digest", side_effect=digest):
                    with self.assertRaisesRegex(ValueError, "during compute-side hash"):
                        reporter.bound_full_evidence(path)

    def test_build_report_rejects_each_local_stat_change_after_full_read(self):
        for target_name in ("base_report", "comparison"):
            for field in ("st_dev", "st_ino", "st_size", "st_mtime_ns", "st_ctime_ns"):
                with self.subTest(target=target_name, field=field), tempfile.TemporaryDirectory() as directory:
                    inputs, base, result = self.controlled_fixture(Path(directory))
                    target = inputs["base_report"] if target_name == "base_report" else Path(directory) / "comparison.json"
                    original_stat, original_load, changed = Path.stat, reporter.load_base_report, False
                    def stat(path, *args, **kwargs):
                        actual = original_stat(path, *args, **kwargs)
                        values = {name: getattr(actual, name) for name in dir(actual) if name.startswith("st_")}
                        if path == target and changed:
                            values[field] += 1
                        return SimpleNamespace(**values)
                    def load(path, *args, **kwargs):
                        nonlocal changed
                        payload = original_load(path, *args, **kwargs)
                        if Path(path) == target:
                            changed = True
                        return payload
                    with patch.object(Path, "stat", new=stat), patch.object(reporter, "load_base_report", side_effect=load):
                        with self.assertRaisesRegex(ValueError, "during compute read/gate/hash"):
                            reporter.build_report(**inputs)

    def test_controlled_evidence_rejects_device_change_during_each_full_read(self):
        for key in ("full_science_approval", "full_controlled_report"):
            with self.subTest(evidence=key), tempfile.TemporaryDirectory() as directory:
                inputs, base, result = self.controlled_fixture(Path(directory))
                receipt = result["controlled_admission_receipt"]
                target = Path(receipt[key]["path"])
                sha, identity = observer.digest(inputs["experiment"]), base["comparison"]["execution_identity"]
                original_stat, original_load, changed = Path.stat, reporter.load_base_report, False
                def stat(path, *args, **kwargs):
                    actual = original_stat(path, *args, **kwargs)
                    values = {name: getattr(actual, name) for name in dir(actual) if name.startswith("st_")}
                    if Path(path) == target and changed:
                        values["st_dev"] += 1
                    return SimpleNamespace(**values)
                def load(path, *args, **kwargs):
                    nonlocal changed
                    payload = original_load(path, *args, **kwargs)
                    if Path(path) == target:
                        changed = True
                    return payload
                with patch.object(Path, "stat", new=stat), patch.object(reporter, "load_base_report", side_effect=load):
                    with self.assertRaisesRegex(ValueError, "during controlled compute read/gate/hash"):
                        reporter.read_controlled_evidence(result, sha, identity)
                self.assertTrue(changed)
                for evidence_key in ("full_science_approval", "full_controlled_report"):
                    evidence = receipt[evidence_key]
                    self.assertEqual(observer.digest(evidence["path"]), evidence["sha256"])
                    self.assertEqual(reporter.file_metadata(evidence["path"]), evidence["metadata"])

    def test_controlled_evidence_rejects_device_change_during_gate(self):
        for key in ("full_science_approval", "full_controlled_report"):
            with self.subTest(evidence=key), tempfile.TemporaryDirectory() as directory:
                inputs, base, result = self.controlled_fixture(Path(directory))
                receipt = result["controlled_admission_receipt"]
                target = Path(receipt[key]["path"])
                sha, identity = observer.digest(inputs["experiment"]), base["comparison"]["execution_identity"]
                original_stat, original_gate, changed = Path.stat, reporter.scientific_gate, False
                def stat(path, *args, **kwargs):
                    actual = original_stat(path, *args, **kwargs)
                    values = {name: getattr(actual, name) for name in dir(actual) if name.startswith("st_")}
                    if Path(path) == target and changed:
                        values["st_dev"] += 1
                    return SimpleNamespace(**values)
                def gate(*args, **kwargs):
                    nonlocal changed
                    value = original_gate(*args, **kwargs)
                    self.assertEqual(value, receipt["gate"])
                    self.assertTrue(value["paired_valid"])
                    changed = True
                    return value
                with patch.object(Path, "stat", new=stat), patch.object(reporter, "scientific_gate", side_effect=gate):
                    with self.assertRaisesRegex(ValueError, "during controlled compute read/gate/hash"):
                        reporter.read_controlled_evidence(result, sha, identity)
                self.assertTrue(changed)
                for evidence_key in ("full_science_approval", "full_controlled_report"):
                    evidence = receipt[evidence_key]
                    self.assertEqual(observer.digest(evidence["path"]), evidence["sha256"])
                    self.assertEqual(reporter.file_metadata(evidence["path"]), evidence["metadata"])

    def test_build_report_rejects_device_change_during_gate_and_hash(self):
        for phase in ("gate", "hash"):
            with self.subTest(phase=phase), tempfile.TemporaryDirectory() as directory:
                inputs, base, result = self.controlled_fixture(Path(directory))
                target = inputs["base_report"]
                original_stat, changed = Path.stat, False
                def stat(path, *args, **kwargs):
                    actual = original_stat(path, *args, **kwargs)
                    values = {name: getattr(actual, name) for name in dir(actual) if name.startswith("st_")}
                    if path == target and changed:
                        values["st_dev"] += 1
                    return SimpleNamespace(**values)
                function = reporter.scientific_gate if phase == "gate" else reporter.digest
                def during(*args, **kwargs):
                    nonlocal changed
                    value = function(*args, **kwargs)
                    if phase == "gate" or Path(args[0]) == target:
                        changed = True
                    return value
                with patch.object(Path, "stat", new=stat), \
                     patch.object(reporter, "scientific_gate" if phase == "gate" else "digest", side_effect=during):
                    with self.assertRaisesRegex(ValueError, "full evidence changed during compute"):
                        reporter.build_report(**inputs)


class ClusterJoins(unittest.TestCase):
    def test_full_compute_receipt_revalidation_and_login_metadata_only_guard(self):
        with tempfile.TemporaryDirectory() as directory:
            inputs = cluster_fixture(Path(directory))
            index = observer.read_json(inputs["observations_index"])
            supplement = observer.read_json(index["controlled_report"])
            sha = observer.digest(inputs["experiment"])
            identity = supplement["execution_identity"]
            with patch.object(reporter, "load_base_report", side_effect=AssertionError("no full login parse")), \
                 patch.object(reporter, "digest", side_effect=AssertionError("no full login hash")):
                reporter.require_controlled_receipt(supplement, sha, identity)
            complete = reporter.read_controlled_evidence(supplement, sha, identity)
            self.assertTrue(reporter.scientific_gate(complete, sha, complete["runs"])["paired_valid"])
            evidence = supplement["controlled_admission_receipt"]["full_science_approval"]["path"]
            with Path(evidence).open("a") as handle:
                handle.write(" ")
            with self.assertRaises(ValueError):
                reporter.require_controlled_receipt(supplement, sha, identity)

    def test_complete_six_arm_all_job_join_keeps_io_unknown_and_independent_memory(self):
        with tempfile.TemporaryDirectory() as directory:
            inputs = cluster_fixture(Path(directory))
            before = inputs["base_report"].read_bytes()
            result = reporter.build_cluster_report(**inputs)
            self.assertTrue(result["science_gate"]["valid"])
            self.assertTrue(result["sampled_resource_coverage_valid"], result["coverage_issues"])
            self.assertFalse(result["task7_complete"])
            self.assertEqual(result["global20_timeline"]["maximum_allocated_cpus"], 20)
            self.assertEqual(len(result["observation_records"]), 12)
            self.assertTrue(all(row["io_whole_arm_bytes"] is None for row in result["arms"]))
            self.assertEqual(before, inputs["base_report"].read_bytes())

    def test_every_ledger_job_missing_duplicate_or_clock_conflict_refuses_coverage(self):
        for change in ("missing", "duplicate", "clock", "wrong_script", "unknown_terminal"):
            with self.subTest(change=change), tempfile.TemporaryDirectory() as directory:
                inputs = cluster_fixture(Path(directory))
                index = observer.read_json(inputs["observations_index"])
                entry = index["arms"][1]["jobs"][1]
                if change == "missing":
                    Path(entry["stream"]).unlink()
                elif change == "duplicate":
                    index["arms"][1]["jobs"].append(entry)
                    inputs["observations_index"].write_text(json.dumps(index))
                elif change == "clock":
                    rows = [json.loads(line) for line in Path(entry["stream"]).read_text().splitlines()]
                    for row in rows:
                        if row["type"] == "frame":
                            row["epoch"] += 4
                            break
                    Path(entry["stream"]).write_text("".join(json.dumps(row) + "\n" for row in rows))
                elif change == "wrong_script":
                    rows = [json.loads(line) for line in Path(entry["stream"]).read_text().splitlines()]
                    ready = rows[0]
                    raw_path = Path(ready["allocation_record"])
                    raw = observer.read_json(raw_path)
                    raw["cmd"] = "/other/same-cpu-job.sh"
                    raw_path.write_text(json.dumps(raw))
                    ready["allocation_record_sha256"] = observer.digest(raw_path)
                    Path(entry["stream"]).write_text("".join(json.dumps(row) + "\n" for row in rows))
                else:
                    scheduler = observer.read_json(inputs["scheduler_index"])
                    raw_path = Path(scheduler["jobs"][0]["path"])
                    raw = observer.read_json(raw_path)
                    raw["state"] = "UNKNOWN"
                    raw_path.write_text(json.dumps(raw))
                result = reporter.build_cluster_report(**inputs)
                self.assertFalse(result["sampled_resource_coverage_valid"])
                self.assertFalse(result["task7_complete"])

    def test_same_pid_across_jobs_keeps_host_boot_identity_and_cpu_separate(self):
        with tempfile.TemporaryDirectory() as directory:
            inputs = cluster_fixture(Path(directory))
            result = reporter.build_cluster_report(**inputs)
            rows = result["observation_records"]
            self.assertTrue(all(row["last_seen_identity_count"] == 1 for row in rows))
            self.assertEqual(len(rows), 12)
            identities = [tuple(row["io_raw_last_seen_by_identity"][0]["identity"]) for row in rows]
            self.assertEqual(len(set(identities)), 12)
            self.assertTrue(all(row["last_seen_cpu_seconds_lower_bound"] == .01 for row in rows))

    def test_named_full_science_report_over8MiB_keeps_full_gate_and_ceiling(self):
        with tempfile.TemporaryDirectory() as directory:
            evidence = make_evidence(Path(directory))
            base = json.loads(evidence["base_report"].read_text())
            base["comparison"]["diagnostics"] = {"scientific_inventory": "x" * (observer.MAX_LINE + 1)}
            path = evidence["base_report"]
            path.write_text(json.dumps(base))
            with self.assertRaises(ValueError):
                observer.read_json(path)
            loaded = reporter.load_base_report(path)
            self.assertEqual(loaded["comparison"]["diagnostics"], base["comparison"]["diagnostics"])
            self.assertTrue(reporter.scientific_gate(loaded, observer.digest(evidence["experiment"]), loaded["runs"])["paired_valid"])
            with self.assertRaises(ValueError):
                reporter.load_base_report(path, max_bytes=observer.MAX_LINE)

    def test_global20_interval_union_and_overallocation_rejection(self):
        rows = [{"job_id": "1", "start": 0, "end": 5, "allocated_cpus": 1},
                {"job_id": "2", "start": 1, "end": 4, "allocated_cpus": 19},
                {"job_id": "3", "start": 5, "end": 8, "allocated_cpus": 20}]
        self.assertEqual(cluster.concurrency_timeline(rows)["maximum_allocated_cpus"], 20)
        self.assertEqual(reporter.interval_seconds(reporter.union_intervals([(0, 5), (1, 4), (5, 8)], 0, 8)), 8)
        rows[1]["allocated_cpus"] = 20
        with self.assertRaises(ValueError):
            cluster.concurrency_timeline(rows)

    def test_dependency_path_queue_and_missing_dependency(self):
        rows = [{"job_id": "a", "dependencies": [], "start": 1, "end": 4, "submitted": 0,
                 "role": "prepare"},
                {"job_id": "b", "dependencies": ["a"], "start": 6, "end": 8, "submitted": 4,
                 "role": "collect"}]
        got = reporter.scheduling_critical_path(rows, "b")
        self.assertEqual(got["chains"], [["a", "b"]])
        self.assertEqual(got["edges"][0]["dependency_wait_seconds"], 2)
        rows[1]["dependencies"] = ["absent"]
        with self.assertRaises(ValueError):
            reporter.scheduling_critical_path(rows, "b")

    def test_controlled_guard_requires_exact_experiment_and_three_pairs(self):
        with tempfile.TemporaryDirectory() as directory:
            evidence = make_evidence(Path(directory))
            report = json.loads(evidence["base_report"].read_text())
            cluster.require_controlled_pairs(report, observer.digest(evidence["experiment"]),
                                             report["comparison"]["execution_identity"])
            report["paired_comparisons"].pop()
            with self.assertRaises(ValueError):
                cluster.require_controlled_pairs(report, observer.digest(evidence["experiment"]),
                                                 report["comparison"]["execution_identity"])


if __name__ == "__main__":
    unittest.main()
