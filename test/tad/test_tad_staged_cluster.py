"""Fake Donau contract tests; these never submit real scheduler jobs."""
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import tad_staged_cluster as cluster


def job(job_id="100", cpus=20, *, state="SUCCEEDED", name="test", start="2026-10-12T03:17:50Z", end="2026-10-12T03:19:30Z", allocated=None):
    return {"jobId": job_id, "jobName": name, "state": state, "queue": "arm", "taskExecNodes": "agent-ARM-35",
        "createTime": "2026-10-12T03:17:46Z", "startTime": start, "endTime": end,
        "resGroups": [{"replica": 1, "resReq": {"cpu": cpus, "mem": 128},
            "resAlloc": {"cpu": allocated or cpus, "mem": 128}, "resLimit": {"mem": cpus * 5120},
            "nodeResUsages": [{"execNode": "agent-ARM-35", "memMax": 137}]}],
        "totalResUsage": {"userCpuTimeTotal": 3, "systemCpuTimeTotal": 9, "memMaxTotal": 100,
                          "wallclockDurationTotal": 100, "coreHours": cpus * 100}}


def reply(rows):
    return json.dumps({"code": "success", "data": {"successData": rows, "errorData": {}}})


class FakeDonau:
    def __init__(self):
        self.jobs = {}
        self.submits = []
        self.calls = []

    def __call__(self, command):
        self.calls.append(command)
        if command[0] == "djob":
            if len(command) == 2:
                return reply(list(self.jobs.values()))
            return reply([self.jobs[command[-1]]])
        assert command[0] == "dsub"
        self.submits.append(command)
        identifier = str(100 + len(self.submits))
        cpus = int(command[command.index("-R") + 1].split("=")[1])
        self.jobs[identifier] = job(identifier, cpus, state="PENDING", name=command[command.index("-n") + 1])
        return f"Job <{identifier}> submitted successfully.\n"


@pytest.fixture
def project(tmp_path, monkeypatch):
    monkeypatch.setattr(cluster, "REPO", tmp_path)
    return tmp_path


def controlled_receipt_fixture(experiment, approved):
    """Synthetic complete controlled evidence; exercise the real receipt gate."""
    import report_tad_resources as reporter
    sha = cluster.digest(experiment)
    identity = approved["execution_identity"]
    cluster.write_json(experiment.parent / "comparison.json", approved)
    runs = [{"arm": arm, "repeat": repeat} for arm, repeat in cluster.SEQUENCE]
    pairs = [{"repeat": repeat, "status": "EXACT_PASS", "persistent_coverage_complete": True,
              "experiment_sha256": sha, "execution_identity": identity} for repeat in (1, 2, 3)]
    full_report = {"comparison": approved, "runs": runs, "paired_comparisons": pairs,
                   "paired_valid": True, "performance_status": "VALID", "failures": []}
    full_path = experiment.parent / "controlled-full.json"
    cluster.write_json(full_path, full_report)
    gate = reporter.scientific_gate(full_report, sha, runs)
    assert gate["paired_valid"] and gate["all_three_pair_comparisons_valid"]
    receipt = {"schema_version": 1, "experiment_sha256": sha, "execution_identity": identity,
               "approved": approved, "gate": gate,
               "full_science_approval": reporter.bound_full_evidence(experiment.parent / "comparison.json"),
               "full_controlled_report": reporter.bound_full_evidence(full_path)}
    supplement = {"experiment_sha256": sha, "execution_identity": identity, "science_gate": gate,
                  "frozen_base_report": str(full_path.resolve()),
                  "frozen_base_report_sha256": receipt["full_controlled_report"]["sha256"],
                  "controlled_admission_receipt": receipt}
    report = experiment.parent / "controlled-resource.json"
    cluster.write_json(report, supplement)
    assert reporter.read_controlled_evidence(supplement, sha, identity) == full_report
    return report


def observation_project_fixture(project, monkeypatch):
    """Keep synthetic observer outputs in the same reviewed fake project."""
    import observe_tad_resources as observer
    monkeypatch.setattr(observer, "project_root", lambda: project)
    source = project / "scripts/observe_tad_resources.py"
    source.parent.mkdir(parents=True, exist_ok=True)
    source.write_bytes(Path(observer.__file__).read_bytes())


def test_real_schema_recomputes_core_hours_and_preserves_memory_semantics():
    record = cluster.resource_record(job(cpus=2, allocated=3), expected_cpus=2)
    assert record["requested_cpus"] == 2 and record["allocated_cpus"] == 3
    assert record["allocated_core_hours"] == pytest.approx(300 / 3600)
    assert record["raw_coreHours_uninterpreted"] == 200
    assert record["cpu_seconds"] == 12
    assert record["queue_seconds"] == 4
    assert record["mem_max_mb"] == 137
    assert record["reported_total_mem_max_mb"] == 100
    assert record["memory_requests_mb"] == [128]
    assert record["memory_limits_mb"] == [10240]


def test_controller_and_workers_share_twenty_cpu_budget():
    controller = cluster.resource_record(job("1", 1), role="controller")
    child = cluster.resource_record(job("2", 19), parent_job_id="1")
    assert cluster.concurrency_timeline([controller, child])["maximum_allocated_cpus"] == 20
    child["allocated_cpus"] = 20
    with pytest.raises(ValueError, match="exceeds"):
        cluster.concurrency_timeline([controller, child])


def test_back_to_back_reference_jobs_do_not_count_as_overlap():
    first = {"job_id": "1", "start": 10, "end": 20, "allocated_cpus": 20}
    second = {"job_id": "2", "start": 20, "end": 30, "allocated_cpus": 20}
    zero = {"job_id": "3", "start": 20, "end": 20, "allocated_cpus": 20}
    assert cluster.concurrency_timeline([first, second, zero])["maximum_allocated_cpus"] == 20


def test_submission_is_arm_append_log_and_reuses_live_identity(project):
    scheduler = FakeDonau()
    control, logs = project / "results/control", project / "logs/cluster"
    env = cluster.runtime_env(project / "tmp/runtime")
    command = ["python", "script.py", "--name", "spaces; literal $(text)"]
    identifier = cluster.submit_job(command, 20, control, logs, runner=scheduler, env=env)
    assert identifier == "101"
    assert cluster.submit_job(command, 20, control, logs, runner=scheduler, env=env) == identifier
    assert len(scheduler.submits) == 1
    submitted = scheduler.submits[0]
    assert submitted[submitted.index("-q") + 1] == "arm" and "-aa" in submitted
    assert submitted[submitted.index("-R") + 1] == "cpu=20"
    assert "%J" in submitted[submitted.index("-o") + 1]
    assert "-oo" not in submitted and "-nl" not in submitted
    wrapper = Path(submitted[submitted.index("-s") + 1]).read_text()
    assert "export LD_LIBRARY_PATH=" in wrapper and "export OPENBLAS_NUM_THREADS=1" in wrapper
    assert "'spaces; literal $(text)'" in wrapper


def test_unknown_existing_job_never_resubmits(project):
    scheduler = FakeDonau()
    control, logs = project / "results/control", project / "logs/cluster"
    env = cluster.runtime_env(project / "tmp/runtime")
    identifier = cluster.submit_job(["true"], 1, control, logs, runner=scheduler, env=env)
    scheduler.jobs[identifier]["state"] = "UNKNOWN"
    with pytest.raises(RuntimeError, match="unknown"):
        cluster.submit_job(["true"], 1, control, logs, runner=scheduler, env=env)
    assert len(scheduler.submits) == 1


def test_changed_command_or_resources_cannot_reuse_output_identity(project):
    scheduler = FakeDonau()
    control, logs = project / "results/control", project / "logs/cluster"
    env = cluster.runtime_env(project / "tmp/runtime")
    cluster.submit_job(["true"], 1, control, logs, runner=scheduler, env=env)
    with pytest.raises(ValueError, match="conflicts"):
        cluster.submit_job(["false"], 1, control, logs, runner=scheduler, env=env)
    with pytest.raises(ValueError, match="conflicts"):
        cluster.submit_job(["true"], 2, control, logs, runner=scheduler, env=env)
    assert len(scheduler.submits) == 1


def test_unparseable_submission_reply_preserves_intent_without_retry(project):
    scheduler = FakeDonau()
    def lost_reply(command):
        if command[0] == "dsub":
            return "unexpected acknowledgement"
        return scheduler(command)
    control, logs = project / "results/control", project / "logs/cluster"
    env = cluster.runtime_env(project / "tmp/runtime")
    with pytest.raises(RuntimeError, match="unparseable"):
        cluster.submit_job(["true"], 1, control, logs, runner=lost_reply, env=env)
    with pytest.raises(RuntimeError, match="no confirmed ID"):
        cluster.submit_job(["true"], 1, control, logs, runner=scheduler, env=env)


def test_polling_unknown_state_fails_closed_without_submit():
    calls = []
    def unknown(command):
        calls.append(command)
        return reply([job(state="UNKNOWN")])
    with pytest.raises(RuntimeError, match="no replacement"):
        cluster.wait_for_job("100", runner=unknown, sleep=lambda _: None)
    assert len(calls) == 3 and all(command[0] == "djob" for command in calls)


def test_cluster_argv_has_controller_one_and_stage_budget_nineteen(project):
    manifest = project / "results/input.json"
    manifest.parent.mkdir()
    output = project / "results/N1"
    manifest.write_text(json.dumps({"run_root": str(output), "workflow_python": "/owned/workflow/python",
                                    "science_python": "/owned/science/python"}))
    command = cluster.candidate_argv(manifest, output, "cluster")
    assert command[0] == "/owned/workflow/python"
    assert command[command.index("--cores") + 1] == "19"
    assert command[command.index("--local-cores") + 1] == "1"
    assert command[command.index("--resources") + 1] == "tad_cpu=19"
    assert command[command.index("--executor") + 1] == "cluster-generic"
    assert "science_python=/owned/science/python" in command
    assert "{threads}" in command[command.index("--cluster-generic-submit-cmd") + 1]
    assert command[command.index("--scheduler") + 1] == "greedy"


def test_resume_arguments_force_only_specific_producers(project):
    manifest = project / "results/input.json"
    manifest.parent.mkdir()
    output = project / "results/N1"
    manifest.write_text(json.dumps({"run_root": str(output)}))
    target = str(output / "build/A06-0000/manifest.json")
    resume = {"nonce": "fresh-launch", "force_targets": [target]}
    command = cluster.candidate_argv(manifest, output, "cluster", output / "resume.json", resume)
    assert "resume_nonce=fresh-launch" in command
    assert command[command.index("--forcerun") + 1:] == [target]
    assert "--forceall" not in command and "tad_build_windows" not in command


def test_launcher_preflight_uses_science_interpreter_before_workflow(project, monkeypatch):
    manifest = project / "results/input.json"
    manifest.parent.mkdir()
    output = project / "results/N1"
    manifest.write_text(json.dumps({"run_root": str(output), "science_python": "/owned/science/python",
        "workflow_python": "/owned/workflow/python", "validation_trace": False}))
    monkeypatch.setattr(cluster.platform, "node", lambda: "agent-ARM-test")
    calls = []
    resume = {"nonce": "fresh", "force_targets": [str(output / "collect/manifest.json")],
              "reasons": [], "preflight_seconds": 0.1}
    def fake_run(command, **kwargs):
        calls.append((command, kwargs))
        return SimpleNamespace(stdout=json.dumps(resume))
    monkeypatch.setattr(cluster.subprocess, "run", fake_run)
    cluster.launch(SimpleNamespace(manifest=manifest, output=output, mode="paired"))
    assert len(calls) == 2
    assert calls[0][0][0] == "/owned/science/python"
    assert calls[0][0][calls[0][0].index("--stage") + 1] == "resume-check"
    assert calls[1][0][0] == "/owned/workflow/python" and "--forcerun" in calls[1][0]
    assert calls[1][1]["env"]["TAD_RESUME_NONCE"] == "fresh"
    assert "export TAD_RESUME_NONCE=fresh" in cluster.shell_script(["true"], calls[1][1]["env"])


def test_worker_rejects_nested_cpu_expansion_before_submitting(project, monkeypatch):
    path = project / "results/job.sh"
    path.parent.mkdir()
    path.write_text('# properties = ' + json.dumps({"threads": 4, "resources": {"tad_cpu": 4},
        "rule": "tad_build", "output": [str(project / "results/build/manifest.json")]}) + '\ntrue\n')
    monkeypatch.setenv("TAD_CLUSTER_LOG_DIR", str(project / "logs/workers"))
    with pytest.raises(ValueError, match="exactly match"):
        cluster.submit_worker(SimpleNamespace(cpus=8, rule="tad_build", jobscript=str(path)))


def test_worker_exports_environment_before_existing_submit_adapter(project, monkeypatch):
    observation_project_fixture(project, monkeypatch)
    path = project / "results/job.sh"
    path.parent.mkdir()
    path.write_text('# properties = ' + json.dumps({"threads": 4, "resources": {"tad_cpu": 4},
        "rule": "tad_build_windows", "output": [str(project / "results/build/manifest.json")]}) + '\ntrue\n')
    logs = project / "logs/workers"
    monkeypatch.setenv("TAD_CLUSTER_LOG_DIR", str(logs))
    experiment = project / "results/experiment/experiment.json"
    cluster.write_json(experiment, {"workflow_python": "/owned/workflow/python"})
    clone = project / "results/experiment/N1.manifest.json"
    cluster.write_json(clone, {"run_root": str(project / "results/N1")})
    control = project / "results/experiment/cluster-control/N1"
    _, parent = cluster.prepare_root_observation(experiment, clone, "N", 1, 1,
        ["unchanged-controller"], control, logs, {})
    wrapper = Path(parent["wrapper"])
    wrapper.parent.mkdir(parents=True, exist_ok=True)
    wrapper.write_text(cluster.shell_script(["unchanged-controller"], {}))
    cluster.bind_observation(parent, "800")
    observed = []
    def adapter(command, **kwargs):
        observed.append((command, kwargs))
        (logs / "submissions.tsv").write_text("\t".join(("901", "4", "tad_build_windows", command[3])) + "\n")
        return SimpleNamespace(stdout="901\n")
    monkeypatch.setattr(cluster.subprocess, "run", adapter)
    cluster.submit_worker(SimpleNamespace(cpus=4, rule="tad_build_windows", jobscript=str(path)))
    command, kwargs = observed[0]
    assert len(observed) == 1
    assert command[:3] == [str(project / "config/dsub_submit_tad.sh"), "4", "tad_build_windows"]
    wrapper = Path(command[3]).read_text()
    assert json.loads(next(line.split(" = ", 1)[1] for line in wrapper.splitlines()
                          if line.startswith("# properties = ")))["output"] == [str(project / "results/build/manifest.json")]
    assert "export LD_LIBRARY_PATH=" in wrapper
    assert "export PYTHONNOUSERSITE=1" in wrapper
    assert kwargs["env"]["OPENBLAS_NUM_THREADS"] == "1"
    entry = cluster.read_json(logs / "worker-index-901.json")
    descriptor = cluster.read_json(entry["descriptor"])
    assert descriptor["parent_job_id"] == "800" and descriptor["requested_cpus"] == 4
    assert Path(descriptor["jobscript"]).read_bytes() == path.read_bytes()
    assert descriptor["child_argv"] == ["bash", descriptor["jobscript"]]
    assert cluster.read_json(entry["binding"])["job_id"] == "901"


def test_allocated_orchestrator_is_rejected_before_submission(monkeypatch):
    monkeypatch.setattr(cluster.platform, "node", lambda: "agent-ARM-35")
    with pytest.raises(RuntimeError, match="plus R20"):
        cluster.orchestrate(SimpleNamespace())


def test_reference_cluster_wrapper_cannot_change_approved_interpreter(project):
    manifest = {"science_python": "/owned/science/python", "workflow_python": "/owned/workflow/python"}
    reference = cluster.cluster_arm_command(manifest, "manifest.json", "output", "R")
    assert reference[:3] == ["/owned/science/python", str(project / "scripts/benchmark_3dnetmod_staged.py"), "reference"]
    manifest["reference_cluster_command"] = ["/different/python", "arbitrary-script.py"]
    with pytest.raises(ValueError, match="canonical reviewed R"):
        cluster.cluster_arm_command(manifest, "manifest.json", "output", "R")


def test_submit_lock_is_nonblocking_and_has_monotonic_deadline(monkeypatch):
    flags, sleeps = [], []
    def busy_lock(handle, flag):
        flags.append(flag)
        raise BlockingIOError("another submitter owns the lock")
    monkeypatch.setattr(cluster.fcntl, "flock", busy_lock)
    clock = iter([0., 0., 30.])
    with pytest.raises(TimeoutError, match="bounded wait"):
        cluster.acquire_submit_lock(object(), monotonic=lambda: next(clock), sleep=sleeps.append)
    assert len(flags) == 2 and all(flag & cluster.fcntl.LOCK_NB for flag in flags)
    assert sleeps == [.05]


def test_busy_submission_lock_cannot_reach_scheduler(project, monkeypatch):
    scheduler = FakeDonau()
    def busy_lock(*args):
        raise BlockingIOError("busy")
    monkeypatch.setattr(cluster.fcntl, "flock", busy_lock)
    with pytest.raises(TimeoutError):
        cluster.submit_job(["true"], 1, project / "results/control", project / "logs/cluster",
            runner=scheduler, env=cluster.runtime_env(project / "tmp/runtime"), lock_timeout=0)
    assert scheduler.calls == []


def test_fresh_compute_preflight_failure_stops_before_timed_arm(project, monkeypatch):
    experiment = project / "results/experiment/experiment.json"
    experiment.parent.mkdir(parents=True)
    template = [str(project / "scripts/run_tad_staged_benchmark.sh"), "{mode}", "{manifest}", "{output}"]
    manifest = {"science_python": "/owned/science/python", "workflow_python": "/owned/workflow/python",
                "candidate_command": template}
    cluster.write_json(experiment, manifest)
    cluster.write_json(experiment.parent / "comparison.json", {"status": "EXACT_PASS", "instrumentation_complete": True,
        "experiment_sha256": cluster.digest(experiment), "execution_identity": {"scientific_template": template}})
    controlled_report = controlled_receipt_fixture(experiment, cluster.read_json(experiment.parent / "comparison.json"))
    monkeypatch.setattr(cluster.platform, "node", lambda: "cli-ARM-01")
    monkeypatch.setattr(cluster, "static_preflight", lambda _: None)
    submissions = []
    def submit(command, cpus, control, logs, **kwargs):
        submissions.append((command, cpus, control))
        return "901"
    def failed_preflight(*args, **kwargs):
        raise RuntimeError("preflight identity changed")
    monkeypatch.setattr(cluster, "submit_job", submit)
    monkeypatch.setattr(cluster, "wait_for_job", failed_preflight)
    with pytest.raises(RuntimeError, match="preflight identity"):
        cluster.orchestrate(SimpleNamespace(experiment=experiment, controlled_report=controlled_report, poll_seconds=1, timeout_seconds=60))
    assert len(submissions) == 1 and submissions[0][1] == 1
    assert "preflight" in submissions[0][0] and "reference" not in submissions[0][0]
    first_control = submissions[0][2]
    with pytest.raises(RuntimeError, match="preflight identity"):
        cluster.orchestrate(SimpleNamespace(experiment=experiment, controlled_report=controlled_report, poll_seconds=1, timeout_seconds=60))
    assert submissions[1][2] != first_control  # A fresh check cannot reuse cached attestation.
    assert all(cpus == 1 for _, cpus, _ in submissions)


def test_preflight_allocation_finishes_before_full_reference_and_staged_jobs():
    jobs = [{"job_id": "preflight", "allocated_cpus": 1, "start": 0, "end": 2},
            {"job_id": "reference", "allocated_cpus": 20, "start": 2, "end": 5},
            {"job_id": "next-preflight", "allocated_cpus": 1, "start": 5, "end": 6},
            {"job_id": "controller", "allocated_cpus": 1, "start": 6, "end": 10},
            {"job_id": "worker", "allocated_cpus": 19, "start": 7, "end": 9}]
    assert cluster.concurrency_timeline(jobs)["maximum_allocated_cpus"] == 20


def test_prior_unresolved_preflight_must_be_observed_before_replacement(project, monkeypatch):
    control = project / "results/cluster-control"
    cluster.write_json(control / "preflight-R1-old/job.json", {"job_id": "previous"})
    observed = []
    def unknown(identifier, **kwargs):
        observed.append(identifier)
        raise RuntimeError("unknown prior job; no replacement")
    monkeypatch.setattr(cluster, "wait_for_job", unknown)
    with pytest.raises(RuntimeError, match="no replacement"):
        cluster.observe_prior_jobs(control)
    assert observed == ["previous"]


def test_lost_prior_root_submission_blocks_fresh_preflight(project, monkeypatch):
    control = project / "results/cluster-control"
    cluster.write_json(control / "R1/submission-intent.json", {"job_name": "lost-reference", "task_hash": "original"})
    monkeypatch.setattr(cluster, "run_text", lambda _: reply([]))
    with pytest.raises(RuntimeError, match="no replacement"):
        cluster.observe_prior_jobs(control)


def test_second_orchestrator_cannot_overlap_fresh_preflight_with_reference(project, monkeypatch):
    monkeypatch.setattr(cluster.platform, "node", lambda: "cli-ARM-01")
    def busy(*args):
        raise BlockingIOError("another cluster controller is active")
    monkeypatch.setattr(cluster.fcntl, "flock", busy)
    called = []
    monkeypatch.setattr(cluster, "_orchestrate_locked", lambda args: called.append(args))
    with pytest.raises(TimeoutError):
        cluster.orchestrate(SimpleNamespace())
    assert called == []


@pytest.mark.parametrize("fixture_name", ["actual-empty-listing", "actual-bootstrap-detail"],
                         ids=["actual-empty-listing", "actual-bootstrap-detail"])
def test_actual_donau_envelopes_reach_submission_and_production_audit(project, monkeypatch, fixture_name):
    """Authentic CLI envelopes are inputs, not proof of scientific execution."""
    import tad_staged_production as production
    raw = (Path(__file__).parent / "fixtures/actualDonau" / (fixture_name + ".json")).read_text()
    payload = json.loads(raw)
    expected = [] if fixture_name == "actual-empty-listing" else payload["data"]["successData"]
    rows = cluster.jobs_from_reply(payload)
    assert rows == expected
    if fixture_name == "actual-bootstrap-detail":
        assert len(rows) == 1 and rows[0]["jobId"] == "40530215"
        assert rows[0]["jobName"] == "task9_ctrl_lifecycle_bootstrap_20261013_v2"
        detail_calls = []
        def detail(command):
            detail_calls.append(command)
            return raw
        assert cluster.query_job("40530215", runner=detail) == rows[0]
        assert detail_calls == [["djob", "-J", "-ll", "40530215"]]
        with pytest.raises(ValueError, match="missing or duplicate"):
            cluster.query_job("40530216", runner=detail)
    scheduler = FakeDonau()
    def runner(command):
        return raw if command == ["djob", "-J"] else scheduler(command)
    monkeypatch.setattr(production, "recorded_jobs", lambda launch: ({}, [], set()))
    assert production.audit({}, runner=runner) == {
        "jobs": {}, "live": {}, "reserved_cpus": 0, "unresolved": [], "orphans": {}}
    identifier = cluster.submit_job(["true"], 1, project / "tmp/actual-envelope-control",
                                    project / "logs/actual-envelope", runner=runner)
    assert identifier == "101" and len(scheduler.submits) == 1
    assert cluster.jobs_from_reply({"code": "success", "data": {"successData": []}}) == []
    malformed = [None, [], {}, {"code": "failed", "data": []},
                 {"code": "success"}, {"code": "success", "data": None},
                 {"code": "success", "data": "[]"},
                 {"code": "success", "data": [None]},
                 {"code": "success", "data": [{}, []]},
                 {"code": "success", "data": [], "errorData": {"error": "denied"}},
                 {"code": "success", "data": [], "errorData": None},
                 {"code": "success", "data": [], "errorData": False},
                 {"code": "success", "data": [], "errorData": ""},
                 {"code": "success", "data": {"successData": [], "errorData": {"error": "denied"}}},
                 {"code": "success", "data": {"successData": [], "errorData": ["denied"]}},
                 {"code": "success", "data": {"successData": [], "errorData": None}},
                 {"code": "success", "data": {"successData": [], "errorData": False}},
                 {"code": "success", "data": {"successData": [], "errorData": ""}},
                 {"code": "success", "data": {"successData": {}, "errorData": {}}},
                 {"code": "success", "data": {"successData": [None], "errorData": {}}}]
    for invalid in malformed:
        with pytest.raises(ValueError):
            cluster.jobs_from_reply(invalid)


def test_actual_donau_live_terminal_packet_stream_is_complete_and_fail_closed(project, monkeypatch):
    """The unmodified mixed live/history CLI stdout contains two JSON packets."""
    import tad_staged_production as production
    raw = (Path(__file__).parent / "fixtures/actualDonau/actual-live-terminal-stream.txt").read_text()
    decoder = json.JSONDecoder()
    first, end = decoder.raw_decode(raw)
    second, end = decoder.raw_decode(raw, end + len(raw[end:]) - len(raw[end:].lstrip()))
    assert raw[end:].strip() == "" and first["requestId"] == second["requestId"]
    expected = first["data"]["successData"] + second["data"]["successData"]
    assert [(row["jobId"], row["state"]) for row in expected] == [
        ("40531224", "RUNNING"), ("40531223", "RUNNING"), ("40531225", "SUCCEEDED")]
    assert cluster.jobs_from_reply(raw) == expected
    assert cluster.jobs_from_reply(first) == first["data"]["successData"]
    assert cluster.jobs_from_reply(json.dumps(second)) == second["data"]["successData"]
    calls = []
    def detail(command):
        calls.append(command)
        return raw
    assert cluster.query_job("40531225", runner=detail) == expected[2]
    assert calls == [["djob", "-J", "-ll", "40531225"]]
    with pytest.raises(ValueError, match="missing or duplicate"):
        cluster.query_job("40531225", runner=lambda command: raw + json.dumps(second))
    scheduler = FakeDonau()
    def runner(command):
        return raw if command[0] == "djob" else scheduler(command)
    monkeypatch.setattr(production, "recorded_jobs", lambda launch: ({}, [], set()))
    assert production.audit({}, runner=runner) == {
        "jobs": {}, "live": {}, "reserved_cpus": 0, "unresolved": [], "orphans": {}}
    identifier = cluster.submit_job(["true"], 1, project / "tmp/actual-stream-control",
                                    project / "logs/actual-stream", runner=runner)
    assert identifier == "101" and len(scheduler.submits) == 1
    valid = json.dumps(first)
    malformed = ["", " \t\r\n", raw[:-3], raw + "trailing text", raw + "{}", raw + "\u00a0",
                 valid + " {", valid + " null", valid + " []", valid + " true",
                 valid + ' {"code":"failed","data":[]}',
                 valid + ' {"code":"success","data":[],"errorData":{"denied":true}}',
                 valid + ' {"code":"success","data":{"successData":[],"errorData":["denied"]}}',
                 valid + ' {"code":"success","data":[],"errorData":null}',
                 valid + ' {"code":"success","data":{"successData":[null]}}',
                 valid + json.dumps(json.dumps(second)), json.dumps(raw)]
    for index, invalid in enumerate(malformed):
        with pytest.raises(ValueError):
            cluster.jobs_from_reply(invalid)
        blocked = FakeDonau()
        def invalid_runner(command):
            return invalid if command[0] == "djob" else blocked(command)
        control = project / "tmp" / ("invalid-stream-" + str(index))
        with pytest.raises(ValueError):
            cluster.submit_job(["true"], 1, control, project / "logs/invalid-stream", runner=invalid_runner)
        with pytest.raises(ValueError):
            production.audit({}, runner=invalid_runner)
        assert blocked.submits == [] and not (control / "submission-intent.json").exists()
        assert not (control / "job.json").exists()
    intent = project / "tmp/prior-stream/preflight-primary/submission-intent.json"
    cluster.write_json(intent, {"job_name": expected[2]["jobName"], "task_hash": "primary-stream"})
    monkeypatch.setattr(cluster, "run_text", lambda command: raw)
    monkeypatch.setattr(cluster, "wait_for_job", lambda identifier, **kwargs: expected[2])
    recovered = cluster.observe_prior_jobs(intent.parent.parent)
    assert len(recovered) == 1 and recovered[0]["job_id"] == "40531225"
    assert recovered[0]["raw_scheduler"] == expected[2]
    assert cluster.read_json(intent.parent / "job.json")["job_id"] == "40531225"


def cost_record(role, cpu_seconds, wall_seconds=0.0, queue_seconds=0.0):
    return {"role": role, "cpu_seconds": cpu_seconds, "wall_seconds": wall_seconds, "queue_seconds": queue_seconds}


def test_controller_cpu_is_reported_separately_from_worker_cpu():
    jobs = [
        {"role": "controller", "cpu_seconds": 12.0, "wall_seconds": 100.0, "queue_seconds": 5.0},
        {"role": "gps-mmcp", "cpu_seconds": 300.0, "wall_seconds": 50.0, "queue_seconds": 1.0},
    ]
    summary = cluster.summarize_costs(jobs)
    assert summary["controller_cpu_seconds"] == 12.0
    assert summary["worker_cpu_seconds"] == 300.0
    assert summary["cpu_seconds"] == 300.0
    assert summary["queue_seconds_total"] == 6.0


def test_cpu_seconds_excludes_the_controller():
    # Existing readers use `cpu_seconds`; it must stay the worker sum, not the total.
    jobs = [cost_record("controller", 1000.), cost_record("reference", 7.),
            cost_record("preflight", 2.), cost_record("validation", 3.)]
    summary = cluster.summarize_costs(jobs)
    assert summary["cpu_seconds"] == 12.
    assert summary["cpu_seconds"] != sum(job["cpu_seconds"] for job in jobs)
    assert summary["cpu_seconds_by_role"] == {"controller": 1000., "reference": 7., "preflight": 2., "validation": 3.}


def test_queue_seconds_total_sums_across_roles():
    jobs = [cost_record("controller", 1., queue_seconds=4.5), cost_record("hsvm", 1., queue_seconds=0.5),
            cost_record("collect", 1., queue_seconds=10.)]
    assert cluster.summarize_costs(jobs)["queue_seconds_total"] == 15.


def test_empty_or_controller_only_cost_summary_does_not_raise():
    empty = cluster.summarize_costs([])
    assert empty["cpu_seconds"] == empty["worker_cpu_seconds"] == empty["controller_cpu_seconds"] == 0.
    assert empty["controller_wall_seconds"] == empty["queue_seconds_total"] == 0.
    for key in ("controller_cpu_seconds", "worker_cpu_seconds", "cpu_seconds",
                "controller_wall_seconds", "queue_seconds_total"):
        assert isinstance(empty[key], float), key
    only = cluster.summarize_costs([cost_record("controller", 12., wall_seconds=100.)])
    assert only["controller_cpu_seconds"] == 12. and only["worker_cpu_seconds"] == 0. and only["cpu_seconds"] == 0.
    assert only["controller_wall_seconds"] == 100.


def test_observed_wall_seconds_falls_back_through_present_none_fields():
    assert cluster.observed_wall_seconds({}) == 0.
    assert cluster.observed_wall_seconds({"scheduler_wallclock_seconds": None}) == 0.
    assert cluster.observed_wall_seconds({"wall_seconds": None, "start": 5, "end": 9}) == 4.
    assert cluster.observed_wall_seconds({"start": None, "end": 9, "scheduler_wallclock_seconds": 7}) == 7.


def test_collect_arm_resources_summary_splits_controller_without_touching_siblings(tmp_path, monkeypatch):
    logs = tmp_path / "logs"
    logs.mkdir()
    wrapper = tmp_path / "wrapper-700.sh"
    wrapper.write_text("true\n")
    (logs / "submissions.tsv").write_text(f"700\t2\tgps-mmcp\t{wrapper}\n")
    scheduler_root = job("600", 1)
    # The raw usage field disagrees with the timestamps on purpose: only the
    # start/end branch is allowed to answer here, so a swap with the fallback fails.
    scheduler_root["totalResUsage"]["wallclockDurationTotal"] = 999
    root = cluster.resource_record(scheduler_root, role="controller", expected_cpus=1)
    worker = cluster.resource_record(job("700", 2), parent_job_id="600", role="gps-mmcp", expected_cpus=2)
    entry = {"job_id": "700", "descriptor": str(tmp_path / "d.json"), "binding": str(tmp_path / "b.json")}
    cluster.write_json(logs / "root-index-600.json", entry)
    cluster.write_json(logs / "worker-index-700.json", entry)
    cluster.write_json(entry["descriptor"], {"requested_cpus": 2, "rule": "gps-mmcp", "inputs": []})
    cluster.write_json(entry["binding"], {"submitted_wrapper": str(wrapper),
                                          "submitted_wrapper_sha256": cluster.digest(wrapper)})
    monkeypatch.setattr(cluster, "wait_for_job", lambda identifier, **kwargs: worker["raw_scheduler"])
    resources = cluster.collect_arm_resources("N", 1, root["raw_scheduler"], logs)
    assert resources["controller_cpu_seconds"] == root["cpu_seconds"] == 12
    assert resources["worker_cpu_seconds"] == worker["cpu_seconds"] == 12
    assert resources["cpu_seconds"] == worker["cpu_seconds"]
    assert root["scheduler_wallclock_seconds"] == 999
    assert resources["controller_wall_seconds"] == root["end"] - root["start"] == 100
    assert resources["queue_seconds_total"] == root["queue_seconds"] + worker["queue_seconds"]
    for key in ("jobs", "observations", "timeline", "first_submission", "all_targets_finished",
                "peak_job_mem_max_mb", "submission_ledger", "schema_version", "arm", "repeat",
                "root_job_id", "controller_location", "mem_unit"):
        assert key in resources
