"""Production control contracts. Execute only in an approved compute test job.

Scheduler fixtures never call real dsub; success here is not scientific acceptance.
"""
import fcntl
import getpass
import json
import os
from pathlib import Path
import sys
import threading
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import tad_staged_cluster as cluster
import tad_staged_production as production
import tad_staged_public as public
from test_tad_staged_cluster import job, reply


@pytest.fixture
def launch(tmp_path, monkeypatch):
    monkeypatch.setattr(cluster, "REPO", tmp_path)
    directory, logs = tmp_path / "tmp/launch", tmp_path / "logs/launch"
    directory.mkdir(parents=True)
    logs.mkdir(parents=True)
    lock_path, receipt = production.lease_paths()
    lock = lock_path.open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    section = dict(root=str(tmp_path / "results/staged"), run_keys=list(production.KEYS), launch_nonce="test-nonce",
                   controller_lease=dict(receipt=str(receipt), lock=str(lock_path), nonce="test-nonce"),
                   production_config=str(directory / "science.json"))
    value = dict(directory=str(directory), logs=str(logs), root=section["root"], section=section,
                 workflow_python=sys.executable, science_python=sys.executable, expected_runtime="fixture only", sources={})
    production.immutable(directory / "launch.json", value)
    cluster.write_json(receipt, dict(nonce="test-nonce", project=str(tmp_path), state="active", controller_cpus=1, worker_cpus=19,
                                   uid=os.getuid(), directory=str(directory), launch_sha256=cluster.digest(directory / "launch.json")))
    monkeypatch.setenv("TAD_LAUNCH_NONCE", "test-nonce")
    monkeypatch.setenv("TAD_PRODUCTION_LAUNCH", str(directory / "launch.json"))
    monkeypatch.setenv("TAD_CLUSTER_LOG_DIR", str(logs))
    yield value, lock
    lock.close()


def scheduler_row(launch, identifier, cpus, state="RUNNING"):
    row = job(identifier, cpus, state=state, name="tad_fixture_" + identifier)
    row.update(user=getpass.getuser(), execPath=str(cluster.REPO), cmd=str(Path(launch["directory"]) / "controller/job.sh"))
    return row


def scheduler(rows):
    def run(argv):
        assert argv[0] == "djob", "fixture forbids actual submission"
        return reply(rows if len(argv) == 2 else [row for row in rows if row["jobId"] == argv[-1]])
    return run


def record_controller(launch, identifier="100"):
    cluster.write_json(Path(launch["directory"]) / "controller/job.json", dict(job_id=identifier, job_name="tad_fixture_" + identifier))


@pytest.mark.parametrize("keys", [[], ["H1394/raw/4kb"] * 2, ["H1395/raw/4kb"], ["H1394/raw/10kb"], ["../raw/4kb"]])
def test_only_authorized_explicit_keys(keys):
    with pytest.raises(ValueError, match="explicit H1394"):
        production.select_keys(keys)
    assert production.select_keys(["H1394/raw/4kb"]) == ["H1394/raw/4kb"]


def test_lifetime_lock_nonce_and_dag_guard_are_real(launch, monkeypatch):
    value, lock = launch
    production.require_lease(value)
    monkeypatch.setenv("TAD_LAUNCH_NONCE", "wrong")
    with pytest.raises(ValueError, match="nonce"):
        production.require_lease(value)
    monkeypatch.setenv("TAD_LAUNCH_NONCE", "test-nonce")
    fcntl.flock(lock, fcntl.LOCK_UN)
    with pytest.raises(ValueError, match="not held"):
        production.require_lease(value)


def test_duplicate_launch_refuses_before_any_submission(launch, monkeypatch):
    value, _ = launch
    config = cluster.REPO / "config.yaml"
    config.write_text("tad: {}\n")
    def forbidden(*args, **kwargs):
        pytest.fail("dsub reached before lifetime lock admission")
    monkeypatch.setattr(cluster, "submit_job", forbidden)
    args = SimpleNamespace(run_keys=["H1394/raw/4kb"], config=config, launch_dir=cluster.REPO / "tmp/other",
                           root=Path(value["root"]), logs=cluster.REPO / "logs/other", poll_seconds=1, expected_runtime="fixture")
    with pytest.raises(TimeoutError, match="lock unavailable"):
        production.run(args)


@pytest.mark.parametrize("evidence", ["controller-intent", "adapter-intent", "worker-intent", "live-orphan"])
def test_unknown_intents_and_live_orphan_never_prove_release(launch, evidence):
    value, _ = launch
    directory, logs = Path(value["directory"]), Path(value["logs"])
    rows = []
    if evidence == "controller-intent":
        cluster.write_json(directory / "controller/submission-intent.json", {"job_name": "unknown"})
    elif evidence == "adapter-intent":
        cluster.write_json(logs / "rule.job", {"name": "unknown", "status": "submission-intent"})
    elif evidence == "worker-intent":
        cluster.write_json(logs / "production-intent-id.json", {"wrapper": "retained"})
    else:
        rows = [scheduler_row(value, "900", 19)]
    assert production.audit(value, scheduler(rows))["unresolved"]


def test_failed_parent_keeps_live_worker_and_marker_without_ledger(launch):
    value, _ = launch
    record_controller(value)
    (Path(value["logs"]) / "rule.job").write_text("101 19 " + "a" * 64 + "\n")
    rows = [scheduler_row(value, "100", 1, "FAILED"), scheduler_row(value, "101", 19)]
    state = production.audit(value, scheduler(rows))
    assert list(state["live"]) == ["101"] and state["reserved_cpus"] == 19
    rows[1]["state"] = "FAILED"
    assert not production.audit(value, scheduler(rows))["live"]


def test_real_requested_and_allocated_cap(launch):
    value, _ = launch
    record_controller(value)
    (Path(value["logs"]) / "rule.job").write_text("101 19 " + "a" * 64 + "\n")
    rows = [scheduler_row(value, "100", 1), scheduler_row(value, "101", 19)]
    assert production.audit(value, scheduler(rows))["reserved_cpus"] == 20
    rows[1]["resGroups"][0]["resAlloc"]["cpu"] = 20
    with pytest.raises(ValueError, match="allocation differs"):
        production.audit(value, scheduler(rows))


def test_drain_waits_through_query_error_and_failed_parent(launch, monkeypatch):
    value, _ = launch
    observations = iter([ValueError("scheduler unavailable"), dict(jobs={"1": {"state": "FAILED"}}, live={"2": {}}, unresolved=[], reserved_cpus=1),
                         dict(jobs={"1": {"state": "FAILED"}, "2": {"state": "FAILED"}}, live={}, unresolved=[], reserved_cpus=0)])
    def audit(_):
        event = next(observations)
        if isinstance(event, Exception):
            raise event
        return event
    def pause(_):
        # The external lease must remain held throughout failures and child drain.
        production.require_lease(value)
        assert not (Path(value["directory"]) / "release.json").exists()
    monkeypatch.setattr(production, "audit", audit)
    monkeypatch.setattr(production.time, "sleep", pause)
    production.drain(value, 1)
    assert (Path(value["directory"]) / "release.json").exists()
    assert (Path(value["directory"]) / "audit-error.json").exists()


def test_two_phase_argv_has_selected_targets_single_force_union_and_exact_quota(launch):
    value, _ = launch
    from tad_staged_config import force_targets_applied, check_worker_budget
    config = Path(value["section"]["production_config"])
    production.immutable(config, {"tad": {"method": "staged"}})
    before = config.read_bytes(), config.stat().st_mtime_ns
    targets = [str(Path(value["root"]) / "H1394/raw/4kb/input/manifest.json")]
    for phase in ("preparation", "science"):
        invocation = production.immutable(Path(value["directory"]) / ("invoke-" + phase + ".json"), {"tad_staged": dict(value["section"], phase=phase)})
        command = production.phase_argv(value, invocation, targets, ["/repair/one", "/repair/two", "/repair/one"])
        assert "tads_all" not in command and command[3:4] == targets
        assert command[command.index("--cores") + 1] == "19"
        assert "tad_staged_global_scale=19" in command and "tad_staged_global_scale:tad_cpu=19" in command
        assert command.count("--forcerun") == 1
        check_worker_budget(command)
        force_targets_applied({"force_targets": ["/repair/one", "/repair/two"]}, command)
    assert (config.read_bytes(), config.stat().st_mtime_ns) == before


def test_production_worker_uses_existing_adapter_snapshot_and_nonce(launch, monkeypatch, capsys):
    value, _ = launch
    record_controller(value)
    row = scheduler_row(value, "100", 1)
    monkeypatch.setattr(production, "audit", lambda _: dict(jobs={"100": row}, live={"100": row}, reserved_cpus=1, unresolved=[]))
    script = cluster.REPO / "tmp/job.sh"
    output = str(cluster.REPO / "results/scale.json")
    props = dict(rule="tad_staged_global_scale", threads=19, resources={"tad_cpu": 19}, input=["original.mcool"], output=[output], wildcards={"resolution_label": "4kb"})
    script.write_text("#!/bin/bash\n# properties = " + json.dumps(props) + "\ntrue\n")
    def adapter(command, **kwargs):
        assert Path(command[0]).name == "dsub_submit_tad.sh" and command[1:3] == ["19", "tad_staged_global_scale"]
        wrapper = Path(command[-1])
        text = wrapper.read_text()
        assert "TAD_LAUNCH_NONCE=test-nonce" in text and "TAD_BENCHMARK_TIMING" not in text
        assert "production-worker-exec" in text and "VECLIB_MAXIMUM_THREADS=1" in text
        (Path(value["logs"]) / "submissions.tsv").write_text("101\t19\ttad_staged_global_scale\t" + str(wrapper) + "\n")
        return "101\n"
    monkeypatch.setattr(production.subprocess, "check_output", adapter)
    cluster.submit_worker(SimpleNamespace(jobscript=str(script), cpus=19, rule=props["rule"]))
    assert capsys.readouterr().out.strip() == "101"
    snapshots = list(Path(value["logs"]).glob("jobscript_*.sh"))
    assert len(snapshots) == 1 and snapshots[0].read_bytes() == script.read_bytes()
    assert not snapshots[0].stat().st_mode & 0o222
    outcome = list(Path(value["logs"]).glob("production-outcome-*.json"))
    assert len(outcome) == 1 and cluster.read_json(outcome[0])["job_id"] == "101"


def test_production_worker_declared_resources_cannot_expand(launch):
    value, _ = launch
    script = cluster.REPO / "tmp/job.sh"
    script.write_text("# properties = " + json.dumps(dict(rule="tad_collect", threads=1, resources={"tad_cpu": 19}, output=[str(cluster.REPO / "results/out")])) + "\n")
    with pytest.raises(ValueError, match="exactly match"):
        cluster.submit_worker(SimpleNamespace(jobscript=str(script), cpus=19, rule="tad_collect"))


def test_public_receipt_requires_expected_paths_and_current_content(launch, monkeypatch):
    from run_3dnetmod_staged import artifact
    value, _ = launch
    base = Path(value["directory"])
    output, upstream, wrong = base / "public.bed", base / "collect.json", base / "unrelated.bed"
    for path in (output, upstream, wrong):
        path.write_text("same-length\n")
    receipt = base / "public.json"
    cluster.write_json(receipt, {"schema_version": 1, "inputs": [artifact(upstream)], "outputs": [artifact(output)]})
    assert public.receipt_valid(receipt, [output], [upstream])
    assert not public.receipt_valid(receipt, [wrong], [upstream])
    before = output.stat()
    output.write_text("evil-length\n")
    os.utime(output, ns=(before.st_atime_ns, before.st_mtime_ns))
    assert not public.receipt_valid(receipt, [output], [upstream])


def test_scale_all_columns_are_counted_and_metadata_budget_is_not_rss_claim():
    base = {"bin1_id": 8, "bin2_id": 8, "count": 4}
    smallest = public.memory_estimate(base, 1067798477, 574308)
    assert smallest < 95 * 1024**3
    assert public.memory_estimate(dict(base, additional_float64=8), 1067798477, 574308) > smallest
    with pytest.raises(ValueError, match="pixel columns"):
        public.memory_estimate({"count": 4, "extra": 8}, 5, 4)


def test_legacy_qualification_cannot_hide_staged_history_or_old_account_outputs(launch):
    value, _ = launch
    leaf = Path(value["root"]) / "H1394/raw/4kb"
    (leaf / "prepare").mkdir(parents=True)
    with pytest.raises(ValueError, match="staged history"):
        public.qualification({}, Path("config"), Path("source"), {}, "H1394/raw/4kb", leaf, [], Path("ready"), "nonce", Path(value["directory"]))
    (leaf / "prepare").rmdir()
    with pytest.raises(ValueError, match="output must be"):
        public.qualification({}, Path("config"), Path("source"), {}, "H1394/raw/4kb", leaf, [Path("/old-account/file")], Path("ready"), "nonce", Path(value["directory"]))


@pytest.fixture
def legacy_case(launch, monkeypatch):
    import shutil
    import yaml
    import tad_boundaries
    from tad_from_mcool import render_settings
    original_project = Path(cluster.__file__).resolve().parents[1]
    config = yaml.safe_load((original_project / "config/config-yjwang25.yaml").read_text())
    value, _ = launch
    root = cluster.REPO
    code = root / "code"
    code.mkdir()
    for name in ("read_settings.py", "gen_louvain_100_seeds.txt"):
        shutil.copyfile(original_project / "scripts/python3_3dnetmod" / name, code / name)
    config["tad"].update(method="staged", code_dir=str(code), run_root=str(root / "results/runs"), excluded_chromosomes=["OTHER"])
    config["outdir"] = str(root / "results/public")
    config_path = root / "tmp/science.yaml"
    config_path.write_text(yaml.safe_dump(config))
    source = root / "input.mcool"
    source.write_text("metadata-reader fixture only\n")
    sizes = {"HC04_A06": 40000, "HC04_A07": 40000, "OTHER": 20000}
    protected = [source, code / "gen_louvain_100_seeds.txt"]
    for resolution in (4000, 8000, 20000):
        key = f"H1394/raw/{resolution // 1000}kb"
        paths = public.paths(config, value["root"], key)
        run = root / f"results/runs/{key}/D"
        settings = run / "settings_H1394.raw.txt"
        render_settings(settings, sample="H1394", resolution=resolution, d_config=config["tad"]["d"], bad_region_bed=None,
                        badregionfilter=False, excluded_chromosomes=["OTHER"], processors=config["tad"]["threads"])
        rows = f"HC04_A06\t0\t{resolution}\nHC04_A07\t0\t{resolution}\n"
        domain = run / "FINAL_DOMAIN_CALLS/H1394_master_consistent_domains.txt"
        domain.parent.mkdir()
        domain.write_text(rows)
        paths["bed"].parent.mkdir(parents=True, exist_ok=True)
        paths["bed"].write_text(rows)
        paths["bedpe"].write_text("".join(f"{chrom}\t0\t{resolution}\t{chrom}\t0\t{resolution}\n" for chrom in ("HC04_A06", "HC04_A07")))
        paths["ready"].parent.mkdir(parents=True, exist_ok=True)
        bins = sum((length + resolution - 1) // resolution for length in sizes.values())
        paths["ready"].write_text(f"sample=H1394\nsignal=raw\nmcool={source}\nresolution={resolution}\nrun_dir={run}\nsettings={settings}\nn_bins={bins}\nn_interactions=2\narchived_workspace=\n")
        protected += [paths["bed"], paths["bedpe"], paths["ready"], settings, domain]
    monkeypatch.setattr(tad_boundaries, "load_chrom_sizes", lambda *_: sizes)
    value["section"]["run_keys"] = [f"H1394/raw/{resolution}kb" for resolution in (4, 8, 20)]
    value["config"] = str(config_path)
    (root / "config").mkdir()
    (root / "config/config.yaml").write_text("{}\n")
    (root / "config/chroms.yaml").write_text("{}\n")
    monkeypatch.setattr(public, "source_for", lambda _: source)
    monkeypatch.setattr(public, "metadata", lambda *_: (list(sizes), {}))
    return value, config, config_path, source, protected


def test_legacy_readonly_settings_domains_seed_and_historic_limit(legacy_case):
    from prepare_tad_staged import source_identity
    value, config, config_path, source, protected = legacy_case
    key = "H1394/raw/4kb"
    paths = public.paths(config, value["root"], key)
    settings = cluster.REPO / "results/runs/H1394/raw/4kb/D/settings_H1394.raw.txt"
    before = [(path.read_bytes(), path.stat().st_mtime_ns) for path in protected]
    receipt = public.qualification(config, config_path, source, source_identity(source), key, paths["leaf"],
        [paths["bed"], paths["bedpe"]], paths["ready"], "test-nonce", Path(value["directory"]))
    assert "cannot prove historic" in receipt["limitation"]
    assert receipt["kind"] == "legacy-reuse" and "scientific_acceptance" not in receipt
    assert [(path.read_bytes(), path.stat().st_mtime_ns) for path in protected] == before
    settings.write_text(settings.read_text().replace("num_part\t20", "num_part\t19"))
    with pytest.raises(ValueError, match="settings differ"):
        public.qualification(config, config_path, source, source_identity(source), key, paths["leaf"],
            [paths["bed"], paths["bedpe"]], paths["ready"], "test-nonce", Path(value["directory"]))


# Reuse the approved main-DAG fixture: real Snakemake and real plan_resume, tiny
# substituted science. This test exercises orchestration only, not R/N equivalence.
from test_tad_staged_main import main_case


def test_real_main_preparation_real_leaf_resume_and_exact_force_union(main_case, monkeypatch):
    from test_tad_staged_main import prepare, assert_production_snapshot
    case = main_case
    prepare(case)
    monkeypatch.setattr(cluster, "REPO", case["root"])
    section = case["config"]["tad_staged"]
    launch_value = dict(directory=str(case["root"] / "tmp/controller"), root=section["root"], section=section,
                        workflow_python=sys.executable)
    force, nonces = [], []
    for key in section["run_keys"]:
        leaf = Path(section["root"]) / key
        plan = case["runner"].plan_resume(leaf / "input/manifest.json", leaf)
        path = production.immutable(Path(launch_value["directory"]) / "resume" / (key + ".json"), plan)
        assert json.loads(path.read_text()) == plan
        force += plan["force_targets"]
        nonces.append(plan["nonce"])
    assert len(set(nonces)) == len(nonces)
    command = production.phase_argv(launch_value, case["config_path"], [str(case["root"] / "results/public/tads/S1.4kb.raw.3dnetmod.bed")], force)
    from tad_staged_config import force_targets_applied
    force_targets_applied({"force_targets": force}, command)
    assert set(command[command.index("--forcerun") + 1:]) == set(force)
    assert_production_snapshot(case)


@pytest.mark.parametrize("state", [dict(reserved_cpus=20, unresolved=[]), dict(reserved_cpus=1, unresolved=["lost reply"])])
def test_worker_refuses_oversubscription_and_unknown_submission_before_adapter(launch, monkeypatch, state):
    value, _ = launch
    record_controller(value)
    monkeypatch.setattr(production, "audit", lambda _: dict(state, live={"100": {}}, jobs={}))
    script = cluster.REPO / "tmp/job.sh"
    properties = dict(rule="tad_collect", threads=1, resources={"tad_cpu": 1}, output=[str(cluster.REPO / "results/out")])
    script.write_text("# properties = " + json.dumps(properties) + "\ntrue\n")
    monkeypatch.setattr(production.subprocess, "check_output", lambda *a, **k: pytest.fail("adapter reached while budget unsafe"))
    with pytest.raises(RuntimeError, match="prohibit worker"):
        cluster.submit_worker(SimpleNamespace(jobscript=str(script), cpus=1, rule="tad_collect"))
    assert not list(Path(value["logs"]).glob("production-intent-*.json"))


def test_corrupt_legacy_boundary_plans_only_boundary_and_multires_repair(legacy_case, monkeypatch):
    import shutil
    from tad_boundaries import read_resolution_boundaries, merge_intervals, write_multires_boundaries
    value, config, _, source, protected = legacy_case
    directory = Path(value["directory"])
    public.preparation(value)  # Actual qualification for all three real BED/BEDPE pairs.
    prepared = cluster.read_json(directory / "preparation.json")
    assert prepared["keys"] == [] and set(prepared["reuse"]) == set(value["section"]["run_keys"])
    inputs = []
    for key in value["section"]["run_keys"]:
        p = public.paths(config, value["root"], key)
        public.boundary_matches(source, key, p["bed"], p["boundary"], directory)
        p["boundary"].parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(directory / "boundary-check" / key / "expected.bed", p["boundary"])
        inputs.append(p["boundary"])
    merged = Path(config["outdir"]) / "tad_boundaries/H1394.multires.raw.boundaries.bed"
    intervals = [item for path in inputs for item in read_resolution_boundaries(path, sample="H1394", signal="raw")]
    write_multires_boundaries(merged, merge_intervals(intervals, {"HC04_A06": 0, "HC04_A07": 1, "OTHER": 2}))
    inputs[0].write_text("unparsable boundary line\n")
    before = {path: (path.read_bytes(), path.stat().st_mtime_ns) for path in [*protected, *inputs, merged]}
    # Context hashing is unrelated to legacy derivation validation; no HDF read.
    monkeypatch.setattr(public, "context", lambda *_: {"fixture": "current"})
    public.science(value)  # Actual publication planner plus prior-byte archival.
    plan = cluster.read_json(directory / "science-plan.json")
    assert set(plan["force_targets"]) == {str(inputs[0]), str(merged)}
    assert plan["resume"] == {}
    expected_targets = {str(public.paths(config, value["root"], key)[name])
                        for key in value["section"]["run_keys"] for name in ("bed", "bedpe", "boundary")}
    assert set(plan["targets"]) == expected_targets | {str(merged)}
    assert cluster.read_json(directory / "preparation.json") == prepared
    assert {path: (path.read_bytes(), path.stat().st_mtime_ns) for path in before} == before
    archived = list((directory / "previous-derived").glob("*/*.bed"))
    assert {path.name: path.read_bytes() for path in archived} == {path.name: before[path][0] for path in (inputs[0], merged)}


@pytest.mark.parametrize("bad_bed", ["HC04_A06\tnot-a-number\t4000\n", "HC04_A06\t0\t40001\n"])
def test_corrupt_legacy_bed_refuses_reuse_and_keeps_native_preparation(legacy_case, bad_bed):
    value, config, _, source, protected = legacy_case
    key = "H1394/raw/4kb"
    paths = public.paths(config, value["root"], key)
    paths["bed"].write_text(bad_bed)
    before = {path: (path.read_bytes(), path.stat().st_mtime_ns) for path in protected}
    public.preparation(value)  # Real read_tads/boundaries_from_tads and reuse decision.
    directory = Path(value["directory"])
    prepared = cluster.read_json(directory / "preparation.json")
    assert prepared["keys"] == [key] and key not in prepared["reuse"]
    assert prepared["force_targets"] == [str(paths["leaf"] / "input/manifest.json")]
    assert not (directory / "reuse" / (key + ".json")).exists()
    refusal = cluster.read_json(directory / "reuse-refused" / (key + ".json"))
    assert refusal["type"] == "TadError" and "TAD_INVALID_COORDINATE" in refusal["reason"]
    assert refusal["source"] == str(source) and refusal["outputs"] == [str(paths["bed"]), str(paths["bedpe"])]
    assert {path: (path.read_bytes(), path.stat().st_mtime_ns) for path in protected} == before


@pytest.mark.parametrize("summary_state", ["UNRECOGNIZED", None])
@pytest.mark.parametrize("detail_state", ["RUNNING", "UNRECOGNIZED", None, "unavailable", "SUCCEEDED"])
def test_unknown_orphan_listing_requires_details_before_release_and_takeover(launch, monkeypatch, summary_state, detail_state):
    value, lifetime = launch
    orphan = scheduler_row(value, "900", 19)
    summary = {"jobId": "900", "jobName": orphan["jobName"]}
    if summary_state is not None:
        summary["state"] = summary_state
    if detail_state is None:
        orphan.pop("state")
    else:
        orphan["state"] = detail_state
    requests = []
    def mock_donau(argv):
        requests.append(argv)
        if len(argv) == 2:
            return reply([summary])
        if detail_state == "unavailable":
            raise ValueError("detail unavailable")
        return reply([orphan])
    actual_audit = production.audit
    monkeypatch.setattr(production, "audit", lambda current: actual_audit(current, mock_donau))
    submissions = []
    monkeypatch.setattr(cluster, "submit_job", lambda *a, **k: submissions.append(a))
    lease_path = Path(value["section"]["controller_lease"]["receipt"])
    if detail_state == "unavailable":
        with pytest.raises(ValueError, match="detail unavailable"):
            production.reconcile_release(value)
    else:
        state = production.reconcile_release(value)
        assert bool(state["unresolved"]) == (detail_state != "SUCCEEDED")
    assert ["djob", "-J", "-ll", "900"] in requests
    released = detail_state == "SUCCEEDED"
    assert (Path(value["directory"]) / "release.json").exists() == released
    assert cluster.read_json(lease_path)["state"] == ("released" if released else "active")
    if released:
        assert production.audit(value)["orphans"]["900"]["state"] == "SUCCEEDED"
        return
    config = cluster.REPO / "candidate.yaml"
    config.write_text("{}\n")
    args = SimpleNamespace(run_keys=["H1394/raw/4kb"], config=config, launch_dir=cluster.REPO / "tmp/second",
                           root=Path(value["root"]), logs=cluster.REPO / "logs/second", poll_seconds=1, expected_runtime="fixture")
    fcntl.flock(lifetime, fcntl.LOCK_UN)  # Simulated supervisor loss; receipt remains active.
    with pytest.raises((RuntimeError, ValueError), match="previous workers|detail unavailable"):
        production.run(args)
    assert not (Path(value["directory"]) / "takeover-release.json").exists()
    assert submissions == []
    # With no previous launch, the same ambiguous orphan also blocks admission.
    lease_path.unlink()  # Fixture-only reset; production never removes receipts.
    with pytest.raises((RuntimeError, ValueError), match="existing account/project|detail unavailable"):
        # Stop after initial audit refusal; final drain uncertainty is checked above.
        monkeypatch.setattr(production, "drain", lambda *_: (_ for _ in ()).throw(RuntimeError("existing account/project uncertainty")))
        # Source pin reads are incidental to admission and require fixture files.
        monkeypatch.setattr(cluster, "digest", lambda _: "fixture-source-sha")
        production.run(args)
    assert submissions == []


@pytest.mark.parametrize("foreign", ["account", "project"])
def test_unknown_orphan_verified_foreign_detail_is_excluded(launch, foreign):
    value, _ = launch
    row = scheduler_row(value, "900", 19)
    row.pop("state")
    row["user" if foreign == "account" else "execPath"] = "other-account" if foreign == "account" else str(cluster.REPO / "other-project")
    assert not production.audit(value, scheduler([row]))["unresolved"]


@pytest.mark.parametrize("mode", ["release", "takeover"])
@pytest.mark.parametrize("reply_lost", [False, True])
def test_admitted_worker_delayed_acceptance_serializes_release_and_takeover(launch, monkeypatch, mode, reply_lost):
    value, lifetime = launch
    record_controller(value)
    rows = [scheduler_row(value, "100", 1)]
    directory, logs = Path(value["directory"]), Path(value["logs"])
    admitted, allow_intent, intent_written, accept = (threading.Event() for _ in range(4))
    release_waiting, release_done = threading.Event(), threading.Event()
    errors, results, controller_submissions = [], [], []
    actual_audit = production.audit
    def audit(current):
        state = actual_audit(current, scheduler(rows))
        if threading.current_thread().name == "admitted-worker":
            admitted.set()  # Passed admission snapshot, still owns real budget flock.
            assert allow_intent.wait(10)
        return state
    monkeypatch.setattr(production, "audit", audit)
    real_acquire = cluster.acquire_submit_lock
    def acquire(handle, **kwargs):
        if threading.current_thread().name == "release-or-takeover" and handle.name.endswith("production-budget.lock"):
            release_waiting.set()
            fcntl.flock(handle, fcntl.LOCK_EX)  # Real exclusion, event-controlled; no timing sleeps.
        else:
            real_acquire(handle, **kwargs)
    monkeypatch.setattr(cluster, "acquire_submit_lock", acquire)
    def adapter(command, **kwargs):
        assert len(list(logs.glob("production-intent-*.json"))) == 1
        assert not list(logs.glob("production-outcome-*.json"))
        intent_written.set()
        assert accept.wait(10)
        rows.append(scheduler_row(value, "101", 19))
        (logs / "submissions.tsv").write_text("101\t19\ttad_staged_global_scale\t" + command[-1] + "\n")
        if reply_lost:
            raise RuntimeError("mock Donau accepted but reply lost")
        return "101\n"
    monkeypatch.setattr(production.subprocess, "check_output", adapter)
    monkeypatch.setattr(cluster, "submit_job", lambda *a, **k: controller_submissions.append(a))
    script = cluster.REPO / "tmp/worker.sh"
    props = dict(rule="tad_staged_global_scale", threads=19, resources={"tad_cpu": 19}, output=[str(cluster.REPO / "results/scale.json")], wildcards={"resolution_label": "4kb"})
    script.write_text("# properties = " + json.dumps(props) + "\ntrue\n")
    def submit_worker():
        try:
            cluster.submit_worker(SimpleNamespace(jobscript=str(script), cpus=19, rule=props["rule"]))
        except BaseException as error:
            errors.append(("worker", error))
    config = cluster.REPO / "candidate.yaml"
    config.write_text("{}\n")
    args = SimpleNamespace(run_keys=["H1394/raw/4kb"], config=config, launch_dir=cluster.REPO / "tmp/second",
                           root=Path(value["root"]), logs=cluster.REPO / "logs/second", poll_seconds=1, expected_runtime="fixture")
    def release_or_takeover():
        try:
            results.append(production.reconcile_release(value) if mode == "release" else production.run(args))
        except BaseException as error:
            errors.append(("release", error))
        finally:
            release_done.set()
    worker = threading.Thread(target=submit_worker, name="admitted-worker", daemon=True)
    releaser = threading.Thread(target=release_or_takeover, name="release-or-takeover", daemon=True)
    worker.start()
    try:
        assert admitted.wait(10)
        assert not list(logs.glob("production-intent-*.json"))
        allow_intent.set()
        assert intent_written.wait(10)
        rows[0]["state"] = "FAILED"  # Parent dies while scheduler acceptance is delayed.
        with pytest.raises(TimeoutError, match="lock unavailable"):
            production.run(args)
        if mode == "takeover":
            fcntl.flock(lifetime, fcntl.LOCK_UN)  # Host-loss equivalent; retained active receipt.
        releaser.start()
        assert release_waiting.wait(10)
        assert not release_done.is_set()
        assert not (directory / "release.json").exists()
        assert not (directory / "takeover-release.json").exists()
        assert controller_submissions == []
        # The admitted worker owns the lock until its outcome/uncertainty is durable.
        accept.set()
        worker.join(10)
        releaser.join(10)
        assert not worker.is_alive() and not releaser.is_alive()
    finally:
        allow_intent.set()
        accept.set()
        worker.join(10)
        if releaser.ident is not None:
            releaser.join(10)
    assert [(kind, str(error)) for kind, error in errors if kind == "worker"] == (
        [("worker", "mock Donau accepted but reply lost")] if reply_lost else [])
    if mode == "takeover":
        assert len([error for kind, error in errors if kind == "release"]) == 1
        assert "previous workers" in str([error for kind, error in errors if kind == "release"][0])
        fcntl.flock(lifetime, fcntl.LOCK_EX | fcntl.LOCK_NB)
    else:
        assert not [error for kind, error in errors if kind == "release"]
        assert "101" in results[0]["live"]
    assert controller_submissions == []
    assert not (directory / "release.json").exists() and not (directory / "takeover-release.json").exists()
    assert cluster.read_json(value["section"]["controller_lease"]["receipt"])["state"] == "active"
    rows[1]["state"] = "SUCCEEDED"
    state = production.reconcile_release(value)
    assert bool(state["unresolved"]) == reply_lost
    assert (directory / "release.json").exists() == (not reply_lost)
    if reply_lost:
        assert cluster.read_json(value["section"]["controller_lease"]["receipt"])["state"] == "active"
        with pytest.raises(TimeoutError):
            production.run(args)
    else:
        with pytest.raises(ValueError, match="lease/budget mismatch"):
            production.require_lease(value)


def test_worker_with_stale_outer_lease_check_cannot_submit_after_release(launch, monkeypatch):
    value, _ = launch
    record_controller(value)
    rows = [scheduler_row(value, "100", 1, "FAILED")]
    actual_audit, actual_require = production.audit, production.require_lease
    monkeypatch.setattr(production, "audit", lambda current: actual_audit(current, scheduler(rows)))
    checked, continue_worker = threading.Event(), threading.Event()
    calls, failures = [], []
    def require(current):
        result = actual_require(current)
        if threading.current_thread().name == "late-worker" and not checked.is_set():
            checked.set()
            assert continue_worker.wait(10)
        return result
    monkeypatch.setattr(production, "require_lease", require)
    monkeypatch.setattr(production.subprocess, "check_output", lambda *a, **k: calls.append(a))
    script = cluster.REPO / "tmp/late.sh"
    props = dict(rule="tad_collect", threads=1, resources={"tad_cpu": 1}, output=[str(cluster.REPO / "results/out")])
    script.write_text("# properties = " + json.dumps(props) + "\ntrue\n")
    def submit():
        try:
            cluster.submit_worker(SimpleNamespace(jobscript=str(script), cpus=1, rule="tad_collect"))
        except BaseException as error:
            failures.append(error)
    thread = threading.Thread(target=submit, name="late-worker", daemon=True)
    thread.start()
    try:
        assert checked.wait(10)
        production.drain(value, 1)
        assert (Path(value["directory"]) / "release.json").exists()
    finally:
        continue_worker.set()
        thread.join(10)
    assert not thread.is_alive() and calls == []
    assert len(failures) == 1 and "lease/budget mismatch" in str(failures[0])
    assert not list(Path(value["logs"]).glob("production-intent-*.json"))


def test_portable_public_preparation_science_context_and_real_legacy_consumer(legacy_case, monkeypatch):
    """Real qualification/consumer; fixture substitutes HDF metadata only."""
    import prepare_tad_staged as prep
    import tad_staged_config as config_guard
    from run_3dnetmod_staged import require_compute_node
    require_compute_node()
    value, config, config_path, source, protected = legacy_case
    # Supply the real context reader with small implementation dependencies in
    # the owned fixture project (the production implementation is not patched).
    for name in ("scripts/tad_staged_config.py", "scripts/tad_boundaries.py", "rules/tad.smk", "rules/tad_staged_main.smk"):
        path = cluster.REPO / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("# context identity fixture\n")
    before = [(p.read_bytes(), p.stat().st_mtime_ns) for p in protected]
    public.preparation(value)
    prepared = cluster.read_json(Path(value["directory"]) / "preparation.json")
    assert prepared["keys"] == [] and len(prepared["reuse"]) == 3
    import yaml
    effective = yaml.safe_load(Path(prepared["science_config"]).read_text())
    context_before = public.context(effective, prepared["science_config"], prepared["source_identity"])
    actual_stat = Path.stat
    def other_host(path, *args, **kwargs):
        stat = actual_stat(path, *args, **kwargs)
        fields = {name: getattr(stat, name) for name in dir(stat) if name.startswith("st_")}
        fields["st_dev"] += 100
        return SimpleNamespace(**fields)
    monkeypatch.setattr(Path, "stat", other_host)
    assert prep.source_identity(source) == prepared["source_identity"]
    assert public.context(effective, prepared["science_config"], prep.source_identity(source)) == context_before
    for key, receipt_path in prepared["reuse"].items():
        paths = public.paths(effective, value["root"], key)
        receipt = config_guard.check_legacy_reuse(receipt_path, "test-nonce", key,
            [paths["bed"], paths["bedpe"]], effective["tad"], source)
        assert all(len(item["stat"]) == 4 for item in receipt["identity"])
    public.science(value)
    plan = cluster.read_json(Path(value["directory"]) / "science-plan.json")
    assert plan["resume"] == {}  # All three actually qualified legacy leaves.
    assert [(p.read_bytes(), p.stat().st_mtime_ns) for p in protected] == before


def test_portable_legacy_consumer_keeps_all_dependency_and_admission_guards(legacy_case):
    import prepare_tad_staged as prep
    import tad_staged_config as config_guard
    from run_3dnetmod_staged import require_compute_node
    require_compute_node()
    value, config, config_path, source, _ = legacy_case
    key = "H1394/raw/4kb"
    paths = public.paths(config, value["root"], key)
    outputs = [paths["bed"], paths["bedpe"]]
    receipt = public.qualification(config, config_path, source, prep.source_identity(source), key,
        paths["leaf"], outputs, paths["ready"], "test-nonce", Path(value["directory"]))
    path = Path(value["directory"]) / "guard-case.json"
    def consume(payload):
        path.write_text(json.dumps(payload))
        return config_guard.check_legacy_reuse(path, "test-nonce", key, outputs, config["tad"], source)
    assert consume(receipt) == receipt
    for index, item in enumerate(receipt["identity"]):
        for field in range(4):
            bad = json.loads(json.dumps(receipt))
            bad["identity"][index]["stat"][field] += 1
            with pytest.raises(ValueError, match="changed after validation"):
                consume(bad)
        bad = json.loads(json.dumps(receipt))
        bad["identity"][index]["stat"].insert(0, Path(item["path"]).stat().st_dev)
        with pytest.raises(ValueError, match="changed after validation"):
            consume(bad)
        bad = json.loads(json.dumps(receipt))
        del bad["identity"][index]["sha256"]
        with pytest.raises(ValueError, match="content hashes"):
            consume(bad)
    for field, replacement in (("nonce", "wrong"), ("effective_tad", {}), ("outputs", []),
                               ("mcool", "/wrong"), ("ready_flag", "/wrong"), ("identity", receipt["identity"][1:])):
        bad = dict(receipt, **{field: replacement})
        with pytest.raises(ValueError, match="legacy reuse"):
            consume(bad)
    bad = json.loads(json.dumps(receipt))
    bad["identity"][0]["path"] = str(source) + ".wrong"
    with pytest.raises(ValueError, match="missing output/source/ready identities"):
        consume(bad)
