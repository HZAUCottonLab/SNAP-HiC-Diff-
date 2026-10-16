"""Exercise the Donau adapter with fake CLI programs, never real submissions."""
import json
import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import pytest

REPO = Path(__file__).resolve().parents[2]
SUBMIT = REPO / "config/dsub_submit_tad.sh"
HELPER = REPO / "scripts/submit_tad_job.py"


def worker_invoke(submission, cpus=4):
    """Exercise the real Python worker, Bash adapter, and lower submitter."""
    script, _, _, env = submission
    code = ("import sys;sys.path.insert(0,sys.argv[1]);import tad_staged_cluster as c;"
            "from types import SimpleNamespace;"
            "c.runtime_env=lambda p:dict(__import__('os').environ);"
            "c.submit_worker(SimpleNamespace(cpus=int(sys.argv[2]),rule='tad_build_windows',jobscript=sys.argv[3]))")
    return subprocess.run([sys.executable, "-c", code, str(REPO / "scripts"), str(cpus), str(script)],
                          env=env, text=True, capture_output=True, timeout=15)


def worker_controller_fixture(submission):
    """Bind the synthetic N1 controller using the actual observer sidecar APIs."""
    sys.path.insert(0, str(REPO / "scripts"))
    import tad_staged_cluster as cluster
    script, logs, _, _ = submission
    experiment = script.parent / "experiment.json"
    experiment.write_text(json.dumps({"workflow_python": sys.executable}))
    clone = script.parent / "N1.manifest.json"
    clone.write_text(json.dumps({"run_root": str(script.parent / "N1")}))
    control = script.parent / "control/N1"
    _, entry = cluster.prepare_root_observation(experiment, clone, "N", 1, 1,
        [sys.executable, "unchanged-controller"], control, logs, {})
    wrapper = Path(entry["wrapper"])
    wrapper.parent.mkdir(parents=True, exist_ok=True)
    wrapper.write_text(cluster.shell_script([sys.executable, "unchanged-controller"], {}))
    cluster.bind_observation(entry, "800")


def worker_script(script, output, cpus=4, body="true\n"):
    props = {"threads": cpus, "resources": {"tad_cpu": cpus}, "rule": "tad_build_windows", "output": output}
    script.write_text("#!/usr/bin/env bash\n# properties = " + json.dumps(props) + "\n" + body)


def test_integrated_worker_live_reuse_and_regenerated_command_conflict(submission):
    worker_controller_fixture(submission)
    script, _, recorder, _ = submission
    output = [str(script.parent / "stage/manifest.json")]
    worker_script(script, output)
    reviewed_bytes = script.read_bytes()
    first = worker_invoke(submission)
    assert first.returncode == 0, first.stderr
    review = json.loads(next(line for line in first.stderr.splitlines() if '"reviewed_worker_submission"' in line))["reviewed_worker_submission"]
    snapshot = Path(review["jobscript_snapshot"])
    assert snapshot.read_bytes() == reviewed_bytes and not snapshot.stat().st_mode & 0o222
    snapshot_mtime = snapshot.stat().st_mtime_ns
    assert worker_invoke(submission).returncode == 0
    worker_script(script, output, body="true\n# regenerated jobscript\n")
    result = worker_invoke(submission)
    assert result.returncode != 0 and "already owns these outputs" in result.stderr
    assert snapshot.read_bytes() == reviewed_bytes and snapshot.stat().st_mtime_ns == snapshot_mtime
    assert snapshot.read_bytes() != script.read_bytes()
    assert len(recorder.read_text().splitlines()) == 1
    args = json.loads(recorder.read_text())
    body = Path(args[args.index("-s") + 1]).read_text()
    assert str(snapshot) in body and str(script) not in body
    props = json.loads(next(line.split(" = ", 1)[1] for line in body.splitlines() if line.startswith("# properties = ")))
    assert props["output"] == output and props["threads"] == props["resources"]["tad_cpu"] == 4


def test_integrated_worker_cpu_conflict_preserves_one_live_submission(submission):
    worker_controller_fixture(submission)
    script, _, recorder, _ = submission
    output = [str(script.parent / "stage/manifest.json")]
    worker_script(script, output)
    assert worker_invoke(submission).returncode == 0
    worker_script(script, output, cpus=2)
    rejected = worker_invoke(submission, cpus=2)
    assert rejected.returncode != 0 and "already owns these outputs" in rejected.stderr
    assert len(recorder.read_text().splitlines()) == 1


@pytest.mark.parametrize("case", ["empty", "missing", "foreign", "symlink"])
def test_integrated_worker_rejects_unsafe_or_absent_output_before_scheduler(submission, case):
    script, _, recorder, _ = submission
    with tempfile.TemporaryDirectory(prefix="tad-worker-foreign-", dir="/tmp") as foreign:
        link = script.parent / "outside"
        link.symlink_to(foreign)
        outputs = {"empty": [], "missing": [], "foreign": ["/share/home/xhhuang24/results/forbidden.json"],
                   "symlink": [str(link / "manifest.json")]}[case]
        worker_script(script, outputs)
        if case == "missing":
            text = script.read_text()
            props = json.loads(text.split("# properties = ")[1].splitlines()[0])
            del props["output"]
            script.write_text("# properties = " + json.dumps(props) + "\ntrue\n")
        rejected = worker_invoke(submission)
        assert rejected.returncode != 0 and not recorder.exists()


@pytest.fixture
def submission():
    (REPO / "tmp").mkdir(exist_ok=True)
    (REPO / "logs").mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="tad-submit-test-", dir=REPO / "tmp") as work, tempfile.TemporaryDirectory(prefix="tad-submit-test-", dir=REPO / "logs") as logs:
        work, logs = Path(work), Path(logs)
        fake = work / "bin"
        fake.mkdir()
        recorder = work / "calls.jsonl"
        dsub = fake / "dsub"
        dsub.write_text("#!/usr/bin/env python3\nimport json,os,sys\nwith open(os.environ['TAD_TEST_RECORD'],'a') as f: f.write(json.dumps(sys.argv[1:])+'\\n')\nprint('Submit job <12345> successfully.')\n")
        dsub.chmod(0o700)
        djob = fake / "djob"
        djob.write_text(
            "#!/usr/bin/env python3\nimport json,os,sys\n"
            "with open(os.environ['TAD_TEST_QUERY_RECORD'],'a') as f: f.write('queried\\n')\n"
            "state=os.environ['TAD_TEST_STATE']\n"
            "if '-J' in sys.argv:\n"
            "    print(json.dumps({'code':'success','data':{'successData':[{'jobId':'12345','state':state}],'errorData':{}}}))\n"
            "else:\n"
            "    print('12345 test '+state+' user account arm - - node')\n")
        djob.chmod(0o700)
        jobscript = work / "job.sh"
        jobscript.write_text("#!/usr/bin/env bash\nprintf 'scientific command placeholder\\n'\n")
        env = {key: value for key, value in os.environ.items() if not key.startswith("BASH_FUNC_")}
        env.update(PATH=str(fake) + os.pathsep + os.environ["PATH"], BASH_ENV="/dev/null", ENV="/dev/null", TAD_CLUSTER_LOG_DIR=str(logs), TAD_TEST_RECORD=str(recorder), TAD_TEST_QUERY_RECORD=str(work / "queries.txt"), TAD_TEST_STATE="RUNNING")
        yield jobscript, logs, recorder, env


def invoke(submission, cpus="4", **changes):
    script, _, _, env = submission
    try:
        return subprocess.run(["bash", "-x", str(SUBMIT), cpus, "tad_build_windows", str(script)], env=dict(env, **changes), text=True, capture_output=True, timeout=15)
    except subprocess.TimeoutExpired as error:
        print((error.stderr or b"").decode(errors="replace"))
        raise


def test_adapter_cpu_paths_and_wrapper(submission):
    script, logs, recorder, _ = submission
    result = invoke(submission)
    assert result.returncode == 0, result.stderr
    assert result.stdout == "12345\n"
    args = json.loads(recorder.read_text())
    assert args[args.index("-q") + 1] == "arm" and "-aa" in args
    assert args[args.index("-R") + 1] == "cpu=4"
    assert args[args.index("--cwd") + 1] == str(REPO)
    assert "-nl" not in args and "-oo" not in args
    assert args[args.index("-o") + 1].startswith(str(logs))
    assert "%J" in args[args.index("-o") + 1]
    wrapper = Path(args[args.index("-s") + 1])
    assert wrapper.stat().st_mode & 0o100
    body = wrapper.read_text()
    assert "OPENBLAS_NUM_THREADS=1" in body and script.read_text() in body
    row = (logs / "submissions.tsv").read_text().splitlines()[0].split("\t")
    assert len(row) == 4 and row[:3] == ["12345", "4", "tad_build_windows"]
    import hashlib
    markers = list(logs.glob("*.job"))
    assert len(markers) == 1
    assert markers[0].read_text().split() == ["12345", "4", hashlib.sha256(script.read_bytes()).hexdigest()]
    assert not list(logs.glob("*.job.tmp-*"))


def test_live_duplicate_reuses_one_submission_even_concurrently(submission):
    with ThreadPoolExecutor(max_workers=2) as workers:
        results = list(workers.map(lambda _: invoke(submission), range(2)))
    assert all(result.returncode == 0 and result.stdout == "12345\n" for result in results)
    assert len(submission[2].read_text().splitlines()) == 1


def test_success_releases_registry_lock_for_sequential_reuse(submission):
    first = invoke(submission)
    second = invoke(submission)
    assert first.returncode == second.returncode == 0, (first.stderr, second.stderr)
    assert first.stdout == second.stdout == "12345\n"
    assert len(submission[2].read_text().splitlines()) == 1
    assert len((submission[1] / "submissions.tsv").read_text().splitlines()) == 1


def test_scheduler_children_never_inherit_registry_lock_fd(submission):
    script, logs, _, env = submission
    probe = script.parent / "child-lock.jsonl"
    child_probe = (
        "import fcntl,json,os\n"
        "lock_path=os.path.join(os.environ['TAD_CLUSTER_LOG_DIR'],'submit.lock')\n"
        "inherited=False\n"
        "for descriptor in os.listdir('/proc/self/fd'):\n"
        "    try: inherited |= os.readlink('/proc/self/fd/'+descriptor)==lock_path\n"
        "    except OSError: pass\n"
        "with open(lock_path,'a') as lock:\n"
        "    try:\n"
        "        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)\n"
        "        parent_holds=False\n"
        "        fcntl.flock(lock,fcntl.LOCK_UN)\n"
        "    except BlockingIOError: parent_holds=True\n"
        "with open(os.environ['TAD_TEST_LOCK_PROBE'],'a') as output:\n"
        "    output.write(json.dumps({'inherited':inherited,'parent_holds':parent_holds})+'\\n')\n"
    )
    for name in ("dsub", "djob"):
        path = script.parent / "bin" / name
        suffix = "print('Submit job <12345> successfully.')\n" if name == "dsub" else "print('12345 test RUNNING user account arm')\n"
        path.write_text("#!/usr/bin/env python3\n" + child_probe + suffix)
    for _ in range(2):
        result = invoke(submission, TAD_TEST_LOCK_PROBE=str(probe))
        assert result.returncode == 0, result.stderr
    rows = [json.loads(line) for line in probe.read_text().splitlines()]
    assert len(rows) == 2  # one dsub, then one djob during reuse
    assert all(not row["inherited"] and row["parent_holds"] for row in rows)


@pytest.mark.parametrize("outcome", ["nonzero", "bad-reply", "exception"])
def test_uncertain_submission_retains_intent_and_releases_lock(submission, outcome):
    script, logs, recorder, _ = submission
    properties = {"output": [str(script.parent / "stage-a/manifest.json")]}
    script.write_text("# properties = " + json.dumps(properties) + "\ntrue\n")
    dsub = script.parent / "bin/dsub"
    original = dsub.read_text()
    ending = {
        "nonzero": "print('accepted but reply lost',file=sys.stderr)\nsys.exit(1)\n",
        "bad-reply": "print('accepted but reply lost')\n",
        "exception": "raise RuntimeError('accepted then client exception')\n",
    }[outcome]
    dsub.write_text(
        "#!/usr/bin/env python3\nimport json,os,sys\nfrom pathlib import Path\n"
        "markers=list(Path(os.environ['TAD_CLUSTER_LOG_DIR']).glob('*.job'))\n"
        "assert len(markers)==1\n"
        "intent=json.loads(markers[0].read_text())\n"
        "assert intent['status']=='submission-intent'\n"
        "assert intent['name']==sys.argv[sys.argv.index('-n')+1]\n"
        "with open(os.environ['TAD_TEST_RECORD'],'a') as accepted:\n"
        "    accepted.write(json.dumps(sys.argv[1:])+'\\n')\n" + ending)
    failed = invoke(submission)
    assert failed.returncode != 0 and failed.stdout == ""
    markers = list(logs.glob("*.job"))
    assert len(markers) == 1
    intent = json.loads(markers[0].read_text())
    assert intent["status"] == "submission-intent" and intent["cpus"] == "4"
    assert intent["output_identity"] and intent["content_hash"] and intent["name"]
    assert not (logs / "submissions.tsv").exists()
    original_intent = markers[0].read_bytes()
    dsub.write_text(original)
    rejected = invoke(submission)
    assert rejected.returncode != 0 and "refusing duplicate" in rejected.stderr
    assert rejected.stdout == "" and markers[0].read_bytes() == original_intent
    assert len(recorder.read_text().splitlines()) == 1
    # Distinct safe outputs use the same registry lock: failure released it,
    # while preserving the unresolved task's durable receipt.
    properties["output"] = [str(script.parent / "stage-b/manifest.json")]
    script.write_text("# properties = " + json.dumps(properties) + "\ntrue\n")
    distinct = invoke(submission)
    assert distinct.returncode == 0 and distinct.stdout == "12345\n", distinct.stderr
    assert len(recorder.read_text().splitlines()) == 2
    assert markers[0].read_bytes() == original_intent


def test_submit_exception_before_reply_preserves_intent(submission, monkeypatch):
    spec = importlib.util.spec_from_file_location("submit_tad_job", HELPER)
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    script, logs, _, env = submission
    monkeypatch.setenv("TAD_CLUSTER_LOG_DIR", str(logs))
    calls = []
    def disconnected(command):
        calls.append(command)
        raise OSError("scheduler connection interrupted")
    monkeypatch.setattr(helper, "scheduler", disconnected)
    with pytest.raises(OSError, match="connection interrupted"):
        helper.submit("4", "tad_build_windows", str(script))
    assert len(calls) == 1
    assert json.loads(next(logs.glob("*.job")).read_text())["status"] == "submission-intent"
    with pytest.raises(RuntimeError, match="refusing duplicate"):
        helper.submit("4", "tad_build_windows", str(script))
    assert len(calls) == 1


def test_terminal_job_can_retry_unknown_job_cannot(submission):
    assert invoke(submission).returncode == 0
    rejected = invoke(submission, TAD_TEST_STATE="UNKNOWN")
    assert rejected.returncode != 0 and "refusing duplicate" in rejected.stderr
    assert len(submission[2].read_text().splitlines()) == 1
    assert invoke(submission, TAD_TEST_STATE="FAILED").returncode == 0
    assert len(submission[2].read_text().splitlines()) == 2


@pytest.mark.parametrize("change", ["command", "cpus"])
def test_live_same_output_conflict_cannot_submit_twice(submission, change):
    script = submission[0]
    properties = {"output": [str(script.parent / "stage/manifest.json")]}
    script.write_text("# properties = " + json.dumps(properties) + "\ntrue\n")
    assert invoke(submission).returncode == 0
    if change == "command":
        script.write_text(script.read_text() + "# different command\n")
    rejected = invoke(submission, cpus="2" if change == "cpus" else "4")
    assert rejected.returncode != 0 and "already owns these outputs" in rejected.stderr
    assert len(submission[2].read_text().splitlines()) == 1


@pytest.mark.parametrize("cpus", ["0", "20", "-1", "4.5", "4;exit 0"])
def test_bad_resource_request_never_submits(submission, cpus):
    assert invoke(submission, cpus).returncode != 0
    assert not submission[2].exists()


def test_foreign_log_path_rejected_before_creation(submission):
    foreign = submission[0].parent / "not-a-log-dir" / "new"
    assert invoke(submission, TAD_CLUSTER_LOG_DIR=str(foreign)).returncode != 0
    assert not foreign.exists() and not submission[2].exists()


@pytest.mark.parametrize("output", ["/share/home/xhhuang24/results/manifest.json", "legacy/result.json"])
def test_foreign_or_legacy_outputs_never_submit(submission, output):
    script, _, recorder, _ = submission
    if not output.startswith("/"):
        output = str(script.parent / output)
    script.write_text("# properties = " + json.dumps({"output": [output]}) + "\ntrue\n")
    rejected = invoke(submission)
    assert rejected.returncode != 0 and "Unsafe or missing" in rejected.stderr
    assert not recorder.exists()


def test_symlinked_output_outside_owned_roots_never_submits(submission, tmp_path):
    script, _, recorder, _ = submission
    link = script.parent / "outside"
    # pytest's basetemp is deliberately inside project/tmp; choose a real
    # foreign target independently of TMPDIR while preserving the policy.
    with tempfile.TemporaryDirectory(prefix="tad-submit-foreign-", dir="/tmp") as foreign:
        link.symlink_to(foreign)
        script.write_text("# properties = " + json.dumps({"output": [str(link / "manifest.json")]}) + "\ntrue\n")
        rejected = invoke(submission)
        assert rejected.returncode != 0 and "Unsafe or missing" in rejected.stderr
        assert not recorder.exists()


def test_registry_lock_deadline_is_bounded_and_fail_closed(submission):
    spec = importlib.util.spec_from_file_location("submit_tad_job", HELPER)
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    logs = submission[1]
    holder_source = (
        "import fcntl,sys\n"
        "with open(sys.argv[1],'a') as held:\n"
        "    fcntl.flock(held,fcntl.LOCK_EX|fcntl.LOCK_NB)\n"
        "    print('locked',flush=True)\n"
        "    sys.stdin.readline()\n"
        "    fcntl.flock(held,fcntl.LOCK_UN)\n"
    )
    with subprocess.Popen([sys.executable, "-c", holder_source, str(logs / "submit.lock")],
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          text=True, close_fds=True) as holder:
        try:
            assert holder.stdout.readline().strip() == "locked"
            with pytest.raises(RuntimeError, match="registry is busy"):
                with helper.registry_lock(logs, timeout=0.05):
                    pytest.fail("contended registry must never permit submission")
        finally:
            holder.communicate("release\n", timeout=5)
    assert not submission[2].exists()
