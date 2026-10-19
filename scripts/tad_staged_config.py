"""Small, stdlib-only adapters and launch checks for the shared TAD rules.

Scientific content verification is performed by plan_resume on a compute node.
This module checks its nonce/stat contract, never hashes an mcool while parsing.
"""
import fcntl
import hashlib
import json
import os
from pathlib import Path


# Imported lazily: this module is used while a Snakefile parses, and the cluster
# module reads the CPU-budget environment at import time.
def budget():
    import tad_staged_cluster
    return tad_staged_cluster


STAGE_DIRS = ("prepare", "build", "qc", "max-gamma", "gps-mmcp", "hsvm-order", "hsvm", "collect")


def run_key(sample, signal, resolution_label):
    values = (sample, signal, resolution_label)
    if any(not isinstance(value, str) or not value or Path(value).name != value or value in (".", "..")
           for value in values):
        raise ValueError("unsafe staged run key")
    return "/".join(values)


def owned_root(path, project):
    """Confine staged output to the project tree.

    The earlier account-migration guard also rejected any path under
    ``/share/home/xhhuang24/``. That prefix is now where this checkout lives,
    so the check rejected every legal path and no staged run could start.
    Containment in ``project`` is the property that actually matters.
    """
    path = Path(path).resolve()
    project = Path(project).resolve()
    if not path.is_relative_to(project) or "legacy" in path.parts:
        raise ValueError("staged results must be in this account's project")
    return path


def manifest_binding(manifest, root, key):
    value = json.loads(Path(manifest).read_text())
    actual = run_key(value["sample"], value["signal"], str(int(value["resolution"]) // 1000) + "kb")
    if actual != key or Path(value["run_root"]).resolve() != Path(root).resolve():
        raise ValueError("manifest does not belong to this sample/signal/resolution/root")
    return value


def check_resume(plan, nonce, manifest, root):
    value = json.loads(Path(plan).read_text())
    if (not nonce or value.get("nonce") != nonce or value.get("manifest") != str(Path(manifest).resolve())
            or value.get("run_root") != str(Path(root).resolve())):
        raise ValueError("resume receipt does not match this launch; use the staged launcher")
    if not value.get("identity") or not isinstance(value.get("force_targets"), list):
        raise ValueError("incomplete resume receipt")
    for item in value["identity"]:
        stat = Path(item["path"]).stat()
        if [stat.st_size, stat.st_mtime_ns] != item["stat"]:
            raise ValueError("resume input/source/settings changed after preflight; use the staged launcher")
    return value


def check_controller(section, project):
    """A matching live, externally held flock is required; never create a lease."""
    nonce = section.get("launch_nonce")
    if not nonce or nonce != os.environ.get("TAD_LAUNCH_NONCE"):
        raise ValueError("production TAD controller launch nonce is required")
    lease = section.get("controller_lease", {})
    value = json.loads(Path(lease["receipt"]).read_text())
    if (value.get("nonce") != lease.get("nonce") or value.get("nonce") != nonce
            or value.get("project") != str(Path(project).resolve()) or value.get("state") != "active"
            or value.get("controller_cpus") != budget().CONTROLLER_CPUS
            or value.get("worker_cpus") != budget().worker_budget("cluster")):
        raise ValueError("production controller lease/budget mismatch")
    with Path(lease["lock"]).open("r") as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return
        raise ValueError("production controller lease is not held by a live launcher")


def force_targets_applied(receipt, argv):
    """Reject a valid receipt whose repair targets were omitted from the command."""
    supplied = []
    if "--forcerun" in argv:
        for value in argv[argv.index("--forcerun") + 1:]:
            if value.startswith("--"):
                break
            supplied.append(str(Path(value).resolve()))
    if not set(receipt["force_targets"]).issubset(supplied):
        raise ValueError("resume repair targets must be passed as concrete --forcerun paths")


def check_worker_budget(argv):
    expected = f"tad_cpu={budget().worker_budget('cluster')}"
    if "--resources" not in argv:
        raise ValueError(f"production DAG requires --resources {expected}")
    tokens = []
    for value in argv[argv.index("--resources") + 1:]:
        if value.startswith("--"):
            break
        tokens.append(value)
    if expected not in tokens or any(value.startswith("tad_cpu=") and value != expected for value in tokens):
        raise ValueError(f"production DAG requires one shared {budget().worker_budget('cluster')}-CPU worker budget")


def source_key(path):
    """Path identity only for scheduling; producer verifies actual source content."""
    return hashlib.sha256(str(Path(path).resolve()).encode()).hexdigest()


def check_legacy_reuse(path, nonce, key, outputs, tad_config, mcool):
    """Consume compute-only, read-only legacy validation; never invent provenance."""
    value = json.loads(Path(path).read_text())
    if (value.get("kind") != "legacy-reuse" or value.get("nonce") != nonce
            or value.get("run_key") != key or value.get("effective_tad") != json.loads(json.dumps(tad_config))
            or value.get("mcool") != str(Path(mcool).resolve())
            or value.get("outputs") != [str(Path(item).resolve()) for item in outputs]
            or not value.get("identity") or not value.get("ready_flag")):
        raise ValueError("legacy reuse must be explicitly validated for current settings/source/outputs")
    required = {str(Path(item).resolve()) for item in outputs + [mcool, value["ready_flag"]]}
    records = {item["path"]: item for item in value["identity"]}
    if not required.issubset(records):
        raise ValueError("legacy reuse receipt is missing output/source/ready identities")
    for item in records.values():
        stat = Path(item["path"]).stat()
        if [stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns] != item["stat"]:
            raise ValueError("legacy reuse input/output changed after validation")
        if not item.get("sha256"):
            raise ValueError("legacy reuse receipt must include compute-verified content hashes")
    return value


def publication_receipt(path, outputs, inputs):
    # Called only inside a 1-CPU worker, never during Snakefile parsing.
    from run_3dnetmod_staged import artifact, require_compute_node, write_json
    require_compute_node()
    return write_json(path, {"schema_version": 1, "outputs": [artifact(value) for value in outputs],
                             "inputs": [artifact(value) for value in inputs]})


def publish(root, bed, bedpe):
    """Atomically copy the unchanged collect files; publish provenance last."""
    import shutil
    import uuid
    from run_3dnetmod_staged import require_compute_node
    require_compute_node()
    root = Path(root)
    for source, target in ((root / "collect/tads.bed", Path(bed)), (root / "collect/tads.bedpe", Path(bedpe))):
        target.parent.mkdir(parents=True, exist_ok=True)
        temporary = target.with_name(target.name + ".tmp-" + uuid.uuid4().hex)
        shutil.copyfile(source, temporary)
        temporary.replace(target)
    publication_receipt(root / "public/manifest.json", [bed, bedpe], [root / "collect/manifest.json"])


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    command = commands.add_parser("publish")
    for name in ("root", "bed", "bedpe"):
        command.add_argument("--" + name, required=True)
    command = commands.add_parser("record")
    command.add_argument("--receipt", required=True)
    command.add_argument("--outputs", nargs="+", required=True)
    command.add_argument("--inputs", nargs="+", required=True)
    args = vars(parser.parse_args())
    command = args.pop("command")
    if command == "publish":
        publish(**args)
    else:
        publication_receipt(args["receipt"], args["outputs"], args["inputs"])
