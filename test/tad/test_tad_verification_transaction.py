"""COMPUTE-PENDING: ordinary verification duplication and integrity baseline.

No trace/scientific imports. Run on a reviewed compute node; this draft has no
activated deduplication. STAGED_VERIFY_WRAPPER can select an integrated wrapper.
"""
from collections import Counter
import importlib.util
import json
import os
from pathlib import Path

import pytest


WRAPPER = Path(os.environ.get("STAGED_VERIFY_WRAPPER", str(
    Path(__file__).resolve().parents[2] / "scripts/run_3dnetmod_staged.py")))
SPEC = importlib.util.spec_from_file_location("verification_draft", WRAPPER)
staged = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(staged)


def node(directory, name, parents=(), stage=None):
    product = directory / (name + ".txt")
    product.write_text("product-" + name)
    marker = directory / (name + ".json")
    staged.publish_manifest(marker, {
        "stage": stage or name, "fingerprint": name,
        "artifacts": [staged.artifact(product)],
        "upstream": [staged.artifact(parent) for parent in parents],
        "result": {"items": []},
    })
    return marker, product


def diamond(directory):
    a, ap = node(directory, "a", stage="prepare")
    b, bp = node(directory, "b", [a], stage="gps-mmcp")
    c, cp = node(directory, "c", [a], stage="gps-mmcp")
    d, dp = node(directory, "d", [b, c])
    return [a, b, c, d], [ap, bp, cp, dp]


def measure(monkeypatch, manifests):
    """Observe real sha256 reads and real JSON reads, without changing helpers."""
    hashes, visits = [], []
    original_hash, original_open, original_text = staged.sha256, Path.open, Path.read_text
    watched = {str(path.resolve()) for path in manifests}

    class Reader:
        def __init__(self, handle, event):
            self.handle, self.event = handle, event

        def __enter__(self):
            self.handle.__enter__()
            return self

        def __exit__(self, *args):
            return self.handle.__exit__(*args)

        def read(self, *args):
            data = self.handle.read(*args)
            self.event["bytes"] += len(data)
            return data

    def counted_hash(path):
        hashes.append({"path": str(Path(path).resolve()), "bytes": 0})
        return original_hash(path)

    def counted_open(path, mode="r", *args, **kwargs):
        handle = original_open(path, mode, *args, **kwargs)
        if mode == "rb" and hashes and hashes[-1]["path"] == str(path.resolve()):
            return Reader(handle, hashes[-1])
        return handle

    def counted_text(path, *args, **kwargs):
        if str(path.resolve()) in watched:
            visits.append(str(path.resolve()))
        return original_text(path, *args, **kwargs)

    monkeypatch.setattr(staged, "sha256", counted_hash)
    monkeypatch.setattr(Path, "open", counted_open)
    monkeypatch.setattr(Path, "read_text", counted_text)
    return hashes, visits


def assert_measurement(hashes, visits, expected_hashes, expected_visits):
    expected_hashes = Counter({str(path.resolve()): count for path, count in expected_hashes.items()})
    expected_visits = Counter({str(path.resolve()): count for path, count in expected_visits.items()})
    assert Counter(item["path"] for item in hashes) == expected_hashes
    assert Counter(visits) == expected_visits
    assert sum(item["bytes"] for item in hashes) == sum(
        Path(path).stat().st_size * count for path, count in expected_hashes.items())


def test_none_branch_avoids_unused_resolution(tmp_path, monkeypatch):
    value = tmp_path / "value"
    value.write_bytes(b"actual bytes")
    expected = staged.sha256(value)
    def no_resolution(*args, **kwargs):
        raise AssertionError("uncached content hashing must not resolve an unused cache key")
    monkeypatch.setattr(Path, "resolve", no_resolution)
    assert staged.checked_hash(value) == expected
    with pytest.raises(FileNotFoundError):
        staged.checked_hash(tmp_path / "missing")


def test_supplied_checks_keep_existing_resume_semantics(tmp_path, monkeypatch):
    value = tmp_path / "value"
    value.write_bytes(b"same")
    checks = {"hashes": {}, "manifests": {}}
    original = staged.sha256
    calls = []
    def counted(path):
        calls.append(path)
        return original(path)
    monkeypatch.setattr(staged, "sha256", counted)
    assert staged.checked_hash(value, checks) == staged.checked_hash(value, checks)
    assert len(calls) == 1
    # This establishes unchanged compatibility, not mutable-file safety.


def test_nontraced_diamond_counts_actual_uncached_work(tmp_path, monkeypatch):
    (a, b, c, d), (ap, bp, cp, dp) = diamond(tmp_path)
    hashes, visits = measure(monkeypatch, [a, b, c, d])
    staged.verify_manifest(d)
    assert_measurement(hashes, visits,
        {ap: 2, bp: 1, cp: 1, dp: 1, a: 2, b: 1, c: 1},
        {a: 2, b: 1, c: 1, d: 1})
    first_hashes, first_visits = list(hashes), list(visits)
    hashes.clear()
    visits.clear()
    staged.verify_manifest(d)
    assert hashes == first_hashes and visits == first_visits
    print(json.dumps({"boundary": "ordinary-diamond-invocation", "hash_calls": len(hashes),
                      "hash_bytes": sum(item["bytes"] for item in hashes),
                      "manifest_reads": len(visits), "shared_ancestor_reads": visits.count(str(a))}))


def test_real_stage_has_independent_entry_and_publication(tmp_path, monkeypatch):
    (a, b, c, d), (ap, bp, cp, dp) = diamond(tmp_path)
    source = tmp_path / "input.mcool"
    source.write_text("fixture, never opened as Cooler")
    stat = source.stat()
    run = {"run_root": str(tmp_path / "run"), "source_hashes": [], "settings_inputs": [],
           "input_identity": {"path": str(source), "stat": [stat.st_size, stat.st_mtime_ns]},
           "chrom_order": [], "superregions": [], "batches": []}
    incoming = tmp_path / "incoming.json"
    incoming.write_text(json.dumps(run))
    monkeypatch.setattr(staged.platform, "node", lambda: "compute-fixture")
    monkeypatch.setattr(staged, "upstream_paths", lambda *args: [b, c])
    success = tmp_path / "run/hsvm-order/manifest.json"
    hashes, visits = measure(monkeypatch, [a, b, c, d, success])
    phases = {}
    executions = {"worker": 0, "publication": 0}

    def worker(spec, work):
        executions["worker"] += 1
        phases["entry"] = (list(hashes), list(visits))
        hashes.clear()
        visits.clear()
        work.mkdir(parents=True)
        output = work / "actual.txt"
        output.write_text("science fixture output")
        return {"artifacts": [staged.artifact(output)]}

    original_publish = staged.publish_manifest
    def publication(path, payload):
        executions["publication"] += 1
        hashes.clear()
        visits.clear()
        result = original_publish(path, payload)
        phases["publication"] = (list(hashes), list(visits), payload)
        return result

    monkeypatch.setattr(staged, "launch_worker", worker)
    monkeypatch.setattr(staged, "publish_manifest", publication)
    staged.run_stage("hsvm-order", incoming, tmp_path / "run/hsvm-order", 1)
    upstream_counts = {ap: 2, bp: 1, cp: 1, a: 2, b: 1, c: 1}
    assert_measurement(*phases["entry"], upstream_counts, {a: 2, b: 1, c: 1})
    pub_hashes, pub_visits, payload = phases["publication"]
    output_counts = {Path(record["path"]): 1 for record in payload["artifacts"]}
    assert_measurement(pub_hashes, pub_visits, {**upstream_counts, **output_counts}, {a: 2, b: 1, c: 1})
    assert executions == {"worker": 1, "publication": 1}
    published = success.read_bytes()
    hashes.clear()
    visits.clear()
    reused = staged.run_stage("hsvm-order", incoming, success.parent, 1)
    assert reused == success and success.read_bytes() == published
    assert executions == {"worker": 1, "publication": 1}
    phases["restart"] = (list(hashes), list(visits))
    restart_upstream_counts = {path: count * 2 for path, count in upstream_counts.items()}
    assert_measurement(*phases["restart"], {**restart_upstream_counts, **output_counts},
                       {a: 4, b: 2, c: 2, success: 1})
    for boundary, (calls, reads, *_) in phases.items():
        print(json.dumps({"boundary": boundary, "hash_calls": len(calls),
                          "hash_bytes": sum(item["bytes"] for item in calls), "manifest_reads": len(reads),
                          "hashes": calls, "manifest_paths": reads}))


@pytest.mark.parametrize("change", ["corrupt", "missing", "replace", "symlink"])
def test_fresh_publication_and_next_invocation_reject_mutation(tmp_path, change):
    (a, b, c, d), (ap, bp, cp, dp) = diamond(tmp_path)
    staged.verify_manifest(d)  # entry
    old = ap.stat()
    replacement = tmp_path / "replacement"
    replacement.write_bytes(b"!" * old.st_size)
    if change == "missing":
        ap.unlink()
    elif change == "replace":
        replacement.replace(ap)
        os.utime(ap, ns=(old.st_atime_ns, old.st_mtime_ns))
    elif change == "symlink":
        ap.unlink()
        ap.symlink_to(replacement)
    else:
        ap.write_bytes(b"!" * old.st_size)
        os.utime(ap, ns=(old.st_atime_ns, old.st_mtime_ns))
    destination = tmp_path / "new-success.json"
    with pytest.raises((ValueError, OSError)):
        staged.publish_manifest(destination, {
            "artifacts": [staged.artifact(dp)], "upstream": [staged.artifact(d)]})
    assert not destination.exists()
    with pytest.raises((ValueError, OSError)):
        staged.verify_manifest(d)  # independent invocation/restart


@pytest.mark.parametrize("change", ["missing-manifest", "corrupt-json", "conflicting-digest"])
def test_actual_recursive_helpers_reject_bad_references(tmp_path, change):
    (a, b, c, d), products = diamond(tmp_path)
    if change == "missing-manifest":
        a.unlink()
    elif change == "corrupt-json":
        a.write_text("{broken")
        # Make the digest match the broken bytes, so the parser is actually reached.
        for marker in (b, c):
            payload = json.loads(marker.read_text())
            payload["upstream"] = [staged.artifact(a)]
            staged.write_json(marker, payload)
        payload = json.loads(d.read_text())
        payload["upstream"] = [staged.artifact(b), staged.artifact(c)]
        staged.write_json(d, payload)
    else:
        payload = json.loads(c.read_text())
        payload["upstream"][0]["sha256"] = "0" * 64
        staged.write_json(c, payload)
        payload = json.loads(d.read_text())
        payload["upstream"] = [staged.artifact(b), staged.artifact(c)]
        staged.write_json(d, payload)
    with pytest.raises((ValueError, OSError)):
        staged.verify_manifest(d)


def test_actual_cycle_guard_rejects_before_digest_comparison(tmp_path):
    marker, _ = node(tmp_path, "self")
    # There is no practical SHA fixed point for a self-reference. Exercise the
    # existing recursion guard through its real _seen interface instead.
    with pytest.raises(ValueError, match="cyclic"):
        staged.verify_manifest(marker, _seen={marker.resolve()})


def test_mutable_shared_ancestor_is_freshly_hashed_on_each_visit(tmp_path, monkeypatch):
    (a, b, c, d), (ap, bp, cp, dp) = diamond(tmp_path)
    original = staged.sha256
    visits = []
    def change_after_first_hash(path):
        digest = original(path)
        if Path(path) == ap:
            visits.append(path)
            if len(visits) == 1:
                stat = ap.stat()
                ap.write_bytes(b"!" * stat.st_size)
                os.utime(ap, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        return digest
    monkeypatch.setattr(staged, "sha256", change_after_first_hash)
    with pytest.raises(ValueError, match="hash"):
        staged.verify_manifest(d)
    assert len(visits) == 2


def test_resume_keeps_exact_bad_producer_and_descendant_propagation(tmp_path, monkeypatch):
    monkeypatch.setattr(staged.platform, "node", lambda: "compute-fixture")
    source, settings, input_file = [tmp_path / name for name in ("kernel.py", "settings.txt", "input.mcool")]
    for path in (source, settings, input_file):
        path.write_text("fixture " + path.name)
    monkeypatch.setattr(staged, "source_records", lambda directory, checks=None, production=False: [staged.artifact(source, checks)])
    monkeypatch.setattr(staged, "prepare_dependencies", lambda run: [])
    root = tmp_path / "run"
    raw = {"run_root": str(root), "input_uri": str(input_file), "settings_path": str(settings),
           "settings": {}, "code_dir": str(tmp_path), "reference_code_dir": str(tmp_path)}
    incoming = staged.write_json(tmp_path / "incoming.json", raw)
    regions = [{"id": "chr1.%d" % i, "chrom": "chr1", "windows": []} for i in (1, 2)]
    stat = input_file.stat()
    run = dict(raw, chrom_order=["chr1"], superregions=regions,
               batches=[{"id": "b%d" % i, "chrom": "chr1", "superregions": [region["id"]], "cpus": 1}
                        for i, region in enumerate(regions, 1)],
               source_hashes=[staged.artifact(source)], settings_inputs=[staged.artifact(settings)],
               input_identity={"path": str(input_file), "stat": [stat.st_size, stat.st_mtime_ns]})
    tasks = [("prepare", None, None), ("build-windows", "chr1", "b1"), ("build-windows", "chr1", "b2"),
             ("qc", "chr1", None), ("max-gamma", "chr1", None), ("gps-mmcp", "chr1", "b1"),
             ("gps-mmcp", "chr1", "b2"), ("hsvm-order", None, None), ("hsvm", "chr1", None),
             ("collect", None, None)]
    markers, products = {}, {}
    for stage, chrom, batch in tasks:
        directory = staged.stage_directory(run, stage, chrom, batch)
        directory.mkdir(parents=True)
        product = directory / "product.txt"
        product.write_text("valid " + str(directory))
        upstream = staged.upstream_paths(run, stage, chrom, batch)
        data = [staged.verify_manifest(path) for path in upstream]
        result = {}
        records = [staged.artifact(product)]
        if stage == "collect":
            for field, leaf in (("bed", "tads.bed"), ("bedpe", "tads.bedpe"), ("boundaries", "boundaries.bed")):
                output = directory / leaf
                output.write_text("stable final fixture")
                result[field] = str(output)
                records.append(staged.artifact(output))
        markers[stage, batch] = staged.publish_manifest(directory / "manifest.json", {
            "stage": stage, "run": run, "result": result, "artifacts": records,
            "upstream": [staged.artifact(path) for path in upstream],
            "fingerprint": staged.stage_fingerprint(raw if stage == "prepare" else run,
                                                    stage, chrom, batch, data),
        })
        products[stage, batch] = product
    assert staged.plan_resume(incoming, root)["force_targets"] == []
    untouched = {str(path): path.read_bytes() for path in markers.values()}
    bad = products["build-windows", "b1"]
    stat = bad.stat()
    bad.write_bytes(b"!" * stat.st_size)
    os.utime(bad, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    repair = staged.plan_resume(incoming, root)
    assert repair["force_targets"] == [str(markers["build-windows", "b1"])]
    assert [reason["stage"] for reason in repair["reasons"]] == ["build-windows"]
    assert {str(path): path.read_bytes() for path in markers.values()} == untouched
