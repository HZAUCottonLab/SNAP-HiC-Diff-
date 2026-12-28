"""Compute-only fixtures. Apply the source overlay to a full frozen source tree first.

TAD_PREPARATION_ORACLE must name the frozen original preparation source shipped
in this review package; these tests are not authorized on a login node.
"""
import importlib.util
import json
import os
from pathlib import Path
import shutil
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest
import yaml

import prepare_tad_staged as prep
import run_3dnetmod_staged as runner
from tad_errors import TadError


@pytest.fixture(autouse=True)
def compute_only():
    runner.require_compute_node()


@pytest.fixture
def oracle():
    source = Path(os.environ["TAD_PREPARATION_ORACLE"])
    assert runner.sha256(source) == "bac0fce4555459935a04203a4869946c1f49fbd8b84636783ff686ca541ba11e"
    spec = importlib.util.spec_from_file_location("frozen_original_preparation", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def source(tmp_path):
    path = tmp_path / "original.mcool"
    bins = pd.DataFrame(dict(chrom=["B", "B", "A"], start=[0, 4000, 0], end=[4000, 8000, 4000]))
    pixels = pd.DataFrame(dict(bin1_id=[0, 0, 2], bin2_id=[0, 2, 2], count=[10, 100, 10]))
    cooler.create_cooler(str(path) + "::/resolutions/4000", bins, pixels)
    with h5py.File(path, "r+") as handle:
        handle["resolutions/4000/bins"].create_dataset("weight", data=[2.0, 2.0, 10.0])
    return path


@pytest.fixture
def configuration(tmp_path):
    project = Path(prep.__file__).resolve().parents[1]
    # The complete compute overlay must retain the canonical production config.
    config = yaml.safe_load((project / "config/config-yjwang25.yaml").read_text())
    config["tad"]["code_dir"] = str(project / "scripts/staged_backend/python3_3dnetmod")
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def build(tmp_path, source, config, signal="raw", scale_artifact=None):
    path = prep.manifest(config, source, "S", signal, 4000, tmp_path / "run",
                         tmp_path / "input.json", tmp_path / "settings.txt", scale_artifact)
    return json.loads(path.read_text())


def test_scale_matches_frozen_original_with_trans_and_excluded_chrom(source, tmp_path, oracle, configuration):
    path = prep.scale(source, "S", 4000, tmp_path / "scale.json")
    value = prep.read_published(path)
    original = list(oracle.iter_pixels_as_triples(cooler.Cooler(value["input_uri"]), "balanced"))
    assert value["scale"].hex() == float(120 / 3040).hex()
    assert original == [(1, 1, 40.0 * value["scale"]), (1, 3, 2000.0 * value["scale"]), (3, 3, 1000.0 * value["scale"])]
    assert value["scale"] != 0.25  # B cis-only factor; A cis-only factor is 0.01.
    config = yaml.safe_load(configuration.read_text())
    config["tad"]["excluded_chromosomes"] = ["B"]
    configuration.write_text(yaml.safe_dump(config))
    run = build(tmp_path, source, configuration, "balanced", path)
    assert run["chrom_order"] == ["A"] and run["scale"] == value["scale"]
    assert value["kept_pixels"] == len(original) == 3


def test_raw_without_weights_never_computes_scale(source, tmp_path, configuration, monkeypatch, oracle):
    with h5py.File(source, "r+") as handle:
        del handle["resolutions/4000/bins/weight"]
    from staged_backend import tad_from_mcool
    monkeypatch.setattr(tad_from_mcool, "global_scale_artifact", lambda *a, **k: pytest.fail("raw computed a factor"))
    run = build(tmp_path, source, configuration)
    assert run["purpose"] == "production" and "reference_code_dir" not in run
    assert run["chrom_order"] == ["B", "A"] and "scale" not in run
    assert list(oracle.iter_pixels_as_triples(cooler.Cooler(run["input_uri"]), "raw")) == [(1, 1, 10.0), (1, 3, 100.0), (3, 3, 10.0)]
    monkeypatch.syspath_prepend(run["code_dir"])
    prepared = runner.prepare_run(run, tmp_path / "prepare")
    assert prepared["chrom_order"] == ["B", "A"]
    assert not any(Path(item["path"]).name == "benchmark_3dnetmod_staged.py" for item in prepared["source_hashes"])


@pytest.mark.parametrize("field,value", [("scale", 2.0), ("scale_hex", "0x1.0p+0"),
    ("resolution", 8000), ("input_uri", "/wrong.mcool::/resolutions/4000"),
    ("weight_path", "bins/other"), ("signal", "raw"), ("keep_rule", "cis only"),
    ("scope", "cis only"), ("reduction", "chunk sum")])
def test_semantic_scale_tampering_fails_even_with_updated_receipt(source, tmp_path, field, value):
    path = prep.scale(source, "S", 4000, tmp_path / "scale.json")
    data = json.loads(path.read_text())
    data[field] = value
    if field == "scale":
        data["scale_hex"] = float(value).hex()
    runner.write_json(path, data)
    runner.write_json(prep.receipt_path(path), runner.artifact(path))
    with pytest.raises(ValueError):
        prep.read_scale(path, prep.source_identity(source), str(source) + "::/resolutions/4000", 4000)


def test_detached_receipt_and_manifest_scale_hash_tampering(source, tmp_path, configuration):
    path = prep.scale(source, "S", 4000, tmp_path / "scale.json")
    run = build(tmp_path, source, configuration, "balanced", path)
    path.write_text(path.read_text() + " ")
    with pytest.raises(ValueError, match="receipt mismatch"):
        prep.read_published(path)
    with pytest.raises(ValueError, match="dependency changed"):
        prep.validate_production(run)


def test_same_size_restored_mtime_source_change_fails_content_and_worker_guard(source, tmp_path, configuration):
    run = build(tmp_path, source, configuration)
    stat = source.stat()
    with h5py.File(source, "r+") as handle:
        handle["resolutions/4000/pixels/count"][0] = 11
    assert source.stat().st_size == stat.st_size
    os.utime(source, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    assert source.stat().st_mtime_ns == stat.st_mtime_ns
    for full_content in (True, False):
        with pytest.raises(ValueError, match="source content/file identity changed"):
            prep.validate_production(run, full_content=full_content)
    assert prep.source_identity(source)["sha256"] != run["source_identity"]["sha256"]


def test_empty_raw_matches_original_error(source, tmp_path, configuration, oracle):
    with h5py.File(source, "r+") as handle:
        handle["resolutions/4000/pixels/count"][:] = 0
    with pytest.raises(TadError, match="TAD_EMPTY_INTERACTIONS"):
        oracle.write_interactions(tmp_path / "original.txt", oracle.iter_pixels_as_triples(cooler.Cooler(str(source) + "::/resolutions/4000"), "raw"), sample="S", signal="raw", resolution=4000)
    with pytest.raises(TadError, match="TAD_EMPTY_INTERACTIONS"):
        build(tmp_path, source, configuration)


@pytest.mark.parametrize("counts,exists", [([0.0, 0.0, 0.0], False),
    ([float("nan"), float("inf"), -float("inf")], False), ([0.0, float("nan"), 1.0], True)])
def test_bounded_raw_existence_matches_original_iterator(tmp_path, oracle, monkeypatch, counts, exists):
    path = tmp_path / "raw-existence.mcool"
    bins = pd.DataFrame(dict(chrom=["A", "A"], start=[0, 4000], end=[4000, 8000]))
    pixels = pd.DataFrame(dict(bin1_id=[0, 0, 1], bin2_id=[0, 1, 1], count=counts))
    cooler.create_cooler(str(path) + "::/resolutions/4000", bins, pixels, dtypes={"count": "float64"})
    clr = cooler.Cooler(str(path) + "::/resolutions/4000")
    monkeypatch.setattr(prep, "RAW_COUNT_BLOCK", 2)  # Positive count is in the second block.
    assert bool(list(oracle.iter_pixels_as_triples(clr, "raw"))) is exists
    assert prep.raw_has_interactions(clr) is exists


def test_empty_balanced_retains_failed_scale_attempt(source, tmp_path):
    with h5py.File(source, "r+") as handle:
        handle["resolutions/4000/bins/weight"][:] = 0
    with pytest.raises(TadError, match="TAD_EMPTY_INTERACTIONS"):
        prep.scale(source, "S", 4000, tmp_path / "scale.json")
    assert not (tmp_path / "scale.json").exists()
    attempts = list((tmp_path / "scale.json.attempts").glob("*/computed-scale.json"))
    assert len(attempts) == 1 and json.loads(attempts[0].read_text())["status"] == "empty-keep"


@pytest.mark.parametrize("count,weight,status", [(8e307, 1.0, "nonfinite-scale"), (1e307, 3.0, "nonpositive-scale")])
def test_nonfinite_and_zero_original_factors_are_explicitly_unsupported(tmp_path, oracle, count, weight, status):
    path = tmp_path / "overflow.mcool"
    bins = pd.DataFrame(dict(chrom=["A", "A"], start=[0, 4000], end=[4000, 8000]))
    pixels = pd.DataFrame(dict(bin1_id=[0, 0, 1], bin2_id=[0, 1, 1], count=[count] * 3))
    cooler.create_cooler(str(path) + "::/resolutions/4000", bins, pixels, dtypes={"count": "float64"})
    with h5py.File(path, "r+") as handle:
        handle["resolutions/4000/bins"].create_dataset("weight", data=[weight, weight])
    with np.errstate(over="ignore", invalid="ignore"):
        original = list(oracle.iter_pixels_as_triples(cooler.Cooler(str(path) + "::/resolutions/4000"), "balanced"))
        assert len(original) == 3
        assert all(np.isnan(item[2]) for item in original) if status == "nonfinite-scale" else all(item[2] == 0 for item in original)
        with pytest.raises(ValueError, match="unsupported original scale domain: " + status):
            prep.scale(path, "S", 4000, tmp_path / "scale.json")
    assert not (tmp_path / "scale.json").exists()


def test_missing_scale_weight_resolution_fail(source, tmp_path, configuration):
    with pytest.raises(ValueError, match="requires --scale-artifact"):
        build(tmp_path, source, configuration, "balanced")
    with pytest.raises(TadError, match="TAD_MISSING_RESOLUTION"):
        prep.scale(source, "S", 8000, tmp_path / "scale.json")
    with h5py.File(source, "r+") as handle:
        del handle["resolutions/4000/bins/weight"]
    with pytest.raises(TadError, match="TAD_MISSING_WEIGHT"):
        prep.scale(source, "S", 4000, tmp_path / "scale.json")


def test_original_chrom_order_exclusions_and_partial_coordinate_rejection():
    lengths = {"Z": 8000, "A": 4000, "B": 12000}
    assert prep.chromosome_selection(lengths, ["A"]) == ["Z", "B"]
    assert prep.chromosome_selection(lengths, [], [["B", 0, 12000], ["Z", 0, 8000]]) == ["Z", "B"]
    for regions in ([["Z", 0, 4000]], [["A", 0, 4000]], [["Z", 1, 8000]]):
        with pytest.raises(ValueError, match="full chromosomes only"):
            prep.chromosome_selection(lengths, ["A"], regions)


def test_verification_reference_is_still_mandatory(tmp_path):
    raw = dict(input_uri="x", sample="S", signal="raw", resolution=4000,
               settings={}, settings_path="x", tags=["a"] * 4, code_dir="x", run_root=str(tmp_path))
    with pytest.raises(ValueError, match="reference_code_dir"):
        runner.prepare_run(raw, tmp_path)


def test_absolute_badregion_original_tags_are_rejected(source, tmp_path, configuration):
    bed = tmp_path / "bad.bed"
    bed.write_text("B\t0\t4000\n")
    config = yaml.safe_load(configuration.read_text())
    config["tad"].update(badregionfilter=True, bad_region_bed=str(bed))
    configuration.write_text(yaml.safe_dump(config))
    with pytest.raises(ValueError, match="original tags contain unsafe"):
        build(tmp_path, source, configuration)
    assert not (tmp_path / "input.json").exists()


@pytest.fixture
def basename_badregion(tmp_path, configuration, monkeypatch):
    config = yaml.safe_load(configuration.read_text())
    code = tmp_path / "science"
    code.mkdir()
    for file in Path(config["tad"]["code_dir"]).iterdir():
        if file.is_file() and file.suffix in (".py", ".txt"):
            shutil.copyfile(file, code / file.name)
    bad = code / "bad.bed"
    bad.write_text("B\t0\t4000\n")
    config["tad"].update(code_dir=str(code), bad_region_bed="bad.bed")
    configuration.write_text(yaml.safe_dump(config))
    monkeypatch.chdir(tmp_path)  # No bad.bed here: original lookup falls back to code_dir.
    return configuration, bad


@pytest.mark.parametrize("filter_enabled", [True, False])
def test_safe_basename_preserves_original_tags_and_actual_qc_loader_binding(source, tmp_path, basename_badregion, monkeypatch, oracle, filter_enabled):
    config_path, bad = basename_badregion
    config = yaml.safe_load(config_path.read_text())
    config["tad"]["badregionfilter"] = filter_enabled
    config_path.write_text(yaml.safe_dump(config))
    run = build(tmp_path, source, config_path)
    assert run["settings"]["badregionfile"] == "bad.bed"
    assert run["settings"]["badregionfilter"] == str(filter_enabled)
    assert run["bad_region_input"] == runner.artifact(bad)
    original_settings = tmp_path / "original-settings.txt"
    oracle.render_settings(original_settings, sample="S", resolution=4000,
        d_config=config["tad"]["d"], bad_region_bed="bad.bed", badregionfilter=filter_enabled,
        excluded_chromosomes=config["tad"]["excluded_chromosomes"], processors=config["tad"]["threads"])
    assert Path(run["settings_path"]).read_bytes() == original_settings.read_bytes()
    assert run["tags"] == list(prep.settings_module(run["code_dir"], "create_tags")(str(original_settings)))[:4]
    assert str(bad) in runner.prepare_dependencies(run)
    monkeypatch.syspath_prepend(run["code_dir"])
    prepared = runner.prepare_run(run, tmp_path / "prepare")
    assert prepared["settings"] == run["settings"] and prepared["tags"] == run["tags"]
    import heatmap_removal
    import find_bad_regions
    from load_unqueriable import load_unqueriable
    loaded = []
    def load_actual(filename):
        rows = load_unqueriable(filename)
        loaded.append((filename, Path(filename).read_bytes(), rows))
        return rows
    monkeypatch.setattr(heatmap_removal, "load_unqueriable", load_actual)
    # Isolate only structural input metadata/unrelated matrix work. The original
    # heatmap file lookup, external loader, intersection and QC driver run below.
    monkeypatch.setattr(heatmap_removal, "load_region_start_end_coord", lambda _: ({"R": {"chrom": "B", "start": 0, "end": 604000}}, 4000))
    monkeypatch.setattr(heatmap_removal, "write_bad_subregions", lambda *args: None)
    work = tmp_path / "isolated-worker"
    work.mkdir()
    monkeypatch.chdir(work)
    monkeypatch.setenv("PY3_CODEDIR", str(tmp_path / "missing-code"))
    monkeypatch.setattr(find_bad_regions, "OUTDIR", str(work))
    result = runner.scientific_worker(dict(kind="qc", run=prepared, chrom="B", threads=1,
                                          inputs=[], region_ids=["B-group"]), work)
    assert loaded == [(str(bad), b"B\t0\t4000\n", [{"chrom": "B", "start": 0, "end": 4000}])]
    assert result["bad_regions"] == [{"R": "B-group"}]
    assert result["settings"]["badregionfile"] == str(bad)
    assert prepared["settings"]["badregionfile"] == "bad.bed"  # Captured tags/settings stay literal.
    if not filter_enabled:
        assert result["settings"]["badregionfilter"] == "True" and result["settings"]["diagonal_density"] == 0
    # Effective QC settings with the bound path must also be accepted on a later worker.
    next_work = tmp_path / "later-worker"
    next_work.mkdir()
    monkeypatch.chdir(next_work)
    monkeypatch.setattr(find_bad_regions, "OUTDIR", str(next_work))
    later = runner.scientific_worker(dict(kind="qc", run=prepared, settings=result["settings"],
        chrom="B", threads=1, inputs=[], region_ids=["B-group"]), next_work)
    assert later["settings"]["badregionfile"] == str(bad) and len(loaded) == 2


@pytest.mark.parametrize("damage", ["missing", "changed", "binding-removed"])
def test_badregion_bound_file_missing_or_changed_fails_prepare_resume_and_worker_checks(source, tmp_path, basename_badregion, monkeypatch, damage):
    config, bad = basename_badregion
    run = build(tmp_path, source, config)
    if damage == "missing":
        bad.unlink()
    elif damage == "changed":
        bad.write_text("B\t1\t4000\n")
    else:
        del run["bad_region_input"]
    monkeypatch.syspath_prepend(run["code_dir"])
    for full_content in (True, False):
        with pytest.raises(ValueError):
            prep.validate_production(run, full_content=full_content)
    with pytest.raises(ValueError):
        runner.prepare_run(run, tmp_path / "prepare")
    runner.write_json(tmp_path / "input.json", run)
    with pytest.raises(ValueError):
        runner.plan_resume(tmp_path / "input.json", tmp_path / "run")
    with pytest.raises(ValueError):
        runner.scientific_worker(dict(kind="qc", run=run, chrom="B", threads=1,
                                     inputs=[], region_ids=[]), tmp_path / "worker")


def test_manifest_receipt_settings_collision_fails_before_writes(source, tmp_path, configuration):
    build(tmp_path, source, configuration)
    output = tmp_path / "input.json"
    paths = (output, prep.receipt_path(output), tmp_path / "settings.txt")
    before = [(path.read_bytes(), path.stat().st_mtime_ns) for path in paths]
    attempts = sorted((tmp_path / "input.json.attempts").iterdir())
    with pytest.raises(ValueError, match="destinations must differ"):
        prep.manifest(configuration, source, "S", "raw", 4000, tmp_path / "run",
                      output, prep.receipt_path(output))
    assert [(path.read_bytes(), path.stat().st_mtime_ns) for path in paths] == before
    assert sorted((tmp_path / "input.json.attempts").iterdir()) == attempts


def test_successful_restart_reuses_bytes_and_mtime_and_partial_publication_recovers(source, tmp_path, configuration):
    path = prep.scale(source, "S", 4000, tmp_path / "scale.json")
    first = (path.read_bytes(), path.stat().st_mtime_ns)
    prep.scale(source, "S", 4000, path)
    assert (path.read_bytes(), path.stat().st_mtime_ns) == first
    build(tmp_path, source, configuration, "balanced", path)
    output, settings = tmp_path / "input.json", tmp_path / "settings.txt"
    first = [(item.read_bytes(), item.stat().st_mtime_ns) for item in (output, settings)]
    build(tmp_path, source, configuration, "balanced", path)
    assert [(item.read_bytes(), item.stat().st_mtime_ns) for item in (output, settings)] == first
    output.write_text('{"partial":')
    prep.receipt_path(output).unlink()
    build(tmp_path, source, configuration, "balanced", path)
    assert prep.read_published(output)["purpose"] == "production"
    assert any((output.parent / "input.json.attempts").glob("*/previous-input.json"))


def test_partial_scale_receipt_recovers_and_retains_prior_evidence(source, tmp_path):
    output = tmp_path / "scale.json"
    output.write_text('{"partial":')
    prep.scale(source, "S", 4000, output)
    assert prep.read_published(output)["status"] == "ready"
    assert any((tmp_path / "scale.json.attempts").glob("*/previous-scale.json"))


def test_output_cannot_overwrite_original_inputs(source, tmp_path, configuration):
    original = source.read_bytes()
    with pytest.raises(ValueError, match="cannot overwrite"):
        prep.scale(source, "S", 4000, source)
    with pytest.raises(ValueError, match="cannot overwrite"):
        prep.manifest(configuration, source, "S", "raw", 4000, tmp_path / "run", source, tmp_path / "settings.txt")
    assert source.read_bytes() == original


def test_wrong_uri_and_raw_factor_rejected(source, tmp_path, configuration):
    run = build(tmp_path, source, configuration)
    run["input_uri"] = str(source) + "::/resolutions/8000"
    with pytest.raises(ValueError, match="URI resolution"):
        prep.validate_production(run)
    run["input_uri"] = str(source) + "::/resolutions/4000"
    run["scale"] = 1.0
    with pytest.raises(ValueError, match="raw production"):
        prep.validate_production(run)


def test_production_cannot_silently_disable_validation(source, tmp_path, configuration):
    run = build(tmp_path, source, configuration)
    run["validation"] = True
    with pytest.raises(ValueError, match="cannot silently disable"):
        prep.validate_production(run)


# Portable persisted source identity. All cases remain compute-only and use the
# real producer, reader and runner; changing only observed device simulates hosts.
@pytest.mark.parametrize("signal", ["raw", "balanced"])
def test_portable_identity_reuses_scale_manifest_and_runner_fingerprints(source, tmp_path, configuration, monkeypatch, signal):
    scale = prep.scale(source, "S", 4000, tmp_path / "scale.json") if signal == "balanced" else None
    run = build(tmp_path, source, configuration, signal, scale)
    saved = json.loads(json.dumps(run))
    monkeypatch.syspath_prepend(run["code_dir"])
    prepared = runner.prepare_run(run, tmp_path / "prepare-before")
    fingerprints = [runner.stage_fingerprint(saved, "prepare", None, None, []),
                    runner.stage_fingerprint(prepared, "build", "B", None, [])]
    snapshots = [(p, p.read_bytes(), p.stat().st_mtime_ns) for p in
                 [tmp_path / "input.json", tmp_path / "settings.txt"] + ([scale] if scale else [])]
    real_stat = prep.source_stat
    monkeypatch.setattr(prep, "source_stat", lambda path: [real_stat(path)[0] + 100, *real_stat(path)[1:]])
    for full in (True, False):
        assert prep.validate_production(saved, full_content=full) == saved["source_identity"]
    if scale:
        from staged_backend import tad_from_mcool
        monkeypatch.setattr(tad_from_mcool, "global_scale_artifact", lambda *_: pytest.fail("device-only change recomputed scale"))
        assert prep.scale(source, "S", 4000, scale) == scale
        value = prep.read_scale(scale, prep.source_identity(source), saved["input_uri"], 4000)
        assert value["source"] == dict(path=str(source), size_bytes=source.stat().st_size, mtime_ns=source.stat().st_mtime_ns)
    assert build(tmp_path, source, configuration, signal, scale) == saved
    after = runner.prepare_run(json.loads(json.dumps(saved)), tmp_path / "prepare-after")
    assert after["input_identity"] == after["source_identity"] == saved["source_identity"]
    assert after["input_identity"]["stat"] == real_stat(source)[1:]
    assert fingerprints == [runner.stage_fingerprint(saved, "prepare", None, None, []),
                            runner.stage_fingerprint(after, "build", "B", None, [])]
    assert all((p.read_bytes(), p.stat().st_mtime_ns) == (data, mtime) for p, data, mtime in snapshots)


@pytest.mark.parametrize("damage", ["inode", "size", "mtime", "ctime", "path", "old-shape", "uri"])
def test_portable_source_fields_still_reject_in_content_and_worker_paths(source, tmp_path, configuration, damage):
    run = build(tmp_path, source, configuration)
    if damage in ("inode", "size", "mtime", "ctime"):
        run["source_identity"]["stat"][("inode", "size", "mtime", "ctime").index(damage)] += 1
    elif damage == "path":
        run["source_identity"]["path"] += ".wrong"
    elif damage == "old-shape":
        run["source_identity"]["stat"].insert(0, source.stat().st_dev)
    else:
        run["input_uri"] = str(source) + "::/resolutions/8000"
    for full in (True, False):
        with pytest.raises(ValueError, match="source content/file identity changed|URI resolution"):
            prep.validate_production(run, full_content=full)


def test_portable_source_sha_and_scale_mapping_still_reject(source, tmp_path, configuration):
    scale = prep.scale(source, "S", 4000, tmp_path / "scale.json")
    run = build(tmp_path, source, configuration, "balanced", scale)
    run["source_identity"]["sha256"] = "0" * 64
    with pytest.raises(ValueError, match="source content/file identity changed"):
        prep.validate_production(run)
    identity = prep.source_identity(source)
    for field in ("inode", "size", "mtime", "ctime", "path", "sha256", "old-shape"):
        bad = json.loads(json.dumps(identity))
        if field in ("inode", "size", "mtime", "ctime"):
            bad["stat"][("inode", "size", "mtime", "ctime").index(field)] += 1
        elif field == "old-shape":
            bad["stat"].insert(0, source.stat().st_dev)
        else:
            bad[field] += "bad"
        with pytest.raises(ValueError, match="scale.*identity"):
            prep.read_scale(scale, bad, run["input_uri"], 4000)
    value = prep.read_published(scale)
    value["source"]["size_bytes"] += 1
    runner.write_json(scale, value)
    runner.write_json(prep.receipt_path(scale), runner.artifact(scale))
    with pytest.raises(ValueError, match="scale identity"):
        prep.read_scale(scale, identity, run["input_uri"], 4000)


@pytest.mark.parametrize("operation,change_at", [("hash", 2), ("scale", 4), ("manifest", 4), ("metadata", 2)])
def test_device_change_during_each_operation_still_rejects(source, tmp_path, configuration, monkeypatch, operation, change_at):
    if operation == "metadata":
        # Make metadata valid first, so rejection cannot be caused by absent A06/A07.
        import tad_staged_public as public
        with h5py.File(source, "r+") as handle:
            del handle["resolutions/4000/chroms/name"]
            handle["resolutions/4000/chroms"].create_dataset("name", data=[b"HC04_A06", b"HC04_A07"])
        assert public.metadata(source, ["S/raw/4kb"])[0] == ["HC04_A06", "HC04_A07"]
    actual = prep.source_stat
    calls = []
    def changed(path):
        stat = actual(path)
        calls.append(stat)
        if len(calls) >= change_at:
            stat[0] += 100
        return stat
    monkeypatch.setattr(prep, "source_stat", changed)
    with pytest.raises(ValueError, match="source changed"):
        if operation == "hash":
            prep.source_identity(source)
        elif operation == "scale":
            prep.scale(source, "S", 4000, tmp_path / "scale.json")
        elif operation == "manifest":
            build(tmp_path, source, configuration)
        else:
            public.metadata(source, ["S/raw/4kb"])
    assert len(calls) == change_at
    assert not (tmp_path / "input.json").exists()
    assert not (tmp_path / "scale.json").exists()
