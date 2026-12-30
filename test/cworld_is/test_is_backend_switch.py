"""Choosing the insulation backend, and refusing output folders that hold results of the other one."""
import os
from pathlib import Path
import re
import subprocess
import sys

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from cworld_is_backend import MixedBackendError, check_output_root, parse_backend
from cworld_is_config import ConfigError


def config(**extra):
    return {"meltron": {"cworld_is": extra}}


def test_missing_key_is_reference_and_other_values_are_errors():
    assert parse_backend(config()) == "reference"
    assert parse_backend(config(backend="reference")) == "reference"
    assert parse_backend(config(backend="banded")) == "banded"
    for wrong in ("Banded", "", None, True, 1, ["banded"]):
        with pytest.raises(ConfigError):
            parse_backend(config(backend=wrong))


def results(root, manifest=False, record=False, merged=False):
    folder = root / "cworld_insulation/s"
    folder.mkdir(parents=True)
    if manifest:
        (folder / "s__c.is_manifest.tsv").write_text("x")
    if record:
        (folder / "s__c.backend.json").write_text('{"backend": "banded"}')
    if merged:
        (root / "IS/s").mkdir(parents=True)
        (root / "IS/s/s_IS.tsv").write_text("x")


@pytest.mark.parametrize("backend, files, allowed", [
    ("banded", {}, True), ("reference", {}, True),
    ("banded", dict(manifest=True), False), ("banded", dict(merged=True), False),
    ("banded", dict(manifest=True, record=True, merged=True), True),
    ("reference", dict(manifest=True, merged=True), True),
    ("reference", dict(manifest=True, record=True), False), ("reference", dict(record=True), False),
])
def test_output_root_of_the_other_backend_is_refused(tmp_path, backend, files, allowed):
    results(tmp_path, **files)
    if allowed:
        check_output_root(tmp_path, backend)
    else:
        with pytest.raises(MixedBackendError, match="new output folder"):
            check_output_root(tmp_path, backend)


def dry_run(tmp_path, backend):
    work = tmp_path / "work"
    (work / "data").mkdir(parents=True)
    (work / "config").mkdir()
    (work / "Snakefile").write_bytes((REPO / "Snakefile").read_bytes())
    (work / "config/benchmark_sample_units.tsv").symlink_to(REPO / "config/benchmark_sample_units.tsv")
    for name in ("scripts", "rules", "env"):
        (work / name).symlink_to(REPO / name)
    out = tmp_path / "out"
    settings = yaml.safe_load((REPO / "config/config.yaml").read_text())
    settings.update(outdir=str(out), tmpdir=str(tmp_path / "tmp"))
    settings["tad"]["enabled"] = settings["is_boundary_annotation"]["enabled"] = False
    settings["locus_heatmap"]["enabled"] = False
    if backend:
        settings["meltron"]["cworld_is"]["backend"] = backend
    (work / "config/config.yaml").write_text(yaml.safe_dump(settings))
    (work / "config/chroms.yaml").write_text("chroms: [HC04_A01, HC04_A02]\n")
    cool = work / "data/s.mcool"
    cool.touch()
    for table in ("manifest.tsv", "manifest_mcool.tsv"):
        (work / "data" / table).write_text(f"sample_id\tcool_uri\tassembly\ns\t{cool}\tHC04\n")
    (work / "data/window_compare_pairs.yaml").write_text("comparisons: []\n")
    marks = out / "logs/convert_to_mcool"
    marks.mkdir(parents=True, exist_ok=True)
    done = subprocess.run(["snakemake", "-n", "-p", "--rerun-triggers", "mtime", "--configfile", "config/config.yaml",
                           "--", str(out / "IS/s/s_IS.tsv")], cwd=work, capture_output=True, text=True)
    return done.returncode, done.stdout + done.stderr


@pytest.mark.parametrize("backend, script, other", [
    (None, "matrix2insulation.pl", "compute_is_banded.py"), ("reference", "matrix2insulation.pl", "compute_is_banded.py"),
    ("banded", "compute_is_banded.py", "matrix2insulation.pl")])
def test_each_backend_plans_its_own_program(tmp_path, backend, script, other):
    code, plan = dry_run(tmp_path, backend)
    assert code == 0, plan
    assert plan.count(script) == 2 and other not in plan
    rule = "compute_IS_chrom_banded" if backend == "banded" else "compute_IS_chrom"
    assert re.search(rf"^\s*{rule}\s+2\s*$", plan, re.M), plan


def test_workflow_stops_on_an_invalid_backend_and_on_a_mixed_folder(tmp_path):
    code, plan = dry_run(tmp_path / "a", "fast")
    assert code != 0 and "backend" in plan
    results(tmp_path / "b/out", manifest=True, merged=True)
    code, plan = dry_run(tmp_path / "b", "banded")
    assert code != 0 and "new output folder" in plan
