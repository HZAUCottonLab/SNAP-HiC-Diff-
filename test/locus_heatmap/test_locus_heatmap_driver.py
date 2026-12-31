"""Driver contracts; fake executables never submit a real cluster job."""
import json
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

REPO = Path(__file__).resolve().parents[2]


def _wrapper_tree(tmp_path):
    root = tmp_path / "checkout"
    scripts = root / "scripts" / "cluster"
    scripts.mkdir(parents=True)
    for name in ("prune_locus_heatmaps.dsub", "run_locus_heatmaps.dsub"):
        source = REPO / "scripts" / "cluster" / name
        if source.exists():
            # Relocate the fixed runtime prefix along with the copied wrapper,
            # so its real command construction resolves our fake executables.
            (scripts / name).write_text(source.read_text().replace(
                "/share/home/xhhuang24/biosoft/miniconda3/bin", str(root / "bin")
            ))
    (root / "config").mkdir()
    (root / "config" / "config.yaml").write_text("resolution: 4000\n")
    (root / "env").mkdir()
    (root / "env/SNAP-HiC-Diff.yaml").write_text("dependencies: [python=3.12]\n")
    shutil.copy2(REPO / "scripts/locus_heatmap_workflow.py", root / "scripts/locus_heatmap_workflow.py")
    heatmaps = root / "results/multiscale/r4000/A_vs_B/is_change/locus_heatmaps"
    heatmaps.mkdir(parents=True)
    image = heatmaps / "old.png"
    image.write_bytes(b"keep this figure")
    binaries = root / "bin"
    binaries.mkdir()
    snake = binaries / "snakemake"
    snake.write_text("#!/usr/bin/env python3\nimport json, os, sys\nfrom pathlib import Path\n"
                     "Path(os.environ['ARGV_CAPTURE']).write_text(json.dumps(sys.argv[1:]))\n"
                     "if 'MAPPING_CAPTURE' in os.environ:\n"
                     " import yaml\n"
                     " sys.path.insert(0, str(Path.cwd() / 'scripts'))\n"
                     " from locus_heatmap_workflow import heatmap_context\n"
                     " cfg = yaml.safe_load(Path(sys.argv[sys.argv.index('--configfile') + 1]).read_text())\n"
                     " for item in sys.argv[sys.argv.index('--config') + 1:]:\n"
                     "  if item.startswith('--'): break\n"
                     "  key, value = item.split('=', 1)\n"
                     "  cfg[key] = value\n"
                     " mapping = heatmap_context(cfg, Path.cwd())['COMPARISON_SAMPLES']\n"
                     " Path(os.environ['MAPPING_CAPTURE']).write_text(json.dumps(mapping))\n")
    snake.chmod(0o755)
    dsub = binaries / "dsub"
    dsub.write_text("#!/bin/bash\ntouch \"$SUBMIT_CAPTURE\"\nexit 91\n")
    dsub.chmod(0o755)
    prefix = root / "conda"
    prefix.mkdir()
    _prebuilt_environment(prefix, root / "env/SNAP-HiC-Diff.yaml")
    env = {**os.environ, "PATH": str(binaries) + os.pathsep + os.environ["PATH"],
           "CONDA_PREFIX_DIR": str(prefix), "ARGV_CAPTURE": str(root / "argv.json"),
           "SUBMIT_CAPTURE": str(root / "submitted"), "CONFIG": "config/config.yaml"}
    env.pop("DRY_RUN", None)
    return root, scripts, heatmaps, env


def _prebuilt_environment(prefix, yaml_path):
    digest = hashlib.md5(str(prefix.resolve()).encode() + yaml_path.read_bytes()).hexdigest()
    environment = prefix / (digest + "_")
    (environment / "bin").mkdir(parents=True)
    (environment / "bin/python").symlink_to(sys.executable)
    Path(str(environment) + ".env_setup_done").write_text("")
    return environment


@pytest.mark.parametrize("dry_run", [None, "0", "", "1", "invalid"])
def test_old_wrapper_honors_string_preview_switch(tmp_path, dry_run):
    root, scripts, heatmaps, env = _wrapper_tree(tmp_path)
    if dry_run is not None:
        env["DRY_RUN"] = dry_run
    before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in heatmaps.rglob("*") if p.is_file()}
    result = subprocess.run(["bash", str(scripts / "prune_locus_heatmaps.dsub"), "A_vs_B", "results"],
                            cwd=root, env=env, text=True, capture_output=True)
    if dry_run == "invalid":
        assert result.returncode == 2, result.stdout + result.stderr
        assert "DRY_RUN must be 0 or 1" in result.stderr
        assert not Path(env["ARGV_CAPTURE"]).exists()
    else:
        # This fake Snakemake writes no checkpoint. Production must refuse
        # completion in execute modes; real success is covered by repair tests.
        assert (result.returncode == 0) == (dry_run == "1"), result.stdout + result.stderr
        argv = json.loads(Path(env["ARGV_CAPTURE"]).read_text())
        assert ("-n" in argv) == (dry_run == "1"), argv
        assert ("-p" in argv) == (dry_run == "1"), argv
        if dry_run == "1":
            assert "preview finished" in result.stdout
        else:
            assert "execution finished" not in result.stdout
    assert not Path(env["SUBMIT_CAPTURE"]).exists()
    assert not (heatmaps / "prune_report.tsv").exists()
    assert not list(root.rglob("*config*.json"))
    assert {p: (p.read_bytes(), p.stat().st_mtime_ns)
            for p in heatmaps.rglob("*") if p.is_file()} == before


@pytest.mark.parametrize("mode", ["render", "repair", "prune", "preview"])
def test_driver_uses_isolated_entry_and_bounded_resources(tmp_path, mode):
    root, scripts, _, env = _wrapper_tree(tmp_path)
    driver = scripts / "run_locus_heatmaps.dsub"
    assert driver.is_file(), "dedicated heatmap driver is missing"
    result = subprocess.run(["bash", str(driver), "A_vs_B", "source", "results", "config/config.yaml", mode],
                            cwd=root, env=env, text=True, capture_output=True)
    assert (result.returncode == 0) == (mode == "preview"), result.stdout + result.stderr
    argv = json.loads(Path(env["ARGV_CAPTURE"]).read_text())
    assert Path(argv[argv.index("--snakefile") + 1]).name == "Snakefile.locus_heatmap"
    assert argv[argv.index("--local-cores") + 1] == "1"
    assert argv[argv.index("--cores") + 1] == "1"
    assert argv[argv.index("--jobs") + 1] == "2"
    assert "--allowed-rules" not in argv
    assert "--rerun-triggers" not in argv
    assert "locus_heatmap_source_outdir=source" in argv
    assert "outdir=results" in argv
    assert ("-n" in argv) == (mode == "preview")
    assert not Path(env["SUBMIT_CAPTURE"]).exists()


def test_old_wrapper_delegates_to_dedicated_entry(tmp_path):
    root, scripts, _, env = _wrapper_tree(tmp_path)
    env["DRY_RUN"] = "1"
    result = subprocess.run(["bash", str(scripts / "prune_locus_heatmaps.dsub"), "A_vs_B", "results"],
                            cwd=root, env=env, text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    argv = json.loads(Path(env["ARGV_CAPTURE"]).read_text())
    assert "--snakefile" in argv, argv
    assert Path(argv[argv.index("--snakefile") + 1]).name == "Snakefile.locus_heatmap"


@pytest.mark.parametrize("state", ["empty", "unrelated", "missing_python", "missing_marker", "changed_yaml", "automatic_unrelated"])
def test_driver_requires_exact_completed_prebuilt_environment(tmp_path, state):
    root, scripts, _, env = _wrapper_tree(tmp_path)
    prefix = Path(env["CONDA_PREFIX_DIR"])
    environment = next(prefix.glob("*_"))
    if state in {"empty", "unrelated", "automatic_unrelated"}:
        shutil.rmtree(prefix)
        prefix.mkdir()
        if state != "empty":
            unrelated = prefix / "unrelated_/bin"
            unrelated.mkdir(parents=True)
            (unrelated / "python").symlink_to(sys.executable)
    elif state == "missing_python":
        (environment / "bin/python").unlink()
    elif state == "missing_marker":
        Path(str(environment) + ".env_setup_done").unlink()
    else:
        (root / "env/SNAP-HiC-Diff.yaml").write_text("dependencies: [python=3.11]\n")
    if state == "automatic_unrelated":
        store = root / ".snakemake/conda"
        store.parent.mkdir()
        prefix.rename(store)
        env.pop("CONDA_PREFIX_DIR")
    result = subprocess.run(["bash", str(scripts / "run_locus_heatmaps.dsub"), "A_vs_B", "source", "results", "config/config.yaml", "preview"],
                            cwd=root, env=env, text=True, capture_output=True)
    assert result.returncode != 0, "unchecked environment reached Snakemake"
    assert "prebuilt environment" in result.stderr, result.stderr
    assert "SNAP-HiC-Diff.yaml" in result.stderr
    assert not Path(env["ARGV_CAPTURE"]).exists(), "Snakemake must never get a chance to install"
    assert not Path(env["SUBMIT_CAPTURE"]).exists()


def test_driver_discovers_exact_prebuilt_environment_without_override(tmp_path):
    root, scripts, _, env = _wrapper_tree(tmp_path)
    prefix = root / ".snakemake/conda"
    _prebuilt_environment(prefix, root / "env/SNAP-HiC-Diff.yaml")
    env.pop("CONDA_PREFIX_DIR")
    result = subprocess.run(["bash", str(scripts / "run_locus_heatmaps.dsub"), "A_vs_B", "source", "results", "config/config.yaml", "preview"],
                            cwd=root, env=env, text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    argv = json.loads(Path(env["ARGV_CAPTURE"]).read_text())
    assert argv[argv.index("--conda-prefix") + 1] == str(prefix)


def test_old_wrapper_pairs_override_reaches_workflow_context(tmp_path):
    root, scripts, _, env = _wrapper_tree(tmp_path)
    pairs = root / "config/override_pairs.yaml"
    pairs.write_text("comparisons:\n- {name: only_override, sample_a: actual_A, sample_b: actual_B}\n")
    env.update(PAIRS_FILE=str(pairs), DRY_RUN="1", MAPPING_CAPTURE=str(root / "mapping.json"))
    result = subprocess.run(["bash", str(scripts / "prune_locus_heatmaps.dsub")],
                            cwd=root, env=env, text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    argv = json.loads(Path(env["ARGV_CAPTURE"]).read_text())
    assert "only_override" in argv[-1]
    assert json.loads(Path(env["MAPPING_CAPTURE"]).read_text()) == {"only_override": ["actual_A", "actual_B"]}
