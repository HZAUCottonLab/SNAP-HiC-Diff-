"""Driver contracts; fake executables never submit a real cluster job."""
import json
import os
from pathlib import Path
import subprocess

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
    heatmaps = root / "results/multiscale/r4000/A_vs_B/is_change/locus_heatmaps"
    heatmaps.mkdir(parents=True)
    image = heatmaps / "old.png"
    image.write_bytes(b"keep this figure")
    binaries = root / "bin"
    binaries.mkdir()
    snake = binaries / "snakemake"
    snake.write_text("#!/usr/bin/env python3\nimport json, os, sys\nfrom pathlib import Path\n"
                     "Path(os.environ['ARGV_CAPTURE']).write_text(json.dumps(sys.argv[1:]))\n")
    snake.chmod(0o755)
    dsub = binaries / "dsub"
    dsub.write_text("#!/bin/bash\ntouch \"$SUBMIT_CAPTURE\"\nexit 91\n")
    dsub.chmod(0o755)
    prefix = root / "conda"
    prefix.mkdir()
    env = {**os.environ, "PATH": str(binaries) + os.pathsep + os.environ["PATH"],
           "CONDA_PREFIX_DIR": str(prefix), "ARGV_CAPTURE": str(root / "argv.json"),
           "SUBMIT_CAPTURE": str(root / "submitted"), "CONFIG": "config/config.yaml"}
    env.pop("DRY_RUN", None)
    return root, scripts, heatmaps, env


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
        assert result.returncode == 0, result.stdout + result.stderr
        argv = json.loads(Path(env["ARGV_CAPTURE"]).read_text())
        assert ("-n" in argv) == (dry_run == "1"), argv
        assert ("-p" in argv) == (dry_run == "1"), argv
        assert ("preview finished" if dry_run == "1" else "execution finished") in result.stdout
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
    assert result.returncode == 0, result.stdout + result.stderr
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
