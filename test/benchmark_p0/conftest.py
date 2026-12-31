"""Shared fixtures of the P0 benchmark tests."""
from copy import deepcopy
import os
from pathlib import Path
import re
import subprocess

import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]


@pytest.fixture
def plan(tmp_path):
    """Dry-run the real Snakefile on empty placeholder inputs."""
    work = tmp_path / "work"
    (work / "data").mkdir(parents=True)
    (work / "config").mkdir()
    # Keep Snakefile-relative persistence (including .snakemake) in the fixture.
    (work / "Snakefile").write_bytes((REPO / "Snakefile").read_bytes())
    (work / "config/benchmark_sample_units.tsv").symlink_to(REPO / "config/benchmark_sample_units.tsv")
    for name in ("scripts", "rules", "env"):
        (work / name).symlink_to(REPO / name, target_is_directory=True)
    rows = []
    for sample in ("H1398", "L134"):
        mcool = work / "data" / f"{sample}.mcool"
        mcool.touch()
        rows.append((sample, mcool, "cotton"))
    manifest = pd.DataFrame(rows, columns=["sample_id", "cool_uri", "assembly"])
    for name in ("manifest.tsv", "manifest_mcool.tsv"):
        manifest.to_csv(work / "data" / name, sep="\t", index=False)
    (work / "data" / "window_compare_pairs.yaml").write_text(
        (REPO / "data" / "window_compare_pairs.yaml").read_text())
    (work / "config" / "chroms.yaml").write_text("chroms: [HC04_A01]\n")

    def run(config, *targets):
        config = deepcopy(config)
        for number, preset in enumerate(config["knn_empirical_pvalue"]["background_presets"]):
            preset["file"] = str(work / f"background_{number}.tsv")
            Path(preset["file"]).touch()
        (work / "config" / "config.yaml").write_text(yaml.safe_dump(config))
        done = subprocess.run(
            ["snakemake", "-n", "-p", "-s", "Snakefile",
             "--configfile", "config/config.yaml", "--", *targets],
            cwd=work, capture_output=True, text=True,
            env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "XDG_CACHE_HOME": str(tmp_path / "cache")})
        text = done.stdout + done.stderr
        return done.returncode, set(re.findall(r"^(?:local)?(?:rule|checkpoint) (\w+):", text, re.M)), text
    return run
