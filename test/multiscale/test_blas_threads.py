"""One BLAS/OpenMP thread per process: off by default, and effective inside a Snakemake rule."""
from pathlib import Path
import subprocess
import sys

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from blas_threads import VARIABLES, command_prefix

LINES = "if command_prefix(config):\n    shell.prefix(command_prefix(config))\n"
RULE = """
rule show:
    output: "seen.txt"
    threads: 3
    shell: "env | grep _THREADS= | sort > {output}"
"""


def test_off_by_default_and_strict_about_values():
    assert command_prefix({}) is None and command_prefix({"parallel": {"threads_per_job": 80}}) is None
    assert command_prefix({"parallel": {"single_thread_blas": False}}) is None
    for wrong in ("yes", 1, None):
        with pytest.raises(ValueError):
            command_prefix({"parallel": {"single_thread_blas": wrong}})


def run(folder, option):
    (folder / "Snakefile").write_text(
        f"import sys\nsys.path.insert(0, {str(REPO / 'scripts')!r})\nfrom blas_threads import command_prefix\n"
        f"config = {{'parallel': {option}}}\n{LINES}{RULE}")
    subprocess.run(["snakemake", "--cores", "3", "-q"], cwd=folder, check=True, capture_output=True)
    return dict(line.split("=") for line in (folder / "seen.txt").read_text().split())


def test_limit_reaches_the_command(tmp_path):
    assert LINES in (REPO / "Snakefile").read_text()
    (tmp_path / "off").mkdir()
    (tmp_path / "on").mkdir()
    assert run(tmp_path / "off", {})["OPENBLAS_NUM_THREADS"] == "3"
    seen = run(tmp_path / "on", {"single_thread_blas": True})
    assert {seen[name] for name in VARIABLES} == {"1"}
