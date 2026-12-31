"""Try everything that the HC04_A01 stages start, on the node where this runs (hc04_a01.py probe).

Each check uses the environment of its stage and small or synthetic input. All checks run, also
after a failure; the exit code is 0 only if every one passed. Needs `prepare-probe` first.
"""
import gzip
import json
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
CWORLD = ROOT / "env/cworld-dekker"
MELTRON_R = ROOT / "scripts/vendor/meltron/Meltron.R"

# Every Python program of a stage. `--help` runs all its imports.
SCRIPTS = {
    "thin": ["hc04_a01.py", "thin_cool.py"],
    "pair": ["extract_expected_batch.py", "extract_expected.py", "compute_oe_matrix_batch.py", "compute_oe_matrix.py",
             "compute_gap_qc.py", "sliding_window.py", "compute_window_pair_covariates.py",
             "compare_gaussian_smoothed_windows.py", "compare_iced_windows_tw.py", "merge_window_pair_metrics.py"],
    "is": ["convert_cool_to_cworld.py", "convert_cworld_IS_to_meltron_IS.py"],
    "final": ["validate_knn_background.py", "compute_knn_empirical_pvalue.py", "prepare_meltron_intervals.py",
              "run_meltron.py", "merge_meltron_scores.py", "build_is_change_candidates.py"],
}
IMPORTS = {
    "thin": "cooler, cooltools, h5py, joblib, numpy, pandas, scipy, sklearn, snakemake, yaml, summarize_hc04_a01",
    "is": "cooler, numpy, pandas, scipy",
}
# The commands of the shell blocks, of the CWorld Perl code and of the submit script.
UTILITIES = ("awk bash cat cp cut date dirname env find grep gunzip gzip hostname ln mkdir mktemp mv rm sed sh sort "
             "tee touch true wc").split()
SHELL = r"""set -euo pipefail
mkdir -p "$1/a"; cd "$1/a"; marker="$(mktemp marker.XXXXXX)"; touch -d '1 minute ago' "$marker"
printf 'b\t2\na\t1\n' | sort | awk '{print $1}' | sed 's/a/c/' | tee list | gzip -c > list.gz
test "$(gunzip -c list.gz | wc -l)" -eq 2; cp list copy; ln -s copy link; mv list "$(dirname "$PWD/x")/moved"
mapfile -t new < <(find . -maxdepth 1 -type f -newer "$marker" -name moved -print)
test "${#new[@]}" -eq 1; grep -q '^c$' link; cut -c1 link > /dev/null; test -n "$(hostname)"; rm -f "$marker" link; date
"""
STATE = """import json, sys, thin_cool, locus_fdr
wanted, found = json.loads(sys.argv[1]), [thin_cool.git_state(), locus_fdr.git_state()]
assert found == [wanted, wanted] and wanted["uncommitted_changes"] is False, found
print(found[0])"""


def run(command, env, **options):
    done = subprocess.run([str(part) for part in command], env=env, text=True, timeout=600,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, **options)
    if done.returncode:
        raise RuntimeError(f"exit code {done.returncode}: {done.stdout[-1500:]}")
    return done.stdout.strip()


def cworld_matrix(path, n_bins=100, size=4000):
    names = [f"HiC_{i + 1}|aaa|HC04_A01:{i * size + 1}-{(i + 1) * size}" for i in range(n_bins)]
    with gzip.open(path, "wt") as handle:
        handle.write("\t".join(["", *names]) + "\n")
        for i, name in enumerate(names):
            block = [(4 if i // 50 == j // 50 else 1) / (1 + abs(i - j)) for j in range(n_bins)]
            handle.write("\t".join([name, *(f"{value:.6f}" for value in block)]) + "\n")


def checks(settings, environment, metadata):
    """(name, function that returns a short text or raises)"""
    out = Path(settings["outdir"])
    work = out / "tmp/probe"
    work.mkdir()
    env = {stage: environment(settings, stage) for stage in settings["cpu"]}
    python = {stage: Path(shutil.which("python", path=env[stage]["PATH"])) for stage in env}
    snaphic, cworld = Path(settings["snaphic"]) / "bin", Path(settings["cworld"]) / "bin"

    def add(name, command, stage, **options):
        found.append((name, lambda: run(command, env[stage], **options)))
    found = []

    for stage in env:
        def utilities(path=env[stage]["PATH"]):
            missing = [name for name in UTILITIES if not shutil.which(name, path=path)]
            if missing:
                raise RuntimeError(f"not on PATH: {', '.join(missing)}")
            return f"{len(UTILITIES)} found"
        found.append((f"{stage}: shell utilities", utilities))
    add("is: shell utilities work together", ["bash", "-c", SHELL, "probe", work / "shell"], "is")
    for tool in ("hictk", "snakemake", "cooltools"):
        add(f"snaphic: {tool} --version", [snaphic / tool, "--version"], "thin")
    for stage, modules in IMPORTS.items():
        add(f"{stage}: import {modules}", [python[stage], "-c", f"import {modules}; print('ok')"], stage,
            cwd=ROOT / "scripts")
    for stage, scripts in SCRIPTS.items():
        for script in scripts:
            add(f"{stage}: {script} --help", [python[stage], ROOT / "scripts" / script, "--help"], stage)

    def small_workflow():
        folder = work / "snakemake"
        folder.mkdir()
        (folder / "Snakefile").write_text('rule all:\n    output: "done"\n    shell: "set -euo pipefail; touch {output}"\n')
        run([snaphic / "snakemake", "-s", "Snakefile", "--cores", "1", "--nolock", "--scheduler", "greedy"],
            env["final"], cwd=folder)
        return f"wrote {(folder / 'done').name}"
    found.append(("final: snakemake runs a shell rule", small_workflow))

    perl, program = cworld / "perl", CWORLD / "scripts/perl/matrix2insulation.pl"
    library = ["-I", CWORLD / "lib"]
    add("is: perl -c matrix2insulation.pl", [perl, *library, "-c", program], "is")

    def insulation():
        folder = work / "cworld"
        folder.mkdir()
        cworld_matrix(folder / "toy.matrix.gz")
        run(["perl", *library, program, "--is", "100000", "--ids", "20000", "-i", folder / "toy.matrix.gz",
             "-o", folder / "toy"], {**env["is"], "PERL5LIB": str(CWORLD / "lib")}, cwd=folder)
        table, = folder.glob("toy--is*.insulation.bedGraph")
        return f"{len(table.read_text().splitlines())} lines from a matrix of 100 bins"
    found.append(("is: matrix2insulation.pl on a synthetic matrix", insulation))

    add("final: R packages of Meltron", ["Rscript", "-e", "for (p in c('DescTools', 'data.table', 'dplyr', 'argparser')) "
        "suppressMessages(library(p, character.only = TRUE)); cat('ok')"], "final")
    add("final: Meltron.R --help", ["Rscript", MELTRON_R, "--help"], "final")

    record = (out / "code_provenance.json").read_text()
    without_git = work / "without_git"
    without_git.mkdir()
    for name, path in (("as in the stages", env["thin"]["PATH"]), ("without git", str(without_git))):
        found.append((f"code provenance {name}", lambda path=path: run(
            [python["thin"], "-c", STATE, record], {**env["thin"], "PATH": path}, cwd=ROOT / "scripts")))

    def data():
        metadata()
        if not os.access(out.parent, os.W_OK):
            raise PermissionError(f"cannot write to {out.parent}")
        return "source readable, output parent writable"
    found.append(("data folders", data))
    return found


def probe(settings, environment, metadata):
    git = shutil.which("git", path=environment(settings, "thin")["PATH"])
    print(f"[INFO] node {socket.gethostname()}; git: {git or 'not installed'}", flush=True)
    todo, failed = checks(settings, environment, metadata), 0
    for name, function in todo:
        try:
            text = " ".join(function().split())[-160:]
            print(f"PASS\t{name}\t{text}", flush=True)
        except Exception as error:              # a probe reports every failure, whatever its kind
            failed += 1
            print(f"FAIL\t{name}\t{error}", flush=True)
    print(f"[{'ERROR' if failed else 'INFO'}] PROBE {'FAILED' if failed else 'PASSED'}: "
          f"{len(todo) - failed}/{len(todo)} checks", flush=True)
    if failed:
        sys.exit(1)
