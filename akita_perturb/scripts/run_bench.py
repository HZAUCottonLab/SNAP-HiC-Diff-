#!/usr/bin/env python3
"""Drive the SNAP-HiC-Diff pipeline over the Akita benchmark artifacts.

Why a wrapper instead of a shell one-liner
------------------------------------------
Three things about this repository's Snakemake setup are silent failures, and a
wrapper is the only place they can be enforced once instead of remembered at
every call site:

1. ``--config chroms="['chr1']"`` is MANDATORY. ``config/chroms.yaml`` is
   loaded by the Snakefile with its 26 COTTON chromosomes (HC04_A01..HC04_D13)
   and is deep-merged into whatever ``--configfile`` says. The benchmark config
   carries no ``chroms`` key on purpose, so omitting the flag does not error:
   snakemake exits 0 and plans a cotton genome. The wrapper always passes it and
   then reads the plan back, refusing to run if any ``HC04_`` chromosome appears.

2. ``--force`` re-runs the whole upstream chain. Under ``-j 1`` it clamped
   hictk's ``--threads`` to 1 and every extract job died (hictk's minimum is
   2). Targets are therefore passed explicitly and jobs is floored at 2.

3. A killed run leaves ``.snakemake/locks`` and the next invocation refuses to
   start. The wrapper removes that directory before every run, dry ones
   included.

What it targets
---------------
Only ``*_window_pair_metrics.tsv`` at the requested scales. That level pulls in
the shared upstream (convert, extract+balance, expected, O/E, gap QC, sliding
window, covariates, Gaussian, TW, merge) and nothing else. It deliberately does
NOT reach the KNN rules: their background presets point at files Task 6 builds,
and ``validate_knn_background`` fails on a missing input. Meltron and is_change
are out of scope for the pilot for the same reason -- they are extra cost with
no bearing on window-level throughput.

Throughput
----------
Every rule in the chain declares a ``benchmark:`` file, so the pilot's real
wall seconds are already on disk. :func:`harvest_throughput` sums them per rule
into ``rule, n_jobs, wall_s, s_per_job`` -- the numbers Task 5 needs to size the
300-locus run.

Usage
-----
    # regenerate artifacts from a simulation index, then run
    run_bench.py --index akita_perturb/results/bench20/index.tsv --scales w25

    # drive an existing config (the three artifacts must already exist)
    run_bench.py --scales w25 --jobs 2 --no-simulate
"""
import argparse
import csv
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
AKITA = os.path.dirname(HERE)                     # .../akita_perturb
REPO = os.path.dirname(AKITA)                     # repo root

DEFAULT_CONFIG = os.path.join(AKITA, "config", "bench.yaml")
DEFAULT_PAIRS = os.path.join(AKITA, "config", "bench_pairs.yaml")
DEFAULT_OUTDIR = os.path.join(AKITA, "runs")
DEFAULT_RESULTS = os.path.join(AKITA, "results")
THROUGHPUT_NAME = "bench_throughput.tsv"

#: The only chromosome this benchmark is defined on. Passed on every call and
#: re-asserted against the plan, because the failure is exit-0 and silent.
CHROMS = "['chr1']"
COTTON = re.compile(r"HC04_[A-D][0-9]{2}")

#: hictk refuses anything below 2 threads; snakemake clamps ``threads: 4`` down
#: to the job count, so a job count below 2 re-creates the exact kill that made
#: --force unusable. Floored rather than warned: a warning is read after the run.
MIN_JOBS = 2
#: threads_per_job=4 in the generated config; two concurrent jobs is the largest
#: setting that has been observed to survive this shared login node.
DEFAULT_JOBS = 2

MERGE_SUFFIX = "_window_pair_metrics.tsv"
SNAKEFILE = "Snakefile"

#: The rules run under the ambient ``python``/``cooltools``/``hictk`` on PATH
#: (conda environments are ignored -- no prefix has been built). The base
#: miniconda env carries cooltools compiled against numpy 1.x and fails to
#: import under its numpy 2.x, which kills ``extract_expected_tsv``. The
#: ``snaphic`` env has a consistent set, so it is put FIRST on PATH for the
#: child unless the caller overrides it.
DEFAULT_PATH_PREFIX = ("/share/home/xhhuang24/biosoft/miniconda3/envs/snaphic/bin",)


# ---------------------------------------------------------------------------
# Planning
# ---------------------------------------------------------------------------

def comparison_names(pairs_path):
    """Comparison names in the order the pairs file lists them."""
    import yaml

    with open(pairs_path) as f:
        data = yaml.safe_load(f) or {}
    return [c["name"] for c in data.get("comparisons", [])]


def _scale_from_config(config_path):
    """``r<resolution>`` component of every scale root the config implies."""
    import yaml

    with open(config_path) as f:
        config = yaml.safe_load(f)
    return "r{}".format(config["resolution"])


def plan_targets(pairs_path, config_path, scales, outdir=None):
    """``*_window_pair_metrics.tsv`` for every (scale, comparison).

    Path shape is the Snakefile's own:
    ``{outdir}/window_scales/r{resolution}/{scale}/window_compare/{comparison}/
    {comparison}_window_pair_metrics.tsv``. The outdir is read from the config
    so a caller cannot pass a directory the DAG does not write into.
    """
    import yaml

    if outdir is None:
        with open(config_path) as f:
            outdir = yaml.safe_load(f)["outdir"]
    root = os.path.join(outdir, "window_scales", _scale_from_config(config_path))
    names = comparison_names(pairs_path)
    if not names:
        raise ValueError(f"no comparisons in {pairs_path}")
    return [
        os.path.join(root, scale, "window_compare", name, name + MERGE_SUFFIX)
        for scale in scales
        for name in names
    ]


# ---------------------------------------------------------------------------
# Running
# ---------------------------------------------------------------------------

def _snakemake_argv(targets, config, jobs, extra=()):
    """The exact argv, with the mandatory chromosome override in place.

    ``--config chroms=...`` is one element. It must not be split into
    ``--config`` / ``chroms=...`` pairs the shell would re-tokenise -- the
    value contains quotes and brackets and snakemake parses it as Python.
    """
    return [
        "snakemake",
        "--snakefile", SNAKEFILE,
        "--configfile", config,
        "--config", "chroms={}".format(CHROMS),
        "--rerun-incomplete",
        "--cores", str(jobs),
    ] + list(extra) + list(targets)


def _clear_locks():
    """Remove a dead run's lock directory; snakemake will not start past it."""
    locks = os.path.join(REPO, ".snakemake", "locks")
    if os.path.isdir(locks):
        subprocess.run(["rm", "-rf", locks], check=True)


def _run_snakemake(targets, config, jobs, extra=(), dry=False, log_path=None):
    """Run (or dry-run) snakemake and hand back ``(returncode, output)``."""
    argv = _snakemake_argv(targets, config, jobs, extra)
    if dry:
        argv.insert(-len(targets), "--dry-run")

    env = dict(os.environ)
    # The login node has killed wide BLAS/loky imports of cooltools; the pilot
    # keeps the thread pools inside the declared thread count.
    env.setdefault("OMP_NUM_THREADS", "1")
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    env.setdefault("NUMBA_NUM_THREADS", "1")
    prefix = list(DEFAULT_PATH_PREFIX)
    env["PATH"] = os.pathsep.join(prefix + [env.get("PATH", "")])

    proc = subprocess.run(argv, cwd=REPO, env=env, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if log_path:
        os.makedirs(os.path.dirname(log_path) or ".", exist_ok=True)
        with open(log_path, "a") as f:
            f.write("$ " + " ".join(argv) + "\n")
            f.write(proc.stdout)
            f.write("\n")
    return proc.returncode, proc.stdout


def assert_clean_plan(output, where):
    """No cotton chromosome may appear anywhere in a plan or a run."""
    hits = COTTON.findall(output or "")
    if hits:
        raise RuntimeError(
            f"{where}: {len(hits)} cotton chromosome reference(s) in the plan "
            f"({', '.join(sorted(set(hits))[:5])}). The --config chroms "
            "override did not take effect; refusing to run.")


def run_bench(config: str, targets: list, jobs: int = DEFAULT_JOBS) -> int:
    """Run ``targets`` against ``config``; return snakemake's exit code.

    Parameters
    ----------
    config : str
        The benchmark config (``akita_perturb/config/bench.yaml``).
    targets : list of str
        Explicit output paths. Never empty -- an empty target list would fall
        through to the Snakefile's ``rule all`` and plan the entire 300-locus
        benchmark plus KNN, Meltron, is_change and TAD.
    jobs : int
        Local cores. Values below 2 are raised to 2: hictk's ``--threads`` has
        a minimum of 2 and snakemake clamps a rule's threads down to the core
        count, so ``-j 1`` fails every extract job.

    Notes
    -----
    A dry run precedes the real one. It is not belt-and-braces: the cotton
    failure is exit-0, so the only way to catch it before hours of work is to
    inspect the plan, and the plan is only printable by snakemake.
    """
    if not targets:
        raise ValueError("targets must be non-empty; an empty plan runs rule all")
    jobs = max(int(jobs), MIN_JOBS)

    _clear_locks()
    code, plan = _run_snakemake(targets, config, jobs, extra=("--dry-run",))
    if code != 0:
        # snakemake's diagnostic is the whole point of collecting the output;
        # swallowing it turns a one-line parse error into a mystery exit code.
        sys.stderr.write(plan)
        return code
    assert_clean_plan(plan, "dry-run plan")

    _clear_locks()
    code, logs = _run_snakemake(targets, config, jobs)
    assert_clean_plan(logs, "run log")
    return code


# ---------------------------------------------------------------------------
# Throughput
# ---------------------------------------------------------------------------

def _seconds(field):
    """A snakemake benchmark cell -> seconds. Accepts ``12.5`` and ``h:m:s``."""
    field = (field or "").strip()
    if not field:
        return None
    if field.count(":") == 2:
        h, m, s = field.split(":")
        return int(h) * 3600 + int(m) * 60 + float(s)
    return float(field)


def _rule_of(path):
    """Rule name from ``.../benchmark/<rule>/...``.

    The benchmark files sit under ``<benchmark>/<rule>/`` for the shared chain
    and under ``<scale>/benchmark/<rule>/...`` for the per-scale rules; the
    component after the last ``benchmark`` is the rule in both shapes.
    """
    parts = path.split(os.sep)
    idx = [i for i, part in enumerate(parts) if part == "benchmark"]
    if not idx or idx[-1] + 1 >= len(parts):
        return None
    return parts[idx[-1] + 1]


def harvest_throughput(benchmark_root, n_jobs, out_path):
    """Sum every benchmark TSV under ``benchmark_root`` into one table.

    ``wall_s`` is the SUM across that rule's jobs and ``s_per_job`` the mean --
    which is what a 300-locus estimate needs (``300 / 20`` times the mean, not
    times the sum). Files that record NaN (a job killed mid-write) are skipped
    rather than counted as zero, because a zero would deflate the estimate.
    """
    rows = []
    for root, _dirs, files in os.walk(benchmark_root):
        rule = _rule_of(root)
        for name in files:
            if not name.endswith(".tsv") or rule is None:
                continue
            path = os.path.join(root, name)
            with open(path, newline="") as f:
                records = list(csv.DictReader(f, delimiter="\t"))
            if not records:
                continue
            value = _seconds(records[0].get("s"))
            if value is None or value != value:      # NaN-safe
                continue
            rows.append((rule, value))

    totals = {}
    for rule, value in rows:
        total, count = totals.get(rule, (0.0, 0))
        totals[rule] = (total + value, count + 1)

    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    with open(out_path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["rule", "n_jobs", "wall_s", "s_per_job"])
        for rule in sorted(totals):
            total, count = totals[rule]
            writer.writerow([rule, count, f"{total:.3f}", f"{total / count:.3f}"])
    return out_path


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _parse_scales(text):
    scales = [s.strip() for s in text.split(",") if s.strip()]
    valid = {"w25", "w50", "w75", "w100", "w125"}
    bad = [s for s in scales if s not in valid]
    if bad:
        raise SystemExit(f"unknown scale(s) {bad}; choose from {sorted(valid)}")
    return scales


def _write_artifacts(index_path, out_dir):
    """Rebuild manifest + pairs + config from a simulation index."""
    import pandas as pd

    from make_bench_configs import write_bench_artifacts

    index = pd.read_csv(index_path, sep="\t")
    return write_bench_artifacts(index, out_dir)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--index",
                    help="simulation index TSV; regenerates the three artifacts")
    ap.add_argument("--artifacts", default=AKITA,
                    help="artifact root for a regeneration (default: akita_perturb)")
    ap.add_argument("--config", default=DEFAULT_CONFIG)
    ap.add_argument("--pairs", default=DEFAULT_PAIRS)
    ap.add_argument("--scales", default="w25",
                    help="comma-separated window scales (default: w25)")
    ap.add_argument("--jobs", type=int, default=DEFAULT_JOBS)
    ap.add_argument("--no-simulate", action="store_true",
                    help="skip the artifact regeneration step")
    ap.add_argument("--throughput",
                    default=os.path.join(DEFAULT_RESULTS, THROUGHPUT_NAME))
    ap.add_argument("--expect", type=int,
                    help="exit non-zero unless this many targets exist afterwards")
    args = ap.parse_args()

    if args.index and not args.no_simulate:
        written = _write_artifacts(args.index, args.artifacts)
        # Defaults follow the artifacts that were just written, so a custom
        # --artifacts root is not silently bypassed by the module defaults.
        args.config = os.path.join(REPO, written["config"]) \
            if not os.path.isabs(written["config"]) else written["config"]
        args.pairs = os.path.join(REPO, written["pairs"]) \
            if not os.path.isabs(written["pairs"]) else written["pairs"]
        for kind, path in written.items():
            print(f"[ok] {kind} -> {path}")

    scales = _parse_scales(args.scales)
    targets = plan_targets(args.pairs, args.config, scales)

    code = run_bench(args.config, targets, args.jobs)
    print(f"[run] snakemake exit code {code}")

    harvest_throughput(os.path.join(REPO, _config_outdir(args.config)),
                       args.jobs, args.throughput)
    print(f"[ok] throughput -> {args.throughput}")

    present = [t for t in targets if os.path.exists(os.path.join(REPO, t))]
    print(f"[ok] {len(present)}/{len(targets)} comparison outputs present")
    if args.expect is not None and len(present) != args.expect:
        print(f"[fail] expected {args.expect} outputs", file=sys.stderr)
        return 1
    return code if code == 0 else code


def _config_outdir(config_path):
    import yaml

    with open(config_path) as f:
        return yaml.safe_load(f)["outdir"]


if __name__ == "__main__":
    sys.exit(main())
