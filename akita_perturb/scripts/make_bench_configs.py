#!/usr/bin/env python3
"""Turn a batch_simulate index into the three artifacts a pipeline run needs.

Why this is generated rather than hand-written
----------------------------------------------
Task 2 decides which (locus, class) pairs actually exist: a class that could not
be applied at a locus is skipped outright, so the index -- not the requested
class list -- is the source of truth. Hand-maintaining a manifest and a pairs
file for 300 loci x 5 classes x 2 arms would drift from the index on the first
rerun, and a pair naming a sample nobody wrote makes Snakemake demand an input
that no rule can produce.

What is emitted
---------------
``manifest``  one row per count matrix, ``<locus_id>__<class>__<arm>``, carrying
              ``n_frac`` so the evaluation can exclude centromeric loci while
              the exclusion stays auditable (loci are NOT filtered here).
``pairs``     one comparison per (locus, class) holding BOTH arms. ``identity``
              is kept -- it is the false-positive control -- and so is
              ``random_insert``, which feeds the null-edit background.
``config``    ``config/config.yaml`` with the Akita-specific overrides applied:
              resolution 4096, a TAD trio the converter produces, and five KNN
              background presets, all at 4096.

Two limits of a config file, both recorded in its header
--------------------------------------------------------
* The Snakefile hardcodes ``configfile: "config/chroms.yaml"``, so a generated
  config CANNOT replace the chromosome list from inside itself. The runner must
  pass ``--config chroms=...``.
* The KNN background presets point at files Task 6 creates. Nothing reads them
  until the KNN rule is requested, so a run must never ask for that rule before
  the pool exists.

Usage
-----
    make_bench_configs.py --index akita_perturb/results/bench/index.tsv
"""
import argparse
import os
import sys

import pandas as pd
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
AKITA = os.path.dirname(HERE)                     # .../akita_perturb
REPO = os.path.dirname(AKITA)                     # repo root
BASE_CONFIG = os.path.join(REPO, "config", "config.yaml")

ASSEMBLY = "hg38"
#: Must match the bin size Task 2 writes. ``tad.resolutions`` is a subset of
#: ``convert.resolutions`` by validator contract, so all three are listed there.
RESOLUTION = 4096
CONVERT_RESOLUTIONS = [4096, 8192, 20000, 100000]
TAD_RESOLUTIONS = [4096, 8192, 20000]
#: ``step_bins = ceil(window_bins * 0.2)`` -- build_window_scales recomputes it
#: from ``window_analysis.step_fraction`` and rejects any mismatch.
WINDOW_BINS = [25, 50, 75, 100, 125]
THREADS_PER_JOB = 4
N_JOBS = 1

MANIFEST_NAME = "manifest_bench.tsv"
CONFIG_NAME = "bench.yaml"
PAIRS_NAME = "bench_pairs.yaml"

MANIFEST_COLUMNS = ["sample_id", "cool_uri", "assembly", "value_type", "arm",
                    "perturbation", "locus_id", "n_frac"]


def _step_bins(window_bins):
    """ceil(bins * 0.2), spelled out so the header and yaml agree."""
    return -(-window_bins * 2 // 10)


def _config_path(path):
    """Spell a path the way the CONFIG should hold it.

    Snakemake resolves relative paths against its working directory, which is
    the repository root, so anything inside the repo is written relative to
    that root. An absolute path would pin the config to whichever checkout --
    or git worktree -- happened to generate it, and a worktree path stops
    existing the moment the branch is merged. Paths outside the repo (a test's
    tmp dir) stay absolute, since they cannot be made portable at all.
    """
    path = os.path.abspath(path)
    try:
        inside = os.path.relpath(path, REPO)
    except ValueError:  # different drive on Windows-only paths
        return path
    if inside == os.pardir or inside.startswith(os.pardir + os.sep):
        return path
    return inside.replace(os.sep, "/")


def _index_columns(index):
    """Validate the index and derive the columns the artifacts need.

    ``sample_id`` is used verbatim when the caller supplied one; Task 2 always
    does. The documented signature also accepts a bare index (the brief's own
    example omits it), in which case the naming rule fills it in.
    """
    missing = {"locus_id", "perturbation", "arm", "cool_uri"} - set(index.columns)
    if missing:
        raise ValueError(
            "index is missing required column(s): " + ", ".join(sorted(missing)))

    frame = index.loc[:, ["locus_id", "perturbation", "arm", "cool_uri"]].copy()
    if "sample_id" in index.columns:
        frame["sample_id"] = index["sample_id"]
    else:
        frame["sample_id"] = (frame["locus_id"].astype(str) + "__"
                              + frame["perturbation"].astype(str) + "__"
                              + frame["arm"].astype(str))
    # ``n_frac`` is optional so a caller holding only the four identifying
    # columns still gets a usable manifest; it is NaN for those rows.
    frame["n_frac"] = index["n_frac"] if "n_frac" in index.columns else float("nan")

    bad_arm = sorted(set(frame["arm"]) - {"ctrl", "pert"})
    if bad_arm:
        raise ValueError(f"arm must be ctrl or pert, got {bad_arm}")
    dupes = frame["sample_id"][frame["sample_id"].duplicated()]
    if not dupes.empty:
        raise ValueError(f"duplicate sample_id in index: {sorted(set(dupes))[:3]}")
    return frame


def _manifest_rows(frame):
    """Manifest rows in a stable order.

    Sorted rather than index-ordered so a rerun over a differently ordered index
    produces a byte-identical file, which keeps the DAG from looking dirty.

    ``cool_uri`` keeps the count matrices repo-relative when they live inside
    the checkout -- the Snakemake rules open them from the repo root, so this
    resolves identically, and unlike an absolute path it survives the worktree
    the artifacts were generated in.
    """
    rows = []
    for row in frame.sort_values(["locus_id", "perturbation", "arm"],
                                 kind="mergesort").itertuples(index=False):
        rows.append({
            "sample_id": row.sample_id,
            "cool_uri": _config_path(row.cool_uri),
            "assembly": ASSEMBLY,
            # Task 2 wrote integer counts via reconstruct_counts; ``log2_oe``
            # here would silently switch ICE balancing off.
            "value_type": "counts",
            "arm": row.arm,
            "perturbation": row.perturbation,
            "locus_id": row.locus_id,
            "n_frac": row.n_frac,
        })
    return rows


def _comparisons(frame):
    """One pair per (locus, class) that has BOTH arms present."""
    arms = frame.groupby(["locus_id", "perturbation"])["arm"].agg(set)
    pairs = []
    for (locus_id, perturbation), have in arms.items():
        if not {"ctrl", "pert"}.issubset(have):
            continue
        pairs.append({
            "name": f"{locus_id}__{perturbation}__ctrl_vs_pert",
            "sample_a": f"{locus_id}__{perturbation}__ctrl",
            "sample_b": f"{locus_id}__{perturbation}__pert",
        })
    pairs.sort(key=lambda p: p["name"])
    return pairs


def _background_presets(result_root):
    """Five presets at the active resolution, nothing else.

    ``build_window_scales`` raises on both a missing and an UNUSED preset at the
    active resolution, so the base config's 4000 bp real-Hi-C entries must be
    replaced rather than appended to.

    The directory is ``<result_root>/results/background`` because that is
    ``build_background.py``'s own ``--out-dir`` default; a config pointing
    anywhere else would validate, run, and then fail on a missing background
    file the day someone actually requests the KNN rule. The files are Task 6's
    output and do not exist yet; see the config header.
    """
    files = os.path.join(result_root, "results", "background")
    return [
        {
            "resolution_bp": RESOLUTION,
            "window_bins": window_bins,
            "step_bins": _step_bins(window_bins),
            "file": _config_path(os.path.join(files, f"background_w{window_bins}.tsv")),
        }
        for window_bins in WINDOW_BINS
    ]


def _scaled_threads(config):
    """Set every parallel knob the pilot run fixes.

    The base config assumes 80 cores across a cluster; a 20-locus pilot on a
    shared node must stay small, and an unbounded joblib pool per job is how
    that node got the batch SIGKILLed during Task 2.
    """
    config["parallel"]["threads_per_job"] = THREADS_PER_JOB
    config["convert"]["threads"] = THREADS_PER_JOB
    config["hictk"]["threads"] = THREADS_PER_JOB
    config["tad"]["threads"] = THREADS_PER_JOB
    for key in ("knn_empirical_pvalue", "knn_significant_heatmap"):
        if "n_jobs" in config.get(key, {}):
            config[key]["n_jobs"] = N_JOBS
    for key in ("gaussian_metrics", "tw"):
        if key in config.get("window_compare", {}):
            config["window_compare"][key]["n_jobs"] = N_JOBS
    config["meltron"]["cores"] = THREADS_PER_JOB
    config["dsub"]["cpu"] = THREADS_PER_JOB


def _build_config(manifest_path, pairs_path, outdir, result_root):
    with open(BASE_CONFIG) as f:
        config = yaml.safe_load(f)

    config["manifest"] = manifest_path
    config["outdir"] = outdir
    config["resolution"] = RESOLUTION
    config["convert"]["resolutions"] = list(CONVERT_RESOLUTIONS)
    config["tad"]["resolutions"] = list(TAD_RESOLUTIONS)
    config["tad"]["run_root"] = _config_path(os.path.join(outdir, "tad_runs"))
    config["window_compare"]["pairs_file"] = pairs_path
    config["knn_empirical_pvalue"]["background_presets"] = _background_presets(result_root)
    _scaled_threads(config)

    # The 4096 entry is what the 4 kb default cannot supply: the D parameter set
    # was calibrated for a 4000 bp bin. Kept alongside the base 4000 entry
    # because the two config files are deep-merged and the validator accepts
    # more than one key.
    config["tad"]["d"]["resolution_overrides"].setdefault(
        RESOLUTION,
        {"size_threshold_bins": 10,
         "variance_thresholds": [20, 20, 30, 20, 20]},
    )

    # Per-window QC percentiles assume sparse real counts; on a dense predicted
    # field they flag a random decile of windows (the pilot config's finding).
    config["qc"]["dynamic_raw_sum_cpm_pct"] = 0
    return config


CONFIG_HEADER = """\
# Akita perturbation benchmark -- GENERATED by
# akita_perturb/scripts/make_bench_configs.py. Do not edit by hand; rerun the
# generator instead.
#
# Two things this file cannot express, both required by the runner:
#
#   1. CHROMOSOMES ARE NOT SET HERE. The Snakefile hardcodes
#      `configfile: "config/chroms.yaml"`, and Snakefile-level configfiles are
#      applied AFTER --configfile, so whatever `chroms` this file carried would
#      be overwritten. The runner must pass the list explicitly:
#
#          snakemake ... --configfile {config} --config chroms="['chr1']"
#
#   2. THE KNN BACKGROUND PRESETS DO NOT EXIST YET. They point at
#      akita_perturb/results/background/background_w*.tsv, which Task 6 builds
#      from the random_insert null-edit pool. The paths are inert until a rule
#      needs them, so a pilot run MUST NOT request the KNN rules (or anything
#      downstream of them) before Task 6 has finished. window_compare targets
#      are safe.
#
# Deliberate differences from config/config.yaml:
#   * resolution 4096 -- Akita emits 2048 bp; 2x2 block-mean coarsening keeps
#     the 100/200/300/400/500 kb window contract intact (25..125 bins).
#   * convert.resolutions carries 4096/8192/20000 (the TAD trio) plus 100000;
#     tad.resolutions must be a subset of it or parse_tad_settings raises.
#   * knn_empirical_pvalue.background_presets holds EXACTLY the five 4096 bp
#     presets -- build_window_scales rejects both a missing and an unused one.
#   * qc.dynamic_raw_sum_cpm_pct 0 -- percentile QC is meaningless on a dense
#     synthetic field.
#   * threads_per_job is 4 and every joblib n_jobs is 1: a pilot on a shared
#     node, where two 80-core joblib pools is how the batch gets SIGKILLed.
"""


def _write_yaml(path, config, header=""):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    body = yaml.safe_dump(config, sort_keys=False, default_flow_style=False,
                          allow_unicode=True)
    with open(path, "w") as f:
        f.write(header + body)


def write_bench_artifacts(index, out_dir):
    """Write manifest, pairs and pipeline config under ``out_dir``.

    Parameters
    ----------
    index : DataFrame
        The table returned by :func:`batch_simulate` -- ``locus_id``,
        ``perturbation``, ``arm``, ``cool_uri``, ``sample_id`` and ``n_frac``.
        Loci absent from this frame produce no manifest rows and no pair.
    out_dir : str
        Artifact root. The manifest lands at ``<out_dir>/manifest_bench.tsv``,
        the pairs file at ``<out_dir>/config/bench_pairs.yaml``, the config at
        ``<out_dir>/config/bench.yaml``, and the pipeline runs into
        ``<out_dir>/runs``. With the default ``akita_perturb`` that is the
        layout the later tasks expect.

    Returns
    -------
    dict
        ``{"manifest": path, "pairs": path, "config": path}`` -- the same
        strings written into the config, so a caller can assert on them. A path
        inside the repository is returned repo-relative, because Snakemake
        resolves it from the repo root and an absolute path would pin the
        config to whichever checkout generated it.
    """
    out_dir = os.path.abspath(out_dir)
    frame = _index_columns(index)

    manifest_path = os.path.join(out_dir, MANIFEST_NAME)
    config_dir = os.path.join(out_dir, "config")
    pairs_path = os.path.join(config_dir, PAIRS_NAME)
    config_path = os.path.join(config_dir, CONFIG_NAME)
    outdir = os.path.join(out_dir, "runs")

    os.makedirs(config_dir, exist_ok=True)
    pd.DataFrame(_manifest_rows(frame), columns=MANIFEST_COLUMNS).to_csv(
        manifest_path, sep="\t", index=False)

    pairs = _comparisons(frame)
    with open(pairs_path, "w") as f:
        yaml.safe_dump({"comparisons": pairs}, f, sort_keys=False,
                       default_flow_style=False, allow_unicode=True)

    # The config holds repo-relative spellings; the returned dict hands back
    # exactly what was written so a caller can assert without knowing REPO.
    spelled = {name: _config_path(path) for name, path in
               (("manifest", manifest_path), ("pairs", pairs_path),
                ("config", config_path))}
    config = _build_config(spelled["manifest"], spelled["pairs"],
                           _config_path(outdir), out_dir)
    _write_yaml(config_path, config,
                header=CONFIG_HEADER.format(config=spelled["config"]))
    return spelled


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--index", required=True,
                    help="sample index TSV from batch_simulate --index-out")
    ap.add_argument("--out-dir", default=AKITA,
                    help="artifact root (default: akita_perturb)")
    args = ap.parse_args()

    index = pd.read_csv(args.index, sep="\t")
    out = write_bench_artifacts(index, args.out_dir)
    for kind, path in out.items():
        print(f"[ok] {kind} -> {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
