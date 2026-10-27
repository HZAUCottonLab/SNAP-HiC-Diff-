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
``pairs``     one comparison per (locus, class) holding BOTH arms, naming the
              index's own ``sample_id`` values verbatim. ``identity`` is kept --
              it is the false-positive control -- and so is ``random_insert``,
              which feeds the null-edit background.
``config``    ``config/config.yaml`` with the Akita-specific overrides applied:
              resolution 4096, a TAD trio the converter produces, five KNN
              background presets at 4096, and the Meltron/IS chain rescaled to
              the same bin size.

Two things a config file cannot settle, both recorded in its header
-------------------------------------------------------------------
* The chromosome list. ``--configfile`` beats the Snakefile's own
  ``configfile:``, but ``config/chroms.yaml`` is still merged in with the 26
  cotton chromosomes, so the runner must pass ``--config chroms=...``.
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
#: Neighbours the KNN empirical p-value queries per test window.
#:
#: The base config's 10000 is calibrated for a whole-genome background pool of
#: many samples. This benchmark's pool is ONE null class (`random_insert`) over
#: 300 loci, so the pool is 300 x (windows per locus) and the largest scale is
#: the binding one: w125 has 11 windows inside a 1 Mb locus, i.e. ~3300 rows
#: against a 10000 requirement, and ``validate_knn_background`` treats that as
#: a hard error, not a warning. Only w25 (52 windows, ~15600 rows) would clear
#: it, and ``build_is_change_candidates`` requires knn_enriched at EVERY scale,
#: so the run could never reach candidate_union.bed.
#:
#: 2000 is what this plan assumed all along (Task 6's row floor of 3000 is
#: stated as "the minimum when knn_k is 2000"), and it leaves the thinnest
#: scale 1.6x of headroom. The cost is the p-value floor: with k neighbours the
#: smallest resolvable empirical p-value is 1/(k+1), so 2000 caps the
#: calibration table at ~5e-4 instead of ~1e-4. That floor belongs in the
#: report, not in a wider k the pool cannot support.
KNN_K = 2000
#: Must match the bin size Task 2 writes. ``tad.resolutions`` is a subset of
#: ``convert.resolutions`` by validator contract, so all three are listed there.
RESOLUTION = 4096
#: Every entry must be an INTEGER MULTIPLE of ``RESOLUTION``. ``cooler zoomify``
#: derives each coarse level from the base by coarsening, and refuses a level it
#: cannot reach: ``Resolution 20000 cannot be derived from the base
#: resolutions: {4096}``. The 4000-based defaults carried 20000 and 100000,
#: which are 5x and 25x of 4000 but not divisible by 4096 at all. The values
#: below keep the same coarse-level RELATION to the finest bin (5x/25x) as the
#: 20000/100000 pair they replace: 20480 = 5 x 4096, 102400 = 25 x 4096.
CONVERT_RESOLUTIONS = [4096, 8192, 20480, 102400]
TAD_RESOLUTIONS = [4096, 8192, 20480]
#: ``step_bins = ceil(window_bins * 0.2)`` -- build_window_scales recomputes it
#: from ``window_analysis.step_fraction`` and rejects any mismatch.
WINDOW_BINS = [25, 50, 75, 100, 125]
THREADS_PER_JOB = 4
N_JOBS = 1

#: The IS scale set in BIN terms (R17). The base config's set is 4000 bp-based
#: (8/15/23/30/38/45/53/60/68/75 bins); ``parse_cworld_is_settings`` requires
#: every distance to be divisible by ``source_resolution_bp`` and by
#: ``ids_divisor`` (2), and 32,000 % 4096 is not 0. These values are the same
#: bin counts times 4096, so the chain keeps its shape and becomes legal at the
#: benchmark's resolution instead of being dropped.
IS_DISTANCES_BP = [32768, 61440, 94208, 122880, 155648,
                   184320, 217088, 245760, 278528, 307200]
#: Must partition ``IS_DISTANCES_BP`` exactly, in order.
SCALE_BANDS = {
    "small": [32768, 61440, 94208],
    "medium": [122880, 155648, 184320],
    "large": [217088, 245760, 278528, 307200],
}
#: ``is_change`` requires context_bp >= the largest IS distance (307,200).
CONTEXT_BP = 307200
#: Must be divisible by ``source_resolution_bp``: 12,000 / 4096 is not an
#: integer, 12,288 is exactly 3 bins.
SPATIAL_CLUSTER_TOLERANCE_BP = 12288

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

    A RELATIVE input is resolved against the repository root, never the current
    directory: the caller of this generator may run from anywhere, while the
    file it writes is only ever read by Snakemake from the repo root. Resolving
    against the cwd makes the same call produce different output in different
    terminals.
    """
    if not os.path.isabs(path):
        path = os.path.join(REPO, path)
    path = os.path.abspath(path)
    try:
        inside = os.path.relpath(path, REPO)
    except ValueError:  # different drive on Windows-only paths
        return path
    if inside == os.pardir or inside.startswith(os.pardir + os.sep):
        return path
    return inside.replace(os.sep, "/")


REQUIRED_INDEX_COLUMNS = ("locus_id", "perturbation", "arm", "sample_id",
                          "cool_uri", "n_frac")


def _index_columns(index):
    """Validate the index and select the columns the artifacts need.

    ``sample_id`` is REQUIRED and used verbatim: the dispatch rule is that
    naming comes from the index, and a pair must name exactly the sample the
    manifest declares. Falling back to a synthesised name would let the two
    silently disagree the moment Task 2 changes its convention.

    ``n_frac`` is required and must be non-null for every row. It is how the
    evaluation excludes centromeric loci (R9); a blank column would look like a
    clean dataset and quietly reinstate the 22 N-filled loci Task 2 flagged.
    """
    missing = [name for name in REQUIRED_INDEX_COLUMNS if name not in index.columns]
    if missing:
        raise ValueError(
            "index is missing required column(s): " + ", ".join(sorted(missing)))

    frame = index.loc[:, list(REQUIRED_INDEX_COLUMNS)].copy()

    null_frac = frame["n_frac"].isna()
    if null_frac.any():
        raise ValueError(
            "index has null n_frac for "
            f"{int(null_frac.sum())} row(s); regenerating without it would "
            "silently disable the centromere exclusion")

    bad_arm = sorted(set(frame["arm"]) - {"ctrl", "pert"})
    if bad_arm:
        raise ValueError(f"arm must be ctrl or pert, got {bad_arm}")
    dupes = frame["sample_id"][frame["sample_id"].duplicated()]
    if not dupes.empty:
        raise ValueError(f"duplicate sample_id in index: {sorted(set(dupes))[:3]}")
    # (locus, class, arm) identifies a row; two rows with the same one but
    # different sample_id would make the pair's sample ambiguous.
    keyed = frame.duplicated(["locus_id", "perturbation", "arm"])
    if keyed.any():
        raise ValueError(
            "index has more than one row for the same "
            "(locus_id, perturbation, arm)")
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
    """One pair per (locus, class) that has BOTH arms present.

    The sample names are READ FROM THE INDEX, keyed by ``(locus_id,
    perturbation, arm)`` -- never rebuilt from the three fields. Naming comes
    from ``sample_id`` and must not be reformatted; a pair that spell-checks a
    name differently from the manifest points at a sample no rule will write.

    Keying the pair itself by ``(locus_id, perturbation)`` (not by string
    surgery on a sample name) keeps this working for any naming convention,
    including one that drops the class from the sample or uses a different
    separator.
    """
    by_key = {(row.locus_id, row.perturbation, row.arm): row.sample_id
              for row in frame.itertuples(index=False)}
    loci_classes = sorted({(locus_id, perturbation)
                           for locus_id, perturbation, _ in by_key})
    pairs = []
    for locus_id, perturbation in loci_classes:
        ctrl = by_key.get((locus_id, perturbation, "ctrl"))
        pert = by_key.get((locus_id, perturbation, "pert"))
        if ctrl is None or pert is None:
            continue
        pairs.append({
            "name": f"{locus_id}__{perturbation}__ctrl_vs_pert",
            "sample_a": ctrl,
            "sample_b": pert,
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
    # See KNN_K: the base config's 10000 exceeds what a 300-locus, one-class
    # null pool can supply at four of the five scales.
    config["knn_empirical_pvalue"]["knn_k"] = KNN_K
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

    # R17: move the whole Meltron/IS chain onto the benchmark's bin size. The
    # distance set is rescaled in BIN terms and the three is_change values that
    # the parser checks against the resolution are rescaled with it.
    config["meltron"]["cworld_is"]["source_resolution_bp"] = RESOLUTION
    config["meltron"]["cworld_is"]["is_distances_bp"] = list(IS_DISTANCES_BP)
    config["is_change"]["scale_bands"] = {name: list(scales)
                                          for name, scales in SCALE_BANDS.items()}
    config["is_change"]["context_bp"] = CONTEXT_BP
    config["is_change"]["spatial_cluster_tolerance_bp"] = SPATIAL_CLUSTER_TOLERANCE_BP

    # Per-window QC percentiles assume sparse real counts; on a dense predicted
    # field they flag a random decile of windows (the pilot config's finding).
    config["qc"]["dynamic_raw_sum_cpm_pct"] = 0
    return config


CONFIG_HEADER = """\
# Akita perturbation benchmark -- GENERATED by
# akita_perturb/scripts/make_bench_configs.py. Do not edit by hand; rerun the
# generator instead.
#
# Two things this file deliberately does not settle, both required by the
# runner:
#
#   1. THE CHROMOSOME LIST. This file carries no `chroms` key on purpose, and
#      the runner MUST pass it:
#
#          snakemake ... --configfile {config} --config chroms="['chr1']"
#
#      Precedence, as measured on snakemake 8.30: a `--configfile` WINS over a
#      Snakefile-level `configfile:` and deep-merges over it; `--config`
#      outranks both. So the overwriting fear is unfounded -- a `chroms` here
#      would survive, because config/config.yaml does not set one. The problem
#      is the other file: `config/chroms.yaml` is still deep-merged in, and its
#      value is the 26 cotton chromosomes (HC04_A01..HC04_D13). Omit the flag
#      and the DAG is silently built for a cotton genome -- no error, just the
#      wrong chromosomes. Being explicit at the call site is also what keeps
#      this config reusable for another chromosome.
#
#   2. THE KNN BACKGROUND PRESETS DO NOT EXIST YET. They point at
#      akita_perturb/results/background/background_w*.tsv, which Task 6 builds
#      from the random_insert null-edit pool. The paths are inert until a rule
#      needs them, so a pilot run MUST NOT request the KNN rules (or anything
#      downstream of them) before Task 6 has finished. window_compare targets
#      are safe.
#
# Deliberate differences from config/config.yaml:
#   * resolution 4096 -- Akita emits 2048 bp; 2x2 block-mean coarsening. The
#     BIN contract is unchanged (25/50/75/100/125 bins), so the windows are
#     102.4 / 204.8 / 307.2 / 409.6 / 512 kb rather than the round 100..500 kb
#     of the 4000 bp default. The bin contract is the one the analysis depends
#     on; the kb labels are only a mental aid.
#   * convert.resolutions carries 4096/8192/20480 (the TAD trio) plus 102400;
#     tad.resolutions must be a subset of it or parse_tad_settings raises.
#     Every entry is an integer multiple of 4096: cooler zoomify coarsens the
#     base map and refuses a level it cannot reach, so the 4000-era
#     20000/100000 pair (5x/25x of 4000, not divisible by 4096) becomes
#     20480/102400 (5x/25x of 4096).
#   * knn_empirical_pvalue.background_presets holds EXACTLY the five 4096 bp
#     presets -- build_window_scales rejects both a missing and an unused one.
#   * qc.dynamic_raw_sum_cpm_pct 0 -- percentile QC is meaningless on a dense
#     synthetic field.
#   * The Meltron/IS chain is rescaled to 4096 (R17): source_resolution_bp 4096,
#     is_distances_bp and is_change.scale_bands/spatial_cluster_tolerance_bp
#     multiplied so the same BIN counts are preserved. The 4000-based values do
#     not divide by 4096 and parse_cworld_is_settings rejects them.
#   * Threads: the config-held `n_jobs` keys are 1, but the two THREAD-driven
#     loky pools (compute_gap_qc, sliding_window) run at threads_per_job = 4.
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
        All six are required, ``sample_id`` and ``n_frac`` included: the names
        are taken verbatim from the index, and a null ``n_frac`` would quietly
        defeat the centromere exclusion. Both conditions raise.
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
