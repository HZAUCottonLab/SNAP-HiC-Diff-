#!/usr/bin/env python3
"""Build the benchmark's zero-effect KNN background from the random_insert pool.

Why the null must come from an UNSCORED class
---------------------------------------------
A KNN empirical p-value asks "how unusual is this window's metric vector among
null windows?". The null set must be disjoint from the set being tested. If a
comparison appears in both, its own metric vector is one of its k nearest
neighbours, so its distance to the null collapses and its p-value is pushed
toward 1 (or, pooled, toward whatever the class's own spread implies). The
effect is systematic, not noise, and it inflates whichever class is both.

``random_insert`` is the benchmark's unscored class by construction: a random
100 bp insertion at the locus. It is not in the precision/recall denominator
(see the plan: three scored classes ``ctcf_insert, ctcf_delete, random_delete``,
one false-positive control ``identity``, one unscored null ``random_insert``).
This script asserts that separation rather than trusting it.

Why same-locus nulls and not cross-locus controls
-------------------------------------------------
Measured in the pilot: a same-locus random 100 bp insertion has a median window
MSE of 0.022 against a real CTCF insertion's 0.025 -- the same order of
magnitude, which is what makes it a usable null. A cross-locus control pair
differs by MSE 2.75, two orders of magnitude larger, and against that pool no
real perturbation is ever significant.

What this writes
----------------
One TSV per window scale, with EXACTLY the columns the production background
pool carries -- the pipeline's KNN step reads them by name. Rows are the window
pair metrics of every ``*__random_insert__ctrl_vs_pert`` comparison at that
scale, taken from the pipeline's own ``window_compare`` output so the metrics
are the ones the query windows were scored with, not a reimplementation.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
AKITA = os.path.dirname(HERE)
REPO = os.path.dirname(AKITA)

DEFAULT_CONFIG = os.path.join(AKITA, "config", "bench.yaml")

#: The one class allowed in a background pool. Asserted, never merely assumed.
NULL_CLASS = "random_insert"

#: Column set of the production background pool (build_background.harvest).
#: ``validate_knn_background`` requires a subset of these by name and the KNN
#: step indexes EC/IB/SP plus the derived score columns; anything missing
#: fails only at run time, deep inside a job.
BACKGROUND_COLUMNS = [
    "chrom", "window_id", "window_start", "window_end",
    "EC", "IB", "SP",
    "raw_sum_cpm_a", "raw_sum_cpm_b", "nz_frac_a", "nz_frac_b",
    "MSE", "SSIM", "Spearman", "NCC",
    "tw_statistic", "tw_pvalue",
    "comparison", "sample_a", "sample_b",
]

#: Columns the KNN step cannot do without (``compute_knn_empirical_pvalue``).
KNN_REQUIRED = ["EC", "IB", "SP", "MSE", "SSIM", "Spearman", "tw_pvalue", "NCC"]


def load_knn_k(config_path=DEFAULT_CONFIG):
    """``knn_empirical_pvalue.knn_k`` from the benchmark config."""
    import yaml

    with open(config_path) as f:
        config = yaml.safe_load(f)
    knn_k = int(config["knn_empirical_pvalue"]["knn_k"])
    if knn_k <= 0:
        raise ValueError(f"knn_k must be positive, got {knn_k}")
    return knn_k


def scale_root(config_path=DEFAULT_CONFIG):
    """``{outdir}/window_scales/r{resolution}`` as the config defines it.

    The config's ``outdir`` is repo-relative (``akita_perturb/runs``). It is
    resolved against the repository root, not the current directory, so the
    builder finds the same tree whether it is invoked from the root or from a
    worktree subdirectory.
    """
    import yaml

    with open(config_path) as f:
        config = yaml.safe_load(f)
    outdir = config["outdir"]
    if not os.path.isabs(outdir):
        outdir = os.path.join(REPO, outdir)
    return os.path.join(outdir, "window_scales", f"r{int(config['resolution'])}")


def preset_scales(config_path=DEFAULT_CONFIG):
    """Scale labels (``w25`` ...) from the config's KNN background presets."""
    import yaml

    with open(config_path) as f:
        config = yaml.safe_load(f)
    presets = config["knn_empirical_pvalue"]["background_presets"]
    return [f"w{int(p['window_bins'])}" for p in presets]


def null_comparisons(index_path, pairs_path):
    """Comparison names for the index's ``random_insert`` pairs.

    The names are READ FROM THE PAIRS FILE, which is what the pipeline names
    its ``window_compare`` directories and merged outputs after. Deriving them
    from the index by string surgery would drift the moment the naming
    convention changes, and the failure is a silent "no metrics for this
    comparison" rather than an error.

    The index is then used to CHECK the selection: every pair must name the
    ``ctrl`` and ``pert`` sample the index declares for one ``random_insert``
    locus, and every such locus must have exactly one pair.
    """
    import yaml

    df = pd.read_csv(index_path, sep="\t")
    need = {"locus_id", "perturbation", "arm", "sample_id"}
    missing = need.difference(df.columns)
    if missing:
        raise ValueError(f"index missing columns: {sorted(missing)}")

    null = df[df["perturbation"] == NULL_CLASS]
    if null.empty:
        raise SystemExit(
            f"{index_path} has no {NULL_CLASS} rows; the null pool cannot be "
            "built from it"
        )

    # locus -> {arm: sample_id}
    expected = {}
    problems = []
    for locus, grp in null.groupby("locus_id", sort=True):
        arms = {}
        for arm, sub in grp.groupby("arm"):
            ids = list(sub["sample_id"])
            if len(ids) != 1:
                problems.append(f"{locus} arm {arm}: {len(ids)} samples")
                continue
            arms[arm] = ids[0]
        if set(arms) != {"ctrl", "pert"}:
            problems.append(f"{locus}: arms {sorted(arms)}")
            continue
        expected[locus] = arms
    if problems:
        raise ValueError("malformed index entries:\n  " + "\n  ".join(problems))

    with open(pairs_path) as f:
        pairs = (yaml.safe_load(f) or {}).get("comparisons", [])
    if not pairs:
        raise SystemExit(f"{pairs_path} declares no comparisons")

    null_pairs = [p for p in pairs if NULL_CLASS in str(p.get("name", ""))]
    if not null_pairs:
        raise SystemExit(
            f"{pairs_path} declares no {NULL_CLASS} comparison; the null pool "
            "cannot be built from it"
        )

    by_locus = {}
    for pair in null_pairs:
        a, b = pair.get("sample_a"), pair.get("sample_b")
        loci = [loc for loc, arms in expected.items()
                if {a, b} == {arms["ctrl"], arms["pert"]}]
        if len(loci) != 1:
            raise ValueError(
                f"pair {pair.get('name')!r} matches {len(loci)} {NULL_CLASS} "
                f"loci in {index_path} (samples {a!r}, {b!r}); the pairs file "
                "and the index disagree"
            )
        locus = loci[0]
        if a != expected[locus]["ctrl"] or b != expected[locus]["pert"]:
            raise ValueError(
                f"pair {pair.get('name')!r} does not run ctrl -> pert: "
                f"sample_a={a!r}, sample_b={b!r}"
            )
        if locus in by_locus:
            raise ValueError(f"locus {locus} has more than one {NULL_CLASS} pair")
        by_locus[locus] = pair["name"]

    unused = sorted(set(expected) - set(by_locus))
    if unused:
        raise ValueError(
            f"{len(unused)} {NULL_CLASS} locus(es) in the index have no pair in "
            f"{pairs_path} (first: {unused[0]}); the pool would be partial"
        )
    return [by_locus[loc] for loc in sorted(by_locus)]


class PartialScaleError(FileNotFoundError):
    """Some, but not all, of a scale's null comparisons have metrics.

    A distinct type so the caller can tell "this scale was never run" (skip it)
    from "this scale is half-built and its pool would be silently smaller than
    it looks" (refuse).
    """


def metrics_path(root, scale, comparison):
    """The pipeline's merged per-comparison metrics for one scale."""
    return os.path.join(root, scale, "window_compare", comparison,
                        f"{comparison}_window_pair_metrics.tsv")


def assemble(root, scale, comparisons):
    """Concatenate every null comparison's metrics at one scale."""
    frames = []
    missing = []
    for comp in comparisons:
        path = metrics_path(root, scale, comp)
        if not os.path.isfile(path):
            missing.append(path)
            continue
        frames.append(pd.read_csv(path, sep="\t"))
    if not frames:
        raise FileNotFoundError(
            f"no metrics found for {scale} under {root}; first expected path: "
            f"{metrics_path(root, scale, comparisons[0])}"
        )
    if missing:
        # A partially-built scale silently shrinks the pool, which changes
        # every p-value computed against it. Refuse rather than warn: the
        # caller can drop the scale explicitly with --scales.
        raise PartialScaleError(
            f"{scale}: {len(missing)} of {len(comparisons)} comparisons have no "
            f"metrics (first: {missing[0]}). Run the pipeline for this scale "
            f"first, or restrict --scales."
        )
    df = pd.concat(frames, ignore_index=True)
    df = df[BACKGROUND_COLUMNS]
    return df


def check_null_only(df, where):
    """Every comparison must be a ``random_insert`` one; nothing scored may leak in."""
    comps = set(df["comparison"].astype(str))
    offenders = sorted(c for c in comps if NULL_CLASS not in c)
    if offenders:
        raise AssertionError(
            f"{where}: background contains non-{NULL_CLASS} comparison(s): "
            f"{offenders[:5]}{' ...' if len(offenders) > 5 else ''}"
        )
    return comps


def check_no_duplicates(df, where):
    """A duplicated logical row is one window counted twice in the null pool."""
    key = ["comparison", "chrom", "window_start", "window_end"]
    dup = df.duplicated(key)
    if dup.any():
        sample = df.loc[dup, key].head(3).to_dict("records")
        raise AssertionError(
            f"{where}: {int(dup.sum())} duplicate background row(s): {sample}"
        )


def check_row_floor(df, knn_k, where, allow_short=False):
    """The KNN step needs at least ``knn_k`` finite rows or it cannot query."""
    numeric = df[KNN_REQUIRED].apply(pd.to_numeric, errors="coerce")
    n_rows = len(df)
    n_finite = int(np.isfinite(numeric.to_numpy(dtype=float)).all(axis=1).sum())
    print(f"[check] {where}: {n_rows} rows ({n_finite} finite) vs knn_k={knn_k}")
    if n_finite < knn_k:
        msg = (f"{where}: {n_finite} valid rows < knn_k={knn_k}; the KNN "
               f"p-value step would refuse this background")
        if not allow_short:
            raise AssertionError(msg)
        print(f"[warn] {msg} -- allowed by --allow-short (not a scoring run)",
              file=sys.stderr)
    return n_rows, n_finite


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--index", default=os.path.join(
        AKITA, "results", "bench20", "index.tsv"),
        help="simulation index TSV (locus_id, perturbation, arm, sample_id, ...)")
    ap.add_argument("--pairs", default=os.path.join(
        AKITA, "config", "bench_pairs.yaml"),
        help="the pairs file the pipeline ran (names the comparison outputs)")
    ap.add_argument("--config", default=DEFAULT_CONFIG)
    ap.add_argument("--scales", nargs="*", default=None,
                    help="window scales (default: the config's presets)")
    ap.add_argument("--out-dir", default=os.path.join(
        AKITA, "results", "background"))
    ap.add_argument("--allow-short", action="store_true",
                    help="permit a pool smaller than knn_k (pilot runs only)")
    args = ap.parse_args(argv)

    knn_k = load_knn_k(args.config)
    root = scale_root(args.config)
    scales = args.scales if args.scales is not None else preset_scales(args.config)
    comparisons = null_comparisons(args.index, args.pairs)
    print(f"[info] {len(comparisons)} {NULL_CLASS} comparison(s) from {args.index}; "
          f"scale root {root}; knn_k={knn_k}")

    os.makedirs(args.out_dir, exist_ok=True)
    produced = 0
    for scale in scales:
        try:
            df = assemble(root, scale, comparisons)
        except PartialScaleError:
            raise            # half a pool is worse than none: never skip silently
        except FileNotFoundError as exc:
            print(f"[warn] {scale}: {exc}", file=sys.stderr)
            continue
        out = os.path.join(args.out_dir, f"background_{scale}.tsv")
        check_null_only(df, out)
        check_no_duplicates(df, out)
        check_row_floor(df, knn_k, out, allow_short=args.allow_short)
        df.to_csv(out, sep="\t", index=False)
        produced += 1
        print(f"[ok] {scale}: {len(df)} rows, "
              f"{df['comparison'].nunique()} comparisons -> {out}")

    if produced == 0:
        raise SystemExit(f"no background file produced for scales {scales}")
    print(f"[ok] {produced} background file(s) in {args.out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
