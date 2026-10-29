#!/usr/bin/env python3
"""Derive ground-truth "affected regions" from a control/perturbed map pair.

Why this exists
---------------
An Akita edit is a single genomic coordinate, but its consequence is not local.
A CTCF-motif insertion can restructure an entire TAD and its neighbourhood, so
scoring a detector by distance-to-edit is simultaneously too strict (it misses
correct detections 200 kb away) and too lenient (any candidate near the edit
counts).

Measured over the 20 CTCF-insertion loci of bench20: the effect falling within
+/-20 kb of the edit (5 bins of 4096 bp = 20.5 kb) is 5.7-12.9% of the total
(median 9.7%), the row effect's peak sits between -389 kb and +213 kb from the
edit (median -4 kb), and only 5 of 20 loci peak on the edit's own bin. A
distance window therefore has to be very wide to contain the peak: the extreme
case needs 95 bins, which covers 74% of the 1 Mb map and carries 71-89% of the
effect mass. Being that wide, it admits almost everything -- which is why the
truth is thresholded rather than stated as a radius.

The ground truth therefore comes from the data: the difference between the two
predicted maps. A bin belongs to the affected set when its ROW-MEAN absolute
delta exceeds a threshold derived from the null distribution (identity control),
which is exactly zero, so the threshold is set by an explicit quantile of the
observed delta instead.

The count domain
----------------
The receiving pipeline never sees Akita's log2(O/E). It sees the integer counts
reconstructed from it, balances them, and re-derives O/E against the matrix's
own diagonal means. Ground truth is scored against THAT, so the delta is
computed here from the count matrices after the same O/E re-derivation -- never
straight from the predicted log2 map.

Taking the delta on RAW counts is wrong for a second, measured reason. Contact
counts fall with distance: on this pair (bench20, L00000) the d = 3 diagonal
averages ~297,000 counts against ~7,700 at d = 255, a 38x span, and the row
median over off-diagonal pixels is ~8,984. A row-mean |delta| over raw counts
is therefore dominated by whatever happened on the diagonal.

Measured on the CTCF-insertion pair of L00000 (edit at region_bp 524288,
bin 128), the two domains select DIFFERENT bins:

    raw counts : 16-25, 30-41, 252-255
    this domain: 10-12, 28-39, 120-126, 252-255

The 120-126 run is present only in the second: it is the region of the map that
actually responds to the insertion, and raw counts never surface it. Neither
domain's unpadded mask contains bin 128 itself -- the edit's own bin reaches
0.0652 against a neighbourhood (118-127) mean of 0.0851, and so falls below the
0.0801 q90 bar -- which is the premise of this whole benchmark. ``build``
therefore pads by ``pad_bins`` (2 by default), and it is that padding which
brings 118-128 over the edit. Padding is part of the definition, not a
convenience: without it no domain would report a region containing the edit.

This is the same count matrix in the same domain the pipeline scores. It is not
bit-identical to the pipeline's own O/E, for two reasons worth stating because
they bound how the truth may be read: the pipeline takes ln where this takes
log2 (a constant factor; it matters only when the absolute ``min_effect`` binds,
and on this pair it does not -- the q90 relative bar of 0.080 dominates the
0.02 floor either way), and the pipeline's expectation comes from cooltools'
``expected-cis`` on the ICE-balanced matrix rather than an arithmetic diagonal
mean. ICE is close to a no-op here: the counts are Sinkhorn pre-balanced before
they are written (R4), so a fresh ICE run returns weights with a coefficient of
variation of 6.6e-7 on the control arm and 7.5e-3 on the perturbed arm. On the
perturbed arm 11 of its 255 weighted bins deviate from the mean by more than
1% -- the worst by 6.5%, in a contiguous block around bin 58 -- and one bin is
left unweighted. So the arm-to-arm difference is common-mode and drops out of a
per-diagonal O/E, while the residual per-bin variation is sub-percent for most
bins and reaches a few percent in that one block.
"""
import argparse
import os
import sys

import numpy as np

#: Diagonal band the pipeline ignores (``hictk balance --ignore-diags 2``).
MIN_DISTANCE = 2


def row_effect(ctrl, pert):
    """Per-bin mean absolute change across the row, ignoring NaN."""
    d = np.abs(pert - ctrl)
    with np.errstate(invalid="ignore"):
        row = np.nanmean(d, axis=1)
    return np.nan_to_num(row, nan=0.0)


def per_diagonal_log2_oe(counts, min_distance=MIN_DISTANCE):
    """log2(O/E) of a count matrix against its OWN per-diagonal mean.

    Each diagonal ``d`` is divided by that diagonal's mean, exactly as the
    pipeline's O/E step does. Pixels that are zero or non-finite carry no
    observation and are NaN, not ``-inf``; an all-zero diagonal is left NaN.

    The ``d < min_distance`` band is excluded: the reconstruction does not
    populate it and hictk masks it, so a value there would be an artefact.
    """
    c = np.asarray(counts, dtype=np.float64)
    if c.ndim != 2 or c.shape[0] != c.shape[1]:
        raise ValueError(f"counts must be square, got shape {c.shape}")
    n = c.shape[0]
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    out = np.full_like(c, np.nan)
    for k in range(int(min_distance), n):
        band = d == k
        vals = c[band]
        finite = vals[np.isfinite(vals)]
        if finite.size == 0:
            continue
        mu = float(finite.mean())
        if mu <= 0:
            continue
        with np.errstate(divide="ignore", invalid="ignore"):
            out[band] = np.log2(np.where(vals > 0, vals / mu, np.nan))
    return out


def row_effect_counts(ctrl, pert, min_distance=MIN_DISTANCE):
    """Per-bin effect of a count-matrix pair, in the pipeline's own O/E domain.

    Returns the row-mean absolute difference of the per-diagonal log2(O/E) maps
    of the two arms. This is the quantity thresholded into the truth: it is
    computed from counts (the domain the pipeline scores), but with the 1/d
    distance trend removed per arm so that a row's effect measures the
    perturbation rather than how close that row sits to the diagonal.
    """
    c = np.asarray(ctrl, dtype=np.float64)
    p = np.asarray(pert, dtype=np.float64)
    if c.shape != p.shape:
        raise ValueError(f"shape mismatch: {c.shape} vs {p.shape}")
    dc = per_diagonal_log2_oe(c, min_distance=min_distance)
    dp = per_diagonal_log2_oe(p, min_distance=min_distance)
    d = np.abs(dp - dc)
    with np.errstate(invalid="ignore"):
        row = np.nanmean(d, axis=1)
    return np.nan_to_num(row, nan=0.0)


def affected_bins_from_effect(row, min_effect=0.02, rel_quantile=0.90):
    """Bins whose row effect exceeds both an absolute and a relative bar."""
    row = np.nan_to_num(np.asarray(row, dtype=np.float64), nan=0.0)
    finite = row[np.isfinite(row)]
    if finite.size == 0 or finite.max() <= min_effect:
        return np.zeros(row.shape, dtype=bool), row
    thr = max(min_effect, float(np.quantile(finite, rel_quantile)))
    return row >= thr, row


def affected_bins(ctrl, pert, min_effect=0.02, rel_quantile=0.90,
                  min_distance=MIN_DISTANCE):
    """Bins whose row effect in the count-derived O/E domain exceeds the bar."""
    row = row_effect_counts(ctrl, pert, min_distance=min_distance)
    return affected_bins_from_effect(row, min_effect=min_effect,
                                     rel_quantile=rel_quantile)


def merge_runs(mask, max_gap=1):
    """Join runs separated by `max_gap` bins, so a one-bin dip does not split a TAD."""
    out = mask.copy()
    idx = np.where(mask)[0]
    for a, b in zip(idx[:-1], idx[1:]):
        if 1 < b - a <= max_gap + 1:
            out[a:b] = True
    return out


def regions(mask, bin_size, chrom, offset, pad_bins=0, row_effect=None):
    """Contiguous True runs -> list of region dicts in genomic coordinates.

    ``row_effect`` is the per-bin effect vector the mask was thresholded from;
    when supplied, each region also carries ``row_effect_max`` over exactly the
    bins its ``[start, end)`` span covers (padding included), which is the
    effect magnitude the evaluation bins its AUROC on.
    """
    out = []
    if pad_bins:
        mask = np.convolve(mask.astype(int), np.ones(2 * pad_bins + 1, int), "same") > 0
    idx = np.where(mask)[0]
    if idx.size == 0:
        return out
    breaks = np.where(np.diff(idx) > 1)[0]
    starts = np.r_[idx[0], idx[breaks + 1]]
    ends = np.r_[idx[breaks], idx[-1]]
    effect = None if row_effect is None else np.asarray(row_effect, dtype=float)
    for s, e in zip(starts, ends):
        rec = {
            "chrom": chrom,
            "start": int(offset + s * bin_size),
            "end": int(offset + (e + 1) * bin_size),
        }
        if effect is not None:
            span = effect[s:e + 1]
            rec["row_effect_max"] = float(np.nanmax(span)) if span.size else 0.0
        out.append(rec)
    return out


def load_counts(path, balance="sinkhorn", sinkhorn_iters=30):
    """Read a .cool as a float count matrix, reconstructing when it is log2(O/E).

    Bench matrices are already integer counts (``value_type="counts"``), and are
    read untouched. A predicted ``value_type="log2_oe"`` map -- what
    ``simulate.py`` writes before conversion -- is passed through the same
    :func:`reconstruct_counts` call ``batch_simulate`` uses, with the same
    defaults, so the truth is computed on the identical counts the pipeline
    will receive.

    The domain is decided by the ``value_type`` ATTRIBUTE, not by the numpy
    dtype: a float count matrix is still counts, and hictk accepts one only
    with ``--count-as-float``.
    """
    import cooler
    import h5py

    cool = cooler.Cooler(path)
    mat = np.asarray(cool.matrix(balance=False)[:], dtype=np.float64)
    with h5py.File(path, "r") as h:
        value_type = h.attrs.get("value_type", "counts")
    if isinstance(value_type, bytes):
        value_type = value_type.decode()
    value_type = str(value_type)
    if value_type != "log2_oe":
        return mat

    try:  # imported as akita_perturb.scripts.groundtruth
        from akita_perturb.scripts.reconstruct_counts import reconstruct_counts
        from akita_perturb.scripts.write_cool import read_log2_cool
    except ImportError:  # executed as a script with this directory on sys.path
        from reconstruct_counts import reconstruct_counts
        from write_cool import read_log2_cool
    mat = read_log2_cool(path)
    return reconstruct_counts(mat, balance=balance,
                              sinkhorn_iters=sinkhorn_iters).astype(np.float64)


def _meta_from_pair(ctrl_path, pert_path, offset=None):
    """bin size / chrom / offset read from the .cool pair itself."""
    import cooler
    import h5py

    cool = cooler.Cooler(ctrl_path)
    order = list(cool.chromnames)
    if len(order) != 1:
        raise ValueError(
            f"{ctrl_path} holds {len(order)} chromosomes; a truth pair must be "
            "one chromosome (the pipeline handles each separately)"
        )
    if cool.binsize is None:
        raise ValueError(f"{ctrl_path} is not on a fixed-size bin grid")
    if offset is None:
        # The pipeline's own per-locus frame: batches write bins from 0 and
        # carry the genomic origin in ``genomic_offset``. Using that attribute
        # keeps truth coordinates in the same frame as window_start, which is
        # what a candidate BED reports.
        with h5py.File(ctrl_path, "r") as h:
            offset = int(h.attrs.get("genomic_offset", 0))
    return {"bin_size": int(cool.binsize), "chrom": order[0],
            "start": int(offset)}


def build(ctrl_path, pert_path, meta_path=None, min_effect=0.02, pad_bins=2,
          rel_quantile=0.90, offset=None, min_distance=MIN_DISTANCE):
    """Affected regions for one control/perturbed count-matrix pair.

    Parameters
    ----------
    ctrl_path, pert_path : str
        The two arms. Either may be a counts .cool (read untouched) or a
        predicted log2(O/E) .cool (reconstructed first), decided per file by
        its ``value_type`` attribute.
    meta_path : str, optional
        Legacy sidecar JSON with ``bin_size``, ``chrom`` and ``start``. When
        omitted -- the normal case now that the count matrices carry no
        sidecar -- those values are read from the .cool pair itself.
    min_effect : float
        Absolute floor on the row effect. Measured over the 20 CTCF-insertion
        loci of bench20, each locus's max row effect runs 0.089-0.455, so 0.02
        is a floor that only binds on a pair with no real change -- and on
        every pair measured the relative q90 bar (0.08 here) sits above it, so
        the floor is not what decides the mask.
    pad_bins : int
        Bins added on each side of every region, so a detector that lands one
        bin outside the peak still counts as a hit.
    rel_quantile : float
        Quantile of the observed per-bin effect used as the relative bar.
    offset : int, optional
        Override the genomic offset; defaults to the file's attribute.

    Returns
    -------
    dict
        ``regions`` (list of dicts with ``chrom, start, end, row_effect_max``),
        ``row_effect`` (per-bin list), ``meta``, ``n_affected_bins``.
    """
    if meta_path is None:
        meta = _meta_from_pair(ctrl_path, pert_path, offset=offset)
    else:
        import json
        with open(meta_path) as f:
            meta = json.load(f)
        if "start" not in meta:
            # ``simulate.py`` records the genomic origin as ``genomic_start``;
            # accept that spelling rather than KeyError on a real sidecar.
            meta["start"] = meta.get("genomic_start",
                                     meta.get("genomic_offset", 0))

    ctrl = load_counts(ctrl_path)
    pert = load_counts(pert_path)
    if ctrl.shape != pert.shape:
        raise ValueError(
            f"the two arms differ in shape: {ctrl.shape} vs {pert.shape}"
        )

    row = row_effect_counts(ctrl, pert, min_distance=min_distance)
    mask, _ = affected_bins_from_effect(row, min_effect=min_effect,
                                        rel_quantile=rel_quantile)
    mask = merge_runs(mask)
    regs = regions(mask, meta["bin_size"], meta["chrom"], meta["start"],
                   pad_bins=pad_bins, row_effect=row)
    return {"regions": regs, "row_effect": row.tolist(), "meta": meta,
            "n_affected_bins": int(mask.sum())}


def write_truth(result, out_path):
    """Write one pair's affected regions as a TSV; header-only when empty.

    A pair whose perturbation left no bin above the bar still gets a file: the
    evaluation distinguishes "scored, nothing changed" (an empty truth, every
    detection a false positive) from "not scored" (no file), and an absent file
    cannot carry that distinction.
    """
    import pandas as pd

    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    cols = ["chrom", "start", "end", "row_effect_max"]
    df = pd.DataFrame(result["regions"])
    if df.empty:
        df = pd.DataFrame(columns=cols)
    else:
        df = df[cols]
    df.to_csv(out_path, sep="\t", index=False)
    return out_path


#: Classes that never produce scored truth.
#:
#: ``identity`` is skipped because its two arms are the same sequence by
#: construction: the effect is exactly zero, so there is no region to derive
#: (an empty truth file would read as "scored, detected nothing").
#:
#: ``random_insert`` is skipped because it is the benchmark's UNSCORED null
#: pool. It exists to feed the KNN background (see build_bench_background.py),
#: and a class that is both background and test inflates its own p-values by
#: construction. Writing truth for it would put it in the scored set by
#: accident, so it takes an explicit opt-in (``--include-null``) reserved for
#: calibration work.
UNSCORED = ("identity", "random_insert")


def pairs_from_index(index_path):
    """``(locus_id, perturbation) -> {'ctrl': path, 'pert': path}``.

    The index holds one row per arm. A key must carry exactly one ``ctrl`` and
    one ``pert`` row; anything else -- a half-written pair, a duplicated arm --
    would silently pair one locus's control with another's perturbation, so it
    is an error rather than a skip.
    """
    import pandas as pd

    df = pd.read_csv(index_path, sep="\t")
    need = {"locus_id", "perturbation", "arm", "cool_uri"}
    missing = need.difference(df.columns)
    if missing:
        raise ValueError(f"index missing columns: {sorted(missing)}")
    out = {}
    problems = []
    for (locus, cls), grp in df.groupby(["locus_id", "perturbation"],
                                        sort=True):
        arms = {}
        for arm, sub in grp.groupby("arm"):
            uris = list(sub["cool_uri"])
            if len(uris) != 1:
                problems.append(f"{locus} {cls} arm {arm}: {len(uris)} rows")
                continue
            arms[arm] = uris[0]
        if set(arms) != {"ctrl", "pert"}:
            problems.append(f"{locus} {cls}: arms {sorted(arms)}")
            continue
        out[(locus, cls)] = arms
    if problems:
        raise ValueError("malformed index entries:\n  " + "\n  ".join(problems))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--index", required=True,
                    help="simulation index TSV (locus_id, perturbation, arm, "
                         "cool_uri, ...)")
    ap.add_argument("--out", required=True, help="output directory for truth TSVs")
    ap.add_argument("--min-effect", type=float, default=0.02)
    ap.add_argument("--rel-quantile", type=float, default=0.90)
    ap.add_argument("--pad-bins", type=int, default=2)
    ap.add_argument("--skip", nargs="*", default=list(UNSCORED),
                    help="classes to skip (default: identity, whose pair is "
                         "identical by construction, and random_insert, the "
                         "unscored null pool that feeds the background)")
    ap.add_argument("--only", nargs="*", default=None,
                    help="restrict to these classes")
    ap.add_argument("--include-null", action="store_true",
                    help="also emit truth for random_insert; calibration only, "
                         "never for scoring")
    args = ap.parse_args(argv)

    pairs = pairs_from_index(args.index)
    skip = set(args.skip)
    if args.include_null:
        skip.discard("random_insert")
    only = None if args.only is None else set(args.only)
    selected = [
        (locus, cls) for (locus, cls) in sorted(pairs)
        if cls not in skip and (only is None or cls in only)
    ]
    if not selected:
        raise SystemExit(f"no pairs selected from {args.index} "
                         f"(skip={sorted(skip)}, only={args.only})")

    # Report the derivation, not a remembered total: the class mix is an
    # outcome of the simulation (ctcf_delete only exists where a PWM scan found
    # a qualifying site), so a hardcoded count would silently drift.
    totals = {}
    for (_locus, cls) in pairs:
        totals[cls] = totals.get(cls, 0) + 1
    print(f"[info] {args.index}: {len(pairs)} pairs total; per class: "
          + ", ".join(f"{c}={totals[c]}" for c in sorted(totals))
          + f"; skipped ({', '.join(sorted(skip))})")

    os.makedirs(args.out, exist_ok=True)
    n_regions = 0
    n_empty = 0
    by_class = {}
    for i, (locus, cls) in enumerate(selected, start=1):
        arms = pairs[(locus, cls)]
        res = build(arms["ctrl"], arms["pert"], min_effect=args.min_effect,
                    rel_quantile=args.rel_quantile, pad_bins=args.pad_bins)
        out = os.path.join(args.out, f"{locus}__{cls}.tsv")
        write_truth(res, out)
        n = len(res["regions"])
        n_regions += n
        n_empty += (n == 0)
        by_class[cls] = by_class.get(cls, 0) + 1
        print(f"[{i}/{len(selected)}] {locus}__{cls}: {n} region(s), "
              f"{res['n_affected_bins']} affected bin(s) -> {out}", flush=True)

    print(f"[ok] wrote {len(selected)} truth file(s) to {args.out}; "
          f"{n_regions} region(s), {n_empty} empty; per class: "
          + ", ".join(f"{c}={by_class[c]}" for c in sorted(by_class)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
