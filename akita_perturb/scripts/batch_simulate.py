#!/usr/bin/env python3
"""Simulate every (locus, perturbation class) pair and hand back count matrices.

Why this exists as one process
------------------------------
A subprocess per locus reloaded TensorFlow each time (several seconds of import
plus model load) and the login node reaped the batch with SIGKILL after a
handful of loci. So the network, the FASTA handle and the CTCF motif are loaded
ONCE here and passed into :func:`simulate.simulate_region`, which accepts them
for exactly this purpose.

What is written
---------------
``simulate_region`` writes ``<prefix>.ctrl.cool`` / ``<prefix>.pert.cool`` as
Akita's native **log2(O/E)**, which the receiving pipeline cannot use. Each arm
is therefore converted with :func:`reconstruct_counts.reconstruct_counts`
(integer counts, Sinkhorn pre-balanced) and re-written via
:func:`reconstruct_counts.write_counts_cool`, so an indexed row's ``cool_uri``
always points at a pipeline-ready integer count matrix. The log2 maps are kept
under ``<out_dir>/log2/`` so ``check_roundtrip.py --scan`` can still gate them.

Control reuse
-------------
``simulate_region`` runs the control forward once per call, so N classes over
one locus would cost N control passes over identical sequence. The model handed
in is wrapped in a small memo keyed on the window sequence, so the control map
is computed once per window per locus and reused by every class -- including
``identity``, whose two passes are on the same sequence by definition. Akita is
deterministic, so a memo hit returns exactly what a recomputation would.

Coordinates
-----------
Every locus is written on the same 256-bin grid (bins start at 0 -- see
``write_cool``), so window IDs are comparable across loci. The true genomic
start is preserved in the sidecar JSON and in the ``genomic_offset`` attribute.

Usage
-----
    batch_simulate.py --n-loci 3 --classes identity,ctcf_insert --out-dir /tmp/x
"""
import argparse
import hashlib
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "vendor", "basenji"))

import cooler
import numpy as np
import pandas as pd

from select_loci import DEFAULT_LENGTH, DEFAULT_START, select_loci

# Defaults mirror simulate.py so this runner and the single-region CLI agree.
DEFAULT_FASTA = os.path.join(HERE, "..", "ref", "hg38.fa")
DEFAULT_MOTIF = os.path.join(HERE, "..", "ref", "ctcf_jaspar.meme")
DEFAULT_WEIGHTS = os.path.join(HERE, "..", "weights", "model_best_v1.h5")
DEFAULT_TARGET = "HFF"
DEFAULT_CLASSES = ["identity", "ctcf_insert", "ctcf_delete",
                   "random_delete", "random_insert"]

ARMS = ("ctrl", "pert")


class _MemoModel:
    """Replay a loaded model's window predictions for a small set of sequences.

    ``simulate_region`` asks for the control window's map once per class, and
    for ``identity`` it asks for the perturbed map on the very same sequence.
    Akita is deterministic, so caching by sequence text removes those repeats
    without changing a single number. The cache is tiny: one locus touches two
    control windows plus one edited window per class, so ``max_entries`` must
    exceed ``2 + len(classes)`` or the controls are evicted mid-locus and
    recomputed (8 covers the five benchmark classes; a 448x448 float32 map is
    ~800 kB, so the whole cache is a few MB).
    """

    def __init__(self, model, max_entries=8):
        self._model = model
        self._max = max_entries
        self._cache = {}
        self._order = []
        self.hits = 0
        self.misses = 0

    def predict_window(self, seq):
        if seq in self._cache:
            self.hits += 1
            return self._cache[seq]
        self.misses += 1
        mat = self._model.predict_window(seq)
        # The SAME array is cached and returned; no copy is made (a 448x448
        # float32 map is ~800 kB and this is the hot path). That is safe only
        # because every consumer -- coarsen_2x2 and Stitcher.add -- reads its
        # input and never writes to it. A caller that mutates the returned
        # array WILL poison later hits; copy first if that ever changes.
        self._cache[seq] = mat
        self._order.append(seq)
        if len(self._order) > self._max:
            self._cache.pop(self._order.pop(0), None)
        return mat

    def __getattr__(self, name):  # delegate anything else to the real model
        return getattr(self._model, name)


def _load_inputs(fasta, weights, motif_path, target):
    """Load the FASTA, network and motif once. Imported lazily so that the
    selection-only side of the benchmark stays importable without TensorFlow."""
    import pysam
    from perturb import read_motif
    from predict import Akita

    fa = pysam.FastaFile(fasta)
    model = Akita(weights, target=target)
    motif = read_motif(motif_path)
    return fa, model, motif


def _seed_for(locus_id, perturbation, base=0):
    """Stable per-(locus, class) seed, so a rerun reproduces the same edits."""
    digest = hashlib.sha256(f"{locus_id}|{perturbation}".encode()).digest()
    return int(base + int.from_bytes(digest[:4], "big") % 2 ** 31)


def n_fraction(fa, chrom, start, end):
    """Fraction of N bases in ``[start, end)``, case-insensitively.

    Akita has no genome to predict from inside an assembly gap: chr1 carries
    ~18 Mb of N in its centromeric array, and the loci that land there are
    extrapolations, not measurements. The value travels with every sample so
    the evaluation can exclude those loci (Task 7) while the exclusion stays
    auditable in the manifest (Task 3). It is deliberately NOT used to drop
    loci here -- the tiling is the plan's, and silently changing it would make
    the benchmark harder to reproduce.
    """
    seq = fa.fetch(chrom, int(start), int(end)).upper()
    if not seq:
        return 0.0
    n = np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)
    return float((n == ord("N")).mean())


def _convert_arm(log2_path, out_path, sinkhorn_iters, chrom="chr1"):
    """log2(O/E) .cool -> integer counts .cool at ``out_path``.

    The source map is left in place: ``check_roundtrip.py --scan`` gates the
    pair delta against exactly those log2 files.

    ``chrom`` is the locus's own chromosome. ``write_counts_cool`` defaults to
    "chr1", which silently mislabels every sample from another chromosome --
    the benchmark is chr1 today, but a chr2 sample labelled chr1 is corrupt
    data that nothing downstream would catch. Bins stay on the shared 0-based
    grid (``chrom_offset=0``, pseudo coordinates); the true genomic origin is
    recorded in the sidecar JSON and in the index.
    """
    from reconstruct_counts import reconstruct_counts, write_counts_cool
    from write_cool import read_log2_cool

    cool = cooler.Cooler(log2_path)
    mat = read_log2_cool(log2_path)
    counts = reconstruct_counts(mat, balance="sinkhorn",
                                sinkhorn_iters=sinkhorn_iters)
    return write_counts_cool(counts, out_path, bin_size=cool.binsize,
                             chrom=chrom)


def batch_simulate(loci, classes, out_dir, *, sinkhorn_iters=30,
                   fasta=DEFAULT_FASTA, motif_path=DEFAULT_MOTIF,
                   weights=DEFAULT_WEIGHTS, target=DEFAULT_TARGET,
                   seed=0, fa=None, model=None, motif=None, verbose=True,
                   resume=False):
    """Simulate ``classes`` at every locus and return the sample index.

    Parameters
    ----------
    loci : DataFrame
        As returned by :func:`select_loci`; only ``locus_id``, ``chrom``,
        ``start`` and ``end`` are read.
    classes : list of str
        Perturbation names accepted by ``simulate.PERTURBATIONS``. Passing
        ``random_insert`` here is harmless; it is consumed only by the
        background builder in a later task.
    out_dir : str
        Root output directory. Counts land at
        ``<out_dir>/<locus_id>__<class>__<arm>.cool`` and the intermediate
        log2(O/E) maps at ``<out_dir>/log2/<locus_id>__<class>.{ctrl,pert}.cool``.
    sinkhorn_iters : int
        Sinkhorn iterations handed to ``reconstruct_counts``. The plan's
        ``balance_correct`` integer knob belonged to a slope-correction API that
        Task 1 removed in favour of ``balance="sinkhorn"``; the iteration count
        is the part of it that still exists.
    fa, model, motif : objects, optional
        Pre-loaded inputs. Supplied on a second call (or from a test) to avoid
        reloading TensorFlow.

    Returns
    -------
    DataFrame
        Columns ``locus_id, perturbation, arm, cool_uri, sample_id``, one row
        per written count matrix. ``cool_uri`` is absolute.
    """
    if not classes:
        raise ValueError("classes must be non-empty")
    unknown = [c for c in classes if c not in _perturbation_names()]
    if unknown:
        raise ValueError(f"unknown perturbation class(es): {unknown}")

    out_dir = os.path.abspath(out_dir)
    log2_dir = os.path.join(out_dir, "log2")
    os.makedirs(log2_dir, exist_ok=True)

    # Each input is loaded only if it was NOT supplied. A single
    # ``if fa is None or model is None or motif is None`` throws away every
    # supplied object as soon as one of them is missing -- a test passing a
    # fake model but no FASTA silently got 1.5 s of real Akita weights back.
    owned_fa = fa is None
    if fa is None:
        import pysam
        fa = pysam.FastaFile(fasta)
    try:
        if model is None or motif is None:
            if model is None:
                from predict import Akita
                model = Akita(weights, target=target)
            if motif is None:
                from perturb import read_motif
                motif = read_motif(motif_path)
        rows, skipped = _run_loci(
            loci, classes, out_dir, log2_dir, fa, model, motif,
            sinkhorn_iters=sinkhorn_iters, seed=seed, verbose=verbose,
            resume=resume)
    finally:
        # Only close what this call opened; a caller's handle is theirs.
        if owned_fa:
            fa.close()

    if verbose:
        n_loci = len(loci)
        print(f"[ok] {len(rows)} count matrices from {n_loci} loci x "
              f"{len(classes)} classes", flush=True)
        for cls in classes:
            n_skip = len(skipped[cls])
            detail = f" ({', '.join(skipped[cls])})" if n_skip else ""
            print(f"[ok] {cls}: {n_loci - n_skip}/{n_loci} loci applied, "
                  f"{n_skip} skipped{detail}", flush=True)
    return pd.DataFrame(rows, columns=["locus_id", "perturbation", "arm",
                                       "cool_uri", "sample_id", "n_frac"])


def _run_loci(loci, classes, out_dir, log2_dir, fa, model, motif, *,
              sinkhorn_iters, seed, verbose, resume=False):
    """The locus x class loop. Returns ``(rows, skipped)``.

    Split out so :func:`batch_simulate` can close a FASTA handle it opened
    without closing one the caller owns.
    """
    from simulate import simulate_region

    memo_model = _MemoModel(model)
    rows = []
    # A class that cannot be applied at a locus is SKIPPED for that locus: no
    # pair is written and the locus contributes nothing to that class. The
    # alternative -- emitting the control twice -- looks like a perturbation
    # that detected nothing, which is worse than a missing sample.
    skipped = {cls: [] for cls in classes}
    n_loci = len(loci)
    t_start = time.time()
    for i, row in enumerate(loci.itertuples(index=False), start=1):
        locus_id = row.locus_id
        chrom = row.chrom
        start = int(row.start)
        length = int(row.end) - start
        n_frac = n_fraction(fa, chrom, start, start + length)
        if verbose and n_frac > 0.5:
            print(f"[warn] {locus_id} {chrom}:{start} is {100 * n_frac:.0f}% N "
                  f"-- degenerate, flagged via n_frac", flush=True)
        for cls in classes:
            stem = f"{locus_id}__{cls}"
            prefix = os.path.join(log2_dir, stem)
            # A resumed run reuses a pair only when EVERY artifact of it is on
            # disk: both count matrices and the sidecar that records the edit.
            # A half-written pair fails this test and is recomputed, so a
            # resumed run can never mix one run's control with another's.
            if resume and all(os.path.exists(p) for p in (
                    os.path.join(out_dir, f"{stem}__ctrl.cool"),
                    os.path.join(out_dir, f"{stem}__pert.cool"),
                    os.path.join(log2_dir, stem + ".index.json"))):
                # Existing count/index files alone cannot establish that the
                # old conversion preserved model support. Never silently
                # resume an unaudited legacy cohort after this correction.
                from write_cool import read_log2_cool
                for arm in ARMS:
                    read_log2_cool(prefix + f".{arm}.cool")
                if verbose:
                    print(f"[skip] {stem}: already complete", flush=True)
                with open(os.path.join(log2_dir, stem + ".index.json")) as f:
                    sidecar = json.load(f)
                for arm in ARMS:
                    rows.append({
                        "locus_id": locus_id,
                        "perturbation": cls,
                        "arm": arm,
                        "cool_uri": os.path.join(out_dir, f"{stem}__{arm}.cool"),
                        "sample_id": f"{stem}__{arm}",
                        "n_frac": sidecar.get("n_frac", n_frac),
                    })
                # A completed pair that carried an edit is not a skip.
                if cls != "identity" and not sidecar.get("edits"):
                    skipped[cls].append(locus_id)
                continue
            if verbose:
                print(f"[sim] {i}/{n_loci} {stem} <- {chrom}:{start} "
                      f"len={length}", flush=True)
            meta = simulate_region(
                chrom=chrom, start=start, length=length, perturb=cls,
                out=prefix, fasta=None, motif_path=None,
                weights=None, target=getattr(memo_model, "target", "HFF"),
                seed=_seed_for(locus_id, cls, base=seed),
                pseudo_coord=True, perturb_bp=None,
                model=memo_model, fa=fa, motif=motif,
            )
            # ``identity`` is DEFINED to change nothing; every other class must
            # report an edit. No edit from those means the class did not apply
            # (delete_ctcf found no qualifying site in range).
            if cls != "identity" and not meta.get("edits"):
                skipped[cls].append(locus_id)
                if verbose:
                    print(f"[warn] {stem}: no site qualified -- SKIPPING this "
                          f"locus for {cls}", file=sys.stderr, flush=True)
                # Remove EVERY artifact of the skipped pair, not just the log2
                # intermediates: a rerun into the same out_dir would otherwise
                # leave last run's counts and sidecar looking like this run's.
                for path in (prefix + ".ctrl.cool", prefix + ".pert.cool",
                             prefix + ".json",
                             prefix + ".index.json",
                             os.path.join(out_dir, f"{stem}__ctrl.cool"),
                             os.path.join(out_dir, f"{stem}__pert.cool")):
                    if os.path.exists(path):
                        os.remove(path)
                continue
            for arm in ARMS:
                src = meta[f"{arm}_cool"]
                dst = os.path.join(out_dir, f"{stem}__{arm}.cool")
                _convert_arm(src, dst, sinkhorn_iters, chrom=chrom)
                rows.append({
                    "locus_id": locus_id,
                    "perturbation": cls,
                    "arm": arm,
                    "cool_uri": dst,
                    "sample_id": f"{stem}__{arm}",
                    "n_frac": n_frac,
                })
            # Record where the counts came from alongside the log2 pair.
            with open(os.path.join(log2_dir, stem + ".index.json"), "w") as f:
                json.dump({"locus_id": locus_id, "perturbation": cls,
                           "chrom": chrom,
                           "sample_id_ctrl": f"{stem}__ctrl",
                           "sample_id_pert": f"{stem}__pert",
                           "edits": meta.get("edits", []),
                           "n_hits": _n_hits(meta),
                           "n_frac": n_frac,
                           "genomic_start": start,
                           "genomic_offset": 0,
                           "length": length,
                           "bin_size": meta.get("bin_size")},
                          f, indent=2)

    if verbose:
        print(f"[ok] {n_loci} loci x {len(classes)} classes in "
              f"{time.time() - t_start:.1f}s; forward passes: "
              f"{memo_model.misses} model, {memo_model.hits} cache hits",
              flush=True)
    return rows, skipped


def _n_hits(meta):
    """Site count reported by a scan-based edit, if the class used one."""
    for edit in meta.get("edits") or []:
        if "n_hits" in edit:
            return edit["n_hits"]
    return None


def _perturbation_names():
    from simulate import PERTURBATIONS

    return set(PERTURBATIONS)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n-loci", type=int, default=3)
    ap.add_argument("--classes", default=",".join(DEFAULT_CLASSES),
                    help="comma-separated perturbation classes")
    ap.add_argument("--out-dir",
                    default=os.path.join(ROOT, "akita_perturb", "results", "bench"))
    ap.add_argument("--chrom", default="chr1")
    ap.add_argument("--length", type=int, default=DEFAULT_LENGTH)
    ap.add_argument("--start", type=int, default=DEFAULT_START)
    ap.add_argument("--sinkhorn-iters", type=int, default=30)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--index-out", help="write the sample index TSV here")
    ap.add_argument("--resume", action="store_true",
                    help="reuse any (locus, class) pair whose two count "
                         "matrices and sidecar are all on disk; a killed "
                         "300-locus run is ~5 h of CPU to repeat otherwise")
    args = ap.parse_args()

    classes = [c.strip() for c in args.classes.split(",") if c.strip()]
    loci = select_loci(n=args.n_loci, chrom=args.chrom,
                       length=args.length, start=args.start)
    index = batch_simulate(loci, classes, args.out_dir,
                           sinkhorn_iters=args.sinkhorn_iters, seed=args.seed,
                           resume=args.resume)
    if args.index_out:
        index.to_csv(args.index_out, sep="\t", index=False)
        print(f"[ok] index -> {args.index_out}")
    else:
        print(index.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
