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
        seq = _fit_to_input_length(seq)
        if seq in self._cache:
            self.hits += 1
            return self._cache[seq]
        self.misses += 1
        mat = self._model.predict_window(seq)
        # Return a copy on store: simulate_region hands the array to
        # coarsen_2x2 (which does not mutate) and the Stitcher (which does not
        # either), but a caller mutating it must not poison later hits.
        self._cache[seq] = mat
        self._order.append(seq)
        if len(self._order) > self._max:
            self._cache.pop(self._order.pop(0), None)
        return mat

    def __getattr__(self, name):  # delegate anything else to the real model
        return getattr(self._model, name)


def _fit_to_input_length(seq):
    """Restore a too-short window to Akita's input length by symmetric N-pad.

    A deletion class removes ``size`` bases from the edit window, so that
    window's sequence comes back shorter than one model input and
    ``predict_window`` raises ``ValueError``. (It handles only the oversize
    case, where the excess is centre-cropped.) Both deletion classes were
    therefore unusable through this path.

    Padding is symmetric and at the window CENTRE, because that is where the
    edit sits and where the model's fixed-size contract expects signal: each
    flank shifts by ``(len - SEQ_LEN) / 2`` bp -- at most 50 bp, far below one
    2048 bp fine bin, so no bin sees a different base. N is the one-hot
    "unknown" input, which is what the chromosome edges already use.
    """
    from predict import SEQ_LEN

    excess = len(seq) - SEQ_LEN
    if excess >= 0:
        return seq  # predict_window centre-crops oversize input itself
    left = (-excess) // 2
    right = -excess - left
    return "N" * left + seq + "N" * right


def _load_inputs(fasta, weights, motif_path, target):
    """Load the FASTA, network and motif once. Imported lazily so that the
    selection-only side of the benchmark stays importable without TensorFlow."""
    import pysam
    from perturb import read_meme
    from predict import Akita

    fa = pysam.FastaFile(fasta)
    model = Akita(weights, target=target)
    motif = read_meme(motif_path)
    return fa, model, motif


def _seed_for(locus_id, perturbation, base=0):
    """Stable per-(locus, class) seed, so a rerun reproduces the same edits."""
    digest = hashlib.sha256(f"{locus_id}|{perturbation}".encode()).digest()
    return int(base + int.from_bytes(digest[:4], "big") % 2 ** 31)


def _convert_arm(log2_path, out_path, sinkhorn_iters):
    """log2(O/E) .cool -> integer counts .cool at ``out_path``.

    The source map is left in place: ``check_roundtrip.py --scan`` gates the
    pair delta against exactly those log2 files.
    """
    from reconstruct_counts import reconstruct_counts, write_counts_cool

    cool = cooler.Cooler(log2_path)
    mat = cool.matrix(balance=False)[:]
    counts = reconstruct_counts(mat, balance="sinkhorn",
                                sinkhorn_iters=sinkhorn_iters)
    return write_counts_cool(counts, out_path, bin_size=cool.binsize)


def batch_simulate(loci, classes, out_dir, *, sinkhorn_iters=30,
                   fasta=DEFAULT_FASTA, motif_path=DEFAULT_MOTIF,
                   weights=DEFAULT_WEIGHTS, target=DEFAULT_TARGET,
                   seed=0, fa=None, model=None, motif=None, verbose=True):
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

    if fa is None or model is None or motif is None:
        fa, model, motif = _load_inputs(fasta, weights, motif_path, target)
    memo_model = _MemoModel(model)

    from simulate import simulate_region

    rows = []
    # A class whose edit function declines (``delete_ctcf`` returns None when no
    # exact motif instance exists) leaves the arm identical to the control:
    # simulate_region then reuses the control map and records no edit. That is
    # data that looks like a perturbation but is not one, so it is counted and
    # reported rather than passed downstream silently.
    no_edit = {cls: 0 for cls in classes}
    n_loci = len(loci)
    t_start = time.time()
    for i, row in enumerate(loci.itertuples(index=False), start=1):
        locus_id = row.locus_id
        chrom = row.chrom
        start = int(row.start)
        length = int(row.end) - start
        for cls in classes:
            stem = f"{locus_id}__{cls}"
            prefix = os.path.join(log2_dir, stem)
            if verbose:
                print(f"[sim] {i}/{n_loci} {stem} <- {chrom}:{start} "
                      f"len={length}", flush=True)
            meta = simulate_region(
                chrom=chrom, start=start, length=length, perturb=cls,
                out=prefix, fasta=fasta, motif_path=motif_path,
                weights=weights, target=target,
                seed=_seed_for(locus_id, cls, base=seed),
                pseudo_coord=True, perturb_bp=None,
                model=memo_model, fa=fa, motif=motif,
            )
            if not meta.get("edits"):
                no_edit[cls] += 1
                if verbose:
                    print(f"[warn] {stem}: edit function produced no change "
                          f"-- this arm equals its control", file=sys.stderr,
                          flush=True)
            for arm in ARMS:
                src = meta[f"{arm}_cool"]
                dst = os.path.join(out_dir, f"{stem}__{arm}.cool")
                _convert_arm(src, dst, sinkhorn_iters)
                rows.append({
                    "locus_id": locus_id,
                    "perturbation": cls,
                    "arm": arm,
                    "cool_uri": dst,
                    "sample_id": f"{stem}__{arm}",
                })
            # Record where the counts came from alongside the log2 pair.
            with open(os.path.join(log2_dir, stem + ".index.json"), "w") as f:
                json.dump({"locus_id": locus_id, "perturbation": cls,
                           "sample_id_ctrl": f"{stem}__ctrl",
                           "sample_id_pert": f"{stem}__pert",
                           "edits": meta.get("edits", []),
                           "genomic_start": start, "length": length,
                           "bin_size": meta.get("bin_size")},
                          f, indent=2)

    if verbose:
        print(f"[ok] {len(rows)} count matrices from {n_loci} loci x "
              f"{len(classes)} classes in {time.time() - t_start:.1f}s; "
              f"forward passes: {memo_model.misses} model, "
              f"{memo_model.hits} cache hits", flush=True)
        for cls, n_bad in no_edit.items():
            if n_bad:
                print(f"[warn] {cls}: {n_bad}/{n_loci} loci had NO edit "
                      f"applied (degenerate, equals control)", flush=True)
    return pd.DataFrame(rows, columns=["locus_id", "perturbation", "arm",
                                       "cool_uri", "sample_id"])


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
    args = ap.parse_args()

    classes = [c.strip() for c in args.classes.split(",") if c.strip()]
    loci = select_loci(n=args.n_loci, chrom=args.chrom,
                       length=args.length, start=args.start)
    index = batch_simulate(loci, classes, args.out_dir,
                           sinkhorn_iters=args.sinkhorn_iters, seed=args.seed)
    if args.index_out:
        index.to_csv(args.index_out, sep="\t", index=False)
        print(f"[ok] index -> {args.index_out}")
    else:
        print(index.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
