#!/usr/bin/env python3
"""Generate control/perturbed contact maps for one region and one perturbation.

Produces a .cool at 4096 bp holding **log2(O/E)**, plus a JSON sidecar
describing exactly what was edited. The receiving Snakemake pipeline skips ICE
and O/E recomputation for these files (see config/akita-perturb.yaml).

Usage
-----
    simulate.py --chrom chr1 --start 100000000 --length 3000000 \
        --perturb ctcf_insert --out results/akita/sim1
"""
import argparse
import json
import os
import sys

os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "vendor", "basenji"))

import numpy as np
import pysam

from perturb import (read_motif, insert_ctcf, delete_ctcf, delete_random,
                     insert_random, shuffle, identity)
from predict import Akita, SEQ_LEN, coarsen_2x2
from tile import Stitcher, window_starts, valid_span, BIN_COARSE, FLANK
from write_cool import write_cool

PERTURBATIONS = {
    "identity": identity,
    "ctcf_insert": insert_ctcf,
    "ctcf_delete": delete_ctcf,
    "random_delete": delete_random,
    "random_insert": insert_random,
    "shuffle": shuffle,
}

# ``simulate.py`` is reachable under two names: ``simulate`` (this directory is
# on sys.path, which is how the scripts and batch_simulate.py import it) and
# ``akita_perturb.scripts.simulate`` (which is how the tests import it). Python
# keys modules by name, so that is TWO module objects over one file, each with
# its own PERTURBATIONS -- a patch on one was invisible to the other, and a
# class stubbed out to decline its edit still got applied. Registering both
# names for whichever copy imported first makes them the same object.
if __name__ in sys.modules:
    for _alias in ("simulate", "akita_perturb.scripts.simulate"):
        sys.modules.setdefault(_alias, sys.modules[__name__])


def dispatch_table():
    """The PERTURBATIONS table :func:`simulate_region` actually consults.

    Looked up through the canonical module rather than the local global so
    that a caller which patched either import path sees its patch take effect.
    """
    for alias in ("akita_perturb.scripts.simulate", "simulate"):
        mod = sys.modules.get(alias)
        if mod is not None:
            return mod.PERTURBATIONS
    return PERTURBATIONS


def fetch(fa, chrom, start, end):
    """Fetch with padding; returns (seq, offset) where offset is the genomic
    coordinate of seq[0]."""
    lo = max(0, start)
    hi = min(fa.get_reference_length(chrom), end)
    seq = fa.fetch(chrom, lo, hi).upper()
    # pad to the requested span so relative coordinates stay aligned
    if lo != start:
        seq = "N" * (lo - start) + seq
    if hi != end:
        seq = seq + "N" * (end - hi)
    return seq, start


def simulate_region(chrom, start, length, perturb, out, fasta, motif_path,
                    weights, target, seed, pseudo_coord, perturb_bp,
                    model=None, fa=None, motif=None):
    """Simulate one region. Reuses ``model``/``fa``/``motif`` when supplied so a
    batch loads the network once instead of once per locus -- repeated TF loads
    were being killed by the login node."""
    rng = np.random.default_rng(seed)
    fa = fa if fa is not None else pysam.FastaFile(fasta)
    model = model if model is not None else Akita(weights, target=target)
    motif = motif if motif is not None else read_motif(motif_path)

    region = length
    n_bins = int(np.ceil(region / BIN_COARSE))
    starts = window_starts(region)

    ctrl = Stitcher(n_bins)
    pert = Stitcher(n_bins)
    edits = []

    edit_bp = region // 2 if perturb_bp is None else perturb_bp
    if not 0 <= edit_bp < region:
        raise SystemExit(f"--perturb-bp {edit_bp} outside region [0,{region})")
    edit_window = None
    for s in starts:
        g0, g1 = valid_span(s)
        if g0 <= edit_bp < g1:
            edit_window = s
            break
    if edit_window is None:
        raise SystemExit("no window covers the requested edit site")
    # Region coordinate -> index into THIS window's 1 Mb fetch. ``fetch`` is
    # called with ``start + s`` as its origin, so seq[i] is region base
    # ``s + i`` and the index for ``edit_bp`` is just ``edit_bp - s``.
    #
    # This used to read ``SEQ_LEN // 2 + (edit_bp - (edit_window + FLANK))``,
    # which adds the window centre to a value that is ALREADY window-relative.
    # For a 1 Mb region the edit window starts at -FLANK, so the result was
    # ``len(seq)`` itself -- one past the end. Every position-carrying edit
    # (ctcf_delete, random_delete, random_insert) was drawn against a site
    # that did not exist: delete_ctcf found no hit within 100 kb of it and
    # returned (None, None), and the locus was skipped for the class.
    edit_pos = edit_bp - edit_window

    for s in starts:
        g0, g1 = valid_span(s)
        buf0, buf1 = s, s + SEQ_LEN
        seq, off = fetch(fa, chrom, start + buf0, start + buf1)
        assert len(seq) == SEQ_LEN, (len(seq), SEQ_LEN)

        m_ctrl = model.predict_window(seq)

        # ``shuffle`` rewrites the whole window, so it is applied everywhere;
        # every other class edits one site and is applied once.
        apply_here = (perturb == "shuffle") or (s == edit_window)
        if not apply_here:
            m_seq, edit = seq, None
        else:
            fn = dispatch_table()[perturb]
            # Identity and shuffle take no site; passing one is harmless (they
            # ignore it) but there is nothing to pass. CTCF edits need the
            # motif and the scanned site; the rest take the site and an rng.
            if perturb in ("identity", "shuffle"):
                m_seq, edit = fn(seq, rng=rng)
            elif perturb in ("ctcf_insert", "ctcf_delete"):
                m_seq, edit = fn(seq, motif, pos=edit_pos, rng=rng)
            else:
                m_seq, edit = fn(seq, rng=rng, pos=edit_pos)

        m_pert = model.predict_window(m_seq) if edit is not None else m_ctrl

        c_ctrl = coarsen_2x2(m_ctrl)
        c_pert = coarsen_2x2(m_pert) if edit is not None else c_ctrl

        ctrl.add(c_ctrl, g0, g1)
        pert.add(c_pert, g0, g1)

        if edit is not None:
            edit = dict(edit)
            edit["window_start"] = s
            # Inverse of the mapping above: seq index i is region base s + i.
            # ``identity`` (len 0) and ``shuffle`` (whole window) carry a
            # placeholder ``pos`` and no meaningful point, so they get no
            # coordinate rather than a made-up one.
            if 0 < edit["len"] < region:
                edit["region_bp"] = s + edit["pos"]
                edit["genomic_bp"] = start + edit["region_bp"]
            edits.append(edit)

    os.makedirs(os.path.dirname(os.path.abspath(out)) or ".", exist_ok=True)
    ctrl_path = out + ".ctrl.cool"
    pert_path = out + ".pert.cool"
    frame_chrom = chrom
    frame_start = 0 if pseudo_coord else start
    write_cool(ctrl.result(), frame_chrom, frame_start, ctrl_path)
    write_cool(pert.result(), frame_chrom, frame_start, pert_path)

    meta = {
        "chrom": chrom, "start": start, "length": length,
        "bin_size": BIN_COARSE, "value_type": "log2_oe",
        "target": target, "perturbation": perturb,
        "edits": edits,
        "perturb_bp": edit_bp,
        "genomic_start": start,
        "pseudo_coord": bool(pseudo_coord),
        "frame_start": frame_start,
        "ctrl_cool": ctrl_path, "pert_cool": pert_path,
    }
    with open(out + ".json", "w") as f:
        json.dump(meta, f, indent=2)
    return meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--start", type=int, required=True)
    ap.add_argument("--length", type=int, required=True)
    ap.add_argument("--perturb", required=True, choices=sorted(PERTURBATIONS))
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--fasta", default=os.path.join(HERE, "..", "ref", "hg38.fa"))
    ap.add_argument("--motif", default=os.path.join(HERE, "..", "ref", "ctcf_jaspar.meme"))
    ap.add_argument("--weights", default=os.path.join(HERE, "..", "weights", "model_best_v1.h5"))
    ap.add_argument("--target", default="HFF")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--pseudo-coord", action="store_true",
                    help="write bins at 0-based coordinates under --chrom; used to "
                         "compare two DIFFERENT loci on a shared window grid")
    ap.add_argument("--perturb-bp", type=int, default=None,
                    help="region-relative edit site; default = region centre")
    args = ap.parse_args()

    meta = simulate_region(
        chrom=args.chrom, start=args.start, length=args.length,
        perturb=args.perturb, out=args.out, fasta=args.fasta,
        motif_path=args.motif, weights=args.weights, target=args.target,
        seed=args.seed, pseudo_coord=args.pseudo_coord,
        perturb_bp=args.perturb_bp,
    )
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
