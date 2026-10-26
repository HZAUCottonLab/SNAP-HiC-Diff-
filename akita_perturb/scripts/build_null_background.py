#!/usr/bin/env python3
"""Build the KNN background from SAME-LOCUS null edits.

Why not the two obvious alternatives
------------------------------------
* Cross-locus background (ctrl00 vs ctrl01): between-locus structural variation
  is ~100x larger than a single-motif edit (MSE 2.75 vs 0.025), so every real
  perturbation scores as non-significant.
* Same-locus replicate background: Akita is deterministic, so two passes over
  the same sequence are bit-identical and the null variance is exactly zero,
  making every non-zero change "significant".

The usable null is a SAME-LOCUS edit with little expected structural effect:
a random 100 bp insertion or deletion. It shares the locus, the sequence
context and the window grid with the test case, but is not expected to create
or destroy a boundary. This is the Paper's near-null control. A p-value from
this background answers: "is this window's change larger than what an
arbitrary small edit does at the same place?"
"""
import argparse
import glob
import os
import subprocess
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-loci", type=int, default=12)
    ap.add_argument("--length", type=int, default=1_000_000)
    ap.add_argument("--spacing", type=int, default=6_000_000)
    ap.add_argument("--chrom", default="chr1")
    ap.add_argument("--perturb", default="random_insert",
                    choices=["random_insert", "random_delete"])
    ap.add_argument("--out-dir", default=os.path.join(ROOT, "akita_perturb", "results", "null_bg"))
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    # Load the network, the FASTA handle and the motif ONCE. A subprocess per
    # locus reloaded TensorFlow every time and was reaped with SIGKILL by the
    # login node after a handful of loci.
    import pysam
    from predict import Akita
    from perturb import read_motif
    from simulate import simulate_region

    fasta = os.path.join(ROOT, "akita_perturb", "ref", "hg38.fa")
    weights = os.path.join(ROOT, "akita_perturb", "weights", "model_best_v1.h5")
    motif_path = os.path.join(ROOT, "akita_perturb", "ref", "ctcf_jaspar.meme")

    fa = pysam.FastaFile(fasta)
    model = Akita(weights, target="HFF")
    motif = read_motif(motif_path)

    rows = []
    n_done = 0
    for k in range(args.n_loci):
        start = 2_000_000 + k * args.spacing
        prefix = os.path.join(args.out_dir, f"nul{k:02d}")
        print(f"[sim] nul{k:02d} <- {args.chrom}:{start}", flush=True)
        try:
            simulate_region(
                chrom=args.chrom, start=start, length=args.length,
                perturb=args.perturb, out=prefix, fasta=fasta,
                motif_path=motif_path, weights=weights, target="HFF",
                seed=1000 + k, pseudo_coord=True, perturb_bp=None,
                model=model, fa=fa, motif=motif,
            )
        except Exception as exc:  # noqa: BLE001 - report and continue
            print(f"[warn] locus {k} failed: {exc}", file=sys.stderr)
            continue
        n_done += 1
        for arm in ("ctrl", "pert"):
            rows.append({
                "sample_id": f"nul{k:02d}_{arm}",
                "cool_uri": os.path.abspath(f"{prefix}.{arm}.cool"),
                "assembly": "hg38",
                "value_type": "log2_oe",
            })

    if n_done == 0:
        raise SystemExit("no loci completed")
    args.n_loci = n_done

    manifest = os.path.join(args.out_dir, "manifest_null.tsv")
    pd.DataFrame(rows).to_csv(manifest, sep="\t", index=False)
    print(f"[ok] manifest -> {manifest} ({len(rows)} samples)")

    pairs = os.path.join(args.out_dir, "pairs_null.yaml")
    lines = ["comparisons:"]
    for k in range(args.n_loci):
        lines += [f'  - name: "nul{k:02d}_ctrl_vs_pert"',
                  f'    sample_a: "nul{k:02d}_ctrl"',
                  f'    sample_b: "nul{k:02d}_pert"']
    open(pairs, "w").write("\n".join(lines) + "\n")
    print(f"[ok] pairs -> {pairs} ({args.n_loci} comparisons)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
