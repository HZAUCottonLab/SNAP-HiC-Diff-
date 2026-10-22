#!/usr/bin/env python3
"""Build a simulated KNN background pool for the Akita benchmark.

Why a dedicated null is required
--------------------------------
The production background is built from real Hi-C replicates. That null has
variance because library prep, sequencing and mapping differ between runs.
Akita is deterministic: predicting the same sequence twice yields bit-identical
output, so a "replicate" null is exactly zero and carries no information.

The only meaningful null for a deterministic sequence-to-map model is
**between-locus** variation: how much do two arbitrary, unperturbed loci differ
under the same pipeline? A window whose perturbation effect exceeds that spread
is genuinely changed, not merely noisy.

This script therefore
  1. simulates K unperturbed control loci in pseudo-coordinates so they share a
     window grid,
  2. writes a manifest and a control-vs-control pairs file,
  3. shells out to Snakemake for the per-scale window metrics,
  4. concatenates them into the background TSV layout the KNN step expects.
"""
import argparse
import glob
import os
import subprocess
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def simulate_controls(fa_path, n_loci, length, spacing, out_dir, seed, chrom):
    """Write K unperturbed loci as pseudo-coordinate .cool files."""
    import pysam
    fa = pysam.FastaFile(fa_path)
    sys.path.insert(0, HERE)
    from predict import Akita, SEQ_LEN, coarsen_2x2
    from tile import Stitcher, window_starts, valid_span, BIN_COARSE, FLANK
    from write_cool import write_cool
    import numpy as np

    model = Akita(os.path.join(ROOT, "akita_perturb", "weights", "model_best_v1.h5"),
                  target="HFF")
    os.makedirs(out_dir, exist_ok=True)
    chrom_len = fa.get_reference_length(chrom)
    n_bins = (length + BIN_COARSE - 1) // BIN_COARSE
    starts = window_starts(length)

    made = []
    for k in range(n_loci):
        locus = 2_000_000 + k * spacing
        if locus + SEQ_LEN > chrom_len:
            print(f"[warn] locus {k} past chromosome end; stopping at {k}", file=sys.stderr)
            break
        st = Stitcher(n_bins)
        for s in starts:
            g0, g1 = valid_span(s)
            lo = locus + s
            hi = lo + SEQ_LEN
            seq = fa.fetch(chrom, max(0, lo), hi).upper()
            if len(seq) != SEQ_LEN:
                seq = ("N" * (SEQ_LEN - len(seq)) + seq)[:SEQ_LEN]
            m = model.predict_window(seq)
            st.add(coarsen_2x2(m), g0, g1)
        out = os.path.join(out_dir, f"ctrl{k:02d}.cool")
        write_cool(st.result(), chrom, 0, out)   # pseudo-coords: always start 0
        made.append(out)
        print(f"[ok] ctrl{k:02d} <- {chrom}:{locus}-{locus + length}", flush=True)
    return made


def write_manifest(cools, path):
    rows = [{"sample_id": os.path.basename(c)[:-5], "cool_uri": os.path.abspath(c),
             "assembly": "hg38", "value_type": "log2_oe"} for c in cools]
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    print(f"[ok] manifest -> {path} ({len(rows)} samples)")


def write_pairs(samples, path):
    lines = ["comparisons:"]
    n = 0
    for i in range(len(samples)):
        for j in range(i + 1, len(samples)):
            lines.append(f'  - name: "{samples[i]}_vs_{samples[j]}"')
            lines.append(f'    sample_a: "{samples[i]}"')
            lines.append(f'    sample_b: "{samples[j]}"')
            n += 1
    open(path, "w").write("\n".join(lines) + "\n")
    print(f"[ok] pairs -> {path} ({n} comparisons)")


def harvest(scale_root, scale_labels, out_dir):
    """Concatenate per-scale window metrics into the background TSV layout.

    Files are named after the WINDOW BIN COUNT (background_w25.tsv ...), which
    is how config/akita-perturb.yaml keys the presets.
    """
    os.makedirs(out_dir, exist_ok=True)
    for scale in scale_labels:
        window_bins = int(scale.lstrip("w"))
        pattern = os.path.join(
            scale_root, scale, "window_compare", "*",
            "*_window_pair_metrics.tsv")
        files = sorted(glob.glob(pattern))
        if not files:
            print(f"[warn] no metrics for {scale}")
            continue
        frames = [pd.read_csv(f, sep="\t") for f in files]
        df = pd.concat(frames, ignore_index=True)
        out = os.path.join(out_dir, f"background_w{window_bins}.tsv")
        df.to_csv(out, sep="\t", index=False)
        print(f"[ok] {scale}: {len(df)} rows -> {out}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", default=os.path.join(ROOT, "akita_perturb", "ref", "hg38.fa"))
    ap.add_argument("--n-loci", type=int, default=12)
    ap.add_argument("--length", type=int, default=1_000_000)
    ap.add_argument("--spacing", type=int, default=5_000_000)
    ap.add_argument("--chrom", default="chr1")
    ap.add_argument("--out-dir", default=os.path.join(ROOT, "akita_perturb", "results", "background"))
    ap.add_argument("--simulate-only", action="store_true")
    ap.add_argument("--harvest-only", action="store_true")
    ap.add_argument("--scale-root", default=os.path.join(ROOT, "results", "window_scales", "r4096"))
    ap.add_argument("--scales", nargs="+", default=["w25", "w50", "w75", "w100", "w125"])
    args = ap.parse_args()

    if args.harvest_only:
        harvest(args.scale_root, args.scales, args.out_dir)
        return 0

    cooled = simulate_controls(args.fasta, args.n_loci, args.length,
                               args.spacing, args.out_dir, 0, args.chrom)
    manifest = os.path.join(args.out_dir, "manifest_background.tsv")
    pairs = os.path.join(args.out_dir, "pairs_background.yaml")
    write_manifest(cooled, manifest)
    write_pairs([os.path.basename(c)[:-5] for c in cooled], pairs)
    if args.simulate_only:
        return 0
    print("[info] now run the pipeline's window_compare targets, then re-run "
          "this script with --harvest-only")
    return 0


if __name__ == "__main__":
    sys.exit(main())
