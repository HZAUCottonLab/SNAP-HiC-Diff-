# Akita perturbation benchmark

In-silico test of SNAP-HiC-Diff against known TAD rearrangements. Akita
(Fudenberg et al., *Nat Methods* 2020) predicts a 448x448 log2(O/E) map from
1 Mb of DNA. We edit the DNA in defined ways, predict control and perturbed
maps, and ask whether the pipeline recovers the edit.

## What is verified and how

```
akita_perturb/scripts/
  akita_compat.py         Keras 2.15 shims for the 2019 checkpoint
  predict.py              1 Mb sequence -> 448x448 log2(O/E)
  reconstruct.py          upper-triangle vector -> symmetric matrix
  perturb.py              edit generators (CTCF insert/delete, random, shuffle)
  tile.py                 window layout and crossfade stitching
  write_cool.py           dense float log2(O/E) -> .cool
  simulate.py             end-to-end: region + perturbation -> ctrl/pert .cool
  groundtruth.py          affected-region ground truth from the map delta
  build_background.py     KNN background from control windows
  build_null_background.py KNN background from same-locus null edits
  make_manifest.py        pipeline manifest for a directory of simulations
```

Run one simulation:

```bash
akita_perturb/.venv/bin/python akita_perturb/scripts/simulate.py \
  --chrom chr1 --start 100000000 --length 1000000 \
  --perturb ctcf_insert --out results/sim1
```

Produces `sim1.ctrl.cool`, `sim1.pert.cool` and `sim1.json`. Both arms carry
`value_type=log2_oe`, which makes the pipeline skip ICE balancing and O/E
re-derivation and substitute a unit weight column, so `matrix(balance=True)`
becomes the identity.

## Model facts established on this machine

| Item | Value |
|---|---|
| Weights | `gs://basenji_hic/1m/models/9-14/model_best.h5`, 6.7 MB |
| Input | 1,048,576 bp one-hot |
| Output | `(99681, 5)` = `triu(448, 2)` x 5 cell types |
| Cell types | HFF, H1hESC, GM12878, IMR90, HCT116 |
| Forward pass | 0.6-0.9 s on CPU (aarch64, TF 2.15) |
| NPU | NOT used. Akita is TensorFlow/Keras; the Ascend toolchain here is PyTorch-only. CPU is fast enough. |

## Three design decisions that were measured, not assumed

1. **Coarsen 2048 -> 4096 by MEAN, not sum.** Output is log2(O/E); summing
   four log ratios multiplies the field by four.

2. **Ground truth is the affected region, not the edit coordinate.** Measured
   on chr1:100,000,000, only 4.9% of a CTCF insertion's effect falls within
   +/-20 kb of the edit; 57% needs +/-240 kb, and the peak sits ~45 kb upstream.
   `groundtruth.py` thresholds the row-mean |delta| instead.

3. **The KNN background is same-locus null edits, not cross-locus controls.**
   Measured:

   | background | MSE median | MSE p95 |
   |---|---:|---:|
   | cross-locus (ctrl00 vs ctrl01) | 2.75 | 7.15 |
   | same-locus random 100 bp insert | 0.022 | 0.362 |
   | CTCF insertion | 0.025 | 0.338 |

   Against the cross-locus pool nothing is significant (0/47 because the
   between-locus spread is ~100x the edit effect). Against the same-locus
   null-edit pool, 3/47 windows are significant on MSE and 0/47 for the
   identity control. Akita is deterministic, so a replicate-null has exactly
   zero variance and cannot be used at all.

## Pipeline integration

`value_type` is an optional manifest column. Absent means `counts`, so every
existing sample behaves exactly as before.

* `rules/extract_chrom.smk` -- `--count-as-float` load, ICE skipped, unit
  weight written.
* `rules/extract_expected.smk` -- both stages become no-ops.
* `rules/compute_oe_matrix.smk` -- routed to `scripts/oe_passthrough.py`, which
  only converts log2 -> ln.
* `rules/compute_gap_qc.smk` -- a gap means an all-NaN row; the coverage-cliff
  heuristic produces false gaps on signed values.
* `rules/knn_empirical_pvalue.smk` -- receives the merged config as JSON;
  re-reading config files in `workflow.configfiles` order lets the base config
  win over a command-line `--configfile`, which is the opposite of intent.

## Configs

| file | purpose |
|---|---|
| `config/akita-perturb.yaml` | pilot run: 1 Mb region on chr1, resolution 4096 |
| `config/akita-background.yaml` | build a cross-locus background pool |
| `config/akita-nullbg.yaml` | build the same-locus null-edit pool |

## Reproducing the pilot

```bash
# 1. simulations
akita_perturb/.venv/bin/python akita_perturb/scripts/simulate.py \
  --chrom chr1 --start 100000000 --length 1000000 --perturb identity \
  --out akita_perturb/results/pilot/identity
akita_perturb/.venv/bin/python akita_perturb/scripts/simulate.py \
  --chrom chr1 --start 100000000 --length 1000000 --perturb ctcf_insert \
  --out akita_perturb/results/pilot/ctcf_insert
akita_perturb/.venv/bin/python akita_perturb/scripts/make_manifest.py \
  --sim-dir akita_perturb/results/pilot --out data/manifest_akita_pilot.tsv

# 2. null-edit background (12 loci)
akita_perturb/.venv/bin/python akita_perturb/scripts/build_null_background.py \
  --n-loci 12 --perturb random_insert

# 3. pipeline, per scale, SERIAL (parallel runs are killed on this login node)
CONDA_OFFLINE=true snakemake TARGETS -j 1 --rerun-incomplete \
  --configfile config/akita-perturb.yaml --config chroms="['chr1']"
```

## Operational notes

* `hictk --threads` has a minimum of 2. Running `snakemake -j 1` clamps it to
  1 and every extract job fails with `Value not in range [2 - 128]`.
* Kill a run and the directory lock survives; remove `.snakemake/locks`.
* Loading the network once per process matters: a subprocess per locus was
  reaped with SIGKILL after ~5 loci.
