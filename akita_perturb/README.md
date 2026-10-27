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
  groundtruth.py          affected-region ground truth from a ctrl/pert pair
  build_bench_background.py KNN background from the benchmark's random_insert pool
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

Produces `sim1.ctrl.cool`, `sim1.pert.cool` and `sim1.json`. These are the raw
model output and carry `value_type=log2_oe`.

**The benchmark does not feed those to the pipeline.** `batch_simulate.py`
reconstructs integer counts from each log2 map (`reconstruct_counts`, Sinkhorn
pre-balanced so ICE is a near-no-op) and writes `.cool` files whose
`value_type` is `counts`, which is what a real Hi-C matrix is. That is why the
pipeline needs no Akita branch at all: it sees ordinary counts and does its own
ICE and O/E. The `log2_oe` code path still exists for `simulate.py`'s direct
output but is unreachable for any benchmark sample.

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
   `groundtruth.py` thresholds the row-mean |delta| instead -- computed from
   the reconstructed COUNTS, in the per-diagonal O/E domain the pipeline scores
   windows in. Raw counts cannot be used: near-diagonal pixels carry ~297,000
   counts against ~5,500 at d = 100, so a raw-count row mean measures distance
   rather than effect and, on the bench20 CTCF pair, missed the edit at bin 128
   entirely. See `test_groundtruth.py`.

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

   The benchmark's pool comes from `random_insert`, which is by construction
   UNSCORED (the scored classes are `ctcf_insert`, `ctcf_delete`,
   `random_delete`; `identity` is the false-positive control). A class used as
   both background and test has its own metric vector among its k nearest
   neighbours, which inflates its p-values systematically.
   `build_bench_background.py` asserts the separation and refuses a pool with
   any other class, and `groundtruth.py` refuses to write scored truth for
   `random_insert`.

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
| `config/bench.yaml` | **benchmark**: generated by `make_bench_configs.py`; resolution 4096, outdir `akita_perturb/runs` |
| `config/akita-perturb.yaml` | early pilot: 1 Mb region on chr1, resolution 4096 |
| `config/akita-background.yaml` | build a cross-locus background pool |
| `config/akita-nullbg.yaml` | build the same-locus null-edit pool |

`config/bench.yaml`, `akita_perturb/manifest_bench.tsv` and
`config/bench_pairs.yaml` are generated, never edited: they are rebuilt from a
`batch_simulate` index by `make_bench_configs.py --index ...`, which the bench
runner does for you.

## Reproducing the benchmark

```bash
# 1. simulations -- one index row per (locus, class, arm)
akita_perturb/.venv/bin/python akita_perturb/scripts/batch_simulate.py \
  --n-loci 20 \
  --classes identity,ctcf_insert,ctcf_delete,random_delete,random_insert \
  --out-dir akita_perturb/results/bench20 \
  --index-out akita_perturb/results/bench20/index.tsv

# 2. regenerate the three artifacts and drive the pipeline
akita_perturb/.venv/bin/python akita_perturb/scripts/run_bench.py \
  --index akita_perturb/results/bench20/index.tsv --scales w25 --jobs 2

# 3. the same run against artifacts that already exist
akita_perturb/.venv/bin/python akita_perturb/scripts/run_bench.py \
  --scales w25 --jobs 2 --no-simulate --expect 84 \
  --throughput akita_perturb/results/bench_throughput.tsv

# 4. ground truth: one TSV per scored (locus, class); identity and the
#    unscored random_insert pool are skipped
akita_perturb/.venv/bin/python akita_perturb/scripts/groundtruth.py \
  --index akita_perturb/results/bench20/index.tsv \
  --out akita_perturb/results/truth

# 5. zero-effect KNN background from the random_insert pool, per scale
akita_perturb/.venv/bin/python akita_perturb/scripts/build_bench_background.py \
  --index akita_perturb/results/bench20/index.tsv --scales w25
```

Step 5 asserts `rows >= knn_k` (read from `config/bench.yaml`, 2000) and prints
both. The floor is 2000, not the base config's 10000, because this benchmark's
pool is ONE null class over 300 loci, so the rows available per scale are
300 x (windows inside a 1 Mb locus): w25 15600, w50 7800, w75 5400, w100 3900,
w125 3300. At 10000 four of the five scales could never validate, and
`build_is_change_candidates` needs `knn_enriched` at every scale, so
`candidate_union.bed` would have been unreachable. The cost of 2000 is the
empirical p-value floor, `1/(k+1)` ~ 5e-4 instead of ~1e-4.
A 20-locus pilot yields 980 rows at w25 -- one window set per null comparison at
49 windows -- which is BELOW even that floor, so the pilot needs `--allow-short`,
which turns the assertion into a loud warning and must never be used for a
scoring run.

`run_bench(config, targets, jobs=2) -> int` is the whole interface. It clears
`.snakemake/locks`, always passes `--config chroms="['chr1']"`, dry-runs first
and refuses to start if any `HC04_` chromosome appears in the plan, then runs
the targets with `--rerun-incomplete` (never `--force`) and returns snakemake's
exit code. Targets stop at `*_window_pair_metrics.tsv`: steps 4-5 above build
the KNN background pool from exactly that level, and Meltron/is_change add cost
with no bearing on window-level throughput.

Throughput lands in `results/bench_throughput.tsv` (`rule, n_jobs, wall_s,
s_per_job`), harvested from the `benchmark/` files every rule already writes.

## Operational notes

* `hictk --threads` has a minimum of 2. Running `snakemake -j 1` clamps it to
  1 and every extract job fails with `Value not in range [2 - 128]`. The runner
  floors `--jobs` at 2.
* Kill a run and the directory lock survives; remove `.snakemake/locks`. The
  runner deletes it before every invocation, dry runs included.
* Loading the network once per process matters: a subprocess per locus was
  reaped with SIGKILL after ~5 loci. On the shared login node the limit is the
  node's overcommitted memory, not this process: `batch_simulate` gets SIGKILLed
  (exit 137) partway through a long batch even when detached. Run it in chunks
  of <= 5 loci and keep each chunk's returned index (`to_csv`) so a kill costs
  one chunk, not the whole set.
* Every `convert.resolutions` entry must be an integer multiple of `resolution`:
  `cooler zoomify` coarsens the base map and raises `Resolution 20000 cannot be
  derived from the base resolutions: {4096}`. The benchmark uses
  4096/8192/20480/102400.
* `convert_cool_to_mcool.py` does not delete an existing `.mcool`, and
  `cooler zoomify` refuses to overwrite one. After an interrupted run, delete
  the orphaned `runs/mcool/<sample>.mcool` before retrying, or every retry of
  that sample fails.
* Conda environments were **not** used here (`Conda environments: ignored`); the
  rules run under the ambient `python` on `PATH`, which must be the `snaphic`
  environment (cooler + cooltools + hictk). The base miniconda env cannot
  import cooltools (built against numpy 1.x; base is numpy 2.x).

## The four tables

`evaluate.py --run akita_perturb/runs --truth akita_perturb/results/truth \
--out akita_perturb/results/scores` writes four CSVs. They answer four different
questions and are not interchangeable.

**`table1_class_scale.csv` -- can the pipeline find the rearrangement?**
One row per (perturbation, scale, detector). `recall` is over TRUTH REGIONS and
`precision` over CANDIDATES; the column names say so (`n_regions_found`,
`n_candidates_hit`) because the two have different denominators: a region
covered by six windows is found once, while six windows that land on it are six
candidates. Summing `n_candidates_hit + n_regions_missed` is meaningless, and
the old `tp`/`fn` names invited exactly that.
Each cell reports its OWN `n_loci` next to `n_loci_expected`, because the
classes do not have equal denominators: at 300 loci `ctcf_delete` has 26 while
the others have 300. `status` is `complete` or `partial`, and a `partial` cell's
recall is over the loci that ran, not over the intended number.
`detector_kind` separates a **ranking** rule (`topk_MSE_k*`, which orders
windows by a metric and takes the top k) from an **operating point**
(`tw@0.05`, a fixed significance threshold). A `tw@0.05` recall of 1.0 is not
skill: the rule fires on every window, so it cannot miss. Read the top-k rows
for discrimination and the `tw` row for what a fixed p-value cut would flag.

**`table2_effect_auroc.csv` -- does the metric rank effect size correctly?**
AUROC of each metric against `row_effect_max`, binned by effect magnitude, with
`direction` saying whether higher or lower is better. `n_unbinned` counts any
window that fell outside every bin; it is 0 on the current data and exists so a
future change cannot silently drop positives.

**`table3_calibration.csv` -- are the empirical p-values honest?**
Observed hit rate against the KNN empirical p-value. Currently one row marked
`status=awaiting_knn_stage`: the KNN stage has to run before this table can say
anything, and it is left empty rather than filled with a placeholder.

**`table4_null_fpr.csv` -- how often does it fire when nothing changed?**
The `identity` class, whose two arms are the same sequence (Akita is
deterministic, so the matrices are bit-identical). FPR must be 0 for a
significance rule and this is what checks it; for a top-k rule the floor is
`k/n_windows` by construction, which is the informative part of that row.

## Known limits

* **One cell line.** Akita has five output tracks; the benchmark runs the
  `HFF` track only. Nothing here says how another cell type would behave.
* **One chromosome.** All 300 loci are on chr1, spaced 822,434 bp apart so the
  1 Mb windows overlap by 226,142 bp and leave no gap. Other chromosomes are
  untested, and overlapping windows mean neighbouring loci are not independent.
* **`E(d) = 1/d` is an approximation.** The count bridge reconstructs
  `count = C * (1/d) * 2^log2(O/E)` with `C = 1e6`. Measured fidelity of the
  reconstructed O/E against the model's own is ~0.91 absolute and ~0.96 on the
  control-vs-perturbed DELTA that the benchmark actually scores, so the
  approximation is not what limits sensitivity -- but it is an approximation.
* **`ctcf_delete` has 26 loci, not 300.** Only 26 of the 300 windows contain a
  CTCF site that clears the PWM threshold within the +/-100 kb search radius.
  Its confidence intervals are correspondingly wider and its cell must never be
  pooled with the classes that have 300.
* **`random_insert` is not a scored class.** It exists only to build the
  same-locus null background. It must not appear in tables 1-3, and the code
  asserts that rather than trusting the convention.
* **The p-value floor is ~5e-4.** With `knn_k = 2000`, the smallest resolvable
  empirical p-value is `1/(k+1)`. A calibrated p-value below that cannot be
  reported from this design.
