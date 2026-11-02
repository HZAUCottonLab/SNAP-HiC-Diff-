# Akita perturbation benchmark

In-silico test of SNAP-HiC-Diff against defined sequence perturbations. Akita
(Fudenberg et al., *Nat Methods* 2020) predicts a 448x448 log2(O/E) map from
1 Mb of DNA. We edit the DNA in defined ways, predict control and perturbed
maps, and ask whether the pipeline recovers the edit.

## Verified status (2026-11-02)

**The corrected full 300-locus benchmark has passed scientific and supplemental
acceptance.** The final results are in `results/support_v2`; earlier
non-versioned results lost prediction support and are historical.

- All 2452 corrected inputs passed support/geometry/hictk checks; the named
  pilot raw Pearson is 0.914186 against the original 0.85 gate.
- Main job 40751850 and full audit 40751856 succeeded on 2026-10-30: all 300 loci,
  1226 comparisons and 6130 metric files are covered by the source/numerical audit.
- Final job 40751874 succeeded 2026-10-31 21:48:17 (+08): 4630 KNN, 4630 Meltron,
  926 candidate unions, six CSVs and two types of PNG/PDF are generated.
- Current final 21 input/output hashes match. Both final PNGs were actually
  inspected on 2026-11-02; the separate receipt is
  `results/continuation_20261102/visual_review.json`.
- Background/source supplemental job 40787096 passed on Nov 2: all five
  backgrounds equal their 1500 source tables. Full IS job 40787146 also passed:
  1852 samples, ten distances, 18,520 bedGraphs and 4,741,120 rows accepted.

Read the [final results and closure report](../docs/superpowers/plans/2026-11-02-akita-final-results.md)
for exact counts, candidate performance, measured durations, current acceptance
status and limitations. The [continuation ledger](../docs/superpowers/plans/2026-10-29-akita-continuation-progress.md)
preserves earlier diagnostics, repair evidence and intermediate progress.

## Components

```
akita_perturb/scripts/
  akita_compat.py         Keras 2.15 shims for the 2019 checkpoint
  predict.py              1 Mb sequence -> 448x448 log2(O/E)
  reconstruct.py          upper-triangle vector -> symmetric matrix
  perturb.py              edit generators (CTCF insertion/masking, random, shuffle)
  tile.py                 window layout and crossfade stitching
  write_cool.py           dense float log2(O/E) -> .cool
  recover_predictions.py audited legacy support recovery into a new versioned root
  prepare_batch_comparisons.py immutable compare-only configs for 20-locus batches
  simulate.py             end-to-end: region + perturbation -> ctrl/pert .cool
  groundtruth.py          affected-region ground truth from a ctrl/pert pair
  build_bench_background.py KNN background from the benchmark's random_insert pool
  build_background.py     KNN background from control windows
  build_null_background.py KNN background from same-locus null edits
  make_manifest.py        pipeline manifest for a directory of simulations
  downstream_is.py        production CWorld insulation chain from existing maps
  evaluate.py             window and optional final candidate-union scoring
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
ICE and O/E. The historical `log2_oe` passthrough still exists, but has not
been validated for the new explicit-zero/NaN raw format. The currently
validated benchmark contract reconstructs integer counts before pipeline
input; raw `simulate.py` outputs must use that conversion.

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

The continuation code is contained in `akita_perturb/`; it does not change a
main workflow rule or script. `Snakefile.downstream` consumes existing
balanced maps and window metrics, reuses the production KNN and Meltron rules,
and runs the production CWorld chain at ten configured distances through
`scripts/downstream_is.py`.
It has no upstream producer or checkpoint, so missing upstream inputs fail
instead of triggering expensive recomputation. The full run includes all
926 scored/control comparisons (626 perturbations plus 300 identities), all
five scales and final candidate unions. `random_insert` is excluded from
scored comparisons and always supplies the complete 300-locus background,
even when `downstream_loci` selects a one-locus pilot.

The earlier integration contains a **historical direct log2(O/E) passthrough**.
The following describes that implementation, not a validated input route for
new support-preserving raw files. Its main hictk dump/load path has not been
verified with explicit zeros and NaNs; current benchmark inputs must use
integer-count reconstruction.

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

## Reproducing and continuing the benchmark

Run simulation, workflow, scoring and test workloads on **Donau compute
nodes**. Submit the job scripts from the repository root; inspect their
working directory and resource directives before reusing them on another
checkout. The historical upstream launchers are `jobs/simulate300.sh` and
`jobs/pipeline300_batched.sh`. The corrected continuation needs regenerated
counts, truth and downstream outputs from audited support-preserving inputs.

### Prediction support and explicit legacy recovery

New log2 maps store every upper-triangle pixel, including finite exact zero
(O/E=1) and explicit NaN (no prediction). The `prediction_support` attribute
identifies this representation. Count files keep their integer, positive-only
sparse representation for hictk. Conversion, raw/detrended/delta fidelity and
the direct-log2 truth reader require support-preserving raw files; they refuse
unaudited legacy maps.

For the historical cohort, the documented 1048576 bp / 4096 bp tiling predicts
two squares, `[0:224,0:224]` and `[32:256,32:256]`. Recovery audits source
sidecars, IDs, arms, edits, origin, target, local grids and stored pixels.
Missing pixels inside those squares at distance >=2 bins are ambiguous: the
legacy writer discarded both genuine zero and unexpected NaN. Recovery refuses
them and records the sample IDs requiring fresh inference. Missing pixels in
the ignored near-diagonal band cannot be recovered, but do not enter counts
or fidelity. It never declares all sparse absence to be unsupported.

Run on compute, using a **new nonexistent directory outside the original
source tree**. An audit creates only a receipt; use a different new destination
for actual recovery. Optional `--loci L00000` selects every indexed class and
both arms at that locus for a small diagnostic.

```bash
python akita_perturb/scripts/recover_predictions.py \
  --index akita_perturb/results/bench300/index.tsv \
  --source-log2 akita_perturb/results/bench300/log2 \
  --out-dir akita_perturb/results/support_v2_audit --audit-only
python akita_perturb/scripts/recover_predictions.py \
  --index akita_perturb/results/bench300/index.tsv \
  --source-log2 akita_perturb/results/bench300/log2 \
  --out-dir akita_perturb/results/support_v2
python akita_perturb/scripts/make_bench_configs.py \
  --index akita_perturb/results/support_v2/index.tsv \
  --out-dir akita_perturb/results/support_v2
```

`recovery_receipt.json` records source/support/output hashes, source sidecar
identity, ambiguity counts, limits and generated paths. A `recovered` status is
published only after the new index and hashes are complete; an interrupted
generation remains `generating` and must not be accepted. Old files are never
overwritten. All original class/arm/sample IDs and n_frac values remain in the
new index. Counts use the existing 30-iteration Sinkhorn bridge.

The isolated downstream workflow selects a generated config explicitly:
`--config downstream_config=akita_perturb/results/support_v2/config/bench.yaml
downstream_index=akita_perturb/results/support_v2/index.tsv`. Scientific/path
overrides still must equal that selected file. Regenerate upstream window
metrics and versioned truth/background/scoring outputs before final acceptance;
the selector alone does not regenerate them.

### Corrected support_v2 continuation

`jobs/support_v2_upstream.sh` uses the full immutable versioned config and a
private `tmp/akita_support_v2_work` directory. Its generated manifest and
Snakemake state are separate from the historical run. `AKITA_BATCH_START`
and `AKITA_BATCH_END` select 20-locus batches, with END exclusive: 0..1 is the
pilot and 1..15 the remaining 280 loci. `AKITA_PREFLIGHT=1` checks the first
extraction DAG. Shared conversion prepares all 2452 samples even for the pilot;
do not multiply the pilot's aggregate runtime by 15 to estimate the full run.

After the upstream job is terminal and full 300-locus metrics/source acceptance has
passed, submit the versioned final job:

```bash
dsub -s akita_perturb/jobs/support_v2_finish.sh
```

It selects the new downstream config/index, builds the full 300-locus random-insert
background, checks 4630 KNN files, 4630 Meltron files and 926 candidate unions,
and runs the existing evaluator and plotting script. It writes six tables to
`results/support_v2/scores/` and both PNG/PDF curves to its `figures/` directory.
`jobs/support_v2_audit.py` requires the full metrics receipt, count/fidelity/
truth gates and exact cohort/window coverage. It rejects historical roots;
the pilot receipt cannot substitute for full 300-locus acceptance. Undefined AUROC
cells are reported with their label counts, and actual identity false-positive
rates are measured without requiring favorable results. Final figure inspection
is a separate acceptance step.

The dated continuation ledger contains the exact job chain and audit commands.
The final launcher passed compute precondition/path checks in40751848 and
independent review; actual full execution40751874 succeeded2026-10-31.

### Historical non-versioned commands and measurements

The commands and timings below describe the earlier output roots. Use the
versioned continuation above for the corrected run.

The upstream runner `scripts/run_bench.py` stops at window metrics. It floors
jobs at two, supplies `chroms=['chr1']`, dry-runs before execution, rejects
cotton chromosomes in the plan, and uses `--rerun-incomplete`. It preserves
Snakemake locks, allowing conflicting runs to refuse startup. Recover a stale
lock only through an explicit operator action after verifying that every
owning job/process has terminated. Its throughput report
(`results/bench_throughput.tsv`) describes the upstream metric rules, not the
completed downstream pipeline.

The original 20-locus throughput table is preserved in Git at
`8aa34de:akita_perturb/results/bench_throughput.tsv`; a copy is under
`results/continuation_20261029/bench20_throughput_from_8aa34de.tsv`. It covers
84 comparisons and 168 sample jobs. Its `wall_s` column sums job durations
within a rule; it is not the elapsed duration of the whole run. The later
working throughput table contains the full-run aggregate. Simulation resume
job 40705952 succeeded in 7441 seconds; full upstream job 40709273 took
63209 seconds. The simulation figure excludes earlier interrupted attempts.

The generated manifest, pairs and configuration must cover the **full index**
before downstream continuation. These commands run inside a compute job:

```bash
akita_perturb/.venv/bin/python akita_perturb/scripts/make_bench_configs.py \
  --index akita_perturb/results/bench300/index.tsv --out-dir akita_perturb

akita_perturb/.venv/bin/python akita_perturb/scripts/groundtruth.py \
  --index akita_perturb/results/bench300/index.tsv \
  --out akita_perturb/results/truth

akita_perturb/.venv/bin/python akita_perturb/scripts/build_bench_background.py \
  --index akita_perturb/results/bench300/index.tsv \
  --pairs akita_perturb/config/bench_pairs.yaml \
  --config akita_perturb/config/bench.yaml \
  --scales w25 w50 w75 w100 w125
```

The full background has the following **validated row counts**; these replace
earlier theoretical window counts:

| Scale | Rows | `knn_k` |
|---|---:|---:|
| w25 | 14700 | 2000 |
| w50 | 7200 | 2000 |
| w75 | 4500 | 2000 |
| w100 | 3300 | 2000 |
| w125 | 2400 | 2000 |

All five pass the production background validator. `--allow-short` is only a
diagnostic escape hatch for an undersized historical pilot and must not be
used for scoring. A downstream pilot uses this full pool, so it needs no such
exception. With `k=2000`, the empirical p-value floor is `1/(k+1)` ≈ 5e-4.

Submit the existing L00000 pilot with:

```bash
chmod +x akita_perturb/jobs/finish_pilot.sh
dsub -s akita_perturb/jobs/finish_pilot.sh
```

The launcher activates `snaphic` through Conda and uses `--use-conda` with a
shared offline prefix selected by `AKITA_CONDA_CACHE`. The three required
rule environments are `env/SNAP-HiC-Diff.yaml`, `env/meltron.yaml` and
`env/cworld.yaml`; their prepared prefixes are recorded in
`$AKITA_CONDA_CACHE/offline.ready.tsv`. The default cache is the main
checkout's `.snakemake/conda` directory. The launcher checks Meltron's R
packages and CWorld's Perl module before running the pilot.

After verifying pilot completion, the full launcher requests 64 CPUs and
128 GB, runs all comparisons and scales, audits 4630 KNN files, 4630 Meltron
files and 926 candidate unions, then writes the six score tables:

```bash
chmod +x akita_perturb/jobs/finish_all.sh
dsub -s akita_perturb/jobs/finish_all.sh
```

This is a historical launcher. The completed corrected run used
`jobs/support_v2_finish.sh`; use its versioned configuration for reproduction.
For targeted diagnosis inside a compute job using the same environment and
cache setup, the driver can be dry-run directly:

```bash
snakemake downstream_all --snakefile akita_perturb/Snakefile.downstream \
  --cores 8 --rerun-incomplete --dry-run \
  --use-conda --conda-prefix "$AKITA_CONDA_CACHE" --conda-frontend conda \
  --config downstream_loci="['L00000']"
```

Omit `downstream_loci` to select all comparisons. Put target names
**before `--config`** so Snakemake does not parse them as configuration
arguments. Other available targets are `downstream_knn`, `downstream_is` and
`downstream_meltron`. Only `downstream_config`, `downstream_loci`, `downstream_index` and
`chroms=['chr1']` can be supplied as overrides; scientific and path settings
must match the generated `config/bench.yaml`, which production scripts read
directly.

## Operational notes

* Activate the launcher environment with `conda activate`; do not manually
  prepend the snaphic `bin` directory to `PATH`. That prepend previously kept
  the launcher R executable ahead of the per-rule Meltron environment and
  caused package loading to fail. The corrected activation passed the R and
  Perl preflights in pilot job 40738736.
* Keep the offline environment cache and use `--use-conda` for downstream
  rules. The earlier upstream run used ambient snaphic Python; that is not a
  sufficient environment for the downstream R and Perl chain.
* Do not delete `.snakemake/locks` while a workflow may be active. After an
  interrupted run, confirm its process/job has ended before using Snakemake's
  `--unlock` with the same Snakefile and configuration.
* `hictk --threads` has a minimum of two. A single-core upstream run clamps it
  to one and fails; allocate at least two cores for that stage.
* Reuse a loaded Akita model across loci. Historical long login-node runs
  were killed; use the compute-node simulation launcher and its resume index.
* Every `convert.resolutions` entry must be an integer multiple of 4096. The
  benchmark uses 4096/8192/20480/102400.
* `convert_cool_to_mcool.py` does not overwrite an existing `.mcool`. If an
  interrupted upstream run leaves an orphan, verify it is incomplete and no
  job owns it before removing that specific artifact and retrying.

## Evaluation tables

The accepted tables are already complete in `results/support_v2/scores/`.
To reproduce scoring from the corrected outputs, run this inside a compute job:

```bash
akita_perturb/.venv/bin/python akita_perturb/scripts/evaluate.py \
  --index akita_perturb/results/support_v2/index.tsv \
  --run akita_perturb/results/support_v2/runs \
  --truth akita_perturb/results/support_v2/truth \
  --knn-dir akita_perturb/results/support_v2/runs/window_scales/r4096 \
  --scales w25 w50 w75 w100 w125 --detector all \
  --candidate-dir akita_perturb/results/support_v2/runs/multiscale/r4096 \
  --out akita_perturb/results/support_v2/scores
```

Always pass the full index explicitly: the evaluator's historical default
points to bench20. The four window CSVs answer different questions. Supplying
`--candidate-dir` additionally writes two final-union CSVs and strictly
requires one `candidate_union.tsv` for each of the **926** scored/control
comparisons from this index. Missing files are errors; header-only files mean
zero calls. Omitting that option produces only the four window tables and
does not establish final-union completeness.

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
(`tw@0.05`, a fixed significance threshold). Earlier pilot measurements found
that `tw@0.05` fired on every perturbed window; perfect recall in that setting alone does not show discrimination.
Read the top-k rows for ranking and the `tw` row for the measured behavior of
the fixed p-value threshold. Current full-cohort window and final-union
results are both available in `results/support_v2/scores/`.

**`table2_effect_auroc.csv` -- does the metric rank effect size correctly?**
AUROC of each metric against `row_effect_max`, binned by effect magnitude, with
`direction` saying whether higher or lower is better. `n_unbinned` counts any
window that fell outside every bin, so omitted positives are visible. Inspect
this column in the full-data output rather than assuming it is zero.

**`table3_calibration.csv` -- are small KNN p-values enriched for effect?**
Despite the historical filename, this table measures affected-window overlap
within empirical p-value bins for all five actual KNN metrics: MSE, d_SSIM,
d_Spearman, tw_score and d_NCC. Windows are joined to truth by coordinates;
p=1 is included in the final bin. A p-value is not a posterior probability of
a false call, and observed hit rates do not prove false-discovery calibration.
Without KNN output, the table contains an `awaiting_knn_stage` marker with
measurement fields empty. No full-data enrichment result is claimed yet.

**`table4_null_fpr.csv` -- how often does it fire when nothing changed?**
The `identity` class, whose two arms are the same sequence (Akita is
deterministic, so the matrices are bit-identical). Zero false positives is an
expected diagnostic for a significance rule, not a measured guarantee for
every detector. Report the actual `n_flagged / n_windows`; zero identity MSE
does not by itself establish zero FPR. A top-k rule selects up to k windows per
comparison by construction, so its nonzero null rate must be read accordingly.
This table's FPR unit is **window**.

**`candidate_union_scores.csv` -- can the final union recover truth regions?**
The same region-recall and candidate-precision definitions as table 1, applied
to final multiscale unions, with class-specific expected locus denominators.

**`candidate_union_null_fpr.csv` -- how many identity loci receive a union?**
Reports the fraction of identity loci with at least one candidate, along with
candidate counts. Its FPR unit is **locus**, so it is distinct from table 4's
window FPR. These two tables are outputs of `--candidate-dir`; the full corrected run
generated both under `results/support_v2/scores/`.

## Corrected measured results

The [final candidate scores](results/support_v2/scores/candidate_union_scores.csv)
show the following results. Precision counts candidate regions overlapping
truth; recall counts truth regions recovered, so their numerators differ.

| Class | Loci | Candidates | Truth regions found / total | Precision | Recall | F1 |
|---|---:|---:|---:|---:|---:|---:|
| CTCF motif masking |26|11|14/38|1.000|0.368|0.538|
| CTCF insertion |300|181|282/638|0.989|0.442|0.611|
| Random deletion |300|22|45/896|0.955|0.050|0.095|

The final candidate set is precise but misses many truth regions, especially
random deletions. Identity controls have0 candidate loci out of300. Identical
inputs to deterministic Akita are a diagnostic; zero identity FPR does not
establish independent experimental specificity. Top-k ranking and TW window
results are separate from the final operating point; exact values and
interpretation are in the [results report](../docs/superpowers/plans/2026-11-02-akita-final-results.md).

## Curves and final acceptance

The actual figures are
[effect-stratified MSE AUROC](results/support_v2/scores/figures/effect_auroc_MSE.png)
and [KNN MSE enrichment](results/support_v2/scores/figures/knn_MSE_enrichment.png),
with corresponding PDFs and a hash-bound `plot_manifest.json` in that directory.
Both PNGs passed actual visual inspection. The automated final receipt's
historical pending-visual marker is supplemented by
`results/continuation_20261102/visual_review.json`, not edited retrospectively.

Effect/P-value bins are categorical, missing measurements remain gaps, and
truth is padded50kb per side. Overlapping loci/windows are not independent;
no confidence intervals are estimated. Low empirical P-values enrich for
affected windows, but the figure does not prove posterior FDR calibration.
Larger windows have higher baseline overlap and do not by themselves improve
localization. The final results report records the passed supplemental checks and their limits.

The continuation from8aa34de leaves production `Snakefile`, `rules/` and
`scripts/` unchanged. Earlier generic parsing in62b9bf9 and legacy passthrough
support in6b4bde0 remain disclosed in the source-containment audit. Results
apply to the recorded feature snapshot, not automatically to later master.

## Known limits

* **One cell line.** Akita has five output tracks; the benchmark runs the
  `HFF` track only. Nothing here says how another cell type would behave.
* **Historical model provenance is limited.** All1226 simulation sidecars
  match the accepted recovery receipt and record HFF/4096bp geometry. The
  batch CLI uses the fixed `weights/model_best_v1.h5` default and HFF track0;
  source inspection confirms2×2 averaging. The current model SHA256 is
  `673966e1f27c3fcd4cb27746dc07c05e135f07938e3672d6ab2dc4a29ac78b75`.
  Original inference did not record a weight digest, so this current hash
  cannot prove the historical checkpoint's byte identity. Evidence:
  `results/continuation_20261029/model_configuration_provenance_20261030.json`.
* **One chromosome.** All 300 loci are on chr1, spaced 822,434 bp apart so the
  1 Mb windows overlap by 226,142 bp and leave no gap. Other chromosomes are
  untested, and overlapping windows mean neighbouring loci are not independent.
* **`E(d) = 1/d` is an approximation.** The count bridge reconstructs
  `count = C * (1/d) * 2^log2(O/E)` with `C = 1e6`. Measured fidelity of the
  reconstructed O/E against the model's own is ~0.91 absolute and ~0.96 on the
  control-vs-perturbed DELTA in the earlier fidelity measurement. Sensitivity
  is therefore conditional on this reconstruction; the measurement does not
  rule out reconstruction bias.
* **`ctcf_delete` has 26 loci, not 300.** Only 26 of the 300 windows contain a
  CTCF PWM sequence match that clears the threshold within the +/-100 kb search radius.
  This class masks the matched bases with equal-length Ns (motif ablation),
  preserving sequence coordinates. Its historical machine key is retained;
  it does not test literal motif excision. PWM matches are not experimentally
  verified occupied sites or boundaries. `random_delete` actually excises
  100 bp, after which the predictor pads to its fixed input length.
  With only26 loci its estimates have limited stability; this benchmark does
  not estimate confidence intervals or pool this class with the300-locus classes.
* **`random_insert` is not a scored class.** It exists only to build the
  same-locus null background. It must not appear in tables 1-3, and the code
  asserts that rather than trusting the convention.
* **The p-value floor is ~5e-4.** With `knn_k = 2000`, the smallest resolvable
  empirical p-value is `1/(k+1)`. This design cannot resolve smaller empirical
  p-values, and its p-value bins alone cannot establish calibration.
* **Sequence N content is retained.** Thirty-three loci contain some Ns,
  with a maximum N fraction of 1.0. No exclusion threshold has been imposed;
  the index defines eligibility. This limits interpretation of both model
  response and apparent no-effect cases.
* **Synthetic truth is conditional.** Affected regions are derived from
  differences in the same reconstructed O/E maps the benchmark evaluates.
  This tests recovery within that construction; it is not experimental
  validation of TAD rearrangements or accuracy on measured Hi-C data.
