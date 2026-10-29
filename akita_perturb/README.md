# Akita perturbation benchmark

In-silico test of SNAP-HiC-Diff against defined sequence perturbations. Akita
(Fudenberg et al., *Nat Methods* 2020) predicts a 448x448 log2(O/E) map from
1 Mb of DNA. We edit the DNA in defined ways, predict control and perturbed
maps, and ask whether the pipeline recovers the edit.

## Verified status (2026-10-30)

**Corrected inputs are accepted; the full benchmark rerun is in progress.** Donau diagnostic
**40748879** confirmed that the legacy log2 writer lost prediction support:
2048 unsupported pixels per arm became zero log2(O/E) and positive counts.
Restoring support changed 62720 supported count pixels in each tested L00000
CTCF-insertion arm, including 47476 within 125 bins. The receipt is
[`prediction_support_diagnostic.json`](results/continuation_20261029/prediction_support_diagnostic.json).
Old raw maps, counts, truth, backgrounds, KNN, scores and plots are retained
as historical artifacts. Their numerical results below do not establish
acceptance of the corrected benchmark. Full/report jobs 40747417/40747418
were terminated after this finding. The corrected version uses
`results/support_v2` throughout:

- **40749020 succeeded:** all 2452 count files passed source/support/hash/grid
  and hictk checks; all 300 identity pairs are equal. Unsupported pixels have
  zero counts. The original named pilot passes raw Pearson 0.914186 against
  the unchanged 0.85 gate, with detrended 0.938937 and paired delta 0.969267.
- **40750154 succeeded:** 626 truth files contain 1572 regions and 21 empty
  files, with unchanged cohort and truth thresholds. Acceptance
  receipts are under `results/support_v2/reports/`.
- **40749036 and 40751786 succeeded:** the corrected 20-locus pilot and its
  independent audit cover 166 samples, 83 comparisons and all 415 metric
  files across five scales. Source hashes, exact window coverage, finite
  metrics and identity controls pass (`reports/pilot20_metrics_audit.json`).
  The pilot took 2 h 49 min 10 s, including the shared 2452-sample conversion
  and full-pair configuration overhead; this total must not be multiplied by
  15 to estimate the full run. Per-rule timing is in
  `reports/pilot20_throughput.tsv` under the corrected output root.
- Remaining batches use validated, immutable comparison configs selected
  from the same full cohort. Only the compare phase's `pairs_file` changes;
  algorithms, scales, thresholds and input files are unchanged. The helper
  passed 16 focused tests and an exact 1226-pair coverage audit; an independent
  review approved its integration after the pilot finished.
- Final acceptance checks now require every eligible Meltron interval in its
  input, map, both directions and merged output, including legitimate NA-score
  rows. Curve manifests bind the exact score CSVs and four PNG/PDF files by
  content hashes. These safeguards passed 58 focused tests in **40753336**
  and independent rereview at commit **00eccd6**; they have not yet accepted
  the unfinished full300 outputs.
- At 06:53:29 (+08), the pilot and upstream job **40751850** together completed
  the first240 loci (4910 nonempty metric targets); only the first20 have independent numerical
  acceptance so far. **40755980 succeeded**,00:44:55–01:02:21, calculating
  insulation for the completed first80 loci (500 samples) in a separate
  workdir. All ten-distance manifests, geometry, merged values/NA positions
  and source hashes passed its scoped output audit. Read-only **40755996**
  confirmed these outputs are reusable from a fresh workdir.
- **40756364 succeeded**,02:01:32–02:16:53 (+08),15m21s, alongside
  the unchanged upstream job. It computed insulation for the disjoint next60
  loci, L00080–L00139 (366 samples), after their extraction writers finished.
  Compute preflight40756319 and independent review passed: stable source
  hashes/geometry, exact selector, private workdir and the733-step IS-only DAG.
  Its output audit accepted366 ten-distance manifests,3660 bedGraphs and
  936960 merged rows; all303780 NA values were preserved and source/code/config
  hashes were unchanged. Together the two IS groups cover140 loci/866 samples
  and2216960 rows. This is IS acceptance, not full upstream metric acceptance.
- **40756662 succeeded**,02:52:03–02:57:33 (+08),5m30s, for the ready
  L00140–L00159 group (61 comparisons/122 samples). Preflight40756595 and
  independent review passed before launch. Its audit accepted122 ten-distance
  manifests,1220 bedGraphs and312320 merged rows, preserving101260 NA values
  and all source/config/code hashes. These three disjoint IS groups cover
  160 loci/988 samples/2529280 rows. This scoped IS acceptance does not
  substitute for full upstream source/metric acceptance.
- **40756871 succeeded**,03:35:54–03:41:07 (+08),5m13s, for the ready
  L00160–L00179 group (61 comparisons/122 samples). Preflight40756826 and
  independent review passed; the exact245-step run produced122 ten-distance
  manifests,1220 bedGraphs and312320 merged rows. All101260 NA values were
  preserved; numeric alignment and source/config/code/selector hashes passed.
  These four disjoint IS groups cover180 loci/1110 samples/2841600 rows.
  At that milestone, main40751850 had finished batch8 comparison at04:06:42
  and begun batch9; all3675 targets across batches0–8 were nonempty.
- **40757138 succeeded**,04:26:47–04:30:56 (+08),4m09s, for the ready
  L00180–L00199 group (63 comparisons/126 samples). Preflight40757115 and
  independent review passed before launch. The253-step run produced126
  ten-distance manifests,1260 distinct bedGraphs and322560 merged rows;
  all104580 NA values, numeric alignment and provenance hashes passed audit.
  Five disjoint IS groups now cover200 loci/1236 samples/3164160 rows.
  Main40751850 subsequently finished batch9 comparison at05:03:00 and began
  batch10 extraction. At that milestone all4090 targets across batches0–9
  were nonempty, covering200 loci. Independent upstream numerical acceptance
  remains pilot20 only. Batch9 took56m18s:
  extraction1m33s, gap QC13m35s, windows20m37s and comparison20m33s.
  Final job40751874 requires full300 audit40751856 and all five accepted IS
  jobs40755980/40756364/40756662/40756871/40757138 to succeed. These scheduler dependencies were
  verified before each new writer was released; queued-script headers are
  historical.
- Main40751850 finished batch10 comparison at05:59:36 and began batch11
  extraction. All4510 targets across batches0–10 are nonempty, covering220
  loci;80 remain. Batch10 took56m36s: extraction1m40s, gap QC13m56s,
  windows20m56s and comparison20m04s (4m56s planning,15m08s execution).
  This extends output presence, while independent upstream numerical/source
  acceptance remains pilot20 pending the full300 audit. IS acceptance remains
  200 loci/1236 samples until the next group's actual run and audit succeed.
- The remaining IS work will use fewer explicit groups: L00200–L00239 after
  both extraction batches finish, then L00240–L00299 after their extraction
  writers finish. Each group still requires actual readiness, source/selector
  checks, compute preflight, review and a verified final-job success dependency.
  This changes scheduling only; scientific scope and thresholds are unchanged.
- **40761095 succeeded**,06:22:26–06:30:32 (+08),8m06s, for L00200–L00239
  (124 comparisons/248 samples). Preflight40761009 and independent review
  passed before launch; the final job's seven success conditions were verified
  before release. All497 steps completed. Its audit accepted248 ten-distance
  manifests,2480 distinct bedGraphs and634880 merged rows, preserving205840
  NA values and exact numeric alignment. Parent rechecked current output,
  source and provenance hashes. Six disjoint IS groups now cover240 loci,
  1484 samples and3799040 rows; only the final60-locus IS group remains.
  Full upstream numerical/source acceptance is still pending.
- Main40751850 finished batch11 comparison at06:53:29 and started batch12
  extraction. All4910 targets across batches0–11 are nonempty, covering240
  loci;60 remain. Batch11 took53m53s: extraction1m40s, gap QC12m42s,
  windows20m56s and comparison18m35s (4m32s planning,14m03s execution).
  Full300 audit40751856 and final40751874 remainedWAITING at06:55:09;
  file presence does not substitute for their pending numerical acceptance.
- A separate read-only background/source audit is prepared under
  `results/continuation_20261029/background_source_acceptance/`. It checks
  all300 null comparisons at each scale, exact20-column source equality,
  production receipt geometry/counts and parsed-byte provenance. Revised
  compute verification40761218 passed28 focused tests; independent review
  approved the exact sealed files and checked real production tail-window
  geometry. The real audit has not been submitted: it requires actual
  full300/final outputs, so these tests do not accept any current background.
- A fixed IS evidence collector is also prepared under
  `results/continuation_20261029/is_full_acceptance/`. Verification40761331
  succeeded (28 tests,47.78s); independent review approved the sealed sources.
  After the final run it must bind all seven group receipts to the exact1852
  eligible samples/926 comparisons, current manifests,18520 distinct bedGraphs,
  merged outputs and balanced sources. Existing numerical audits are carried
  forward only when their accepted bytes remain unchanged. The real collector
  is unsubmitted; final60 and final-stage receipts are still absent. Actual
  workflow reuse must also be checked in the final execution log.
- Full 300-locus source/metric acceptance, background, downstream detectors,
  six score tables and exported curves are still pending. Code completion
  and pilot acceptance do not constitute completion of these outputs.

The following evidence describes the historical run and its implementation
checks before support correction.

The full 300-locus upstream run completed in Donau job **40709273**. Its
`results/bench300/index.tsv` contains 2452 samples and 1226 comparisons:
300 CTCF insertions, 26 CTCF motif masking experiments, 300 random deletions, 300 identity
controls and 300 random insertions reserved for background. A fresh audit
verified all **6130 window metric files** (1226 comparisons × five scales),
including coordinates and absence of duplicate windows. Finite identity MSE
values are exactly zero. Ground truth contains 626 files, 1551 regions and
21 empty truth files; an empty truth file remains an eligible scored pair.

The isolated downstream continuation has passed **185 tests** in compute-node
job **40738657**, including rejection of conflicting configuration overrides.
The L00000 pilot (job **40738750**) succeeded: 66 steps completed, including
eight insulation tables, 20 KNN/Meltron scale-comparison pairs and four candidate
unions. One CTCF-insertion window reached Meltron; no final region passed the
candidate filters at this locus. Full downstream completion, cohort candidate
union scores, sensitivity and false-positive rates have not yet been verified.
The earlier audit job 40738598 validated the inputs but failed in its final
test phase; it is not an overall successful verification job.

The dated evidence and remaining work are recorded in
[`2026-10-29-akita-continuation-progress.md`](../docs/superpowers/plans/2026-10-29-akita-continuation-progress.md).
Audit JSON and the successful test report (`pytest_green.xml`) are under
`akita_perturb/results/continuation_20261029/`.

Additional plan acceptance checked **all 2452 source cool files** with hictk:
integer, nonnegative counts, no empty rows, identical local 4096 bp bin grids,
and 300 identical identity-arm pairs (`counts_geometry_audit.json`). Job
40739167 completed this inventory but failed its subsequent fidelity check
because an inherited temporary-directory path did not exist on the compute
node. With `TMPDIR=/tmp`, job **40739280 succeeded**: 26 reconstruction tests
(including the new cross-locus coordinate regression) passed; the original
pilot's raw round-trip Pearson was **0.9191**, above the plan's 0.85 gate.
The separately reported detrended correlation was 0.9443 and perturbation-delta
correlation was 0.9763 (`roundtrip_acceptance.json`).

Full-cohort **window-level** tables are already available in
`results/scores300_window_only/`: 75 class/scale/detector rows, 560
effect-stratified AUROC rows and 25 identity-control rows. All five TW
operating-point identity FPRs are zero. Its table 3 explicitly remains
`awaiting_knn_stage`; these tables do not establish final-union performance.
The MSE effect curve has been rendered as PNG/PDF and visually inspected.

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
The final launcher passed compute precondition/path checks in 40751848 and
independent review; its complete scientific execution remains pending.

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

This launcher is prepared; the full downstream run is not yet verified.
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

After all downstream outputs are complete, run this inside a compute job:

```bash
akita_perturb/.venv/bin/python akita_perturb/scripts/evaluate.py \
  --index akita_perturb/results/bench300/index.tsv \
  --run akita_perturb/runs \
  --truth akita_perturb/results/truth \
  --knn-dir akita_perturb/runs/window_scales/r4096 \
  --scales w25 w50 w75 w100 w125 --detector all \
  --candidate-dir akita_perturb/runs/multiscale/r4096 \
  --out akita_perturb/results/scores300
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
the fixed p-value threshold. Full-cohort window-level results are available
in `results/scores300_window_only`; final-union results remain pending.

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
window FPR. These two tables are optional outputs of `--candidate-dir` and
have not yet been measured for the full downstream run.

## Measured window-level results

The existing [class/scale scores](results/scores300_window_only/table1_class_scale.csv)
give the following w25 results (102400 bp windows, truth regions padded by
50 kb on each side). Rates are rounded to three decimal places; precision
counts candidate windows and recall counts truth regions.

| Class | Eligible loci | Top-1 MSE precision | Top-1 MSE recall | TW@0.05 precision | TW@0.05 recall | TW selected / total windows |
|---|---:|---:|---:|---:|---:|---:|
| CTCF motif masking | 26 | 1.000 | 0.895 | 0.352 | 1.000 | 1273 / 1274 |
| CTCF insertion | 300 | 0.887 | 0.576 | 0.430 | 1.000 | 14622 / 14700 |
| Random deletion | 300 | 0.663 | 0.328 | 0.548 | 0.992 | 13560 / 14700 |

TW selects nearly all perturbed windows, giving high recall with limited
localization precision. Top-1 MSE forces one ranked window per comparison;
it is a ranking baseline, not the final pipeline operating point. All five
TW identity FPRs are zero in the [identity-control table](results/scores300_window_only/table4_null_fpr.csv),
but identical inputs to deterministic Akita make identity a diagnostic rather
than independent evidence of experimental specificity. The [effect-stratified
table](results/scores300_window_only/table2_effect_auroc.csv) gives w25 CTCF-masking
MSE AUROC of 0.9504 for effects >=0.30 versus 0.7256 for [0.02,0.10).
These are synthetic reconstructed-O/E truth results with overlapping loci and
windows, not independent experimental validation.

Final candidate-union scores and benchmark completion remain pending. Full
downstream job **40738806** failed at 15:21 (+08) on 2026-10-29 after 22504
seconds: CWorld attempted to summarize an empty boundary list before writing
insulation output. Its dependent report job **40739299** did not run its
acceptance checks. A benchmark-only compatibility repair passed its focused
11-test suite, full ten-scale real-sample checks, and independent review;
it preserves the insulation calculation, cohort and ten configured distances.
The repaired full job **40747417** started at 15:48:43 (+08); at the 15:49
check it was RUNNING, with final-report job **40747418** WAITING on its success.
All 4630 KNN outputs are present and have passed input validation. Independent
KNN scoring/curve job **40747401** succeeded in 290 seconds and writes to
`results/scores300_knn_only/`. Its 390-row calibration table covers every
scored window across all 75 class/scale/metric combinations; the enrichment
curve has been visually inspected. At w25, MSE P<0.01 windows overlap padded
truth in 32/32 cases for CTCF motif masking, 595/655 for CTCF insertion, and 74/102
for random deletion. In the P>=0.5 bin, those observed hit fractions are
0.238, 0.304 and 0.453, respectively. This supports enrichment of affected
windows at low empirical P-values, especially for CTCF edits; it does not
measure final candidate-union precision or prove posterior FDR calibration.
Larger windows also have higher baseline overlap and must not be interpreted
as better localization solely from their higher hit fractions.

All 1500 identity KNN files (300 comparisons × five scales) have valid finite
P-values; none of the five metrics has a P<0.05 identity window. MSE, Spearman
and TW empirical P-values are all 1, while SSIM/NCC can be slightly below 1
because their underlying identity metrics have floating-point deviations.
The full input and score receipts are `results/continuation_20261029/knn_input_audit.json`
and `knn_score_audit.json` in that directory.

The expanded existing test suite had 140 passes and one pre-existing failure:
`test/cworld_is/test_snakemake_conda_prefix.py` supplies a workflow fixture
without the `runtime_paths` attribute required by the installed Snakemake API.
That main-project test is unchanged; the complete expanded suite is not green.

## Curves and final acceptance

`scripts/plot_benchmark.py` reads the CSVs without rerunning scoring. It exports
`effect_auroc_MSE.{png,pdf}` and `knn_MSE_enrichment.{png,pdf}`, with a
`plot_manifest.json` recording inputs, cohort counts and rendering status.
Effect and P-value bins are categorical; missing measurements remain gaps.
The enrichment figure shows observed affected-window fractions, without a
posterior-FDR interpretation or independence-based confidence intervals.
The current protocol pads truth regions by 50 kb on each side.

Run inside a compute job after scoring:

```bash
python akita_perturb/scripts/plot_benchmark.py \
  --scores akita_perturb/results/scores300
```

`jobs/finish_report.sh` checks all six tables, their class/scale denominators,
all five KNN metrics' complete window coverage, identity statistics and the
input/fidelity acceptance records, then renders both curves. The failed
dependency `40738806=SUCCEEDED` must be replaced by the repaired workflow's
successful job. The report must then succeed and its figures be inspected
before declaring full benchmark completion.

The continuation from commit `8aa34de` does not change the main `Snakefile`,
`rules/` or `scripts/`. A read-only Git audit at `b576c02` also confirms no
changes in these paths since `62b9bf9`, the commit that first added the plan
and fixed generic sample-name parsing in `scripts/compute_oe_matrix.py`.
The earlier `6b4bde0` integration contains legacy log2 passthrough/config
support and inherited staged-TAD work predates it. Meanwhile, `master` has
independent later boundary/heatmap changes: a comparison with its current tip
is not the diff of this continuation. The recorded merge base is `a39b440`.
Evidence: `results/continuation_20261029/source_containment_audit_20261030.json`.
Benchmark samples use the ordinary integer-count path on this recorded feature
snapshot; these results do not establish behavior on a later master snapshot.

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
  Its confidence intervals are correspondingly wider and its cell must never be
  pooled with the classes that have 300.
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
