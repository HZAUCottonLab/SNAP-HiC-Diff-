# Akita benchmark continuation — 2026-10-29

Continuation of `2026-10-22-akita-perturbation-benchmark.md` on
`feature/akita-perturbation-benchmark`. This ledger records observed results;
the original plan's checkboxes are not evidence of completion.

## Verified inputs and upstream computation

- Full upstream job **40709273** succeeded on 2026-10-28 at 19:17 (+08).
- `akita_perturb/results/bench300/index.tsv`: 300 loci, 2452 samples,
  1226 comparisons. The scored classes have 300 CTCF insertions, 26 CTCF
  deletions and 300 random deletions. There are also 300 identity controls
  and 300 random insertions reserved exclusively for background.
- Fresh compute-node audit: all 6130 window metric files (1226 comparisons
  × five scales) exist, have the expected coordinates and contain no
  duplicate windows. Finite identity MSE values are exactly zero.
- Full generated manifest and pairs file restored from the 300-locus index;
  previous batch artifacts preserved under
  `akita_perturb/results/continuation_20261029/prior_generated/`.
- Full random-insertion background has 14700 / 7200 / 4500 / 3300 / 2400
  rows at w25 / w50 / w75 / w100 / w125, respectively. All five pass the
  production validator with `knn_k=2000`.
- Ground truth contains 626 files, 1551 regions, and 21 empty truth files.
  Thirty-three loci have some sequence N content; no new exclusion threshold
  has been imposed. These synthetic results do not establish accuracy on
  experimental Hi-C data.

Audit artifacts: `akita_perturb/results/continuation_20261029/metrics_audit.json`
and `background_w*_audit.json`. Data validation ran in job 40738598; its final
test phase failed and must not be cited as an overall successful job.

## Continuation implementation and verification

- Isolated `akita_perturb/Snakefile.downstream` consumes existing upstream
  outputs and reuses production KNN/Meltron rules. It supports a locus pilot,
  always uses the full null pool, and rejects scientific/path config overrides
  that would disagree with the file consumed by downstream scripts.
- `akita_perturb/scripts/downstream_is.py` runs the production CWorld chain
  at the ten configured distances and atomically records the output manifest.
- `evaluate.py` collects all five actual KNN metrics and joins their windows
  to truth by coordinates; p=1 belongs to the final bin. It reports enrichment
  by p-value, not a posterior false-discovery estimate. Optional union scoring
  requires all 926 scored/control comparisons and adds two CSV tables.
- Fresh compute-node verification job **40738657 succeeded**: **185 tests
  passed**, and a conflicting downstream config override was rejected.
  Evidence: `akita_perturb/results/continuation_20261029/pytest_green.xml`.
- Pinned Meltron submodule initialized from the local checkout at
  `ad3461e8c1c7c9baeb0df48bf33121aabfbf7e0c`; existing offline environments reused.
- Pilot launch initially failed because manually prepending the snaphic bin
  directory kept it ahead of Conda's per-rule environment. Replacing that
  with `conda activate` selected the correct R executable; job **40738736**
  passed the Meltron package and CWorld module preflights.
- Pilot job **40738750 succeeded**, 08:56:24–09:03:57 (+08), node
  agent-ARM-41: 66/66 steps, 8 insulation tables, 20 KNN files, 20 Meltron
  outputs and 4 candidate unions. It exercised both empty intervals and one
  CTCF-insertion interval at w25. No final union region passed the configured
  filters at this locus; this is not a cohort sensitivity estimate.
- Independent scoring and final integration reviews approved the implementation
  without Important or Critical findings. Final review independently read the
  successful test XML, pilot job log and actual output column schemas.
- Full downstream job **40738806** is RUNNING on agent-ARM-42 (started
  09:06:06 +08). The script will audit 4630 KNN files, 4630 Meltron files and
  926 candidate unions before running all six score tables. Submission and
  running state do not imply output validation or benchmark completion.

## Remaining work

1. Complete KNN, insulation, Meltron and candidate unions for all 926 comparisons
   using `akita_perturb/jobs/finish_all.sh` (64 CPUs, 128 GB, 24-hour limit).
2. Run strict full-data scoring and inspect the four window tables plus two
   candidate-union tables; report measured sensitivity and false positives.
3. Record completion and cohort results only after the actual outputs are
   verified. Reproduction instructions and scientific limitations have been
   updated in `akita_perturb/README.md`.

No main workflow rule or script has been changed by this continuation.

## Requirement audit and additional acceptance

- Task 1 original raw Pearson gate is now freshly verified on the named pilot:
  **0.919131 >= 0.85**. Separately, detrended absolute correlation is 0.944266
  and perturbation-delta correlation 0.976275. Evidence:
  `results/continuation_20261029/roundtrip_acceptance.json` (under `akita_perturb`).
- Task 2/5 full source inventory: **2452/2452** cool files pass hictk validation,
  integer/nonnegative/symmetric/no-empty-row checks and exactly the same
  chr1:0–1048576 bin grid. All 300 identity-arm pairs have identical matrix
  digests. Evidence: `counts_geometry_audit.json`.
- Acceptance job **40739167** completed the inventory and window-only scoring,
  then failed because inherited `TMPDIR` referenced a login-node-only path.
  No failed scientific threshold is hidden by this environment failure.
- Follow-up job **40739280 succeeded** after setting `TMPDIR=/tmp`: all 26
  reconstruction tests, including the new explicit cross-locus bins regression,
  passed; the original and additional fidelity gates passed; the first effect
  curve was exported to PNG/PDF and visually inspected.
- Task 4 historical throughput recovered from commit `8aa34de` without changing
  the preexisting dirty full-run throughput file. The archived table records
  84 comparison jobs and 168 sample jobs; per-rule `wall_s` is a sum of job
  durations, not whole-run elapsed time. Simulation resume job 40705952 exited
  0 after 7441 seconds; full upstream job 40709273 used 63209 seconds.
- Task 7 window-only scores now exist under `results/scores300_window_only/`:
  table 1 has 75 complete rows, table 2 has 560 rows, table 4 has 25 rows.
  All five identity TW FPRs are 0. Table 3 remains explicitly pending here.
- Original-plan curve deliverables were absent from the CSV-only evaluator.
  `scripts/plot_benchmark.py` now exports effect-stratified MSE AUROC and KNN
  MSE hit-rate/enrichment curves. Full enrichment rendering awaits full KNN.
- Dependent job **40739299** (`40738806=SUCCEEDED`) will strictly check six
  final tables and complete KNN coverage, then export both curves. Its pending
  state is not evidence of a completed report.
- Containment is measured against pre-continuation `8aa34de`. Earlier plan-era
  commit `62b9bf9` fixed generic sample-name parsing in the main script; earlier
  passthrough support also remains. Do not claim the entire feature branch
  has no main-workflow changes relative to master.

## Measured window findings and pending final stages

Existing `akita_perturb/results/scores300_window_only/` CSVs support the w25
(102400 bp, 50 kb truth padding) summary now in `akita_perturb/README.md`.
Top-1 MSE precision/recall is 1.000/0.895 for CTCF deletion (26 eligible loci),
0.887/0.576 for CTCF insertion (300), and 0.663/0.328 for random deletion
(300). TW@0.05 precision/recall is 0.352/1.000, 0.430/1.000 and 0.548/0.992,
respectively, selecting 1273/1274, 14622/14700 and 13560/14700 windows.
This high recall accompanies near-total window calling and limited localization
precision; top-1 is a forced ranking baseline. All five identity TW FPRs are
zero, with identity limited to a deterministic identical-input diagnostic.
Precision counts candidate windows and recall counts padded truth regions;
overlapping loci/windows and synthetic reconstructed-O/E truth preclude an
independent experimental-validation claim.

At the verified 2026-10-29 10:05 (+08) check, full downstream job **40738806**
was RUNNING and dependent report job **40739299** was WAITING. Final
candidate-union scores, KNN enrichment and benchmark completion remain pending;
these window measurements do not satisfy those final-stage requirements.
