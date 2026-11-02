# Akita benchmark continuation — 2026-10-29

Continuation of `2026-10-22-akita-perturbation-benchmark.md` on
`feature/akita-perturbation-benchmark`. This ledger records observed results;
the original plan's checkboxes are not evidence of completion.

## Latest status — 2026-11-02

The corrected `support_v2` scientific campaign has completed. Main upstream
40751850 SUCCEEDED on Oct 30 at 09:33:31 (+08); full audit 40751856 SUCCEEDED
at 09:49:07 and accepted all 300 loci, 2452 inputs, 1226 comparisons and 6130
metric files. Final job 40751874 SUCCEEDED on Oct 31 at 21:48:17 after
35h59m09s, with 4630 KNN files, 4630 Meltron files, 926 candidate unions,
six CSVs and two types of PNG/PDF. Current final receipt hashes match.

Both final PNGs were actually inspected on Nov 2; the separate receipt is
`akita_perturb/results/continuation_20261102/visual_review.json`. The final
automatic receipt's historical `pending_parent_inspection` field is preserved.

Background/source supplemental audit 40787096 SUCCEEDED on Nov 2,
09:54:27–09:55:37 (+08). All five backgrounds equal their 1500 source tables
across the fixed 20 columns, exact comparison/window coverage, NA and numerical
values; expected rows are 14700/7200/4500/3300/2400. Receipt:
`akita_perturb/results/continuation_20261029/background_source_acceptance/background_source.success.json`.
Post-final IS acceptance 40787146 also SUCCEEDED, Nov 2 10:05:50–10:10:15:
1852 samples / 926 pairs / 300 loci, ten distances, 18,520 bedGraphs and
4,741,120 merged rows. All 1,537,160 NA values are preserved. This followed
26 passing focused tests in 40787131 and clean independent rereview. Receipt:
`akita_perturb/results/continuation_20261102/is_final_acceptance/is_final.success.json`.
The final independent document review passed without remaining actionable
findings. The five owned closure documents are committed together in this
revision. All 11 recorded pre-existing user files retain their original
closure-snapshot hashes; the production workflow remains unchanged.
The final workflow generated the last 60 loci's 368 IS samples itself after
the six earlier groups supplied 1484 samples. There was no seventh early IS
run; the post-final acceptance must reflect the actual execution history.

Current results, durations and limitations are in
[the final report](2026-11-02-akita-final-results.md). The
[completion audit](2026-11-02-akita-completion-audit.md) maps every original
task and global constraint to evidence and remaining gates. Historical
sections below retain their original dates and pending states; they do not
override this latest status or accept the old support-losing results.

## Historical scientific acceptance status — 2026-10-29 16:24 (+08)

**Earlier numerical results below are historical and cannot be accepted as the
final benchmark.** Whole-feature review and compute diagnostic **40748879**
confirmed that unsupported Akita pixels became zero log2(O/E) after sparse
serialization and then ordinary baseline contacts during count reconstruction.
For both real L00000 CTCF-insertion arms, all 2048 unsupported pixels had positive
counts; restoring support changes 62720 supported count pixels, including 47476
within the largest scoring-window distance band. The original serialization
reference also loses this mask, so prior fidelity checks do not rule out this
defect. Receipt: `results/continuation_20261029/prediction_support_diagnostic.json`.

The parent deliberately stopped full job **40747417** and dependent report
**40747418**, preserving all files. Scheduler confirms terminal FAILED states:
full ended16:24:07 after2125s; report ended16:23:25. These were stopped for the
confirmed input-contract defect, not an observation timeout. Counts, truth,
backgrounds, window metrics and subsequent scores need new versioned outputs
after the mask-preserving fix and fresh acceptance. Original raw predictions
may be reused only where structural support and provenance can be recovered
without guessing about lost within-support nonfinite values.

Full review also requires safe workflow-lock handling, accurate CTCF motif
masking labels, and correct successful IDs in the legacy null-background
helper. Explicit-KNN completeness will be tightened. Repair is proceeding;
the original task remains active, with no full benchmark completion claim.

### Repair verification in progress — 2026-10-29 16:55 (+08)

- Focused support/lock/KNN/pairing/config regressions passed in **40748919**
  (12 tests), after expected RED failures in 40748899 and 40748907.
- Real recovery in **40748938** audited all 10 L00000 samples: no ambiguous
  off-band missing pixels, all 2048 structural unsupported pixels have zero
  recovered counts, all ten count files pass hictk validation, source hashes
  are unchanged and the identity pair is equal. Recovered-reference raw
  Pearson is 0.905712, detrended 0.935053 and paired delta 0.965124.
  These are one-locus evidence, not full-cohort acceptance.
- The same job's test phase was **201 passed, 1 failed**: the old tiling test
  asserted no NaNs anywhere, conflating complete bin coverage with complete
  pixel coverage. The revised assertion checks the exact two-square support
  and retains the edit-propagation checks. Full affected retest **40748948**
  succeeded: 203 Akita tests passed; CWorld 7 passed / 4 explicitly opt-in
  real-data cases skipped. A separately reproduced legacy-resume bypass is
  fixed and covered in that retest.
- Full 2452-sample cache ambiguity audit **40748946** succeeded in 103 seconds:
  1226 comparisons, no ambiguous off-band missing values and no fresh-inference
  IDs. It wrote a receipt only; this does not itself generate corrected counts.
- New upstream runner `akita_perturb/jobs/support_v2_upstream.sh` is prepared,
  not launched. It uses unchanged production rules from a private execution
  directory, because production reads/writes the fixed
  `data/manifest_mcool.tsv`. Private generated manifests prevent the old
  IDs from resolving to old inputs and preserve the user's existing file.
  Versioned config selects `results/support_v2`; no automatic unlock.
- Superseding Wiki record 055fa31f77a9e38b95a3befc3c27cece0c00bde6f02aa7fc1eec1d8591c409c6
  was pushed in 49797bbb7386257d15d49c95a797737ffbc54864; latest read-only status
  still lists it as awaiting server application. Hindsight writeback remains
  pending after its previously observed malformed local SQLite database.

### Full corrected-input recovery — 2026-10-29 17:10 (+08)

Independent rereview approved the support fix, audited recovery and versioned
launcher for compute preflight, with no remaining actionable findings. Review
also caught and resolved relative-versus-absolute manifest URI comparison in
the launcher. The optional historical direct-log2 passthrough is explicitly
unvalidated for the new raw format; the accepted path reconstructs counts.

**40749020** started at17:09:08 (+08) and was observed RUNNING. It regenerates
all 2452 counts and references into the new `results/support_v2`, validates
hashes/support/geometry/hictk/300 identity pairs, and separately audits the
original named 1,000,000 bp pilot's coverage before rechecking raw Pearson
>=0.85 and absolute/delta fidelity. The historical pilot has a partial last
bin; its existing one-count empty-row repair/ICE masking is recorded separately
from the full cohort's 256-bin geometry. Full upstream/downstream reruns have
not yet started; launcher compute preflight is next after recovery succeeds.

### Corrected inputs accepted and pilot running — 2026-10-29 17:27 (+08)

- Fixes and the versioned launcher are committed as **675f618**. Preexisting
  user edits remain unstaged.
- **40749020 SUCCEEDED**,17:09:08–17:18:33 (+08),565 seconds: all2452
  references/counts generated, hictk/hash/grid/support checks passed,300
  identity pairs are equal, and all2048 unsupported pixels per sample remain
  zero-count. The original raw source hashes are unchanged.
- The original named1,000,000 bp pilot's separate mask-preserving reference
  passes raw Pearson **0.9141859790**, detrended **0.9389370458** and delta
  **0.9692673403**, keeping the original0.85 threshold. Its control has243
  finite ICE weights and2 masked weights; this limitation is reported.
  Evidence: `results/support_v2/reports/roundtrip_acceptance.json` and
  `counts_geometry_audit.json`.
- Full versioned manifest/pairs/config were generated after those gates.
  **40749026 SUCCEEDED**,17:18:59–17:19:42 (+08),43 seconds. Its real
  compute-node dry run selected the new paths and private working directory;
  the first extraction DAG includes2452 conversions and the private manifest.
- **40749036** started17:24:43 (+08), observed RUNNING with conversion logs,
  for the first20 loci at all five scales via
  `support_v2_pilot.sh`. The shared conversion phase prepares the entire
  cohort's mcool files because production manifest generation requires all
  samples; only batch0 then proceeds through extraction/window comparison.
  This is not a claim that the20-locus pilot or full benchmark has completed.
- After successful pilot verification, continue batches1–14 using the same
  immutable full config/private working directory, then regenerate truth,
  backgrounds and all downstream scoring. The original user's manifest hash
  is saved in `support_v2/reports/original_manifest.sha256` for rechecking.

### Corrected truth accepted; pilot acceptance queued — 2026-10-29 18:00 (+08)

- Truth generation **40749047** produced all626 files from the corrected
  sources:1572 regions,21 empty files, with38/638/896 regions for CTCF motif
  masking/insertion/random deletion. The job then failed in its separate
  audit because an empty pandas column had object dtype; scientific generation
  had completed. Explicit float conversion fixes the audit without changing
  the truth files, cohort or thresholds.
- Read-only truth audit **40750154 SUCCEEDED**,17:41:41–17:41:44 (+08).
  `results/support_v2/reports/truth_audit.json` verifies the exact626-file
  inventory, coordinates, finite effects, unchanged0.02/0.90/2-bin parameters,
  per-file hashes and recovery-receipt SHA256
  `4a54f747505d091c691e3279892b3a38f75ee185b7bfadb41ab3d376ec32d0cd`.
  No truth regeneration was needed for that read-only recheck.
- Pilot **40749036** remains RUNNING. Its shared2452-sample conversion phase
  was70% complete at17:56; this percentage is not whole-benchmark progress.
  Pilot acceptance **40751786** is WAITING on `40749036=SUCCEEDED`. It checks
  production raw matrices against the corrected source hashes, exact window
  coverage and finite metrics at all five scales, then records measured
  throughput. Shared whole-cohort conversion time must not be extrapolated
  by multiplying the pilot aggregate by15.
- A new versioned final launcher/auditor is verified separately, with explicit
  full300 input gates and new-root output paths. Initial probe40751832 could
  not access its login-local /tmp script;40751835 exposed missing matplotlib
  in the benchmark venv. The probe now uses the shared filesystem and plotting
  uses the existing snaphic Python. **40751848 SUCCEEDED**,32 seconds:
  syntax/imports, historical-root rejection, existing count/truth/fidelity
  gates and legitimate undefined-AUROC cases passed. The separate-directory
  downstream dry run selected the new paths and stopped on the expected
  missing upstream metrics. This is precondition/path evidence, not final
  downstream scientific execution. Independent task review approved both new
  files with no actionable findings; actual output and visual acceptance remain
  pending.

### Gated remaining upstream queued — 2026-10-29 18:07 (+08)

- **40751850** was submitted with dependency `40751786=SUCCEEDED`; it also
  checks the20-locus passed receipt and coverage before starting batches1–14
  at32CPU/64G, using the same config/private workflow directory. It rechecks
  the user's original manifest hash before and after execution.
- **40751856** was submitted with dependency `40751850=SUCCEEDED`. It runs
  the full300 metrics/source audit and harvests throughput only after all
  remaining upstream work succeeds. Neither queued job is completion evidence.
- The sequence is40749036 pilot →40751786 pilot acceptance →40751850
  remaining280 loci →40751856 full acceptance.

### Reviewed final stage queued — 2026-10-29 18:14 (+08)

- New `jobs/support_v2_finish.sh` and `jobs/support_v2_audit.py` passed
  independent spec/quality review with no actionable findings, after successful
  compute probe40751848. The auditor allows defined empty/undefined outcomes
  while requiring exact cohort/window coverage and recording observed false
  positives. No performance target is imposed to make results favorable.
- **40751874** was submitted through `support_v2_finish_gated.sh`, dependent
  on `40751856=SUCCEEDED`. Its full-input preflight must pass before the
  existing downstream algorithms run. It will build new backgrounds, audit
  4630 KNN/4630 Meltron/926 candidate files, evaluate all detectors, verify
  six tables and export both PNG/PDF curve types under `support_v2/scores`.
  Final figure inspection and result interpretation remain separate work.
- Pilot shared conversion finished18:10:33 and batch0 extraction18:12:43;
  batch0 gap QC is running. Pilot completion, full300 metrics, backgrounds,
  downstream results and final benchmark acceptance are not yet claimed.
- The user's preexisting dirty pipeline/throughput/manifest files are preserved;
  the original manifest hash still matches. Old output roots remain historical.

### Comparison planning measurement and pending integration — 2026-10-29 19:26 (+08)

- Pilot **40749036** remains RUNNING. Its gap-QC phase finished18:24:30,
  windows18:44:33, and comparison DAG preparation began18:44:33. Repeated
  scheduler observations showed increasing CPU time; no timeout-based stop
  or restart was performed.
- Production `get_pair_samples()` reparses the full1226-pair YAML on each
  lookup. Compute probe **40752433 SUCCEEDED**,19:06:45–19:14:23. For249
  identical lookups of the selected83 pairs, full YAML took67.091321s and
  batch YAML4.504107s; returned sample identities matched exactly. This
  14.8956-fold component improvement is not an end-to-end speed claim.
  A separate real dry-run took374s and selected exactly1660 comparison
  jobs (415 each covariate/Gaussian/TW/merge), with no upstream or other
  batch jobs. Full source hashes were unchanged.
- New benchmark-only `scripts/prepare_batch_comparisons.py` and focused
  tests derive immutable batch configs differing only in `pairs_file`.
  **40752450 SUCCEEDED**,19:22:57–19:23:21:16 tests passed; actual-data
  generation preserved all1226 pair records exactly once over15 batches,
  b00=83, source hashes and identical-rerun mtimes. Evidence is under
  `results/continuation_20261029/batch_comparison_probe/`.
- Integration patch `/tmp/akita-batch-compare-upstream.patch` remains
  unapplied while the original pilot launcher is live. A shared copy is
  `results/continuation_20261029/batch_comparison_probe/upstream-integration.patch`.
  Independent task review passed spec compliance and code quality, with no
  actionable findings (`/tmp/akita-batch-comparisons-review.md`). Only
  comparison phases will select batch configs. At19:30 the live pilot log
  advanced to `Updating checkpoint dependencies`; this is still planning,
  not completed metrics.
- **Operational hold to release:** Donau does not allow `stop` for WAITING
  jobs. Instead, at19:26:22, `dmod -S '2026/10/30 19:30:00' 40751850`
  was accepted. Scheduler confirms WAITING, no startTime, and reason
  `Defined job schedule time has not arrived`. The existing dependency
  on40751786 is retained. This future time is a temporary scheduling gate,
  not an intended delay: after the pilot terminates and reviewed integration
  is applied, reset40751850's schedule time to the current local time and
  verify normal dependency scheduling. If the optimization is abandoned,
  release the original job promptly. Other queued jobs and pilot continue
  unchanged; the goal remains active.

At19:42 (+08), a proposed controlled stop of40749036 to reuse completed
inputs/windows with the verified batch configuration was rejected by automatic
approval review before execution. The stated reason was possible loss of live
planning progress/recomputation and lack of explicit authorization to stop the
active job. No stop was executed. The safer continuation remains to let this
pilot finish naturally, then apply the reviewed patch and release40751850's
temporary schedule gate. Do not bypass the rejection or classify the active
job as failed because planning is slow.

At19:47 the pilot had naturally advanced from planning into actual comparison
rules. The19:54 scheduler check still reports RUNNING; its log shows563/1660
comparison steps complete (34%), and83 final window-metric files exist.
These are partial pilot outputs, not the five-scale pilot acceptance or full
benchmark completion. The dependency-gated audit40751786 remains the next
scientific acceptance step.

### Pilot accepted and remaining batches started — 2026-10-29 20:25 (+08)

- **40749036 SUCCEEDED** naturally at20:13:53, after starting17:24:43:
  10150 seconds (2h49m10s). No stop/restart was executed. All1660 comparison
  rules completed and all415 final metric files were produced.
- **40751786 SUCCEEDED**,20:13:56–20:14:19. The current
  `support_v2/reports/pilot20_metrics_audit.json` passes20 loci/166 samples/
  83 comparisons across all five scales, including166 original count hashes,
  exact window coordinates, finite metrics and identity MSE=0/TW p=1.
  The five scales contain4067/1992/1245/913/664 rows (8881 total), with
  2140 identity rows and no nonfinite identity values. This receipt covers
  the pilot only; full300 acceptance remains pending.
- Measured phase wall times: shared2452-sample conversion45m41s,
  manifest41s, pilot extraction1m27s, gap QC11m47s, windows20m03s,
  comparison89m19s. Comparison planning lasted60m31s before the first
  actual rule at19:45:04; subsequent execution took28m48s. Per-rule means
  in `pilot20_throughput.tsv` include covariates5.579s, TW8.516s,
  Gaussian9.339s and merge12.526s. These are rule durations, not total
  phase wall times; shared conversion and full-pairs planning must not be
  multiplied by15 to predict the optimized remaining run.
- Reviewed integration was applied only after the pilot had terminated and
  remaining40751850 was explicitly STOPPED with no startTime. The resulting
  launcher exactly matches the reviewed staged script; `bash -n`,
  `git diff --check` and the equality check passed. Its SHA256 is
  `073f51382d81d2b701cd4c999367a3860a883f3b841c2d6271bfd252a80cde58`.
  Commit **bcca3bec4b87087e237dbfd73e01263863aa6c83** records integration
  and updated README evidence, following helper commit1794911.
- **The operational hold is released.** Once its dependency passed,
  40751850 had moved to PENDING despite the historical future schedule
  trace. An explicit stop was accepted for this unstarted job at20:17:22.
  Donau rejected changing schedule time in STOPPED state (that parameter
  is modifiable only in WAITING), then accepted resume at20:23:15.
  Authoritative scheduler state is **RUNNING**, startTime **20:23:30**.
  Do not treat the old future timestamp in trace history as an active hold
  or attempt to modify the now-live job.
- The remaining job uses32CPU/64G and batches1–14 (280 loci/2286 samples/
  1143 comparisons) through the same private workflow directory. Actual
  optimized comparison-stage timing remains to be measured. Full audit
  **40751856** and final stage **40751874** remain WAITING on their existing
  successful dependencies. All300 loci/all five scales remain mandatory.
- The user's original manifest hash still passes. Preexisting user changes
  are preserved; `git diff --quiet 8aa34de HEAD -- Snakefile rules/ scripts/`
  passes. No workflow lock was removed or bypassed.

### Final code review and acceptance repairs — 2026-10-29 21:08 (+08)

The completed broad review of HEAD **04b764e** requests two P2 acceptance
repairs. It found no additional P1/P2 in the inspected scientific and production
interfaces. Report: `/tmp/akita-final-code-review.md`; this is code review,
not acceptance of the unfinished full scientific outputs.

- Meltron acceptance must compare its interval map, both directional outputs
  and merged output against every KNN window eligible under the unchanged
  BH-FDR/min-significant rule. A readable header-only result is insufficient
  for a nonempty eligible set. Complete NA-score rows and genuinely empty
  eligibility remain valid; the vendor's end-coordinate expansion is retained.
- Plot manifests must bind the exact table1/table2/table3 contents to their
  rendered PNG/PDF bytes. Final acceptance must check these digests and exact
  expected paths and include all four figure hashes in its receipt.

One focused fix wave is implementing both checks with compute-node regression
tests. No current support_v2 output loss or stale figure is alleged. Neither
finding requires changing scientific thresholds or interrupting upstream.
At21:07:49, job **40751850** was still advancing through batch1 windows
(1158/1344 steps,86%). Its live launcher/configs and workflow locks remain
untouched. Full300 metrics, downstream, six tables, curves and interpretation
are still required before completing the original goal.

Batch1 windows finished at21:12:06 after29m10s; the comparison phase started
at the same timestamp. The actual Snakemake log selects
`support_v2/config/batches/b01.yaml`; its pair file contains84 records and
the target list contains420 final metric files. The full config, full pairs
and live launcher SHA256 still match their pre-run values. This verifies the
batch selection in the actual run, not a completed phase or an end-to-end
speed improvement.

The first actual comparison rule began at21:17:19, so batch1 comparison
planning took5m13s from its21:12:06 phase start. The earlier pilot with full
pairs took60m31s for planning. These are observed phase timings for adjacent
20-locus batches (84 versus83 comparisons), not a whole-pipeline speedup or
a controlled performance estimate. At21:19:13,180/1680 comparison steps were
complete; the phase and full run remained unfinished.

### Final acceptance repairs verified — 2026-10-29 21:26 (+08)

Both findings are fixed in **00eccd66002789840eb66afc9fc5aeb393c1fa3c**,
changing only the benchmark auditor, plotter and focused tests. The Meltron
audit validates exact eligible IDs/metadata/coordinates in its interval map,
actual intervals input, both directional results and merged result. It keeps
legitimate empty eligibility and complete NA rows, records observed interval
totals, and final acceptance rejects the previous weaker receipt format.
Plotting hashes the same CSV bytes it parses and each exported figure; final
acceptance requires exact expected paths/digests and includes four image hashes.

Compute job **40753336 SUCCEEDED** on agent-ARM-35: **58 tests passed in
156.67s**,1CPU/4GB, recorded peak266MB. This includes38 new acceptance cases
and20 existing production-preparation/merge tests; real rendering and production
fixtures use temporary test paths. Prior RED40753333 had five expected missing
interface/schema failures; it was not an observed scientific output failure.
Independent exact-commit rereview passes both spec and quality, with no remaining
actionable findings. Reports, test logs/XML and review diff are preserved under
`results/continuation_20261029/figure_provenance_probe/`.

No live launcher, workflow, config, source data, thresholds or job chain was
changed. Full300 output acceptance, actual curve inspection and interpretation
remain outstanding; the existing queued final stage will run these checks.

### First remaining batch completed — 2026-10-29 21:37 (+08)

Job **40751850** completed all1680 batch1 comparison steps, logged
`finish b01 compare` at21:35:12, and immediately started batch2 extraction.
All420 batch1 metric targets are present and nonempty. This is workflow/file
completion evidence; their numerical/source acceptance remains part of the
queued full300 audit, not a newly claimed partial-cohort acceptance.

Actual batch1 phase wall times were extraction1m48s, gap QC15m54s,
windows29m10s and comparison23m06s (69m58s total, excluding shared preflight
and conversion/manifest checks). Comparison planning took5m13s and subsequent
rule execution17m53s. These observed times must not be promoted to a controlled
whole-pipeline speedup. The original config/pairs/launcher hashes still match.
Batch2 extraction completed and gap QC started at21:37:11; all remaining
batches and final full300/downstream/scoring/visual acceptance are outstanding.

### Second remaining batch completed — 2026-10-29 22:33 (+08)

The same job **40751850** completed all1660 batch2 comparison steps and
logged `finish b02 compare` / `start b03 extract` at22:33:37. Scheduler still
reports RUNNING. Its actual comparison config was `config/batches/b02.yaml`,
with83 comparisons and415 metric targets. Presence checks now find all
415/420/415 target files nonempty for batches0/1/2 respectively:1250 metrics
over the first60 loci. Only the original20-locus pilot has passed the separate
numerical/source audit; these checks do not replace full300 acceptance.

Batch2 phase wall times: extraction1m59s, gap QC15m07s, windows21m52s,
comparison19m27s; total58m25s. First actual comparison rule was22:19:05,
after4m55s planning, leaving14m32s for rule execution. These are actual batch
timings, not a guarantee for later batches. The remaining240 loci, full audit,
downstream, final tables/curves and interpretation are still outstanding.

### Third remaining batch completed — 2026-10-29 23:25 (+08)

Job **40751850** completed all1600 batch3 comparison steps and logged
`finish b03 compare` / `start b04 extract` at23:25:57. Its actual batch config
contained80 comparisons and400 metric targets. A fresh presence check finds
all415/420/415/400 metric files nonempty for batches0–3:1650 files over the
first80 loci. Numerical/source acceptance still covers the20-locus pilot only;
full300 acceptance remains queued after the complete upstream run.

Batch3 phase wall times were extraction1m36s, gap QC12m29s, windows19m50s
and comparison18m25s, totaling52m20s. Comparison started23:07:32; its first
actual rule at23:12:09 gives4m37s planning and13m48s subsequent execution.
The same live job is processing the remaining220 loci. Full downstream,
six score tables, final curves, visual review and interpretation remain pending.

### Fourth remaining batch completed — 2026-10-30 00:21 (+08)

Job **40751850** logged `finish b04 compare` / `start b05 extract` at00:21:00
and remains RUNNING. All415/420/415/400/400 expected metric targets for
batches0–4 are present and nonempty:2050 files over the first100 loci.
These are workflow and file-presence observations; only the first20 loci have
the separate passed numerical/source receipt, and full300 acceptance remains
gated on the complete upstream run.

Batch4 phase wall times were extraction1m40s, gap QC13m17s,
windows20m24s and comparison19m42s, totaling55m03s. The first comparison
rule started00:06:03, after4m45s planning, leaving14m57s of rule execution.
The config and live upstream launcher hashes remain unchanged. The remaining
200 loci, full acceptance, downstream detection, final scores and curves are
still pending. An isolated first80 insulation preflight is being prepared;
no early insulation writer has been submitted or final-job dependency changed.

### First80 insulation now overlaps upstream — 2026-10-30 00:46 (+08)

The unchanged `downstream_is` target can run on completed batches without
waiting for full-cohort backgrounds. Its private execution directory is
`tmp/support_v2_early_is_first80`; its relative matrix temporary files and
Snakemake state are separate from the active upstream workdir. Scientific
outputs use the same corrected support_v2 IS paths and unchanged ten distances.

Compute preflights **40755833** and **40755847** succeeded (69s and56s).
Independent review then found an unbound selector file; the operational runner
now consumes the validated selector, compares it with the accepted first80
snapshot and seals its hash. **40755851 SUCCEEDED**,00:38:18–00:39:44 (86s):
a changed same-size selector was rejected before any Snakemake command, while
the correct selector and all500 balanced inputs passed. The exact dryrun is
500 IS producers,500 merges and1 aggregate target, with no other producer.
Final scoped rereview passed spec and quality; this is launch evidence, not
scientific output acceptance.

New job **40755980** was first submitted waiting on40751850 success. Before
releasing it, the parent added its success condition to final job40751874 and
verified the scheduler's actual dependency. It then changed40755980 to wait on
the already successful pilot audit40751786. At00:46:26, both40755980 and the
original40751850 were RUNNING;40755980 started00:44:55 and began IS rules at
00:46:02 after repeating its source/selection/DAG checks. Final40751874 now
requires **40751856=SUCCEEDED AND40755980=SUCCEEDED**;40751856 still requires
the complete upstream40751850. The queued wrapper's original submission
header is historical; current scheduler dependencies are recorded in
`results/continuation_20261029/early_is_first80/scheduler_handoff.txt`.

The new job must still finish all500 samples and pass its source, manifest,
ten-distance geometry, merged-value/NA and hash audit before its scoped success
receipt exists. All full300 gates remain mandatory. Evidence and reviewed
operational scripts are in `results/continuation_20261029/early_is_first80/`.
No running upstream script, scientific parameter, cohort or user file changed.

### First80 insulation accepted and reuse verified — 2026-10-30 01:03 (+08)

**40755980 SUCCEEDED**,00:44:55–01:02:21 (17m26s), on agent-ARM-09.
All1001 workflow steps completed. Its final source/config/code/selector hashes
still match the accepted preflight. The output audit covers all500 selected
samples,500 ten-distance manifests,5000 distinct bedGraphs and500 merged IS
tables. Every scale has256 aligned chr1 bins, every merged table has2560 unique
keys, and all merged values and NA positions match their source bedGraphs.
There are1280000 merged rows and415000 preserved NA values; no missing values
were replaced with zero. The output receipt SHA256 is
`6d45a614a813bc313ff6a78e58d803dad91ae0f44b0dab5f8a8770f8599421c4`;
`run.success.json` binds this receipt, selection, selector and DAG hashes.

Read-only reuse job **40755996 SUCCEEDED**,01:02:23–01:03:10 (47s).
After validating the successful run/output receipt binding, it used a fresh
`tmp/support_v2_early_is_reuse_probe` directory, the same immutable config and
selector, and final-style `--rerun-incomplete` settings. The IS-only dryrun
reported that every requested output is present and up to date, with no work
scheduled. Its warning about1000 jobs lacking provenance metadata is expected
in that fresh directory; the separately sealed source/output hashes remain
the acceptance evidence. This proves first80 IS reuse, not completion or a
full300 downstream dryrun. Evidence: `early_is_first80/reuse_probe.passed`
and `reuse_probe.dryrun.log` under the continuation results directory.

The full upstream40751850 remains RUNNING. Full audit40751856 still waits for
its success; final40751874 waits for that audit and the successful early IS job.
Upstream metric/source acceptance still covers pilot20;
the successful first80 IS audit does not replace the full300 metric audit,
background/detector computation, six final score tables, figures or review.

### Fifth remaining batch completed — 2026-10-30 01:18 (+08)

Job **40751850** logged `finish b05 compare` at01:18:47 and
`start b06 extract` at01:18:48, and was still RUNNING at01:19:37.
The batch has82 comparisons and410 metric targets. Fresh checks find all
415/420/415/400/400/410 targets nonempty across batches0–5:2460 files over
the first120 loci. The remaining180 loci are still being processed; these
file-presence checks do not extend the independent pilot20 numerical/source
acceptance or replace the final full300 audit.

Batch5 phase wall times were extraction1m46s, gap QC13m47s,
windows22m07s and comparison20m07s, totaling57m47s. Its first actual comparison
rule started01:03:33, giving4m53s planning and15m14s rule execution.
The accepted first80 IS outputs and their fresh-directory reuse proof remain
available for the final workflow; all remaining full300 gates still apply.

### Next60 insulation launched after scoped review — 2026-10-30 02:02 (+08)

The next independent IS group is exactly L00080–L00139,183 scored/identity
pairs and366 samples, disjoint from the accepted first80 group. Its balanced
source writers finished in b04/b05/b06 extraction at23:27:37,00:22:46 and
01:20:27. Later gap/window/compare phases read those matrices. This readiness
does not extend the independent upstream numeric acceptance beyond pilot20.
The new operational copy uses `tmp/support_v2_early_is_loci80_139` for private
temporary files and Snakemake metadata; full config/index/pairs are unchanged.

Initial preflight **40756316 FAILED** before any scientific rule: an added
assertion required the completion marker's mtime to follow the balanced file.
Production correctly touches its empty marker after validation, but installed
Snakemake subsequently touches all outputs in declaration order, making the
balanced mtime about1ms newer. The correction removes only this unsupported
cross-file ordering assertion; per-file stability, hashes, marker existence
and actual extraction-finish checks remain. Failed scripts/logs are preserved.

Corrected preflight **40756319 SUCCEEDED**,01:51:54–01:53:04 (70s), on
agent-ARM-35. It verified366 sources/geometries/markers, disjoint selection,
and exactly366 IS +366 merge +1 aggregate steps, without environment creation.
Independent task review passed both spec compliance and quality. Exact script
hashes and evidence are in `early_is_loci80_139/preparation_report.md` and
`review.md` under `results/continuation_20261029/`; preflight receipt SHA256 is
`92ea2d5acbef55574d3fcf0cabe3b03f23e808f3b96d32ff24c70d9814f374fc`.

New job **40756364** was submitted waiting on upstream40751850 success.
The parent first added its success condition to final40751874, preserving
40751856 and40755980, and verified all three dependencies while the new job
was still WAITING. Only then was40756364 released to already successful pilot
audit40751786. It started02:01:32 and was RUNNING at02:02, alongside40751850.
Final40751874 remains WAITING on the full audit and both IS jobs. Actual
scheduler evidence is `early_is_loci80_139/scheduler_handoff.txt`; original
queued-script dependency headers are historical, not current scheduler state.

At02:02 the main job was in b06 compare (263/1620 steps); its windows phase
finished01:54:31. Full upstream completion remains120 loci/2460 nonempty
metric targets, with180 loci remaining. New60-locus IS output acceptance,
full300 sources/metrics, background, downstream detectors, six score tables,
both PNG/PDF curve types and final interpretation are still pending.

### Next60 IS accepted and upstream reaches140 loci — 2026-10-30 02:19 (+08)

**40756364 SUCCEEDED**,02:01:32–02:16:53 (15m21s), on agent-ARM-09,
with all733 steps finished. The output audit passed all366 samples:
366 ten-distance manifests,3660 distinct per-sample bedGraphs and366 merged
tables, each2560 unique chr1/4096-bp keys, totaling936960 rows. Merged values
and NA positions match the original bedGraphs;303780 NA values are preserved.
The source/config/code/selector snapshot still matches the accepted preflight.
`early_is_loci80_139/run.success.json` binds the actual DAG and output audit;
its SHA256 is `276bb2ee83aeb18eb429a1d5cceaa00f3aba698f46fc667c8646699f1e316672`,
and `outputs.audit.json` SHA256 is
`09c769365889925e4fedba956b0d191f045bc2b1a994a04811083a94449e0e07`.

Together with the disjoint accepted first80 group, scoped IS acceptance now
covers140 loci,433 comparisons,866 samples and2216960 rows. No additional
reuse test is claimed for the new group; first80's independent reuse evidence
remains40755996, and the actual full downstream workflow is still pending.
This IS output acceptance does not extend upstream numerical/source acceptance
beyond the separately audited pilot20.

Main job **40751850** finished b06 compare at02:16:21 and immediately started
b07 extract. Fresh file-presence checks found no missing or empty targets in
batches0–6:415/420/415/400/400/410/405, totaling2865 across140 loci.
Batch6 took57m33s: extraction1m39s, a1s phase transition, gap QC13m24s,
windows20m39s and compare21m50s. Comparison's first actual rule was01:59:20,
giving4m49s planning and17m01s rule execution.

At02:18:51,40751850 remained RUNNING, while full audit40751856 and final
job40751874 were WAITING. The final dependency still requires40751856,
40755980 and40756364 success; the latter two are now satisfied. Remaining160
loci, full300 input/metric acceptance, background, KNN/Meltron/candidate unions,
six tables, two PNG/PDF curve types and final interpretation remain outstanding.

### Ready20 IS launched with four final dependencies — 2026-10-30 02:53 (+08)

The next explicit IS group is L00140–L00159,61 comparisons/122 samples,
whose balanced extraction finished in b07 at02:18:18. It is disjoint from
both accepted groups. A narrow copy in `early_is_loci140_159` retains the
accepted source/selector/output guards and uses private
`tmp/support_v2_early_is_loci140_159` state. Both prior successful receipts
are checked against their actual selections and included in provenance.

Compute preflight **40756595 SUCCEEDED**,02:41:22–02:42:21 (59s),
agent-ARM-35:122 source hashes/geometries/markers, exact61 class-pair counts
and only122 IS +122 merge +1 aggregate =245 steps. Independent spec and
quality review approved the exact current scripts, with no findings.
Receipt SHA256 is
`5957c4c7c9c04f8019388e1180291ba7ee6eddd87b214961efb300406df49d81`.
Reports, diffs and receipts are under `results/continuation_20261029/early_is_loci140_159/`.

New job **40756662** was submitted WAITING on upstream40751850 success.
The parent added its success condition to final40751874 while preserving
40751856/40755980/40756364, verified the actual four-condition dependency
and the new job's WAITING state, then released it to successful pilot40751786.
It started02:52:03 and was RUNNING at02:52:37. Actual source checks passed;
scientific output acceptance remains pending. The final job remains WAITING.
`early_is_loci140_159/scheduler_handoff.txt` records the handoff, with current
scheduler dependencies taking precedence over historical queued headers.

Main40751850 finished b07 windows at02:52:18 and entered comparison.
The accepted IS scope remains140 loci/866 samples; this new20-locus group
must pass its own actual output audit. Upstream completed metric-file scope
also remains140 loci until b07 comparison finishes; independent numerical
acceptance remains pilot20 only, with full300 gates unchanged.

### Ready20 IS accepted; combined IS scope160 loci — 2026-10-30 02:59 (+08)

**40756662 SUCCEEDED**,02:52:03–02:57:33 (5m30s), agent-ARM-09,
with all245 steps complete. Actual output audit passed122 samples,
122 ten-distance manifests,1220 distinct per-sample bedGraphs and122 merged
tables. Each table has2560 unique aligned chr1/4096-bp keys:312320 rows total.
Merged values and NA positions match the original bedGraphs, preserving101260
NA values; the final source/config/code/selector snapshot matches preflight.
Run-receipt SHA256 is
`452ace03b3fc368bc4dc9c98a780cf29d39697e9a9b875b96a1e29ba1ad847db`;
output-audit SHA256 is
`8ca3b366811031b1df4f179b52afdb35c04f1255a8ae6edd3d2861e294907b3e`.
Receipt bindings and actual file hashes were checked, alongside terminal
scheduler evidence in `early_is_loci140_159/scheduler_completion.txt`.

The three disjoint accepted IS groups cover160 loci,494 comparisons,
988 samples and2529280 rows. Full upstream metric-file completion remains
140 loci/2865 files: at02:59:11 main40751850 was RUNNING in b07 comparison,
with222/1620 steps observed. Its first actual comparison rule was02:57:06,
after4m48s planning. Independent upstream numeric/source acceptance still
covers pilot20 only. IS acceptance does not substitute for that full300 gate.

Final40751874 remains WAITING with all four success conditions preserved:
40751856,40755980,40756364,40756662. All three IS conditions are now satisfied;
full audit40751856 still waits for the complete main job. Remaining upstream,
background, KNN/Meltron/candidate unions, six score tables, both PNG/PDF curve
types and final interpretation are outstanding. No new reuse probe is claimed
for the later groups; actual full downstream reuse will be checked in its run.

### Seventh remaining batch completed — 2026-10-30 03:13 (+08)

Main job **40751850** logged `finish b07 compare` at03:11:59 and immediately
started b08 extraction. At03:13:10 the scheduler still reported RUNNING.
A fresh presence check found all batch0–7 targets nonempty:
415/420/415/400/400/410/405/405, totaling3270 metric files across160 loci.
This confirms upstream execution/file presence; independent numerical and
source acceptance still covers pilot20 only, pending full audit40751856.

Batch7 elapsed55m38s, from02:16:21 to03:11:59: extraction1m57s,
gap QC14m07s, windows19m53s, comparison19m41s. Comparison planning took
4m48s before the first actual rule at02:57:06, followed by14m53s execution.
These are observed phase timings, not an end-to-end speedup claim.

The three accepted IS groups remain160 loci/988 samples/2529280 rows.
Full audit40751856 and final40751874 are WAITING; the latter still requires
40751856 plus all three successful IS jobs. The remaining140 upstream loci,
full source/metric audit, background and downstream detection, six score
tables, both PNG/PDF curve types and final interpretation remain outstanding.

### Next ready20 IS launched with five final dependencies — 2026-10-30 03:36 (+08)

The new explicit group L00160–L00179 has61 scored/identity comparisons and122
samples, excluding random_insert. Their b08 extraction writers finished at
03:13:34. Preflight **40756826 SUCCEEDED**,03:27:27–03:28:21 (54s),
agent-ARM-35,2CPU/8GB. It verified all122 stable sources/geometry/markers,
the exact245-step IS-only DAG, and receipt/selection hash bindings for all
three accepted groups. Their988 samples are mutually disjoint and disjoint
from the new group. Independent spec and quality review approved the four
operational files without actionable findings. Evidence is under
`results/continuation_20261029/early_is_loci160_179/`.
Preflight-receipt SHA256:
`79a0c5a1fd420dc7cdd2c86ed6f3cd28cae661a9a9fe730452e8929050d6a07a`.

The parent submitted **40756871** initially WAITING on main40751850, added
its success to final40751874 while preserving40751856/40755980/40756364/
40756662, then verified the actual five-way AND dependency and the new job's
WAITING state before releasing it to successful pilot40751786. The actual
scheduler canonicalized the expression to
`((((40751856=SUCCEEDED)&&(40755980=SUCCEEDED))&&(40756364=SUCCEEDED))&&(40756662=SUCCEEDED))&&(40756871=SUCCEEDED)`.
The new job started03:35:54 with32CPU/64GB and was observed RUNNING;
source revalidation and the exact245-step dry run passed. No scientific
completion is claimed yet. Prior accepted IS scope remains160 loci/988
samples/2529280 rows. Main40751850 continues b08 windows; full upstream
completion remains160 loci/3270 files and independent metric/source
acceptance remains pilot20 only. User dirty files, live upstream scripts,
production code, accepted operational artifacts and workflow locks remain
unchanged. Final full300 audit and all final result requirements still apply.

### Next ready20 IS accepted; combined IS scope180 loci — 2026-10-30 03:42 (+08)

**40756871 SUCCEEDED**,03:35:54–03:41:07 (5m13s), agent-ARM-24,
with all245 steps complete. Actual output audit accepted122 ten-distance
manifests,1220 per-sample bedGraphs and122 merged tables with2560 unique
aligned rows each, totaling312320 rows. All101260 NA positions and numeric
values agree with the source bedGraphs; source/config/code/selector hashes
match the preflight snapshot. The parent checked actual receipt bindings,
output-audit aggregates and authoritative terminal scheduler state.
Run-receipt SHA256:
`dd45083fa81e1a4134e3e60b2c56db0853abec2e309d7f68972d5d141a838576`;
output-audit SHA256:
`677018327d54425081256a188711a844330ce5ebda504767a0e8f9ccabc1e369`.
Evidence: `early_is_loci160_179/{run.success.json,outputs.audit.json,scheduler_completion.txt}`.

The four disjoint accepted groups total180 loci,555 comparisons,1110 samples
and2841600 merged rows. At03:42:25 main40751850 was RUNNING in b08 windows;
complete upstream metrics still cover160 loci/3270 files, with only pilot20
independently accepted numerically. Final40751874 retains all five success
conditions: full300 audit40751856 and the four IS jobs. All four IS conditions
are now satisfied; full audit still waits for the complete main job.
No additional reuse probe is claimed for the later groups; actual full
downstream reuse remains to be checked. Full300 upstream/source acceptance,
background, KNN/Meltron/candidate unions, six score tables, both PNG/PDF curve
types and final interpretation remain outstanding.

### Eighth remaining batch completed — 2026-10-30 04:07 (+08)

Main **40751850** finished b08 comparison at04:06:42, with1620/1620
steps complete, and immediately started b09 extraction. Scheduler state at
04:07:40 remained RUNNING. A fresh file-presence check found all batch0–8
targets nonempty:415/420/415/400/400/410/405/405/405, totaling3675 metrics
across180 loci. Independent numerical/source acceptance is still pilot20;
this presence check does not replace full audit40751856.

Batch8 elapsed54m43s (03:11:59–04:06:42): extraction1m35s, gapQC12m57s,
windows20m47s, comparison19m24s. First actual comparison rule03:51:52
followed4m34s planning; actual comparison execution then took14m50s.
Some completed window jobs logged inability to collect CPU/memory benchmark
statistics. These phase wall times are available from explicit log markers;
complete per-rule CPU/memory measurements must not be claimed without
checking their final availability.

Accepted IS remains180 loci/1110 samples/2841600 rows. Full audit40751856
and final40751874 remain WAITING, preserving the verified five-way success
dependency. Remaining120 upstream loci, full300 audit, backgrounds,
KNN/Meltron/candidate unions, six score tables, both PNG/PDF curve types,
actual image inspection and final interpretation remain outstanding.

### Ready L00180–L00199 IS accepted; cumulative200 loci — 2026-10-30 04:32 (+08)

This explicit group contains63 scored/identity comparisons and126 samples:
20 identity,20 CTCF insertion,20 random deletion and3 CTCF motif-masking
pairs, excluding random_insert. Its b09 extraction writers finished04:08:15.
Preflight **40757115 SUCCEEDED**,04:17:54–04:18:50 (56s),agent-ARM-35,
2CPU/8GB:126 stable sources/markers/geometry, exact253-step IS-only DAG,
and all four accepted selection/receipt bindings passed. Their1110-sample
mutually disjoint union does not overlap the new group. Independent spec and
quality review approved with no actionable findings. New operational output
checks explicitly require1260 distinct resolved bedGraph files across all
samples and322560 total merged rows; existing numeric/NA checks are retained.
Preflight-receipt SHA256:
`02d23fd78943baa52a0d81bc193f9abd7f5e81e5888e91910d338e0ef4622ffb`.

The parent submitted **40757138** initially WAITING on main40751850,
added its success to final40751874 while preserving40751856/40755980/
40756364/40756662/40756871, verified the actual six-way AND and NEWstill
WAITING, then released it to successfulpilot40751786. The verified expression:
`(40757138=SUCCEEDED)&&((40756871=SUCCEEDED)&&((40756662=SUCCEEDED)&&((40756364=SUCCEEDED)&&((40755980=SUCCEEDED)&&(40751856=SUCCEEDED)))))`.
Fresh ARM resource checks supported32CPU/64GB with free128CPU nodes.

**40757138 SUCCEEDED**,04:26:47–04:30:56 (4m09s),agent-ARM-24,
all253 steps complete. Actual audit accepted126 ten-distance manifests,
1260 distinct bedGraphs and126 merged tables×2560 unique aligned rows,
total322560 rows. All104580 NA positions and numeric values match original
bedGraphs, with source/config/code/selector hashes unchanged. The parent
verified actual receipt/hash bindings, aggregate counts and terminal state.
Run-receipt SHA256:
`325ae218e2df44799ff5a66308a2d762e261b4416791482296926877c49b7a09`;
output-audit SHA256:
`cec2c67c6e3d2a16b137b303709758007b29fe3e8dd6cc6abbd9e7c5583f910d`.
All reports, diffs, logs and scheduler handoff/completion evidence are under
`results/continuation_20261029/early_is_loci180_199/`.

Five disjoint accepted IS groups total200 loci,618 comparisons,1236 samples
and3164160 rows. At04:32:16 main40751850 remained RUNNING in b09 windows
(gapQC finished04:21:50). Complete upstream files remain180 loci/3675
metrics; independent numerical/source acceptance remains pilot20. All five
IS success conditions are met, but full audit40751856 and final40751874 are
WAITING. Later groups' reuse still requires the actual full downstream check.
Remaining120 upstream loci, full300 audit, background, KNN/Meltron/candidate
unions, six tables, both PNG/PDF curve types, image inspection and final
interpretation remain outstanding. Production code, accepted artifacts,
live upstream script, user dirty files and workflow locks were preserved.

### Upstream reaches200 loci; remaining IS batching — 2026-10-30 05:09 (+08)

Main **40751850** finished b09 comparison at05:03:00, with1660/1660
steps complete, and started b10 extraction. A fresh file-presence check found
all targets in batches0–9 nonempty:415/420/415/400/400/410/405/405/405/415,
totaling4090 files across200 loci. The remaining100 loci are still being
processed. Independent upstream numerical/source acceptance remains pilot20;
these presence checks do not replace full300 audit40751856.

Batch9 ran04:06:42–05:03:00,56m18s: extraction1m33s, gap QC13m35s,
windows20m37s and comparison20m33s. The first actual comparison rule began
04:47:46, separating5m19s planning from15m14s execution. These are observed
phase wall times, not a controlled whole-pipeline speedup measurement. The
previously recorded gaps in per-rule CPU/memory statistics still apply.

At05:09:05 the main job was RUNNING in b10 gap QC (extraction finished
05:04:40);40751856 and40751874 were WAITING. Final40751874 still requires
success of40751856 and all five accepted IS jobs:
40755980/40756364/40756662/40756871/40757138. Accepted IS scope remains
200 loci/1236 samples/3164160 rows, independent of the upstream file count.

For the remaining IS work, prefer two larger explicit groups to reduce
repeated preparation/review/scheduler overhead: L00200–L00239 after both
b10 and b11 extraction writers actually finish, then L00240–L00299 after
b12–b14 extraction writers finish. No future group has been prepared or
launched at this milestone. Re-enumerate actual inputs when ready, preserve
all prior receipt/selection bindings and disjointness checks, use private
workflow state, and require compute preflight, independent review and a
verified final-job success dependency before release. Scientific scope,
algorithms and thresholds are unchanged; the main upstream job is unchanged.

Full300 sources/6130 metrics, background, KNN/Meltron/candidate unions,
six score tables, both PNG/PDF curve types, actual figure inspection and
final interpretation/requirement audit remain outstanding. Implementation
completion is distinct from completion of the benchmark execution plan.

### Final acceptance evidence inventory prepared — 2026-10-30 05:39 (+08)

A read-only requirement inventory maps the original tasks/steps, global
constraints and review focus to scoped evidence and final checks. It is
saved as `results/continuation_20261029/final_requirements_inventory.md`
with `final_requirements_inventory_report.md`; this is preparation, not
acceptance of the unfinished run. Existing green tests do not prove old
test-first history, and historical numerical outputs do not accept support_v2.

Parent source inspection confirmed that the queued downstream workflow
already validates each background before KNN through the production
`validate_knn_background` rule. Its five actual receipts will be at
`support_v2/runs/window_scales/r4096/{scale}/audits/knn_background.json`.
Final acceptance must collect those receipts, check expected row totals
14700/7200/4500/3300/2400 and compare written fixed columns with the300
random_insert source tables. Existing receipts record geometry/counts/paths,
not background-to-source content hashes; any claimed persistent hash binding
must be recorded separately. No background implementation is missing.

Final closure also requires the full1852-sample IS selection/output union
and current reuse evidence, actual inspection of both corrected PNGs,
campaign/phase timing with profiling gaps disclosed, fixed model/config
provenance, accurate whole-feature source attribution, and final README
results/limitations. The queued final score/figure auditor does not itself
prove all of these. No scientific code, running job or accepted artifact
was changed while preparing this inventory.

### Source containment and branch attribution checked — 2026-10-30 05:52 (+08)

Read-only Git evidence is saved in
`results/continuation_20261029/source_containment_audit_20261030.json`
(SHA256 `b7d6d9cba944ba68fffa8d299498397487929c2aa77c311b878cb0ae67036b81`).
At HEAD `b576c02`, production paths `Snakefile`, `rules/` and `scripts/`
have no working-tree changes and no diff from either continuation baseline
`8aa34de` or plan-introduction commit `62b9bf9`.

The plan was first committed in `62b9bf9`, which also fixes generic
`compute_oe_matrix.parse_chrom_from_balanced_path`: the chromosome is the
last double-underscore field, preserving the full preceding sample ID.
This is the only production-file difference between initial Akita commit
`6b4bde0` and the current HEAD. The initial integration already contained
passthrough/config support; staged-TAD work was inherited before it.
Current master also has independent later boundary/heatmap work. Therefore
master-to-HEAD differences include divergent history, not just new Akita
changes; their recorded common ancestor is
`a39b4402bf602cdc4f001ebbd823623a3f6d4801`.

The corrected benchmark exercises integer counts on this feature snapshot.
This evidence neither validates the historical raw-log2 passthrough for
corrected inputs nor establishes results on a later master snapshot.
Recheck final HEAD and production working-tree status at final closure.
No code, job, lock or scientific output was changed by this attribution audit.

### Upstream reaches220 loci — 2026-10-30 06:00 (+08)

Main **40751850** completed b10 comparison at05:59:36,1680/1680 steps,
and entered b11 extraction. Fresh checks found all targets across batches0–10
nonempty:415/420/415/400/400/410/405/405/405/415/420, totaling4510 files
over220 loci. The remaining80 loci are still being processed. Full upstream
numerical/source acceptance is still pending; independent acceptance remains
pilot20 only until40751856 verifies all6130 metrics and2452 actual inputs.

Batch10 ran05:03:00–05:59:36,56m36s: extraction1m40s, gap QC13m56s,
windows20m56s and comparison20m04s. Its first actual comparison rule began
05:44:28, giving4m56s planning and15m08s execution. Phase wall times are
available; previously recorded per-rule CPU/memory sampling gaps remain.

At06:00:01 the main job was RUNNING. Accepted IS scope remains200 loci,
1236 samples and3164160 rows. The next40-locus group must wait for b11
extraction to actually finish before its input/preflight/review steps.
Full300 acceptance, background, downstream detection, six tables, both
PNG/PDF curve types, actual image inspection and final interpretation remain
outstanding. The prepared requirement inventory and source-attribution audit
will support final closure; neither is a full benchmark completion receipt.

### Ready L00200–L00239 IS launched — 2026-10-30 06:23 (+08)

b10/b11 extraction finished05:04:40/06:01:16. The exact new group has40loci,
124 comparisons and248 samples (40identity,40CTCF insertion,40random deletion,
4motif-masking pairs), disjoint from all five accepted groups/1236samples.
Preflight **40761009 SUCCEEDED**,06:07:09–06:08:07 (58s timestamp interval;
scheduler execution57s),agent-ARM-35,2CPU/8GB. It verified248 source hashes,
stable metadata, completion markers and geometry, both readiness lines,
37 provenance entries and the497-step IS-only DAG. Independent preparation
review reports SpecPASS/QualityAPPROVED, no actionable findings.
Preflight-receipt SHA256:
`bbf306cf081345ae66a8e615289d22eef0b5fabf979f5a8df175aa379229bee4`.

Parent rechecked the four sealed files and35 prior artifacts unchanged,
all4510 existing metric targets nonempty, clean production paths and preserved
user edits. Fresh ARM resources supported32CPU/64GB. New **40761095** was
submitted WAITING on main40751850; the final job's existing six success
conditions were preserved and the new condition added. Parent verified the
actual seven-way AND and NEWstillWAITING before releasing to successful
pilot40751786. The final expression is:
`(40761095=SUCCEEDED)&&((((((40751856=SUCCEEDED)&&(40755980=SUCCEEDED))&&(40756364=SUCCEEDED))&&(40756662=SUCCEEDED))&&(40756871=SUCCEEDED))&&(40757138=SUCCEEDED))`.
**40761095 started06:22:26**, observedRUNNING at06:23:00. Actual science and
248-manifest/2480-bedGraph/634880-row output acceptance remain pending.
All launch, resource, review and dependency evidence is in
`results/continuation_20261029/early_is_loci200_239/`.
Main40751850 remainedRUNNING in b11 windows,564/1280steps. Accepted IS remains
200loci/1236samples/3164160rows; upstream numerical acceptance remainspilot20.

### Model configuration and metadata inspection — 2026-10-30 06:24 (+08)

Administrative inspection verified all1226 original simulation sidecars
(2452 recovered arms) against their exact hashes in the accepted recovery
receipt. Every sidecar records HFF,chr1,4096bp,1048576bp,pseudo-coordinates
starting0 and the correct perturbation. Source inspection confirms the batch
CLI offers no weight/target override, defaults to model_best_v1.h5/HFF,
HFF selects track0, and both arms use2×2 block means.

The current model file is6694752bytes with SHA256
`673966e1f27c3fcd4cb27746dc07c05e135f07938e3672d6ab2dc4a29ac78b75`.
Original sidecars record no weight path/digest. Current filename,mtime,
defaults and hash do not establish the historical checkpoint's byte identity
or download provenance. No fresh inference was run or claimed.
Evidence: `results/continuation_20261029/model_configuration_provenance_20261030.json`,
SHA256 `f1e0a010aff35b2bdd39b11fd373800e6813d71fcc5bc569b1ad2a0fdc0943dd`.
This closes the source/metadata inspection with an explicit provenance
limitation; it does not independently remeasure model loading or full300.

### L00200–L00239 IS accepted; cumulative240 loci — 2026-10-30 06:33 (+08)

**40761095 SUCCEEDED**,06:22:26–06:30:32,486seconds(8m06s timestamp
interval; scheduler execution485s),agent-ARM-27,32CPU/64GB,exit0.
All497 steps completed. Compute audit accepted248 ten-distance manifests,
2480 globally distinct bedGraphs and248 merged tables×2560 unique aligned
rows=634880 rows. All205840 NA positions and numeric values are preserved;
all selected source/config/code/selector bindings remained unchanged.

Parent freshly checked scheduler terminal status and all receipt bindings,
248 current manifest hashes,248 merged hashes,2480 bedGraph hashes,
248 source hashes/metadata and37 provenance hashes. Evidence is in
`results/continuation_20261029/early_is_loci200_239/parent_acceptance.json`
and `scheduler_completion.txt`.
Run-receipt SHA256:
`66b4ef607b209e47aa5b7928f5c25b6da2d5a6c35855bdac7c8849f3185bfd8b`;
output-audit SHA256:
`feefb41233474e5797843a837c0e2a77b01f5fec14fc67537e9ff1a94cd794ef`.

Six disjoint IS groups now cover240loci,742comparisons,1484samples and
3799040rows. Remaining IS scope is L00240–L00299; preparation waits for
b12–b14 extraction writers to finish. Later groups' actual final-workdir
reuse remains to be checked. At06:31:39 main40751850 was stillRUNNING in
b11windows; fullaudit40751856 and final40751874 remainedWAITING with
the verified seven-way AND. Completed upstream remains220loci/4510files,
independent upstream source/numerical acceptance stillpilot20 only.
No full300/background/detector/table/figure completion is claimed.

### Upstream reaches240 loci — 2026-10-30 06:55 (+08)

Main **40751850** finished b11 comparison at06:53:29,1600/1600steps,
and immediately started b12 extraction. Parent checked every b00–b11 target:
all4910 files are nonempty (previous4510 plus400 in b11), covering240loci.
Remaining upstream scope is60loci/1220metric files across b12–b14. Independent
source/numerical acceptance remains pilot20 until the full300 audit succeeds.

Batch11 ran05:59:36–06:53:29,3233s(53m53s):
extraction100s(1m40),gapQC762s(12m42),windows1256s(20m56),
comparison1115s(18m35). First actual comparison rule began06:39:26,
so comparison planning was272s(4m32) and execution843s(14m03).
Boundaries are recorded in the unchanged main log. CPU/memory sampling
limitations previously recorded remain; these are phase wall times.

At06:55:09 main40751850 wasRUNNING, fullaudit40751856 and final40751874
WAITING, with all seven final success dependencies preserved. Accepted IS is
also240loci/1484samples/3799040rows; this is separate from upstream acceptance.
Prepare final L00240–L00299 IS only after b12–b14 extraction writers finish.
Full background/detector/table/curve output acceptance and actual image
inspection remain outstanding; the goal is active.

### Supplemental background/source audit prepared — 2026-10-30 07:02 (+08)

The final requirement inventory calls for current background/source equality
and byte provenance in addition to the existing builder and production
validator. New ignored operational files live only in
`results/continuation_20261029/background_source_acceptance/`:
`audit.py`,`test_audit.py`,`verify.dsub`,`run.dsub`. No production
implementation, science, existing job or accepted artifact was changed.
This is preparation, not acceptance of the unfinished backgrounds.

The read-only checker requires the actual full300 metrics receipt, derives
all300 null comparisons from the complete2452-sample/1226-pair cohort,
and checks five production receipts plus all1500 source metric tables.
It requires49/24/15/11/8 windows per comparison and total background rows
14700/7200/4500/3300/2400, exact20-column identity/coordinate coverage,
numerical equality at rtol=atol=1e-12, identical NA positions and k2000
finite-row floor. It hashes the parsed bytes, rechecks inputs before sealing,
enforces support_v2 path containment and refuses to overwrite a success
receipt. IS/detectors/tables/figures/manual review remain separate checks.

Initial focused verification40761207 SUCCEEDED,06:48:08–06:50:21:
27tests passed with3 fixture slice warnings. After that job was terminal,
self-review added explicit resolved-path containment and a symlink-retarget
test; copying the normalized frame resolved those warnings. Parent authorized
one focused replacement verification after a fresh resource check.
**40761218 SUCCEEDED**,06:52:15–06:54:48 (153s timestamp interval,
scheduler execution152s),agent-ARM-10,2CPU/8GB,exit0:
**28tests passed in145.31s without warnings**. First-run evidence is retained.

Independent review: SpecPASS/QualityAPPROVED, no actionable findings.
It compared the grid rule to production `sliding_window.py` and actual
L00000 random_insert terminal rows at all five scales, confirming legitimate
tails and rejection of fractional coordinates/IDs before casting. Parent
checked the actual terminal job and all four current source seals. Review,
report,diff,resource/job evidence and test receipts are saved in the OPS
directory. Source hashes:

- audit.py: `1bda340aed48af5d72fcfb668e9fa3491d678c1020c9f7e8c549a81e2e89cd3e`
- test_audit.py: `b9a8da69851c924f0e020a65341dd28f32d1e07d44abd8a0db8e207e0aefbbc0`
- verify.dsub: `4745423152f2666cbb39a41e8bf70610e921c762fb1c4261dfae31aeaf1e41b2`
- run.dsub: `76cf7e265c34628e3130607d4d4f684e453e1270ab4f9a9e81103a3a04abf829`

The real audit remains **unsubmitted**, with no
`background_source.success.json`. After actual full300/final outputs exist,
the parent must freshly check inputs/resources/seals, submit the prepared
descriptor (dependency40751874 success), inspect its actual receipt and
recheck current hashes before making a lasting provenance claim. Synthetic
full300 fixtures under `OPS/pytest_tmp/` are tests, not scientific evidence.

### Full IS evidence collector prepared — 2026-10-30 07:32 (+08)

New ignored `results/continuation_20261029/is_full_acceptance/` contains a
fixed collector, focused tests and two Donau descriptors. No existing
production/scientific file, accepted receipt, live job, lock or user edit
was changed. This preparation closes an acceptance-tool gap, not the
unfinished full IS requirement.

The collector requires the actual passed full300 final receipt, binds its
current config/index/pairs, and checks exactly seven disjoint group scopes:
500/366/122/122/126/248/368 samples,1852 total across926 pairs/300 loci.
It binds each run to its selection/selector/DAG/output audit and current
manifests,merged files,18520 globally distinct bedGraphs,balanced sources
and recorded provenance. Expected accepted rows total4741120; recorded NA
counts are validated and summed without assuming a fixed value. Older
receipt schemas remain supported. The sealed group audit plus unchanged
bytes establishes reuse of its numerical evidence; it does not establish
which rules Snakemake actually skipped or recomputed.

The already verified background ByteLedger is reused unchanged and pinned
by digest. Parsed bytes are hashed and rechecked before exclusive success
publication. **40761331 SUCCEEDED**,07:22:12–07:23:41 (+08),89s,
agent-ARM-10,2CPU/8GB,peak294MB,exit0: **28 tests passed in47.78s**,
without warnings. Synthetic full1852 fixtures existed only in compute-local
temporary storage. Parent independently checked the terminal state, log
and five current source seals. Independent SpecPASS/QualityAPPROVED,
no actionable findings; review also checked old schemas, real numerical
audit writers, manifest resolution and final writer compatibility. Report,
diff,review,scheduler/log/XML and seals are retained in the OPS directory.

- audit.py: `11b2ec71e355ae9c858a37114970ce3221a0479358e1ebace3c1b8cedd6aad40`
- test_audit.py: `bdf7518042ccc52c36f0f91f76f3ed7bc5d8287bfed0ed9adec701cae82fdefa`
- verify.dsub: `74a0e8d1300c2161c5de84e151bd02ab92ab6c762a8116be0e672048e602dee2`
- run.dsub: `e02b57f651aa05ca658928933c312ccb9ccfe91981aded33dd14d7c15e7f8b38`
- reused helper: `1bda340aed48af5d72fcfb668e9fa3491d678c1020c9f7e8c549a81e2e89cd3e`

Parent resolved the review's cross-task scope: the final60 directory,
real IS success and actual final receipt are absent; the real audit remains
unsubmitted with prepared dependency40751874 success. After actual final
outputs, freshly check scheduler terminal states,inputs/resources/seals,
run the collector and inspect its receipt/current hashes. Inspect the final
execution log separately for actual reuse. Upstream/background/detector/
table/figure/manual acceptance remains separate and pending.

Main40751850 was still RUNNING at07:27:29. Batch12 windows finished at
07:26:20 and comparison began then. Accepted totals remain240 upstream
loci by file presence,20 by independent upstream numerical/source audit,
and240 IS loci/1484 samples. Final60 IS preparation still waits for all
b12–b14 extraction writers to finish.

### Upstream reaches260 loci — 2026-10-30 07:47 (+08)

Main **40751850** completed b12 comparison at07:45:56,1620/1620steps,
then began b13 extraction. Parent checked every target in b00–b12:
all5315 are nonempty (previous4910 plus405), covering260loci.
Remaining upstream scope is40loci/815metric files in b13–b14.
Independent upstream numerical/source acceptance still covers only20loci;
the full300 audit remains required.

Batch12 ran06:53:29–07:45:56,3147s(52m27s): extraction96s(1m36),
gapQC784s(13m04),windows1091s(18m11),comparison1176s(19m36).
First actual comparison rule began07:31:05, giving285s(4m45) planning
and891s(14m51) execution. These are log-derived phase wall times, with
the previously documented CPU/memory sampling limits unchanged.

At07:46:55 actual scheduler state was mainRUNNING, fullaudit40751856
and final40751874 WAITING; all seven final success dependencies remain.
IS acceptance is separately240loci/1484samples/3799040rows. Final60 IS
preparation still waits for all b12–b14 extraction writers to finish.
B13 extraction subsequently finished at07:47:31 (95s), then entered gap QC;
b14 extraction has not yet occurred.
No job was restarted or changed, and the user working-tree edits remain.

## Verified inputs and upstream computation (historical version)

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
- Full downstream job **40738806** ran on agent-ARM-42 from 09:06:06 to
  15:21:10 (+08), then FAILED after 22504 seconds at 4631/13831 steps.
  All 4630 KNN TSV files are present; CWorld's empty boundary summaries
  caused insulation jobs to fail. The final audit of 4630 Meltron files,
  926 candidate unions and six score tables has not run.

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
- Dependent job **40739299** (`40738806=SUCCEEDED`) failed with its dependency
  unsatisfied. It did not validate the final tables or render the final curves;
  a replacement must depend on the repaired full workflow's success.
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

## Empty-boundary failure and recovery in progress

At 15:21 (+08), the full job was terminal, so no live workflow needs to be
stopped or unlocked. CWorld `matrix2insulation.pl` had computed insulation
but called `listStats` with an empty boundary-strength list before writing
the bedGraph. This is distinct from the earlier `TMPDIR` environment error.
Two confirmed examples are L00131 CTCF-insertion control at 278528 bp and
L00010 identity perturbation at 307200 bp; both loci have `n_frac=0`.

The benchmark-only compatibility fix is being tested with the unchanged
vendor algorithm. Empty boundary-summary statistics are undefined and can
be reported as NA while preserving the calculated insulation and delta;
other invalid inputs must still fail. The repair does not change the cohort,
ten configured distances, thresholds, or main workflow/vendor files.

Independent KNN audit/scoring job **40747401** was submitted after all
4630 KNN outputs were present. It writes to `results/scores300_knn_only/`;
the final `results/scores300/` still requires candidate unions. An initial
extra audit job, **40747391**, failed on an incorrect assumption that all
five identity empirical P-values must equal 1 exactly. Actual identity SSIM
and NCC metrics have floating-point deviations around 1, and their KNN
P-values can be below 1. The revised audit checks valid finite P-values and
records each metric's observed identity range and P<0.05 counts; it does not
alter those values or assert a favorable benchmark result.

### Full KNN measurements accepted

Job **40747401 SUCCEEDED**, 15:31:37–15:36:27 (+08), elapsed 290 seconds.
`knn_input_audit.json` confirms 4630 readable, complete KNN files and finite
P-values for all five metrics. All 1500 identity files contain zero P<0.05
windows for every metric. MSE/Spearman/TW identity P-values are exactly 1;
the overall minimum SSIM/NCC P-values are 0.979010 and 0.962519, respectively.

`results/scores300_knn_only/` has the four window tables; its 390-row table 3
covers all 75 scored class/scale/metric cells without losing any window.
`knn_score_audit.json` passed. Both PNG/PDF curves rendered, and the new KNN
MSE enrichment PNG was visually inspected. At w25, P<0.01 hit fractions are
32/32 (CTCF deletion), 595/655 (CTCF insertion), and 74/102 (random deletion),
versus 0.238/0.304/0.453 in the respective P>=0.5 bins. Low empirical P-values
are enriched for truth overlap; this is neither final-union precision nor
posterior-FDR validation. Larger windows have higher baseline overlap.

These completed window/KNN results leave insulation, Meltron, candidate-union
scoring and final combined acceptance outstanding.

### Compatibility repair verification

- Focused compute RED job **40747390**: four expected empty-summary failures
  and six passing controls. GREEN job **40747397**: all **11 tests passed**,
  including invalid no-signal input rejection and unchanged error/exit paths.
- Full-scale job **40747404** produced ten-distance manifests for both actual
  failing samples and L00000, with 30 bedGraphs of 256 bins each. At all ten
  distances, the successful pilot's insulation and delta data matched the
  original vendor output exactly. Evidence:
  `results/continuation_20261029/empty_boundary_fullscale_ys2c05qu/summary.json`.
- Job 40747404 subsequently failed during test collection because the benchmark
  venv does not include Snakemake. Follow-up job **40747410** used the installed
  Snakemake environment: **140 tests passed, one failed**. The sole failure is
  the unchanged `test/cworld_is/test_snakemake_conda_prefix.py` fixture lacking
  `runtime_paths`, which the installed `Env` constructor requires. Its HEAD
  and working-tree blob hashes are both
  `48e394406edf2fa7913f7ce6fac7d6ca7b051540`. Neither overall job is described
  as green; no main test/vendor code was changed for this benchmark repair.
- Restore preflight **40747411 SUCCEEDED**: pending work is 1852 insulation
  jobs, 1852 merges, 4630 Meltron jobs, 926 candidate unions and one aggregate
  target (9261 steps). All 4630 KNN outputs are reused. No live workflow lock
  was deleted. The full launcher now explicitly sets `TMPDIR=/tmp`, matching
  the environment fix already verified in acceptance jobs.

Independent repair review: spec compliant and quality approved, no Critical
or Important findings. The existing Snakemake fixture/API incompatibility is
recorded as a Minor limitation for later main-project test maintenance.
Full cohort outputs and final acceptance remain pending after this scoped gate.

Repair and measured KNN documentation committed as **78f462d**. At the
2026-10-29 15:49 (+08) check, new full job **40747417** was **RUNNING**
(started 15:48:43); new final-report job **40747418** was **WAITING** on
`40747417=SUCCEEDED`. Their logs are `40747417.full.log` and
`40747418.report.log` under `results/continuation_20261029/`. These live states
are not completion evidence. Continue monitoring these exact handles, inspect
the six final tables/acceptance receipt and both exported curves after success,
then record final cohort results and elapsed time. The active benchmark remains
unfinished until those outputs are accepted.
