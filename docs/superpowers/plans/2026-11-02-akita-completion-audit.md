# Akita benchmark completion audit — 2026-11-02

Scope: the amended 2026-10-22 plan, its eight tasks, global constraints and
five review focuses, on `feature/akita-perturbation-benchmark`. This audit
accepts current behavior and actual artifacts; it does not reconstruct
unrecorded historical actions. **All deliverable acceptance gates passed. The five closure documents are
recorded together in this revision. Historical limits remain explicit below.**

Paths below are relative to the feature worktree. `A=akita_perturb`,
`V=A/results/support_v2`, `R=V/reports`,
`C=A/results/continuation_20261029`, `N=A/results/continuation_20261102`.
The [results report](2026-11-02-akita-final-results.md) gives measured results
and limitations. Old non-versioned scientific results are not acceptance
evidence for the corrected inputs.

## Required deliverables

| Plan requirement | Current evidence | Verdict |
|---|---|---|
| T1 S3: integer, symmetric, nonnegative count reconstruction; excluded diagonal band; no empty rows; count-domain cool writer | `R/counts_geometry_audit.json`: all 2452 inputs pass support, geometry and hictk checks; unsupported pixels remain zero. `A/scripts/reconstruct_counts.py` and current reconstruction tests implement rounding and support handling. | Passed |
| T1 S5 / RF1: named pilot raw Pearson ≥ 0.85 after reconstruction/ICE/OE | `R/roundtrip_acceptance.json`: raw 0.9141859790, detrended 0.9389370458, delta 0.9692673403. The original 1,000,000 bp pilot's partial-bin/ICE masking limitation is retained separately from full-cohort geometry. | Passed |
| T2 S3/S4b: actual selected loci, perturbation identities, count-domain samples and reuse contract | `V/index.tsv`, `V/recovery_receipt.json`, count audit: 300 loci, 1226 comparisons, 2452 arms. Source sidecars agree with recovered sample/arm identities. Model/FASTA/control reuse is implementation/test evidence, not a newly measured full-run loading count. | Passed within stated provenance limits |
| T2 S5 and T5 S1: real output validity | All 2452 current cool files passed hictk, counts, geometry and support checks in successful recovery job 40749020. This is stronger output coverage than the old three-locus example, without asserting that exact historical command ran. | Passed |
| T3 S3: generated manifest/pairs/config and five scales | Versioned `V/manifest_bench.tsv`, `V/config/bench.yaml`, `V/config/bench_pairs.yaml`; compute preflight 40749026 and current final input hashes. Exact 1226-pair batch coverage is separately audited. | Passed |
| T4 S1: usable runner, chr1 targets, cores ≥ 2, rerun-incomplete and safe locks | `A/scripts/run_bench.py`, versioned launchers and actual compute logs. Private manifests isolate the user's original manifest; no automatic unlock. | Passed |
| T4 S2: corrected 20-locus pilot | Jobs 40749036 and 40751786; `R/pilot20_metrics_audit.json`: 20 loci, 166 samples, 83 comparisons, 415 metric files over five scales, current input hashes and finite/coordinate checks. | Passed |
| T4 S3 and T5 S3: measured throughput with honest timing | `R/pilot20_throughput.tsv`, `R/full300_throughput.tsv`, scheduler start/end records and final report. Pilot 2h49m10s includes shared full-cohort conversion; upstream remainder 13h10m01s; final downstream 35h59m09s. Rule-duration sums are not campaign elapsed time; incomplete resource profiling is disclosed. | Passed |
| T5 S2: all 300 loci and five scales | 40751850 and 40751856 SUCCEEDED; `R/metrics_audit.json`, scope `full300`: 2452 actual input hashes, 1226 comparisons, 6130 metric files. Windows per comparison are 49/24/15/11/8 and total rows are 60074/29424/18390/13486/9808. | Passed |
| T5 S4 / RF3: identity metrics and separate null scoring | Full metrics audit checks finite identity metrics, MSE 0 and TW p=1. Evaluator and score audit keep 300 identity comparisons out of positive recall. No favorable FPR is required as an acceptance condition. | Passed |
| T6 S1–S2: affected-region truth, exact thresholds and empty-truth inclusion | `R/truth_audit.json`: 626 files, 1572 regions, 21 empty files; source/parameter/file hashes. min_effect 0.02, relative quantile 0.90, truth padding 2 bins; evaluation padding is separately 50 kb. | Passed |
| T6 S3/S3b/S4: five complete random-insertion backgrounds, excluded from scoring, k=2000 | Five production receipts under `V/runs/window_scales/r4096/*/audits/knn_background.json` exist from final execution. Supplemental job 40787096 SUCCEEDED; `C/background_source_acceptance/background_source.success.json` passes exact equality to all 1500 source tables, row totals 14700/7200/4500/3300/2400 and current byte binding. | Passed |
| T7 extension: full ten-distance IS, exact NA/numeric/source/geometry coverage | Six earlier accepted groups cover 1484 samples; final 40751874 actually scheduled 368 IS jobs and 368 merges for the last 60 loci. Post-final job 40787146 SUCCEEDED and its `N/is_final_acceptance/is_final.success.json` accepts the exact union of 1852 samples / 926 pairs / 300 loci, 18,520 distinct bedGraphs and 4,741,120 merged rows, preserving 1,537,160 NA values. No seventh early run occurred. | Passed |
| T7 extension: full KNN, Meltron and candidate unions | `R/downstream_audit.json`, `full300`: 4630 KNN, 4630 Meltron and 926 unions. All 3217 eligible Meltron intervals match input/map/both directions/merged inventories. KNN p-values are finite in [0,1]; valid empty eligibility is retained. | Passed |
| T7 S3: evaluator definitions, empty cases and class denominators | `A/scripts/evaluate.py`, focused tests and actual `R/score_tables_audit.json`. Precision counts candidate hits; recall counts found truth regions. Actual motif masking has 26 eligible loci, insertion/deletion have 300 each. | Passed |
| T7 S5: four window tables plus final two union tables | `R/score_tables_audit.json` and `R/final_score_audit.json`: six CSV row counts 75/560/390/25/3/1; all expected class/scale/detector/metric cells and denominators. No undefined AUROC coverage case. | Passed |
| T7 curves: effect MSE AUROC and KNN MSE enrichment, PNG/PDF | Final figure manifest and 21 current input/output hash bindings match. Both final PNGs were opened and visually inspected; `N/visual_review.json` records labels, denominators, scale spans, bins, missing-data gap and limitations. PDFs were checked by hash and header/end marker, not separately rasterized. | Passed |
| T8 S1: final reproduction, timings, results and limitations | Updated `A/README.md` and final results report disclose candidate precision/recall, low random-deletion recall, identity limits, HFF/chr1/synthetic/overlap limits, count bridge and missing historical weight digest. | Passed; independent final document review approved |
| T8 S2: current source containment and user data preservation | Production `Snakefile`, `rules/`, `scripts/` diff is empty from continuation baseline 8aa34de to current HEAD and in the working tree. Earlier feature changes are separately attributed below. | Passed; `N/closure_source_snapshot.json` and `N/preservation_precommit.json` |
| T8 S3: final documentation commit | The commit containing this audit includes only the five owned closure documents and the required coauthor trailer; user edits, outputs and private work directories remain preserved. | Recorded in this revision |

## Global constraints and review focuses

| Constraint | Evidence / interpretation |
|---|---|
| New benchmark integration contained in `akita_perturb/` | Continuation production diff from 8aa34de is empty. `C/source_containment_audit_20261030.json` attributes the earlier 62b9bf96 generic sample-name parser correction, 6b4bde0 legacy passthrough/config support and inherited pre-Akita TAD work. No claim that the whole branch equals later master. |
| Fixed model/HFF track and 2×2 mean coarsening | `C/model_configuration_provenance_20261030.json` binds 1226 HFF sidecars / 2452 arms and source defaults (track 0, mean coarsening). Current weight SHA256 is recorded. Original inference lacks a weight digest, so historical checkpoint byte identity is unproved; this cannot be repaired by hashing today's file. |
| 4096 bp bins, five scales and compatible coarse resolutions | Versioned config: TAD [4096,8192,20480], conversion [4096,8192,20480,102400]. Accepted full grid is chr1:0–1048576 with 256 bins for every sample. |
| Count bridge C=1e6, E(d)=1/d, int64 rounding | Reconstruction implementation/tests and recovered-input audit. Unsupported pixels remain zero; supported count normalization is measured through the original and additional fidelity gates. |
| 300 chr1 loci, fixed start/spacing and pseudo-coordinates | Source index and geometry audit: start 2,000,000, spacing 822,434 bp, length 1,048,576 bp, neighbor overlap 226,142 bp. Coverage concerns the selected range, not unselected chromosome ends. |
| Lock preservation, Donau-only science/tests, cores ≥ 2 | Actual recovery/pilot/upstream/final job logs and benchmark launchers. No live workflow lock was removed during closure. Supplemental jobs are read-only and use compute nodes. |
| Required coauthor trailer | Recent implementation/continuation commits contain `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`; the closure commit carries it too. |
| RF2 no empty count rows and RF4 common bin grid | Full 2452-input acceptance plus explicit cross-locus bins regression; not inferred from the pilot alone. |
| RF3 identity is a negative control | Actual six-table audit, identity union 0/300 loci, 0 candidates; top-k forced quotas are not presented as final-pipeline FPR. |
| RF5 hictk thread minimum | README explains minimum 2 threads; actual launchers allocate at least 2. |

## Tests, reviews and historical procedure

- Current implementation evidence: job 40748948, 203 Akita tests passed;
  CWorld 7 passed / 4 explicit real-data opt-ins skipped. Final acceptance
  repair 00eccd6 is covered by job 40753336, 58 tests passed, and independent
  spec/quality rereview. Scientific scripts/jobs have not changed since that
  tested revision during this documentation closure.
- Background source checker: focused job 40761218, 28 tests passed, independent
  review approved; the current sealed checker is used by real job 40787096.
- Post-final IS checker: job 40787131 passed all 26 focused tests in 4.99s;
  actual source seals match before/after/current files. Independent rereview
  approved the three boundary fixes. Real full-data job 40787146 then passed;
  the real receipt, rather than these tests alone, accepts the cohort.
- A broader historical main-project run had 140 passes and one unchanged
  Snakemake fixture failure (`runtime_paths` missing). It is not reported as
  an entirely passing project suite.
- Original T1/T2/T3/T7 RED-first steps and the exact old commit-by-step sequence
  are not all evidenced. Existing green tests establish current behavior,
  not those historical events. The original checkboxes remain an original
  procedure record; this matrix is the current acceptance status.
- Full source review and repair rereview already covered the implementation.
  Final closure documentation review accepted the supplemental evidence and
  fixed reproduction paths without treating earlier partial receipts as full
  acceptance; see `N/documentation_final_review.md`.

## Closure disposition

No required benchmark deliverable remains outstanding. Both supplemental
receipts passed, and current-file rechecks covered 2615 background-related
paths and 25,314 IS-related paths. Independent documentation review approved
the final result interpretation, reproduction paths and requirement mapping.
The precommit check confirms all 11 recorded user-file hashes are unchanged,
production worktree changes are empty and the index was empty before staging
only these five owned documents. Branch and worktree are retained.

No rerun of completed inference, window metrics or detector stages is needed
to satisfy these evidence checks. Queue waiting is not scientific failure or
completion. Wiki delivery is tracked separately from benchmark acceptance.
