# Akita support_v2 results and closure

Scientific run completed 2026-10-31; inspected 2026-11-02. Branch:
`feature/akita-perturbation-benchmark`. Only `akita_perturb/results/support_v2`
is the accepted scientific output root. Earlier non-versioned results lost
prediction-support information and are historical, not final evidence.

Status: scientific run, six-table/curve checks and both supplemental full-cohort
acceptance jobs passed. Final independent documentation review passed; the
original plan’s deliverables are closed by the accompanying documentation
commit. See the [requirement audit](2026-11-02-akita-completion-audit.md) for
the per-task evidence and historical-provenance limits.

## Cohort and outputs

The 300 chr1 loci contain 2452 arm samples and 1226 comparisons:300 CTCF
insertions,26 eligible CTCF motif masks,300 random deletions,300 identity
controls and300 random-insertion background comparisons. `ctcf_delete` is
equal-length N masking, not excision. Only 626 perturbed comparisons enter
positive scoring. Identity adds 300 negative controls; random insertion is
reserved for background. Resolution 4096 bp; window spans 102.4–512kb.

| Output | Accepted run evidence |
|---|---|
| Reconstructed counts |2452; all hictk/support/geometry checks passed,300 identity pairs equal |
| Window metrics |6130 files; full300 source/coordinate/numerical audit passed |
| Background pools |Five scales, all 1500 source tables matched in job 40787096 |
| Insulation |1852 samples, ten distances, 18,520 bedGraphs, 4,741,120 rows accepted |
| KNN / Meltron |4630 files each; exact eligible coverage, finite KNN p-values in[0,1] |
| Meltron intervals |3217 eligible; same inventory in input/map/both directions/merged |
| Candidate unions |926 comparisons, including300 identity controls |
| Six CSV tables |75/560/390/25/3/1 rows respectively |
| Figures |Two types, each PNG/PDF; both final PNGs actually inspected |

Receipts under `support_v2/reports/`: `counts_geometry_audit.json`,
`roundtrip_acceptance.json`, `truth_audit.json`, `metrics_audit.json`,
`downstream_audit.json`, `score_tables_audit.json`, `final_score_audit.json`.
On 2026-11-02 all 21 current hashes bound by the final receipt matched.
The automated receipt intentionally retains `visual_review=pending_parent_inspection`;
the subsequent actual image inspection is recorded separately in
`results/continuation_20261102/visual_review.json` without rewriting history.

## Final candidate performance

Source: `support_v2/scores/candidate_union_scores.csv`. Precision counts
candidate regions that overlap truth; recall counts truth regions found.
The two numerators differ because overlaps are many-to-many. All expected
loci, including empty-truth loci, remain in the cohort.

| Perturbation | Loci | Candidates (hit/miss) | Truth regions found / total | Precision | Recall | F1 |
|---|---:|---:|---:|---:|---:|---:|
| CTCF motif masking |26|11 (11/0)|14/38|1.000|0.368|0.538|
| CTCF insertion |300|181 (179/2)|282/638|0.989|0.442|0.611|
| Random deletion |300|22 (21/1)|45/896|0.955|0.050|0.095|

The final pipeline returns a precise but incomplete subset in this synthetic
benchmark. Random-deletion recall is especially limited: 45 of 896 truth
regions are found. High precision does not establish broad sensitivity.
Identity controls yield 0 candidate regions at 0/300 loci (locus FPR 0), and
TW/KNN have no p<0.05 identity windows. Deterministic identical-input controls
are a diagnostic; they do not establish specificity on independent experiments.

## Window ranking and curves

At w25 (102400 bp), with truth padded 50 kb per side:

| Perturbation | Top-1 MSE precision / recall | TW@0.05 precision / recall | TW flagged / all windows |
|---|---:|---:|---:|
| CTCF motif masking |1.000 /0.921|0.352 /1.000|1274/1274|
| CTCF insertion |0.903 /0.585|0.433 /1.000|14622/14700|
| Random deletion |0.707 /0.340|0.555 /1.000|13608/14700|

TW selects most perturbed windows, giving high recall with limited spatial
precision. Top-k is a forced ranking baseline; its nonzero identity window
rate follows its quota and is not the final pipeline operating point.

The MSE effect-AUROC plot generally shows stronger separation at larger
effects. For w25 motif masking, AUROC is 0.7613 at [0.02,0.10) and 0.9586
at [0.30,infinity). Random deletion has no measured final effect bin; the
plot retains that gap. Loci/windows overlap and no confidence intervals
are estimated, so the plot does not establish independent significance.

At w25, MSE empirical P<0.01 windows overlap padded truth in 36/36 masking,
626/683 insertion and87/115 deletion cases. In the P>=0.5 bin these fractions
are 0.241/0.303/0.442. This is enrichment of affected windows; it is not
posterior FDR calibration. Larger windows have greater baseline overlap,
so higher hit fractions alone do not establish better localization.

Both `effect_auroc_MSE.png` and `knn_MSE_enrichment.png` were opened and
checked for readable labels, correct 300/26/300 denominators, five scale
spans, categorical bins, gaps, legends and stated limits. PDF export hashes
and PDF headers/end markers were checked; PDFs were not separately rasterized.

## Actual execution and time

All times are UTC+08. Scheduler start/end timestamps measure elapsed job
time; per-rule `wall_s` sums in `full300_throughput.tsv` overlap and must not
be read as total campaign duration. Some per-rule CPU/memory samples were
unavailable, so no complete resource profile or controlled speedup is claimed.

| Stage | Job | Start → end | Elapsed |
|---|---|---|---|
| Corrected recovery |40749020|Oct29 17:09:08 →17:18:33|9m25s|
| Corrected pilot, shared full-cohort conversion included |40749036|Oct29 17:24:43 →20:13:53|2h49m10s|
| Remaining upstream batches 1–14 |40751850|Oct29 20:23:30 →Oct30 09:33:31|13h10m01s|
| Full300 metrics audit |40751856|Oct30 09:33:33 →09:49:07|15m34s|
| Final downstream, scoring and export |40751874|Oct30 09:49:08 →Oct31 21:48:17|35h59m09s|

The final job used 32 CPU/64 GB on agent-ARM-27, Snakemake 9.22.0 and Python 3.12.13.
Its recorded peak memory was 2803 MB and mean CPU utilization 204% (roughly two
cores under that scheduler's percentage convention), despite 32 allocated
cores. The elapsed duration therefore does not demonstrate efficient use of
the allocation. Main upstream used 32 CPU/64 GB on agent-ARM-08, peak 3868 MB,
mean CPU utilization 738%; these scheduler summaries do not replace missing
per-rule measurements. No running job was interrupted to optimize this.

The final DAG scheduled 368 IS chrom jobs and 368 merges: the final 60 loci's
outputs were generated there, after the six earlier groups had supplied 1484
samples. No seventh early IS run/preflight occurred. Supplemental acceptance reflects that actual execution; it does not fabricate
an early-run receipt.

## Reproduction and scope

Use `akita_perturb/jobs/support_v2_upstream.sh`, the validated batch configs
and `jobs/support_v2_finish.sh` inside Donau with the existing environments.
The recorded final invocation and full command are in
`results/continuation_20261029/40751874.support_v2_finish.log`. Do not rerun
the completed campaign merely to obtain this report. Existing source hashes,
private working directories and locks must be preserved. Current images and
tables are under `support_v2/scores/`; historical `scores300*` directories
are not substitutes.

The benchmark uses the recorded feature production snapshot. Production
`Snakefile`, `rules/` and `scripts/` have no changes since continuation
baseline 8aa34de. Earlier generic sample parsing in 62b9bf9 and legacy
passthrough support in 6b4bde0 are disclosed in the source-containment audit;
this does not prove behavior on later master or direct raw-log2 passthrough.
The user's original manifest hash still matches; existing user edits remain.

Limits: HFF only; chr1 only; overlapping loci/windows; synthetic truth from
the same predicted maps; count-bridge approximation E(d)=1/d,C=1e6;
26 motif-mask loci; retained N-containing loci including fully-N sequence;
300 same-locus random-insertion backgrounds; k=2000 empirical p floor 1/2001;
no independent experimental validation. Corrected named-pilot raw Pearson
0.914186 exceeds the original 0.85 gate, with detrended 0.938937 and delta 0.969267.
The original model inference did not record a weight digest; the current
model hash and source defaults cannot prove historical checkpoint byte identity.

Existing focused evidence includes 203 Akita tests, 58 final-acceptance tests
and independent reviews; unchanged suites are not rerun for documentation.
A broader historical main-project suite had a pre-existing Snakemake fixture
failure (`runtime_paths` missing); it is not represented as wholly green.
Original RED-first/commit-by-step history is not retroactively invented.

## Supplemental acceptance

Background/source supplemental job 40787096 passed on Nov 2 in 70 seconds.
Its receipt binds all 1500 source tables, five backgrounds, five production
receipts, configuration and runtime dependencies. All 20 fixed columns match
by logical keys, including NA positions and numerics at 1e-12; row totals are
14700/7200/4500/3300/2400 with k=2000. Receipt:
`results/continuation_20261029/background_source_acceptance/background_source.success.json`.
The generic outstanding-steps field in that scoped receipt is not a new
assessment of detector/figure work already accepted separately.
All 2615 recorded source/output/runtime files still match their hashes,
resolved paths, inode, size and timestamps. The login sandbox and compute
node use different mount device numbers; cross-host device numbers are not
used as a file-identity check. Evidence: `results/continuation_20261102/background_receipt_hash_recheck.json`.

Post-final IS job 40787146 passed on Nov 2, 10:05:50–10:10:15 (+08),
elapsed 4m25s. It accepts all 1852 samples / 926 comparisons / 300 loci at
ten distances: 18,520 distinct bedGraphs and 4,741,120 merged rows, including
1,537,160 preserved NA values. The six earlier numerical audits are carried
forward only after their source/output/provenance hashes match current files;
all 368 final-produced samples receive a new numerical comparison at 1e-12.
The actual final log identifies exactly 368 executed and 1484 reused samples
for each IS rule. There is no historical pre-run source digest for the final
60 loci, so the receipt proves current source identity/geometry and actual
execution records, not unrecorded historical byte identity. Receipt:
`results/continuation_20261102/is_final_acceptance/is_final.success.json`.

## Closure record

All required scientific, visual, supplemental and documentation gates passed.
The full IS receipt’s 25,314 source/output/runtime paths were independently
rechecked against current hashes and file identities; see
`results/continuation_20261102/is_receipt_hash_recheck.json`. The final
document review is preserved at
`results/continuation_20261102/documentation_final_review.md`.

This revision commits only the five owned closure documents. The 11 recorded
pre-existing user-file hashes and original manifest check remain unchanged,
as do production workflow sources. Branch and worktree are retained. No
scientific rerun, merge or code push was performed for this closure.
