# Stage 0 of the ranking plan

Code: `scripts/benchmark/rank_ceiling.py`, driver `rank_ceiling.sh`, tests `test/benchmark_harness/test_rank_ceiling.py`.
Status: written, syntax-checked, never run. Part B is a **draft** and off by default; the owner has not approved it.

## Part A: diagnostics on A1

A1 is unchanged: boundaries of the calling untreated map at 20 kb, positive with a CTCF and a RAD21 peak within 20 kb, a site's
score is the best call within 20 kb, no call is `-inf`, tied scores are one threshold. All data are exposed (HCT116 RAD21 both
folds, Nora chr2). Every result is descriptive. The ranker is a diagnostic, **not a ceiling for what Hi-C can reach**.

Order: replicate identity by library file name, replay of eight archived APs per fold within 1e-10 (stop on mismatch),
scores, point tables, intervals. Intervals: 1,000 paired draws of 5 Mb blocks, contract seed.

| Score | Definition |
|---|---|
| `BS_A20_direct`, `_max` | `boundary_strength_100000` of cooltools at 20 kb in the calling untreated map; own bin, or maximum of bins within ±20 kb |
| `BS_A20_other_*` | the same from the untreated replicate that was not called on |
| `BS_A20_avg_*` | mean of both replicates, a missing value counted as 0 |
| `bs_a_4kb_table_*` | `bs_a` of the archived 4 kb cooltools delta-BS table (ten scales). Its candidates include boundaries of B, so which sites have a value depends on the treatment |
| `BS_A10_*` | ten-scale strength at every 4 kb bin, from the archived `legacy_zero_nan` insulation |
| `abs_dBS20_fill0_*` | abs(BS_B − BS_A) at 20 kb; no local minimum counts as 0 |
| `abs_dBS20_unscored_direct` | the same; no minimum in B is unscored |
| `abs_dBS20_bestB_direct` | BS_B is the best within ±20 kb |
| `abs_dBS10_*` | ten-scale strength change at 4 kb, dense |
| `abs_dIS20_*` | absolute change of `log2_insulation_score_100000` |
| `signed_loss_*` | secondary: loss of strength, or gain of insulation score |
| `candidate1_max` | see below |
| `ridge_change`, `ridge_change_static`, `ridge_static` | see below |

cooltools gives a 20 kb strength only at local minima. "Dense 20 kb |dBS|" therefore has no single meaning: when B has no minimum
in the bin, filling with 0 turns the score into BS_A itself. `audit.tsv` counts those sites.

**UT vs UT.** Each change score has a twin from the calling untreated map against the other untreated replicate, at the same sites
with the same labels. `minus_UT_vs_UT` is the paired gap. Static scores are their own twin. Both pairs share the calling library.
Tools use their archived `null` calls, which were made with bio1 as A, so in fold `call_rep2` their candidates come from the
other replicate. `claims.tsv` tests the reported .5863: only a variant that reproduces the reported .6850/.6764/.5339 is judged
confirmed or refuted; otherwise the definition is unidentified and all values are listed.

**Deciles.** Fixed deciles of `BS_A20_direct` per fold; the mean of (AP − p)/(1 − p). `decile_check.tsv` passes a score only when the
interval lies above 0 against both untreated-strength floors and against its own twin. A static score cannot pass.

**Loss.** 1 − AP = missing + order + ties, exactly. With k of P positives scored and N sites the best possible AP is
k/P + (1 − k/P)P/N. `ties` is what ranking positives first inside each finite tie would add. Unscored sites count as missing only.

**Candidate 1.** Per scale, the insulation change minus its flanks (`detrend_is`), divided by its null spread (1.4826 × median
absolute value); mean over at least 8 of 10 scales; absolute value divided by sqrt((v_stratum + v_all)/2). Strata: mean ten-scale
strength of both maps, edges 0, .05, .1, .2, .4. The null is the untreated pair of the same data set on the other chromosomes; for
Nora, the other half of chr2 (flank windows reach 76 bins over the midpoint). No labels, no `g_bnd`. All constants are fixed in
the script.

**Ranker.** Ridge logistic regression, C = 1. Medians, missing indicators and scaling come from the training rows. Human: one
chromosome out, both replicates together. Nora: one model of all human rows. `change` has dIS per scale and dBS; `static` has BS_A
and IS_A. Strong boundaries have more strength to lose, so `change` still carries static information. No peak, motif or coordinate
feature. The features are fitted to the A1 label, so these APs say nothing about a label-free caller.

Outputs: `replay.tsv`, `claims.tsv`, `intervals.tsv`, `decile_check.tsv`, `per_decile.tsv`, `loss_split.tsv`, `audit.tsv`,
`sites.<data>.<fold>.tsv`, `provenance.json` (SHA-256 of every input), `COMPLETE`.

### Run

Not submitted. After approval, on the login node:

```bash
cd /share/home/xhhuang24/orca/workspaces/SNAP-HiC-Diff/diff-tad-benchmark
R=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/outputs/rank_stage0_v1
bash scripts/benchmark/rank_ceiling.sh freeze
dsub -n rank_stage0 -q arm -aa -R 'cpu=3,mem=15000MB' -o "$R/logs/a1_%J.out" -e "$R/logs/a1_%J.err" /usr/bin/timeout -s KILL 100m bash "$R/code/scripts/benchmark/rank_ceiling.sh" job a1
```

Three cores for at most 100 minutes is a hard cap of 5 core-hours. Planning estimate 0.5–1.5 core-hours, unmeasured. The job checks
the copy against its manifest, runs the tests and stops at the first failure.

## Part B: HC, a held-out change endpoint (draft 1, not approved)

Question: among boundaries of equal untreated strength, does a score rank those whose contact contrast changes in the replicate
that was not used for calling?

| Item | Definition |
|---|---|
| Data | HCT116 RAD21, two folds. Calls of bio1 are scored on bio2 and the reverse. Nothing is pooled. Nora would be descriptive and is not computed |
| Sites | A1 universe of the calling untreated map |
| Change | dBC = BC(IAA) − BC(UT) in the held-out replicate. BC is `ata_evaluator.boundary_contrast` (contract `boundary_ata` geometry) on the archived 300M matched 20 kb maps, seed 11. Sites without dBC are dropped for every score and counted |
| Strata | deciles of 20 kb BS_A in the calling map |
| Cut-off | per decile, the weighted nearest-rank 95th percentile of abs(dBC) at boundaries of untreated replicate pairs, equal weight per pair. Null strengths are put into the HCT116 deciles |
| Null pairs | no library shared with calling or scoring; same protocol; 300M cis contacts; at least two pairs with 100 boundaries in the decile |
| Label | positive when abs(dBC) is above the cut-off |
| Decile | usable with at least 50 positives and 50 negatives; at least 6 usable deciles, otherwise "not judged" |
| Undecided | any decile without a cut-off makes the fold undecided; its sites are not negatives |
| Score | mean over usable deciles of (AP − p)/(1 − p), with AP − p per decile. No call is a miss |
| Comparison | each tool minus BS_A of the calling map; 5 Mb blocks, 95% percentile intervals, and studentised max-t limits over the tools |

`--hc-prevalence` fixes the SHA-256 of all tool tables, writes labels, prevalence and usable deciles without parsing a score, and
stops. `--hc-score STAGE1` is a separate run that refuses changed tables. Both need `--hc-approved-by`.

Decisions the owner has to make:

1. **Null cells.** HCT116 has no spare untreated pair of this depth (bio5 and bio6 are far too shallow). Under a strict cell-matched
   rule HC is undecided, and that is the default result. `--hc-cell-mismatched-null` uses HFFc6, IMR90 and GM12878 bio3/bio5
   instead. Differences between cell lines then enter the cut-off.
2. **Seed.** The archived matrices use thinning seed 11, not the 47 proposed by Codex.
3. **Depth.** K562 and HAP1 do not reach 300M and are left out.
4. Cut-offs, labels and strata are held fixed in the bootstrap, so the intervals leave out their uncertainty.
5. Calls of a fold and its held-out labels come from different libraries of one experiment. This shows reproducibility, not
   independence from cell line or treatment. Quadrants of 60 and 200 kb are not implemented.

Stage 1 with external pairs needs two more `prepare_pair` runs (IMR90, GM12878), so it needs its own job and estimate.
