# Stage 0 of the ranking plan

Code: `scripts/benchmark/rank_ceiling.py`, driver `rank_ceiling.sh`, tests `test/benchmark_harness/test_rank_ceiling.py`.
Status: written, revised after the Wave 49 and 51 reviews, syntax-checked, never run. Part B is a **draft without
code**; the owner has not approved it.

## Part A: diagnostics on A1

A1 is unchanged: boundaries of the calling untreated map at 20 kb, positive with a CTCF and a RAD21 peak within 20 kb, a site's
score is the best call within 20 kb, no call is `-inf`, tied scores are one threshold. All data are exposed (HCT116 RAD21 both
folds, Nora chr2). Every result is descriptive. The ranker is a diagnostic, **not a ceiling for what Hi-C can reach**.

Order: replicate identity by library file name, replay of eight archived APs per fold within 1e-10 (stop on mismatch),
scores, point tables, intervals. Intervals: 1,000 paired draws of 5 Mb blocks, contract seed. The archived human AP intervals
must come back within 1e-10 too; that check runs last, so a failure leaves tables but no `COMPLETE`.

| Score | Definition |
|---|---|
| `BS_A20_direct`, `_max` | `boundary_strength_100000` of cooltools at 20 kb in the calling untreated map; own bin, or maximum of bins within ±20 kb |
| `BS_A20_other_*` | the same from the untreated replicate that was not called on |
| `BS_A20_avg_*` | mean of both replicates, a missing value counted as 0 |
| `bs_a_4kb_table_*` | `bs_a` of the archived 4 kb cooltools delta-BS table (ten scales). Its candidates include boundaries of B, so which sites have a value depends on the treatment. The UT-vs-UT twin takes its candidates and strength from the null table |
| `BS_A10_*` | ten-scale strength at every 4 kb bin, from the archived `legacy_zero_nan` insulation |
| `abs_dBS20_fill0_*` | abs(BS_B − BS_A) at 20 kb; no local minimum counts as 0 |
| `abs_dBS20_unscored_direct` | the same; no minimum in B is unscored |
| `abs_dBS20_bestB_direct` | BS_B is the best within ±20 kb |
| `abs_dBS10_*` | ten-scale strength change at 4 kb, dense |
| `abs_dIS20_*` | absolute change of `log2_insulation_score_100000` |
| `signed_loss_*` | secondary: loss of strength, or gain of insulation score |
| `candidate1_max`, `candidate1_pooled_max` | see below; `pooled` is the control with one variance for all strengths |
| `ridge_change`, `ridge_change_static`, `ridge_static` | see below |

cooltools gives a 20 kb strength only at local minima. "Dense 20 kb |dBS|" therefore has no single meaning: when B has no minimum
in the bin, or no coverage, filling with 0 turns the score into BS_A itself. The `fill0` scores are diagnostics only.
`audit.tsv` counts those sites.

**UT vs UT.** Each change score has a twin from the calling untreated map against the other untreated replicate, at the same sites
with the same labels. `minus_UT_vs_UT` is the paired gap. Static scores are their own twin, except `bs_a_4kb_table_*`. Both pairs
share the calling library. Tools use their archived `null` calls, which were made with bio1 as A, so in fold `call_rep2` their candidates come from the
other replicate, and a signed score would have the opposite direction.

`claims.tsv` tests the reported .5863: only a variant that reproduces the reported .6850/.6764/.5339 is judged
confirmed or refuted; otherwise the definition is unidentified and all values are listed.

**Deciles.** Fixed deciles of `BS_A20_direct` per fold; the mean of (AP − p)/(1 − p). `decile_check.tsv` passes a score only when the
interval lies above 0 against both untreated-strength floors and against its own twin. A draw in which a decile loses its
positives or negatives has no value; at least 95% of the draws must be finite, fixed in advance. Scores of untreated strength
alone are named in the script and never pass.

**Loss.** 1 − AP = missing + order + ties, exactly. With k of P positives scored and N sites the best possible AP is
k/P + (1 − k/P)P/N. `ties` is what splitting each finite tie into its positives, still tied, and then its negatives would add.
No part can be negative. Unscored sites count as missing only.

**Candidate 1.** Per scale, the insulation change minus its flanks (`detrend_is`), divided by its null spread (1.4826 × median
absolute value); mean over at least 8 of 10 scales; absolute value divided by sqrt((v_stratum + v_all)/2). Strata: mean ten-scale
strength of both maps, edges 0, .05, .1, .2, .4. The null is the untreated pair of the same data set on the other chromosomes; for
Nora, the other half of chr2. There the training bins start 1.2 Mb beyond the last searched bin, so they share neither flanks
(76 bins) nor insulation windows (75 bins) with it. One calibration covers the whole ±20 kb search of a site. No labels, no
`g_bnd`. Strength strata change the weight of equal contrasts, hence the pooled control. All constants are fixed in the script.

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
C=<approved commit, 40 characters>
R=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/outputs/rank_stage0_v1_${C:0:12}
bash scripts/benchmark/rank_ceiling.sh freeze "$C"
dsub -n rank_stage0 -q arm -aa -R 'cpu=3,mem=15000MB' -o "$R/logs/a1_%J.out" -e "$R/logs/a1_%J.err" /usr/bin/timeout -s KILL 95m bash "$R/code/scripts/benchmark/rank_ceiling.sh" job a1
```

Skip `freeze` when the folder of that commit exists. Three cores for at most 95 minutes cap the job at 4.75 core-hours. Planning
estimate 0.5–1.5 core-hours, unmeasured. The job checks the copy against its manifest (changed, added or linked files stop it),
runs the tests and stops at the first failure.

## Part B: HC, a held-out change endpoint (draft 2, not approved, not implemented)

The code was taken out of `rank_ceiling.py`. Commit `4b4a1cf41a02` holds the last version, never run.

**HC stays undecided as long as no matched null exists.** A matched null is at least two untreated HCT116 replicate pairs of the same protocol and 300M cis contacts, sharing no library with calling or scoring. None is available: UT bio1 and bio2
are used for calling and scoring, and bio5 and bio6 have 8.1M and 8.8M contacts. Splitting reads of one library measures technical
noise only and is no substitute.

Question: among boundaries of equal untreated strength, does a score rank those whose contact contrast changes in the replicate
that was not used for calling?

| Item | Definition |
|---|---|
| Data | HCT116 RAD21, two folds. Calls of bio1 are scored on bio2 and the reverse. Nothing is pooled. Nora would be descriptive and is not computed |
| Sites | A1 universe of the calling untreated map |
| Change | dBC = BC(IAA) − BC(UT) in the held-out replicate. BC is `ata_evaluator.boundary_contrast` (contract `boundary_ata` geometry) on the archived 300M matched 20 kb maps, seed 11 |
| Strata | deciles of 20 kb BS_A in the calling map |
| Cut-off | per decile, the weighted nearest-rank 95th percentile of abs(dBC) between the replicates of each null pair, at the **same HCT116 sites and strata**, equal weight per pair. At least two pairs with 100 sites each |
| Valid bins | a site counts only when the held-out pair and every null pair have a value; the rest is dropped for every score and counted |
| Label | positive when abs(dBC) is above the cut-off |
| Decile | usable with at least 50 positives and 50 negatives; at least 6 usable deciles, otherwise "not judged" |
| Undecided | any decile without a cut-off makes the fold undecided; its sites are not negatives |
| Score | mean over usable deciles of (AP − p)/(1 − p), with AP − p per decile. No call is a miss |
| Comparison | each tool minus BS_A of the calling map; 5 Mb blocks, 95% percentile intervals, studentised max-t limits over the tools, and the number of finite draws (at least 95%) |

Planned as three separate runs:

1. Write the SHA-256 of all tool tables, and stage the site coordinates, blocks and strengths.
2. Write labels, prevalence and usable deciles from the staged files, then stop.
3. Score, and refuse tables that differ from the digests.

Known gaps of the removed version, to close before any use: step 2 still read the cooltools insulation table in the `calls`
folder, computed unused ChIP labels and accepted any digest file. Its leave-one-pair-out test could not tell recomputed rates
from copied ones.

### Option that needs the owner's approval: cell-mismatched null

This option would use HFFc6, IMR90 and GM12878 bio3/bio5 as null pairs. It is a sensitivity analysis, not a replacement
for a matched null, and its result must be labelled as such. Expected bias:

- Sites are HCT116 boundaries. Many are weak or absent in the other cells, and their contact decay, noise and copy number differ.
  The cut-off can be too low or too high, and the direction is not known in advance.
- GM12878 bio3/bio5 is the least similar null pair of the three (contact decay difference .447 log2 on balanced maps, against .117
  for HFFc6 and .227 for IMR90), which pushes the pooled cut-off up.
- A cut-off that is too low turns noise into positives: prevalence rises and real rankers lose AP. One that is too high keeps only
  the largest changes: prevalence falls and fewer deciles are usable.
- The error can differ between strength deciles, which can favour or penalise a score that follows strength.
- Fixed HCT116 sites avoid the earlier draft's error: selecting boundaries on one replicate of the null pair itself inflated its
  change by regression to the mean and lowered prevalence.
- Labels are repeated without each null pair. Agreement between the prevalences shows robustness to the choice of
  pair, not absence of bias.

Further limits:

1. The archived matrices use thinning seed 11, not the 47 proposed by Codex.
2. K562 and HAP1 do not reach 300M and are left out.
3. Cut-offs, labels and strata are fixed in the bootstrap, so the intervals leave out their uncertainty.
4. Calls and held-out labels come from different libraries of one experiment. This shows reproducibility, not independence from
   cell line or treatment. Quadrants of 60 and 200 kb are not implemented.

The cell-mismatched option needs two more `prepare_pair` runs (IMR90, GM12878), so it needs its own job and estimate.
