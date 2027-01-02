# Rebuilding the multi-tool differential TAD comparison

Use the archived SNAP v2 calls as the official row. SNAP v3.1 is a development comparison. This is a descriptive join across historical protocols. No method ranking or new gate decision follows from the join.

From this repository, with Python 3.10 or later, pass the parent directory of the existing archives.

```bash
python3 -B scripts/benchmark/multitool_comparison.py "$RESULTS_ROOT" --out "$NEW_DIRECTORY"
```

The default destination is `$RESULTS_ROOT/multitool_comparison_v1`. The destination must be new. The script reads summaries, metadata, verdicts, and ATA directory listings. It never opens a pileup, raw call list, contact map or genome-wide track. It creates eight TSVs. The accompanying `REPORT.md` in the first output directory is a separate human interpretation and figure plan. It stays with the results outside Git.

## Reading and auditing the tables

* `inventory.tsv` records outcome, reason and tool version per dataset, tool and split. Complete means the adapter produced results. An adverse gate verdict can coexist with a complete call set. Missing includes contrasts outside the design. QC failures preclude the comparison. The auxiliary Nora low-depth null appears only here. The Nora second call belongs to the auxiliary design. Human external nulls have no treatment arms.
* `long.tsv` keys each value by dataset, tool, split and metric. Source paths are relative to the root. Locator is the one-based TSV line (header line 1), optionally with a JSON subkey, or a selector for JSON or scale metadata. Contract comes from the archive mapping below. Commit and provenance identify the producing code, not the join. The same key without metric links the outcome. Split `both` denotes a joint statistic. Low and high are copied confidence limits when available.
* `compact.tsv` pairs replicates as r1/r2. `wide.tsv` expands split columns, including cost, flanks and missing agreement. Both link to the exact long and inventory line numbers (original file order). Use the named metric and split within those lines to resolve each source. The compact table formats call counts and null denominators as integers. Missing values have no measured provenance. Never assign a single commit to a multi-version row.
* `gap.tsv` contains tier-specific default observations, permutation expectations, shares, O/E and intervals by flank in bp. Use unified 20 kb, union G1–G4, tool-evaluable universe for the older rows and v3_1 for the development row in wide. Alternate v3_1d and native 4 kb strata stay separate. Old rows use boundary queries, including window centres. Flanks are cumulative. A separate 20–40 kb annulus is unavailable in this comparison.
* `ata.tsv` indexes existing PDF and pileup paths by split, operating point and boundary/domain mode. Counts come from matrix A in scale metadata. Lost and gained are the weakened and strengthened groups. All includes unresolved sites. The E3 matched finite subset is a different count in long. Directional counts of zero for CHESS do not imply a directional test.
* `s6.tsv` preserves historical cotton leave-one-out pairs by mode. `pipeline_cost.tsv` preserves the original SNAP stage or gate scope. Zero-valued adapter cost placeholders are omitted. No attribution of shared pipeline work to a specific fold or version is attempted.

### Version and metric rules

| Dataset | Frozen contract and source | Permissible comparison |
|---|---|---|
| chr19, fly | 1.1.3 pilot_v1_1_3, PILOT_SUMMARY.md | Pilot within species, top 25 or 50 only |
| RAD21, RAD21_KNN, cotton | 1.1.7 confirm_v1_1_6, CONFIRMATION_SUMMARY.md | Global null primary for RAD21, KNN sensitivity separate, cotton historical only |
| RAD21 development and R2 rescoring, Nora primary | 1.2.3 v3_1_human_v1_2_3 and v3_1_u2_mouse_v1_2_3 | Exposed human regression and mouse test separate. Use paired R7 for development minus v2 |
| Nora auxiliary | 1.2.2 v3_1_u2_mouse_v1_2_1 | QC disposition carried forward, no rerun |
| K562, HAP1 | 1.2.4 v3_1_human_v1_2_4, CODE_PROVENANCE.json records upstream 1.2.3 | External nulls only |
| Nora_CHESS | 1.3.0 v3_2_dev_v1_3_0, CHESS only | Report separately. Preserve the earlier missing-reference error |

These contracts predate 1.5.0 at base 26aac25. See [contract history and endpoints](benchmark_contract.yaml) and [decisions](DECISIONS.md). The pilot unqualified SNAP label means v2. In confirmation it means historical ebmg. Historical 1D is distinct from v3.1. Both historical variants remain in audit tables only. No v3.2 candidate is imported.

* Default means archived unfiltered/default calls on the unified track. FPR001 means the archive's threshold targeting 0.001. A missing score, ineligible target or missing evaluation remains NA. No top-K substitution or new calibration. E1 uses the recorded null call fraction, or its existing numerator divided by its recorded denominator in mouse tools.tsv. E4 shares express the archived observed and expected counts divided by n_queries. No other score is fitted or reconstructed.
* AP uses the grouped-tie A1 estimator. Legacy AP orders uncalled boundaries individually. Keep these columns separate. Coverage is archived A8 callable fraction. Retention is the R6 eligible fraction among evaluable bins. Replicate agreement is unavailable. Paired-fold ATA is a held-out effect with jointly resampled folds, not a call overlap measure.
* Use the original E4 and R5 rules for their respective eras. Undecidable is not a pass. Leave low-expectation ratios missing even if counts are visible. The historical recalculation described under v3_2_validation cannot replace a frozen verdict.

The join rejects duplicate metric keys, absent default counts on successful rows, malformed provenance commit lengths, missing indexed asset names and mismatched U1 upstream commits. These checks establish traceability only. Independent scientific validation requires the underlying data and compute-node approval.

### Reading the comparison after Wave 35

* SNAP v2 emits only default calls. Its ranked output is truncated before A1 sees it. The ΔBS baseline ranks a much longer list by the same absolute change in boundary strength, sometimes from different 4 kb summits. Default counts for v2 versus ΔBS are 2,102 versus 30,378 in RAD21 fold 1 and 163 versus 3,214 in Nora. A baseline boundary without a candidate within 20 kb enters the final tied group at negative infinity. Grouped AUPRC therefore reflects both the emitted list and ranking quality. V2 has the lowest legacy AP among the eight directional tools in human fold 1 and the lowest grouped AP on Nora. The audit’s blanket human ranking does not hold for fold 2, where v2 .5017 exceeds ΔIS .4802 and ΔIS4 .4950 (E2 legacy results). Grouped AP for the six human comparators remains unmeasured. See the SNAP adapter, `metrics_evaluator.cobound_auprc` and the R2 verdict.
* For human ATA, v2 versus ΔBS or ΔIS has overlapping individual intervals. Report **no difference shown** by these summaries. Equality would require separate evidence. ΔIS4 has the larger two-fold point estimate (.5163 versus .4574 for v2). For development minus v2 the paired human interval includes zero and fold 2 is adverse. The .010 line is a reference for historical methods. Human v2 exceeds it (.01236), as do both SNAP rows on mouse.
* `hicdifferentialtad_adapter.scored` uses mode all, modeReject one and −log10(min(1, 3 × min of left, right and intra-domain p)). Both endpoints inherit the domain score even for a one-sided change. Projection keeps the best score per 20 kb bin. At the human .001 threshold of 30.9994077, Wave 35 §2 reports 5,256 qualifying domains in fold 1 and 6,327 projected units (1.204×). Fold 2 has 5,764 projected units. These are neither independent domains nor direct boundary tests. The projection could depress boundary ATA. It does not establish why human ATA is .0948. On Nora, TADCompare .1284 is below hicDifferentialTAD .1319, contrary to a blanket “worst” claim.
* In `confirm_v1_1_6/gate_b_human/evaluation_gn/E4_gap.tsv`, TADCompare top 200 at zero flank in G1_4_union overlap 181/200, 179/200 and 193/200 gaps in folds 1, 2 and null (O/E 18.246, 15.955 and 16.853). Masked neighborhoods remove most scoreable sites before control matching. Wave 35 §4a reports 180/179 loci missing both boundary contrasts and E in `ata/boundary/TADCompare.call_rep*.top_200.loci.tsv`. The summary files give 20/21 finite E and 18/19 matched after two more losses per fold. Four end windows per fold explain the separate scale count of 196. Gap membership and missing E are distinct indicators. The summaries alone cannot assign every missing pixel to a specific gap.
* `adapters/cooltools_baselines.py` sets threshold 0. ΔIS4 takes the union of local minima in A and B with finite ΔIS, ranks by absolute ΔIS and calls all candidates by default. Five 4 kb bins can contribute per 20 kb unit. This explains how 106,974/129,902 null units (.82350) can coexist with high top-200 ATA. Wave 35 §4b reports a heavy null tail (maximum 3.50058 versus 1.17373 in fold 1). The empirical null threshold .585047 from `E1_null.tsv` leaves 728/635 calls. The maximum alone does not determine that cutoff. The audit reports a fold 1 top-200 minimum of .69035 versus a median of .12896 across the list.
* In `v3_1_human_v1_2_4/gate_U1/evaluation/gap_enrichment.tsv`, alongside K562, HAP1 has six native 4 kb default v3_1 failures, all judged=False. G4_ice_nan O/E at 20/40 kb is 3.978/3.036, G1_4_union 3.110/2.679, and G4 B_only and both at 40 kb 3.564 and 2.719. Retain the original undecidable R5 and keep subsequent reanalysis separate.
* Wave 35 §4c reports shared top-200 counts of 88/95. Exclusive-site mean E minus background is .3825/.4567 for v2 and .4406/.4005 for development. Even shared sites can have different matched backgrounds. The exclusive sets show the larger swing. The shared-site matched means also differ (.5014 versus .4951 and .5139 versus .5115), so attributing the entire reversal to exclusive sites goes beyond those summaries. Its cause is unresolved. Values attributed to Wave 35 are audit observations, pending independent compute-node checks.

## Wave 42 figure revision and post hoc checks

One compute job runs the synthetic preflight before writing `figures_v2/main`. Require its `COMPLETE` marker. Use only the reviewed frozen launcher with the SHA-256 check. The default invocation draws all five pages. It reads the completed v1 optional null NPZs and their clipping metadata, plus the eight unique default, tool-evaluable Nora E4 rows at unified 20 kb, call_rep1, G1_4_union and zero flank. It verifies Nora grouped AP against the archived table. The earlier two-job launch instructions below describe commit `3dba927` only.

* `posthoc_precision.tsv` uses the same baseline boundaries, peak labels and best nearby scores as grouped AP. Per fold, K is the smallest finite-score count across the eight tools. Also report floor(K/2). Give each cutoff tie the fraction of slots remaining divided by the tie size. The precision estimate is in `value`. The 95% block bootstrap uses the existing ratio estimator on weighted hits and weighted selections over the baseline blocks. Each tool’s interval conditions on its observed ranking and cutoff. Interval overlap cannot test a paired difference. At full K the shortest list contributes every scored boundary. Equal depth does not measure recall or recover unreported candidates.
* `posthoc_IS_sites.tsv` and `posthoc_IS_summary.tsv` compare ΔIS and ΔIS4 null top 196 defaults with each treatment top 200 before edge exclusions. Read one matrix role at a time. Use scoring for the held-out ATA, calling for selection context and same_pair for null. Counts by direction and chromosome include an all-sites total. Fractions use the corresponding direction total. Gap tiers use E4 at zero flank. ICE weights are at the bin containing the unified site centre at 4 and 20 kb. Low/high mean strictly below/above the matrix-wide finite 1st/99th percentiles. Missing weights are separate. For full 21 × 21 ATA windows, sum chromosome- and distance-specific raw `count.sum / n_valid` and balanced `balanced.avg` separately over the upper triangle at offsets ≥2 with finite weights, finite raw expectation and positive finite balanced expectation. Compare alongside valid pair counts. Edges and windows with no usable pairs have missing expected totals.
* `posthoc_TADCompare.tsv` crosses each treatment top 200 with each gap tier and missing held-out boundary contrast (A only, B only, both, neither). Missing contrast does not establish that all pixels are missing. Use one mask split at a time. Tiers overlap. The union and outside-union rows partition each selection. These descriptions do not identify causes or change evaluation gates.

## Historical Wave 36 figure and grouped AUPRC jobs

**Archived v1 only.** The main job uses tab-separated inputs (including chrom.sizes and compressed narrowPeak) and archived NPZs. It opens no contact maps. It uses the current harness and contract settings over the frozen inputs listed above. Each invocation runs `test/benchmark_harness/test_multitool_figures.py` first and stops on failure. Only use results from a run with a final COMPLETE marker. The script refuses to overwrite a run. No git or network is needed on a compute node.

Each invocation creates a unique temporary directory under `figures_v1` for pytest and Matplotlib. If a job stops after creating `main/` or `optional/` and leaves no `COMPLETE` marker, rename that partial directory to an unused name before retrying. Preserve its contents.

**Main figure and supplement.** Use both reciprocal HCT116 folds, one per PDF page, and one Nora chr2 supplement page. Save editable PDF text and a PNG per page. Keep each tool's top 200 defaults or the entire shorter list (Nora v2 163, DiffDomain 126). Keep the original loss and gain mix, including partial changes. No direction quotas, padding or resampling of the selections. Each direction shows untreated A, depleted B and B−A with 20 kb bins over ±200 kb. Fix RdBu_r at [−1,1] for log2 mean O/E and [−0.5,0.5] for differences. Archived weakened difference clipping is 37.9%/47.9% for development, 45.8%/52.6% for ΔIS and 47.9%/53.2% for ΔIS4.

Show plotted n from the scale table, finite E, matched n, directional E minus background with 95% block CI from loci and clipped fraction of finite pixels. Mark **insufficient n** when plotted or matched n is below 20. This display rule leaves the values intact. Panels with zero plotted sites also say **missing**. Calls with unresolved direction are omitted. For human TADCompare, the loss/gain heatmaps plot 99/97 and 109/87 windows in folds 1 and 2. Most lack a finite E. Only 20 and 21 sites overall have finite E, with 18/0 and 19/0 matched by direction (Wave 37, P2-4). All four panels therefore carry **insufficient n**. The overview uses archived default and .001 counts, domain-projected labels, null rate with .010 reference, default zero-flank gap O/E and grouped AP. Missing Nora comparator gap cells stay NA in the main job. CHESS windows have no directional row.

**Checks and outputs.** `main/grouped_AP.tsv` has eight tools per human fold with absolute estimates and paired differences (tool minus v2 or development, excluding self). Use the same A1 inputs as R2, unchanged `metrics_evaluator.average_precision`, and U2 paired draws shared across tools. Both AP and directional effects use percentile 95% intervals, 1,000 draws, seed 20261228, 5 Mb blocks and whole chromosomes below 20 Mb. No cross-fold pooling. Stop on a full-precision R2 mismatch above 1e−10 (rounded v2 .4710/.4512 and development .6069/.5817), invalid grid, difference or scale. `panels.tsv` and `overview.tsv` trace the figures. `audit_counts.tsv` checks domain counts, score tails and TADCompare attrition. `4c_sites.tsv` and `4c_summary.tsv` retain exact chromosome and 20 kb centre matches before finite filtering, separate shared and exclusive sites, and describe chromosome, summit strength, common 20 kb signed ΔIS, boundary contrasts and effects per fold. The physical τ is fixed at .1 in both folds. Report counts across the existing sensitivity grid. No adaptive τ is fitted. This comparison is descriptive.

**Optional job, disabled by default.** Only this invocation opens matched matrices. Reuse the two untreated maps that made the calls, cap ranked default calls at 196 per human tool and 75 per mouse tool before splitting by direction, and record actual plotted n. No matched estimate, CI or held-out claim for same-pair nulls. Save the descriptive PDF, PNGs, NPZs and counts. `optional/Nora_default_E4.tsv` uses existing U2 gap tiers, default projected boundaries, each tool's evaluable units, the treatment and null splits and all registered flanks. It includes both SNAP rows as checks and six comparators. Only exposed chr2 is eligible in mouse.

| Invocation | Jobs | Cores | Memory | Wall limit | Estimated CPU core-h | Allocation ceiling |
|---|---:|---:|---:|---:|---:|---:|
| Main | 1 | 2 | 8,000 MB | 1 h | 0.1–0.3 | 2 core-h |
| Optional, separate approval | 1 | 7 | 32,000 MB | 4 h | 1–2.5 | 28 core-h |

These are planning estimates from Wave 35 §6, unmeasured for this script. Main work is 16 AP series with shared bootstrap draws, 24 archived pileups, 144 tiles and a small descriptive join. The pilot human multi-metric evaluation used .28 CPU h. Optional work is 64 directional map pileups and two reusable gap tier sets. The 17.85 CPU h B9 job also included domains and many thresholds, the 9.10 CPU h R job included calling, and .61 CPU h was the whole mouse gate. None measures an isolated redraw. Each job uses serial processing. Core requests allow memory under the arm queue's 5,000 MB per core rule. GNU timeout enforces the process wall limit.

Run the setup in the benchmark worktree only after approval.

```bash
cd /share/home/xhhuang24/orca/workspaces/SNAP-HiC-Diff/diff-tad-benchmark
D=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/outputs/multitool_comparison_v1/figures_v1
PY=/share/home/xhhuang24/biosoft/diff_tad_bench/py/bin/python
J="$PWD/scripts/benchmark/multitool_figures.py"
mkdir -p "$D"
```

Main job

```bash
dsub -n wave36_main -q arm -aa -R 'cpu=2,mem=8000MB' -o "$D/main_%J.out" -e "$D/main_%J.err" /usr/bin/timeout -s KILL 1h "$PY" -B "$J"
```

Optional job only with separate owner approval

```bash
dsub -n wave36_optional -q arm -aa -R 'cpu=7,mem=32000MB' -o "$D/optional_%J.out" -e "$D/optional_%J.err" /usr/bin/timeout -s KILL 4h "$PY" -B "$J" --optional-null-and-gap
```
