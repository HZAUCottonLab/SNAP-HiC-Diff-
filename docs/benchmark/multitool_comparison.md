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
* `compact.tsv` pairs replicates as r1/r2. `wide.tsv` expands split columns, including cost, flanks and missing agreement. Both link to the exact long and inventory line numbers (original file order). Use the named metric and split within those lines to resolve each source. Missing values have no measured provenance. Never assign a single commit to a multi-version row.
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
