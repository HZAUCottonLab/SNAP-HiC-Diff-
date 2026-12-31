# Locus heatmap filtering implementation plan

**Goal:** Before locus heatmap batching, exclude `not_at_boundary` primary loci and the lowest configured percentage of remaining evaluable loci by absolute delta IS.

**Approved rules:** User confirmed rank-based removal of the weakest 20%, not an absolute IS cutoff; use the IS-change locus summit, falling back to event_start exactly as existing boundary annotation does. Use the same IS distance as the displayed heatmap track.

**Architecture:** Add one filter rule shared by the main and downstream-only entries. It reads the original annotated primary table plus the effective configuration and existing CWorld tracks. Publish selected/excluded TSVs and a JSON count report. Scan the selected table; retain original row identifiers/rank, classifications, source tables and provenance certificate inputs.

**Execution:** Inline in the existing clean master worktree, as requested; no production heatmap deletion or full scientific pipeline run. Use test-driven-development for behavior and verify the actual downstream Snakemake path.

## Global constraints

- Configuration: `locus_heatmap.drop_lowest_delta_is_percent: 20.0`, finite numeric range 0 through 100; booleans invalid. Default 20.0 for older full configurations.
- Boundary presence follows existing `point_state`: remove exactly `not_at_boundary`; keep gained/lost/shifted and the other valid boundary states.
- Read `IS_B - IS_A` at the exact summit/event_start bin, at `locus_heatmap.is_window_bp` (default 32000). Do not interpolate or substitute a nearby value.
- Rank separately for each comparison, pooling chromosomes and boundary classes. Exclude unavailable/nonfinite A/B IS with an explicit reason before ranking.
- Drop `floor(N * percent / 100)` rows, where N is the number of evaluable boundary loci. Resolve ties with the existing stable genomic/locus order. Do not alter the biological classification.
- Never overwrite the original annotated table or shrink the provenance certificate's full scientific source set.

## Task 1: Filter behavior and configuration

- [x] Add tests in `test/locus_heatmap/test_filter_locus_heatmap.py` for boundary-first ranking, signed values, comparisons, exact percentages/ties, invalid/missing values, summit fallback and real manifest input. Confirm expected failure before implementation.
- [x] Add percent validation/default to `scripts/locus_heatmap_config.py`, including CLI nested value normalization in `scripts/locus_heatmap_workflow.py` and the documented repository default.
- [x] Implement `scripts/filter_locus_heatmap.py`: `filter_loci(primary, is_by_chrom, percent, resolution=4000)` returns selected/excluded rows with evaluation and rank metadata. CLI reads the complete effective JSON, reuses `read_is` and `locus_point`, and writes atomic TSV/JSON outputs.
- [x] Verify tests pass and input bytes/identities remain unchanged.

## Task 2: Snakemake integration and documentation

- [x] Add `filter_locus_heatmap` to `rules/locus_heatmap.smk`, depending on original annotated primary, effective config and declared track inputs; outputs `filtered_loci.tsv`, `excluded_loci.tsv`, `locus_filter_summary.json`.
- [x] Make `scan_locus_heatmap` consume `filtered_loci.tsv`; continue to verify provenance against the original source primary/preliminary tables. Preserve deterministic batches and empty-output behavior.
- [x] Extend actual downstream workflow tests to verify both filter outputs and scan population, including a rank cutoff change and all-excluded case; update the worker whitelist to include the new lightweight filter rule.
- [x] Update `docs/locus-heatmaps.md` and README with the new step, configuration, rounding, missing-IS handling and report paths.
- [x] Run the affected configuration/filter/scan/workflow/isolation/provenance/audit regressions and inspect the final diff. Record actual evidence and remaining limitations.

Baseline: 38 selected configuration, scan and track tests passed before implementation. Existing Matplotlib/Pyparsing deprecation warnings are unrelated to this change.

## Validation evidence

- Baseline: 38 scan/config/track tests passed before changes.
- RED: 24 new filter tests failed on missing module/config behavior; after implementation all 24 passed.
- RED actual DAG: configuring 100% still produced one batch before the rule was integrated.
- Initial targeted validation: 54 tests passed, including real local Snakemake 20%→40%, no-op and 100% empty selection.
- Independent read-only review identified a stale-selection gap when IS bytes change with preserved mtimes. Added selection input fingerprints, driver refresh before manifest discovery and audit rejection of stale selections (also for empty populations); second review found no remaining important issue.
- Input-fingerprint CLI RED test failed before the check mode existed. Real driver regression on compute passed restored-mtime source replacement; the sandbox cluster status transport timed out and is not accepted as a pass.
- Real-data preview job 40761945 succeeded: 1,572 primary, 146 no boundary, 1 unavailable IS, 1,425 ranked; 285 weakest removed, 1,140 retained. Independent partition and rank-order checks passed in `tmp/locus-filter-20261030/preview-check.json`.
- Both workflow entries parse: main lists 40 rules, dedicated heatmap lists 6, both include the new filter.
- Complete `test/locus_heatmap` regression passed in compute job 40761946: **331 passed**, 73 warnings in 2520.30 s. Existing warnings are reported in the retained log.
- No production images have been regenerated by this change. Existing accepted configuration/figures remain the historical unfiltered render.

Final diagram: `outputs/locus-heatmap-filter-20261030/filter.html`; deterministic 9/9 showcase, browser endpoint themes plus all four desktop sizes passed; actual light/dark screenshots visually reviewed. Receipt: `review-receipt.json`.
