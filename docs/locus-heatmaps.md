# Locus heatmaps: prepare, inspect, render and repair

The dedicated entry `Snakefile.locus_heatmap` draws the existing primary loci. It has only effective-configuration, scan, plot and prune rules; audit runs explicitly in the compute driver before pruning. Missing analysis inputs stop this entry. Use the main `Snakefile` for upstream analysis.

Each primary locus gets PNG and PDF output. Fifty loci form one deterministic batch; the original stable locus identity and point-state round-robin assignment are preserved. The figure has Raw, Iced, Ln(O/E), Fill gap, Z-score, Gaussian and Δ panels. Raw CPM uses totals from all configured chromosomes, the two sample rows share each panel's colour scale, and Δ is filled B minus filled A. The 4 kb viewport clips to the shorter sample chromosome, rounds inward and excludes an incomplete terminal bin. Boundaries are individual validated unified intervals; event envelopes are not drawing geometry.

## Prepare the scientific sources

A compatible provenance certificate is mandatory and is prepared explicitly, outside the drawing DAG. It binds the complete original primary/preliminary annotations, point map, boundary events, matching QC, reconstructed unified boundaries and scientific configuration. Do not replace the original annotations with a subset for smoke rendering. Historical byte identity is distinct from verified compatibility with the currently published annotations.

For a fresh analysis, first set `locus_heatmap.enabled: false` in the full analysis configuration and run the normal upstream workflow on compute nodes (the cluster entry is `run_snakemake.sh`). After upstream sources exist, prepare the certificate below, then use the dedicated drawing entry. The committed default currently enables heatmaps, so a cold main `all` with no certificate needs this explicit staged setup. The main workflow remains available for complete analysis; only the dedicated entry guarantees the restricted rule set.

For existing-results repair, treat the existing SOURCE as read-only and select a separate STAGE. Preserve the complete scientific configuration, selected sample manifest and comparison mapping. Configure these keys in a full copy of `config/config.yaml`:

```yaml
locus_heatmap_source_outdir: /absolute/existing/results
locus_heatmap_boundaries_dir: /absolute/stage/boundaries
locus_heatmap_provenance_report: /absolute/stage/evidence/H1398_vs_L134.provenance.json
locus_heatmap_pairs_file: /absolute/checkout/data/window_compare_pairs.yaml
```

Use absolute paths for the selected checkout, input, stage and full configuration:

```bash
WORKDIR=/absolute/checkout
SOURCE=/absolute/existing/results
STAGE=/absolute/stage
CONFIG="$STAGE/locus-heatmaps.yaml"
cd "$WORKDIR"
```

Create CONFIG as a full copy of the chosen analysis configuration, retaining its scientific settings. Persist the selected comparison mapping as the absolute `locus_heatmap_pairs_file` in this same YAML before verification; the verifier and driver must consume this identical full configuration. Setting `PAIRS_FILE` only on the drawing driver does not hand that mapping to the standalone verifier. Resolve other relocated scientific file paths explicitly when needed.

The output root is passed separately to the driver. Keep all ordinary scientific sections, the 50-locus grouping, default panels, both formats and 300 dpi. `config/chroms.yaml` is also loaded by the entry. For a custom pairs file, persist `locus_heatmap_pairs_file` in CONFIG for both verification and drawing. The driver can also forward PAIRS_FILE, but it must agree with that selected mapping.

On the submission host, capture source metadata before launching the source gate, because compute nodes may have no Git binary:

```bash
mkdir -p "$STAGE/code-provenance" "$STAGE/evidence" "$STAGE/boundaries"
git rev-parse HEAD > "$STAGE/code-provenance/code_commit.txt"
git diff HEAD > "$STAGE/code-provenance/dirty.diff"
sha256sum scripts/verify_locus_heatmap_provenance.py scripts/unify_tad_boundaries.py \
  scripts/is_boundary_unification.py scripts/is_boundary_point_state.py \
  scripts/is_boundary_io.py scripts/is_boundary_config.py \
  scripts/locus_heatmap_workflow.py scripts/cworld_is_config.py scripts/tad_config.py \
  > "$STAGE/code-provenance/code_hashes.sha256"
```

Run the following CLI inside an allocated Donau ARM job with the existing scientific environment and thread limits of one. Set WORKDIR explicitly and use absolute SOURCE/STAGE paths. Submit the script with `dsub -q arm -aa -R 'cpu=1' -s source-gate.dsub` after making it executable. Never hash or reconstruct the large science inputs on the login node.

```bash
python scripts/verify_locus_heatmap_provenance.py \
  --config "$CONFIG" --source-outdir "$SOURCE" \
  --comparison H1398_vs_L134 --output-dir "$STAGE/boundaries" \
  --report "$STAGE/evidence/H1398_vs_L134.provenance.json" \
  --code-provenance "$STAGE/code-provenance"
```

Require `compatible: true`, all three equality checks true, and no differences before real rendering. A repaired source gate should freshly hash both mcool files once; later batches verify only the small tables, boundaries, configuration and certificate. Compare source/mcool/scientific/unified digests with any previously accepted baseline and investigate drift before continuing. The recovery report records the actual code version; unrelated later rendering commits or dpi changes do not by themselves invalidate its scientific binding.

The default current producer/verifier convention is `nearest`: before an interval use point minus start, inside use zero, and after use point minus end. Existing historical point maps can contain the old `legacy_min_endpoint` signed-distance defect. The default gate must reject those mismatches; for an intentionally preserved historical SOURCE, request an explicit separate compatibility replay:

```bash
python scripts/verify_locus_heatmap_provenance.py \
  --config "$CONFIG" --source-outdir "$SOURCE" \
  --comparison H1398_vs_L134 --output-dir "$STAGE/boundaries" \
  --report "$STAGE/evidence/H1398_vs_L134.legacy-replay.json" \
  --code-provenance "$STAGE/code-provenance" \
  --point-map-edge-distance-convention legacy_min_endpoint
```

This mode reconstructs the current corrected map and re-encodes only the rebuilt signed-distance field for exact comparison with every original map field and its multiplicity. The report records semantics version, chosen convention and affected historical-row count, plus a separate corrected map path/SHA256 with `corrected_point_map_convention: nearest`. Bind the completed accepted replay report in CONFIG before drawing. Keep the original map in SOURCE and the corrected sidecar separate; compatibility replay does not change classifications or certify the old signed distances as correct. Optional `--reuse-recovery-report` must name an explicitly accepted fresh recovery baseline with identical source/science/unified bindings; it reuses the recorded large hashes and refreshes small-table checks, rather than claiming fresh mcool hashing.

For this repair, the accepted certificate is `H1398_vs_L134.postfix-legacy-replay.json`, SHA256 `17194294863ddccf83850baba9bec396926305ed0a429e64737b495c278d9c8b`. Its separate `H1398_vs_L134.postfix-legacy-replay.corrected-point-map.tsv` has 12,493 rows, SHA256 `bfdc314150a9d8279aed5bff8272cc82afac2ea1db2ed0eaed1ce2e7412e4d92`; 1,188 historical distance rows are affected. All original point-state fields and scientific source digests remain bound unchanged. Source compatibility and image acceptance have separate receipts.

## Preview and render on compute

Submit each driver from the intended checkout. Define SOURCE as the existing results root, OUTPUT as the new staged results root and CONFIG as the full configuration with the staged boundary/certificate paths. Ensure the existing exact prebuilt conda environment is available; the driver verifies its specification hash and completed marker before Snakemake can deploy it. It does not install or upgrade an environment.

```bash
dsub -q arm -aa -R 'cpu=2' \
  bash scripts/cluster/run_locus_heatmaps.dsub \
  H1398_vs_L134 "$SOURCE" "$OUTPUT" "$CONFIG" preview
```

Inspect the planned rule set. Preview may write its own logs/Snakemake metadata, but must publish no effective snapshot, batches, manifest, image, audit or prune report under OUTPUT. SOURCE must remain unchanged. The compatibility prune entry also respects `DRY_RUN=1`.

```bash
dsub -q arm -aa -R 'cpu=2' \
  bash scripts/cluster/run_locus_heatmaps.dsub \
  H1398_vs_L134 "$SOURCE" "$OUTPUT" "$CONFIG" render
```

The driver uses the dedicated Snakefile, actual Donau workers, at most two plot jobs concurrently, and one CPU per worker. It refreshes effective configuration and batches, renders expected manifests, audits, then prunes. For a first-batch resource gate, target exactly one existing manifest with the same entry/executor/resource flags; the ordinary production driver intentionally targets every expected batch. Do not use a truncated annotation/certificate to limit that gate.

Under `OUTPUT/multiscale/r4000/H1398_vs_L134/is_change/locus_heatmaps/`, review `effective_config.json`, `batches.tsv`, `batch_bNNNN.manifest.tsv`, `audit_report.json` and `prune_report.tsv`. Logs and benchmarks are in the comparison's `logs/locus_heatmap` and `benchmark/locus_heatmap` directories. A `.done` marker or file count alone does not establish completeness. Each expected locus, output path, status and provenance/config hash must pass audit. Any non-`ok` placeholder needs explicit scientific review. Full image acceptance additionally decodes every PNG and rasterizes every PDF independently.

## Repair and configuration changes

Use the same command with final mode `repair` to recover an interrupted run or missing ordinary image. Audit identifies the affected batch, and only that batch is forced after an incomplete audit receipt. Fatal path/schema/provenance errors stop repair and pruning. A following invocation should perform no plot jobs. Mode `render` audits and fails incomplete image sets; `repair` is the recovery entry.

Changes to effective rendering parameters such as dpi automatically update the snapshot, scan and requested manifests through Snakemake dependencies. No global force flag is needed. Test a dpi change and restoration in a separate bounded output root rather than redrawing the full accepted dataset twice. Such a partial root is not a completed production result and should not be pruned.

Pruning is confined to regular PNG/PDF entries below the selected output root after a fresh complete audit. Symlinks, blocked paths, unknown/failed status rows and missing expected loci stop destructive cleanup. A new orphan triggers a fresh prune even if `prune_report.tsv` already exists. To inspect a deletion plan independently, run `scripts/prune_locus_heatmaps.py --dry-run` on compute with the root, all current manifests, batches, effective configuration and a separate report path; compare its exact delete set with the subsequent execution. Never point repair acceptance or orphan tests at SOURCE.

## Staged acceptance record

The original 2026-10-27 figures are historical output. The corrected 2026-10-28 acceptance passed source compatibility, preview without business products, nine-locus smoke and independent visual review, one complete 50-locus worker resource check, and all 32 production batches. The final related regression passed 387 tests (Donau 40722160). Full render 40722953 and decode 40722972 produced and independently decoded 1,572 PNGs plus 1,572 PDFs. Every locus retained its original scientific fields, state and point source; the audit reports 1,572 `ok` and no missing, invalid or unexpected loci.

Lifecycle job 40722973 verified owner-only repair after deleting one staged PNG, a following no-op, exact cleanup of two known orphan images, and an empty final SOURCE observation diff. Job 40722974 decoded all 50 redrawn owner pairs again. The other 3,044 images retained their size/mtime under the sole-writer check and had already passed the complete decode; this is not a second byte-hash comparison. The separate bounded dpi proof passed 300→150→300 through configuration dependencies without a global force flag. Actual real-data start-zero clipping is unavailable: the nearest original viewport begins at 256 kb; zero-start clipping is covered separately by synthetic tests.

In the acceptance checkout, staged figures are under `tmp/locus-heatmap-repair-20261028/results/multiscale/r4000/H1398_vs_L134/is_change/locus_heatmaps/`; configuration, certificates and structured receipts are under the same STAGE's `evidence/`. The concise receipts are `task6-full-summary.json`, `task6-full-metadata.json`, `task6-repair-lifecycle.json` and `task6-final-owner-summary.json`. The local execution report `.superpowers/sdd/task-6-report.md` records absolute paths, jobs, resources, source checks and visual evidence. These local artifacts are not committed. New staged output does not replace the original directory automatically.
