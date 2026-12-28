# Locus heatmaps: prepare, inspect, render and repair

The dedicated entry `Snakefile.locus_heatmap` selects and draws existing primary loci. It has only effective-configuration, filter, scan, plot and prune rules; audit runs explicitly in the compute driver before pruning. Missing analysis inputs stop this entry. Use the main `Snakefile` for upstream analysis.

Each selected primary locus gets PNG and PDF output. Fifty loci form one deterministic batch; the original stable locus identity and point-state round-robin assignment are preserved. The `tracks_v2` figure has twelve square Raw, Iced, Ln(O/E), Fill gap, Z-score and Gaussian panels, a square Diff above the IS curves, and twelve boundary panels with width:height 8:1. Raw CPM uses totals from all configured chromosomes, the two sample rows share each stage's colour scale, and Diff is filled B minus filled A. The normal viewport adds 300 kb context to each event, clips to the shorter sample chromosome, rounds inward and excludes an incomplete terminal bin.

## 绘图前的位点筛选

主入口和专用绘图入口都按 `原始 boundary_annotated primary → filter_locus_heatmap → scan_locus_heatmap → 绘图 → audit/prune` 衔接。筛选只决定绘图清单，原始 IS-change loci、边界分类表及完整来源验证保持原样。

1. 根据已完成的边界分类，剔除 `point_state == not_at_boundary` 的位点；其余五类都进入下一步。`point_state` 由边界强度差 ΔBS 决定，与 TAD 重叠无关；旧表中的 `shifted_in_B` 不再产生。
2. 在每条 IS-change loci 记录的 `summit` 读取 A、B 的 IS；summit 缺失时使用 `event_start`。使用与热图相同的 `is_window_bp`（默认 32000）及精确 bin 起点，不以邻近 bin 代替。A/B IS 或差值缺失、非有限时，以 `missing_is` 原因剔除。
3. 对每个比较对分别汇集所有染色体的有效边界位点，按 `abs(IS_B - IS_A)` 从大到小排序，剔除末尾 `floor(N × drop_lowest_delta_is_percent / 100)` 个。默认配置为 `locus_heatmap.drop_lowest_delta_is_percent: 20.0`，表示剔除排序后的后 20%，并非固定 ΔIS 阈值。并列时按固定的染色体、区间、region/rank、locus ID 顺序优先保留靠前记录，保证剔除数量和重跑结果一致。

每个 `locus_heatmaps/` 目录新增 `filtered_loci.tsv`、`excluded_loci.tsv` 和 `locus_filter_summary.json`。清单保留原始字段和 locus ID，并记录筛选坐标、A/B IS、ΔIS、绝对值、比较对内排名及保留/剔除原因。`batches.tsv` 只包含筛选后位点；修改比例会自动重新筛选并更新批次。比例允许 0–100：0 仍会移除无边界或缺失 IS 的记录，100 则不产生绘图批次。空清单沿用现有保护措施，不自动清空旧图目录。

摘要中的 `selection_inputs_sha256` 绑定原始注释、IS 文件内容及筛选参数。计算节点驱动在获取绘图批次前核对该指纹，IS 文件即使保留旧时间戳也会触发重新筛选。审计发现旧筛选清单时会停止绘图验收及清理，避免以新图片掩盖旧入选集合；单纯缺图仍按原批次修复。

The sample IS curves are dashed, using `#66D3C0` for the upper sample and `#3C4252` for the lower sample; DeltaIS is solid `#fb8500`. Boundary lines use the corresponding sample colours. Boundary row labels contain only the actual sample names. Only the lower boundary row displays genomic coordinates. Every visible genomic x axis, including IS, labels exactly the viewport start, midpoint and end, in kb. The boundary height is 0.225 inches, 75% of the initial 0.3-inch sample design.

Display boundaries come from SOURCE's eight per-resolution BEDs (raw/balanced × 4/20 kb × two samples), never the restored unified directory. Within each sample, a coarse interval containing any finer interval is removed; retained centers are deduplicated, preserving source IDs. Unified boundaries and their certificate still validate the original point classification. IS uses existing CWorld manifests and their 32 kb bedGraphs, aligned by bin start, with missing values breaking the three A/B/B−A curves. Missing BED, manifest or selected bedGraph is an error; an existing empty boundary BED is valid.

Gap runs are classified on each sample's full chromosome before clipping. The plotting threshold is `max_fill_gap_bins: 2`, the same limit as the main sliding analysis. Only pixels on a short-gap row or column are filled; a pixel that is missing elsewhere stays missing. Finite observed Ln(O/E), including stored zero, supplies filling; sparse missing values, hard gaps and excluded diagonals do not. Runs longer than two bins remain missing through Fill, Z-score, Gaussian and Diff. Diagnostic causes overlap and must not be added together: Raw/Iced nonpositive and nonfinite pixels, ICE weight bins, sparse Ln(O/E) absence, diagonal exclusion and gap runs are reported separately.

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

For the 2026-10-29 redesign, the user reviewed the real example, approved its overall layout, and authorized full production after the final style refinements described above. The thin example entry uses the same assembly, track cache and renderer as production, passes the complete configured genome for Raw normalization, and preserves the unique original primary row. It neither runs the batch driver nor prunes production. `--output-outdir` must be a separate example output root (for example, `STAGE/example/results`), outside SOURCE and the configuration's production `outdir`.

Run this command inside a Donau compute job with the existing scientific Python and all numerical thread counts set to one:

```bash
python scripts/render_locus_heatmap_example.py \
  --config "$CONFIG" --source-outdir "$SOURCE" --output-outdir "$STAGE/example" \
  --comparison H1398_vs_L134 --chrom HC04_A05 \
  --start 71040000 --end 71340000 --region-id 343 --rank 2
```

The explicit viewport is accepted only for exactly one selected locus, must align to 4 kb complete bins, fit the shared chromosome and contain the original point. It never changes event coordinates or the production context setting. The example writes `original_primary.tsv`, `batches.tsv`, `effective_config.json`, PNG/PDF under `b0000/`, full chromosome `boundary_audit_a.tsv`/`boundary_audit_b.tsv`, and source notes. The shared `batch_b0000.manifest.diagnostics.json` records genome Raw totals, visible intersecting original gap/boundary intervals, missing-value causes and measured geometry. Inspect the actual PNG/PDF and these diagnostics; test success is not visual approval.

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

Under `OUTPUT/multiscale/r4000/H1398_vs_L134/is_change/locus_heatmaps/`, review `effective_config.json`, `batches.tsv`, `batch_bNNNN.manifest.tsv`, its `.diagnostics.json` sidecar, `audit_report.json` and `prune_report.tsv`. Logs and benchmarks are in the comparison's `logs/locus_heatmap` and `benchmark/locus_heatmap` directories. A `.done` marker or file count alone does not establish completeness. Each expected locus, output path, status, provenance/config hash, `track_inputs_sha256` and `layout_version` must pass audit. Track fingerprints bind mapping keys, canonical paths and file contents, including unchanged-mtime replacements. Old manifests without the new fields require repair. Any non-`ok` placeholder needs explicit scientific review. Full image acceptance additionally decodes every PNG and rasterizes every PDF independently.

## Repair and configuration changes

Use the same command with final mode `repair` to recover an interrupted run or missing ordinary image. Audit identifies the affected batch, and only that batch is forced after an incomplete audit receipt. Fatal path/schema/provenance errors stop repair and pruning. A following invocation should perform no plot jobs. Mode `render` audits and fails incomplete image sets; `repair` is the recovery entry.

Changes to effective rendering parameters such as dpi automatically update the snapshot, scan and requested manifests through Snakemake dependencies. No global force flag is needed. Test a dpi change and restoration in a separate bounded output root rather than redrawing the full accepted dataset twice. Such a partial root is not a completed production result and should not be pruned.

The snapshot includes the gap threshold, IS window, layout version, `gap_run_scope=chromosome`, `fill_source_policy=finite_observed`, `boundary_selection=full_containment_finest_center`, and canonical track sources. Rules list predictable BED/manifests even on a cold DAG; selected bedGraphs are resolved after manifests exist and listed explicitly in warm plot dependencies. Runtime and audit validate every source. Boundary selection is cached lazily for visited chromosomes; large IS and O/E data are limited to the current chromosome.

Pruning is confined to regular PNG/PDF entries below the selected output root after a fresh complete audit. Symlinks, blocked paths, unknown/failed status rows and missing expected loci stop destructive cleanup. A new orphan triggers a fresh prune even if `prune_report.tsv` already exists. To inspect a deletion plan independently, run `scripts/prune_locus_heatmaps.py --dry-run` on compute with the root, all current manifests, batches, effective configuration and a separate report path; compare its exact delete set with the subsequent execution. Never point repair acceptance or orphan tests at SOURCE.

## Accepted redesigned production: 2026-10-29

The final renderer is commit `1b05353`; its 25 focused regressions and independent style review passed. The actual refined example was rendered in job 40741612 and decoded in 40741623 before production. The user had approved the overall example layout and explicitly authorized direct batch generation after these refinements.

All 1,572 original loci across 26 chromosomes and 32 batches have been generated under `tmp/locus-heatmap-layout-v2-20261029/production/results/multiscale/r4000/H1398_vs_L134/is_change/locus_heatmaps/`, relative to the acceptance checkout. First-batch worker 40741645 and incremental driver 40741728 succeeded. All 32 workers used one CPU and exited successfully; peaks ranged from 1,046 to 1,660 MB. The audit reports 1,572 `ok`, with no failed, missing, invalid or unexpected entries. Pruning retained all 3,144 declared images and deleted none.

Full decode job 40742050 loaded all 1,572 PNGs and rasterized every one of the 1,572 single-page PDFs, with no errors. Diagnostics job 40742048 verified every locus's thirteen square heatmaps, twelve 8:1 boundary tracks, original point and manifest viewport. Every batch retained the genome Raw totals H1398=934363162 and L134=831502410. Root inspected ten actual production PNGs covering five point states, several chromosomes, long gaps, the 788 kb longest viewport and a clipped chromosome-end viewport, plus a production PDF raster. Source observation job 40742047 found no change to the 544 entries remaining after authorized old-image deletion; small selected text files were content-hashed and larger files were checked by metadata.

Structured evidence is under the new STAGE's `evidence/`: `identity-preflight.json`, `first-batch-audit.json`, `full-decode.json`, `diagnostics-audit.json`, `production-workers.json`, `production-visual-review.md`, and `protected-after-production.json`. The output root contains the full `audit_report.json`, manifests and `prune_report.tsv`. The local execution report is `.superpowers/sdd/redesign-20261029/task-6-report.md`. These generated artifacts are not committed to Git.

## Historical acceptance and retired rectangular outputs

The original 2026-10-27 figures are historical output. The corrected 2026-10-28 acceptance passed source compatibility, preview without business products, nine-locus smoke and independent visual review, one complete 50-locus worker resource check, and all 32 production batches. The final related regression passed 387 tests (Donau 40722160). Full render 40722953 and decode 40722972 produced and independently decoded 1,572 PNGs plus 1,572 PDFs. Every locus retained its original scientific fields, state and point source; the audit reports 1,572 `ok` and no missing, invalid or unexpected loci.

Lifecycle job 40722973 verified owner-only repair after deleting one staged PNG, a following no-op, exact cleanup of two known orphan images, and an empty final SOURCE observation diff. Job 40722974 decoded all 50 redrawn owner pairs again. The other 3,044 images retained their size/mtime under the sole-writer check and had already passed the complete decode; this is not a second byte-hash comparison. The separate bounded dpi proof passed 300→150→300 through configuration dependencies without a global force flag. Actual real-data start-zero clipping is unavailable: the nearest original viewport begins at 256 kb; zero-start clipping is covered separately by synthetic tests.

In the acceptance checkout, the historical staged figures were generated under `tmp/locus-heatmap-repair-20261028/results/multiscale/r4000/H1398_vs_L134/is_change/locus_heatmaps/`; configuration, certificates and structured receipts remain under the same STAGE's `evidence/`. The concise receipts are `task6-full-summary.json`, `task6-full-metadata.json`, `task6-repair-lifecycle.json` and `task6-final-owner-summary.json`. The local execution report `.superpowers/sdd/task-6-report.md` records absolute paths, jobs, resources, source checks and visual evidence. These local artifacts are not committed. New staged output does not replace the original directory automatically.

On 2026-10-29, the user authorized removal of the obsolete rectangular PNG/PDF outputs. Cleanup job 40741732 verified full hashes and deleted exactly 6,288 images from the historical STAGE above and the corresponding SOURCE heatmap directory (two copies of 1,572 PNG/PDF pairs; 7,608,297,508 bytes). Scientific inputs, old manifests, certificates and logs were retained. Those historical manifests now intentionally point to retired images; they are not evidence that old figures still exist. The exact inventory, deletion receipt and protected-file comparison are in `tmp/locus-heatmap-layout-v2-20261029/evidence/old-rectangular-*.json`. Only the authorized image deletions and 64 immediate parent-directory metadata changes were observed.

## Master integration and relocated results: 2026-10-29

The local `master` branch was fast-forwarded from `48864e2` to feature tip `3c3dc1d`, with no conflicts. Its existing checkout is `.worktrees/multiscale-master-merge` relative to the common repository root. The common root remains on the separate migration branch with its uncommitted work preserved. This integration did not push to GitHub or remove either source worktree.

Within the master checkout, the accepted figures are now under `results/multiscale/r4000/H1398_vs_L134/is_change/locus_heatmaps/`. Migration job 40749043 on `agent-ARM-35` copied and SHA-256-verified all 3,144 images (1,572 PNG/PDF pairs; 3,453,971,987 bytes), then passed the current auditor with 1,572 `ok`, no missing/invalid/failed entries and a dry reconciliation retaining all 3,144 images. The same job copied the fixed-viewport example, logs, benchmarks, boundary inputs and original acceptance evidence. Merged-code job 40749042 passed 262 relevant regressions on the same compute node.

`results/heatmap_acceptance_20261029/` holds the active `config.yaml`, relocated compatibility certificate, unified boundary tables, example, job logs and `relocation-receipt.json`. Its `original/` archive preserves the original configuration, manifests, diagnostics, certificates and full-image decode evidence unchanged. Active output paths, identical manifest/boundary locations and their metadata hashes were rebound explicitly; the receipt records original and relocated identities. Image bytes and scientific inputs/settings are unchanged. This is a verified relocation, not a new rendering or scientific compatibility replay. The active source directory still refers to the separate IS/boundary analysis checkout, as before. Generated files remain outside Git.
