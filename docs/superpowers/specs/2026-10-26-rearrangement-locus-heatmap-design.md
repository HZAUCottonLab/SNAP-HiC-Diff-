# Rearrangement Locus Heatmap — Design

**Date:** 2026-10-26
**Branch:** `feat/rearrangement-locus-heatmap`, cut from `master` (`48864e2`)
**Status:** Implemented on this branch; 1572 figures produced and verified on
real data (2026-10-27).

## Intent

The pipeline already ends at a table of candidate rearrangement loci: IS-change
peaks that survived boundary review, each carrying one classification verdict
(`point_state`) that says whether the locus point falls inside a boundary in
each sample. That table is the answer, but it is not evidence. A reader who
wants to believe a locus — or to reject it — needs to see the two contact maps
side by side, at the same scale, with the difference made explicit.

This rule exists to turn each locus into that picture: one figure per locus,
arranged so that the same panel means the same thing across every locus, and
so that a figure whose upstream locus disappeared also disappears from the
output directory.

The rule's job is **to render what upstream decided**, not to re-decide it.
No classification is computed here.

## Where the loci come from

Input is the boundary-annotated primary table produced on `master` by
`rules/is_boundary_annotation.smk`:

```
results/multiscale/r4000/{comparison}/is_change/{comparison}_is_change_loci.boundary_annotated.tsv
```

`<path>:annotated_locus_path()` in `Snakefile`. Its columns are the 23 primary
columns from `scripts/call_is_change_loci.py:32` (`PRIMARY_COLUMNS`) plus the
annotation columns from `scripts/is_boundary_io.py:44` (`ANNOTATION_COLUMNS`),
plus the point-state columns from `scripts/is_boundary_point_state.py:23`
(`POINT_STATE_COLUMNS`).

### The classification: one verdict, not two

A locus is a *point* (its summit, or its event start when no summit was
refined). A boundary is an *interval* whose width follows the resolution that
called it, so matching centres manufactures ties the data does not contain.
The classifier therefore asks one question — is the locus point inside a
boundary in sample A, in sample B, in both, or neither — and answers it with a
single column, `point_state`:

| User's word | `point_state` | When |
|---|---|---|
| 丢失 | `lost_in_B` | point inside a boundary in A only |
| 获得 | `gained_in_B` | point inside a boundary in B only |
| 增强 | `strengthened_in_B` | inside a boundary in both; `insulation_direction` is `stronger_in_B` |
| 减弱 | `weakened_in_B` | inside a boundary in both; `insulation_direction` is `weaker_in_B` |
| — | `boundary_in_both` | inside a boundary in both, direction unstated |
| — | `shifted_in_B` | a `lost_in_B` / `gained_in_B` pair within the jitter tolerance, i.e. one boundary that moved |
| — | `not_at_boundary` | inside a boundary in neither sample |

There is no second vocabulary and no cross-column constraint: the old
`position_state` + `strength_state` pair, and the rule that a strength verdict
was only meaningful when the position verdict was `conserved`, are gone.
"Boundary kept, strength changed" is now one state on its own
(`strengthened_in_B` / `weakened_in_B`), not a combination of two.

The full vocabulary is seven values. All seven are accepted by the scanner
(`POINT_STATES`, `scripts/locus_heatmap_common.py:37`); a value outside it, or
a table with no `point_state` column at all, is a hard error rather than
something to batch and label silently.

**Real distribution** in the current dataset (1572 primary loci, all
`confidence_tier: primary`, comparison `H1398_vs_L134`):

| `point_state` | loci |
|---|---|
| `strengthened_in_B` | 756 |
| `weakened_in_B` | 259 |
| `lost_in_B` | 233 |
| `gained_in_B` | 178 |
| `not_at_boundary` | 146 |
| `shifted_in_B` | 0 |
| `boundary_in_both` | 0 |

The two zero rows are the states the classifier can emit but this table does
not contain. They stay in the accepted vocabulary so that other data carrying
them is batched and labelled like any other state, rather than being rejected
as an unknown value.

All 1572 loci are plotted, `not_at_boundary` included — a locus that sits on no
boundary still gets its figure, and the figure says so.

### Why the figure also shows `point_source`

The classified point is the summit for 1477 loci, but 95 have no refined summit
and the classifier fell back to `event_start`. Those 95 points are
coarser: an event start can sit up to a whole event away from the signal
maximum the reader sees in the heatmap. If the figure marked one point and
labelled it with the other's provenance, it would contradict itself.

So the figure marks the point that was actually classified (`point_bp`) and
prints which source produced it (`point_source`) next to the state. A reader
looking at an `event_start` figure knows the verdict rests on the event edge,
not the peak.

## The figure

One locus → one figure. Two `rearrangement` samples as rows, seven columns.

```
              Raw   Iced   Ln(O/E)  Fill gap  Z-score  Gaussian   Δ (B−A)
   H1398  [  ...  ][  ...  ][  ...  ][  ...  ][  ...  ][  ...  ] ┌──────┐
   L134   [  ...  ][  ...  ][  ...  ][  ...  ][  ...  ][  ...  ] │ ...  │
                                                                  └──────┘
              ↑ each of the six columns: one shared L→H colourbar over both rows
                                                                  ↑ spans both rows
```

Rows: sample A above, sample B below (A = first member of the comparison,
matching `get_pair_samples()`). Column 7 (Δ) spans the full two-row height,
because it is a difference, not a per-sample view.

Each of columns 1–6 carries its own `L — H` colourbar drawn above the column,
mirroring the reference template supplied by the user on 2026-10-26 (a
2-sample × 6-column TAD window figure with L→H bars above each column). Δ
carries a blue–white–red diverging bar. The template is an external image, not
a file in this repository; column order, bar placement and spacing are taken
from it directly.

### Panel definitions

| Column | Matrix | Where it comes from |
|---|---|---|
| Raw | `balance=False` pixel counts, CPM-normalised per sample | `results/raw/{sample}/{sample}__{chrom}.raw.cool` |
| Iced | `balance=True` | `results/balanced/{sample}/{sample}__{chrom}_iced.cool` |
| Ln(O/E) | balanced / expected, natural log, structural zeros masked | `results/oe/{sample}/{sample}__{chrom}_oe.npz` (sparse) |
| Fill gap | ln(O/E) with 1–2 bin gaps nearest-interpolated; ≥3-bin gaps stay NaN | computed, see below |
| Z-score | robust global z-score of Fill gap | computed |
| Gaussian | Gaussian-smoothed Z-score, NaN restored | computed |
| Δ | `Fill gap_B − Fill gap_A`, hard gaps (>2 bins) restored to NaN | computed from column 4 on both sides |

### Identity of a locus

`region_id` is **not** unique: one candidate region can yield several primary
loci, which is why `call_is_change_loci.py:302` assigns
`rank_within_region = groupby("region_id").cumcount() + 1`. The existing
plotter already hit this collision and resolved it with
`locus_manifest_id()` (`scripts/plot_is_change_loci.py:493`), whose fallback
key is

```
comparison : region_id : chrom : event_start : event_end : summit : is_change_type : rank_within_region
```

This rule reuses that function rather than inventing a key. Figure filenames
carry `region_id` plus `rank_within_region` so two loci in one region cannot
overwrite each other.

### Masking: absent is not zero

`compute_oe_sparse` (`scripts/compute_oe_matrix.py:41`) only stores pixels
where `oe > 0`; every other cell is a structural zero once the sparse matrix
is densified. Pooling "finite cells" would therefore count data absence as
`ln(O/E) = 0`, which is visually identical to a real O/E of 1. **Every panel
masks structural zeros to NaN before any statistic is computed** — percentiles,
z-scores, gaussian smoothing and Δ alike. Gap bins from the gap TSV are an
additional mask, not a replacement for this one.

The raw panel's CPM denominator is the per-sample **genome-wide** raw total,
summed across that sample's per-chromosome raw coolers, not a per-chromosome
total. A per-chromosome denominator would make the same locus look different
depending on which chromosome it sits on.

**Why the last four are recomputed instead of read from the per-window H5s.**
`results/window_scales/r4000/{scale}/windows/{sample}/{sample}__{chrom}_{stage}.h5`
holds `ln_oe`, `gap_filled`, `zscore`, `gaussian`
(`rules/sliding_window.smk:70-74`) on a **fixed grid of 100–500 kb windows**.
A locus figure spans the event plus 300 kb on each side — a 340 kb event is
940 kb wide — which matches no window and straddles several. So the four
stages are recomputed on the locus interval by calling the *same* tested
functions from `scripts/sliding_window.py`:

- `_fill_gaps_2d_nearest(sub_oe, gap_bin_mask)` — line 58
- `global_robust_zscore(matrix)` — line 40
- `scipy.ndimage.gaussian_filter` with `config["smoothing"]["sigma"]`

**The gap fill is reimplemented, not called.** `_fill_gaps_2d_nearest` is a
Python double loop, O(targets × sources). At the 25–125 bin windows it was
written for that is tolerable; at a 150–235 bin locus window it hung for over
two minutes at 100% CPU on the first end-to-end run. `plot_locus_heatmap.py`
therefore provides `fill_gaps_vectorized`, which reproduces the same masking
(fill candidates for 1–2 bin runs, hard mask for 3+, diagonal skip) using
`scipy.ndimage.distance_transform_edt`, and runs in about a second. A test
asserts the two agree on NaN placement and that every differing value still
comes from an equally near source — the two implementations break distance
ties differently, and that is the only permitted difference.

Gap bins come from
`results/window_scales/r4000/{scale}/windows/{sample}/{sample}__{chrom}_gaps.tsv`
(the same TSV `sliding_window.py` consumes), at the scale whose window size
brackets the locus. This is the one place the new code depends on a window
scale; the choice is recorded in the figure manifest so a reader can tell
which scale supplied the gap mask.

**Δ uses ln(O/E), never raw or balanced.** Sequencing depth and coverage
differ between samples; O/E is the only quantity already normalised for
distance decay and depth on both sides.

**Δ is computed from column 4 (Fill gap), with hard gaps restored to NaN** —
user decision 2026-10-26. 1–2 bin gaps are interpolated before the subtraction
because a single missing bin would otherwise produce a stripe that reads as a
difference when it is an artifact. Gaps of 3 or more bins are not interpolated
and stay NaN in Δ as well, so a large hole is never presented as a measured
difference. Δ therefore has no fill step of its own and is not "centred at
zero" in general; it is symmetric only where both samples have data.

## Interval

`[event_start − 300 kb, event_end + 300 kb]`, snapped inward to the 4 kb grid,
clipped to the smaller of the two chromosomes' lengths. Fixed bp, **not**
TAD-based — per user decision.

4 kb resolution throughout. No 20 kb companion figure in this rule.

## Colour policy

**Per figure, shared between A and B. Not global across loci.** — user decision
2026-10-26.

- Columns 1–6 each share the same `Normalize` object between A and B within
  that figure. Raw and ICE use pooled finite-cell P2–P98 limits. Signed
  Ln(O/E), Fill gap, Z-score and Gaussian use symmetric limits
  `[-max(abs(P2), abs(P98)), +max(abs(P2), abs(P98))]`, centred at zero.
  Masked/unavailable cells render grey `0.85`.
- Column 7 (Δ): symmetric `±max(abs(P1), abs(P99))`, `RdBu_r`-style diverging,
  `0` at white. The approved 2026-10-28 repair preserves these existing colour
  formulas; this paragraph reconciles the earlier all-six pooled-bounds wording.
- Colourbar geometry (length, tick count, position above the column) is
  identical across figures even though the numeric extents differ, so figures
  can be laid side by side without re-laying them out.

A global-across-loci norm was considered and rejected: in Hi-C it widens the
scale to accommodate the strongest locus and washes the rest out, which fights
the goal of seeing the difference in each figure. If a strictly
cross-locus-comparable version is ever needed, it is a separate pass that
pre-computes one norm per column and re-renders.

## Annotations on the figure

- White lines marking each sample's own boundary intervals inside the plotted
  window (as in the reference template). A's boundaries on the A row, B's on
  the B row — never cross-drawn, since the two samples' boundaries coincide
  only when the locus point falls inside a boundary in both
  (`strengthened_in_B`, `weakened_in_B`, `boundary_in_both`) and only for the
  intervals that contain it, not for every boundary in the window.

  Source: `results/tad_boundary_events/{comparison}.boundary_events.tsv`, the
  same table the existing plotter reads via `--boundary-events`
  (`scripts/plot_is_change_loci.py:40`). It carries `a_start`, `a_end`,
  `b_start`, `b_end` per event (`BOUNDARY_EVENT_COLUMNS`,
  `scripts/is_boundary_io.py`), which is exactly the per-sample interval pair
  the overlay needs. The annotated loci table alone is insufficient: it holds
  only the one matched event's boundary ids, not every boundary in a 940 kb
  window.
- A state chip in the figure suptitle, reading
  `{comparison}  {chrom}:{start}-{end}  ·  {point_state} / {point_source} / {evidence_tier}`
  (`state_chip()`, `scripts/plot_locus_heatmap.py:264`). It is text, not a
  coloured badge: the point state is the label a reader checks against the
  picture, and a colour family on top of it would be a second encoding to
  learn. The chip is indexed, not `.get(..., "")` — a row without
  `point_state` fails that locus visibly instead of rendering a blank chip
  that reads like a cosmetic glitch.
- The classified point itself is marked on every panel by a black dashed
  crosshair at `point_bp` (`POINT_COLOUR`). The mark is placed where the
  classifier actually looked, so a `point_source: event_start` figure shows a
  crosshair on the event edge rather than on the summit.
- IS curves are **not** in this figure. They are diagnostic content and are
  already produced by `plot_is_change_loci`. Putting 10 IS panels under a
  7-column grid makes the figure unpagable.

## Outputs

```
results/multiscale/r4000/{comparison}/is_change/locus_heatmaps/
├── batches.tsv                              # batch_id, region_id, and the
│                                            # per-locus identity fields
├── batch_{id}.manifest.tsv                  # one row per locus in that batch:
│                                            # locus_id, region_id, chrom,
│                                            # start, end, batch_id, status,
│                                            # gap_scale, png, pdf
├── batch_{id}/{comparison}_region_{region_id}_locus_{rank}_raw.png
├── batch_{id}/{comparison}_region_{region_id}_locus_{rank}_raw.pdf
└── prune_report.tsv                         # what prune removed and why
```

The filename carries `rank_within_region`, not `region_id` alone, because one
region can hold several primary loci (see *Identity of a locus*).

`status` is one of `ok`, `no_coverage`, `missing_cooler`, `too_wide`,
`no_boundary`, `failed`. A locus that fails still gets a grey placeholder image
and a manifest row — it never silently vanishes and never takes its batch down.

`too_wide` exists because `broad_shift` has no upper length bound: its only
constraint is a minimum of `max(3, ceil(scale_bp / 2 / resolution))` bases
(`scripts/is_change_detection.py:757`). A `broad_shift` longer than roughly
7.4 Mb would exceed `max_bins: 2000` at 4 kb. Such a locus is recorded with its
measured width in the manifest and rendered as an explicitly labelled
placeholder rather than silently coarsened to a different resolution.

## Rule structure

Three rules. The batch wildcard is unknown at parse time, so this is the
checkpoint pattern the repo already uses for `detect_cool_samples` and
`plot_knn_significant_heatmap`.

```python
checkpoint scan_locus_heatmap:
    input:  annotated loci table (primary tier)
    output: locus_heatmaps/batches.tsv
    # sorts, groups, writes batch_id per locus

rule plot_locus_heatmap_batch:
    input:  checkpoints.scan_locus_heatmap.get(**wildcards).batches,
            both samples' raw/iced coolers and oe npz (per chrom, expanded),
            gap TSVs, script
    output: batch_{batch_id}.manifest.tsv, batch_{batch_id}.done
            # PNG/PDF are side effects: their names are data-dependent
    threads: 1
    # loops serially over the batch's loci

rule prune_locus_heatmaps:
    input:  batches.tsv + every batch manifest + every batch .done
    output: prune_report.tsv
    # deletes PNGs/PDFs not present in the current manifests
```

### Why one job per batch, and not per locus

Target shape, per user: 50 loci per compute node; 500 loci → 10 jobs.

I tested Snakemake's own grouping on a throwaway workflow:

| Attempt | Submissions for 5 independent jobs |
|---|---|
| `group:` callable only | 5 — grouping names jobs but does not merge them |
| `--group-components` with a wildcard (`batch_*=1000`) | 5 — wildcards are not expanded |
| `--group-components batch_0=1000 batch_1=1000 batch_2=1000` | 3 — works, but names must be static |

The last row works but requires the operator to know `⌈N/50⌉` before
launching, which contradicts "the rule follows upstream". So batching is
expressed as **one job per batch** instead: `threads: 1`, one process, loci
handled serially inside it. Job count is `⌈N/50⌉` with no CLI flags, and
batch-internal serial + batch-parallel falls out naturally.

`loci_per_batch: 50` is a config key. Changing it changes batch ids, so every
batch is replotted and old paths are pruned — acceptable, since a change to
batching is a deliberate one-time cost.

### Why a separate prune rule instead of per-locus outputs

Declaring each PNG as an output would let Snakemake track it, but it would
also force one job per locus, which the node-batching requirement forbids.
So PNGs are side effects and staleness is handled explicitly:

- **Stale re-plotting is not a risk.** `plot_locus_heatmap_batch` depends on
  `batches.tsv`, which carries each locus's identity fields (not just its id).
  Any upstream change to the locus table changes that file and invalidates
  every batch. Coarse, but correct.
- **Orphan removal is the prune rule's job.** Snakemake never deletes an
  output that leaves the DAG, so `prune_locus_heatmaps` walks the output
  directory, keeps only files named in the current manifests, and records
  deletions in `prune_report.tsv`.

This satisfies both halves of the requirement — round-trip sync with upstream,
and an output directory that contains exactly the current loci.

## Configuration

New top-level block; `is_change.diagnostic_plot_top_n` is **not reused** —
it is validated as a positive integer (`scripts/is_change_config.py:90`) and
`config-yjwang25.yaml` sets it to `0`, which would raise `ConfigError`.

```yaml
locus_heatmap:
  enabled: true               # included in rule all; set false to skip
  loci_per_batch: 50          # one compute-node job per batch
  context_bp: 300000          # each side of the event
  resolution: 4000            # must equal top-level resolution
  panels: [raw, iced, ln_oe, gap_filled, zscore, gaussian, delta]
  colour_percentiles: [2, 98]
  delta_percentiles: [1, 99]
  dpi: 300
  formats: [png, pdf]
  gap_scale: w100             # window scale supplying the gap mask
  max_bins: 2000              # refuse absurdly wide windows
```

`enabled: true` puts the outputs in `rule all`, so a normal full run produces
figures. Setting it false in the config file is the escape hatch for runs that
only refresh upstream stages.

**Dependency on upstream annotation.** The input table only exists when
`is_boundary_annotation.enabled: true`. With annotation off and heatmaps on,
this rule would fail at DAG build with a missing-input error that does not say
why. The Snakefile therefore checks the pair at parse time and **prints a named
warning, then disables locus heatmaps for that run**. It does not raise: an
existing workflow test disables boundary annotation deliberately and expects
the other plotting rules to keep working, so a hard failure would break a
supported configuration.

## Non-goals

- No locus classification, no re-scoring, no re-thresholding.
- No cross-locus contact sheet or montage — one figure per locus, per user.
- No 20 kb / multi-resolution companion panel.
- No IS-curve panels inside the figure.
- No permutation or statistical panel.
- No change to `plot_is_change_loci` or its output contract. The existing
  diagnostic rule stays exactly as it is; this is a second, independent view.

## Anti-goals

- A figure whose two samples use different colour scales — comparability
  within a figure is the point.
- A figure that silently drops a locus, or that draws a blank where data was
  missing without saying so.
- A run that re-plots every locus because nothing tracked the input, or that
  leaves a removed locus's figure behind.

## Constraints

- `snakemake 8.30.0` is installed; `env/SNAP-HiC-Diff.yaml:15` requires ≥8.0.
- `matplotlib`, `cooler`, `numpy`, `scipy`, `pandas` are already in
  `env/SNAP-HiC-Diff.yaml` (lines 18–38). **No new dependencies.**
- Cluster submission goes through `config/dsub_submit.sh {threads} {rulename}`
  with `--executor cluster-generic` (`run_snakemake.sh`), so `{threads}` is the
  node's core request. Batches request 1.
- The worktree has no populated `results/`, so verification must be synthetic
  fixtures plus dry-runs until a real data directory is available.

## Verification

1. Unit tests on a synthetic 2-sample fixture: panel count and layout, one
   `Normalize` shared by A and B per column, Δ symmetrically centred for
   identical inputs, structural zeros masked to NaN rather than pooled as
   `ln(O/E) = 0`, placeholder rendering for each `status` value, interval
   clipping at chromosome ends, and two loci in one region writing two
   distinct files.
2. A batching test: N=137 → 3 batches of 50/50/37; N=501 → 11 batches; an
   upstream edit that removes a locus changes `batches.tsv` and orphans one
   figure; prune removes exactly that file and nothing else.
3. A workflow test asserting the three rules exist, that `rule all` includes
   them when `enabled: true`, and that `enabled: false` removes them.
4. A configuration test: `locus_heatmap.enabled: true` together with
   `is_boundary_annotation.enabled: false` does not fail at DAG build. The
   Snakefile checks the pair at parse time, prints a
   `WARNING[LOCUS_HEATMAP_CONFIG_INVALID]` line naming the conflict, and
   disables locus heatmaps for that run, so the rest of the DAG still builds.
5. Dry-run on the real config, then a real run on one comparison if a
   populated `results/` is available; the first real batch of 5 loci is timed
   to calibrate `loci_per_batch`.

## Open item for the builder

The gap-mask scale (`gap_scale: w100`) is the one place this design picks a
scale by convention rather than by measurement. If loci vary enough that one
scale's gap mask is wrong for another, the mask should become per-locus (pick
the scale whose window size is closest to the locus width) and the choice
recorded per figure. Start fixed, revisit if the figures show mask artifacts.
