# Multiscale IS-change Locus Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (- [ ]) syntax for tracking.

**Goal:** Add a Snakemake stage that converts final KNN-plus-Meltron windows into merged candidate regions and calls missingness-safe, multiscale IS-change loci without using TAD boundaries.

**Architecture:** Keep domain logic pure and separate from I/O: configuration validation, candidate selection/merging, and IS scoring/classification/clustering live in focused Python modules. CLI wrappers write TSV/BED/plot artifacts. A new Snakemake rule file runs the wrappers after the current cworld IS and Meltron stages.

**Tech Stack:** Python 3.10+, pandas, NumPy, SciPy, cooler, matplotlib, pytest, Snakemake 8+, existing env/SNAP-HiC-Diff.yaml.

## Global Constraints

- Input bin resolution is 4,000 bp. IS scales are 32, 60, 92, 120, 152, 180, 212, 240, 272, and 300 kb.
- cworld IS is already a normalized log2 score. Never log-transform IS again.
- IS equal to zero is observed data. Only non-finite IS and non-finite cooler balancing weights are missing.
- Preserve 0-based half-open genomic coordinates; do not delete bins, impute NA, substitute zero, or smooth across gaps.
- The candidate set is the intersection of any raw KNN empirical P value below 0.05 and Meltron best score at least 5.0. Do not add KNN/Meltron scores to IS evidence.
- Scale bands are small: 32/60/92 kb; medium: 120/152/180 kb; large: 212/240/272/300 kb. A primary IS-change call needs at least two bands.
- Primary output is IS-change locus or IS-change interval. This stage must not call a TAD boundary, SV, P value, or biological significance result.

---

## Planned Files

| File | Responsibility |
| --- | --- |
| scripts/is_change_config.py | Parse and validate the new configuration. |
| scripts/is_change_candidates.py | Pure KNN/Meltron selection and interval merging. |
| scripts/build_is_change_candidates.py | Candidate-regions CLI. |
| scripts/is_change_detection.py | Pure masks, scoring, geometry labels, and cross-scale clustering. |
| scripts/call_is_change_loci.py | IS/cooler I/O and event/mask artifact CLI. |
| scripts/plot_is_change_loci.py | Diagnostic plotting CLI. |
| rules/is_change.smk | Candidate, caller, and plotting rules. |
| config/config.yaml | The IS-change parameter block. |
| Snakefile | Includes the new rules and targets. |
| test/is_change/ | Unit, CLI, and rule-wiring tests. |

### Task 1: Add validated IS-change configuration

**Files:**
- Create: scripts/is_change_config.py
- Modify: config/config.yaml
- Create: test/is_change/test_is_change_config.py

**Interfaces:**
- Consumes: top-level config and CworldISSettings from cworld_is_config.py.
- Produces: ISChangeSettings and parse_is_change_settings(config, cworld_settings).

- [ ] **Step 1: Write the failing configuration tests**

~~~python
from cworld_is_config import parse_cworld_is_settings
from is_change_config import ConfigError, parse_is_change_settings

def test_parses_scales_and_bands(valid_config):
    cworld = parse_cworld_is_settings(valid_config)
    settings = parse_is_change_settings(valid_config, cworld)
    assert settings.resolution_bp == 4000
    assert settings.merge_gap_bp == 0
    assert settings.min_primary_scale_bands == 2
    assert settings.scale_bands["small"] == (32000, 60000, 92000)

@pytest.mark.parametrize(
    ("mutate", "message"),
    [
        (lambda c: c["is_change"].update(merge_gap_bp=1), "merge_gap_bp"),
        (lambda c: c["is_change"].update(high_percentile=1.0), "high_percentile"),
        (lambda c: c["is_change"].update(min_flank_valid_fraction=0.79), "min_flank_valid_fraction"),
        (lambda c: c["is_change"].update(scale_bands={"small": [32000]}), "partition"),
    ],
)
def test_rejects_invalid_values(valid_config, mutate, message):
    mutate(valid_config)
    with pytest.raises(ConfigError, match=message):
        parse_is_change_settings(valid_config, parse_cworld_is_settings(valid_config))
~~~

- [ ] **Step 2: Run the failing test**

Run:

~~~bash
pytest test/is_change/test_is_change_config.py -q
~~~

Expected: collection fails because is_change_config does not exist.

- [ ] **Step 3: Add configuration and the parser**

Add this block after meltron in config/config.yaml:

~~~yaml
is_change:
  raw_knn_pvalue_threshold: 0.05
  meltron_score_threshold: 5.0
  merge_gap_bp: 0
  context_bp: 300000
  local_radius_bins: 1
  min_local_valid_fraction: 0.6666666667
  flank_fraction_of_scale: 0.25
  min_flank_bins: 2
  min_flank_valid_fraction: 0.80
  max_missing_run_bins: 1
  high_percentile: 0.95
  broad_percentile: 0.90
  spatial_cluster_tolerance_bp: 12000
  min_primary_scale_bands: 2
  scale_bands:
    small: [32000, 60000, 92000]
    medium: [120000, 152000, 180000]
    large: [212000, 240000, 272000, 300000]
  diagnostic_plot_top_n: 50
~~~

Implement this exact public contract:

~~~python
@dataclass(frozen=True)
class ISChangeSettings:
    resolution_bp: int
    scales_bp: tuple
    scale_bands: dict[str, tuple]
    raw_knn_pvalue_threshold: float
    meltron_score_threshold: float
    merge_gap_bp: int
    context_bp: int
    local_radius_bins: int
    min_local_valid_fraction: float
    flank_fraction_of_scale: float
    min_flank_bins: int
    min_flank_valid_fraction: float
    max_missing_run_bins: int
    high_percentile: float
    broad_percentile: float
    spatial_cluster_tolerance_bp: int
    min_primary_scale_bands: int
    diagnostic_plot_top_n: int

def parse_is_change_settings(
    config: Mapping[str, Any], cworld_settings: CworldISSettings
) -> ISChangeSettings:
    raw = config["is_change"]
    scalar_keys = (
        "raw_knn_pvalue_threshold", "meltron_score_threshold", "merge_gap_bp",
        "context_bp", "local_radius_bins", "min_local_valid_fraction",
        "flank_fraction_of_scale", "min_flank_bins", "min_flank_valid_fraction",
        "max_missing_run_bins", "high_percentile", "broad_percentile",
        "spatial_cluster_tolerance_bp", "min_primary_scale_bands",
        "diagnostic_plot_top_n",
    )
    validate_is_change_config(raw, cworld_settings)
    return ISChangeSettings(
        resolution_bp=cworld_settings.source_resolution_bp,
        scales_bp=tuple(cworld_settings.is_distances_bp),
        scale_bands={name: tuple(scales) for name, scales in raw["scale_bands"].items()},
        **{key: raw[key] for key in scalar_keys},
    )
~~~

The body must require exactly three named bands, require their flattened values to equal cworld_settings.is_distances_bp, require merge_gap_bp equal zero, require context_bp at least the largest scale, require fractions and percentiles strictly between zero and one, require high_percentile greater than broad_percentile, require positive integer sizes, and require the cluster tolerance to be divisible by resolution_bp.

- [ ] **Step 4: Run tests**

Run:

~~~bash
pytest test/is_change/test_is_change_config.py -q
~~~

Expected: PASS.

- [ ] **Step 5: Commit**

~~~bash
git add config/config.yaml scripts/is_change_config.py test/is_change/test_is_change_config.py
git commit -m "feat: add IS-change configuration"
~~~

### Task 2: Select and merge final candidate windows

**Files:**
- Create: scripts/is_change_candidates.py
- Create: scripts/build_is_change_candidates.py
- Create: test/is_change/test_is_change_candidates.py

**Interfaces:**
- Consumes: KNN columns chrom, window_id, window_start, window_end, and exactly five columns ending in _empirical_pvalue; Meltron columns chrom, start, end, ID, meltron_best_score.
- Produces: select_final_windows(knn, meltron, settings) and merge_candidate_windows(selected, settings).
- CLI: build_is_change_candidates.py --knn-enriched PATH --meltron-merged PATH --config PATH --out PATH --log PATH.

- [ ] **Step 1: Write the failing selection and merging tests**

~~~python
def test_selects_raw_knn_and_meltron_intersection(settings):
    knn = pd.DataFrame([
        {"chrom": "chr1", "window_id": 1, "window_start": 0, "window_end": 300000,
         "MSE_empirical_pvalue": 0.01, "d_SSIM_empirical_pvalue": 0.8, "d_Spearman_empirical_pvalue": 0.8, "tw_score_empirical_pvalue": 0.8, "d_NCC_empirical_pvalue": 0.8},
        {"chrom": "chr1", "window_id": 2, "window_start": 300000, "window_end": 600000,
         "MSE_empirical_pvalue": 0.8, "d_SSIM_empirical_pvalue": 0.8, "d_Spearman_empirical_pvalue": 0.8, "tw_score_empirical_pvalue": 0.8, "d_NCC_empirical_pvalue": 0.8},
    ])
    meltron = pd.DataFrame([
        {"chrom": "chr1", "start": 0, "end": 300000, "ID": "chr1_1", "meltron_best_score": 6.0},
        {"chrom": "chr1", "start": 300000, "end": 600000, "ID": "chr1_2", "meltron_best_score": 6.0},
    ])
    selected = select_final_windows(knn, meltron, settings)
    assert selected["window_id"].tolist() == [1]

def test_merges_touching_but_not_positive_gap(settings):
    selected = pd.DataFrame([
        {"chrom": "chr1", "window_id": 1, "window_start": 0, "window_end": 300000,
         "ID": "chr1_1", "meltron_best_score": 5.2, "MSE_empirical_pvalue": 0.01},
        {"chrom": "chr1", "window_id": 2, "window_start": 300000, "window_end": 600000,
         "ID": "chr1_2", "meltron_best_score": 7.0, "MSE_empirical_pvalue": 0.02},
        {"chrom": "chr1", "window_id": 3, "window_start": 604000, "window_end": 904000,
         "ID": "chr1_3", "meltron_best_score": 8.0, "MSE_empirical_pvalue": 0.03},
    ])
    regions = merge_candidate_windows(selected, settings)
    assert regions[["region_start", "region_end", "n_candidate_windows"]].to_dict("records") == [
        {"region_start": 0, "region_end": 600000, "n_candidate_windows": 2},
        {"region_start": 604000, "region_end": 904000, "n_candidate_windows": 1},
    ]
    assert regions.loc[0, "max_meltron_best_score"] == 7.0
~~~

Add cases for overlap, chromosome boundaries, exact score 5.0, missing or non-five P-value schema, duplicate join keys, and every metric's regional minimum P value.

- [ ] **Step 2: Run the failing tests**

~~~bash
pytest test/is_change/test_is_change_candidates.py -q
~~~

Expected: collection fails because is_change_candidates does not exist.

- [ ] **Step 3: Implement strict selection and coordinate-safe merging**

Use the exact join and selection core:

~~~python
KNN_COORDS = ["chrom", "window_start", "window_end"]

def select_final_windows(knn, meltron, settings):
    p_columns = sorted(c for c in knn.columns if c.endswith("_empirical_pvalue"))
    if len(p_columns) != 5:
        raise ValueError("KNN input must contain exactly five empirical P-value columns")
    knn = knn.copy()
    knn["knn_any_raw_pvalue_pass"] = (
        knn[p_columns] < settings.raw_knn_pvalue_threshold
    ).any(axis=1)
    meltron = meltron.rename(columns={"start": "window_start", "end": "window_end"})
    merged = knn.merge(
        meltron, on=KNN_COORDS, how="inner", validate="one_to_one"
    )
    return merged.loc[
        merged["knn_any_raw_pvalue_pass"]
        & (merged["meltron_best_score"] >= settings.meltron_score_threshold)
    ].sort_values(KNN_COORDS, kind="stable").reset_index(drop=True)
~~~

Scan each chromosome in order. Extend the current region only when next window_start is at most current region_end. Persist region_id, member_window_ids, member_ids, n_candidate_windows, max_meltron_best_score, and min_<metric> values. The CLI writes atomically with a temporary sibling file and os.replace so invalid input cannot replace an old valid output.

- [ ] **Step 4: Run tests**

~~~bash
pytest test/is_change/test_is_change_candidates.py -q
~~~

Expected: PASS, including CLI output schema and sorting tests.

- [ ] **Step 5: Commit**

~~~bash
git add scripts/is_change_candidates.py scripts/build_is_change_candidates.py test/is_change/test_is_change_candidates.py
git commit -m "feat: build merged IS-change candidates"
~~~

### Task 3: Implement pure multiscale IS scoring and event classification

**Files:**
- Create: scripts/is_change_detection.py
- Create: test/is_change/test_is_change_detection.py

**Interfaces:**
- Consumes: a fixed-coordinate chromosome/scale IS A series, IS B series, A/B balanced-bin masks, scale, and ISChangeSettings.
- Produces: build_valid_mask, score_scale, classify_scale_events, and cluster_multiscale_events.

- [ ] **Step 1: Write failing synthetic curve tests**

~~~python
def test_zero_is_is_valid_but_nan_is_is_missing():
    a = np.array([0.0, np.nan, -1.0, -1.0])
    b = np.array([0.0, 0.2, 1.0, 1.0])
    valid = build_valid_mask(a, b, np.ones(4, bool), np.ones(4, bool))
    assert valid.tolist() == [True, False, True, True]

def test_transition_is_localized_at_state_change(settings):
    z = np.array([-2., -2., -2., -2., 2., 2., 2., 2.])
    events = classify_scale_events(score_track_from_z(z, 4000, 32000, settings))
    assert events.loc[events["event_type"] == "transition", "summit"].tolist() == [16000]

def test_pulse_is_not_a_transition(settings):
    z = np.array([0., 0., 0., 3., 3., 0., 0., 0.])
    events = classify_scale_events(score_track_from_z(z, 4000, 32000, settings))
    assert set(events["event_type"]) == {"focal_pulse"}

def test_scales_from_one_band_are_not_independent_support(settings):
    events = pd.DataFrame([
        {"chrom": "chr1", "scale_bp": 32000, "summit": 100000, "event_type": "transition"},
        {"chrom": "chr1", "scale_bp": 60000, "summit": 104000, "event_type": "transition"},
    ])
    clustered = cluster_multiscale_events(events, settings)
    assert clustered.loc[0, "support_scale_bands"] == "small"
    assert clustered.loc[0, "confidence_tier"] == "single_band_preliminary"
~~~

Add tests for singleton spikes, broad intervals, an 80% valid flank, a two-bin invalid run, two-band primary calls, clustering within 12 kb, distant loci, and compatible transition/pulse evidence producing mixed.

- [ ] **Step 2: Run failing tests**

~~~bash
pytest test/is_change/test_is_change_detection.py -q
~~~

Expected: collection fails because is_change_detection does not exist.

- [ ] **Step 3: Implement masks and scores without interpolation**

Implement these contracts:

~~~python
def build_valid_mask(is_a, is_b, balanced_a, balanced_b):
    return (
        np.isfinite(is_a) & np.isfinite(is_b)
        & balanced_a.astype(bool) & balanced_b.astype(bool)
    )

def robust_zscore(delta, valid):
    out = np.full(delta.shape, np.nan, dtype=float)
    values = delta[valid]
    median = np.median(values)
    mad = np.median(np.abs(values - median))
    out[valid] = 0.0 if mad == 0 else (values - median) / (1.4826 * mad)
    return out

def flank_bins(scale_bp, settings):
    return max(
        settings.min_flank_bins,
        round(scale_bp * settings.flank_fraction_of_scale / settings.resolution_bp),
    )
~~~

For each valid center bin, calculate:
- amplitude: median absolute Z in the configured central radius only when enough bins are valid;
- transition: absolute left/right median Z difference only when each fixed genomic flank reaches the valid fraction and has no invalid run longer than max_missing_run_bins;
- pulse: center Z minus the joint flank median under those same flank requirements.

Compute percentiles from only evaluable positions on the chromosome and scale. Do not call SciPy smoothing or fill missing values.

- [ ] **Step 4: Implement non-opaque labels and clustering**

Use this ordering for each per-scale coordinate:

~~~python
def label_event(row, settings):
    high_a = row.amplitude_percentile >= settings.high_percentile
    high_c = row.transition_percentile >= settings.high_percentile
    high_p = row.pulse_percentile >= settings.high_percentile
    if high_a and high_c and high_p:
        return "mixed"
    if high_c and row.amplitude_percentile >= settings.broad_percentile:
        return "transition"
    if high_a and high_p:
        return "focal_pulse"
    return None
~~~

Create broad_shift from maximal amplitude runs above broad_percentile after removing point-like events. Require run length at least max(3, ceil(scale_bp divided by two resolution_bp)). Cluster point summits within spatial_cluster_tolerance_bp and broad intervals only when they overlap. Count a scale band once. A cluster is primary only with at least min_primary_scale_bands distinct bands.

Choose point summits deterministically: most bands; then median transition percentile for transition, median pulse percentile for focal_pulse, or median minimum of amplitude/transition/pulse for mixed; then lowest genomic coordinate.

- [ ] **Step 5: Run tests**

~~~bash
pytest test/is_change/test_is_change_detection.py -q
~~~

Expected: PASS.

- [ ] **Step 6: Commit**

~~~bash
git add scripts/is_change_detection.py test/is_change/test_is_change_detection.py
git commit -m "feat: score multiscale IS changes"
~~~

### Task 4: Add caller and plotting CLIs

**Files:**
- Create: scripts/call_is_change_loci.py
- Create: scripts/plot_is_change_loci.py
- Create: test/is_change/test_call_is_change_loci.py
- Create: test/is_change/test_plot_is_change_loci.py

**Interfaces:**
- Caller CLI: call_is_change_loci.py --candidate-regions PATH --is-a PATH --is-b PATH --cool-a PATHS --cool-b PATHS --config PATH --out-primary PATH --out-preliminary PATH --out-masked PATH --log PATH.
- Plot CLI: plot_is_change_loci.py --primary PATH --candidate-regions PATH --is-a PATH --is-b PATH --config PATH --outdir PATH --manifest PATH.
- Outputs: primary loci TSV, single-band TSV, masked BED with reason, and diagnostic plot manifest.

- [ ] **Step 1: Write failing CLI tests with miniature balanced coolers**

~~~python
def test_caller_keeps_zero_and_masks_invalid_weight(tmp_path, config_path):
    cool_a, cool_b = make_balanced_coolers(
        tmp_path,
        weights_a=[1.0, np.nan, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        weights_b=[1.0] * 8,
    )
    write_all_scale_is_tracks(
        tmp_path,
        is_a=[0.0, 0.1, -1, -1, 1, 1, 1, 1],
        is_b=[0.0, 0.1, 1, 1, -1, -1, -1, -1],
    )
    write_candidate_regions(tmp_path, [("chr1", 0, 32000)])
    result = run_caller(tmp_path, config_path, cool_a, cool_b)
    assert result.returncode == 0, result.stderr
    masked = pd.read_csv(tmp_path / "masked.bed", sep="\t", header=None)
    assert (masked[1] == 4000).any()
    primary = pd.read_csv(tmp_path / "primary.tsv", sep="\t")
    assert (primary["mask_status"] == "clean").all()

def test_plot_manifest_contains_existing_pngs(tmp_path, primary_fixture):
    result = run_plotter(tmp_path, primary_fixture)
    assert result.returncode == 0, result.stderr
    paths = pd.read_csv(tmp_path / "plots" / "manifest.tsv", sep="\t")["plot_path"]
    assert all(Path(path).is_file() for path in paths)
~~~

Create test coolers with cooler.create_cooler at 4 kb and a weight column. Include all ten IS scales, a two-band transition, a one-band pulse, broad_shift, and no-valid-center cases.

- [ ] **Step 2: Run failing CLI tests**

~~~bash
pytest test/is_change/test_call_is_change_loci.py test/is_change/test_plot_is_change_loci.py -q
~~~

Expected: collection fails because the scripts do not exist.

- [ ] **Step 3: Implement caller schema, cooler masks, and atomic output**

Require IS columns chrom, viewpoint, IS_distance, IS. Require one IS value per chrom/viewpoint/scale in each track; require configured scales; require bin starts on grid. Join cooler bins to IS using chrom/start and derive availability from finite weight, not from IS.

Write primary and preliminary TSVs with exactly these columns even when empty:

~~~python
PRIMARY_COLUMNS = [
    "comparison", "region_id", "chrom", "event_start", "event_end", "summit",
    "is_change_type", "confidence_tier", "support_scale_bands", "support_scales",
    "max_amplitude_percentile", "max_transition_percentile", "max_pulse_percentile",
    "broad_shift_length_bp", "mask_status", "coverage_state_summary", "rank_within_region",
]
~~~

For every merged candidate region, extract configured context but restrict reported events to the core interval. Write masked core bins as BED4 reasons selected from A_EMPTY, B_EMPTY, BOTH_EMPTY, IS_NA_A, IS_NA_B, and FLANK_COVERAGE. Use temporary sibling files plus os.replace only after all tables validate and sort.

- [ ] **Step 4: Implement diagnostic plots**

For the top diagnostic_plot_top_n primary events, make one PNG per region. Draw one row per scale with A/B IS, delta IS, and availability. Shade the core region, gray unavailable bins, and overlay summit or broad interval in red. The plotter reads primary loci and tracks only; it must not call TAD or modify results.

- [ ] **Step 5: Run CLI tests**

~~~bash
pytest test/is_change/test_call_is_change_loci.py test/is_change/test_plot_is_change_loci.py -q
~~~

Expected: PASS. Zero is valid, invalid weights are masked, a two-band event enters primary output, and each manifest path exists.

- [ ] **Step 6: Commit**

~~~bash
git add scripts/call_is_change_loci.py scripts/plot_is_change_loci.py test/is_change/test_call_is_change_loci.py test/is_change/test_plot_is_change_loci.py
git commit -m "feat: call and plot IS-change loci"
~~~

### Task 5: Integrate with Snakemake and run regressions

**Files:**
- Create: rules/is_change.smk
- Modify: Snakefile
- Create: test/is_change/test_is_change_workflow.py

**Interfaces:**
- Consumes: existing KNN-enriched, Meltron-merged, cworld IS, and per-chromosome balanced cooler outputs.
- Produces: results/is_change/{comparison}/ artifacts and results/figures/is_change/{comparison}/manifest.tsv.

- [ ] **Step 1: Write failing rule-wiring tests**

~~~python
def test_snakefile_includes_is_change_rules():
    text = (REPO / "Snakefile").read_text()
    assert 'include: "rules/is_change.smk"' in text
    assert "_is_change_loci.tsv" in text

def test_rule_uses_existing_handoffs():
    text = (REPO / "rules" / "is_change.smk").read_text()
    assert "_knn_enriched.tsv" in text
    assert "_meltron_merged.tsv" in text
    assert "_IS.tsv" in text
    assert "_iced.cool" in text
    assert "call_is_change_loci.py" in text
~~~

- [ ] **Step 2: Run failing workflow tests**

~~~bash
pytest test/is_change/test_is_change_workflow.py -q
~~~

Expected: FAIL because the rule file is absent.

- [ ] **Step 3: Create rules and targets**

Add a helper to Snakefile:

~~~python
def get_comparison_is_file(comparison, member_index):
    sample = get_pair_samples(comparison)[member_index]
    return OUTDIR + "/IS/{0}/{0}_IS.tsv".format(sample)
~~~

Create three rules in rules/is_change.smk:
1. build_is_change_candidates consumes KNN-enriched plus Meltron-merged and writes results/is_change/{comparison}/{comparison}_candidate_regions.tsv;
2. call_is_change_loci consumes regions, both IS files, all CHROMS cooler files for both samples, and writes primary/preliminary/masked outputs;
3. plot_is_change_loci consumes primary, regions, and both IS files, then writes results/figures/is_change/{comparison}/manifest.tsv.

Each rule uses env/SNAP-HiC-Diff.yaml, passes config/config.yaml to its script, has a comparison-specific log under results/logs/is_change, and uses get_comparison_is_file for IS paths. Add an include for rules/is_change.smk after rules/meltron.smk. Add primary loci TSV and plot manifest expansions to rule all.

- [ ] **Step 4: Run focused and workflow verification**

~~~bash
pytest test/is_change -q
snakemake -npr
~~~

Expected: all new tests pass, and dry-run schedules candidate construction after Meltron, caller after IS merge, and plotter after primary loci for every configured comparison.

- [ ] **Step 5: Run affected regression tests**

~~~bash
pytest test/cworld_is/test_cworld_is_config.py test/cworld_is/test_convert_cworld_is.py test/meltron/test_prepare_meltron_intervals.py test/meltron/test_merge_meltron_scores.py -q
~~~

Expected: PASS. The new stage only consumes existing cworld/Meltron artifacts.

- [ ] **Step 6: Commit**

~~~bash
git add rules/is_change.smk Snakefile test/is_change/test_is_change_workflow.py
git commit -m "feat: add IS-change workflow stage"
~~~

## Final Verification and Handoff

- [ ] Run git status --short and ensure no unrelated worktree changes are staged.
- [ ] Run pytest test/is_change -q and the Task 5 regression command.
- [ ] Run snakemake -npr and verify IS-change targets are reachable.
- [ ] Manually inspect candidate_regions.tsv, primary loci, preliminary loci, masked BED, and top-ranked diagnostic plots for one real comparison.
- [ ] Do not add TAD calling, TAD intersections, SV calling, biological P values, or population-level claims in this implementation cycle.