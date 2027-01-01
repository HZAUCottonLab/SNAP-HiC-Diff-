# Reference Shadow 26chr — frozen specification (v1, 2026-12-31)

Scope: dual-coordinate (L128 grid vs each assembly's own grid) local-genotype R² of 20 kb insulation,
26 chromosomes, 29 assemblies, plus a 3-tier polymorphic-TE bridge. Code lives in this directory; every
runtime output goes under `outputs/ref_shadow_26chr/` (`RS_OUT_ROOT`; `rs_common.out_path` refuses any
other path and every read-only root). Constants are in `rs_common.py` and are part of this spec.

## 0 Files

| file | role |
|---|---|
| rs_common.py | constants, sample sets, cohorts, paths, Genome grid, detrending, IS readers |
| rs_liftover.py | PAF parsing, base-exact CIGAR index (fwd/rev), per-sample scan, legacy Lift (A01 bridge only) |
| rs_geno.py | biallelic SNP dosages from the imputed VCFs, cached per chromosome |
| rs_stats.py | bases (Gram eigensolver + exact SVD fallback), R², permutations, exact permutation expectation, FDR, block bootstrap, shadow summary, split-half helpers |
| rs_analysis.py | Layer 0, sliding-window screen, LOCO PCs, cohort evaluation (complete + partial), bin sets, CV, TE-tier statistics, cluster-robust OLS |
| rs_events.py | event catalogue (Stage-0 clusters, PAF CIGAR/gaps, PAV VCF), TE fractions, minimap2 ALT classification, tiers |
| rs_bridge.py | exact port of `update_dual_coord_29samples.py` (A01) |
| rs_pipeline.py | formal run (orchestration, tables, SUCCESS.json) |
| rs_figures.py / rs_report.py | 3 figures (PNG+PDF 300 dpi, Okabe-Ito) / REPORT_zh.md |
| test_synthetic.py | Tests 1–7 → `selftest/PASSED.json` (Test 5 = miniature end-to-end run) |
| run_selftest.sh / run_26chr_formal.sh | Donau ARM jobs (4 / 16 cores, `timeout -k 60 1740` / `timeout -k 60 5340`, hard kill 1800 / 5400 s, §10 B6) |
| make_provenance.py | writes PROVENANCE.json and SHA256SUMS (login node, stat only) |

## 1 Module 1 — liftover and technical controls

* Primary syntenic PAF block: `tp:A:P`, qname == tname, mapq ≥ 20, min(qe−qs, te−ts) ≥ 10 kb. Interval
  lookup by sorted starts + prefix-max end (no ±2-block search window, no blind spot).
* Forward L128→own: base-exact CIGAR walk; NaN (status 3) inside D ≥ 50 bp; status 1 outside blocks;
  status 2 where ≥ 2 primary blocks overlap. Minus strand: q = qe − 1 − walk. Small D (< 50 bp) maps to
  the deletion boundary.
* Reverse own→L128: NaN inside I ≥ 50 bp; otherwise symmetric.
* Own-coordinate phenotype: own native 20 kb IS detrended on the own grid, read at own bin
  floor(fwd(L128 bin midpoint) / 20 kb).
* Legacy block-linear Lift (mapq ≥ 5, query aln ≥ 4 kb, idx±2, linear interpolation) only in the A01 bridge.
* Control A: L128 bin midpoint → own → L128; % of forward-mapped bins with |Δbin| = 0 and ≤ 1, per
  sample × chromosome (29 × 26), `controlA_roundtrip_29x26.tsv`.
* Control B: L128 cworld (120 kb window, 4 kb → 20 kb as the mean of 5 bins with ≥ 3 finite) vs Features
  native 20 kb IS (100 kb window), both detrended; per chromosome Pearson, Spearman, variance fraction
  explained by a linear fit.

## 2 Module 2 — detrending, Layer 0, screen, evaluation

* Detrend: mask bins b ≤ 30 or b ≥ n − 30 (legacy `ok` rule), then subtract the 51-bin moving mean
  (needs ≥ 25 finite bins). Own assemblies are detrended on their own grid before the lookup.
* Layer 0 (bins removed from every analysis): chromosome ends; bins where < 80 % of the 29 assemblies
  have forward status 0; ±5 bins around every start/end of: all `INV_position.bed` rows (169), all
  `rearrangement_ld.tsv` INV rows (61), `TRA_position.bed` and `rearrangement_ld.tsv` TRA rows ≥ 50 kb
  (612 of 8,580 bed rows), and
  primary PAF blocks on each assembly's minority strand with target span ≥ 50 kb.
* Screen cohorts: 252 L (the 266 L in the SNP VCF minus the 14 L assemblies) and 249 (also minus L211,
  L251, L282). Screen-valid bin: IS finite in every screen sample and not end-masked.
* Screen model: C0 = [1, log10 cis_M, short_frac_lt20kb, trans_frac, dup_frac, 10 LOCO PCs]
  (LOCO: thinned 1-in-20 SNPs with 0.05 < MAF < 0.95 in the screen cohort, standardised, K = Σ_{c'≠c} K_c').
  Local window: SNPs with 0.05 < MAF < 0.95 in the screen cohort within ±10 bins; ≥ 15 SNPs; basis = top-3
  left singular vectors of P0·X (P0 = I − Q0Q0ᵀ), computed from the sliding raw Gram via eigh; a window
  is decisive iff λ1 > 1e-9 and λ3 ≥ 1e-8 λ1, else exact thin SVD (rank tol max(n, m)·eps·σ1, k_eff =
  min(3, rank)). R² = ‖Q_Sᵀ y‖² / ‖y‖², y = P0·IS.
* Screen null: 200 whole-sample permutations (seed 20261231, same permutation for every bin); empirical
  q(t) = min_{t'≤t} mean_p #{perm ≥ t'} / #{obs ≥ t'} on the screen universe (screen-valid ∩ Layer 0).
* Evaluation (29 assemblies, `Primary_29_LH_adj`): C_eval = [1, I(H)], k = 2 local PCs of the window
  (same SNP rows as the 252 screen) refitted in the cohort from the raw 29 × 29 window Gram; 1000
  stratified permutations (L within L, H within H, seed 20261231). Bin universe: Layer 0 ∩ IS finite in
  both coordinates for every cohort sample (complete cohort) ∩ k_eff ≥ 1.
* For a fixed bin set B: real = median R²; null = mean over permutations of the permutation median;
  ΔR² = real − null for L128 and own (also mean-based). Shadow = 1 − ΔR²_own/ΔR²_L, reported only when
  ΔR²_L > 0.005 and |B| ≥ 10, else `unestimable_low_signal`. 1000 1-Mb block bootstraps (seed 20261232):
  medians re-weighted, null re-centred with the re-weighted median of per-bin permutation means; CI =
  2.5–97.5 %; two-sided percentile P for ΔL − Δown, plus a 1000-flip block sign-flip P.
* Sensitivity cohorts: `Legacy_29_unadj` (intercept only, unstratified), `ICE27_LH_adj` (−L129, L248),
  `Clean22_LH_adj` (−H1410, L134, L158, L201, L230, L289, L319), `Cultivated14_L_only` (14 L, intercept),
  `Partial_24to29_LH_adj` (per bin the samples finite in both coordinates, ≥ 24, grouped by mask pattern).
  Each × screen 252/249 × {FDR<0.05, R²>0.30, Top5%, Top10%} in table 4.
* A01 bridge (`rs_bridge.py`): verbatim legacy cisq model on CHK `geno.npz`/`is301.npz` (266 L, ≥ 8 SNPs,
  top-3, R² > 0.30), legacy Lift, k = 2 centring-only refit, 200 permutations. Must reproduce n = 426,
  attenuation 0.816293 (|Δ| < 1e-6); 252 L (drop the 14 L) soft check ≈ 398 / 0.827. My cworld reader is
  cross-checked against is301 X (max |Δ| reported).

## 3 Module 3 — thresholds, subgenomes, split-half CV

* Sets on the screen universe: R² ≥ 0, > 0.05 … > 0.40 (step 0.05); top 50/20/10/5/2/1 %; q < 0.10/0.05/0.01;
  plus Top 10 % within chromosome.
* Per chromosome shadow for FDR<0.05, Top10 % (genome-wide), Top10 % within chromosome, R² > 0.2, R² > 0.3;
  At vs Dt: Mann-Whitney on per-chromosome shadows, Wilcoxon on the 13 homoeolog pairs, pooled subgenome
  summaries.
* CV: 250 stratified splits on the L128 grid, 60 on each native grid (A = 7 L + 7 H, B = 7 L + 8 H, seed 20261233), both directions (500
  evaluations). Per half: L/H-adjusted R² and the exact within-stratum permutation expectation (closed
  form, no Monte Carlo); excess = R² − E. Forward selects the top q of discovery L128 excess, reverse the
  top q of discovery own excess (mode `excess`; mode `raw` uses raw R²), q ∈ {20, 10, 5, 2} %;
  δ_fwd = 1 − dO/dL, δ_rev = 1 − dL/dO on the validation half (medians), Δδ_asym = δ_fwd − δ_rev.
  Block-bootstrap CI of the mean Δδ: 200 replicates over 50 evaluations (25 seeded splits × 2 directions),
  selections fixed.
* Grid-origin check (canonical non-L128 grids L021, H1389): CV restricted to bins whose midpoint maps
  within ±2 kb of an own-bin centre (phase-aligned) or > 8 kb from it (phase-offset) in that assembly.

## 4 Module 4 — TE bridge

* Source 1: Stage-0 `clusters.tsv` (te_frac from Stage-0) + per-assembly PAF CIGAR D/I of every length
  ≥ 50 bp + co-linear gaps 50 bp–100 kb, TE fraction from panEDTA2 GFF (L128 GFF for D, own GFF over the
  own interval for I; non-TE classes Simple_repeat, Low_complexity, Satellite, rRNA, tRNA excluded),
  merged across assemblies (D: overlap; I: junctions within 100 bp; te = carrier mean, te_max = max),
  minus events overlapping a Stage-0 cluster (±500 bp, size ratio 0.5–2).
* Source 2: PAV VCF, FILTER PASS, max |ΔL| ≥ 50, L call rate ≥ 0.8, 0.01 ≤ AF(L) ≤ 0.99, minus overlaps with
  Source 1 (same rule). Deletion te = L128 GFF overlap; insertion te = minimap2 (2.28 ARM, `-c -N 50 -k 11
  -w 5`) coverage of the ALT sequence by TElib hits, temp files `OUT/tmp/pav_alt_<pid>_<time>.*`.
  NaN te (unknown) never qualifies for Tier 1 / Tier 2 and lands in Bucket 4 (see the tiers below).
* Tiers per L128 bin (ΔL_min 200 primary, 50 sensitivity):
  Four mutually exclusive, exhaustive buckets per bin (raw union of events, te = fmax(te, te_max), NaN = unknown;
  W_prox = ±100 kb primary / ±20 kb, W_t3 = max(W_prox, 100 kb), te_cut = 0.80 primary / 0.50 Tier1_broad):
  1) Tier1_TE_PAV: ±W_prox overlaps ≥ 1 event with ΔL ≥ ΔL_min and finite te ≥ te_cut;
  2) Tier3_Pure_SNP: ±W_t3 overlaps ZERO events with ΔL ≥ 50 bp (any te, NaN included);
  3) Tier2_NonTE_PAV: not 1, not 2, ±W_prox overlaps ≥ 1 event with ΔL ≥ ΔL_min and finite te < 0.10 AND ZERO
     events with ΔL ≥ 50 bp and (te ≥ 0.10 or NaN);
  4) Bucket4_Chimeric_or_Subthreshold_SV: every other bin (chimeric 0.10 ≤ te < te_cut at ΔL ≥ ΔL_min, only short
     50 ≤ ΔL < ΔL_min SVs within ±W_prox — e.g. 100 bp te 0.90 at ΔL_min 200 —, SVs only at 20–100 kb when
     W_prox = 20 kb, or NaN te).  Counts per variant in the `tier_audit` rows (sum == N, asserted); excluded
     from the Tier 1/2/3 OR / shadow contrasts.
* Analyses (Primary cohort, 252 screen): enrichment (OR vs T3 and vs background, block CI/P) at R² > 0.2,
  > 0.3, FDR < 0.05, Top 5 %; tier shadow × {All, At, Dt}; max-ΔL strata [50,200), [200,1000),
  [1000,5000), ≥ 5000 and T3; OLS d_b = R²_L − R²_own ~ log1p(maxΔL) + log1p(sumΔL) + I(T1) +
  flank_multi_cov (+ secondary-alignment density), CR1 1-Mb cluster SE, t(G−1); tier decomposition of Σd_b.
  flank_multi_cov = mean over the 29 assemblies of the fraction of the bin covered by ≥ 2 alignments,
  averaged over ±5 bins.

## 5 Outputs (`outputs/ref_shadow_26chr/formal_v1/`)

table1_26chr_summary.tsv, table2_multithreshold_bidirectional.tsv, table3_te_3tier_decomposition.tsv,
table4_sensitivity_matrix.tsv, fig1_26chr_shadow_atlas, fig2_multithreshold_bidirectional,
fig3_te_3tier_bridge (.png + .pdf, 300 dpi), REPORT_zh.md, SUCCESS.json (sha256 + bytes of every output,
telemetry, provenance), plus auxiliary TSV/JSON/NPZ.

## 6 Run gates

1. Login node: `py_compile`, `bash -n`, `make_provenance.py` (stat only), local commit. No dsub.
2. Independent review of the committed code and SHA256SUMS.
3. `dsub -s run_selftest.sh` → `selftest/PASSED.json` (records sha256 of every .py).
4. `dsub -s run_26chr_formal.sh`: `sha256sum -c SHA256SUMS`, PASSED.json must exist and match the
   current sources, then the pipeline.

## 7 Login-node header checks (2026-12-31)

* python snaphic 3.12.13 (numpy 1.26.4, scipy 1.17.1, matplotlib 3.8.4, aarch64); zstd in snaphic;
  minimap2 only usable at `/share/software/app/arm/minimap2/2.28/bin/minimap2` (2.28-r1209).
* PAF: 15 plain `.paf` (L) + 14 `.paf.zst` (H; staged uncompressed cache exists); tags tp, cg, cs present.
* INV bed 169 rows; TRA bed 8,580 rows (612 ≥ 50 kb); rearrangement_ld 61 INV rows.
* clusters.tsv 49,492 rows (bare chromosome names).
* PAV VCF 301 samples, sequence-resolved REF/ALT, FILTER PASS/lowad/lowdepth, GT only.
* SNP VCF 300 samples (no L128; 266 L); non-biallelic-SNP records dropped.
* metadata 301 rows; cworld 4 kb insulation per sample; Features native IS 20 kb for
  30 samples; L128 fai 26 HC04_ chromosomes; 30 panEDTA2 GFFs + TElib.

## 8 Revisions after the independent review (v1.1, 2026-12-31)

* Paths: `snp_vcf_path(c)` = `SNP_VCF_DIR/HC04_<c>_impute.vcf.gz` (single prefix, accepts `A01` or `HC04_A01`).
  `preflight_static()` (all SNP VCFs, L128 fai, metadata, clusters, rearrangement tables, PAV VCF, TElib, CHK
  inputs) runs before any computation; `preflight_samples()` checks every cworld / native IS / GFF / PAF.
* SNP coordinates: `pos = POS - 1` (0-based), bin = (POS - 1) // 20 kb in the formal pipeline (geno cache
  `v2_pos0`); `stats['n_snp']` is asserted equal to the genotype row count.  The legacy A01 bridge keeps
  `posall // 20000` on its own CHK arrays (verbatim port).
* Empty inputs: `IntervalSet` queries on an empty set return 0; `block_counts`, `wmedian`, `shadow_summary`,
  `cv_bootstrap`, `directional` return NaN with status `unestimable_low_signal` for empty / < 10 bins;
  every event loader returns the canonical typed table (`empty_event_table`).
* Control A: primary denominator = forward-mapped bins (`n_fwd_mapped`); a reverse failure counts as
  non-exact; `n_both_mapped` / `pct_*_of_both` are auxiliary.  Table 1 reports both.
* Native-grid reverse check: bins originate on L021's and H1389's OWN 20 kb grids (j), are lifted by the
  reverse CIGAR map (t_j), and are paired with the L128 IS + SNP Gram at floor(t_j / 20 kb) and with every
  sample's own IS at t_j; same splits as the L128-grid CV (table2 `grid_native_cv`).
* Split-half CV: λ = max(σ², 0); one shared valid mask (both halves × both coordinates finite, ke ≥ 1)
  for selection and validation; the unestimable rule (< 10 selected bins or selected-coordinate excess ≤ 0.005)
  applies to point estimates and to every bootstrap resample.
* PAV: per-ALT events after prefix/suffix anchor trimming; AF_a among called L samples (call rate ≥ 0.80,
  0.01 ≤ AF_a ≤ 0.99); inserted ALT cores ≥ 50 bp are deduplicated and classified by one minimap2 run
  (`-t 16 -x asm20 -c --secondary=no`, timeout 600 s, no pool alive); zero hits = 0.0, any failure raises.
* Tiers: computed from the raw union (clusters + per-assembly PAF + PAV, no cross-source dedup; see §9 A7).
  Painting everywhere: b_lo = max(0, (s - W) // 20 kb), b_hi = min(nb - 1, (e + W - 1) // 20 kb).
* Gates: no exception swallowing in bridge / tables / figures; the 11 expected outputs must exist and be
  non-empty, else non-zero exit and no SUCCESS.json (a stale one is deleted at start).
* Telemetry (SUCCESS.json): RUSAGE_SELF + RUSAGE_CHILDREN maxrss / CPU, live Pss (smaps_rollup) and RSS sum
  of the whole process tree, per step.  Per-chromosome raw IS arrays are released after the controls.
* Null: the evaluation uses the exact closed-form within-stratum permutation expectation (the N_perm → ∞
  limit of the Monte-Carlo mean); Monte-Carlo permutations are kept only for the screen FDR.
* `RS_CONFIG` (JSON) may override input paths / chromosome list / resampling counts; used only by
  self-test 5 (2-chromosome end-to-end run).  The formal job runs under `env -i` without it.

## 9 Revisions after the Round-2 review (v1.2, 2026-12-31)

* A1 Figures: CI drawn with `ci_bars` (vlines only where lo ≤ hi are finite) + separate point plot; no
  `errorbar` (a point outside its percentile CI no longer raises).
* A2 Gates: the self-test deletes `selftest/PASSED.json` at start and writes it (with the SHA256SUMS digest)
  only when every test passes.  All sample inputs (301 × 26 cworld IS, 30 × 26 native IS, 29 PAFs, GFFs) are
  checked by `preflight_samples` before any PAF / VCF parsing.
* A3 Odds ratios: any zero margin of the 2 × 2 table → OR / CI / P = NaN, status `unestimable_zero_margin`;
  Haldane +0.5 only when all margins > 0.
* A4 Bootstrap: a replicate is NaN unless n_resampled ≥ 10 and ΔR² denominator > 0.005; a CI is reported
  only if ≥ 20 % of replicates are finite (≥ 200 of 1000), else NaN with `unestimable_low_signal`.
* A5 Ties: a window with rank ≥ k + 1 and λ_k − λ_{k+1} ≤ 1e-9 · max(λ1, 1) is not decisive; it goes to the
  thin-SVD fallback (screen and CV).
* A6 Native grids: native bins must be > 30 bins from the native chromosome ends, Layer-0 clean, 29 / 29
  finite and inside the screen252 universe (≥ 15 SNPs, valid screen IS) at the mapped L128 bin.
* A7 Events: all PAF InDels ≥ 50 bp are extracted.  Tiers use the unmerged raw union with the four buckets
  of §4 (Tier1 / Tier3 / Tier2 / Bucket4, superseded wording of v1.2 replaced in v1.3, B5).  Summary tables use
  `merge_loci` (span union, te = max, ΔL = max).
* A8 Cost: projection onto the L/H complement and slicing to valid bins happen inside the 4096-bin chunk
  loop; CV uses 250 primary / 60 native-grid splits; throughput (bins · splits / s) is recorded in
  SUCCESS.json `cv_throughput` and printed by self-test 7.

## 10 Revisions after the Round-3 review (v1.3, 2026-12-31)

* B1 Preflight: cworld 4 kb IS is checked for EVERY metadata301 row (`meta_sample_list`: unique IDs, count ==
  `EXPECT_META` = 301, screen ∪ 29 ∪ L128 ⊆ metadata) × CHROMS (7,826 formal), plus 30 × CHROMS native 20 kb IS
  (780) + TE GFF and the 29 PAFs, all before any PAF / VCF parsing.  `read_metadata` rejects duplicate IDs.
  The formal run (`not E2E_TEST`) calls `verify_selftest_gate`: `selftest/PASSED.json` must exist, have status
  pass, list identical .py SHA-256s and carry `sha256sums_digest` == SHA-256 of the current SHA256SUMS, else
  RuntimeError.
* B2 Status split: `status` = full-sample point estimate only (ok iff n ≥ 10 and dR2_L > 0.005 with a finite
  shadow).  `ci_status` = 'ok' (point ok and ≥ ceil(0.20 B) finite replicates), 'unestimable_ci_low_signal'
  (point ok, CI NaN, shadow kept) or 'unestimable_low_signal' (no point estimate); on every evaluation row and on
  every split-half / native-grid CV summary row (CV rows without a bootstrap: 'not_bootstrapped').  The At-vs-Dt
  tests use `point_shadow` (point status only).
* B3 gram_tie (screen k = 3, CV k = 2, one helper): thin-SVD fallback when λ1 > 0 and either the truncation
  boundary gap w[r-1] − max(w[r], 0) ≤ 1e-7 max(λ1, 1) with r = min(k, #{w > thr}), 1 ≤ r < m, or any of the top
  min(k + 1, m) eigenvalues lies in [0.1 thr, 10 thr], thr = 1e-8 λ1.  Only the top k + 1 eigenvalues are read,
  so the screen keeps `subset_by_index` (top k + 1).
* B4 Native grids: kept bins satisfy (i) native j > 30 bins from both native ends (END_MASK rule of the primary
  grid), (ii) in_Ucv[m] for the mapped L128 bin m (primary CV universe), (iii) 29/29 finite own IS at t_j;
  `assert np.all(in_Ucv[kept])` at runtime, `all_kept_in_primary_Ucv` / `n_not_in_primary_Ucv` in run_summary.
* B5 Tiers: four buckets of §4 (code = spec, `rs_events.bin_tiers`, `tier_audit`).
* B6 Limits: run_selftest.sh `timeout -k 60 1740` (hard kill 1800 s × 4 cores = 2.00 core-h); run_26chr_formal.sh
  `timeout -k 60 5340` (5400 s × 16 = 24.00 core-h; together ≤ 26 core-h).  PASSED.json records
  `cv_bins_x_splits_per_sec_1core`, `projected_16core_formal_cv_sec` (20,350,000 bin × splits at a conservative
  12× 16-core speed-up) and `peak_rss_mb`; Test 7 fails unless the projection is < 2400 s.
