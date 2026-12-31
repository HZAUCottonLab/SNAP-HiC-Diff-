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
| test_synthetic.py | Tests 1–4 → `selftest/PASSED.json` |
| run_selftest.sh / run_26chr_formal.sh | Donau ARM jobs (4 / 16 cores, timeout 900 / 5400 s) |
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
* CV: 250 stratified splits (A = 7 L + 7 H, B = 7 L + 8 H, seed 20261233), both directions (500
  evaluations). Per half: L/H-adjusted R² and the exact within-stratum permutation expectation (closed
  form, no Monte Carlo); excess = R² − E. Forward selects the top q of discovery L128 excess, reverse the
  top q of discovery own excess (mode `excess`; mode `raw` uses raw R²), q ∈ {20, 10, 5, 2} %;
  δ_fwd = 1 − dO/dL, δ_rev = 1 − dL/dO on the validation half (medians), Δδ_asym = δ_fwd − δ_rev.
  Block-bootstrap CI of the mean Δδ: 200 replicates over 50 evaluations (25 seeded splits × 2 directions),
  selections fixed.
* Grid-origin check (canonical non-L128 grids L021, H1389): CV restricted to bins whose midpoint maps
  within ±2 kb of an own-bin centre (phase-aligned) or > 8 kb from it (phase-offset) in that assembly.

## 4 Module 4 — TE bridge

* Source 1: Stage-0 `clusters.tsv` (te_frac from Stage-0) + per-assembly PAF CIGAR D/I of 50–2000 bp or
  > 50 kb + co-linear gaps 50 bp–100 kb, TE fraction from panEDTA2 GFF (L128 GFF for D, own GFF over the
  own interval for I; non-TE classes Simple_repeat, Low_complexity, Satellite, rRNA, tRNA excluded),
  merged across assemblies (D: overlap; I: junctions within 100 bp; te = carrier mean, te_max = max),
  minus events overlapping a Stage-0 cluster (±500 bp, size ratio 0.5–2).
* Source 2: PAV VCF, FILTER PASS, max |ΔL| ≥ 50, L call rate ≥ 0.8, 0.01 ≤ AF(L) ≤ 0.99, minus overlaps with
  Source 1 (same rule). Deletion te = L128 GFF overlap; insertion te = minimap2 (2.28 ARM, `-c -N 50 -k 11
  -w 5`) coverage of the ALT sequence by TElib hits, temp files `OUT/tmp/pav_alt_<pid>_<time>.*`.
  NaN te (unknown) counts as 0.10 ≤ te < 0.80 (blocks T2/T3).
* Tiers per L128 bin (W ±100 kb = ±5 bins primary, ±20 kb = ±1 bin; ΔL_min 200 primary, 50):
  T1 = any event ΔL ≥ ΔL_min with te ≥ 0.8; Chimeric = not T1, any event ≥ 50 bp with 0.10 ≤ te < 0.80;
  T2 = not T1/Chimeric, no event with te ≥ 0.10, ≥ 1 event te < 0.10 with ΔL ≥ ΔL_min;
  T3 = no event ≥ 50 bp within ±100 kb (always ±5 bins); rest Unassigned. Tier1_broad: te ≥ 0.5.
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
