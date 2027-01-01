"""Synthetic self-test suite (compute node only, via run_selftest.sh).  Writes OUT/selftest/PASSED.json
only if every test passes; exit code 1 otherwise.

Test 1  CIGAR liftover exactness (25 kb insertion, deletion NaN, minus strand, ambiguity, round trip)
Test 2  Gram eigensolver == SVD+QR (|dR2| < 1e-12), rank-deficient and monomorphic windows, screen_chrom
        vs brute force, exact permutation expectation vs Monte Carlo
Test 3  L/H confounding null (adjusted + stratified permutations remove the L/H artefact)
Test 4  end-to-end 3-tier simulation (T1 shadow > 0.8, T3 ~ 0, CV asym > 0.5, monotone q, unestimable guard)
Test 5  miniature END-TO-END pipeline: rs_pipeline.py run as a subprocess on a generated 2-chromosome workspace
        (A01 + D01) in the real on-disk formats -- single-prefix HC04_<c>_impute.vcf.gz SNP VCFs, cworld 4 kb and
        native 20 kb IS, cg:Z PAF with +/- strands, TE InDels and A01-only secondary lines, panEDTA GFFs + TElib,
        clusters.tsv, rearrangement tables, multi-ALT PAV VCF (real minimap2), mock CHK bridge inputs.  Asserts
        rc == 0, every expected output non-empty, SUCCESS.json telemetry, n_snp, 0-based SNP positions, Control A
        denominator, native-grid CV (end mask, 60-vs-250 split counts via config), raw-union event counts, 2-50 kb
        PAF InDels, minimap2 asm20 options; negative runs (SNP VCFs absent; one cworld IS absent) must fail in the
        preflight, the second before the PAF scan, without SUCCESS.json
Test 6  review regressions: single HC04_ prefix + preflight, empty interval sets / depth < 2, empty bootstrap /
        CV / shadow inputs (unestimable_low_signal), Gram == SVD at n_half = 14 for rank 1/2/3/full windows,
        canonical empty event tables, per-ALT PAV parsing with anchor trimming, minimap2 failure -> RuntimeError,
        tiers from the raw event union, exact painting vs brute force
Test 7  round-2 review regressions A1-A8: CI drawing with pt outside [lo, hi] (no errorbar), stale PASSED.json
        removal + sample preflight before the PAF scan, zero-margin odds ratios, per-replicate bootstrap guards and
        the 20 % finite rule, exactly tied s_2 == s_3 (Gram defers to SVD, |dR2| < 1e-12), in-chunk projection,
        native-grid universe, all PAF InDels >= 50 bp + raw-union tiers + max-te locus merge, minimap2 options,
        measured 1-core batched CV throughput (printed)
        + round-3 B1-B6: metadata-wide preflight / duplicate IDs / PASSED.json digest gate, point status vs
        ci_status (CI-only unestimable chromosome kept for At-vs-Dt), unified gram_tie (k = 2, 3; straddling
        [1, 1.01e-8, 9.9e-9] and exact ties, |dR2| < 1e-12), native-grid bins inside the primary Ucv, four tier
        buckets (100 bp te 0.90 and NaN te -> Bucket 4), projected 16-core formal CV < 2400 s (gate)
Test 5 also: missing cworld IS of a non-screen non-assembly H sample and an EXPECT_META mismatch fail in preflight
"""
import hashlib
import json
import math
import os
import sys
import time
import traceback
from pathlib import Path

import numpy as np

import rs_analysis as A
import rs_events as E
from rs_common import BIN, CHROMS, CHROM_INDEX, Genome, SAMPLES29, out_path
from rs_liftover import (ST_AMBIG, ST_GAP, ST_OK, build_index, colinear_gaps, linear_block_map, parse_paf_fields)
from rs_stats import (basis_svd, bases_gram, design_basis, exact_perm_expect, make_perms, project_gram, r2_obs,
                      r2_perm, residualize, shadow_ratio)

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = {}


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def paf(q, ql, qs, qe, sd, t, tl, ts, te, cg, tp="P", mq=60):
    return f"{q}\t{ql}\t{qs}\t{qe}\t{sd}\t{t}\t{tl}\t{ts}\t{te}\t0\t{te - ts}\t{mq}\ttp:A:{tp}\tcg:Z:{cg}"


# ============================================================================= Test 1
def test1():
    lines = [paf("A01", 224000, 0, 224000, "+", "A01", 200000, 0, 200000, "100000M25000I50000M1000D49000M"),
             paf("A02", 110000, 0, 110000, "-", "A02", 100000, 0, 100000, "40000M10000I60000M"),
             paf("A03", 60000, 0, 30000, "+", "A03", 60000, 0, 30000, "30000M"),
             paf("A03", 60000, 30000, 60000, "+", "A03", 60000, 20000, 50000, "30000M"),
             paf("A04", 50000, 0, 50000, "+", "A04", 50000, 0, 50000, "50000M", tp="S"),     # secondary: ignored
             paf("A05", 50000, 0, 50000, "+", "A06", 50000, 0, 50000, "50000M")]             # qname != tname
    idx, st = build_index([parse_paf_fields(l) for l in lines])
    check(st["n_primary_syntenic"] == 4, f"primary syntenic count {st}")
    p = np.arange(0, 200000, 37)
    q, s = idx.fwd("A01", p)
    exp = np.where(p < 100000, p, np.where(p < 150000, p + 25000, p + 24000)).astype(float)
    ind = (p >= 150000) & (p < 151000)
    check(np.all(s[ind] == ST_GAP) and np.all(np.isnan(q[ind])), "deletion must be NaN / ST_GAP")
    check(np.array_equal(q[~ind], exp[~ind]) and np.all(s[~ind] == ST_OK), "forward + strand not base-exact")
    qq = np.arange(0, 224000, 41)
    t, s2 = idx.rev("A01", qq)
    ins = (qq >= 100000) & (qq < 125000)
    check(np.all(np.isnan(t[ins])) and np.all(s2[ins] == ST_GAP), "25 kb insertion must be NaN in reverse")
    expt = np.where(qq < 100000, qq, np.where(qq < 175000, qq - 25000, qq - 24000)).astype(float)
    check(np.array_equal(t[~ins], expt[~ins]), "reverse + strand not base-exact")
    okp = np.isfinite(q)
    back, _ = idx.rev("A01", q[okp].astype(np.int64))
    check(np.array_equal(back, p[okp].astype(float)), "round trip L128->own->L128 not identity (+)")
    p2 = np.arange(0, 100000, 13)
    q2, s3 = idx.fwd("A02", p2)
    exp2 = np.where(p2 < 40000, 109999 - p2, 109999 - p2 - 10000).astype(float)
    check(np.array_equal(q2, exp2), "forward - strand not base-exact")
    b2, _ = idx.rev("A02", q2.astype(np.int64))
    check(np.array_equal(b2, p2.astype(float)), "round trip (-) not identity")
    qi = np.arange(30000, 40000, 7)            # own [30000, 40000) = 10 kb insertion (walk 40000..49999)
    ti, si = idx.rev("A02", 109999 - 40000 - (qi - 30000))
    check(np.all(np.isnan(ti)) and np.all(si == ST_GAP), "minus-strand insertion must be NaN")
    q3, s4 = idx.fwd("A03", np.array([10000, 25000, 45000]))
    check(list(s4) == [ST_OK, ST_AMBIG, ST_OK], f"overlap ambiguity status {s4}")
    check(np.isnan(q3[1]), "ambiguous position must be NaN")
    q5, s5 = idx.fwd("A04", np.array([100]))
    check(s5[0] != ST_OK, "secondary block must not be indexed")
    ii = idx.indels("A01")
    check(ii["D"].tolist() == [[150000, 151000]], f"D list {ii['D']}")
    check(ii["I"].tolist() == [[100000, 25000, 100000, 125000]], f"I list {ii['I']}")
    gaps = colinear_gaps([(0, 1000, 0, 1000, 1), (1200, 3000, 1500, 3300, 1)])
    check(gaps == [("I", 1000, 1000, 300, 1000, 1500)], f"colinear gap {gaps}")
    lin = linear_block_map(0, 200000, 0, 224000, "+", np.array([99999]))
    drift = abs(float(lin[0]) - 99999)
    check(drift > BIN / 2, "block-linear map should drift > 10 kb next to the 25 kb insertion")
    RESULTS["test1"] = dict(status="pass", n_fwd_points=int(len(p)), linear_drift_bp=drift)


# ============================================================================= Test 2
def test2():
    rng = np.random.default_rng(1)
    n, k = 29, 2
    strata = np.array([0 if s[0] == "L" else 1 for s in SAMPLES29])
    Qe = design_basis(n, strata)
    Xs = []
    for i in range(300):
        m = int(rng.integers(15, 200))
        p = rng.uniform(0.05, 0.5, m)
        Xs.append(rng.binomial(2, p, size=(n, m)).astype(float))
    x = rng.binomial(2, 0.3, size=(n, 1)).astype(float)
    Xs.append(np.repeat(x, 20, axis=1))                          # complete LD -> rank 1
    Xs.append(np.zeros((n, 30)))                                 # monomorphic -> rank 0
    Xs.append(np.c_[strata[:, None].astype(float).repeat(5, 1)])  # collinear with the design -> rank 0
    Xs.append(np.c_[x, 2 - x])                                   # rank 1 after centring
    Y = rng.normal(size=(n, len(Xs)))
    G = np.stack([X @ X.T for X in Xs])
    Gp = project_gram(G, Qe)
    fb = lambda i: basis_svd(residualize(Qe, Xs[i]), k)
    Q, ke, nfb = bases_gram(Gp, k, fb)
    y = residualize(Qe, Y)
    r_g = r2_obs(Q, y, ke)
    r_s, ke_s = np.full(len(Xs), np.nan), np.zeros(len(Xs), int)
    for i, X in enumerate(Xs):
        q, rank = basis_svd(residualize(Qe, X), k)
        if q is not None:
            ke_s[i] = q.shape[1]
            r_s[i] = ((q.T @ y[:, i]) ** 2).sum() / (y[:, i] @ y[:, i])
    check(np.array_equal(ke, ke_s), f"k_eff mismatch {np.nonzero(ke != ke_s)}")
    check(list(ke[-4:]) == [1, 0, 0, 1], f"rank-deficient k_eff {ke[-4:]}")
    f = np.isfinite(r_s)
    check(np.array_equal(np.isfinite(r_g), f), "NaN pattern differs")
    dmax = float(np.max(np.abs(r_g[f] - r_s[f])))
    check(dmax < 1e-12, f"Gram vs SVD max |dR2| = {dmax:.3e}")
    check(nfb >= 4, f"fallback count {nfb}")
    # screen_chrom vs brute force
    ns, nb = 40, 25
    pos = np.sort(rng.integers(0, nb * BIN, 900))
    Gs = rng.binomial(2, rng.uniform(0.1, 0.5, 900)[:, None], size=(900, ns)).astype(np.int8)
    Ys = rng.normal(size=(ns, nb))
    ok = np.ones(nb, bool)
    ok[:2] = False
    C0 = np.c_[np.ones(ns), rng.normal(size=(ns, 3))]
    Q0, _ = np.linalg.qr(C0)
    perms = make_perms(np.zeros(ns), 20, 5)
    lo, hi = A.snp_bins(pos, nb)
    ex = Gs[:, :7]
    r = A.screen_chrom(Gs, lo, hi, Ys, ok, Q0, perms, k=3, min_snp=15, win=3, extra=ex)
    W = residualize(Q0, np.where(ok[None], Ys, 0))
    wlo, whi = A.window_ranges(lo, hi, nb, 3)
    dm, dg, dp = 0.0, 0.0, 0.0
    for b in range(nb):
        Xw = Gs[wlo[b]:whi[b]].T.astype(float)
        dg = max(dg, float(np.max(np.abs(r["gram_extra"][b] - ex[wlo[b]:whi[b]].T.astype(float) @ ex[wlo[b]:whi[b]].astype(float)))))
        if not ok[b] or whi[b] - wlo[b] < 15:
            check(np.isnan(r["R2"][b]), "masked bin must be NaN")
            continue
        q, _ = basis_svd(residualize(Q0, Xw), 3)
        rb = ((q.T @ W[:, b]) ** 2).sum() / (W[:, b] @ W[:, b])
        dm = max(dm, abs(rb - r["R2"][b]))
        pb = ((q.T @ W[perms[3], b]) ** 2).sum() / (W[:, b] @ W[:, b])
        dp = max(dp, abs(pb - float(r["perm"][3, b])))            # float32 storage
    check(dm < 1e-10, f"screen_chrom vs brute force {dm:.3e}")
    check(dp < 1e-6, f"screen_chrom permutation R2 vs brute force {dp:.3e}")
    check(dg == 0.0, f"sliding window extra Gram not exact {dg}")
    # exact permutation expectation vs Monte Carlo
    sub = np.arange(20)
    Ex = exact_perm_expect(Q[sub], y[:, sub], strata)
    P = r2_perm(Q[sub], y[:, sub], make_perms(strata, 20000, 9))
    mc = P.mean(0)
    rel = float(np.max(np.abs(Ex - mc) / Ex))
    check(rel < 0.03, f"exact vs MC permutation expectation rel err {rel:.3f}")
    RESULTS["test2"] = dict(status="pass", max_abs_dR2_gram_vs_svd=dmax, n_fallback=int(nfb),
                            screen_vs_brute=dm, screen_perm_vs_brute=dp, exact_vs_mc_rel=rel)


# ============================================================================= Test 3
def test3():
    rng = np.random.default_rng(3)
    strata = np.array([0 if s[0] == "L" else 1 for s in SAMPLES29])
    n, B = 29, 400
    G = np.zeros((B, n, n))
    for b in range(B):
        pf = np.where(strata[:, None] == 0, 0.1, 0.9)
        X = rng.binomial(2, np.broadcast_to(pf, (n, 40))).astype(float)
        G[b] = X @ X.T
    Y = 1.5 * strata[:, None] + rng.normal(size=(n, B))
    U = np.arange(B)
    adj = A.eval_cohort(G, Y, Y, U, np.arange(n), strata, True, True, nperm=200)
    raw = A.eval_cohort(G, Y, Y, U, np.arange(n), strata, False, False, nperm=200)
    ea = float(np.median(adj.R2L) - np.mean(np.median(adj.PL, axis=1)))
    er = float(np.median(raw.R2L) - np.mean(np.median(raw.PL, axis=1)))
    check(abs(ea) < 0.02, f"adjusted excess under L/H confounding = {ea:.4f}")
    check(er > 0.10, f"unadjusted excess should be inflated, got {er:.4f}")
    RESULTS["test3"] = dict(status="pass", excess_adjusted=ea, excess_unadjusted=er)


# ============================================================================= Test 4
def test4():
    rng = np.random.default_rng(4)
    genome = Genome({c: 40 * BIN for c in CHROMS})
    strata = np.array([0 if s[0] == "L" else 1 for s in SAMPLES29])
    n = 29
    rows = dict(chrom=[], s=[], e=[], L=[], te=[], te_max=[], kind=[], source=[], n_carriers=[])
    for ci, c in enumerate(CHROMS):
        grp = "T1" if c in CHROMS[:6] else ("T3" if c in CHROMS[13:19] else "T2")
        if grp == "T3":
            continue
        for b in (2, 8, 14, 20, 26, 32, 38):
            rows["chrom"].append(ci)
            rows["s"].append(b * BIN + 5000)
            rows["e"].append(b * BIN + 5000 + (3000 if grp == "T1" else 500))
            rows["L"].append(3000 if grp == "T1" else 500)
            rows["te"].append(0.95 if grp == "T1" else 0.02)
            rows["te_max"].append(rows["te"][-1])
            rows["kind"].append(0)
            rows["source"].append(1)
            rows["n_carriers"].append(3)
    ev = {k: np.array(v) for k, v in rows.items()}
    T = E.bin_tiers(ev, genome, w_bins=5, dl_min=200)
    tier = T["tier"]
    for ci, c in enumerate(CHROMS):
        lab = set(tier[genome.sl(c)].tolist())
        want = "Tier1_TE_PAV" if ci < 6 else ("Tier3_Pure_SNP" if 13 <= ci < 19 else "Tier2_NonTE_PAV")
        check(lab == {want}, f"{c} tiers {lab} != {want}")
    t1b = np.nonzero(tier == "Tier1_TE_PAV")[0]
    t3b = np.nonzero(tier == "Tier3_Pure_SNP")[0]
    c1 = rng.choice(t1b, 120, replace=False)
    c3 = rng.choice(t3b, 40, replace=False)
    s1set, s3set = set(c1.tolist()), set(c3.tolist())
    G = np.zeros((genome.n, n, n))
    YL = rng.normal(size=(n, genome.n))
    YO = rng.normal(size=(n, genome.n))
    for b in range(genome.n):
        X = rng.binomial(2, rng.uniform(0.2, 0.5, 30), size=(n, 30)).astype(float)
        if b in s1set or b in s3set:
            h = rng.binomial(2, 0.4, size=n).astype(float)
            while h.std() == 0:
                h = rng.binomial(2, 0.4, size=n).astype(float)
            X[:, :25] = h[:, None]                     # haplotype block in complete LD -> top local PC
            g = (h - h.mean()) / h.std()
        G[b] = X @ X.T
        if b in s1set or b in s3set:
            YL[:, b] = 3 * g + rng.normal(size=n)
            if b in s3set:
                YO[:, b] = 3 * g + rng.normal(size=n)
    U = np.arange(genome.n)
    ce = A.eval_cohort(G, YL, YO, U, np.arange(n), strata, True, True, nperm=200)
    blk = genome.block
    s1 = ce.summary(np.sort(c1), blk, nboot=200)
    s3 = ce.summary(np.sort(c3), blk, nboot=200)
    check(s1["status"] == "ok" and s1["shadow"] > 0.8, f"T1 shadow {s1.get('shadow')}")
    check(s3["status"] == "ok" and abs(s3["shadow"]) < 0.2, f"T3 shadow {s3.get('shadow')}")
    s9 = ce.summary(np.sort(c1)[:9], blk, nboot=50)
    check(s9["status"] == "unestimable_low_signal" and math.isnan(s9["shadow"]), "n < 10 guard")
    check(shadow_ratio(0.004, 0.001, 100)[1] == "unestimable_low_signal", "dL <= 0.005 guard")
    check(shadow_ratio(-0.1, 0.001, 100)[1] == "unestimable_low_signal", "negative dL guard")
    univ = np.ones(genome.n, bool)
    R2 = np.full(genome.n, np.nan)
    R2[ce.U] = ce.R2L
    P = np.full((ce.PL.shape[0], genome.n), np.nan, np.float32)
    P[:, ce.U] = ce.PL
    q = A.screen_fdr(R2, P, univ)
    check(A.q_monotone(R2, q), "q not monotone in R2")
    caus = np.r_[c1, c3]
    check(np.mean(q[caus] < 0.05) > 0.7, f"power at q<0.05 {np.mean(q[caus] < 0.05):.2f}")
    check(np.mean(q[np.setdiff1d(U, caus)] < 0.05) < 0.05, "false positives at q<0.05")
    A.cv_setup(G, YL, YO, U, strata, {"all": np.arange(genome.n)})
    splits = A.cv_splits(strata, n_splits=10, seed=11)
    rows = []
    for j, (a, b) in enumerate(splits):
        rows += A.cv_one((j, a, b, False))[0]
    sm = {(r["mode"], r["q"]): r for r in A.summarize_cv(rows)}
    r = sm[("excess", 0.05)]
    check(r["asym_mean"] > 0.5, f"CV asym {r['asym_mean']}")
    RESULTS["test4"] = dict(status="pass", shadow_T1=s1["shadow"], shadow_T3=s3["shadow"],
                            cv_delta_fwd=r["delta_fwd_mean"], cv_delta_rev=r["delta_rev_mean"], cv_asym=r["asym_mean"],
                            power_q05=float(np.mean(q[caus] < 0.05)))


# ============================================================================= Test 6 (review regressions)
def test6():
    import gzip
    import rs_pipeline as RP
    import rs_common as RC
    from rs_liftover import IntervalSet, depth_ge, per_bin_covered
    from rs_stats import SHADOW_KEYS, UNEST, block_counts, directional, shadow_summary, wmedian
    rng = np.random.default_rng(6)
    res = {}
    # 1. single-prefix SNP VCF names, preflight
    p1, p2 = RC.snp_vcf_path("A01"), RC.snp_vcf_path("HC04_A01")
    check(p1 == p2 and p1.name == "HC04_A01_impute.vcf.gz", f"snp_vcf_path {p1} {p2}")
    check(all(RC.snp_vcf_path(c).name.count("HC04_") == 1 for c in CHROMS), "double HC04_ prefix")
    try:
        RP.check_paths([HERE, os.path.join(HERE, f"__missing_{os.getpid()}__")])
        raise AssertionError("check_paths accepted a missing path")
    except FileNotFoundError:
        pass
    check(RP.check_paths([HERE]) is True, "check_paths on an existing path")
    # 3. empty interval sets / depth < 2 everywhere
    iv = IntervalSet([], [])
    check(len(iv) == 0 and iv.total == 0, "empty IntervalSet total")
    check(np.array_equal(iv.cov_upto(np.array([0, 5, 10])), [0, 0, 0]), "empty cov_upto")
    check(np.array_equal(iv.covered(np.array([0, 3]), np.array([5, 9])), [0, 0]), "empty covered")
    d2 = depth_ge([0, 30000, 70000], [20000, 60000, 90000], 2)
    check(len(d2) == 0, "non-overlapping blocks have depth < 2")
    check(np.array_equal(per_bin_covered(d2, 5), np.zeros(5)), "per_bin_covered on empty set")
    idx, st = build_index([parse_paf_fields(paf("A01", 100000, 0, 40000, "+", "A01", 100000, 0, 40000, "40000M")),
                           parse_paf_fields(paf("A01", 100000, 50000, 90000, "+", "A01", 100000, 50000, 90000,
                                                "40000M"))])
    q, s_ = idx.fwd("A01", np.array([10000, 45000, 60000]))
    check(list(s_) == [ST_OK, 1, ST_OK] and q[0] == 10000 and q[2] == 60000, f"non-overlapping fwd {q} {s_}")
    # 4. empty bootstrap / CV inputs
    C0, inv = block_counts(np.zeros(0, np.int64), 7, rng)
    check(C0.shape == (7, 0) and len(inv) == 0, "block_counts(nb == 0)")
    check(np.isnan(wmedian(np.zeros(0), np.zeros((7, 0)))).all(), "wmedian empty")
    z = np.zeros(0)
    ss = shadow_summary(z, z, np.zeros((5, 0)), np.zeros((5, 0)), z, z, np.zeros(0, np.int64), np.zeros(0, np.int64),
                        50, 1)
    check(set(SHADOW_KEYS) <= set(ss) and ss["status"] == UNEST and math.isnan(ss["shadow"]), "empty shadow_summary")
    cb = A.cv_bootstrap([], np.zeros(0, np.int64))
    check(all(v["boot_status"] == UNEST and math.isnan(v["asym_ci"][0]) for v in cb.values()), "empty cv_bootstrap")
    n = 30
    mk = lambda: dict(rL=np.full(n, np.nan), rO=np.full(n, np.nan), nL=np.zeros(n), nO=np.zeros(n))
    dd, vv = mk(), mk()
    for h in (dd, vv):
        h["rL"][:8], h["rO"][:8] = rng.uniform(0.2, 0.5, 8), rng.uniform(0.2, 0.5, 8)
    r, sf, sr = directional(dd, vv, 0.5, "excess")
    check(r["n_valid"] == 8 and r["status"] == UNEST and math.isnan(r["delta_fwd"]) and math.isnan(r["asym"]),
          f"directional with < 10 valid bins {r}")
    vv["rL"][3] = np.nan                                    # valid mask is shared by both halves
    r, _, _ = directional(dd, vv, 1.0, "raw")
    check(r["n_valid"] == 7, "shared valid mask (both halves, both coordinates)")
    # 9a. Gram path == SVD on full-rank and rank-1/2/3 non-tied windows (n_half = 14, k = 2)
    st14 = np.array([0] * 7 + [1] * 7)
    Qe = design_basis(14, st14)
    Xs = []
    for rank in (1, 2, 3, None):
        for _ in range(40):
            if rank is None:
                X = rng.binomial(2, 0.4, size=(14, 30)).astype(float)
            else:
                X = rng.normal(size=(14, rank)) @ (np.diag(np.linspace(3, 1, rank)) @ rng.normal(size=(rank, 25)))
            Xs.append(X)
    G = np.stack([X @ X.T for X in Xs])
    Q, ke, nfb = bases_gram(project_gram(G, Qe), 2, lambda i: basis_svd(residualize(Qe, Xs[i]), 2))
    Y = residualize(Qe, rng.normal(size=(14, len(Xs))))
    rg = r2_obs(Q, Y, ke)
    rs = np.full(len(Xs), np.nan)
    for i, X in enumerate(Xs):
        qq, _ = basis_svd(residualize(Qe, X), 2)
        if qq is not None:
            rs[i] = ((qq.T @ Y[:, i]) ** 2).sum() / (Y[:, i] @ Y[:, i])
    f = np.isfinite(rs)
    check(np.array_equal(np.isfinite(rg), f), "rank-k NaN pattern")
    dm = float(np.max(np.abs(rg[f] - rs[f])))
    check(dm < 1e-12, f"n_half=14 Gram vs SVD max |dR2| = {dm:.3e}")
    check(list(ke[:40]) == [1] * 40 and list(ke[40:80]) == [2] * 40, "rank-1/2 k_eff")
    res["gram_vs_svd_nhalf14"] = dm
    # 5. canonical empty event tables
    keys = set(E.EV_TYPES)
    for name, ev in (("concat", E.concat_events()), ("merge", E.merge_events([])),
                     ("merge_empty", E.merge_events([E.empty_event_table(True)]))):
        check(set(ev) >= keys and E.n_events(ev) == 0, f"{name} empty table keys {sorted(ev)}")
        check(all(ev[k].dtype == np.dtype(t) for k, t in E.EV_TYPES.items()), f"{name} dtypes")
    tmpd = out_path("selftest", f"t6_{os.getpid()}", ".keep").parent
    cp = tmpd / "clusters_empty.tsv"
    cp.write_text("cluster\ttype\tchrom_L128\tstart\tend\tlength\tstratum\tte_class\tte_frac\tn_event_samples\n")
    check(set(E.load_clusters(cp)) >= keys and E.n_events(E.load_clusters(cp)) == 0, "load_clusters empty")
    T = E.bin_tiers(E.empty_event_table(), Genome({c: 10 * BIN for c in CHROMS}))
    check(set(T["tier"].tolist()) == {"Tier3_Pure_SNP"}, "bin_tiers on an empty catalogue")
    # 10a. per-ALT PAV parsing with anchor trimming
    check(E.trim_alleles("A", "ATTT") == (1, "", "TTT"), "trim insertion")
    check(E.trim_alleles("ATG", "AG") == (1, "T", ""), "trim deletion with shared suffix")
    check(E.trim_alleles("AAAA", "AA") == (2, "AA", ""), "trim homopolymer deletion")
    rnd = lambda m: "".join(rng.choice(list("ACGT"), m))
    X60, Y80, Z55, D60 = rnd(60), rnd(80), "G" + rnd(53) + "C", rnd(60)   # Z55: no accidental extra anchor
    Ls = [f"L{i:03d}" for i in range(10)]
    hdr = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(Ls + ["H001"])
    gt = lambda xs: "\t".join(xs)
    recs = [("HC04_A01", 1001, "A", f"A{X60},A{Y80}", "PASS", gt(["0/1", "0/2", "1/1", "0/0", "0/0", "0/1", "0/0",
                                                                   "0/0", "0/0", "0/0", "1/1"])),
            ("HC04_A01", 2001, "C" + D60, "C", "PASS", gt(["0/1"] * 5 + ["0/0"] * 5 + ["0/0"])),
            ("HC04_A01", 3001, "G", "G" + Y80, "lowad", gt(["0/1"] * 11)),
            ("HC04_A01", 4001, "T", "<DEL>", "PASS", gt(["0/1"] * 11)),
            ("HC04_A01", 5001, "A", "A" + X60, "PASS", gt(["./."] * 3 + ["0/1"] * 7 + ["0/1"])),   # call rate 0.7
            ("HC04_A01", 6001, "AT", "A" + Z55 + "T", "PASS", gt(["0|1"] * 4 + ["0|0"] * 6 + ["0|0"])),
            ("HC04_A01", 7001, "A", "A" + Z55, "PASS", gt(["0/0"] * 10 + ["1/1"])),                  # AF_L = 0
            ("HC04_D01", 8001, "C", "C" + X60, "PASS", gt(["0/1:5,5"] * 2 + ["0/0:9,0"] * 8 + ["0/0"]))]
    vp = tmpd / "pav_small.vcf.gz"
    with gzip.open(vp, "wt") as fo:
        fo.write("##fileformat=VCFv4.2\n" + hdr + "\n")
        for c, pos, ref, alt, flt, g in recs:
            fo.write(f"{c}\t{pos}\t.\t{ref}\t{alt}\t.\t{flt}\t.\tGT\t{g}\n")
    ev, seqs, pst = E.parse_pav_vcf(vp)
    check(E.n_events(ev) == 5, f"PAV per-ALT events {E.n_events(ev)} {pst}")
    o = np.lexsort((ev["L"], ev["s"]))
    got = [(int(ev["chrom"][i]), int(ev["s"][i]), int(ev["e"][i]), int(ev["L"][i]), int(ev["kind"][i])) for i in o]
    want = [(0, 1001, 1002, 60, 1), (0, 1001, 1002, 80, 1), (0, 2001, 2061, 60, 0), (0, 6001, 6002, 55, 1),
            (CHROM_INDEX["D01"], 8001, 8002, 60, 1)]
    check(got == want, f"PAV coordinates {got}")
    af = {(int(ev["s"][i]), int(ev["L"][i])): float(ev["af"][i]) for i in range(E.n_events(ev))}
    check(abs(af[(1001, 60)] - 4 / 20) < 1e-12 and abs(af[(1001, 80)] - 1 / 20) < 1e-12, f"per-ALT AF {af}")
    check(sorted(seqs) == sorted([X60, Y80, Z55]) and len(set(seqs.values())) == 3, "deduplicated ALT cores")
    sid = {int(ev["s"][i]): int(ev["seq_id"][i]) for i in range(E.n_events(ev)) if ev["chrom"][i] == CHROM_INDEX["D01"]}
    check(sid[8001] == seqs[X60], "identical ALT cores share one seq_id")
    check(pst["n_symbolic"] == 1 and pst["n_callrate_fail"] == 1 and pst["n_multiallelic_records"] == 1,
          f"PAV stats {pst}")
    # 10b. minimap2 failures raise, no sequences -> zeros
    fr, info = E.minimap2_te_frac({}, 2, "t6")
    check(len(fr) == 0 and info["status"] == "no_sequences", "minimap2 with no sequences")
    old = E.MINIMAP2
    E.MINIMAP2 = str(tmpd / "no_such_minimap2")
    try:
        E.minimap2_te_frac({"ACGT" * 20: 0}, 2, "t6")
        raise AssertionError("missing minimap2 did not raise")
    except RuntimeError:
        pass
    finally:
        E.MINIMAP2 = old
    # 10c. tiers from the raw union (no dedup); 10d. exact painting
    gen = Genome({c: 50 * BIN for c in CHROMS})
    one = lambda s0, L: E._table(dict(chrom=[0], s=[s0], e=[s0 + L], L=[L], te=[0.9], kind=[0], source=[1]))
    t_uni = E.bin_tiers(E.concat_events(one(5 * BIN + 100, 3000), one(30 * BIN + 100, 3000)), gen)["tier"]
    check(t_uni[30] == "Tier1_TE_PAV" and t_uni[5] == "Tier1_TE_PAV" and t_uni[20] == "Tier3_Pure_SNP",
          f"raw-union tiers {t_uni[30]} {t_uni[5]} {t_uni[20]}")
    nb = 40
    S = rng.integers(0, nb * BIN, 400)
    Ln = rng.integers(1, 3 * BIN, 400)
    for W in (0, BIN, 5 * BIN):
        lo, hi = RC.paint_bins(S, S + Ln, nb, W)
        for i in range(len(S)):
            brute = [b for b in range(nb) if S[i] < (b + 1) * BIN + W and S[i] + Ln[i] > b * BIN - W]
            check(list(range(lo[i], hi[i] + 1)) == brute, f"painting W={W} event {S[i]}+{Ln[i]}")
    pb0, _ = E.paint(one(BIN - 1, 2), gen, np.array([True]), 0)          # starts left of bin 1, still paints it
    pb1, _ = E.paint(one(BIN - 1, 2), gen, np.array([True]), BIN)
    check(sorted(pb0.tolist()) == [0, 1] and sorted(pb1.tolist()) == [0, 1, 2], f"left-edge painting {pb0} {pb1}")
    RESULTS["test6"] = dict(status="pass", **res)


CV_SCALING_16CORE = 12          # conservative speed-up of the 16-core formal CV over 1 core
CV_FORMAL_MAX_SEC = 2400        # B6: the self-test certifies the formal CV runtime before run_26chr_formal.sh


# ============================================================================= Test 7 (round-2 review regressions)
def test7():
    import inspect
    import rs_common as RC
    import rs_figures as F
    import rs_pipeline as RP
    import rs_stats as RS
    from rs_stats import UNEST, boot_ci, boot_ratio, gram_tie, half_stats, shadow_summary
    rng = np.random.default_rng(7)
    res = {}
    tmpd = out_path("selftest", f"t7_{os.getpid()}", ".keep").parent
    # ---- A1: CIs that do not bracket the point estimate render without errorbar's negative-yerr ValueError
    t1 = []
    for i, c in enumerate(["A01", "A02", "D01", "genome"]):
        t1.append(dict(chrom=c, FDRlt0p05_shadow=0.5, FDRlt0p05_shadow_ci_lo=0.6 if i == 0 else 0.2,
                       FDRlt0p05_shadow_ci_hi=0.9 if i == 0 else 0.7, R2gt0p30_shadow=0.8,
                       R2gt0p30_shadow_ci_lo=0.1, R2gt0p30_shadow_ci_hi=0.7 if i == 1 else math.nan,
                       FDRlt0p05_dR2_L=0.1, FDRlt0p05_dR2_own=0.05, ctrlA_pct_exact_of_fwd_median=97.0,
                       ctrlB_pearson=0.9))
    t2 = [dict(section="threshold_scan", set=f"R2>{x:.2f}", dR2_L=0.1, dR2_own=0.04, shadow=0.3,
               shadow_ci_lo=0.35 if x == 0.1 else 0.1, shadow_ci_hi=0.5) for x in (0.1, 0.2, 0.3)]
    t2 += [dict(section="split_half_cv", set=f"all|{m}|top{q}%", q=q / 100, delta_fwd_mean=0.4, delta_rev_mean=0.1)
           for m in ("excess", "raw") for q in (20, 10)]
    t3 = [dict(section="enrichment", set=s_, tier=tn, OR_vs_T3=1.5, OR_vs_T3_ci_lo=1.8 if tn == "Tier1_TE_PAV" else 0.9,
               OR_vs_T3_ci_hi=2.5) for s_ in ("FDR<0.05", "R2>0.30")
          for tn in ("Tier1_TE_PAV", "Chimeric_PAV", "Tier2_NonTE_PAV", "Tier1_broad_te50")]
    t3 += [dict(section="tier_shadow", subgenome="All", set="FDR<0.05", tier=tn, shadow=0.7, shadow_ci_lo=0.75,
                shadow_ci_hi=0.95) for tn in ("Tier1_TE_PAV", "Tier3_Pure_SNP")]
    t3 += [dict(section="length_strata", set="FDR<0.05", tier="maxdL[50,200)", shadow=0.2)]
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots()
    try:
        ax.errorbar([0], [0.5], yerr=[[0.5 - 0.6], [0.9 - 0.5]])
        res["errorbar_negative_yerr_raises"] = False
    except ValueError:
        res["errorbar_negative_yerr_raises"] = True
    nci = F.ci_bars(ax, [0, 1, 2], [0.5, 0.5, 0.5], [0.6, math.nan, 0.8], [0.9, 0.7, 0.7], marker="o")
    plt.close(fig)
    check(nci == 1, f"ci_bars drew {nci} intervals (want 1: NaN and lo > hi skipped)")
    info = F.make_all(tmpd, t1, t2, t3, [])
    for k in ("fig1", "fig2", "fig3"):
        for fn in info[k]["files"]:
            check((tmpd / fn).is_file() and (tmpd / fn).stat().st_size > 0, f"A1 figure {fn} missing")
    check("errorbar(" not in inspect.getsource(F), "rs_figures still calls errorbar")
    res["A1"] = "pt < ci_lo rendered"
    # ---- A2: stale PASSED.json removed at start; full sample preflight before the PAF scan
    check(not out_path("selftest", "PASSED.json").exists(), "stale PASSED.json survived the self-test start")
    src = inspect.getsource(RP.main)
    i_pre, i_scan = src.index("preflight_samples(all_meta)"), src.index("_scan_worker")
    check(src.index("meta_sample_list(md, screen252)") < i_pre < i_scan and src.index("preflight_static()") < i_scan,
          "sample preflight runs after the PAF scan")
    # ---- B1: cworld preflight over ALL metadata rows (301 formal), duplicate IDs, EXPECT_META, gate digest
    check(RC.EXPECT_META == 301, f"EXPECT_META {RC.EXPECT_META}")
    need = sorted(set(SAMPLES29) | {"L128"})
    mdx = {s_: {} for s_ in need + ["L900", "H900", "H901"]}
    old_em = RC.EXPECT_META
    RC.EXPECT_META = len(mdx)
    try:
        allm = RP.meta_sample_list(mdx, ["L900"])
        check(allm == list(mdx) and "H900" in allm, "meta_sample_list must keep non-screen non-assembly H rows")
        for bad_md, bad_scr in ((dict(list(mdx.items())[:-1]), ["L900"]), (mdx, ["L999"])):
            try:
                RP.meta_sample_list(bad_md, bad_scr)
                raise AssertionError("meta_sample_list accepted a bad metadata table")
            except RuntimeError:
                pass
    finally:
        RC.EXPECT_META = old_em
    dup = tmpd / "meta_dup.tsv"
    dup.write_text("accession\tx\nL001\t1\nL002\t2\nL001\t3\n")
    old_meta = RC.META
    RC.META = dup
    try:
        RC.read_metadata()
        raise AssertionError("duplicate metadata IDs accepted")
    except RuntimeError as e:
        check("duplicate" in str(e), f"duplicate message {e}")
    finally:
        RC.META = old_meta
    pp = tmpd / "PASSED_probe.json"
    cur_src = {f: RP.sha256(os.path.join(HERE, f)) for f in sorted(os.listdir(HERE)) if f.endswith(".py")}
    good_dig = RP.sha256(os.path.join(HERE, "SHA256SUMS"))
    for dig, ok_ in ((good_dig, True), ("0" * 64, False), (None, False)):
        pp.write_text(json.dumps(dict(status="pass", source_sha256=cur_src, sha256sums_digest=dig)))
        try:
            RP.verify_selftest_gate(pp, HERE)
            check(ok_, f"gate accepted digest {dig}")
        except RuntimeError:
            check(not ok_, "gate rejected the correct SHA256SUMS digest")
    os.unlink(pp)
    try:
        RP.verify_selftest_gate(pp, HERE)
        raise AssertionError("gate accepted a missing PASSED.json")
    except RuntimeError:
        pass
    check("verify_selftest_gate(" in src, "rs_pipeline.main does not verify the PASSED.json digest")
    res["B1"] = "metadata-wide preflight + digest gate"
    # ---- A3: zero-margin 2x2 tables -> NaN + unestimable_zero_margin; Haldane only with positive margins
    for cells in ((0, 0, 5, 5), (5, 5, 0, 0), (0, 4, 0, 6), (3, 0, 4, 0)):
        o, st = A.odds_ratio_status(*cells)
        check(math.isnan(o) and st == A.ZERO_MARGIN, f"zero margin {cells} -> {o} {st}")
    o, st = A.odds_ratio_status(0, 3, 5, 5)
    check(st == "ok" and abs(o - (0.5 * 5.5) / (3.5 * 5.5)) < 1e-12, f"Haldane {o}")
    o, st = A.odds_ratio_status(2, 3, 4, 5)
    check(st == "ok" and abs(o - (2 * 5) / (3 * 4)) < 1e-12, "plain OR")
    nU = 200
    ins = np.zeros(nU, bool)
    ins[:20] = True
    tierl = np.array(["Tier3_Pure_SNP"] * 100 + ["Tier2_NonTE_PAV"] * 100, dtype=object)
    blkU = np.arange(nU) // 10
    en = A.enrichment(ins, tierl, blkU, dict(Tier1_TE_PAV=np.zeros(nU, bool), Tier2_NonTE_PAV=tierl == "Tier2_NonTE_PAV"),
                      nboot=50)
    e1 = en[0]
    check(e1["status_vs_T3"] == A.ZERO_MARGIN and math.isnan(e1["OR_vs_T3"]) and math.isnan(e1["OR_vs_T3_ci"][0])
          and math.isnan(e1["p_vs_T3"]) and math.isnan(e1["OR_vs_background"]), f"empty-tier enrichment {e1}")
    check(en[1]["status_vs_T3"] == "ok" and np.isfinite(en[1]["OR_vs_T3"]) and en[1]["n_in"] == 0,
          f"single zero cell with positive margins uses Haldane {en[1]}")
    # ---- A4: per-replicate >= 10 resampled bins and dR2 > 0.005; >= 20 % finite replicates
    sh = boot_ratio([0.1, 0.1, 0.004, 0.1], [0.05, 0.05, 0.0, 0.05], [10, 9, 20, 30])
    check(np.isfinite(sh[0]) and np.isnan(sh[1]) and np.isnan(sh[2]) and abs(sh[3] - 0.5) < 1e-12, f"boot_ratio {sh}")
    x = np.full(100, np.nan)
    x[:19] = rng.normal(size=19)
    ci, st, nf = boot_ci(x, 100)
    check(math.isnan(ci[0]) and st == UNEST and nf == 19, "19 % finite -> NaN CI")
    x[:20] = rng.normal(size=20)
    ci, st, _ = boot_ci(x, 100)
    check(np.isfinite(ci[0]) and st == "ok", "20 % finite -> CI")
    check(RS.boot_min_finite(1000) == 200, "200 of B = 1000")
    sel = np.arange(10)
    blk2 = np.array([0] * 9 + [1])                          # replicate (0, 2) resamples 2 bins < 10
    R = np.full(10, 0.6)
    Z = np.zeros((5, 10))
    ss = shadow_summary(R, R * 0.5, Z, Z, np.zeros(10), np.zeros(10), sel, blk2, 400, 11)
    Cb, inv = A.block_counts(blk2, 400, np.random.default_rng(11))
    want = float(np.mean(Cb[:, inv].sum(1) < 10))
    check(abs(ss["shadow_boot_unestimable_frac"] - want) < 1e-12 and want > 0.1,
          f"per-replicate n < 10 rule {ss['shadow_boot_unestimable_frac']} vs {want}")
    check(ss["ci_status"] == "ok" and ss["status"] == "ok", f"75 % finite is enough {ss['status']}")
    old = RS.BOOT_MIN_FINITE_FRAC
    RS.BOOT_MIN_FINITE_FRAC = 0.9
    try:
        ss = shadow_summary(R, R * 0.5, Z, Z, np.zeros(10), np.zeros(10), sel, blk2, 400, 11)
    finally:
        RS.BOOT_MIN_FINITE_FRAC = old
    # B2: valid point estimate (n = 10, dR2_L = 0.6 > 0.005) concentrated in one block (9 of 10 bins); only the
    # CI is unestimable -> status ok, finite shadow, ci_status unestimable_ci_low_signal, NaN CI, kept for At/Dt
    check(ss["status"] == "ok" and np.isfinite(ss["shadow"]) and abs(ss["shadow"] - 0.5) < 1e-12
          and ss["ci_status"] == RS.UNEST_CI and math.isnan(ss["shadow_ci"][0]) and math.isnan(ss["shadow_ci"][1]),
          f"CI-only unestimable {ss['status']} {ss['ci_status']} {ss['shadow']} {ss['shadow_ci']}")
    check(A.point_shadow(ss) == ss["shadow"], "subgenome filter dropped a valid point estimate")
    pc = {c: 0.5 for c in ("A01", "A02", "A03", "D01", "D02", "D03")}
    pc["A04"] = A.point_shadow(ss)
    pc["D04"] = A.point_shadow(dict(status=UNEST, shadow=math.nan, ci_status=UNEST))
    sgt = A.subgenome_tests(pc)
    check(sgt["n_At"] == 4 and sgt["n_Dt"] == 3, f"subgenome test retention {sgt}")
    check(RS.ci_status_of(UNEST, "ok") == UNEST and RS.ci_status_of("ok", "ok") == "ok"
          and RS.ci_status_of("ok", UNEST) == RS.UNEST_CI, "ci_status_of")
    bq = dict(delta_fwd_ci=(0.1, 0.2), delta_rev_ci=(0.0, 0.1), asym_ci=(0.05, 0.15), boot_status=UNEST,
              boot_n_finite=3)
    f1 = A.cv_ci_fields(dict(status="ok"), bq)
    check(f1["ci_status"] == RS.UNEST_CI and math.isnan(f1["asym_ci_boot_lo"]), f"cv_ci_fields low-signal {f1}")
    f2 = A.cv_ci_fields(dict(status="ok"), dict(bq, boot_status="ok"))
    check(f2["ci_status"] == "ok" and f2["asym_ci_boot_lo"] == 0.05, f"cv_ci_fields ok {f2}")
    f3 = A.cv_ci_fields(dict(status=UNEST), dict(bq, boot_status="ok"))
    check(f3["ci_status"] == UNEST and math.isnan(f3["asym_ci_boot_hi"]), f"cv_ci_fields no point {f3}")
    check(A.cv_ci_fields(dict(status="ok"), None)["ci_status"] == "not_bootstrapped", "cv_ci_fields no bootstrap")
    check("A.point_shadow(r)" in inspect.getsource(RP.main), "At-vs-Dt filter not on the point estimate")
    sm = A.summarize_cv([dict(subset="all", mode="excess", q=0.2, **{k: 0.1 for k in (
        "delta_fwd", "delta_rev", "asym", "fwd_dL", "fwd_dO", "rev_dL", "rev_dO")})])
    check(sm[0]["status"] == "ok", "summarize_cv point status")
    res["B2"] = dict(shadow=ss["shadow"], ci_status=ss["ci_status"])
    # ---- A5: exactly tied s_2 == s_3 -> Gram path defers to the SVD; |dR2| < 1e-12; non-tied untouched
    n14 = 14
    Qe = design_basis(n14, np.array([0] * 7 + [1] * 7))
    Ms, tied = [], []
    for i in range(60):
        U_, _ = np.linalg.qr(residualize(Qe, rng.normal(size=(n14, 4))))
        V_, _ = np.linalg.qr(rng.normal(size=(30, 4)))
        sv = [5.0, 3.0, 3.0, 1.0] if i % 2 == 0 else [5.0, 3.0, 2.0, 1.0]
        Ms.append(U_ @ np.diag(sv) @ V_.T)
        tied.append(i % 2 == 0)
    tied = np.array(tied)
    G = np.stack([M @ M.T for M in Ms])
    w = np.linalg.eigh(0.5 * (G + np.transpose(G, (0, 2, 1))))[0][:, ::-1]
    check(np.array_equal(gram_tie(w, 2), tied), "gram_tie detects exactly the tied windows")
    Q, ke, nfb = bases_gram(project_gram(G, Qe), 2, lambda i: basis_svd(residualize(Qe, Ms[i]), 2))
    check(nfb == int(tied.sum()), f"tied windows sent to the SVD fallback: {nfb} vs {int(tied.sum())}")
    Y = residualize(Qe, rng.normal(size=(n14, len(Ms))))
    rg = r2_obs(Q, Y, ke)
    rs_ = np.array([((basis_svd(residualize(Qe, M), 2)[0].T @ Y[:, i]) ** 2).sum() / (Y[:, i] @ Y[:, i])
                    for i, M in enumerate(Ms)])
    dm = float(np.max(np.abs(rg - rs_)))
    check(dm < 1e-12, f"tied-spectrum Gram vs SVD max |dR2| = {dm:.3e}")
    res["A5_tied_max_dR2"] = dm
    # ---- B3: unified gram_tie (truncation-boundary gap OR cutoff straddling), k = 2 (CV) and k = 3 (screen)
    lam_str = [1.0, 1.01e-8, 9.9e-9, 1e-12, 0.0]
    lam_tie = [1.0, 0.5, 0.5, 0.5, 0.0]
    for k_ in (2, 3):
        for lam in (lam_str, lam_tie):
            wl = np.array([lam])
            check(bool(gram_tie(wl, k_)[0]) and bool(gram_tie(wl[:, :k_ + 1], k_)[0]),
                  f"gram_tie misses {lam} at k={k_}")
        check(not gram_tie(np.array([[25.0, 9.0, 4.0, 1.0, 0.0]]), k_)[0], f"false tie at k={k_}")
    check(not gram_tie(np.array([[1.0, 1e-3, 0.0, 0.0]]), 3)[0], "rank-2 window with clean gap flagged at k=3")
    worst = 0.0
    for k_ in (2, 3):
        for lam in (lam_str, lam_tie):
            Ms3 = []
            for i in range(12):
                U_, _ = np.linalg.qr(residualize(Qe, rng.normal(size=(n14, 4))))
                V_, _ = np.linalg.qr(rng.normal(size=(30, 4)))
                Ms3.append(U_ @ np.diag(np.sqrt(lam[:4])) @ V_.T)
            G3 = np.stack([M @ M.T for M in Ms3])
            Q3, ke3, nfb3 = bases_gram(project_gram(G3, Qe), k_, lambda i: basis_svd(residualize(Qe, Ms3[i]), k_))
            check(nfb3 == len(Ms3), f"k={k_} {lam[:3]}: {nfb3} of {len(Ms3)} windows sent to the SVD fallback")
            Y3 = residualize(Qe, rng.normal(size=(n14, len(Ms3))))
            r3 = r2_obs(Q3, Y3, ke3)
            d3 = []
            for i, M in enumerate(Ms3):
                qd = basis_svd(residualize(Qe, M), k_)[0]
                d3.append(((qd.T @ Y3[:, i]) ** 2).sum() / (Y3[:, i] @ Y3[:, i]))
            dm3 = float(np.nanmax(np.abs(r3 - np.array(d3))))
            check(dm3 < 1e-12, f"k={k_} {lam[:3]} Gram+fallback vs SVD |dR2| = {dm3:.3e}")
            worst = max(worst, dm3)
    src_scr = inspect.getsource(A.screen_chrom)
    check("gram_tie(w[None], k)" in src_scr, "screen_chrom does not use the unified gram_tie")
    res["B3_max_dR2"] = worst
    # ---- A8: in-chunk slicing + projection == projecting the full stack; CV universe must be pre-sliced
    m29 = 29
    Xr = [rng.binomial(2, 0.3, size=(m29, 40)).astype(float) for _ in range(23)]
    Graw = np.stack([X @ X.T for X in Xr])
    S = np.sort(rng.choice(m29, 14, replace=False))
    QeS = design_basis(14, np.array([0] * 7 + [1] * 7))
    fbS = lambda i: basis_svd(residualize(QeS, Xr[i][S]), 2)
    Qa, ka, _ = bases_gram(project_gram(Graw[:, S][:, :, S], QeS), 2, fbS)
    Qb, kb, _ = bases_gram(Graw, 2, fbS, chunk=5, Qe=QeS, S=S)
    Ys = residualize(QeS, rng.normal(size=(14, 23)))
    check(np.array_equal(ka, kb) and np.nanmax(np.abs(r2_obs(Qa, Ys, ka) - r2_obs(Qb, Ys, kb))) < 1e-12,
          "chunked in-loop projection differs from the full-stack projection")
    try:
        YLn = np.ones((29, 5))
        YLn[3, 2] = np.nan
        A.cv_setup(np.zeros((5, 29, 29)), YLn, np.ones((29, 5)), np.arange(5), np.zeros(29), {})
        raise AssertionError("cv_setup accepted a NaN (unsliced) CV universe")
    except ValueError:
        pass
    finally:
        A._CV.clear()
    check(RC.N_SPLITS == 250 and RC.N_SPLITS_NATIVE == 60, f"splits {RC.N_SPLITS} / {RC.N_SPLITS_NATIVE}")
    sig = inspect.signature(E.minimap2_te_frac).parameters["timeout"].default
    msrc = inspect.getsource(E.minimap2_te_frac)
    check(sig == 600 and '"asm20"' in msrc and '"--secondary=no"' in msrc, f"minimap2 timeout {sig}")
    # measured 1-core batched CV throughput (one split = two half evaluations, as in cv_one)
    nb_t = 6000
    Xt = rng.binomial(2, 0.3, size=(nb_t, m29, 12)).astype(np.float64)
    Gt = np.einsum("bij,bkj->bik", Xt, Xt)
    YLt, YOt = rng.normal(size=(m29, nb_t)), rng.normal(size=(m29, nb_t))
    st29 = np.array([0 if s_[0] == "L" else 1 for s_ in SAMPLES29])
    sp = A.cv_splits(st29, n_splits=3)
    fbt = lambda i, S_, Qe_: basis_svd(residualize(Qe_, Xt[i][S_]), 2)
    t0 = time.time()
    for a_, b_ in sp:
        half_stats(Gt, YLt, YOt, st29, a_, 2, fbt)
        half_stats(Gt, YLt, YOt, st29, b_, 2, fbt)
    dt = time.time() - t0
    rate = nb_t * len(sp) / dt
    n_valid = 55000
    work = n_valid * RC.N_SPLITS + 2 * n_valid * RC.N_SPLITS_NATIVE
    check(work == 20_350_000, f"formal CV work {work}")
    est = work / (CV_SCALING_16CORE * rate)          # conservative 12x speed-up on 16 cores
    res["A8_cv_throughput"] = dict(bins_x_splits_per_sec_1core=round(rate, 1), formal_work_bins_x_splits=work,
                                   projected_16core_formal_cv_sec=round(est, 1), scaling_16core=CV_SCALING_16CORE)
    print(f"[A8] batched CV throughput {rate:.0f} bins*splits/s on 1 core; formal CV work {work:.3g} "
          f"bins*splits -> ~{est:.0f} s on 16 cores at {CV_SCALING_16CORE}x (N_valid = {n_valid})", flush=True)
    check(est < CV_FORMAL_MAX_SEC, f"B6: projected formal CV {est:.0f} s >= {CV_FORMAL_MAX_SEC} s on 16 cores")
    # ---- A6: native-grid bins use the primary universe
    nb6 = 100
    j6 = np.array([10, 31, 50, 69, 70, 50, 50])
    nbn6 = np.full(7, 100)
    U6 = np.array([40, 41, 42, 43, 44, 45, 46])
    in_Ucv6 = np.ones(nb6, bool)
    in_Ucv6[45] = False                 # e.g. not Layer-0 clean on L128
    in_Ucv6[46] = False                 # e.g. primary YL / YO NaN or outside the screen252 universe
    YO6 = np.ones((29, 7))
    YO6[0, 2] = np.nan
    keep6, end6 = RP.native_grid_mask(j6, nbn6, U6, in_Ucv6, YO6)
    check(list(keep6) == [False, True, False, True, False, False, False] and list(end6[:5]) ==
          [True, False, False, False, True], f"native grid mask {keep6} {end6}")
    check(np.all(in_Ucv6[U6[keep6]]), "B4: kept native-grid bin outside the primary Ucv")
    check('assert np.all(in_Ucv[Ug])' in inspect.getsource(RP.main), "B4 runtime assertion missing")
    # ---- A7: every PAF InDel >= 50 bp (incl. 2-50 kb); tiers from the raw union; merge keeps max te / dL
    D = np.array([[1000, 1100], [5000, 10000], [20000, 50000], [100000, 160000], [200000, 200040]])
    I = np.array([[300000, 3000, 0, 3000], [400000, 60, 0, 60], [500000, 30, 0, 30]])
    pe = E.paf_sample_events("L001", {"A01": dict(D=D, I=I, gaps=[])}, {}, {})
    check(sorted(pe["L"][pe["kind"] == 0].tolist()) == [100, 5000, 30000, 60000]
          and sorted(pe["L"][pe["kind"] == 1].tolist()) == [60, 3000], f"PAF InDel length bands {pe['L']}")
    gen = Genome({c: 60 * BIN for c in CHROMS})
    ev = lambda s0, L, te: E._table(dict(chrom=[0], s=[s0], e=[s0 + L], L=[L], te=[te], kind=[0], source=[1]))
    evc = lambda ci_, s0, L, te: E._table(dict(chrom=[ci_], s=[s0], e=[s0 + L], L=[L], te=[te], kind=[0], source=[1]))
    raw = E.concat_events(ev(10 * BIN + 100, 300, 0.0), ev(10 * BIN + 150, 300, 0.30),      # nonTE + chimeric
                          ev(30 * BIN + 100, 300, 0.0), ev(30 * BIN + 120, 300, 0.95),      # nonTE + TE
                          ev(45 * BIN + 100, 100, 0.95),                                   # short TE (< dL_min)
                          evc(1, 10 * BIN + 100, 300, 0.0), evc(1, 10 * BIN + 200, 300, math.nan),  # nonTE + NaN te
                          evc(1, 40 * BIN + 100, 300, math.nan),                           # NaN te alone
                          evc(2, 30 * BIN + 100, 300, 0.02))                               # clean nonTE
    TT = E.bin_tiers(raw, gen, w_bins=1, dl_min=200)
    T = TT["tier"]
    g1, g2 = gen.off[CHROMS[1]], gen.off[CHROMS[2]]
    B4 = E.BUCKET4
    check(T[10] == B4 and T[30] == "Tier1_TE_PAV" and T[45] == B4,
          f"raw-union tiers {T[10]} {T[30]} {T[45]}")
    check(T[20] == "Tier3_Pure_SNP" and T[14] == B4 and T[15] == B4 and T[16] == "Tier3_Pure_SNP",
          f"Tier3 +-100 kb {T[14]} {T[15]} {T[16]} {T[20]}")
    # B5: 100 bp te 0.90 at dL_min 200 -> Bucket 4 (never Tier 1/2/3); NaN te -> Bucket 4 (never Tier 2/3)
    check(T[45] == B4 and not TT["tier1_broad"][45], "short high-TE event must land in Bucket 4")
    check(T[g1 + 10] == B4 and T[g1 + 40] == B4 and not TT["tier1_broad"][g1 + 40], f"NaN te {T[g1 + 10]} {T[g1 + 40]}")
    check(T[g2 + 30] == "Tier2_NonTE_PAV" and T[g2 + 34] == B4 and T[g2 + 36] == "Tier3_Pure_SNP",
          f"Tier2 / Bucket4 / Tier3 around a clean nonTE event {T[g2 + 30]} {T[g2 + 34]} {T[g2 + 36]}")
    check(set(T.tolist()) <= set(E.TIER_LABELS), f"labels {set(T.tolist())}")
    au = E.tier_audit(TT, np.ones(gen.n, bool))
    check(sum(au[t_] for t_ in E.TIER_LABELS) == gen.n == au["n_total"] and au[B4] > 0, f"tier audit {au}")
    T20 = E.bin_tiers(raw, gen, w_bins=5, dl_min=50)["tier"]
    check(T20[45] == "Tier1_TE_PAV" and T20[g1 + 40] == B4, "dL_min 50: the 100 bp TE event is Tier 1, NaN never")
    check("Chimeric_PAV" not in inspect.getsource(RP.main) and "Unassigned" not in inspect.getsource(E.bin_tiers),
          "old tier labels remain")
    check(not hasattr(E, "drop_overlapping_source1"), "cross-source dedup still present")
    mg = E.merge_loci(raw)
    m10 = (mg["chrom"] == 0) & (mg["s"] < 11 * BIN) & (mg["e"] > 10 * BIN)      # chrom 1 / 2 carry B5 events at 10 / 30 BIN
    check(int(m10.sum()) == 1 and abs(mg["te"][m10][0] - 0.30) < 1e-12 and mg["L"][m10][0] == 300, "merge_loci te max")
    m30 = (mg["chrom"] == 0) & (mg["s"] < 31 * BIN) & (mg["e"] > 30 * BIN)
    check(int(m30.sum()) == 1 and abs(mg["te_max"][m30][0] - 0.95) < 1e-12, "merge_loci keeps te 0.95")
    res["A7"] = dict(n_raw=E.n_events(raw), n_merged=E.n_events(mg))
    RESULTS["test7"] = dict(status="pass", **res)


# ============================================================================= Test 5 (miniature e2e pipeline)
E2E_LEN = {"A01": 6_000_000, "D01": 5_000_000}
E2E_MINUS = {"H1389", "H1405", "L129", "L289"}
E2E_INS = {"A01": 2_500_123, "D01": 1_800_456}
E2E_DEL = {"A01": 4_000_000, "D01": 3_000_000}
E2E_BIGDEL = {"A01": 3_500_000, "D01": 2_200_000}
E2E_EXTRA_L = ["L211", "L251", "L282"] + [f"L5{i:02d}" for i in range(40)]
E2E_EXTRA_H = ["H900", "H901"]      # metadata rows that are neither screen samples nor assemblies (cworld IS only)


def _cigar(tlen, events):
    parts, cur, qlen = [], 0, tlen
    for tp, op, n in sorted(events):
        parts.append(f"{tp - cur}M{n}{op}")
        if op == "D":
            cur, qlen = tp + n, qlen - n
        else:
            cur, qlen = tp, qlen + n
    parts.append(f"{tlen - cur}M")
    return "".join(parts), qlen


def _write_lines(path, lines):
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def build_e2e(root, rng):
    """Two-chromosome miniature workspace in the real on-disk formats (paths mirror rs_common)."""
    import gzip
    from rs_common import read_cworld_20k
    I = root / "in"
    D = {k: I / k for k in ("cworld", "tad", "chain", "chk", "snp", "stage0", "te", "raw")}
    for p in D.values():
        p.mkdir(parents=True, exist_ok=True)
    ch = list(E2E_LEN)
    vcf_samples = sorted(SAMPLES29 + E2E_EXTRA_L)
    nS = len(vcf_samples)
    _write_lines(D["raw"] / "l128.fai", [f"HC04_{c}\t{L}\t0\t60\t61" for c, L in E2E_LEN.items()]
                 + ["scaffold_9\t50000\t0\t60\t61"])
    md = ["accession\tgroup\tin34\tcis_M\tshort_frac_lt20kb\ttrans_frac\tdup_frac\tmain_flowcell\tflowcells"]
    for s in vcf_samples + ["L128"] + E2E_EXTRA_H:
        md.append(f"{s}\t{s[0]}\t0\t{rng.uniform(50, 200):.3f}\t{rng.uniform(.1, .3):.4f}\t{rng.uniform(.05, .2):.4f}"
                  f"\t{rng.uniform(.1, .3):.4f}\tFC1\tFC1")
    _write_lines(D["chk"] / "metadata301.tsv", md)
    # ---- SNPs (phased, 1-based POS) + a few records the SNP parser must drop
    geno, n_snp = {}, {}
    for c in ch:
        pos = np.unique(rng.integers(1, E2E_LEN[c] + 1, E2E_LEN[c] // 4000))
        p = rng.uniform(0.1, 0.5, len(pos))
        hap = (rng.random((len(pos), nS, 2)) < p[:, None, None]).astype(np.int8)
        geno[c] = (pos, hap.sum(2).astype(np.int8))
        n_snp[c] = len(pos)
        with gzip.open(D["snp"] / f"HC04_{c}_impute.vcf.gz", "wt") as f:
            f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                    + "\t".join(vcf_samples) + "\n")
            gts = np.char.add(np.char.add(hap[:, :, 0].astype(str), "|"), hap[:, :, 1].astype(str))
            for i, x in enumerate(pos):
                f.write(f"HC04_{c}\t{x}\t.\tA\tG\t.\tPASS\t.\tGT\t" + "\t".join(gts[i]) + "\n")
            f.write(f"HC04_{c}\t{E2E_LEN[c] - 5}\t.\tAT\tA\t.\tPASS\t.\tGT\t" + "\t".join(["0|1"] * nS) + "\n")
            f.write(f"HC04_{c}\t{E2E_LEN[c] - 4}\t.\tA\tC,G\t.\tPASS\t.\tGT\t" + "\t".join(["0|1"] * nS) + "\n")
            f.write(f"HC04_{c}\t{E2E_LEN[c] - 3}\t.\tA\tC\t.\tPASS\t.\tGT\t" + "\t".join(["./."] * nS) + "\n")
    # ---- insulation: shared smooth profile + local genetic effects at causal SNPs
    causal = {c: rng.choice(np.nonzero((geno[c][0] > 40 * BIN) & (geno[c][0] < E2E_LEN[c] - 40 * BIN))[0], 15,
                            replace=False) for c in ch}
    si = {s: i for i, s in enumerate(vcf_samples)}

    def profile(s, c, t):
        t = np.asarray(t, float)
        v = np.sin(2 * np.pi * t / 600000 + (0.7 if c == "D01" else 0)) + 0.4 * np.sin(2 * np.pi * t / 170000)
        if s in si:
            b = np.floor(t / BIN)
            for k in causal[c]:
                v = v + 1.2 * (geno[c][1][k, si[s]] - 1.0) * (np.abs(b - (geno[c][0][k] - 1) // BIN) <= 1)
        return v + rng.normal(0, 0.25, len(t))
    for s in sorted(set(vcf_samples) | {"L128"} | set(E2E_EXTRA_H)):
        (D["cworld"] / s).mkdir(exist_ok=True)
        for c in ch:
            n4 = -(-E2E_LEN[c] // 4000)
            st = np.arange(n4) * 4000
            v = profile(s, c, st + 2000)
            body = "\n".join(f"bin{i}\t{st[i]}\t{st[i] + 4000}\t{v[i]:.5f}" for i in range(n4))
            with open(D["cworld"] / s / f"{s}__HC04_{c}--is120001--nt0--ids64001--ss1--immean.insulation", "w") as f:
                f.write("##cworld mock\nheader\tstart\tend\tinsulationScore\n" + body + "\n")
    # ---- PAF (cg:Z CIGAR, +/- strands, TE InDels, secondary lines on A01 only), own GFF, native IS
    lib_te1, lib_te2 = "".join(rng.choice(list("ACGT"), 3000)), "".join(rng.choice(list("ACGT"), 2000))
    _write_lines(D["te"] / "lib.TElib.fa", [">TE1#LTR/Gypsy", lib_te1, ">TE2#DNA/hAT", lib_te2,
                                            ">SR1#Simple_repeat", "AT" * 100])
    gff_line = lambda c, a, b, m: f"HC04_{c}\tEDTA\trepeat\t{a + 1}\t{b}\t.\t+\t.\tID=x;Target \"Motif:{m}\" 1 {b - a}"
    hdr_nat = "chrom\tstart\tend\tc3\tc4\tc5\tc6\tc7\tc8\tinsulationScore"
    for i, s in enumerate(SAMPLES29 + ["L128"]):
        (D["tad"] / s / "20000" / "IS").mkdir(parents=True, exist_ok=True)
        lines, gff, recs = [], [], []
        for c in ch:
            tl = E2E_LEN[c]
            if s == "L128":
                qlen, sd, idx = tl, "+", None
            else:
                evs = [(1_000_000, "D", 20)]
                if i % 3 == 0:
                    evs.append((E2E_INS[c], "I", 1500))
                elif i % 3 == 1:
                    evs.append((E2E_DEL[c], "D", 1200))
                if i % 5 == 2:                       # 2-50 kb band (previously skipped by the PAF extractor)
                    evs.append((E2E_BIGDEL[c], "D", 5000))
                cg, qlen = _cigar(tl, evs)
                sd = "-" if s in E2E_MINUS else "+"
                lines.append(paf(c, qlen, 0, qlen, sd, c, tl, 0, tl, cg))
                if c == "A01":
                    lines.append(paf(c, qlen, 100000, 108000, "+", c, tl, 3_000_000, 3_008_000, "8000M", tp="S", mq=3))
                recs.append(parse_paf_fields(lines[-1 if c != "A01" else -2]))
            if s != "L128":
                idx, _ = build_index([recs[-1]])
                for t0, n, q0, q1 in idx.indels(c)["I"]:
                    gff.append(gff_line(c, int(q0), int(q1), "TE1"))
            gff += [gff_line(c, 200000, 203000, "TE2"), gff_line(c, 600000, 600400, "(AT)n")]
            if s == "L128":
                gff.append(gff_line(c, E2E_DEL[c], E2E_DEL[c] + 1200, "TE1"))
            nq = -(-qlen // BIN)
            qm = np.arange(nq) * BIN + BIN // 2
            if idx is None:
                t, okm = qm.astype(float), np.ones(nq, bool)
            else:
                t, stt = idx.rev(c, qm)
                okm = stt == ST_OK
            v = np.full(nq, np.nan)
            v[okm] = profile(s, c, t[okm])
            _write_lines(D["tad"] / s / "20000" / "IS" / f"{s}_{c}.insulation",
                         [hdr_nat] + [f"{c}\t{j * BIN}\t{(j + 1) * BIN}\t0\t0\t0\t0\t0\t0\t{v[j]:.5f}"
                                      for j in range(nq)])
        if s != "L128":
            (D["chain"] / s).mkdir(exist_ok=True)
            lines.append(paf("scaffold_9", 50000, 0, 20000, "+", "scaffold_9", 50000, 0, 20000, "20000M"))
            _write_lines(D["chain"] / s / f"{s}_vs_L128.paf", lines)
        _write_lines(D["te"] / f"{s}.fa.mod.panEDTA.out.gff", ["##gff-version 3"] + gff)
    # ---- stage-0 tables, rearrangement beds
    _write_lines(D["stage0"] / "clusters.tsv", [
        "cluster\ttype\tchrom_L128\tstart\tend\tlength\tstratum\tte_class\tte_frac\tn_event_samples\textra",
        f"c1\tref_present\tA01\t{E2E_DEL['A01']}\t{E2E_DEL['A01'] + 1200}\t1200\ts\tLTR\t0.95\t10\tx",
        f"c2\tnonref_insert\tA01\t{E2E_INS['A01']}\t{E2E_INS['A01'] + 1}\t1500\ts\tLTR\t0.9\t10\tx",
        f"c3\tref_present\tD01\t{E2E_DEL['D01']}\t{E2E_DEL['D01'] + 1200}\t1200\ts\tNA\tNA\t9\tx",
        "c4\tref_present\tD01\t4500000\t4500300\t300\ts\tNA\t0.0\t0\tx"])
    _write_lines(D["stage0"] / "rearrangement_ld.tsv", ["kind\tchrom\tstart\tend\tn_carriers\tmax_ld_r2\tld_tagged",
                                                        "INV\tHC04_D01\t2000000\t2400000\t5\t0.5\t1",
                                                        "TRA\tHC04_A01\t5000000\t5020000\t3\t0.2\t0"])
    _write_lines(D["raw"] / "INV_position.bed", ["HC04_A01\t5200000\t5300000\tinv1"])
    _write_lines(D["raw"] / "TRA_position.bed", ["HC04_D01\t4000000\t4100000\ttra1", "HC04_D01\t100\t200\tshort"])
    # ---- multi-ALT PAV VCF (PASS / lowad / symbolic); TE insertions carry library sequence
    Lsamp = [s for s in vcf_samples if s[0] == "L"]
    pick = lambda opts: "\t".join(opts[int(k)] if s in Lsamp else "0/0"
                                  for s, k in zip(vcf_samples, rng.integers(0, len(opts), nS)))
    rnd = lambda m: "".join(rng.choice(list("ACGT"), m))
    pav = [("HC04_A01", 1_500_001, "A", f"A{lib_te1[100:700]},A{rnd(300)}", "PASS", ["0/0", "0/1", "1/1", "0/2"]),
           ("HC04_A01", 3_600_001, "G" + rnd(400), "G", "PASS", ["0/0", "0/1", "1/1"]),
           ("HC04_A01", 2_200_001, "A", "<DEL>", "PASS", ["0/0", "0/1"]),
           ("HC04_A01", 2_300_001, "A", "A" + rnd(200), "lowad", ["0/0", "0/1"]),
           ("HC04_D01", 2_700_001, "C", "C" + lib_te2[:800], "PASS", ["0/0", "0/1", "1/1"]),
           ("HC04_D01", 4_300_001, "T", "T" + lib_te2[:800] + ",T" + rnd(90), "PASS", ["0/0", "0/1", "0/2", "./."])]
    with gzip.open(D["raw"] / "pav.vcf.gz", "wt") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                + "\t".join(vcf_samples) + "\n")
        for c, p0, ref, alt, flt, opts in pav:
            f.write(f"{c}\t{p0}\t.\t{ref}\t{alt}\t.\t{flt}\t.\tGT\t{pick(opts)}\n")
    # ---- mock CHK for the A01 bridge
    _write_lines(D["chk"] / "geno_samples.txt", vcf_samples)
    np.savez(D["chk"] / "geno.npz", G=np.concatenate([geno[c][1] for c in ch]),
             chrom=np.concatenate([np.full(n_snp[c], f"HC04_{c}") for c in ch]),
             pos=np.concatenate([geno[c][0] for c in ch]))
    nbA = -(-E2E_LEN["A01"] // BIN)
    X = np.array([read_cworld_20k(D["cworld"] / s / f"{s}__HC04_A01--is120001--nt0--ids64001--ss1--immean.insulation",
                                  nbA) for s in vcf_samples])
    np.savez(D["chk"] / "is301.npz", X=X, S=np.array(vcf_samples))
    cfg = dict(CHROMS=ch, NPERM_SCREEN=50, NPERM_EVAL=100, NBOOT=100, N_SPLITS=20, N_SPLITS_NATIVE=8, CV_NBOOT=50,
               BRIDGE_EXPECT=None, EXPECT_SCREEN=[14 + len(E2E_EXTRA_L), len(E2E_EXTRA_L), len(E2E_EXTRA_L) - 3],
               EXPECT_META=len(vcf_samples) + 1 + len(E2E_EXTRA_H), E2E_TEST=True, EXTRA_READ_ONLY=[str(I)],
               CWORLD=str(D["cworld"]), FEAT_TAD=str(D["tad"]), S1_CHAIN=str(D["chain"]),
               PAF_CACHE_RO=str(I / "paf_cache_absent"), LEGACY_JSON=str(I / "legacy_absent.json"), CHK=str(D["chk"]),
               META=str(D["chk"] / "metadata301.tsv"), SNP_VCF_DIR=str(D["snp"]), STAGE0=str(D["stage0"]),
               CLUSTERS=str(D["stage0"] / "clusters.tsv"), REARR_LD=str(D["stage0"] / "rearrangement_ld.tsv"),
               INV_BED=str(D["raw"] / "INV_position.bed"), TRA_BED=str(D["raw"] / "TRA_position.bed"),
               PAV_VCF=str(D["raw"] / "pav.vcf.gz"), TE_DIR=str(D["te"]), TE_LIB=str(D["te"] / "lib.TElib.fa"),
               L128_FAI=str(D["raw"] / "l128.fai"))
    return cfg, dict(n_snp=n_snp, first_pos={c: int(geno[c][0][0]) for c in ch})


def _run_pipeline(root, cfg, tag, threads=4, timeout=1500):
    import subprocess
    cp = root / f"config_{tag}.json"
    cp.write_text(json.dumps(cfg, indent=1))
    out_root = root / f"out_{tag}"
    out_root.mkdir(exist_ok=True)
    env = {k: v for k, v in os.environ.items() if k in ("PATH", "HOME", "LANG", "LC_ALL", "RS_MINIMAP2", "RS_ZSTD")}
    env.update(RS_CONFIG=str(cp), RS_OUT_ROOT=str(out_root), RS_E2E_SKIP_GATE="1", MPLCONFIGDIR=str(root / "mpl"),
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONHASHSEED="0",
               MPLBACKEND="Agg", PYTHONDONTWRITEBYTECODE="1")
    pr = subprocess.run([sys.executable, "-s", os.path.join(HERE, "rs_pipeline.py"), "--threads", str(threads),
                         "--out", "mini"], cwd=HERE, env=env, capture_output=True, text=True, timeout=timeout)
    (root / f"log_{tag}.txt").write_text(pr.stdout + "\n----- stderr -----\n" + pr.stderr)
    return pr, out_root / "mini"


def test5():
    rng = np.random.default_rng(5)
    root = out_path("selftest", f"e2e_{os.getpid()}", ".keep").parent
    t = time.time()
    cfg, truth = build_e2e(root, rng)
    t_build = time.time() - t
    # negative: a missing per-chromosome SNP VCF must stop the run in the preflight, with no SUCCESS.json
    bad = dict(cfg, SNP_VCF_DIR=str(root / "in" / "snp_absent"))
    pr, out = _run_pipeline(root, bad, "neg", timeout=300)
    check(pr.returncode != 0, "pipeline succeeded without SNP VCFs")
    check("preflight" in pr.stderr and "HC04_A01_impute.vcf.gz" in pr.stderr, f"preflight message: {pr.stderr[-600:]}")
    check(not (out / "SUCCESS.json").exists(), "SUCCESS.json written by a failed run")
    # negative: one missing cworld IS of a screen sample must fail in the sample preflight, BEFORE the PAF scan
    cw = Path(cfg["CWORLD"]) / "L500" / "L500__HC04_D01--is120001--nt0--ids64001--ss1--immean.insulation"
    hid = cw.with_name(cw.name + f".hidden_{os.getpid()}")
    os.replace(cw, hid)
    try:
        pr, out = _run_pipeline(root, cfg, "neg_is", timeout=300)
    finally:
        os.replace(hid, cw)
    check(pr.returncode != 0 and "preflight" in pr.stderr and cw.name in pr.stderr, f"IS preflight: {pr.stderr[-600:]}")
    check("[paf_scan]" not in pr.stdout and "[preflight_static]" in pr.stdout, "sample preflight ran after the PAF scan")
    check(not (out / "SUCCESS.json").exists(), "SUCCESS.json written by a failed run")
    # B1 negative: cworld IS of a non-screen, non-assembly H metadata sample missing -> preflight failure
    cwh = Path(cfg["CWORLD"]) / "H901" / "H901__HC04_D01--is120001--nt0--ids64001--ss1--immean.insulation"
    hidh = cwh.with_name(cwh.name + f".hidden_{os.getpid()}")
    os.replace(cwh, hidh)
    try:
        pr, out = _run_pipeline(root, cfg, "neg_is_H", timeout=300)
    finally:
        os.replace(hidh, cwh)
    check(pr.returncode != 0 and "preflight" in pr.stderr and cwh.name in pr.stderr,
          f"H-sample IS preflight: {pr.stderr[-600:]}")
    check("[paf_scan]" not in pr.stdout and not (out / "SUCCESS.json").exists(), "H-sample preflight too late")
    # B1 negative: metadata row count != EXPECT_META
    pr, out = _run_pipeline(root, dict(cfg, EXPECT_META=cfg["EXPECT_META"] + 1), "neg_meta", timeout=300)
    check(pr.returncode != 0 and "EXPECT" in pr.stderr.upper() and not (out / "SUCCESS.json").exists(),
          f"EXPECT_META mismatch accepted: {pr.stderr[-600:]}")
    # positive run
    t = time.time()
    pr, out = _run_pipeline(root, cfg, "pos")
    t_run = time.time() - t
    check(pr.returncode == 0, f"e2e pipeline rc={pr.returncode}: {pr.stderr[-3000:]}")
    import rs_pipeline as RP
    for f in RP.EXPECTED_OUTPUTS + ["SUCCESS.json", "run_summary.json", "controlA_roundtrip_29x26.tsv"]:
        check((out / f).is_file() and (out / f).stat().st_size > 0, f"missing/empty output {f}")
    succ = json.load(open(out / "SUCCESS.json"))
    tel = succ["telemetry"]
    for k in ("self_maxrss_gb", "children_maxrss_gb", "peak_tree_rss_sum_gb", "peak_tree_nproc", "wall_sec"):
        check(k in tel, f"telemetry lacks {k}")
    summ = json.load(open(out / "run_summary.json"))
    for c in ("A01", "D01"):
        check(summ["snp"][c]["n_snp"] == truth["n_snp"][c], f"{c} n_snp {summ['snp'][c]} != {truth['n_snp'][c]}")
        z = np.load(out.parent / "cache" / "geno" / f"{c}.npz")
        check(int(z["pos"][0]) == truth["first_pos"][c] - 1, f"{c} SNP pos is not 0-based")
    ev = summ["events"]
    check(ev["pav_vcf"]["n_multiallelic_records"] >= 2 and ev["pav_vcf"]["n_symbolic"] >= 1, f"PAV stats {ev}")
    check(ev["minimap2"]["status"] == "ok" and ev["minimap2"]["n_with_hits"] >= 1, f"minimap2 {ev['minimap2']}")
    check(ev["n_events_raw_union"] >= ev["n_events"] and ev["n_paf_merged"] >= 2, f"event counts {ev}")
    check(ev["minimap2"]["timeout_s"] == 600 and "asm20" in ev["minimap2"]["cmd"]
          and "--secondary=no" in ev["minimap2"]["cmd"], f"minimap2 options {ev['minimap2']}")
    check(ev["paf_len_hist"]["[2000,50001)"] >= 1, f"2-50 kb PAF InDels not extracted {ev['paf_len_hist']}")
    from rs_common import CANONICAL_GRIDS
    check(summ["cv"]["n_splits"] == cfg["N_SPLITS"] and summ["cv"]["n_splits_native_grid"] == cfg["N_SPLITS_NATIVE"],
          f"split counts {summ['cv']}")
    for g in CANONICAL_GRIDS:
        gi = summ["cv"]["native_grid"][g]
        check(gi["n_native_bins_mapped"] > 100 and gi["n_native_end_masked"] > 0 and gi["n_cv_bins"] > 10
              and gi["n_splits"] == cfg["N_SPLITS_NATIVE"], f"native grid {g} {gi}")
    check(set(tel.get("cv_throughput", {})) >= {"primary"} | set(CANONICAL_GRIDS), f"cv_throughput {tel}")
    pf = tel.get("preflight", {})
    check(pf.get("n_cworld") == cfg["EXPECT_META"] * len(cfg["CHROMS"]) and pf.get("n_native") == 30 * len(cfg["CHROMS"])
          and pf.get("n_paf") == 29, f"B1 preflight counts {pf}")
    for g in CANONICAL_GRIDS:                                       # B4
        gi = summ["cv"]["native_grid"][g]
        check(gi.get("all_kept_in_primary_Ucv") is True and "n_not_in_primary_Ucv" in gi, f"B4 native grid {g} {gi}")
    rows2 = [l.rstrip("\n").split("\t") for l in open(out / "table2_multithreshold_bidirectional.tsv")]
    h2 = {h: i for i, h in enumerate(rows2[0])}
    check("ci_status" in h2, "B2: table2 lacks ci_status")
    cvr = [r for r in rows2[1:] if r[h2["section"]] in ("split_half_cv", "grid_native_cv")]
    check(cvr and all(r[h2["ci_status"]] in ("ok", "unestimable_ci_low_signal", "unestimable_low_signal",
                                             "not_bootstrapped") for r in cvr), "B2: CV rows lack ci_status")
    hp = open(out / "perchrom_shadow.tsv").readline().rstrip("\n").split("\t")
    check("ci_status" in hp and "status" in hp, "B2: perchrom table lacks ci_status")
    # C2: table1 ci_status columns next to status; table4 CV rows carry real status / ci_status tokens
    PT_ST = ("ok", "unestimable_low_signal")
    CI_ST = ("ok", "unestimable_ci_low_signal", "unestimable_low_signal", "not_bootstrapped")
    rows1 = [l.rstrip("\n").split("\t") for l in open(out / "table1_26chr_summary.tsv")]
    h1 = {h: i for i, h in enumerate(rows1[0])}
    for tg in ("FDRlt0p05", "R2gt0p30"):
        check(f"{tg}_ci_status" in h1 and h1[f"{tg}_ci_status"] == h1[f"{tg}_status"] + 1, f"C2: table1 {tg}_ci_status")
        check(all(r[h1[f"{tg}_status"]] in PT_ST and r[h1[f"{tg}_ci_status"]] in CI_ST[:3] for r in rows1[1:]),
              f"C2: table1 {tg} status tokens {[(r[h1[f'{tg}_status']], r[h1[f'{tg}_ci_status']]) for r in rows1[1:]]}")
    rows4 = [l.rstrip("\n").split("\t") for l in open(out / "table4_sensitivity_matrix.tsv")]
    h4 = {h: i for i, h in enumerate(rows4[0])}
    for sec in ("grid_origin_cv", "grid_native_cv"):
        rr4 = [r for r in rows4[1:] if r[h4["section"]] == sec]
        check(rr4 and all(r[h4["status"]] in PT_ST and r[h4["ci_status"]] in CI_ST for r in rr4),
              f"C2: table4 {sec} status / ci_status {[(r[h4['status']], r[h4['ci_status']]) for r in rr4][:6]}")
    rows3 = [l.rstrip("\n").split("\t") for l in open(out / "table3_te_3tier_decomposition.tsv")]
    h3 = {h: i for i, h in enumerate(rows3[0])}
    aud = [r for r in rows3[1:] if r[h3["section"]] == "tier_audit"]
    check(len(aud) == 8 and all(sum(int(r[h3[t_]]) for t_ in E.TIER_LABELS) == int(r[h3["n_total"]]) for r in aud),
          f"B5: tier audit rows {len(aud)}")
    check(not any(r[h3["tier"]] == E.BUCKET4 for r in rows3[1:] if r[h3["section"]] in ("enrichment", "tier_shadow")
                  and "tier" in h3), "B5: Bucket 4 entered the Tier 1/2/3 contrasts")
    hdr1 = open(out / "table1_26chr_summary.tsv").readline().rstrip("\n").split("\t")
    for k in ("ctrlA_n_fwd_mapped", "ctrlA_n_both_mapped", "ctrlA_pct_exact_of_fwd_median"):
        check(k in hdr1, f"table1 lacks {k}")
    t2 = open(out / "table2_multithreshold_bidirectional.tsv").read()
    check("grid_native_cv" in t2 and "split_half_cv" in t2, "table2 lacks CV sections")
    ca = [l.rstrip("\n").split("\t") for l in open(out / "controlA_roundtrip_29x26.tsv")]
    ix = {h: i for i, h in enumerate(ca[0])}
    for r in ca[1:]:
        nf, nbm = int(r[ix["n_fwd_mapped"]]), int(r[ix["n_both_mapped"]])
        check(nbm <= nf, "n_both_mapped > n_fwd_mapped")
        if nf and nbm:                          # reverse failures count against the forward-mapped denominator
            pe, pb = float(r[ix["pct_exact_of_fwd"]]), float(r[ix["pct_exact_of_both"]])
            check(pe <= 100 * nbm / nf + 1e-6 and abs(pe - pb * nbm / nf) < 1e-3,
                  f"Control A denominator is not n_fwd_mapped: {r}")
    RESULTS["test5"] = dict(status="pass", build_sec=round(t_build, 1), pipeline_sec=round(t_run, 1),
                            n_events=ev["n_events"], n_events_raw_union=ev["n_events_raw_union"],
                            cv_throughput=tel.get("cv_throughput"),
                            native_grid=summ["cv"]["native_grid"], telemetry={k: tel.get(k) for k in (
                                "self_maxrss_gb", "children_maxrss_gb", "peak_tree_pss_gb", "peak_tree_rss_sum_gb")},
                            workdir=str(root))


def main():
    t0 = time.time()
    passed = out_path("selftest", "PASSED.json")
    if passed.exists():                          # a run that fails midway must never leave an old PASSED.json
        os.unlink(passed)
    fails = []
    for name, fn in (("test1", test1), ("test2", test2), ("test3", test3), ("test4", test4),
                     ("test6", test6), ("test7", test7), ("test5", test5)):
        t = time.time()
        try:
            fn()
            RESULTS[name]["sec"] = round(time.time() - t, 2)
            print(f"PASS {name} {RESULTS[name]}", flush=True)
        except Exception as e:
            RESULTS[name] = dict(status="fail", error=f"{type(e).__name__}: {e}", trace=traceback.format_exc()[-2000:])
            fails.append(name)
            print(f"FAIL {name}: {e}\n{traceback.format_exc()}", flush=True)
    src = {f: hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest()
           for f in sorted(os.listdir(HERE)) if f.endswith(".py")}
    sums = os.path.join(HERE, "SHA256SUMS")
    sums_digest = hashlib.sha256(open(sums, "rb").read()).hexdigest() if os.path.exists(sums) else None
    import resource
    thr = (RESULTS.get("test7") or {}).get("A8_cv_throughput") or {}
    peak_kb = max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    rec = dict(status="pass" if not fails else "fail", failed=fails, results=RESULTS, wall_sec=round(time.time() - t0, 1),
               source_sha256=src, sha256sums_digest=sums_digest, numpy=np.__version__,
               cv_bins_x_splits_per_sec_1core=thr.get("bins_x_splits_per_sec_1core"),
               projected_16core_formal_cv_sec=thr.get("projected_16core_formal_cv_sec"),
               projected_16core_formal_cv_limit_sec=CV_FORMAL_MAX_SEC, peak_rss_mb=round(peak_kb / 1024, 1),
               host=os.uname().nodename, time=time.strftime("%Y-%m-%d %H:%M:%S"))
    p = out_path("selftest", "PASSED.json" if not fails else f"FAILED_{os.getpid()}.json")
    tmp = str(p) + f".tmp.{os.getpid()}"
    with open(tmp, "w") as f:
        json.dump(rec, f, indent=1, default=str)
    os.replace(tmp, p)
    print("wrote", p, flush=True)
    sys.exit(0 if not fails else 1)


if __name__ == "__main__":
    main()
