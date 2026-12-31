"""Synthetic self-test suite (compute node only, via run_selftest.sh).  Writes OUT/selftest/PASSED.json
only if every test passes; exit code 1 otherwise.

Test 1  CIGAR liftover exactness (25 kb insertion, deletion NaN, minus strand, ambiguity, round trip)
Test 2  Gram eigensolver == SVD+QR (|dR2| < 1e-12), rank-deficient and monomorphic windows, screen_chrom
        vs brute force, exact permutation expectation vs Monte Carlo
Test 3  L/H confounding null (adjusted + stratified permutations remove the L/H artefact)
Test 4  end-to-end 3-tier simulation (T1 shadow > 0.8, T3 ~ 0, CV asym > 0.5, monotone q, unestimable guard)
"""
import hashlib
import json
import math
import os
import sys
import time
import traceback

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


def main():
    t0 = time.time()
    fails = []
    for name, fn in (("test1", test1), ("test2", test2), ("test3", test3), ("test4", test4)):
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
    rec = dict(status="pass" if not fails else "fail", failed=fails, results=RESULTS, wall_sec=round(time.time() - t0, 1),
               source_sha256=src, numpy=np.__version__, time=time.strftime("%Y-%m-%d %H:%M:%S"))
    p = out_path("selftest", "PASSED.json" if not fails else f"FAILED_{os.getpid()}.json")
    tmp = str(p) + f".tmp.{os.getpid()}"
    with open(tmp, "w") as f:
        json.dump(rec, f, indent=1, default=str)
    os.replace(tmp, p)
    print("wrote", p, flush=True)
    sys.exit(0 if not fails else 1)


if __name__ == "__main__":
    main()
