"""26-chromosome dual-coordinate Reference Shadow + 3-tier polymorphic-TE bridge: formal run.

Usage (compute node only, via run_26chr_formal.sh):  python rs_pipeline.py --threads 16 --out formal_v1
All inputs are read-only; everything is written under OUT_ROOT (rs_common.out_path).
"""
import argparse
import hashlib
import json
import math
import multiprocessing as mp
import os
import pickle
import platform
import resource
import sys
import time
from collections import OrderedDict, defaultdict

import numpy as np
import scipy.stats

import rs_analysis as A
import rs_events as E
from rs_common import (BIN, CANONICAL_GRIDS, CHROMS, CHROM_INDEX, COHORTS, CWORLD, H15, INV_BED, INV_MIN_LEN, L14,
                       N_PC, NPERM_SCREEN, OUT_ROOT, PRIMARY, REARR_LD, REF, SAMPLES29, SCREEN_SENS_DROP, SEED,
                       SEED_BOOT, SEED_SPLIT, THIN, TRA_BED, TRA_MIN_LEN, Genome, bare_or_none, chrom_lengths,
                       covariates, cworld_path, detrend, end_mask, finite_or_none, log, native_path, out_path,
                       read_cworld_20k, read_metadata, read_native_20k, subgenome)
from rs_geno import load_snps
from rs_liftover import paf_source, scan_sample
from rs_stats import make_perms, pct

HERE = os.path.dirname(os.path.abspath(__file__))
STRATA29 = np.array([0 if s[0] == "L" else 1 for s in SAMPLES29])
SCREEN_SETS_MAIN = ["FDR<0.05", "R2>0.30", "Top5%", "Top10%"]
PERCHROM_SETS = ["FDR<0.05", "Top10%", "Top10%_within_chrom", "R2>0.20", "R2>0.30"]
ENRICH_SETS = ["R2>0.20", "R2>0.30", "FDR<0.05", "Top5%"]
TIER_SETS = ["FDR<0.05", "R2>0.30", "R2>0.20"]


# ============================================================================= helpers
def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return [jsonable(v) for v in x.tolist()]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return finite_or_none(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


def write_tsv(path, rows, cols=None):
    if cols is None:
        cols = []
        for r in rows:
            for k in r:
                if k not in cols:
                    cols.append(k)

    def fmt(v):
        if v is None:
            return "NA"
        if isinstance(v, (tuple, list)):
            return ",".join(fmt(x) for x in v)
        if isinstance(v, (float, np.floating)):
            return "NA" if not math.isfinite(v) else f"{v:.6g}"
        return str(v)
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(fmt(r.get(c)) for c in cols) + "\n")


def flat_summary(s):
    """shadow_summary dict -> flat columns (CIs split into lo/hi)."""
    out = {}
    for k, v in s.items():
        if isinstance(v, tuple) and len(v) == 2:
            out[k + "_lo"], out[k + "_hi"] = v
        else:
            out[k] = v
    return out


def src_tag(path):
    s = os.stat(path)
    return f"{s.st_size}_{int(s.st_mtime)}"


def sha256(path, bs=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(bs), b""):
            h.update(b)
    return h.hexdigest()


def peak_rss_gb():
    a = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    b = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return dict(self_gb=a / 2 ** 20, max_child_gb=b / 2 ** 20)


# ============================================================================= step 1: PAF scan
def _scan_worker(args):
    s, genome = args
    kind, path = paf_source(s)
    cp = out_path("cache", "scan", f"{s}.pkl")
    tag = f"{kind}:{src_tag(path)}"
    if cp.exists():
        with open(cp, "rb") as f:
            d = pickle.load(f)
        if d.get("_tag") == tag and d.get("_nb") == genome.nb:
            return s, d
    t0 = time.time()
    d = scan_sample(s, genome)
    d["_tag"], d["_nb"], d["paf_kind"], d["scan_sec"] = tag, genome.nb, kind, time.time() - t0
    tmp = str(cp) + f".tmp.{os.getpid()}"
    with open(tmp, "wb") as f:
        pickle.dump(d, f, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp, cp)
    return s, d


# ============================================================================= step 2: insulation
def _is_worker(args):
    s, nb = args
    cp = out_path("cache", "is", f"cworld_{s}.npz")
    p0 = cworld_path(s, CHROMS[0])
    tag = src_tag(p0)
    if cp.exists():
        z = np.load(cp)
        if str(z["tag"]) == tag:
            return s, {c: z[c] for c in CHROMS}
    d = {c: read_cworld_20k(cworld_path(s, c), nb[c]) for c in CHROMS}
    tmp = str(cp) + f".tmp.{os.getpid()}.npz"
    np.savez(tmp, tag=np.array(tag), **d)
    os.replace(tmp, cp)
    return s, d


def _native_worker(s):
    return s, {c: read_native_20k(native_path(s, c)) for c in CHROMS}


# ============================================================================= step 5/6: SNP kernels & screen
_G = {}


def _kernel_worker(c):
    d = load_snps(c)
    gs = d["samples"]
    out = dict(chrom=c, stats=d["stats"], n_snp=int(len(d["pos"])))
    for name, S in _G["screens"].items():
        jj = [gs.index(s) for s in S]
        K, nk = A.thinned_kernel(d["G"][:, jj], THIN)
        out[name] = K
        out[name + "_n_thin"] = nk
    return out


def _screen_worker(c):
    d = load_snps(c)
    gs = d["samples"]
    nb = _G["genome"].nb[c]
    sl = _G["genome"].sl(c)
    res = dict(chrom=c)
    j29 = [gs.index(s) for s in SAMPLES29]
    for name, S in _G["screens"].items():
        jj = [gs.index(s) for s in S]
        Gs = d["G"][:, jj]
        f = Gs.mean(1, dtype=np.float64) / 2
        k = (f > 0.05) & (f < 0.95)
        pos = d["pos"][k]
        Gs = Gs[k]
        lo, hi = A.snp_bins(pos, nb)
        Y = _G["Yscreen"][name][:, sl]
        ok = np.isfinite(Y).all(0) & ~end_mask(nb)
        C0 = np.column_stack([np.ones(len(S)), _G["cov"][name], _G["pcs"][name][c]])
        Q0, _ = np.linalg.qr(C0)
        perms = make_perms(np.zeros(len(S)), NPERM_SCREEN, SEED)
        main = name == "screen252"
        g29 = d["G"][k][:, j29] if main else None
        r = A.screen_chrom(Gs, lo, hi, Y, ok, Q0, perms, extra=g29)
        res[name] = dict(R2=r["R2"], perm=r["perm"], nsnp=r["nsnp"], ke=r["ke"], ok=ok, n_fallback=r["n_fallback"],
                         n_snp_maf=int(k.sum()), rank_C0=int(np.linalg.matrix_rank(C0)))
        if main:
            wlo, whi = A.window_ranges(lo, hi, nb)
            res["G29"] = g29.astype(np.int8)
            res["wlo"], res["whi"] = wlo, whi
            res["gram29"] = r["gram_extra"]
    return res


# ============================================================================= step 12: events
def _events_worker(args):
    s, chrom_res = args
    lib = _G["telib"]
    te_ref = E.load_te_intervals(REF, lib)
    te_own = E.load_te_intervals(s, lib)
    return s, E.paf_sample_events(s, chrom_res, te_ref, te_own)


# ============================================================================= main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--out", default="formal_v1")
    a = ap.parse_args()
    T0 = time.time()
    tele = OrderedDict(start=time.strftime("%Y-%m-%d %H:%M:%S"), host=platform.node(), python=sys.version.split()[0],
                       numpy=np.__version__, scipy=scipy.__version__, threads=a.threads, steps=OrderedDict())
    try:
        prov = json.load(open(os.path.join(HERE, "PROVENANCE.json")))
    except OSError:
        prov = dict(error="PROVENANCE.json missing")
    passed = OUT_ROOT / "selftest" / "PASSED.json"
    if not passed.exists():
        raise SystemExit("self-test has not passed: run run_selftest.sh first")
    ps = json.load(open(passed)).get("source_sha256", {})
    cur = {f: sha256(os.path.join(HERE, f)) for f in sorted(os.listdir(HERE)) if f.endswith(".py")}
    if ps != cur:
        bad = sorted(k for k in set(ps) | set(cur) if ps.get(k) != cur.get(k))
        raise SystemExit(f"PASSED.json was produced by different sources: {bad}")
    tele["selftest_passed"] = json.load(open(passed)).get("time")
    OUT = out_path(a.out, ".keep").parent
    ctx = mp.get_context("fork")

    def step(name, t):
        tele["steps"][name] = dict(sec=round(time.time() - t, 1), **{k: round(v, 2) for k, v in peak_rss_gb().items()})
        log(f"[{name}] {tele['steps'][name]}")

    genome = Genome(chrom_lengths())
    log("genome", genome.n, "bins")
    md = read_metadata()

    # ---------------------------------------------------------------- 1 PAF scan
    t = time.time()
    with ctx.Pool(min(a.threads, 8)) as pool:
        scans = dict(pool.map(_scan_worker, [(s, genome) for s in SAMPLES29], chunksize=1))
    step("paf_scan", t)

    # ---------------------------------------------------------------- 2 insulation
    t = time.time()
    snp_samples = load_snps(CHROMS[0])["samples"]
    L_vcf = [s for s in snp_samples if s[0] == "L"]
    screen252 = [s for s in L_vcf if s not in set(L14)]
    screen249 = [s for s in screen252 if s not in SCREEN_SENS_DROP]
    assert len(L_vcf) == 266 and len(screen252) == 252 and len(screen249) == 249, (len(L_vcf), len(screen252))
    assert all(s in snp_samples for s in SAMPLES29)
    need = sorted(set(screen252) | set(SAMPLES29) | {REF})
    miss = [s for s in need if not cworld_path(s, CHROMS[0]).exists()] + [s for s in screen252 if s not in md]
    if miss:
        raise RuntimeError(f"missing cworld/metadata for {miss}")
    with ctx.Pool(a.threads) as pool:
        raw = dict(pool.map(_is_worker, [(s, genome.nb) for s in need], chunksize=4))
        nat = dict(pool.map(_native_worker, SAMPLES29 + [REF], chunksize=1))

    def L128_matrix(samples):
        Y = np.full((len(samples), genome.n), np.nan)
        for i, s in enumerate(samples):
            for c in CHROMS:
                Y[i, genome.sl(c)] = detrend(raw[s][c])
        return Y
    YL = L128_matrix(SAMPLES29)
    YO = np.full((29, genome.n), np.nan)
    own_status = np.zeros((29, genome.n), np.int8)
    for i, s in enumerate(SAMPLES29):
        for c in CHROMS:
            d = detrend(nat[s][c])
            q = scans[s]["chrom"][c]["fwd_q"]
            stt = scans[s]["chrom"][c]["fwd_status"]
            j = np.where(np.isfinite(q), np.floor(np.nan_to_num(q, nan=-1) / BIN), -1).astype(np.int64)
            okj = (stt == 0) & (j >= 0) & (j < len(d))
            v = np.full(len(q), np.nan)
            v[okj] = d[j[okj]]
            YO[i, genome.sl(c)] = v
            own_status[i, genome.sl(c)] = stt
    Yscreen = {"screen252": L128_matrix(screen252), "screen249": L128_matrix(screen249)}
    step("insulation", t)

    # ---------------------------------------------------------------- 3 controls
    t = time.time()
    ctrlA, ctrlB = [], []
    for s in SAMPLES29:
        for c in CHROMS:
            r = scans[s]["chrom"][c]
            ok = r["fwd_status"] == 0
            rt = r["rt_bin"]
            b = np.arange(genome.nb[c])
            v = ok & (rt >= 0)
            dd = np.abs(rt - b)
            ctrlA.append(dict(sample=s, chrom=c, n_bins=int(len(b)), n_fwd_ok=int(ok.sum()),
                              frac_fwd_ok=float(ok.mean()), n_roundtrip=int(v.sum()),
                              pct_exact=100 * float((dd[v] == 0).mean()) if v.any() else math.nan,
                              pct_le1=100 * float((dd[v] <= 1).mean()) if v.any() else math.nan,
                              pct_exact_of_fwd_ok=100 * float((v & (dd == 0)).sum() / max(1, ok.sum()))))
    for c in CHROMS:
        x = detrend(raw[REF][c])
        y = detrend(nat[REF][c])
        n = min(len(x), len(y))
        x, y = x[:n], y[:n]
        f = np.isfinite(x) & np.isfinite(y)
        if f.sum() > 10:
            pr = float(np.corrcoef(x[f], y[f])[0, 1])
            sr = float(scipy.stats.spearmanr(x[f], y[f]).correlation)
            beta = np.polyfit(y[f], x[f], 1)
            res = x[f] - np.polyval(beta, y[f])
            vf = 1 - float(np.var(res) / np.var(x[f]))
        else:
            pr = sr = vf = math.nan
        ctrlB.append(dict(chrom=c, n=int(f.sum()), pearson=pr, spearman=sr, var_frac_explained=vf))
    write_tsv(OUT / "controlA_roundtrip_29x26.tsv", ctrlA)
    write_tsv(OUT / "controlB_cworld_vs_native_L128.tsv", ctrlB)
    step("controls", t)

    # ---------------------------------------------------------------- 4 Layer 0
    t = time.time()
    bps = defaultdict(list)
    bp_src = defaultdict(int)
    for line in open(INV_BED):
        x = line.split("\t")
        c = bare_or_none(x[0])
        if c and int(x[2]) - int(x[1]) >= INV_MIN_LEN:
            bps[c] += [int(x[1]), int(x[2])]
            bp_src["INV_bed"] += 1
    for line in open(TRA_BED):
        x = line.split("\t")
        c = bare_or_none(x[0])
        if c and int(x[2]) - int(x[1]) >= TRA_MIN_LEN:
            bps[c] += [int(x[1]), int(x[2])]
            bp_src["TRA_bed_ge50kb"] += 1
    with open(REARR_LD) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in f:
            x = line.rstrip("\n").split("\t")
            c = bare_or_none(x[ix["chrom"]])
            s0, e0 = int(x[ix["start"]]), int(x[ix["end"]])
            if c and (x[ix["kind"]] == "INV" or e0 - s0 >= TRA_MIN_LEN):
                bps[c] += [s0, e0]
                bp_src["rearrangement_ld_" + x[ix["kind"]]] += 1
    for s in SAMPLES29:
        for c in CHROMS:
            for ts, te in scans[s]["chrom"][c]["inv_bp"]:
                bps[c] += [ts, te]
                bp_src["paf_minority_strand_ge50kb"] += 1
    clean = np.zeros(genome.n, bool)
    l0 = defaultdict(lambda: np.zeros(genome.n, bool))
    map_frac = np.zeros(genome.n)
    for c in CHROMS:
        sl = genome.sl(c)
        mf = (own_status[:, sl] == 0).mean(0)
        map_frac[sl] = mf
        cm, comp = A.layer0(genome.nb[c], end_mask(genome.nb[c]), mf, bps[c])
        clean[sl] = cm
        for k, v in comp.items():
            l0[k][sl] = v
    step("layer0", t)
    log("Layer0 clean", int(clean.sum()), "of", genome.n, dict(bp_src))

    # ---------------------------------------------------------------- 5 kernels / PCs
    t = time.time()
    screens = OrderedDict(screen252=screen252, screen249=screen249)
    _G.update(screens=screens, genome=genome)
    with ctx.Pool(min(a.threads, 13)) as pool:
        ks = pool.map(_kernel_worker, CHROMS, chunksize=1)
    snp_stats = {r["chrom"]: dict(n_snp=r["n_snp"], **r["stats"]) for r in ks}
    pcs = {}
    for name in screens:
        K = {r["chrom"]: r[name] for r in ks}
        pcs[name] = {c: A.loco_pcs(K, c, N_PC) for c in CHROMS}
    del ks
    cov = {name: covariates(md, S) for name, S in screens.items()}
    step("kernels_pcs", t)

    # ---------------------------------------------------------------- 6 screen
    t = time.time()
    _G.update(Yscreen=Yscreen, cov=cov, pcs=pcs)
    with ctx.Pool(min(a.threads, 13)) as pool:
        scr = {r["chrom"]: r for r in pool.map(_screen_worker, CHROMS, chunksize=1)}
    _G.clear()
    SCR = {}
    for name in screens:
        R2 = np.full(genome.n, np.nan)
        P = np.full((NPERM_SCREEN, genome.n), np.nan, np.float32)
        nsnp = np.zeros(genome.n, np.int64)
        okv = np.zeros(genome.n, bool)
        nfb = 0
        for c in CHROMS:
            sl = genome.sl(c)
            r = scr[c][name]
            R2[sl], P[:, sl], nsnp[sl], okv[sl] = r["R2"], r["perm"], r["nsnp"], r["ok"]
            nfb += r["n_fallback"]
        univ = clean & okv & np.isfinite(R2)
        q = A.screen_fdr(R2, P, univ)
        SCR[name] = dict(R2=R2, perm=P, q=q, universe=univ, nsnp=nsnp, ok=okv, n_fallback=nfb,
                         q_monotone=A.q_monotone(np.where(univ, R2, np.nan), q))
        log("screen", name, "universe", int(univ.sum()), "FDR<0.05", int((q < 0.05).sum()), "fallback", nfb)
    gram29 = np.zeros((genome.n, 29, 29))
    G29, WLO, WHI = {}, {}, {}
    for c in CHROMS:
        gram29[genome.sl(c)] = scr[c]["gram29"]
        G29[c], WLO[c], WHI[c] = scr[c]["G29"], scr[c]["wlo"], scr[c]["whi"]
    del scr

    def fallback_X(b, S):
        c = CHROMS[int(genome.chrom_idx[b])]
        i = int(genome.local[b])
        return G29[c][WLO[c][i]:WHI[c][i]][:, S]
    step("screen", t)

    # ---------------------------------------------------------------- 7 cohort evaluation
    t = time.time()
    base = clean & ~l0["end"]
    CE = OrderedDict()
    for name, (samples, adjust, strat) in COHORTS.items():
        sidx = np.array([SAMPLES29.index(s) for s in samples])
        comp = base & np.isfinite(YL[sidx]).all(0) & np.isfinite(YO[sidx]).all(0)
        U = np.nonzero(comp)[0]
        CE[name] = A.eval_cohort(gram29, YL, YO, U, sidx, STRATA29[sidx], adjust, strat, fallback_X=fallback_X)
        CE[name].info["n_complete"] = int(len(U))
        log("cohort", name, CE[name].info)
    CE["Partial_24to29_LH_adj"] = A.eval_partial(gram29, YL, YO, np.nonzero(base)[0], STRATA29, 24,
                                                 fallback_X=fallback_X)
    log("cohort partial", CE["Partial_24to29_LH_adj"].info)
    step("cohort_eval", t)

    # ---------------------------------------------------------------- 8 bin sets & thresholds
    t = time.time()
    blk = genome.block
    SETS = {}
    for name in screens:
        S = A.threshold_sets(SCR[name]["R2"], SCR[name]["q"], SCR[name]["universe"])
        S["Top10%_within_chrom"] = A.within_chrom_top(SCR[name]["R2"], SCR[name]["universe"], genome.chrom_idx, 0.10)
        SETS[name] = S
    ce = CE[PRIMARY]
    t2 = []
    for sname, bins in SETS["screen252"].items():
        r = flat_summary(ce.summary(bins, blk))
        t2.append(OrderedDict(section="threshold_scan", screen="screen252", cohort=PRIMARY, set=sname,
                              n_set_screen=int(len(bins)), **r))
    perchrom, sub_rows = [], []
    for sname in PERCHROM_SETS:
        bins = SETS["screen252"][sname]
        shad = {}
        for c in CHROMS:
            bc = bins[genome.chrom_idx[bins] == CHROM_INDEX[c]]
            r = ce.summary(bc, blk)
            shad[c] = r.get("shadow", math.nan) if r.get("status") == "ok" else math.nan
            perchrom.append(OrderedDict(set=sname, chrom=c, subgenome=subgenome(c), **flat_summary(r)))
        for sg in ("At", "Dt"):
            bs = bins[np.array([CHROMS[i][0] == sg[0] for i in genome.chrom_idx[bins]], bool)]
            t2.append(OrderedDict(section="subgenome_pooled", screen="screen252", cohort=PRIMARY, set=sname,
                                  subgenome=sg, **flat_summary(ce.summary(bs, blk))))
        st = A.subgenome_tests(shad)
        t2.append(OrderedDict(section="At_vs_Dt_test", screen="screen252", cohort=PRIMARY, set=sname, **st))
        sub_rows.append(dict(set=sname, **st))
    write_tsv(OUT / "perchrom_shadow.tsv", perchrom)
    step("thresholds", t)

    # ---------------------------------------------------------------- 9 split-half CV
    t = time.time()
    Ucv = ce.U[SCR["screen252"]["universe"][ce.U]]
    subsets = OrderedDict(all=np.arange(len(Ucv)))
    for g in CANONICAL_GRIDS:
        i = SAMPLES29.index(g)
        qq = np.full(len(Ucv), np.nan)
        for c in CHROMS:
            m = genome.chrom_idx[Ucv] == CHROM_INDEX[c]
            qq[m] = scans[g]["chrom"][c]["fwd_q"][genome.local[Ucv[m]]]
        ph = np.abs(np.mod(qq, BIN) - BIN / 2)
        subsets[f"grid_{g}_phase_aligned"] = np.nonzero(np.isfinite(qq) & (ph <= 2000))[0]
        subsets[f"grid_{g}_phase_offset"] = np.nonzero(np.isfinite(qq) & (ph > 8000))[0]
        del i
    splits = A.cv_splits(STRATA29)
    rng = np.random.default_rng(SEED_SPLIT + 1)
    boot_ids = set(rng.choice(len(splits), 25, replace=False).tolist())
    A.cv_setup(gram29, YL, YO, Ucv, STRATA29, subsets, fallback_X)
    with ctx.Pool(a.threads) as pool:
        outs = pool.map(A.cv_one, [(j, sp[0], sp[1], j in boot_ids) for j, sp in enumerate(splits)], chunksize=4)
    cv_rows = [r for o in outs for r in o[0]]
    cv_vecs = [v for o in outs for v in o[1]]
    cv_nfb = int(sum(o[2] for o in outs))
    cv_sum = A.summarize_cv(cv_rows)
    cv_boot = A.cv_bootstrap(cv_vecs, blk[Ucv])
    del cv_vecs, outs
    for r in cv_sum:
        b = cv_boot.get(r["q"]) if (r["subset"] == "all" and r["mode"] == "excess") else None
        rr = OrderedDict(section="split_half_cv", screen="none(discovery=half)", cohort=PRIMARY,
                         set=f"{r['subset']}|{r['mode']}|top{int(round(r['q'] * 100))}%", **r)
        if b:
            for k in ("delta_fwd_ci", "delta_rev_ci", "asym_ci"):
                rr[k + "_boot_lo"], rr[k + "_boot_hi"] = b[k]
        t2.append(rr)
    write_tsv(OUT / "cv_split_evaluations.tsv", cv_rows)
    step("split_half_cv", t)

    # ---------------------------------------------------------------- 10 A01 bridge
    t = time.time()
    from rs_bridge import run_bridge
    try:
        bridge = run_bridge({s: scans[s]["legacy_A01"] for s in SAMPLES29},
                            {s: raw[s]["A01"] for s in need})
    except Exception as e:                     # recorded, never silently ignored
        bridge = dict(error=f"{type(e).__name__}: {e}")
    log("bridge", {k: v for k, v in bridge.items() if not isinstance(v, dict)})
    step("a01_bridge", t)

    # ---------------------------------------------------------------- 11 TE event catalogue & tiers
    t = time.time()
    lib = E.te_lib_classes()
    _G.update(telib=lib)
    E.load_te_intervals(REF, lib)               # build the shared cache once
    with ctx.Pool(min(a.threads, 8)) as pool:
        pev = dict(pool.map(_events_worker, [(s, {c: dict(D=scans[s]["chrom"][c]["D"], I=scans[s]["chrom"][c]["I"],
                                                            gaps=scans[s]["chrom"][c]["gaps"]) for c in CHROMS})
                                             for s in SAMPLES29], chunksize=1))
    _G.clear()
    paf_m = E.merge_events(list(pev.values()))
    clu = E.load_clusters()
    keep = E.drop_overlapping_source1(paf_m, clu)
    paf_k = {k: v[keep] for k, v in paf_m.items()}
    S1 = E.concat_events(clu, paf_k)
    pav, seqs, pav_st = E.parse_pav_vcf()
    te_ref = E.load_te_intervals(REF, lib)
    te = np.full(len(pav["s"]), np.nan)
    for ci in np.unique(pav["chrom"]):
        m = (pav["chrom"] == ci) & (pav["kind"] == 0)
        te[m] = E.te_frac(te_ref.get(CHROMS[ci]), pav["s"][m], pav["e"][m])
    frac, mm_info = E.minimap2_te_frac(seqs, a.threads, f"{os.getpid()}_{int(time.time())}")
    mi = pav["kind"] == 1
    te[mi] = frac[pav["seq_id"][mi]] if len(frac) else np.nan
    pav["te"], pav["te_max"] = te, te
    pav["source"] = np.full(len(te), E.SRC_PAV)
    pav["n_carriers"] = np.full(len(te), -1)
    keep2 = E.drop_overlapping_source1(pav, S1)
    S2 = {k: v[keep2] for k, v in pav.items()}
    EV = E.concat_events(S1, S2)
    ev_stats = dict(n_clusters=int(len(clu["s"])), n_paf_merged=int(len(paf_m["s"])), n_paf_kept=int(keep.sum()),
                    n_pav_filtered=int(len(pav["s"])), n_pav_kept=int(keep2.sum()), n_events=int(len(EV["s"])),
                    pav_vcf=pav_st, minimap2=mm_info,
                    te_unknown_frac=float(np.mean(~np.isfinite(EV["te"]))))
    log("events", {k: v for k, v in ev_stats.items() if not isinstance(v, dict)})
    TIERS = OrderedDict()
    for wn, wb in (("W100kb", 5), ("W20kb", 1)):
        for dl in (200, 50):
            TIERS[f"{wn}_dL{dl}"] = E.bin_tiers(EV, genome, w_bins=wb, dl_min=dl)
    PT = TIERS["W100kb_dL200"]
    multi = np.zeros(genome.n)
    secd = np.zeros(genome.n)
    for s in SAMPLES29:
        for c in CHROMS:
            multi[genome.sl(c)] += scans[s]["chrom"][c]["multi"] / 29
            secd[genome.sl(c)] += scans[s]["chrom"][c]["secd"] / 29
    flank_multi = E._window(genome, multi, 5, "sum") / 11
    flank_secd = E._window(genome, secd, 5, "sum") / 11
    step("te_catalogue", t)

    # ---------------------------------------------------------------- 12 TE bridge analyses
    t = time.time()
    t3 = []
    Ue = ce.U[SCR["screen252"]["universe"][ce.U]]
    tierU = PT["tier"][Ue]

    def tier_masks(T, U):
        lab = T["tier"][U]
        return OrderedDict([("Tier1_TE_PAV", lab == "Tier1_TE_PAV"), ("Chimeric_PAV", lab == "Chimeric_PAV"),
                            ("Tier2_NonTE_PAV", lab == "Tier2_NonTE_PAV"), ("Tier3_Pure_SNP", lab == "Tier3_Pure_SNP"),
                            ("Tier1_broad_te50", T["tier1_broad"][U])])
    tm = tier_masks(PT, Ue)
    for sname in ENRICH_SETS:
        ins = np.isin(Ue, SETS["screen252"][sname])
        for r in A.enrichment(ins, tierU, blk[Ue], tm):
            t3.append(OrderedDict(section="enrichment", set=sname, variant="W100kb_dL200", **flat_summary(r)))
    for sname in TIER_SETS:
        bins = SETS["screen252"][sname]
        for tn, m in tm.items():
            for sg in ("All", "At", "Dt"):
                mm = m & np.isin(Ue, bins)
                if sg != "All":
                    mm &= np.array([CHROMS[i][0] == sg[0] for i in genome.chrom_idx[Ue]], bool)
                t3.append(OrderedDict(section="tier_shadow", set=sname, variant="W100kb_dL200", tier=tn, subgenome=sg,
                                      **flat_summary(ce.summary(Ue[mm], blk))))
        mx = PT["max_dl"][Ue]
        ins = np.isin(Ue, bins)
        for lo_, hi_ in A.LEN_STRATA:
            mm = ins & (mx >= lo_) & (mx < hi_)
            t3.append(OrderedDict(section="length_strata", set=sname, variant="W100kb_dL200",
                                  tier=f"maxdL[{lo_},{hi_})", **flat_summary(ce.summary(Ue[mm], blk))))
        mm = ins & (tierU == "Tier3_Pure_SNP")
        t3.append(OrderedDict(section="length_strata", set=sname, variant="W100kb_dL200", tier="Tier3_noPAV",
                              **flat_summary(ce.summary(Ue[mm], blk))))
    for sname in ("R2>0.20", "FDR<0.05"):
        sel = ce.local(np.intersect1d(SETS["screen252"][sname], Ue))
        b = ce.U[sel]
        d = ce.R2L[sel] - ce.R2O[sel]
        X1 = [np.log1p(PT["max_dl"][b]), np.log1p(PT["sum_dl"][b]), (PT["tier"][b] == "Tier1_TE_PAV").astype(float),
              flank_multi[b]]
        nm = ["log1p_maxdL", "log1p_sumdL", "I_T1", "flank_multi_cov"]
        for model, X, names in (("M1", X1, nm), ("M2_plus_secondary_density", X1 + [flank_secd[b]],
                                                 nm + ["secondary_density"])):
            o = A.ols_cluster(d, X, blk[b], names)
            for cf in o.get("coef", []):
                t3.append(OrderedDict(section="ols_cluster_robust", set=sname, variant="W100kb_dL200", model=model,
                                      n_bins=o["n"], n_clusters=o["n_clusters"], r2=o.get("r2"), **cf))
            if not o.get("coef"):
                t3.append(OrderedDict(section="ols_cluster_robust", set=sname, model=model, status=o["status"]))
        for r in A.decomposition(d, PT["tier"][b]):
            t3.append(OrderedDict(section="decomposition", set=sname, variant="W100kb_dL200", **r))
    step("te_bridge", t)

    # ---------------------------------------------------------------- 13 sensitivity matrix
    t = time.time()
    t4 = []
    for cname, cev in CE.items():
        for scn in screens:
            for sname in SCREEN_SETS_MAIN:
                r = cev.summary(SETS[scn][sname], blk)
                t4.append(OrderedDict(section="cohort_x_screen", cohort=cname, screen=scn, set=sname,
                                      n_samples=cev.info.get("n_samples"), **flat_summary(r)))
    for vn, T in TIERS.items():
        tmv = tier_masks(T, Ue)
        for sname in ("FDR<0.05", "R2>0.30"):
            ins = np.isin(Ue, SETS["screen252"][sname])
            for tn in ("Tier1_TE_PAV", "Tier2_NonTE_PAV", "Tier3_Pure_SNP"):
                r = ce.summary(Ue[ins & tmv[tn]], blk)
                t4.append(OrderedDict(section="tier_variant", cohort=PRIMARY, screen="screen252", set=sname,
                                      variant=vn, tier=tn, **flat_summary(r)))
    for r in cv_sum:
        if r["subset"] != "all" and r["mode"] == "excess":
            t4.append(OrderedDict(section="grid_origin_cv", cohort=PRIMARY, set=f"{r['subset']}|top{int(round(r['q'] * 100))}%",
                                  **{k: r[k] for k in ("n_evals", "delta_fwd_mean", "delta_rev_mean", "asym_mean",
                                                       "asym_p2.5", "asym_p97.5", "frac_asym_gt0")}))
    for tag in ("266L", "252L_drop14L"):
        if tag in bridge:
            t4.append(OrderedDict(section="A01_bridge_check", cohort="Legacy_29_unadj(A01,legacy Lift)", screen=tag,
                                  **{k: v for k, v in bridge[tag].items()}))
    step("sensitivity", t)

    # ---------------------------------------------------------------- 14 table 1
    ca = defaultdict(list)
    for r in ctrlA:
        ca[r["chrom"]].append(r)
    cb = {r["chrom"]: r for r in ctrlB}
    t1 = []
    fdr_bins = SETS["screen252"]["FDR<0.05"]
    r3_bins = SETS["screen252"]["R2>0.30"]

    def chrom_row(c, m):
        sc = SCR["screen252"]
        r = OrderedDict(chrom=c, subgenome=subgenome(c) if c != "genome" else "all", n_bins=int(m.sum()),
                        n_end_mask=int((l0["end"] & m).sum()), n_lowmap=int((l0["lowmap"] & m & ~l0["end"]).sum()),
                        n_breakpoint=int((l0["breakpoint"] & m).sum()), n_layer0_clean=int((clean & m).sum()),
                        n_screen_universe=int((sc["universe"] & m).sum()),
                        n_R2gt0p30=int((m[r3_bins]).sum()), n_FDRlt0p05=int((m[fdr_bins]).sum()),
                        median_snps_per_window=float(np.median(sc["nsnp"][m & sc["universe"]])) if (m & sc["universe"]).any() else math.nan)
        rows = ca[c] if c != "genome" else ctrlA
        r["ctrlA_pct_exact_median"] = float(np.nanmedian([x["pct_exact"] for x in rows]))
        r["ctrlA_pct_le1_median"] = float(np.nanmedian([x["pct_le1"] for x in rows]))
        r["ctrlA_pct_exact_min"] = float(np.nanmin([x["pct_exact"] for x in rows]))
        if c != "genome":
            r["ctrlB_pearson"], r["ctrlB_spearman"], r["ctrlB_var_frac"] = (cb[c]["pearson"], cb[c]["spearman"],
                                                                          cb[c]["var_frac_explained"])
        for sname, bins in (("FDR<0.05", fdr_bins), ("R2>0.30", r3_bins)):
            s = ce.summary(bins[m[bins]], blk)
            tagk = sname.replace("<", "lt").replace(">", "gt").replace(".", "p")
            for k in ("n_bins", "dR2_L", "dR2_own", "shadow", "status"):
                r[f"{tagk}_{k}"] = s.get(k)
            r[f"{tagk}_shadow_ci_lo"], r[f"{tagk}_shadow_ci_hi"] = s.get("shadow_ci", (math.nan, math.nan))
        return r
    for c in CHROMS:
        t1.append(chrom_row(c, genome.chrom_idx == CHROM_INDEX[c]))
    t1.append(chrom_row("genome", np.ones(genome.n, bool)))

    # ---------------------------------------------------------------- 15 write tables, figures, report
    write_tsv(OUT / "table1_26chr_summary.tsv", t1)
    write_tsv(OUT / "table2_multithreshold_bidirectional.tsv", t2)
    write_tsv(OUT / "table3_te_3tier_decomposition.tsv", t3)
    write_tsv(OUT / "table4_sensitivity_matrix.tsv", t4)
    np.savez_compressed(OUT / "per_bin_primary.npz", U=ce.U, R2L=ce.R2L, R2O=ce.R2O, nbL=ce.nbL, nbO=ce.nbO,
                        R2_screen=SCR["screen252"]["R2"], q_screen=SCR["screen252"]["q"],
                        universe=SCR["screen252"]["universe"], tier=PT["tier"].astype("U16"),
                        chrom_idx=genome.chrom_idx, local=genome.local)
    summary = dict(
        n_bins_genome=genome.n, n_layer0_clean=int(clean.sum()), breakpoint_sources=dict(bp_src),
        screen={k: dict(universe=int(v["universe"].sum()), fdr05=int((v["q"] < 0.05).sum()),
                        r2gt030=int(len(SETS[k]["R2>0.30"])), n_fallback=v["n_fallback"], q_monotone=v["q_monotone"])
                for k, v in SCR.items()},
        cohorts={k: v.info for k, v in CE.items()}, snp=snp_stats, events=ev_stats, bridge=bridge,
        cv=dict(n_splits=len(splits), n_evals=2 * len(splits), n_fallback=cv_nfb, n_universe=int(len(Ucv)),
                subsets={k: int(len(v)) for k, v in subsets.items()}, boot=cv_boot),
        subgenome_tests=sub_rows,
        paf={s: dict(kind=scans[s]["paf_kind"], **scans[s]["stats"]) for s in SAMPLES29})
    json.dump(jsonable(summary), open(OUT / "run_summary.json", "w"), indent=1)
    t = time.time()
    try:
        import rs_figures
        fig_info = rs_figures.make_all(OUT, t1, t2, t3, perchrom)
    except Exception as e:
        fig_info = dict(error=f"{type(e).__name__}: {e}")
        log("FIGURES FAILED", fig_info)
    step("figures", t)
    import rs_report
    rs_report.write_report(OUT, summary, t1, t2, t3, t4, fig_info)

    # ---------------------------------------------------------------- 16 SUCCESS.json
    tele["wall_sec"] = round(time.time() - T0, 1)
    tele.update(peak_rss_gb())
    files = sorted(p for p in OUT.iterdir() if p.is_file() and p.name != "SUCCESS.json")
    ok = (isinstance(fig_info, dict) and "error" not in fig_info)
    succ = dict(status="success" if ok else "success_with_figure_error", out_dir=str(OUT), provenance=prov,
                telemetry=tele, outputs={p.name: dict(sha256=sha256(p), bytes=p.stat().st_size) for p in files},
                bridge_reproduced_266L=bridge.get("reproduced_266L"), figures=fig_info)
    tmp = OUT / f"SUCCESS.json.tmp.{os.getpid()}"
    json.dump(jsonable(succ), open(tmp, "w"), indent=1)
    os.replace(tmp, OUT / "SUCCESS.json")
    log("DONE", tele["wall_sec"], "s")


if __name__ == "__main__":
    main()
