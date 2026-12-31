"""Array-level analysis steps (no file I/O): Layer 0, screen, cohort evaluation, bin sets, thresholds,
split-half CV, TE-tier statistics, cluster-robust OLS.  Used by rs_pipeline.py and test_synthetic.py."""
import math
import warnings
from collections import OrderedDict, deque

import numpy as np
import scipy.linalg
import scipy.stats

from rs_common import expand_ranges, paint_bins
from rs_common import (BIN, BLOCK_BINS, BP_FLANK_BINS, K_LOCAL, K_SCREEN, MAP_MIN_FRAC, MIN_SNP_SCREEN, NBOOT,
                       NPERM_EVAL, SEED, SEED_BOOT, SEED_SPLIT, WIN)
from rs_stats import SHADOW_MIN_DR2, SHADOW_MIN_N, UNEST, boot_ci, boot_ratio, cv_valid_mask
from rs_stats import (REL_DECISIVE, basis_svd, bases_gram, block_counts, design_basis, directional, empirical_q,
                      exact_perm_expect, gram_tie, half_stats, make_perms, pct, project_gram, r2_obs, r2_perm, residualize,
                      shadow_summary, stratified_splits, wmedian, UNEST_CI, ci_status_of)


# ----------------------------------------------------------------------------- Layer 0
def breakpoint_mask(nb, positions, flank=BP_FLANK_BINS):
    """Bins within `flank` bins of a breakpoint (0-based bp position), exact painting of [p, p+1)."""
    m = np.zeros(nb, bool)
    p = np.asarray(list(positions), np.int64)
    if nb <= 0 or p.size == 0:
        return m
    lo, hi = paint_bins(p, p + 1, nb, flank * BIN)
    idx, _ = expand_ranges(lo, hi)
    m[idx] = True
    return m


def layer0(nb, end_m, map_frac, bp_positions, min_map=MAP_MIN_FRAC):
    """Return (clean mask, component dict) for one chromosome."""
    bp = breakpoint_mask(nb, bp_positions)
    low = map_frac < min_map
    clean = ~(end_m | bp | low)
    return clean, dict(end=end_m, lowmap=low, breakpoint=bp)


# ----------------------------------------------------------------------------- screen
def snp_bins(pos, nb):
    """pos: 0-based SNP positions (rs_geno stores POS - 1), sorted.  Bin = pos // BIN = (POS-1) // BIN."""
    b = np.minimum(np.asarray(pos) // BIN, nb - 1)
    lo = np.searchsorted(b, np.arange(nb), "left")
    hi = np.searchsorted(b, np.arange(nb), "right")
    return lo, hi


def window_ranges(lo, hi, nb, win=WIN):
    i = np.arange(nb)
    return lo[np.maximum(i - win, 0)], hi[np.minimum(i + win, nb - 1)]


def screen_chrom(Gs, lo, hi, Y, ok, Q0, perms, k=K_SCREEN, min_snp=MIN_SNP_SCREEN, win=WIN, extra=None):
    """Sliding-window local-genotype screen on one chromosome.

    Gs: (nsnp, n) dosages (screen-cohort SNPs already MAF-filtered, sorted by position);
    lo/hi: per-bin SNP index ranges; Y: (n, nb) detrended IS; ok: screen-valid bins;
    Q0: (n, q) covariate basis; perms: (P, n).  extra: optional (nsnp, m) dosage matrix whose raw
    window Gram X X^T is accumulated alongside (the 29-assembly evaluation Gram).
    Returns dict R2 (nb), perm (P, nb) float32, nsnp (nb), ke (nb), n_fallback, gram_extra (nb, m, m)."""
    n, nb = Y.shape[0], Y.shape[1]
    W = np.where(ok[None, :], np.nan_to_num(Y), 0.0)
    W = residualize(Q0, W)
    wlo, whi = window_ranges(lo, hi, nb, win)
    nsnp = whi - wlo
    R2 = np.full(nb, np.nan)
    Qs = np.zeros((nb, n, k))
    ke = np.zeros(nb, np.int64)
    nfb = 0
    m = extra.shape[1] if extra is not None else 0
    GX = np.zeros((nb, m, m)) if extra is not None else None
    blocks, xblocks = deque(), deque()
    Gw = np.zeros((n, n))
    Xw = np.zeros((m, m))
    nxt = 0                                   # next bin whose per-bin block enters the window

    def blk(b):
        a = Gs[lo[b]:hi[b]].astype(np.float32)
        g = (a.T @ a).astype(np.float64)
        if extra is not None:
            e = extra[lo[b]:hi[b]].astype(np.float32)
            return g, (e.T @ e).astype(np.float64)
        return g, None

    for i in range(nb):
        top = min(i + win, nb - 1)
        while nxt <= top:
            g, x = blk(nxt)
            Gw += g
            blocks.append((nxt, g))
            if extra is not None:
                Xw += x
                xblocks.append(x)
            nxt += 1
        while blocks and blocks[0][0] < i - win:
            _, g = blocks.popleft()
            Gw -= g
            if extra is not None:
                Xw -= xblocks.popleft()
        if extra is not None:
            GX[i] = Xw
        if not ok[i] or nsnp[i] < min_snp:
            continue
        Gp = project_gram(Gw[None], Q0)[0]
        Gp = 0.5 * (Gp + Gp.T)
        kx = min(k + 1, n)                    # top k + 1 eigenvalues: all that the unified gram_tie veto reads
        w, v = scipy.linalg.eigh(Gp, subset_by_index=[n - kx, n - 1])
        w, v = w[::-1], v[:, ::-1]
        wk = w[:k]
        if wk[0] > 1e-9 and (wk >= REL_DECISIVE * wk[0]).all() and not gram_tie(w[None], k)[0]:
            q, _ = np.linalg.qr(v[:, :k])
            Qs[i] = q
            ke[i] = k
        else:
            nfb += 1
            M = residualize(Q0, Gs[wlo[i]:whi[i]].T.astype(np.float64))
            q, _ = basis_svd(M, k)
            if q is None:
                continue
            Qs[i, :, :q.shape[1]] = q
            ke[i] = q.shape[1]
        y = W[:, i]
        yy = y @ y
        if yy > 0:
            R2[i] = float(((Qs[i].T @ y) ** 2).sum() / yy)
    act = np.nonzero(np.isfinite(R2))[0]
    P = np.full((perms.shape[0], nb), np.nan, np.float32)
    if len(act):
        P[:, act] = r2_perm(Qs[act], W[:, act], perms)
    return dict(R2=R2, perm=P, nsnp=nsnp, ke=ke, n_fallback=nfb, gram_extra=GX)


def loco_pcs(Ks, c, n_pc):
    """Leave-one-chromosome-out PCs: top eigenvectors of sum_{c' != c} K_c'."""
    K = sum(v for kk, v in Ks.items() if kk != c)
    w, v = np.linalg.eigh(0.5 * (K + K.T))
    return v[:, ::-1][:, :n_pc]


def thinned_kernel(G, thin, maf_lo=0.05, maf_hi=0.95):
    H = G[::thin].astype(np.float64)
    p = H.mean(1) / 2
    k = (p > maf_lo) & (p < maf_hi)
    H = (H[k] - 2 * p[k, None]) / np.sqrt(2 * p[k, None] * (1 - p[k, None]))
    return H.T @ H, int(k.sum())


# ----------------------------------------------------------------------------- cohort evaluation
class CohortEval:
    """Per-bin dual-coordinate R^2 on one sample set and its permutation null, restricted to `U`."""

    def __init__(self, U, R2L, R2O, PL, PO, ke, info):
        self.U = np.asarray(U, np.int64)
        self.R2L, self.R2O, self.PL, self.PO, self.ke = R2L, R2O, PL, PO, ke
        self.nbL = PL.mean(0).astype(np.float64)
        self.nbO = PO.mean(0).astype(np.float64)
        self.info = info

    def local(self, bins):
        bins = np.asarray(bins, np.int64)
        if len(self.U) == 0 or len(bins) == 0:
            return np.zeros(0, np.int64)
        idx = np.clip(np.searchsorted(self.U, bins), 0, len(self.U) - 1)
        return idx[self.U[idx] == bins]

    def summary(self, bins, blk, nboot=NBOOT, seed=SEED_BOOT):
        sel = self.local(bins)
        return shadow_summary(self.R2L, self.R2O, self.PL, self.PO, self.nbL, self.nbO, sel, blk[self.U],
                              nboot, seed)


def eval_cohort(G29, YL, YO, U, sidx, strata, adjust, stratified, k=K_LOCAL, nperm=NPERM_EVAL, seed=SEED,
                fallback_X=None, chunk=4096):
    """G29: (Nbins, 29, 29) raw window Grams; YL/YO: (29, Nbins); U: global bins (complete in cohort);
    sidx: cohort sample indices into the 29; strata: 0/1 (L/H) for the cohort samples.
    fallback_X(b, S) -> window dosage matrix (nsnp, |S|) for exact SVD."""
    sidx = np.asarray(sidx)
    st = np.asarray(strata)
    n = len(sidx)
    Qe = design_basis(n, st if adjust and len(np.unique(st)) > 1 else None)
    U = np.asarray(U, np.int64)
    Q = np.zeros((len(U), n, k))
    ke = np.zeros(len(U), np.int64)
    nfb = 0
    for c0 in range(0, len(U), chunk):
        b = U[c0:c0 + chunk]
        def fb(i, b=b):
            if fallback_X is None:
                return None, 0
            M = residualize(Qe, fallback_X(int(b[i]), sidx).T.astype(np.float64))
            return basis_svd(M, k)
        q, kk, nf = bases_gram(G29[b], k, fb, Qe=Qe, S=sidx)
        Q[c0:c0 + len(b)], ke[c0:c0 + len(b)] = q, kk
        nfb += nf
    keep = ke > 0
    U, Q, ke = U[keep], Q[keep], ke[keep]
    yl = residualize(Qe, YL[sidx][:, U])
    yo = residualize(Qe, YO[sidx][:, U])
    perms = make_perms(st if stratified else np.zeros(n), nperm, seed)
    R2L, R2O = r2_obs(Q, yl, ke), r2_obs(Q, yo, ke)
    PL, PO = r2_perm(Q, yl, perms), r2_perm(Q, yo, perms)
    good = np.isfinite(R2L) & np.isfinite(R2O)
    info = dict(n_samples=int(n), n_bins=int(good.sum()), n_fallback=int(nfb), n_rank0=int((~keep).sum()),
                adjust=bool(adjust), stratified=bool(stratified))
    return CohortEval(U[good], R2L[good], R2O[good], PL[:, good], PO[:, good], ke[good], info)


def eval_partial(G29, YL, YO, U, strata29, min_valid, k=K_LOCAL, nperm=NPERM_EVAL, seed=SEED, fallback_X=None):
    """Sensitivity: per bin use the samples finite in BOTH coordinates (matched valid mask, >= min_valid),
    L/H adjusted, stratified permutations; bins grouped by mask pattern."""
    U = np.asarray(U, np.int64)
    V = np.isfinite(YL[:, U]) & np.isfinite(YO[:, U])
    nv = V.sum(0)
    U, V = U[nv >= min_valid], V[:, nv >= min_valid]
    pats, inv = np.unique(np.packbits(V, axis=0).T, axis=0, return_inverse=True)
    inv = np.asarray(inv).ravel()
    parts = []
    for p in range(len(pats)):
        cols = np.nonzero(inv == p)[0]
        sidx = np.nonzero(V[:, cols[0]])[0]
        ce = eval_cohort(G29, YL, YO, U[cols], sidx, np.asarray(strata29)[sidx], True, True, k, nperm, seed,
                         fallback_X)
        parts.append(ce)
    Uall = np.concatenate([c.U for c in parts]) if parts else np.zeros(0, np.int64)
    o = np.argsort(Uall)
    cat = lambda a: np.concatenate(a, axis=-1)[..., o] if parts else np.zeros((nperm, 0))
    ce = CohortEval(Uall[o], cat([c.R2L for c in parts]), cat([c.R2O for c in parts]),
                    cat([c.PL for c in parts]), cat([c.PO for c in parts]), cat([c.ke for c in parts]),
                    dict(n_patterns=int(len(pats)), min_valid=int(min_valid), n_bins=int(len(Uall)),
                         n_samples_hist={int(x): int(y) for x, y in zip(*np.unique(nv[nv >= min_valid], return_counts=True))}))
    return ce


# ----------------------------------------------------------------------------- bin sets
R2_CUTS = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40]
QUANTS = [0.50, 0.20, 0.10, 0.05, 0.02, 0.01]
FDRS = [0.10, 0.05, 0.01]


def threshold_sets(R2, q, universe):
    """Ordered dict name -> sorted global bin indices (all restricted to the screen universe)."""
    u = np.nonzero(universe & np.isfinite(R2))[0]
    S = OrderedDict()
    for t in R2_CUTS:
        S[("R2>=0" if t == 0 else f"R2>{t:.2f}")] = u[R2[u] >= 0] if t == 0 else u[R2[u] > t]
    for f in QUANTS:
        m = max(1, int(round(f * len(u))))
        S[f"Top{int(round(f * 100))}%"] = np.sort(u[np.argsort(-R2[u], kind="stable")[:m]])
    for f in FDRS:
        S[f"FDR<{f:.2f}"] = u[q[u] < f]
    return S


def within_chrom_top(R2, universe, chrom_idx, f):
    out = []
    for c in np.unique(chrom_idx):
        u = np.nonzero(universe & np.isfinite(R2) & (chrom_idx == c))[0]
        if len(u) == 0:
            continue
        m = max(1, int(round(f * len(u))))
        out.append(u[np.argsort(-R2[u], kind="stable")[:m]])
    return np.sort(np.concatenate(out)) if out else np.zeros(0, np.int64)


def screen_fdr(R2, perm, universe):
    q = np.full(len(R2), np.nan)
    u = np.nonzero(universe & np.isfinite(R2))[0]
    q[u] = empirical_q(R2[u], perm[:, u])
    return q


def q_monotone(R2, q):
    f = np.isfinite(R2) & np.isfinite(q)
    o = np.argsort(-R2[f], kind="stable")
    return bool(np.all(np.diff(q[f][o]) >= -1e-12))


# ----------------------------------------------------------------------------- subgenome tests
def subgenome_tests(per_chrom):
    """per_chrom: {chrom: shadow}; Mann-Whitney At vs Dt and Wilcoxon paired homoeologs."""
    At = {c: v for c, v in per_chrom.items() if c[0] == "A" and np.isfinite(v)}
    Dt = {c: v for c, v in per_chrom.items() if c[0] == "D" and np.isfinite(v)}
    r = dict(n_At=len(At), n_Dt=len(Dt), median_At=float(np.median(list(At.values()))) if At else math.nan,
             median_Dt=float(np.median(list(Dt.values()))) if Dt else math.nan)
    if len(At) >= 3 and len(Dt) >= 3:
        r["mwu_p"] = float(scipy.stats.mannwhitneyu(list(At.values()), list(Dt.values()),
                                                   alternative="two-sided").pvalue)
    else:
        r["mwu_p"] = math.nan
    pairs = [(At[c], Dt["D" + c[1:]]) for c in At if "D" + c[1:] in Dt]
    r["n_pairs"] = len(pairs)
    if len(pairs) >= 5:
        a = np.array(pairs)
        d = a[:, 0] - a[:, 1]
        r["paired_median_diff"] = float(np.median(d))
        r["wilcoxon_p"] = float(scipy.stats.wilcoxon(a[:, 0], a[:, 1]).pvalue) if np.any(d != 0) else 1.0
    else:
        r["paired_median_diff"] = math.nan
        r["wilcoxon_p"] = math.nan
    return r


# ----------------------------------------------------------------------------- split-half CV
_CV = {}


def cv_setup(G29, YL, YO, U, strata, subsets, fallback_X=None, y_cols=None):
    """U: L128 bins whose window Gram is used (G29[U]).  y_cols: columns of YL/YO paired with U
    (default U; the native-grid check passes already-paired (29, len(U)) arrays with y_cols=None and
    YL/YO indexed by position via y_cols=np.arange(len(U)))."""
    yc = U if y_cols is None else y_cols
    if not (np.isfinite(YL[:, yc]).all() and np.isfinite(YO[:, yc]).all()):
        raise ValueError("cv_setup: CV universe must be pre-sliced to valid (29/29 finite) bins")
    _CV.update(G=G29[U], YL=YL[:, yc], YO=YO[:, yc], strata=np.asarray(strata), subsets=subsets,
               fallback_X=fallback_X, U=U)


def _fb_cv(i, S, Qe):
    fx = _CV["fallback_X"]
    if fx is None:
        return None, 0
    M = residualize(Qe, fx(int(_CV["U"][i]), S).T.astype(np.float64))
    return basis_svd(M, K_LOCAL)


CV_QS = [0.20, 0.10, 0.05, 0.02]


def cv_one(args):
    """One split: A->B and B->A, both modes, all q, on the full CV universe and each subset."""
    j, A, B, keep_vectors = args
    hA = half_stats(_CV["G"], _CV["YL"], _CV["YO"], _CV["strata"], A, K_LOCAL, _fb_cv)
    hB = half_stats(_CV["G"], _CV["YL"], _CV["YO"], _CV["strata"], B, K_LOCAL, _fb_cv)
    rows, vecs = [], []
    for direction, d, v in (("A->B", hA, hB), ("B->A", hB, hA)):
        for sub_name, sub in _CV["subsets"].items():
            dd = {k: x[sub] for k, x in d.items() if k != "nfb"}
            vv = {k: x[sub] for k, x in v.items() if k != "nfb"}
            valid = cv_valid_mask(dd, vv)           # both halves x both coordinates, finite, ke >= 1
            for mode in ("excess", "raw"):
                for q in CV_QS:
                    r, sf, sr = directional(dd, vv, q, mode, valid)
                    r.update(split=j, direction=direction, subset=sub_name, mode=mode, q=q)
                    rows.append(r)
                    if keep_vectors and sub_name == "all" and mode == "excess":
                        vecs.append(dict(split=j, direction=direction, q=q, sf=sf, sr=sr,
                                         exL=vv["rL"] - vv["nL"], exO=vv["rO"] - vv["nO"]))
    return rows, vecs, hA["nfb"] + hB["nfb"]


def cv_splits(strata, n_splits=None, seed=SEED_SPLIT):
    from rs_common import N_SPLITS
    n_splits = N_SPLITS if n_splits is None else n_splits
    return stratified_splits(strata, n_splits, seed, {0: 7, 1: 7})


def cv_bootstrap(vecs, blk, nboot=200, seed=SEED_BOOT):
    """Block bootstrap of mean asym over the stored split-evaluations (selection fixed).
    Same unestimable rule as the point estimates, applied per replicate: a direction whose resample holds
    < 10 selected bins (sum of block multiplicities), or whose re-weighted validated selected-coordinate excess
    is <= 0.005, is NaN in that resample; a CI needs >= 20 % finite replicates (else NaN, unestimable)."""
    out = {}
    blk = np.asarray(blk)
    if len(blk) == 0 or not vecs:
        return {q: dict(delta_fwd_ci=(math.nan, math.nan), delta_rev_ci=(math.nan, math.nan),
                        asym_ci=(math.nan, math.nan), n_evals=0, nboot=int(nboot), boot_status=UNEST) for q in CV_QS}
    rng = np.random.default_rng(seed)
    C, inv = block_counts(blk, nboot, rng)
    W = C[:, inv]
    nanb = np.full(nboot, np.nan)

    def one(sel, a, b):
        if len(sel) < SHADOW_MIN_N:
            return nanb
        Ws = W[:, sel]
        return boot_ratio(wmedian(a[sel], Ws), wmedian(b[sel], Ws), Ws.sum(1), SHADOW_MIN_N, SHADOW_MIN_DR2)

    for q in CV_QS:
        V = [v for v in vecs if v["q"] == q]
        if not V:
            out[q] = dict(delta_fwd_ci=(math.nan, math.nan), delta_rev_ci=(math.nan, math.nan),
                          asym_ci=(math.nan, math.nan), n_evals=0, nboot=int(nboot), boot_status=UNEST)
            continue
        acc = []
        for v in V:
            df = one(v["sf"], v["exL"], v["exO"])
            dr = one(v["sr"], v["exO"], v["exL"])
            acc.append((df, dr, df - dr))
        A = np.array(acc)                         # (nev, 3, nboot)
        with np.errstate(invalid="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)      # all-NaN columns -> NaN
            m = np.nanmean(A, axis=0)
        fin = np.isfinite(m[2])
        cf, sf, _ = boot_ci(m[0], nboot)
        cr, sr, _ = boot_ci(m[1], nboot)
        ca, sa, na = boot_ci(m[2], nboot)
        # boot_status: >= 20 % finite replicates for fwd, rev and asym; combined with the CV point-estimate
        # status of each summary row by cv_ci_fields (ci_status)
        out[q] = dict(delta_fwd_ci=cf, delta_rev_ci=cr, asym_ci=ca, n_evals=len(V), nboot=int(nboot),
                      boot_unestimable_frac=float(np.mean(~fin)), boot_n_finite=na,
                      boot_status="ok" if (sf == "ok" and sr == "ok" and sa == "ok") else UNEST)
    return out


def summarize_cv(rows):
    """Mean / median / 2.5-97.5 % over the split-evaluations, per subset x mode x q."""
    from collections import defaultdict
    g = defaultdict(list)
    for r in rows:
        g[(r["subset"], r["mode"], r["q"])].append(r)
    out = []
    for (sub, mode, q), rr in sorted(g.items(), key=lambda x: (x[0][0], x[0][1], -x[0][2])):
        rec = dict(subset=sub, mode=mode, q=q, n_evals=len(rr))
        for k in ("delta_fwd", "delta_rev", "asym", "fwd_dL", "fwd_dO", "rev_dL", "rev_dO"):
            a = np.array([r[k] for r in rr], float)
            rec[k + "_mean"] = float(np.nanmean(a)) if np.isfinite(a).any() else math.nan
            rec[k + "_median"] = float(np.nanmedian(a)) if np.isfinite(a).any() else math.nan
            rec[k + "_p2.5"], rec[k + "_p97.5"] = pct(a)
            rec[k + "_n_unestimable"] = int((~np.isfinite(a)).sum())
        a = np.array([r["asym"] for r in rr], float)
        a = a[np.isfinite(a)]
        rec["frac_asym_gt0"] = float(np.mean(a > 0)) if len(a) else math.nan
        rec["status"] = "ok" if np.isfinite(rec["asym_mean"]) else UNEST     # CV point estimate (mean asym)
        out.append(rec)
    return out


def cv_ci_fields(row, boot):
    """Bootstrap CI columns + ci_status for one CV summary row.  boot: cv_bootstrap()[q] or None (no bootstrap
    for that subset / mode -> ci_status 'not_bootstrapped').  The point-estimate `status` is never changed."""
    out = {}
    keys = ("delta_fwd_ci", "delta_rev_ci", "asym_ci")
    if boot is None:
        for k in keys:
            out[k + "_boot_lo"] = out[k + "_boot_hi"] = math.nan
        out["ci_status"] = "not_bootstrapped" if row["status"] == "ok" else UNEST
        return out
    out["ci_status"] = ci_status_of(row["status"], boot["boot_status"])
    for k in keys:
        lo, hi = boot[k] if out["ci_status"] == "ok" else (math.nan, math.nan)
        out[k + "_boot_lo"], out[k + "_boot_hi"] = lo, hi
    out["boot_n_finite"] = boot.get("boot_n_finite", 0)
    return out


def point_shadow(r):
    """Per-chromosome value entering the At-vs-Dt tests: gated on the POINT estimate only (status ok and finite
    shadow); a CI-unestimable chromosome (ci_status 'unestimable_ci_low_signal') is retained."""
    v = r.get("shadow", math.nan)
    return float(v) if (r.get("status") == "ok" and v is not None and np.isfinite(v)) else math.nan


# ----------------------------------------------------------------------------- TE tiers
TIER_ORDER = ["Tier1_TE_PAV", "Tier2_NonTE_PAV", "Tier3_Pure_SNP", "Bucket4_Chimeric_or_Subthreshold_SV"]
LEN_STRATA = [(50, 200), (200, 1000), (1000, 5000), (5000, math.inf)]


ZERO_MARGIN = "unestimable_zero_margin"


def odds_ratio_status(a, b, c, d):
    """(a/b)/(c/d) for the 2x2 table [[a, b], [c, d]] -> (OR, status).
    Any zero margin (a + b, c + d, a + c, b + d) means one row or column is empty: OR = NaN,
    status 'unestimable_zero_margin' (Haldane +0.5 would fabricate an estimate from an empty set).
    Haldane-Anscombe +0.5 is applied only when all margins are > 0 and some single cell is 0."""
    a, b, c, d = (float(x) for x in (a, b, c, d))
    if min(a + b, c + d, a + c, b + d) <= 0:
        return math.nan, ZERO_MARGIN
    if min(a, b, c, d) == 0:
        a, b, c, d = a + .5, b + .5, c + .5, d + .5
    return (a * d) / (b * c), "ok"


def odds_ratio(a, b, c, d):
    return odds_ratio_status(a, b, c, d)[0]


def _boot_p(x):
    """Two-sided bootstrap P for log OR = 0 over the finite replicates (NaN if none)."""
    lx = np.log(np.asarray(x, float)[np.isfinite(x)])
    if len(lx) == 0:
        return math.nan
    return float(min(1, 2 * (1 + min((lx <= 0).sum(), (lx >= 0).sum())) / (len(lx) + 1)))


def enrichment(in_set, tier, blk, tiers, nboot=NBOOT, seed=SEED_BOOT):
    """in_set: bool over the evaluation universe; tier: labels over the same; blk: 1 Mb block ids.
    A zero-margin table gives OR, CI and P = NaN with status 'unestimable_zero_margin' (point estimate and
    each bootstrap replicate alike)."""
    rng = np.random.default_rng(seed)
    C, inv = block_counts(blk, nboot, rng)
    nb = C.shape[1]
    t3 = tier == "Tier3_Pure_SNP"
    res = []
    nan2 = (math.nan, math.nan)

    def cnt(mask):
        return np.bincount(inv, weights=mask.astype(float), minlength=nb)
    base = dict(t3_in=cnt(t3 & in_set), t3_out=cnt(t3 & ~in_set))
    for name, m in tiers.items():
        a, b = cnt(m & in_set), cnt(m & ~in_set)
        c, d = cnt(~m & in_set), cnt(~m & ~in_set)
        r = dict(tier=name, n_tier=int(m.sum()), n_in=int((m & in_set).sum()), n_set=int(in_set.sum()),
                 n_universe=int(len(in_set)))
        r["frac_of_set"] = r["n_in"] / max(1, r["n_set"])
        r["OR_vs_background"], r["status_vs_background"] = odds_ratio_status(a.sum(), b.sum(), c.sum(), d.sum())
        if name != "Tier3_Pure_SNP":
            r["OR_vs_T3"], r["status_vs_T3"] = odds_ratio_status(a.sum(), b.sum(), base["t3_in"].sum(),
                                                                 base["t3_out"].sum())
        else:
            r["OR_vs_T3"], r["status_vs_T3"] = 1.0, "reference"
        if nb and r["status_vs_background"] == "ok":
            bb = np.array([odds_ratio(*(C[i] @ x for x in (a, b, c, d))) for i in range(nboot)])
            r["OR_vs_background_ci"], r["p_vs_background"] = pct(bb), _boot_p(bb)
        else:
            r["OR_vs_background_ci"], r["p_vs_background"] = nan2, math.nan
        if name == "Tier3_Pure_SNP":
            r["OR_vs_T3_ci"], r["p_vs_T3"] = (1.0, 1.0), 1.0
        elif nb and r["status_vs_T3"] == "ok":
            bt = np.array([odds_ratio(*(C[i] @ x for x in (a, b, base["t3_in"], base["t3_out"])))
                           for i in range(nboot)])
            r["OR_vs_T3_ci"], r["p_vs_T3"] = pct(bt), _boot_p(bt)
        else:
            r["OR_vs_T3_ci"], r["p_vs_T3"] = nan2, math.nan
        res.append(r)
    return res


def ols_cluster(y, X, groups, names):
    """OLS with CR1 cluster-robust SE; t-test with G - 1 df."""
    y = np.asarray(y, float)
    X = np.column_stack([np.ones(len(y))] + [np.asarray(x, float) for x in X])
    names = ["intercept"] + list(names)
    keep = np.isfinite(y) & np.isfinite(X).all(1)
    y, X, g = y[keep], X[keep], np.asarray(groups)[keep]
    n, p = X.shape
    ug, gi = np.unique(g, return_inverse=True)
    G = len(ug)
    if n <= p + 1 or G < 3:
        return dict(n=int(n), n_clusters=int(G), status="too_few", coef=[])
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ X.T @ y
    u = y - X @ beta
    S = np.zeros((G, p))
    np.add.at(S, gi, X * u[:, None])
    meat = S.T @ S
    c = G / (G - 1) * (n - 1) / (n - p)
    V = c * XtX_inv @ meat @ XtX_inv
    se = np.sqrt(np.maximum(np.diag(V), 0))
    t = beta / np.where(se > 0, se, np.nan)
    pv = 2 * scipy.stats.t.sf(np.abs(t), G - 1)
    r2 = 1 - (u @ u) / max(((y - y.mean()) ** 2).sum(), 1e-300)
    return dict(n=int(n), n_clusters=int(G), status="ok", r2=float(r2),
                coef=[dict(term=nm, beta=float(b), se=float(s), t=float(tt), p=float(pp))
                      for nm, b, s, tt, pp in zip(names, beta, se, t, pv)])


def decomposition(d, tier):
    """Share of the total per-bin L128-minus-own R^2 difference carried by each tier."""
    tot = float(np.nansum(d))
    out = []
    for t in TIER_ORDER:
        m = tier == t
        s = float(np.nansum(d[m]))
        out.append(dict(tier=t, n=int(m.sum()), frac_bins=float(m.mean()) if len(m) else math.nan,
                        mean_d=float(np.nanmean(d[m])) if m.any() else math.nan,
                        share_of_total_d=s / tot if tot != 0 else math.nan))
    return out


def block_ids(chrom_idx, local):
    return np.asarray(chrom_idx, np.int64) * 100000 + np.asarray(local) // BLOCK_BINS
