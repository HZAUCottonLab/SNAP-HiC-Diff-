"""A01 legacy bridge: an exact port of update_dual_coord_29samples.py (cis_model / local_basis /
own_profile / real_null / shadow, block-linear Lift, no Layer-0 mask, centring-only refit).

Expected (dual_coord_29samples.json, 29_T29): 266 L screen -> n = 426 bins, attenuation 0.816293.
The 252-L variant (the 14 L assemblies dropped from the screen) is a soft check (~398 bins, ~0.827).
"""
import json
import math

import numpy as np

import rs_common as C
from rs_common import L14, SAMPLES29, SEED, log, native_path, read_native_20k, smooth
from rs_liftover import LegacyLift

R2_TOP = 0.30
NPERM_LEGACY = 200
K_LEGACY = 2


def _numerical_rank(sv, shape):
    if sv.size == 0 or not sv[0] > 0:
        return 0
    return int(np.sum(sv > max(shape) * np.finfo(np.float64).eps * sv[0]))


def load_chk():
    chk_dir = C.CHK
    gs = [x.strip() for x in open(chk_dir / "geno_samples.txt") if x.strip()]
    z = np.load(chk_dir / "geno.npz")
    Z = np.load(chk_dir / "is301.npz")
    md = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(chk_dir / "metadata301.tsv")}
    return dict(gs=gs, Gall=z["G"], ch=z["chrom"], pos=z["pos"], X=Z["X"], S3=[str(s) for s in Z["S"]], md=md)


def cis_model(chk, exclude=()):
    """Legacy cisq.py screen on A01 (L samples in the SNP panel minus `exclude`)."""
    gs, Gall, ch, posall, X, S3, md = (chk[k] for k in ("gs", "Gall", "ch", "pos", "X", "S3", "md"))
    S = [s for s in S3 if s[0] == "L" and s in gs and s not in set(exclude)]
    ii = [S3.index(s) for s in S]
    jj = [gs.index(s) for s in S]
    N = X.shape[1]
    ok = np.isfinite(X[ii]).all(0) & (np.arange(N) > 30) & (np.arange(N) < N - 30)
    W = np.array([x - smooth(x) for x in X[ii]])
    W[:, ~ok] = 0
    G = Gall[:, jj].astype(np.float32)
    o = ch != "HC04_A01"
    H = G[o][::5]
    p = H.mean(1) / 2
    k = (p > .05) & (p < .95)
    H = ((H[k] - 2 * p[k, None]) / np.sqrt(2 * p[k, None] * (1 - p[k, None]))).astype(np.float64)
    _, v = np.linalg.eigh(H.T @ H)
    PC = v[:, -10:]
    C0 = np.c_[np.ones(len(S)), [math.log10(float(md[s][3])) for s in S], [float(md[s][4]) for s in S],
               [float(md[s][5]) for s in S], [float(md[s][6]) for s in S], PC]
    Q0, _ = np.linalg.qr(C0)
    W = W - Q0 @ (Q0.T @ W)
    a1 = G[~o]
    ps = posall[~o] // 20000
    f = a1.mean(1) / 2
    k = (f > .05) & (f < .95)
    a1 = a1[k] - 2 * f[k, None]
    ps = ps[k]
    snp_idx = np.nonzero(~o)[0][k]
    B, R2, IDX = [], [], {}
    for b in np.nonzero(ok)[0]:
        kk = (ps >= b - 10) & (ps <= b + 10)
        if kk.sum() < 8:
            continue
        M = a1[kk].T.astype(np.float64)
        M = M - Q0 @ (Q0.T @ M)
        _, u = np.linalg.eigh(M @ M.T)
        U = u[:, -3:]
        y = W[:, b]
        R2.append(((U.T @ y) ** 2).sum() / (y @ y))
        B.append(b)
        IDX[b] = snp_idx[kk]
    return dict(B=np.array(B, np.int64), R2=np.array(R2, np.float64), IDX=IDX, n_screen=len(S))


def local_basis(g):
    g = np.asarray(g, dtype=np.float64)
    g = g - g.mean(1, keepdims=True)
    g = g[g.std(1) > 0]
    if g.shape[0] == 0:
        return None
    Xc = g.T
    u, sv, _ = np.linalg.svd(Xc, full_matrices=False)
    ke = min(K_LEGACY, _numerical_rank(sv, Xc.shape))
    if ke == 0:
        return None
    q, _ = np.linalg.qr(u[:, :ke])
    return q


def own_profile_legacy(s, lift, n_bins):
    """n_bins: number of L128 A01 bins of the legacy is301 matrix (X.shape[1]; 5976 on the real data)."""
    v = read_native_20k(native_path(s, "A01"))
    d = v - smooth(v)
    y = np.full(n_bins, np.nan)
    for b in range(n_bins):
        m = b * 20000 + 10000
        lf = lift.lift("A01", m, m + 1, rev=True)
        if not lf or lf[0] != "A01":
            continue
        j = lf[1] // 20000
        if 0 <= j < len(d):
            y[b] = d[j]
    return y


def _r2_bins(Y, bases):
    out = np.full(Y.shape[1], np.nan)
    for i, U in enumerate(bases):
        y = Y[:, i]
        if U is None or not np.isfinite(y).all() or (y @ y) == 0:
            continue
        out[i] = ((U.T @ y) ** 2).sum() / (y @ y)
    return out


def _real_null(Yc, bases):
    rng = np.random.default_rng(SEED)
    real = float(np.nanmedian(_r2_bins(Yc, bases)))
    nulls = np.array([float(np.nanmedian(_r2_bins(Yc[rng.permutation(Yc.shape[0])], bases)))
                      for _ in range(NPERM_LEGACY)])
    return dict(real=real, null=float(np.mean(nulls)), diff=real - float(np.mean(nulls)))


def legacy_shadow(chk, cm, Yl, Yo, bb):
    jj = [chk["gs"].index(s) for s in SAMPLES29]
    bases = [local_basis(chk["Gall"][cm["IDX"][int(b)]][:, jj]) for b in bb]
    res = dict(n_bins=int(len(bb)))
    for coord, Y in (("L128", Yl), ("own", Yo)):
        Yc = Y[:, bb] - Y[:, bb].mean(0)
        for k, v in _real_null(Yc, bases).items():
            res[f"{coord}_{k}"] = v
    dl, do = res["L128_diff"], res["own_diff"]
    res["attenuation"] = 1 - do / dl if dl else math.nan
    return res


def run_bridge(legacy_blocks, my_X_A01=None):
    """legacy_blocks: {sample: [(qname, qs, qe, strand, tname, ts, te), ...]} (tname == 'A01').
    my_X_A01: optional {sample: 20 kb L128 A01 IS from rs_common.read_cworld_20k} for the is301 cross-check."""
    chk = load_chk()
    X, S3 = chk["X"], chk["S3"]
    out = dict()
    if my_X_A01:
        diffs = []
        for s, v in my_X_A01.items():
            if s in S3:
                a = X[S3.index(s)]
                n = min(len(a), len(v))
                f = np.isfinite(a[:n]) & np.isfinite(v[:n])
                diffs.append(float(np.max(np.abs(a[:n][f] - v[:n][f]))) if f.any() else math.nan)
                if (np.isfinite(a[:n]) != np.isfinite(v[:n])).any():
                    diffs[-1] = max(diffs[-1], math.inf) if not math.isnan(diffs[-1]) else math.inf
        out["is301_crosscheck_max_abs_diff"] = float(np.nanmax(diffs)) if diffs else None
        out["is301_crosscheck_n_samples"] = len(diffs)
    lifts = {s: LegacyLift(legacy_blocks[s]) for s in SAMPLES29}
    Yl = np.array([X[S3.index(s)] - smooth(X[S3.index(s)]) for s in SAMPLES29])
    Yo = np.array([own_profile_legacy(s, lifts[s], X.shape[1]) for s in SAMPLES29])
    for tag, excl in (("266L", ()), ("252L_drop14L", tuple(L14))):
        cm = cis_model(chk, excl)
        top = cm["B"][cm["R2"] > R2_TOP]
        keep = np.isfinite(Yl[:, top]).all(0) & np.isfinite(Yo[:, top]).all(0)
        T29 = top[keep]
        r = legacy_shadow(chk, cm, Yl, Yo, T29)
        r.update(n_screen=cm["n_screen"], n_top=int(len(top)))
        out[tag] = r
        log("A01 bridge", tag, {k: r[k] for k in ("n_screen", "n_top", "n_bins", "attenuation")})
    r = out["266L"]
    if C.BRIDGE_EXPECT is None:                 # synthetic e2e workspace: no legacy numbers to reproduce
        out["expected_266L"] = None
        out["reproduced_266L"] = None
        out["soft_check_252L"] = None
        return out
    exp = _legacy_expect(json.load(open(C.LEGACY_JSON)), C.BRIDGE_EXPECT)
    out["expected_266L"] = exp
    out["reproduced_266L"] = bool(r["n_bins"] == exp["n"] and abs(r["attenuation"] - exp["attenuation"]) < exp["tol"])
    r2 = out["252L_drop14L"]
    out["soft_check_252L"] = dict(expected_n=398, expected_attenuation=0.827,
                                  ok=bool(abs(r2["n_bins"] - 398) <= 5 and abs(r2["attenuation"] - 0.827) < 0.01))
    return out


def _legacy_expect(leg, default):
    """Find the 29_T29 block in the legacy json regardless of nesting."""
    def walk(d):
        if isinstance(d, dict):
            if "29_T29" in d and isinstance(d["29_T29"], dict):
                return d["29_T29"]
            for v in d.values():
                r = walk(v)
                if r is not None:
                    return r
        return None
    t = walk(leg) or {}
    return dict(n=int(t.get("n_bins_used", default["n"])),
                attenuation=float(t.get("attenuation", default["attenuation"])), tol=float(default["tol"]))
