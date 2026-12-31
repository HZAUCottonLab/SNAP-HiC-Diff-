"""Linear algebra and resampling core (pure numpy; no file I/O).

Local genotype basis
  M = (I - Q_E Q_E^T) X  (samples x SNPs).  Its top-k left singular vectors span the same space as the
  top-k eigenvectors of M M^T = P_E (X X^T) P_E  (M = U S V^T  =>  M M^T = U S^2 U^T).  So a per-bin raw
  Gram X X^T, stored once, gives the basis for ANY sample subset S: P_{E,S} G[S,S] P_{E,S}; SNPs that are
  monomorphic within S become zero columns of M_S and add nothing to the Gram.
  Rank: SVD rule s_i > max(n, m) eps s_1.  Gram eigenvalues carry absolute error ~eps*lam_1, so
  eigenvalue i is accepted as non-zero only if lam_i >= REL_DECISIVE * lam_1 (i.e. s_i/s_1 >= 1e-4, far
  above the SVD tolerance); any window whose k-th eigenvalue is below that is recomputed by the exact thin
  SVD (fallback), so the rank decision is always the SVD decision.

Exact permutation null
  For a fixed projector A = Q Q^T and a vector y permuted uniformly within strata,
  E[y_pi^T A y_pi] = sum_g [a_g s2_g/n_g + (b_gg - a_g)(S_g^2 - s2_g)/(n_g(n_g-1))] + sum_{g!=h} b_gh m_g m_h
  with a_g = sum_{i in g} A_ii, b_gh = 1_g^T A 1_h, S_g = sum_{i in g} y_i, s2_g = sum_{i in g} y_i^2.
  ||y_pi|| = ||y||, so this / ||y||^2 is the exact permutation expectation of R^2.
"""
import math

import numpy as np

EPS = np.finfo(np.float64).eps
REL_DECISIVE = 1e-8


# ----------------------------------------------------------------------------- bases
def numerical_rank(sv, shape):
    if sv.size == 0 or not sv[0] > 0:
        return 0
    tol = max(shape) * EPS * sv[0]
    return int(np.sum(sv > tol))


def design_basis(n, strata=None):
    """Q_E: intercept, plus stratum indicators (minus one) when strata is given."""
    C = [np.ones(n)]
    if strata is not None:
        for g in np.unique(strata)[1:]:
            C.append((np.asarray(strata) == g).astype(float))
    Q, _ = np.linalg.qr(np.column_stack(C))
    return Q


def residualize(Q, Y):
    return Y - Q @ (Q.T @ Y)


def basis_svd(M, k):
    """Exact path: M samples x SNPs (already residualised).  Drops ~constant columns."""
    M = np.asarray(M, np.float64)
    if M.ndim != 2 or M.shape[1] == 0:
        return None, 0
    sd = M.std(0)
    M = M[:, sd > 1e-10]
    if M.shape[1] == 0:
        return None, 0
    u, sv, _ = np.linalg.svd(M, full_matrices=False)
    rank = numerical_rank(sv, M.shape)
    ke = min(k, rank)
    if ke == 0:
        return None, 0
    q, _ = np.linalg.qr(u[:, :ke])
    return q, rank


def project_gram(G, Q):
    """P G P for a stack G (B, n, n) and design basis Q (n, q), P = I - Q Q^T."""
    A = G - Q @ (Q.T @ G)                 # (I - QQ^T) G      (broadcast matmul)
    return A - (A @ Q) @ Q.T              # ... (I - QQ^T)


def bases_gram(Gp, k, fallback=None, chunk=20000):
    """Gp: (B, n, n) projected Grams.  Returns Q (B, n, k) zero-padded, k_eff (B,), n_fallback.
    fallback(i) -> (q or None, rank) exact SVD for window i (required for ambiguous windows)."""
    B, n, _ = Gp.shape
    Qo = np.zeros((B, n, k))
    ke = np.zeros(B, np.int64)
    nfb = 0
    for c0 in range(0, B, chunk):
        sl = slice(c0, min(B, c0 + chunk))
        G = Gp[sl]
        G = 0.5 * (G + np.transpose(G, (0, 2, 1)))
        w, v = np.linalg.eigh(G)
        w = w[:, ::-1]
        v = v[:, :, ::-1]
        lam1 = w[:, 0]
        kk = min(k, n)
        dec = np.ones(G.shape[0], bool)
        rank_dec = np.zeros(G.shape[0], np.int64)
        for i in range(kk):
            ok = w[:, i] >= REL_DECISIVE * np.maximum(lam1, 0)
            rank_dec += ok & (lam1 > 0)
        # decisive iff the top-k eigenvalues all pass, and lam1 is clearly non-zero
        dec = (rank_dec == kk) & (lam1 > 1e-9)
        idx = np.arange(sl.start, sl.stop)
        good = idx[dec]
        Qo[good, :, :kk] = v[dec][:, :, :kk]
        ke[good] = kk
        for i in idx[~dec]:
            nfb += 1
            if fallback is None:
                raise RuntimeError("ambiguous Gram window and no exact-SVD fallback")
            q, r = fallback(int(i))
            if q is not None:
                Qo[i, :, :q.shape[1]] = q
                ke[i] = q.shape[1]
    # re-orthogonalise (eigh vectors are already orthonormal; QR keeps the stated contract)
    act = ke == k
    if act.any():
        q, _ = np.linalg.qr(Qo[act])
        Qo[act] = q
    return Qo, ke, nfb


# ----------------------------------------------------------------------------- R^2
def r2_obs(Q, Y, ke=None):
    """Q (B, n, k), Y (n, B) -> R^2 (B,)."""
    proj = np.einsum("bik,ib->bk", Q, Y)
    num = (proj ** 2).sum(1)
    den = (Y ** 2).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = num / den
    bad = ~(den > 0)
    if ke is not None:
        bad |= ke == 0
    r[bad] = np.nan
    return r


def r2_perm(Q, Y, perms, chunk=800):
    """(P, B) float32 permutation R^2 with the same sample permutation for every bin."""
    P = perms.shape[0]
    B = Y.shape[1]
    out = np.empty((P, B), np.float32)
    den = (Y ** 2).sum(0)
    Qt = np.transpose(Q, (0, 2, 1))                  # (B, k, n)
    for c0 in range(0, B, chunk):
        sl = slice(c0, min(B, c0 + chunk))
        Yp = np.transpose(Y[:, sl][perms], (2, 1, 0))  # (b, n, P)
        proj = Qt[sl] @ Yp                             # (b, k, P)
        with np.errstate(invalid="ignore", divide="ignore"):
            out[:, sl] = ((proj ** 2).sum(1) / den[sl, None]).T
    return out


def exact_perm_expect(Q, Y, strata):
    """Exact E_pi[R^2] under uniform within-stratum permutation (see module docstring)."""
    strata = np.asarray(strata)
    groups = np.unique(strata)
    den = (Y ** 2).sum(0)
    a, S, s2, ng, col = {}, {}, {}, {}, {}
    for g in groups:
        m = strata == g
        ng[g] = int(m.sum())
        a[g] = (Q[:, m, :] ** 2).sum((1, 2))
        col[g] = Q[:, m, :].sum(1)                 # (B, k)
        S[g] = Y[m].sum(0)
        s2[g] = (Y[m] ** 2).sum(0)
    E = np.zeros(Y.shape[1])
    for g in groups:
        bgg = (col[g] ** 2).sum(1)
        E += a[g] * s2[g] / ng[g]
        if ng[g] > 1:
            E += (bgg - a[g]) * (S[g] ** 2 - s2[g]) / (ng[g] * (ng[g] - 1))
        for h in groups:
            if h != g:
                E += (col[g] * col[h]).sum(1) * (S[g] / ng[g]) * (S[h] / ng[h])
    with np.errstate(invalid="ignore", divide="ignore"):
        return E / den


def make_perms(strata, nperm, seed):
    """(nperm, n) index arrays; permutes within strata (one stratum = unstratified)."""
    strata = np.asarray(strata)
    rng = np.random.default_rng(seed)
    n = len(strata)
    groups = [np.nonzero(strata == g)[0] for g in np.unique(strata)]
    out = np.empty((nperm, n), np.int64)
    for p in range(nperm):
        idx = np.arange(n)
        for pos in groups:
            idx[pos] = pos[rng.permutation(len(pos))]
        out[p] = idx
    return out


# ----------------------------------------------------------------------------- empirical FDR
def empirical_q(obs, perm):
    """q(t) = min_{t' <= t} mean_p #{perm >= t'} / max(1, #{obs >= t'}); evaluated at each obs value."""
    obs = np.asarray(obs, float)
    q = np.full(len(obs), np.nan)
    fin = np.isfinite(obs)
    if not fin.any():
        return q
    o = obs[fin]
    P = perm.shape[0]
    pv = np.sort(perm[:, fin][np.isfinite(perm[:, fin])].ravel())
    t = np.sort(o)                                  # ascending thresholds
    n_obs = len(o) - np.searchsorted(t, t, "left")  # #obs >= t
    n_perm = (len(pv) - np.searchsorted(pv, t, "left")) / P
    fdr = np.minimum(1.0, n_perm / np.maximum(1, n_obs))
    qa = np.minimum.accumulate(fdr)                 # min over t' <= t
    q[fin] = qa[np.searchsorted(t, o, "left")]
    return q


# ----------------------------------------------------------------------------- block bootstrap
def block_counts(blk, nboot, rng):
    ub, inv = np.unique(blk, return_inverse=True)
    nb = len(ub)
    C = rng.multinomial(nb, np.full(nb, 1.0 / nb), size=nboot).astype(np.int32)
    return C, inv


def wmedian(vals, W, chunk=100):
    """Median of each weighted resample: row r of W gives integer multiplicities of vals."""
    vals = np.asarray(vals, float)
    o = np.argsort(vals, kind="stable")
    v = vals[o]
    out = np.empty(W.shape[0])
    for c0 in range(0, W.shape[0], chunk):
        cw = np.cumsum(W[c0:c0 + chunk][:, o], axis=1)
        for r in range(cw.shape[0]):
            T = cw[r, -1]
            if T <= 0:
                out[c0 + r] = np.nan
                continue
            i1 = np.searchsorted(cw[r], (T - 1) // 2 + 1, "left")
            i2 = np.searchsorted(cw[r], T // 2 + 1, "left")
            out[c0 + r] = 0.5 * (v[i1] + v[i2])
    return out


def wmean(vals, W):
    return (W @ np.asarray(vals, float)) / W.sum(1)


def pct(x, lo=2.5, hi=97.5):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return (math.nan, math.nan)
    return (float(np.percentile(x, lo)), float(np.percentile(x, hi)))


def shadow_ratio(dL, dO, n):
    if n < 10 or not np.isfinite(dL) or dL <= 0.005:
        return math.nan, "unestimable_low_signal"
    return 1.0 - dO / dL, "ok"


def shadow_summary(R2L, R2O, PL, PO, nbL, nbO, sel, blk, nboot, seed, nflip=1000):
    """Dual-coordinate excess R^2 and shadow decay for one fixed bin set `sel`.

    real = median_b R2; null = mean_p median_b R2perm; diff = real - null (and mean-based).
    Bootstrap (1 Mb blocks, `nboot`, seed): real medians re-weighted; the null is re-centred with
    the re-weighted median of the per-bin permutation means (null_mc + wmed(nb) - med(nb)).
    P_boot: two-sided percentile P for dL - dO; P_flip: block sign-flip test of mean per-bin excess difference.
    """
    sel = np.asarray(sel, np.int64)
    n = len(sel)
    out = dict(n_bins=int(n))
    if n == 0:
        out.update(status="empty")
        return out
    rl, ro = R2L[sel], R2O[sel]
    out["real_L"] = float(np.median(rl))
    out["null_L"] = float(np.mean(np.median(PL[:, sel], axis=1)))
    out["real_own"] = float(np.median(ro))
    out["null_own"] = float(np.mean(np.median(PO[:, sel], axis=1)))
    out["dR2_L"] = out["real_L"] - out["null_L"]
    out["dR2_own"] = out["real_own"] - out["null_own"]
    out["dR2_L_mean"] = float(np.mean(rl) - np.mean(nbL[sel]))
    out["dR2_own_mean"] = float(np.mean(ro) - np.mean(nbO[sel]))
    sh, status = shadow_ratio(out["dR2_L"], out["dR2_own"], n)
    shm, _ = shadow_ratio(out["dR2_L_mean"], out["dR2_own_mean"], n)
    out.update(shadow=sh, shadow_mean=shm, status=status)
    rng = np.random.default_rng(seed)
    C, inv = block_counts(blk[sel], nboot, rng)
    W = C[:, inv]
    out["n_blocks"] = int(C.shape[1])
    mnl, mno = float(np.median(nbL[sel])), float(np.median(nbO[sel]))
    dl = wmedian(rl, W) - (out["null_L"] + wmedian(nbL[sel], W) - mnl)
    do = wmedian(ro, W) - (out["null_own"] + wmedian(nbO[sel], W) - mno)
    shb = np.where(dl > 0.005, 1 - do / np.where(dl > 0.005, dl, 1), np.nan) if n >= 10 else np.full(nboot, np.nan)
    D = dl - do
    out["dR2_L_ci"] = pct(dl)
    out["dR2_own_ci"] = pct(do)
    out["shadow_ci"] = pct(shb)
    out["shadow_boot_unestimable_frac"] = float(np.mean(~np.isfinite(shb)))
    out["diff_L_minus_own"] = out["dR2_L"] - out["dR2_own"]
    out["diff_ci"] = pct(D)
    out["p_boot_two_sided"] = float(min(1.0, 2 * (1 + min((D <= 0).sum(), (D >= 0).sum())) / (nboot + 1)))
    e = (rl - nbL[sel]) - (ro - nbO[sel])
    bs = np.bincount(inv, weights=e)
    rng2 = np.random.default_rng(seed + 7)
    F = rng2.choice([-1.0, 1.0], size=(nflip, len(bs)))
    st = np.abs(F @ bs)
    out["p_flip_two_sided"] = float((1 + (st >= abs(bs.sum()) - 1e-12).sum()) / (nflip + 1))
    return out


# ----------------------------------------------------------------------------- split-half CV
def stratified_splits(strata, n_splits, seed, n_a_per_stratum):
    """Half A takes n_a_per_stratum[g] of stratum g; half B the rest."""
    rng = np.random.default_rng(seed)
    strata = np.asarray(strata)
    out = []
    for _ in range(n_splits):
        A = []
        for g, na in n_a_per_stratum.items():
            pos = np.nonzero(strata == g)[0]
            A.extend(rng.choice(pos, size=na, replace=False).tolist())
        A = np.sort(np.array(A))
        Bh = np.setdiff1d(np.arange(len(strata)), A)
        out.append((A, Bh))
    return out


def half_stats(G, YL, YO, strata, S, k, fallback=None):
    """Per-bin L/H-adjusted R^2 and exact permutation expectation on sample subset S."""
    S = np.asarray(S)
    st = np.asarray(strata)[S]
    Qe = design_basis(len(S), st if len(np.unique(st)) > 1 else None)
    Gs = G[:, S][:, :, S]
    Gp = project_gram(Gs, Qe)
    fb = None if fallback is None else (lambda i: fallback(i, S, Qe))
    Q, ke, nfb = bases_gram(Gp, k, fb)
    yl = residualize(Qe, YL[S])
    yo = residualize(Qe, YO[S])
    rl, ro = r2_obs(Q, yl, ke), r2_obs(Q, yo, ke)
    nl, no = exact_perm_expect(Q, yl, st), exact_perm_expect(Q, yo, st)
    nl[ke == 0] = np.nan
    no[ke == 0] = np.nan
    return dict(rL=rl, rO=ro, nL=nl, nO=no, nfb=nfb)


def top_frac(x, q):
    fin = np.nonzero(np.isfinite(x))[0]
    if len(fin) == 0:
        return fin
    m = max(1, int(round(q * len(fin))))
    o = np.argsort(-x[fin], kind="stable")[:m]
    return fin[o]


def directional(disc, val, q, mode):
    """Forward (L128-selected) and reverse (own-selected) shadow for one discovery/validation pair."""
    exLd, exOd = disc["rL"] - disc["nL"], disc["rO"] - disc["nO"]
    exLv, exOv = val["rL"] - val["nL"], val["rO"] - val["nO"]
    keyL = exLd if mode == "excess" else disc["rL"]
    keyO = exOd if mode == "excess" else disc["rO"]
    sf, sr = top_frac(keyL, q), top_frac(keyO, q)
    r = {}
    dLf, dOf = float(np.nanmedian(exLv[sf])), float(np.nanmedian(exOv[sf]))
    dLr, dOr = float(np.nanmedian(exLv[sr])), float(np.nanmedian(exOv[sr]))
    r["fwd_dL"], r["fwd_dO"], r["rev_dL"], r["rev_dO"] = dLf, dOf, dLr, dOr
    r["delta_fwd"] = 1 - dOf / dLf if dLf > 0.005 else math.nan
    r["delta_rev"] = 1 - dLr / dOr if dOr > 0.005 else math.nan
    r["asym"] = r["delta_fwd"] - r["delta_rev"]
    r["n_sel"] = int(len(sf))
    return r, sf, sr
