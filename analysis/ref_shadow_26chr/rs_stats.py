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


GAP_REL = 1e-7          # spectral gap at the truncation boundary, relative to max(lam_1, 1)
BAND_LO, BAND_HI = 0.1, 10.0   # cutoff-uncertainty band [0.1 thr, 10 thr] around thr = REL_DECISIVE * lam_1


def gram_tie(w, k):
    """Unified Gram-path veto (screen k = 3 and CV k = 2).  w: (B, m) eigenvalues of the projected Gram in
    DESCENDING order -- all m, or at least the top min(k + 1, n) (nothing below index k is used).
    lam_1 = max(w_0, 0), thr = REL_DECISIVE * lam_1, r = min(k, #{w > thr}).  True (-> thin SVD + QR fallback)
    where lam_1 > 0 and EITHER
      (a) truncation-boundary gap: 1 <= r < m and w_{r-1} - max(w_r, 0) <= 1e-7 * max(lam_1, 1); OR
      (b) cutoff straddling: any of the top min(k + 1, m) eigenvalues lies in [0.1 thr, 10 thr], where the
          squared singular values seen through M M^T and the svd(M) rank truncation can disagree.
    No gating on lam_{k+1} > thr: e.g. [1, 1.01e-8, 9.9e-9] is caught by both (a) and (b)."""
    w = np.atleast_2d(np.asarray(w, float))
    B, m = w.shape
    lam1 = np.maximum(w[:, 0], 0.0)
    thr = REL_DECISIVE * lam1
    r = np.minimum(k, (w > thr[:, None]).sum(1))
    gap = np.zeros(B, bool)
    has = (r >= 1) & (r < m)
    if has.any():
        rows, rr = np.nonzero(has)[0], r[has]
        gap[has] = (w[rows, rr - 1] - np.maximum(w[rows, rr], 0.0)) <= GAP_REL * np.maximum(lam1[has], 1.0)
    top = w[:, :min(k + 1, m)]
    band = ((top >= BAND_LO * thr[:, None]) & (top <= BAND_HI * thr[:, None])).any(1)
    return (lam1 > 0) & (gap | band)


def bases_gram(G, k, fallback=None, chunk=4096, Qe=None, S=None):
    """Per-bin top-k local-genotype bases from Gram matrices.  Returns Q (B, n, k) zero-padded, k_eff (B,),
    n_fallback (exact-SVD windows: rank-ambiguous or tied at the cut).

    G: (B, m, m) Grams.  If Qe is given, G holds RAW Grams and each 4096-bin chunk is sliced to the sample
    subset S (default all) and projected P G[S, S] P inside the chunk loop (peak buffer per chunk
    ~ chunk * n^2 * 8 B * a few, < 15 MB at n = 15); otherwise G already holds projected Grams.
    fallback(i) -> (q or None, rank) exact thin SVD of the residualised dosage window i.

    Rank cut-off consistency with the SVD path: lam_i = s_i^2 (negative round-off clipped to 0).
    The SVD keeps s_i > max(n, m) eps s_1; that threshold on lam is (max(n,m) eps)^2 lam_1 ~ 1e-26 lam_1,
    far below the absolute eigh error ~eps lam_1, so it cannot be evaluated on the Gram.  A window is
    therefore accepted on the Gram path only when lam_k >= REL_DECISIVE lam_1 (s_k/s_1 >= 1e-4, where the
    two rules provably agree: rank >= k); every other window goes to the exact thin SVD fallback.
    Spectral-gap ties and cutoff straddling (gram_tie: gap at the truncation boundary <= 1e-7 max(lam_1, 1), or
    any of the top k + 1 eigenvalues within [0.1, 10] x thr): the top-k subspace / rank is not determined by
    M M^T, so such windows also go to the SVD fallback and the Gram path and the exact path run the SAME
    computation there (the 1e-12 agreement tests include s_k = s_{k+1} ties and [1, 1.01e-8, 9.9e-9] spectra)."""
    B = G.shape[0]
    n = G.shape[1] if S is None else len(S)
    Qo = np.zeros((B, n, k))
    ke = np.zeros(B, np.int64)
    nfb = 0
    kk = min(k, n)
    for c0 in range(0, B, chunk):
        sl = slice(c0, min(B, c0 + chunk))
        Gc = G[sl]
        if S is not None:
            Gc = Gc[:, S][:, :, S]
        if Qe is not None:
            Gc = project_gram(np.asarray(Gc, np.float64), Qe)
        Gc = 0.5 * (Gc + np.transpose(Gc, (0, 2, 1)))
        w, v = np.linalg.eigh(Gc)
        del Gc
        w = np.maximum(w[:, ::-1], 0.0)          # lam = s^2 >= 0
        v = v[:, :, ::-1]
        lam1 = w[:, 0]
        rank_dec = np.zeros(w.shape[0], np.int64)
        for i in range(kk):
            ok = w[:, i] >= REL_DECISIVE * np.maximum(lam1, 0)
            rank_dec += ok & (lam1 > 0)
        # decisive iff the top-k eigenvalues all pass, lam1 is clearly non-zero, and no tie at the cut
        dec = (rank_dec == kk) & (lam1 > 1e-9) & ~gram_tie(w, kk)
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
    ub, inv = np.unique(np.asarray(blk), return_inverse=True)
    nb = len(ub)
    if nb == 0:
        return np.zeros((nboot, 0), np.int32), np.zeros(0, np.int64)
    C = rng.multinomial(nb, np.full(nb, 1.0 / nb), size=nboot).astype(np.int32)
    return C, inv


def wmedian(vals, W, chunk=100):
    """Median of each weighted resample: row r of W gives integer multiplicities of vals."""
    vals = np.asarray(vals, float)
    W = np.asarray(W)
    if vals.size == 0 or W.ndim != 2 or W.shape[1] == 0:
        return np.full(W.shape[0] if W.ndim == 2 else 0, np.nan)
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
    W = np.asarray(W)
    if W.ndim != 2 or W.shape[1] == 0:
        return np.full(W.shape[0] if W.ndim == 2 else 0, np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (W @ np.asarray(vals, float)) / W.sum(1)


def pct(x, lo=2.5, hi=97.5):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return (math.nan, math.nan)
    return (float(np.percentile(x, lo)), float(np.percentile(x, hi)))


UNEST = "unestimable_low_signal"
SHADOW_MIN_N, SHADOW_MIN_DR2 = 10, 0.005
SHADOW_KEYS = ["n_bins", "n_blocks", "status", "real_L", "null_L", "real_own", "null_own", "dR2_L", "dR2_own",
               "dR2_L_mean", "dR2_own_mean", "shadow", "shadow_mean", "dR2_L_ci", "dR2_own_ci", "shadow_ci",
               "shadow_boot_unestimable_frac", "shadow_boot_n_finite", "ci_status", "diff_L_minus_own",
               "diff_ci", "p_boot_two_sided", "p_flip_two_sided"]
BOOT_MIN_FINITE_FRAC = 0.20       # >= 20 % finite replicates (200 of B = 1000) are required to emit a CI


def boot_min_finite(nboot):
    return int(math.ceil(BOOT_MIN_FINITE_FRAC * int(nboot)))


def boot_ratio(dsel, dother, nres, min_n=10, min_dr2=0.005):
    """Per-replicate shadow 1 - dother/dsel; NaN where the replicate holds < min_n resampled selected bins
    (sum of block multiplicities) or its resampled selected-coordinate excess is <= min_dr2."""
    dsel, dother, nres = (np.asarray(v, float) for v in (dsel, dother, nres))
    ok = (nres >= min_n) & np.isfinite(dsel) & (dsel > min_dr2) & np.isfinite(dother)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(ok, 1 - dother / np.where(ok, dsel, 1), np.nan)


def boot_ci(x, nboot):
    """(percentile CI, status, n_finite): NaN CI + unestimable when fewer than 20 % replicates are finite."""
    x = np.asarray(x, float)
    nf = int(np.isfinite(x).sum())
    if nf < max(1, boot_min_finite(nboot)):
        return (math.nan, math.nan), "unestimable_low_signal", nf
    return pct(x), "ok", nf


UNEST_CI = "unestimable_ci_low_signal"


def ci_status_of(point_status, boot_status):
    """Bootstrap-CI status, separate from the point-estimate status:
    'ok' = valid point estimate and >= 20 % finite replicates; 'unestimable_ci_low_signal' = valid point
    estimate (kept, finite) but too few finite replicates (CI NaN); 'unestimable_low_signal' = no point estimate."""
    if point_status != "ok":
        return UNEST
    return "ok" if boot_status == "ok" else UNEST_CI


def _empty_shadow(n):
    out = {k: math.nan for k in SHADOW_KEYS}
    for k in ("dR2_L_ci", "dR2_own_ci", "shadow_ci", "diff_ci"):
        out[k] = (math.nan, math.nan)
    out.update(n_bins=int(n), n_blocks=0, status=UNEST, ci_status=UNEST, shadow_boot_n_finite=0)
    return out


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
    out = _empty_shadow(n)
    if n == 0:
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
    out["diff_L_minus_own"] = out["dR2_L"] - out["dR2_own"]
    if n < 10:                                   # point estimates only; resampling unestimable
        return out
    rng = np.random.default_rng(seed)
    C, inv = block_counts(blk[sel], nboot, rng)
    W = C[:, inv]
    out["n_blocks"] = int(C.shape[1])
    mnl, mno = float(np.median(nbL[sel])), float(np.median(nbO[sel]))
    dl = wmedian(rl, W) - (out["null_L"] + wmedian(nbL[sel], W) - mnl)
    do = wmedian(ro, W) - (out["null_own"] + wmedian(nbO[sel], W) - mno)
    nres = W.sum(1)                                  # resampled selected bins per replicate
    shb = boot_ratio(dl, do, nres, SHADOW_MIN_N, SHADOW_MIN_DR2)
    D = dl - do
    out["dR2_L_ci"] = pct(dl)
    out["dR2_own_ci"] = pct(do)
    ci, bst, out["shadow_boot_n_finite"] = boot_ci(shb, nboot)
    out["shadow_boot_unestimable_frac"] = float(np.mean(~np.isfinite(shb)))
    # `status` stays the full-sample point-estimate status (n >= 10, dR2_L > 0.005); the CI has its own status
    out["ci_status"] = ci_status_of(out["status"], bst)
    out["shadow_ci"] = ci if out["ci_status"] == "ok" else (math.nan, math.nan)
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
    fb = None if fallback is None else (lambda i: fallback(i, S, Qe))
    Q, ke, nfb = bases_gram(G, k, fb, Qe=Qe, S=S)    # slice + project per 4096-bin chunk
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


def cv_valid_mask(disc, val):
    """Bins usable in one split-evaluation: finite observed R^2 and exact null in BOTH halves and BOTH
    coordinates (NaN encodes ke == 0, zero variance, or an invalid bin)."""
    m = np.ones(len(disc["rL"]), bool)
    for h in (disc, val):
        for k in ("rL", "rO", "nL", "nO"):
            m &= np.isfinite(h[k])
    return m


def _delta(d_sel, d_other, n_sel):
    if n_sel < SHADOW_MIN_N or not np.isfinite(d_sel) or d_sel <= SHADOW_MIN_DR2:
        return math.nan, UNEST
    return 1 - d_other / d_sel, "ok"



def directional(disc, val, q, mode, valid=None):
    """Forward (L128-selected) and reverse (own-selected) shadow for one discovery/validation pair.
    Selection AND validation are restricted to the shared valid mask; fewer than 10 selected bins or a
    validated selected-coordinate excess <= 0.005 makes that direction unestimable (NaN, status)."""
    if valid is None:
        valid = cv_valid_mask(disc, val)
    vi = np.nonzero(valid)[0]
    exLd, exOd = disc["rL"][vi] - disc["nL"][vi], disc["rO"][vi] - disc["nO"][vi]
    exLv, exOv = val["rL"][vi] - val["nL"][vi], val["rO"][vi] - val["nO"][vi]
    keyL = exLd if mode == "excess" else disc["rL"][vi]
    keyO = exOd if mode == "excess" else disc["rO"][vi]
    lf, lr = top_frac(keyL, q), top_frac(keyO, q)
    r = dict(n_valid=int(len(vi)), n_sel=int(len(lf)), n_sel_rev=int(len(lr)))
    med = lambda x: float(np.median(x)) if len(x) else math.nan
    dLf, dOf, dLr, dOr = med(exLv[lf]), med(exOv[lf]), med(exLv[lr]), med(exOv[lr])
    r["fwd_dL"], r["fwd_dO"], r["rev_dL"], r["rev_dO"] = dLf, dOf, dLr, dOr
    r["delta_fwd"], r["status_fwd"] = _delta(dLf, dOf, len(lf))
    r["delta_rev"], r["status_rev"] = _delta(dOr, dLr, len(lr))
    r["asym"] = r["delta_fwd"] - r["delta_rev"]
    r["status"] = "ok" if (r["status_fwd"] == "ok" and r["status_rev"] == "ok") else UNEST
    return r, vi[lf], vi[lr]
