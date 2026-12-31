"""Sufficient statistics on the 13 held-out homoeolog pairs. No fitting on own1."""
from itertools import combinations
import numpy as np
from p1_common import CLEAN_TRAIN, CFG, require

PAIRS5 = list(combinations(CLEAN_TRAIN, 2))


def products(x, p, other=None):
    """Return n, sum(y), sum(p), sum(x*z), sum(p²), sum(y*p), y=(x+z)/2."""
    ok = np.isfinite(x) & np.isfinite(p)
    if other is not None:
        ok &= np.isfinite(other)
    x, p = x[ok].astype(float), p[ok].astype(float)
    z = x if other is None else other[ok].astype(float)
    y = (x+z)*.5
    return np.array([len(x), y.sum(), p.sum(), x@z, p@p, y@p])


def clean_products(first, second, pred):
    # Separate finite masks: even missing own1 points cannot influence the fit.
    fit, cross = [], []
    for a,b in PAIRS5:
        x, p = first[a]-first[b], pred[a]-pred[b]
        fit.append(products(x,p))
        cross.append(products(x,p,second[a]-second[b]))
    return np.sum(fit,axis=0), np.array(cross)


def noise(first, second, masks):
    rows = []
    for s in CLEAN_TRAIN:
        delta = first[s].astype(float)-second[s]
        rows.append([(np.isfinite(delta[m]).sum(), np.nansum(delta[m]**2)) for m in masks[s]])
    return np.sum(rows,axis=0)


def lofo(fit):
    require(len(fit)==13, "expected 13 homoeolog pairs")
    out = []
    for f in range(13):
        n,x,p,_,pp,xp = np.moveaxis(fit[np.arange(13)!=f].sum(0),-1,0)
        require((n>0).all(), "empty LOFO training set")
        alpha = (xp/n-x/n*(p/n))/np.maximum(pp/n-(p/n)**2,1e-12)
        out.append(np.stack([alpha, x/n-alpha*(p/n)],axis=-1))
    return np.array(out)


def residual(rows, coeff):
    n,y,p,xz,pp,yp = np.moveaxis(rows[...,:6],-1,0)
    a,b = np.moveaxis(coeff[:,None],-1,0)
    return np.stack([n, xz-2*a*yp-2*b*y+a*a*pp+2*a*b*p+n*b*b],axis=-1)


def means(blocks, weights):
    totals = np.einsum("bf,f...->b...",weights,blocks)
    with np.errstate(divide="ignore",invalid="ignore"):
        return totals[...,1]/totals[...,0]


def serial(a):
    return np.where(np.isfinite(a),a,None).tolist()


def ratios(errors, modes, valid):
    # Row zero is the point estimate. A single invalid bootstrap invalidates the gate.
    valid = valid & (errors[:,0]>0).all(axis=1) & np.isfinite(errors).all(axis=(1,2))
    if not valid.all():
        return dict.fromkeys(modes), dict.fromkeys(modes), int((~valid).sum())
    r = (errors[:,:,:2]/errors[:,0:1,:2]).mean(axis=2)
    return dict(zip(modes,r[0].tolist())), dict(zip(modes,np.quantile(
        r[1:],[.025,.975],axis=0).T.tolist())), 0


def calculate(main, floor, fit, cross, modes):
    """Fold first, then model, stratum (or clean pair), target, statistic."""
    draws = np.random.default_rng(CFG["seed"]).integers(13,size=(1000,13))
    weights = np.vstack([np.ones(13),*[np.bincount(d,minlength=13) for d in draws]])
    twice = means(floor,weights)
    coef = lofo(main[:,:,0,:,:6])
    clean = lofo(fit)
    adjusted = np.stack([means(residual(main[:,i],coef[:,i]),weights)
                         for i in range(len(modes))],axis=1)
    den = adjusted-twice[:,None]
    xrep = np.stack([means(residual(cross[:,i],clean[:,i]),weights).mean(axis=1)
                     for i in range(len(modes))],axis=1)
    good = (twice[:,0]>0).all(axis=1) & np.isfinite(twice[:,0]).all(axis=1)
    d,dc,di = ratios(den[:,:,0],modes,good)
    x,xc,xi = ratios(xrep,modes,np.ones(len(weights),bool))
    return dict(normalized_error=d, normalized_error_denoised=d, normalized_error_xrep_clean5=x,
                CI95_denoised=dc, CI95_xrep_clean5=xc, invalid_draws_including_point=[di,xi],
                sigma2_rep=serial(.5*twice[0]), mse_denoised=serial(den[0]),
                mse_calibrated=serial(adjusted[0]), mse_xrep=serial(xrep[0]),
                strata=["all","epiallele","TE","high"], targets=["IS","C","BS"],
                models=modes, clean_train=CLEAN_TRAIN, lofo_alpha_beta=serial(coef),
                clean_lofo_alpha_beta=serial(clean))


def gate(raw, report):
    gain = np.array(raw["gain"])
    scores = raw["scores"]
    ko = raw["KO"]["M2_dap"]
    criteria = [
        (np.array(raw["CI_M2_M0"])[0,:2,:2]>0).all(),
        all(v["M2"] is not None and v["M2"]<=.90 and v["M2"]<v["M1"]
            for v in (report["normalized_error_denoised"],report["normalized_error_xrep_clean5"])),
        (gain>0).all() and (np.array(scores["M2"][1])<np.array(scores["M1"][1])).all(),
        gain[0,0]>=.02 or raw["physics"][0][0]>=.75,
        ko["direction"]>.5 and ko["p"]<.01]
    report.update(raw_uncalibrated=raw, normalized_error_raw=raw["normalized_error"],
                  indirect_warning=ko["direction"]<.60, criteria=list(map(bool,criteria)))
    report["pass"] = all(criteria)
    return report
