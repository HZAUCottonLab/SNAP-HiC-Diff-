"""Compute-node v3 window screen. Use frozen visibility on the contact band."""
import sys
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from p1_common import CFG, V3, require

sys.path.insert(0,str(V3))
import compute_window_pair_covariates as cov
import knn_background as background
import compute_knn_empirical_pvalue as kn
from compare_gaussian_smoothed_windows import compute_window_metrics
from compare_iced_windows_tw import log_difference
from functools import lru_cache


@lru_cache(maxsize=128)
def upper_indices(n):
    return np.triu_indices(n,1)


def tw_statistic(a,b):
    """Vendor T only. Group the finite upper triangle by diagonal in two passes."""
    diff = log_difference(a,b)
    keep = np.mean(np.isnan(diff),axis=1)<=.5
    n = int(keep.sum())
    if n<10:
        return np.nan
    i,j = upper_indices(n)
    values = diff[np.ix_(keep,keep)][i,j]
    good = np.isfinite(values)
    i,j,x = i[good],j[good],values[good]
    k = j-i
    count = np.bincount(k,minlength=n)
    mean = np.bincount(k,weights=x,minlength=n)/count.clip(1)
    residual = x-mean[k]
    sd = np.sqrt(np.bincount(k,weights=residual**2,minlength=n)/(count-1).clip(1))
    use = (count>=2)&(sd>1e-12*np.maximum(1.,abs(mean)))
    z = np.zeros((n,n))
    z[j,i] = np.divide(residual,sd[k],out=np.zeros_like(x),where=use[k])
    try:
        # eigvalsh uses only the lower triangle.
        return n**(2./3.)*(np.abs(np.linalg.eigvalsh(z/np.sqrt(n))).max()-2.)
    except np.linalg.LinAlgError:
        return np.nan


WIDTHS = (25,50,75,100,125)


def square(source,start,width):
    band,w,index = source
    z = index[start:start+width]
    i,j = np.minimum(z[:,None],z),np.maximum(z[:,None],z)
    d = j-i
    valid = (z>=0)&(z<min(len(w),len(band)))
    good = valid[:,None]&valid[None,:]&(d>0)&(d<=band.shape[1])
    raw = np.full(d.shape,np.nan)
    raw[good] = band[i[good],d[good]-1]
    visibility = np.ones(len(z),dtype=float)
    visibility[valid] = w[z[valid]]
    balanced = raw/(visibility[:,None]*visibility)
    weights = gaussian_filter(good.astype(float),1.)
    smooth = gaussian_filter(np.nan_to_num(balanced),1.)/weights.clip(1e-10)
    smooth[~good] = np.nan
    return (np.nansum(raw)*.5e6/CFG["depth"],(raw>0).mean(),balanced,smooth)


def covariates(qc,width):
    # The pandas scalar implementation is the oracle for each vectorized batch.
    a,b,u,v = qc.T
    a,b = np.maximum(a,1e-10),np.maximum(b,1e-10)
    values = np.column_stack((2*a*b/(a+b),abs(np.log2(a/b)),(u+v)/2))
    def table(rep,cpm,nz):
        return pd.DataFrame([dict(sample="q_rep"+rep,chrom="ch",window_id=0,
                                  raw_sum_cpm=cpm[0],nz_frac=nz[0])])
    row = dict(sample="q_vs_q",chrom="ch",window_id=0,window_start=0,window_end=width*4000)
    ref = cov.compute_covariate(row,table("1",a,u),table("2",b,v),"raw_sum_cpm","nz_frac",.01)
    require(np.allclose(values[0],[ref[k] for k in ("EC","IB","SP")]),"v3 covariate drift")
    return values


def windows(left,right,ej,width):
    starts = np.arange(0,len(ej)-width+1,width//5)
    if not len(starts):
        return np.empty((0,10))
    qc = np.empty((len(starts),4))
    scores = np.full((len(starts),5),np.nan)
    for i,t in enumerate(starts):
        a,u,A,X = square(left,t,width)
        b,v,B,Y = square(right,t,width)
        qc[i] = a,b,u,v
        z = compute_window_metrics(X,Y)
        if np.isfinite(z["MSE"]):
            scores[i] = (z["MSE"],1-z["SSIM"],1-z["Spearman"],1-z["NCC"],
                         tw_statistic(A,B))
    valid = np.isfinite(ej)
    sums = np.r_[0,np.where(valid,ej,0.).cumsum(dtype=float)]
    counts = np.r_[0,valid.cumsum()]
    n = counts[starts+width]-counts[starts]
    mean = np.where(n>0,(sums[starts+width]-sums[starts])/n.clip(1),np.nan)
    return np.column_stack((starts,covariates(qc,width),mean,scores))


@lru_cache(maxsize=128)
def max_exceedances(k):
    # Frozen candidate_screen is STRICTLY below .05, including when 20 divides k+1.
    limit = k//20-1
    require(all(((1+c)/(k+1)<.05)==(c<=limit) for c in range(k+1)), "p-value boundary")
    return limit


@lru_cache(maxsize=1)
def legacy_ties(screen):
    # Bounded process-local fallback. Never mutate the shared KD index.
    from sklearn.neighbors import BallTree
    return BallTree(screen.tree.data)


class Screen:
    """One genome-wide same-scale exact Euclidean index per channel and tuning split."""
    def __init__(self,pool,pan):
        self.cols = slice(1,5 if pan else 4)
        pool = pool[np.isfinite(pool[:,self.cols]).all(1)&np.isfinite(pool[:,5:]).all(1)]
        self.k = background.dynamic_k(len(pool))
        require(len(pool)>=self.k, f"KNN support {len(pool)}")
        self.scaler = [kn.robust_scaler_fit(v) for v in pool[:,self.cols].T]
        self.tree = cKDTree(self.scale(pool),leafsize=40,compact_nodes=False,balanced_tree=False)
        self.limit = max_exceedances(self.k)
        self.scores = np.ascontiguousarray(pool[:,5:].T)

    def scale(self,rows):
        return np.column_stack([kn.robust_scaler_transform(v,*p)
                                for v,p in zip(rows[:,self.cols].T,self.scaler)])

    def select(self,rows):
        selected = np.zeros(len(rows),bool)
        ok = np.flatnonzero(np.isfinite(rows[:,self.cols]).all(1)&np.isfinite(rows[:,5:]).any(1))
        for start in range(0,len(ok),128):
            ix = ok[start:start+128]
            q = self.scale(rows[ix])
            k = self.k
            dist,idx = self.tree.query(q,k=min(k+1,self.tree.n),eps=0.,p=2,workers=1)
            if self.tree.n>k:
                # Preserve the original traversal order only for ties at the cutoff.
                tied = np.flatnonzero(dist[:,k-1]==dist[:,k])
                idx = idx[:,:k]
                if len(tied):
                    idx[tied] = legacy_ties(self).query(q[tied],k=k,return_distance=False,sort_results=False)
            for j,bg in enumerate(self.scores):
                value = rows[ix,5+j]
                rem = np.flatnonzero(~selected[ix]&np.isfinite(value))
                if len(rem):
                    neighbours = idx if len(rem)==len(ix) else idx[rem]
                    count = (bg[neighbours]>=value[rem,None]).sum(1)
                    selected[ix[rem]] = count<=self.limit
        return rows[selected,0].astype(int)


def meltron(a,b,regions,ntests):
    """Best of the two one-sided Meltron.R KS scores, tied observations grouped."""
    track = np.zeros(len(a))
    for w,starts in regions.items():
        for i in starts:
            x,y = (np.sort(v[i:i+w][np.isfinite(v[i:i+w])]) for v in (a,b))
            m,n = len(x),len(y)
            if min(m,n)<w*a.shape[1]/2:
                continue
            values = np.sort(np.r_[x,y])
            d = np.max(abs(x.searchsorted(values,"right")/m-y.searchsorted(values,"right")/n))
            score = round(max(0.,2*m*n/(m+n)*d*d/np.log(10)-np.log10(max(1,ntests[w]))),2)
            np.maximum(track[i:i+w],score,out=track[i:i+w])
    return track
