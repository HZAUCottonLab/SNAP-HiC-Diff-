"""Integer half-open projections and frozen, non-crossing Poisson offsets."""
import re
import numpy as np
from p1_common import require, SCALES

B = 4000
BAND = 150


def parts(a, b, limit):
    """Split [a,b) at grid boundaries."""
    require(0 <= a < b <= limit, (a,b,limit))
    start = np.r_[a, np.arange((a//B+1)*B, b, B)]
    return start//B, np.diff(np.r_[start,b])


def lift(rows, qlen, tlen, values):
    """Reject inversions and multi-copy alignments on either axis. Never fill gaps."""
    nq, nt = (qlen+B-1)//B, (tlen+B-1)//B
    size = np.minimum(B, qlen-np.arange(nq)*B)
    spans = [[], []]
    sv = np.zeros(nq,bool)
    aligned = np.zeros(nq)
    identity = np.zeros(nq)
    ratio = np.zeros(nq)
    weights = []
    for row in rows:
        a,b,c,d = map(int, (row[2],row[3],row[7],row[8]))
        spans[0].append((a,b))
        if row[0] != row[5]:
            continue
        spans[1].append((c,d))
        if row[4] != "+" or int(row[11]) < 20 or any(
                tag.startswith("tp:A:") and tag!="tp:A:P" for tag in row[12:]):
            continue
        require(int(row[1]) == qlen and int(row[6]) == tlen, "PAF lengths")
        ix, width = parts(a,b,qlen)
        aligned[ix] += width
        identity[ix] += width*int(row[9])/int(row[10])
        ratio[ix] += width*(b-a)/(d-c)
        cigar = next(x[5:] for x in row[12:] if x.startswith("cg:Z:"))
        q,t = a,c
        segments = []
        for m in re.finditer(r"(\d+)([M=XID])", cigar):
            length,op = int(m[1]),m[2]
            if op in "M=X":
                segments.append((q,t,length))
            elif length >= 80:
                sv[q//B:(q+(length if op == "I" else 1)-1)//B+1] = True
            if op != "D":
                q += length
            if op != "I":
                t += length
        require((q,t) == (b,d), "CIGAR conservation")
        if segments:
            q,t,w = np.asarray(segments).T
            for axis in (0,1):
                z = (q,t)[axis]
                repeats = (z+w-1)//B-z//B+1
                off = np.arange(repeats.sum())-np.repeat(repeats.cumsum()-repeats,repeats)
                q,t,w = (np.repeat(v,repeats) for v in (q,t,w))
                z = (q,t)[axis]
                shift = np.maximum(0,off*B-z%B)
                w = np.minimum(w-shift,B-(z+shift)%B)
                q,t = q+shift,t+shift
            require(w.sum() == sum(v[2] for v in segments), "area conservation")
            weights.append((q//B,t//B,w))
    require(weights, "no high confidence PAF matches")

    def multi(extents,n):
        hits = np.zeros(n)
        end = -1
        for a,b in sorted(extents):
            if a < end:
                ix,width = parts(a,min(end,b),n*B)
                hits[ix] += width
            end = max(end,b)
        return hits

    i,j,w = (np.concatenate(v) for v in zip(*weights))
    from scipy.sparse import coo_matrix
    matrix = coo_matrix((w,(i,j)),shape=(nq,nt)).tocsr()
    total = np.asarray(matrix.sum(axis=1)).ravel()
    tsize = np.minimum(B,tlen-np.arange(nt)*B)
    ambiguous = (matrix @ (multi(spans[1],nt)/tsize > .01).astype(float)) > 0
    cov = total/size
    ok = (cov >= .98) & (multi(spans[0],nq)/size <= .01) & ~ambiguous & ~sv
    val = (matrix @ values)/np.maximum(total,1)[:,None]
    val[~ok] = 0
    idx = np.rint(matrix@np.arange(nt)/np.maximum(total,1)).astype(int)
    idx[~ok] = -1
    denom = np.maximum(aligned,1)
    return dict(epi=val, ref=idx, mask=ok, sv=sv, cov=cov, identity=identity/denom,
                ratio=ratio/denom, collinear=(aligned/size >= .98) & ~sv)


def _anderson(history, u):
    """Type II on centered half steps. Return None for an unsafe proposal."""
    try:
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            g, r = history[-1]
            dg = np.column_stack([b[0]-a[0] for a,b in zip(history, history[1:])])
            dr = np.column_stack([b[1]-a[1] for a,b in zip(history, history[1:])])
            gram = dr.T @ dr
            rhs = dr.T @ r
            scale = np.max(np.abs(r))
            if scale == 0 or not np.isfinite(gram).all() or not np.isfinite(rhs).all():
                return None
            # For nearly flat modes, ||theta|| <= ||rhs|| / ridge. Bound the
            # correction before solving so useful slow steps survive the hard cap.
            row_max = np.max(np.linalg.norm(dg, axis=1))
            ridge = max(1e-10*np.trace(gram), row_max*np.linalg.norm(rhs)/(18*scale))
            if not np.isfinite(ridge) or ridge <= 0:
                return None
            theta = np.linalg.solve(gram + ridge*np.eye(len(rhs)), rhs)
            candidate = g - dg @ theta
            candidate -= candidate.mean()
            if np.isfinite(candidate).all() and np.max(np.abs(candidate-u)) <= 20*scale:
                return candidate
    except (FloatingPointError, np.linalg.LinAlgError):
        pass
    return None


def frozen(counts, event, tolerance=1e-4, max_iter=5000, *, anderson=True, diagnostics=None):
    """Fit P(d) and log visibility on non-crossing edges. Test the undamped residual."""
    require(max_iter >= 1 and 0 < tolerance <= 1e-4, "invalid frozen fit limits")
    n,k = counts.shape
    i = np.arange(n)[:,None]
    j = i+np.arange(1,k+1)
    prefix = np.r_[0,event.astype(int).cumsum()]
    allowed = (j < n) & (prefix[np.minimum(j+1,n)] == prefix[i])
    from scipy.ndimage import maximum_filter1d
    far = ~maximum_filter1d(event.astype("u1"),51).astype(bool)
    x,h = np.nonzero(allowed)
    y = x+h+1

    def marg(a):
        return np.bincount(x,a,n)+np.bincount(y,a,n)

    mass = marg(counts[x,h])
    require(np.any(mass > 0), "empty non-crossing background")
    valid = (mass > 0) & (mass >= .05*np.median(mass[mass>0]))
    use = valid[x] & valid[y]
    x,y,h = x[use],y[use],h[use]
    require(len(x), "empty non-crossing background")
    # Thresholding can orphan bins. Drop their zero-count edges from both
    # denominators too, so their neutral weights cannot influence the fit.
    mass = marg(counts[x,h])
    valid &= mass > 0
    use = valid[x] & valid[y]
    x,y,h = x[use],y[use],h[use]
    require(len(x) and valid.any(), "empty visible background")
    z = counts[x,h].astype(float)
    clean = far[x] & far[y]
    num = np.bincount(h,z*clean,k)
    keep = num > 0
    require(keep.any() and keep.sum() >= k//2, "insufficient clean distances")
    log_mass = np.log(mass[valid])
    log_w = np.zeros(n)

    @np.errstate(over="raise", divide="raise", invalid="raise")
    def evaluate():
        w = np.exp(log_w)
        require(np.all(np.isfinite(w) & (w>0)), "invalid visibility")
        den = np.bincount(h,clean*w[x]*w[y],k)
        require(np.all(np.isfinite(den[keep]) & (den[keep]>0)), "invalid distance exposure")
        p = np.exp(np.interp(np.arange(k),np.flatnonzero(keep),np.log(num[keep])-np.log(den[keep])))
        require(np.all(np.isfinite(p) & (p>0)), "invalid distance fit")
        target = np.bincount(x,p[h]*w[y],n)+np.bincount(y,p[h]*w[x],n)
        exposure = target[valid]
        require(np.all(np.isfinite(exposure) & (exposure>0)), "invalid bin exposure")
        update = log_mass - np.log(exposure)
        update -= update.mean()
        delta = update - log_w[valid]
        residual = float(np.max(np.abs(delta)))
        require(np.isfinite(residual), "invalid frozen residual")
        return w,p,delta,residual

    history = []
    fallback = None
    accepted = rejected = 0
    for iteration in range(1, max_iter+1):
        if fallback is None:
            state = evaluate()
        else:
            # A trial is provisional until its *undamped* residual decreases.
            # A rejected trial never enters history or consumes a safe iteration.
            base, prior = fallback
            fallback = None
            try:
                state = evaluate()
            except (FloatingPointError, ValueError):
                state = None
            if state is None or state[-1] >= prior:
                rejected += 1
                history.clear()
                log_w[valid] = base
                state = evaluate()
            else:
                accepted += 1
        w,p,delta,residual = state
        if diagnostics is not None:
            diagnostics.update(iterations=iteration, residual=residual,
                               accepted=accepted, rejected=rejected)
        if residual < tolerance:
            return w,p,valid,residual
        u = log_w[valid]
        g = u + .5*delta
        g -= g.mean()
        log_w[valid] = g
        if not anderson or iteration == max_iter:
            continue
        history.append((g, g-u))
        if len(history) > 7:  # Six differences.
            history.pop(0)
        if len(history) > 1:
            candidate = _anderson(history, u)
            if candidate is None:
                rejected += 1
                history.clear()
            else:
                fallback = g, residual
                log_w[valid] = candidate
    raise ValueError(f"frozen offsets failed {residual} after {max_iter} iterations "
                     f"(Anderson accepted={accepted}, rejected={rejected})")


def expected(w,p):
    n = len(w)
    return w[:,None]*w[np.minimum(n-1,np.arange(n)[:,None]+np.arange(1,len(p)+1))]*p


def tracks(band, valid=None):
    """Average O/E across each insulation diamond using diagonal prefix sums."""
    n,k = band.shape
    b = np.arange(n)[:,None]
    scales = np.asarray(SCALES)
    result = np.zeros((n,len(SCALES)),float)
    norm = np.zeros_like(result)
    for d in range(1,k+1):
        v = np.isfinite(band[:-d,d-1])
        if valid is not None:
            v &= valid[:-d] & valid[d:]
        sums = np.r_[0,np.cumsum(np.where(v,band[:-d,d-1],0.), dtype=float)]
        count = np.r_[0,v.cumsum()]
        j = np.searchsorted(2*scales,d,side="right")
        shift = np.minimum(scales[j:],d)
        lo = np.clip(b-shift,0,n-d)
        hi = np.clip(b-(d-shift),0,n-d)
        result[:,j:] += sums[hi]-sums[lo]
        norm[:,j:] += count[hi]-count[lo]
    return np.log2(np.where(norm > 0,(result+.5)/(norm+.5),np.nan))


def shapley(ref_delta,own_delta,aa,ab,ba,bb):
    """A minus B, both orders with equal weights. No imputation outside common support."""
    return np.stack((ref_delta-own_delta, ((aa-ba)+(ab-bb))*.5,
                     ((aa-ab)+(ba-bb))*.5, own_delta-(aa-bb)))
