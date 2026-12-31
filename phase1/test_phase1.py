"""Full tests require Donau. Login preflight is synthetic and write-free. Neither unittest discovery nor an import starts a simulation."""
import sys
from pathlib import Path
from p1_common import node, CFG, OUT, G, K, require, save, pt_cli, stamp


def t1():
    import torch
    from p1_operator import Operator, nb, distance, pchip
    n = 64
    net = Operator().double().eval()
    x = torch.rand((2,n,G+2*K),dtype=torch.double)
    lp = -1.2*torch.arange(1,151,dtype=torch.double).log().repeat(2,1)
    for width in (3,K):
        z = x.clone()
        z[:,:,G+K:] = 1.
        z[:,:,G+K+width:] = 0.
        z[:,:,G+width:G+K] = torch.nan
        out = net(z,lp,margin=0)
        require(out.shape==(2,n,n) and torch.isfinite(out).all(),"channel contract")
        require(torch.equal(out,net(z.nan_to_num(),lp,margin=0)),"mask leak")
    eta = torch.rand(1,n,dtype=torch.double).mul(.35).add(.02).requires_grad_()
    obs = torch.randint(0,8,(1,n,n)).double()
    def loss(q):
        d = distance(1-q)+torch.eye(n,dtype=q.dtype)
        return nb(obs,pchip(lp[:1],d)).triu(1).sum()/n
    require(torch.autograd.gradcheck(loss,(eta,),eps=1e-6,atol=1e-7,rtol=1e-5),"NB gradient")
    return dict(widths=[3,K],gradient=True)


def t2():
    import torch
    from p1_operator import Operator, stopping
    net = Operator().double().eval()
    x = torch.rand(3,64,G+2*K,dtype=torch.double)
    x[:,:,G+K:] = 1.
    lp = -torch.arange(1,151,dtype=torch.double).log().repeat(3,1)
    details = net(x,lp,margin=0,details=True)
    phi = details["phi"]
    eig = float(torch.linalg.eigvalsh(-phi.detach()).min())
    require((phi<=0).all() and eig>=-1e-7,"PcG")
    features = torch.rand(64,6,dtype=torch.double,requires_grad=True)
    grad, = torch.autograd.grad(net.compact(features).sum(),features)
    require((grad>=0).all() and (details["ell"]>0).all() and
            (details["eta"]<.95).all() and details["residual"].abs().max()<=.5,"metric")
    load = torch.zeros(1,9,dtype=torch.double)
    load[:,4] = 1.
    wall = torch.zeros_like(load)
    wall[:,5] = 4.
    u = stopping(load,torch.ones_like(load),wall)
    require(torch.equal(u,u.mT) and u[0,4,1]>u[0,4,7] and
            abs(u[0,4,7].item()-torch.exp(wall.new_tensor(-4.)).item())<1e-12,"barrier")
    return dict(min_eig=eig)


def t3():
    import numpy as np
    from p1_geometry import shapley
    rng = np.random.default_rng(CFG["seed"])
    g,h,e,f = rng.normal(size=(4,64,64))
    def model(x,y):
        return x**2+y**3+x*y
    ref,own = rng.normal(size=(2,64,64))
    aa,ab,ba,bb = model(g,e),model(g,f),model(h,e),model(h,f)
    terms = shapley(ref,own,aa,ab,ba,bb)
    err = float(abs(terms.sum(0)-ref).max())
    zero = np.zeros_like(aa)
    require(err<1e-10 and not shapley(zero,zero,aa,aa,aa,aa).any(),"Shapley")
    require(np.allclose(shapley(-ref,-own,bb,ba,ab,aa),-terms),"exchange")
    t,w = np.polynomial.legendre.leggauss(5)
    integral = sum(q*.5*(3*(f+(e-f)*(1+s)/2)**2+(g+h)/2)*(e-f) for s,q in zip(t,w))
    error = float(abs(terms[2]-integral).max())
    require(error<1e-5,"path integral")
    return dict(max_error=err,quadrature=error)


def fasta_regression():
    from io import BytesIO
    from p1_common import CHROMS
    from p1_tensor_pack import stream_fasta
    sizes = dict.fromkeys(CHROMS, 7)
    prior = b"".join(b">"+c.encode()+b" note\nAC\r\nGTN\nac\n" for c in CHROMS[:-1])
    data = prior + b">D13\nA\nCGTNa\nc"
    observed = dict(stream_fasta(BytesIO(data), sizes))
    require(set(observed) == set(CHROMS) and all(v == b"ACGTNac" for v in observed.values()),
            "variable FASTA wrapping or missing terminal newline")
    for malformed in (data[:-1], data+b"T", prior, prior+b">D13\n", data+b"\n>D13\nACGTNac"):
        try:
            list(stream_fasta(BytesIO(malformed), sizes))
        except ValueError:
            continue
        raise AssertionError("accepted invalid FASTA")
    return len(observed)


def test_sealed_g1():
    from tempfile import TemporaryDirectory
    from unittest import TestCase
    from unittest.mock import patch
    from pathlib import Path
    import p1_run as runner

    with TemporaryDirectory() as tmp, patch.object(runner, "OUT", Path(tmp)):
        d = Path(tmp)/"step1"
        d.mkdir()
        names = {"anchors.h5", "events.json", "sv_verified.json", "genes.json",
                 "counts.json", "kmer.npz", "tests_pt.json", "tests_sn.json", "metrics.json"}
        names.update(s+".json" for s in CFG["yy"])
        products = [s+".mcool" for s in CFG["yy"]] + [
            s+".h5" for s in runner.PACK_KEYS+["J668", "YY1"]]
        for name in names.union(products, (n+".receipt" for n in products)):
            (d/name).write_bytes(b"x")
        manifest = d/"manifest.json"
        gate = d/"G1.json"

        def seal(code, verdict="G1_PASS"):
            lineage = dict(step=1, code_id=code, parent=None)
            save(d/"start.json", lineage)
            save(gate, dict(**lineage, verdict=verdict))
            save(manifest, dict(**lineage, artifacts=runner.inventory(d)))
            (d/".done").write_text(runner.digest(manifest))

        rejected = TestCase().assertRaises
        seal(runner.SEALED_G1_CODE)
        with patch.object(runner, "SEALED_G1_SHA", runner.digest(manifest)):
            runner.verify(1)
            gate.write_text("{}")
            rejected(ValueError, runner.verify, 1)
            seal(runner.SEALED_G1_CODE)
            manifest.write_text(manifest.read_text()+" ")
            rejected(ValueError, runner.verify, 1)
            (d/".done").write_text(runner.digest(manifest))
            rejected(ValueError, runner.verify, 1)
        seal("0"*64)
        rejected(ValueError, runner.verify, 1)
        seal(stamp(), "G1_FAIL")
        rejected(ValueError, runner.verify, 1)
        seal(stamp())
        runner.verify(1)


def t4():
    check_clean_pool()
    test_sealed_g1()
    import numpy as np
    from p1_geometry import lift
    row = "A01 20000 0 20000 + A01 16000 0 16000 16000 20000 60 cg:Z:8000M4000I8000M".split()
    a = np.arange(1.,13.).reshape(4,3)
    z = lift([row],20000,16000,a)
    require(z["ref"].tolist()==[0,1,-1,2,3] and not z["mask"][2] and
            not z["epi"][2].any() and np.array_equal(z["epi"][z["mask"]],a),"insertion")
    require(z["cov"].sum()*4000==16000,"conservation")
    second = "A01 20000 0 41 + A01 16000 0 41 41 41 60 cg:Z:41M".split()
    require(not lift([row,second],20000,16000,a)["mask"][0],"multi 1.025%")
    from io import StringIO
    import pandas as pd
    from p1_mcool_yy1 import filter_pairs
    text = "HC04_A01 Scaffold_001 20 20\nHC04_A01 HC04_D01 20 21\nHC04_A01 HC04_A01 9 20\n"
    rows = pd.read_csv(StringIO(text),sep=" ",names=[1,4,10,11])
    stats = dict(n_total=0,n_main_passed=0,n_unanchored=0,n_mapq_filtered=0)
    sizes = pd.Series([1,1],index=["HC04_A01","HC04_D01"])
    kept = filter_pairs(rows,sizes,stats)
    require(kept.index.tolist()==[1] and stats==dict(n_total=3,n_main_passed=1,
            n_unanchored=1,n_mapq_filtered=1),"scaffold accounting")
    return dict(conserved_bp=16000,fasta_chromosomes=fasta_regression(),**stats)


def sparse_offsets():
    """Exact integer means isolate fitting error from sampling noise."""
    import numpy as np
    from p1_geometry import frozen
    n, k = 2048, 96
    i = np.arange(n)
    gap = (i >= 480) & (i < 1568)
    event = (i >= 900) & (i < 1100)
    active = ~gap & (i % 3 != 0)
    truth = 1 + (i*17 % 5)
    a, h = np.indices((n,k))
    b = a+h+1
    mask = (b<n) & active[a] & active[b.clip(max=n-1)]
    y = np.zeros((n,k),dtype="i4")
    y[mask] = truth[a[mask]]*truth[b[mask]]*(1024//(h[mask]+1))
    w,p,valid,error = frozen(y,event)
    require(np.array_equal(valid,active) and np.all(w[~valid]==1) and
            np.isfinite(p).all() and np.all(p>0), "sparse visibility mask")
    log_w = np.log(w[valid])
    target = np.log(truth[valid])
    bias_error = float(np.max(np.abs(log_w-(target-target.mean()))))
    require(error < 1e-4 and abs(log_w.mean()) < 1e-12 and bias_error < .002,
            f"sparse offset recovery {error} {bias_error}")
    return dict(residual=error,max_log_bias_error=bias_error)


def slow_offsets():
    """Event-isolated components; the dense background fixes every clean P(d)."""
    import numpy as np
    from p1_geometry import expected, frozen
    bg, k = 220, 150
    report = {}
    for name, first, second in (("bridge", 24, 121), ("bipartite", 100, 100)):
        left = bg+1
        mid, right = left+first, left+first+second
        y = np.zeros((right+2,k), dtype="i4")
        event = np.zeros(len(y), dtype=bool)
        event[[bg,right+1]] = True
        for d in range(1,k+1):
            y[:bg-d,d-1] = 100000 if d in (first,second) else 1
        if name == "bridge":
            # 120 empty bins between mid and right. Only d=145 breaks parity.
            # Its initial expected/strong ratio is 1e-5, versus 2e-3 observed.
            y[left,first-1] = y[mid,second-1] = 100000
            y[left,right-left-1] = 200
            baseline = {}
            try:
                frozen(y,event,max_iter=2000,anderson=False,diagnostics=baseline)
            except ValueError as exc:
                require(str(exc).startswith("frozen offsets failed ") and
                        baseline.get("iterations") == 2000 and baseline["residual"] > 5e-4,
                        f"unexpected half-step result {exc} {baseline}")
            else:
                raise AssertionError("bridge did not reproduce slow half-step convergence")
            report["half_step"] = baseline
        else:
            # At d=200 the two leaves cannot interact, even through exposure.
            y[left,first-1], y[mid,second-1] = 125000, 75000
        stats = {}
        w,p,valid,error = frozen(y,event,diagnostics=stats)
        mu = expected(w,p)
        require(np.array_equal(np.flatnonzero(valid[left:])+left, [left,mid,right])
                and np.isfinite(mu).all() and (mu>0).all() and error < 1e-4
                and stats["iterations"] < 1500 and (name != "bridge" or stats["accepted"]>0),
                f"{name} offset fit {stats}")
        report[name] = stats
        if name == "bipartite":
            # Force provisional trials past the proposal filter. A tie and an
            # overflowing exposure must both reproduce the exact half-step path.
            from unittest.mock import patch
            safe = frozen(y,event,anderson=False)
            for trial in (lambda history,u: u, lambda history,u: np.full_like(u,1000.)):
                guard = {}
                with patch("p1_geometry._anderson", new=trial):
                    recovered = frozen(y,event,diagnostics=guard)
                require(guard["rejected"] > 0 and guard["accepted"] == 0 and
                        all(np.array_equal(a,b) for a,b in zip(safe,recovered)),
                        f"unsafe Anderson fallback {guard}")
    return report


def t5():
    import numpy as np
    import torch
    from p1_operator import Operator,objective
    from p1_geometry import expected,frozen
    rng = np.random.default_rng(CFG["seed"])
    n,k = 640,100
    w = np.exp(rng.normal(0,.18,n))
    p = 2500/np.arange(1,k+1)
    mu = expected(w,p)
    event = np.zeros(n,bool)
    event[320:326] = True
    y = rng.poisson(mu)
    x,z = np.indices(y.shape)
    switch = (x<320)&(x+z+1>=326)
    ref = frozen(y,event)
    y[switch] *= 3
    fitted,decay,valid,error = frozen(y,event)
    corr = float(np.corrcoef(w[valid],fitted[valid])[0,1])
    require(corr>.98 and np.corrcoef(decay,p)[0,1]>.99 and
            np.array_equal(ref[0],fitted) and np.array_equal(ref[1],decay),"offset rebound")
    require((y[switch]/expected(fitted,decay)[switch]).mean()>2.8,"lost epigenome switch")
    recovery = []
    # Independent synthetic log-fold response, observed through the fitted NB offset.
    i,j = np.triu_indices(64,1)
    off = np.ones((64,64))
    off[i,j] = expected(fitted,decay)[100+i,j-i-1]
    logoff = torch.tensor(np.log(off)[None],dtype=torch.float32)
    lp = torch.tensor(np.log(decay)[None],dtype=torch.float32)
    mask = torch.triu(torch.ones_like(logoff,dtype=torch.bool),1)
    for width in (3,K):
        features = np.zeros((64,G+2*K),np.float32)
        features[:,0] = 1
        features[:,G+K:G+K+width] = 1
        features[35:38,7] = 10
        features[16:28,1] = 1
        e = features[:,G:G+K]
        e[11:15,2] = e[43:47,2] = 1
        e[30:32,:2] = 1
        if width==K:
            e[16:28,3:7] = 1
            e[30:32,7] = 1
        bridge = e[i,2]*e[j,2]*np.exp(-(j-i)/48)
        stripe = (e[i,0]+e[j,0])*np.exp(-.025*(j-i)-1.2*((i<35)&(j>=35)))
        prefix = np.r_[0,features[:,1].cumsum()]
        target = .14+1.1*bridge+.85*stripe+.28*(prefix[j+1]-prefix[i])/(j+1-i)
        mu = off[i,j]*np.exp(target)
        counts = torch.zeros_like(logoff)
        counts[mask] = torch.tensor(rng.negative_binomial(8,8/(8+mu),(16,len(i))).mean(0),
                                    dtype=torch.float32)
        train = torch.from_numpy(features[None])
        model = Operator("M2")
        opt = torch.optim.AdamW(model.parameters(),lr=.0005)
        losses = []
        for step in range(100):
            opt.zero_grad(set_to_none=True)
            loss = objective(model(train,lp,margin=0),counts,logoff,mask)
            losses.append(float(loss.detach()))
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(),1.,error_if_nonfinite=True)
            opt.step()
        model.eval()
        with torch.no_grad():
            pred = model(train,lp,margin=0)
            final = float(objective(pred,counts,logoff,mask))
            details = model(train,lp,margin=0,details=True)
            r = float(np.corrcoef(pred[mask].numpy(),target)[0,1])
            left,right = details["stripe"][0,30,[20,40]].tolist()
            require(final<losses[0] and r>.7 and details["phi"].max()<=0 and
                    details["phi"][0,12,44]<0 and abs(left-right)>1e-4,
                    f"M2 recovery {width} {losses[0]} {final} {r} {left} {right}")
            recovery.append(dict(active=width,initial=losses[0],final=final,r=r,left=left,right=right))
    return dict(residual=error,w_r=corr,recovery=recovery,sparse=sparse_offsets(),
                slow=slow_offsets())


def t6():
    import numpy as np
    import pandas as pd
    from p1_counterfactual_snap import peak_schema,score,eb,lf
    from p1_windows import Screen,windows,meltron,WIDTHS,square
    class CheckedWeights(np.ndarray):
        def __getitem__(self, index):
            require(np.all((index>=0)&(index<len(self))), "invalid visibility index")
            return super().__getitem__(index)
    weights = np.array([2.,3.,4.]).view(CheckedWeights)
    _,_,raw,smoothed = square((np.ones((3,3)),weights,np.array([-1,0,1,3])),0,4)
    for matrix in (raw,smoothed):
        require(np.isnan(matrix[[0,3]]).all() and np.isnan(matrix[:,[0,3]]).all()
                and np.isclose(matrix[1,2],1/6), "masked window indexing")
    import p1_counterfactual_snap as snap
    from unittest.mock import patch
    with patch.object(snap,"SCRATCH",OUT/"step1/scratch"):
        key = ("test_A01","scores",["current"])
        path = snap.stage_files(*key[:2])[0]
        snap.write_cache(path,probe=raw)
        snap.checkpoint(*key)
        require(snap.intact(key) and not snap.intact((*key[:2],["stale"])), "checkpoint lineage")
        snap.write_cache(path,probe=np.zeros_like(raw))
        require(not snap.intact(key), "checkpoint accepted changed bytes")
    from p1_inverse_ppi import conformal,cross_ppi
    base = np.zeros((200,10))
    alt = base.copy()
    alt[100] = -2
    peaks = pd.DataFrame([dict(chrom="A01",bin=100,locus_score=4.,caller_direction=1)])
    fixed = peak_schema(peaks,eb.ChromInput(base,alt))
    require({"summit","delta_bs"}<=set(fixed) and len(fixed)==1 and
            fixed.summit.iloc[0]==400000 and fixed.delta_bs.iloc[0]>0 and
            len(eb.project_to_20kb(fixed,{"A01":800000}))==1,"v3 projection schema")
    rng = np.random.default_rng(CFG["seed"])
    n = 10000
    common = rng.normal(size=(n,10))
    def pair(diff):
        return common,common+diff,rng.normal(size=n)
    def noise():
        shared = rng.normal(size=(n//4,1)).repeat(4,axis=0)
        return (shared+rng.normal(size=(n,10)))/np.sqrt(2)
    items = {i:pair(noise()) for i in range(6)}
    tune = list(items)
    calibration = range(6,28)
    items.update({i:pair(noise()) for i in calibration})
    tests = (0.,.15,.30)
    for rho in tests:
        a,b = noise(),noise()
        items[rho,0] = pair(a)
        items[rho,1] = pair(rho*a+np.sqrt(1-rho**2)*b)
    def source(size):
        return rng.poisson(4,(size,150)),np.ones(size),np.arange(size)
    for width in WIDTHS:
        probe = windows(source(190),source(190),rng.random(190),width)
        require(probe.shape[1]==10 and np.isfinite(probe).all(),"2D metric support")
    rows = {k:windows(source(1500),source(1500),rng.random(1500),25) for k in items}
    def screen(exclude,pan):
        return Screen(np.concatenate([rows[j] for j in tune if j!=exclude]),pan)
    tree = screen(None,False)
    screen(None,True).select(rows[6])
    tracks = {}
    for k,(a,b,c) in items.items():
        starts = (screen(k,False) if k in tune else tree).select(rows[k])
        tracks[k] = eb.ChromInput(a,b,c,meltron(a,b,{25:starts},{25:len(rows[k])}))
    params,_ = eb.fit_null_params({i:{"A01":tracks[i]} for i in tune})
    calls = {k:score(k,"A01",v,params,"ebmg") for k,v in tracks.items()}
    nulls = [calls[k] for k in calibration]
    result = {}
    for rho in tests:
        method,_ = lf.choose_method(rho,0.)
        require((method=="max_p_bh")==bool(rho>=.25),"fallback")
        fn = lf.two_fold_adafilter_fdr if method=="adafilter" else lf.two_fold_conservative_fdr
        frame = fn(calls[rho,0],calls[rho,1],nulls)
        require(frame.attrs["M_c"]>=1900 and len(frame)>0,"synthetic support")
        fpr = float(frame.confirmed.sum()/(2*frame.attrs["M_c"]))
        require(fpr<=.05,"FPR")
        result[str(rho)] = dict(fpr=fpr,method=method)
    p = np.array([.60,.32,.08])[(np.arange(3)+rng.integers(3,size=(40000,1)))%3]
    y = (p.cumsum(1)<rng.random((len(p),1))).sum(1)
    q = conformal(p[:20000],y[:20000],.10)
    coverage = float(np.mean(1-p[np.arange(20000,40000),y[20000:]]<=q))
    require(coverage>=.90 and (1-p[20000:]<=q).sum(1).max()<3,"coverage or vacuous sets")
    truth = np.linspace(-1,1,11)[:,None]
    ratios = []
    for slope in (1.,.8):
        fit = slope*truth
        pop = np.tile(fit,(24,1))
        report = cross_ppi(truth,fit,pop,np.ones(len(truth)))
        ratio = report["var_ppi"][0]/report["var_ipw"][0]
        exact = slope**2*10/(len(pop)-1)+(1-slope)**2
        require(abs(ratio-exact)<1e-10 and ratio<.90,"PPI oracle or informative predictor")
        ratios.append(ratio)
    return dict(nulls=result,coverage=coverage,ppi_ratios=ratios)


def reference_knots(log_p):
    """Fritsch-Butland monotone cubic interpolation on log distance."""
    import torch
    x = torch.arange(1,log_p.size(1)+1,device=log_p.device,dtype=log_p.dtype).log()
    h = x.diff()
    slope = log_p.diff(dim=1)/h
    a,b = slope[:,:-1],slope[:,1:]
    w1,w2 = 2*h[1:]+h[:-1],h[1:]+2*h[:-1]
    same = (a*b)>0
    mid = (w1+w2)*a*b/torch.where(same,w1*b+w2*a,1.)
    def end(a,b,h,k):
        v = ((2*h+k)*a-h*b)/(h+k)
        return torch.where(v*a<=0,0.,torch.where((a*b<0)&(v.abs()>3*a.abs()),3*a,v))
    left = end(slope[:,:1],slope[:,1:2],h[0],h[1])
    right = end(slope[:,-1:],slope[:,-2:-1],h[-1],h[-2])
    m = torch.cat((left,torch.where(same,mid,0.),right),1)
    return log_p,x,h,m,left


def reference_pchip(log_p,d):
    log_p,x,h,m,left = log_p if isinstance(log_p,tuple) else reference_knots(log_p)
    i = (d.long()-1).clamp(0,len(x)-2)
    def at(v,k=0):
        return v.gather(1,(i+k).flatten(1)).reshape_as(d)
    tx = d.clamp_min(.001).log()
    t = ((tx-x[i])/h[i]).clamp(0,1)
    y = at(log_p)+(at(log_p,1)-at(log_p))*t.square()*(3-2*t)
    y = y+h[i]*t*(1-t)*((1-t)*at(m)-t*at(m,1))
    return y+tx.clamp_max(0)*left.reshape(-1,*([1]*(d.ndim-1)))


def reference_tracks(band, valid=None):
    """Average O/E across each insulation diamond using diagonal prefix sums."""
    import numpy as np
    from p1_common import SCALES
    n,k = band.shape
    b = np.arange(n)
    result = np.zeros((n,len(SCALES)),float)
    norm = np.zeros_like(result)
    for d in range(1,k+1):
        v = np.isfinite(band[:-d,d-1])
        if valid is not None:
            v &= valid[:-d] & valid[d:]
        sums = np.r_[0,np.cumsum(np.where(v,band[:-d,d-1],0.), dtype=float)]
        count = np.r_[0,v.cumsum()]
        for j,s in enumerate(SCALES):
            if d >= 2*s:
                continue
            lo = np.clip(b-min(s,d),0,n-d)
            hi = np.clip(b-max(0,d-s),0,n-d)
            result[:,j] += sums[hi]-sums[lo]
            norm[:,j] += count[hi]-count[lo]
    return np.log2(np.where(norm > 0,(result+.5)/(norm+.5),np.nan))


def dense_forward(self,x,log_p,margin=32,details=False):
    """Unpruned reference from 30f9f6ad, independent of the fast branch selection."""
    import torch
    import torch.nn.functional as F
    from p1_operator import pair, distance
    g,e,mask = x.split((G,K,K),-1)
    if self.mode=="M0":
        mask = torch.zeros_like(mask)
    e = torch.where(mask.bool(),e,0.)
    z = self.stem(torch.cat((g,e,mask),-1).transpose(1,2))
    for block in self.blocks:
        z = z+block(z)
    sl = slice(margin,-margin or None)
    z,g,e = z.transpose(1,2)[:,sl],g[:,sl],e[:,sl]
    if self.mode=="M1":
        score = (self.black(z)@z.mT)/128
        score = score + self.refine(score[:,None]).squeeze(1)
        return (score+score.mT)/2
    pars = self.kernel(z)
    eta = self.compact(torch.cat((e[:,:,3:7],g[:,:,1:3]),-1))
    length = g[:,:,0].clamp(.01,1.)
    if self.mode=="-compaction":
        eta = torch.zeros_like(eta)
    ell = length*(1-eta)
    dist = distance(ell)
    n = z.size(1)
    ix = torch.arange(n,device=z.device)
    d = (ix[:,None]-ix).abs().clamp_min(1)
    metric = reference_pchip(log_p,dist+torch.eye(n,device=z.device,dtype=z.dtype))-log_p[:,d-1]
    # Positive features and a Laplace envelope preserve PSD by the Schur product.
    h = F.softplus(pars[:,:,:8])*F.softplus(self.alpha).sqrt()*e[:,:,2:3].clamp_min(0)
    bridge = pair(h)*torch.exp(-dist/48.)
    active = F.softplus(e[:,:,0]+e[:,:,1]+e[:,:,7])
    load = active*torch.sigmoid(pars[:,:,8])
    receive = torch.sigmoid(pars[:,:,9]+g[:,:,9])
    barrier = F.softplus(pars[:,:,10]+g[:,:,7]+g[:,:,8]+e[:,:,1])*.025
    wall = distance(.01*F.softplus(pars[:,:,11]+g[:,:,13]))
    directed = load[:,:,None]*receive[:,None,:]*torch.exp(-distance(barrier))
    stripe = directed+directed.mT
    u = self.project(z)
    residual = self.form(u)@u.mT
    residual = .5*torch.tanh((residual+residual.mT)/160)
    if details:
        return dict(eta=eta,ell=ell,phi=-bridge,stripe=stripe,residual=residual)
    return (metric+(bridge if self.mode!="-PcG" else 0)
            +(stripe if self.mode!="-extr" else 0)
            -(wall if self.mode!="-wall" else 0)
            +(residual if self.mode!="-res" else 0))


def check_clean_pool():
    from p1_common import TUNE,CAL,EXCL_11,PACK_KEYS,POOL
    excluded = set("L134 L158 L201 L211 L230 L251 L319 L289 L128 L282 H1410".split())
    require(EXCL_11==excluded and set(CFG["excluded_replicate_nulls"])==excluded and
            len(set(PACK_KEYS))==32 and len(POOL)==len(set(CAL))==21 and POOL==CAL and
            set(CAL)==set(PACK_KEYS)-excluded and len(set(TUNE))==4 and set(TUNE)<=set(CAL) and
            set(CFG["clean_ref_mcool"])==set(CAL),"clean replicate pools")
    require({"L128","L134","L158","L201","L230","L289"} <= set(CFG["train"]),"excluded train retained")


def check_controls():
    from p1_train_eval import layout, tasks, FIRST, check_epoch_one, MODES, GROUPS
    check_clean_pool()
    require([CFG[k] for k in ("batch","epochs","windows","lr")]==[64,15,16384,6e-4],"training config")
    require([layout(n) for n in (1,16,64,80)]==[(1,1),(4,4),(16,4),(16,5)],"threads")
    require(layout(64,True)==(6,10) and layout(64)==(16,4) and
            FIRST==[(m,(i,)) for i in (1,5,11) for m in ("M0","M2")],"wave layout")
    orders = tasks()
    expected = {(m,(i,)) for m in MODES[:3] for i in range(1,14)} | {(m,g) for m in MODES[3:] for g in GROUPS}
    require(len(orders)==64 and set(orders)==expected and orders[:6]==FIRST and
            all(m=="M2" for m,h in orders[6:16]),"priority")
    require(check_epoch_one(120,120,2220)==1800,"boundary")
    for dt,now in [(120.01,121),(1,2220)]:
        try:
            check_epoch_one(dt,now,2220)
        except TimeoutError as exc:
            require("dt_ep0=" in str(exc) and "projected=" in str(exc),"timeout diagnostic")
        else:
            raise AssertionError("sentinel failed to stop")


def check_snap_controls():
    from p1_counterfactual_snap import empirical_null_gate, background_skip, comparison_input, KEYS, CAL
    evidence = ((10,),(15,),3,7)
    require(comparison_input(evidence,True)==((10,),(10,),7,7) and
            comparison_input(evidence,False)==((10,),(15,),12,7),"ref null and own queries")
    require(KEYS[:21]==[(s,s,0) for s in CAL] and
            [background_skip(k) for k in KEYS[:21]]==list(range(21)) and
            background_skip(("J668","YY1",0))==-1 and
            background_skip(("L070","L230",1))==CAL.index("L070"),"KNN exclusions")
    for b in (17,18,21):
        n = 2 if b==21 else 1
        low = empirical_null_gate([1]*n+[0]*(b-n),[100]*b)
        high = empirical_null_gate([1]*(n+1)+[0]*(b-n-1),[100]*b)
        require(low["null_ok"] and not high["null_ok"],f"finite null gate {b}")


def analytic_checks():
    import torch
    import numpy as np
    from p1_operator import pchip, diamonds_triu, diamonds, stopping, distance
    from p1_geometry import tracks
    lp = -torch.arange(1,151,dtype=torch.double).log1p()[None]
    d = torch.tensor([[.0001,.3,1.4,2.,3.,10.,12.2,149.2,151.]],dtype=torch.double,requires_grad=True)
    require(torch.autograd.gradcheck(lambda t:pchip(lp,t),(d,)),"pchip gradcheck")
    # At nondifferentiable endpoints compare PyTorch's one-sided convention.
    d = torch.cat((d.detach(),d.new_tensor([[.001,1.,150.]])),1).requires_grad_()
    f,r = pchip(lp,d),reference_pchip(lp,d)
    torch.testing.assert_close(f,r,atol=1e-11,rtol=1e-11)
    df, = torch.autograd.grad(f.sum(),d)
    dr, = torch.autograd.grad(r.sum(),d)
    torch.testing.assert_close(df,dr,atol=1e-11,rtol=1e-11)
    u = torch.rand(1,8128,dtype=torch.double,requires_grad=True)
    require(torch.autograd.gradcheck(diamonds_triu,(u,),fast_mode=True),"diamonds gradcheck")
    i,j = torch.triu_indices(128,128,1)
    square = u.new_zeros(1,128,128)
    square[:,i,j] = u
    a,b = diamonds_triu(u),diamonds(square)
    weights = torch.randn_like(a)
    ga, = torch.autograd.grad((weights*a).sum(),u)
    gb, = torch.autograd.grad((weights*b).sum(),u)
    torch.testing.assert_close(a,b,atol=1e-11,rtol=1e-11)
    torch.testing.assert_close(ga,gb,atol=1e-11,rtol=1e-11)
    for dtype in (torch.float32,torch.float64):
        for scale in (2.,1e4):
            w = torch.full((2,128),scale,dtype=dtype,requires_grad=True)
            load,recv = torch.rand_like(w,requires_grad=True),torch.rand_like(w,requires_grad=True)
            decay = w.new_tensor(scale,requires_grad=True)
            out = stopping(load,recv,w,decay)
            direct = load[:,:,None]*recv[:,None,:]*torch.exp(-decay*distance(w))
            ref = direct+direct.mT
            tol = 1e-11 if dtype==torch.float64 else 1e-5
            torch.testing.assert_close(out,ref,atol=tol,rtol=tol)
            args = (load,recv,w,decay)
            for x,y in zip(torch.autograd.grad(out.sum(),args),torch.autograd.grad(ref.sum(),args)):
                require(torch.isfinite(x).all(),"stopping backward overflow")
                torch.testing.assert_close(x,y,atol=tol,rtol=tol)
    rng = np.random.default_rng(3)
    band = rng.random((225,150))
    band[::4,::9] = np.nan
    err = 0.
    for valid in (None,rng.random(225)>.2):
        fast,old = tracks(band,valid),reference_tracks(band,valid)
        np.testing.assert_allclose(fast,old,atol=1e-12,rtol=0,equal_nan=True)
        err = max(err,float(np.nanmax(np.abs(fast-old))))
    return dict(gradcheck=["pchip","diamonds"],pchip_grad=(df-dr).abs().max().item(),
                diamonds_grad=(ga-gb).abs().max().item(),stopping="finite",tracks=err)


def mode_checks(dtype):
    import numpy as np
    import torch
    from p1_operator import Operator, diamonds, nb, objective, pchip_knots
    from p1_train_eval import assemble, cache_observed, log_offsets, MODES, I, J, H, predict
    rng = np.random.default_rng(71031)
    typ = "f4" if dtype==torch.float32 else "f8"
    tol = 1e-5 if typ=="f4" else 1e-11
    errors = {}
    def close(name,x,y):
        if x is None or y is None:
            require(x is y,name)
            return
        x,y = x.detach(),y.detach()
        errors[name] = max(errors.get(name,0.),float((x-y).abs().max()))
        require(torch.allclose(x,y,rtol=tol,atol=tol),f"{mode} {name} max abs {errors[name]}")
    lp = -torch.arange(1,151,dtype=dtype).log()[None]
    a = dict(x=rng.random((256,G+2*K)).astype(typ),y=rng.integers(0,7,(256,150)).astype(typ),
             offset=(.3+rng.random((256,150))).astype(typ),valid=rng.random(256)>.1,
             windows=np.array([32,47,64,96]),knots=pchip_knots(lp))
    a["x"][:,0] = .75+.25*a["x"][:,0]
    a["log_offset"] = log_offsets(a["offset"]) if typ=="f4" else np.log(a["offset"])
    cache_observed(a)
    raw = torch.cat([lp*k for k in (1.,1.2,.9,1.1)])
    x,knots,y,lo,mask,obs = assemble((dict(a,knots=pchip_knots(row[None])),k) for k,row in enumerate(raw))
    y0 = x.new_zeros(4,128,128)
    e0,v0 = torch.ones_like(y0),torch.zeros_like(y0,dtype=torch.bool)
    for k,b in enumerate(a["windows"]):
        y0[k,I,J] = torch.from_numpy(a["y"][b+I,H])
        e0[k,I,J] = torch.from_numpy(a["offset"][b+I,H])
        v = torch.from_numpy(a["valid"][b:b+128])
        v0[k] = (v[:,None]&v).triu(1)
    require(torch.equal(y,y0[:,I,J]) and torch.equal(mask,v0[:,I,J]) and
            np.array_equal(lo.numpy(),np.log(e0[:,I,J].numpy())) and
            torch.equal(obs,diamonds(y0*v0).clamp_min(0).log1p()),"exact assembly")
    for mode in MODES:
        model = Operator(mode).to(dtype).eval()
        with torch.no_grad():
            det = model(x,knots,details=True)
            refdet = dense_forward(model,x,raw,details=True)
            if mode=="M1":
                close("details",det,refdet)
            else:
                for key in refdet:
                    close("details",det[key],refdet[key])
            full = model(x,knots)
        x.requires_grad_()
        expected = dense_forward(model,x,raw)
        close("full",full,expected)
        upper,diag = model(x,knots,packed=True)
        close("upper",upper,expected[:,I,J])
        close("diag",diag,expected.diagonal(dim1=1,dim2=2))
        mu = expected+e0.log()
        close("logmu",upper+lo,mu[:,I,J])
        fitted = diamonds(mu.clamp_max(16).exp()*v0)
        dense = nb(y0,mu)[v0].mean()+.1*(fitted.clamp_min(0).log1p()-obs).abs().mean()
        fast = objective(upper,y,lo,mask,obs)
        close("loss",fast,dense)
        params = tuple(model.parameters())
        def grads(loss):
            return torch.autograd.grad(loss,params,retain_graph=True,allow_unused=True)
        for g,h in zip(grads(fast),grads(dense)):
            close("loss_grad",g,h)
        for g,h in zip(grads(upper.mean()),grads(expected[:,I,J].mean())):
            close("forward_grad",g,h)
        jac, = torch.autograd.grad((2*upper.sum()+diag.sum())/128,x)
        refjac, = torch.autograd.grad(expected.mean(2).sum(),x)
        close("input_grad",jac,refjac)
        xx = x.detach().requires_grad_()
        pred = dense_forward(model,xx,lp.expand(len(x),-1))
        dj, = torch.autograd.grad(pred.mean(2).sum(),xx)
        ref = np.zeros((256,127),typ)
        hits = np.zeros_like(ref)
        g,den = np.zeros(256),np.zeros(256)
        for b,val,norm in zip(a["windows"],pred.detach()[:,I,J].exp().numpy(),
                              dj[:,32:-32,G:G+3].norm(dim=2).numpy()):
            ref[b+I,H] += val
            hits[b+I,H] += 1
            g[b:b+128] += norm
            den[b:b+128] += 1
        ref = np.divide(ref,hits,out=np.full_like(ref,np.nan),where=hits>0)
        band,_,ej = predict(model,a,True)
        np.testing.assert_allclose(band,ref,rtol=tol,atol=tol,equal_nan=True)
        close("EJ",torch.from_numpy(ej),torch.from_numpy(g/den.clip(1)))
        if mode=="M2":
            band,_,ej = predict(model,a,False)
            require(ej is None,"unused EJ")
            np.testing.assert_allclose(band,ref,rtol=tol,atol=tol,equal_nan=True)
    return errors


def equivalence():
    import torch
    torch.manual_seed(71031)
    check_controls()
    metrics = {}
    for precision in ("float32","float64"):
        metrics[precision] = mode_checks(getattr(torch,precision))
        print(precision,"max absolute errors",metrics[precision],flush=True)
    return dict(modes=8,batch=4,assembly="exact",calibration=21,folds=[6,58],
                analytic=analytic_checks(),**metrics)


def check_tw():
    import numpy as np
    from p1_windows import tw_statistic
    from compare_iced_windows_tw import tracy_widom_difference
    rng = np.random.default_rng(43893207)
    for n in (8,25,50,75,100,125):
        a,b = rng.uniform(.1,2.,(2,n,n))
        a,b = a+a.T,b+b.T
        a[:2] = a[:,:2] = np.nan
        for other in (b,2*a):
            require(np.isclose(tw_statistic(a,other),tracy_widom_difference(a,other,10,.5)[0],
                               rtol=1e-10,atol=1e-10,equal_nan=True),"TW statistic drift")


def t7():
    import numpy as np
    import torch
    from p1_operator import Operator, diamonds, objective
    from p1_train_eval import perturbation
    check_snap_controls()
    check_tw()
    torch.manual_seed(71031)
    for b in (1, 5, 7, 10, 32):
        x = torch.rand((b,128,128), dtype=torch.float32)
        got = diamonds(x)
        naive=[]
        for scale in CFG["scales"]:
            vals=[]
            for i in range(1,128):
                lo,hi=max(0,i-scale),min(128,i+scale)
                vals.append(x[:,lo:i, i:hi].mean((-2,-1)))
            naive.append(torch.stack(vals,1))
        ref=torch.stack(naive,1)
        require(got.shape==ref.shape and float((got-ref).abs().max())<1e-6, f"diamonds batch {b}")
    for mode in ("M0","M1","M2","-PcG","-extr","-compaction","-wall","-res"):
        b=10
        model=Operator(mode)
        x=torch.rand((b,192,G+2*K),requires_grad=True)
        lp=-torch.arange(1,151,dtype=torch.float32).log().expand(b,-1)
        y=torch.rand((b,128,128)); off=torch.zeros_like(y)
        mask=torch.triu(torch.ones_like(y,dtype=torch.bool),1)
        loss=objective(model(x,lp,margin=32),y,off,mask)
        require(torch.isfinite(loss).item(),f"objective {mode}"); loss.backward()
        require(any(q.grad is not None and torch.isfinite(q.grad).all() for q in model.parameters()),f"gradient {mode}")
    obs=np.array([1.,-1.,2.,-2.]); dap=np.array([True,True,False,False])
    require(set(perturbation({"x":obs},np.random.default_rng(1),(obs,dap)))=={"x_dap","x_control"},"perturbation shape")
    try: perturbation({"x":obs[:-1]},np.random.default_rng(1),(obs,dap))
    except Exception: pass
    else: require(False,"perturbation rejects shape")
    return {"batches":[1,5,7,10,32],"null_gate":[17,18,21],**equivalence()}


def t8_g2_recal_and_clean_noise():
    import tempfile
    import json
    import numpy as np
    from p1_common import CLEAN_TRAIN, EXCL_11, STEP2_FOLD_SEALED_CODE_ID, artifact
    from p1_recal import calculate, clean_products, products, noise, lofo, gate
    from p1_run import check_folds

    modes = ["M0","M1","M2"]
    def simulate(null=False, inject=False):
        rng = np.random.default_rng(1729)
        blocks = []
        raw = np.zeros(3)
        truth = np.zeros(3)
        for f in range(13):
            y,p0,p1,p2,e0,e1 = rng.normal(size=(6,14,2048))
            if null:
                y.fill(0)
            first = dict(zip(CFG["train"],y+3*e0))
            second = dict(zip(CFG["train"],y+3*e1))
            if inject:
                for s in EXCL_11.intersection(second):
                    second[s] += 100.
            masks = {s:[np.ones(y.shape[1],bool)] for s in CLEAN_TRAIN}
            floor = noise(first,second,masks)
            main,fit,cross = [],[],[]
            def delta(a):
                ref = CFG["train"].index("L128")
                return a[np.arange(len(a))!=ref]-a[ref]
            for i,p in enumerate((p0,p1,2*(y+.6*p2))):
                pred = dict(zip(CFG["train"],p))
                x,h = delta(y+3*e0),delta(p)
                raw[i] += ((x-h)**2).sum()
                truth[i] += ((delta(y)-(h/(2*1.36) if i==2 else 0))**2).sum()
                main.append(products(x,h))
                a,b = clean_products(first,second,pred)
                fit.append(a)
                cross.append(b)
            blocks.append((main,floor,fit,cross))
        main,floor,fit,cross = map(np.array,zip(*blocks))
        # Duplicate the scalar fixture across targets to exercise equal weighting.
        def targets(x):
            return np.repeat(x[...,None,:],3,axis=-2)
        before = lofo(fit)[3]
        changed = fit.copy()
        changed[3] *= 1e6
        require(np.array_equal(before,lofo(changed)[3]),"held-out fold influenced slope")
        report = calculate(targets(main[:, :, None]),targets(floor),targets(fit),targets(cross),modes)
        return report,float(raw[2]/raw[0]),float(truth[2]/truth[0]) if not null else None

    report,raw,true = simulate()
    den = report["normalized_error_denoised"]["M2"]
    xr = report["normalized_error_xrep_clean5"]["M2"]
    require(raw>.95 and all(v is not None and v<=.9 and abs(v-true)<.10 for v in (den,xr)),
            f"recovery {raw} {true} {den} {xr}")
    require(report==simulate(inject=True)[0],"excluded replicate affected estimates")
    control = simulate(null=True)[0]
    good = dict(gain=[[.03]],scores={"M1":[[],[[2]]],"M2":[[],[[1]]]},
                CI_M2_M0=[[[.1]]],KO={"M2_dap":dict(direction=.55,p=.001)},
                normalized_error={"M2":raw})
    require(gate(good,report)["pass"] and not gate(good,control)["pass"] and
            any(control["invalid_draws_including_point"]),"white noise passed")

    # Only synthetic byte strings in a unique temporary directory.
    d = Path(tempfile.mkdtemp(prefix="p1-t8-"))
    expected = {}
    def reject():
        try:
            check_folds(d,expected)
        except ValueError:
            return
        raise AssertionError("accepted invalid folds")
    for i in range(64):
        path = d/f"{i}.h5"
        if i==63:
            expected[path.name] = {}
            reject()
        path.write_bytes(b"synthetic")
        expected[path.name] = artifact(path)
        (d/(path.name+".receipt")).write_text(json.dumps(
            dict(code_id=STEP2_FOLD_SEALED_CODE_ID,**expected[path.name])))
    check_folds(d,expected)
    path.write_bytes(b"corrupted")
    reject()
    require(len(list(d.glob("*.h5")))==64 and path.read_bytes()==b"corrupted","destructive check")
    return dict(raw=raw,true=true,denoised=den,xrep_clean5=xr,invalid=control["invalid_draws_including_point"])


def t9_step2_partial_seal_and_step3_compat():
    import json
    import tempfile
    from unittest.mock import patch
    import p1_run as run
    from p1_common import STEP2_PARTIAL, artifact, digest
    check_clean_pool()
    with tempfile.TemporaryDirectory(prefix="p1-t9-") as tmp, patch.object(run,"OUT",Path(tmp)):
        root = Path(tmp)
        one,d,out = [root/f"step{i}" for i in (1,2,3)]
        for folder in (one,d,out,d/"scratch"):
            folder.mkdir()
        save(one/"G1.json",{"verdict":"G1_PASS"})
        save(one/"manifest.json",{"step":1})
        lineage = dict(step=2,code_id=run.STEP2_RECAL_SEALED_CODE_ID,
                       parent=digest(one/"manifest.json"),fold_code_id=run.STEP2_FOLD_SEALED_CODE_ID)
        for m in ("M0","M1","M2","-PcG","-extr","-compaction","-wall","-res"):
            for k in ((1,4,7,10,12) if m.startswith("-") else range(1,14)):
                path = d/f"{m}_{k}.h5"
                path.write_bytes(b"test")
                save(d/(path.name+".receipt"),dict(code_id=lineage["fold_code_id"],**artifact(path)))
        for name in ("start.json","sentinel.json","preflight_tests_pt.json",run.PREFLIGHT,*run.BACKUPS.values()):
            save(d/name,{"fixture":True})
        metrics = dict(criteria=[True,False,True,True,True],strata=["all"],models=["M0","M1","M2"],
                       targets=["IS","C","BS"],mse_denoised=[[[1,1,1]],[[1,1,1]],[[.89,.95,.84]]])
        metrics["pass"] = False
        save(d/"metrics.json",metrics)
        gate,manifest = d/"G2.json",d/"manifest.json"
        save(gate,dict(**lineage,metrics=metrics,verdict="G2_FAIL",indirect_warning=True,
                       normalized_error_raw={"M2":.98},normalized_error_denoised={"M2":.92},
                       normalized_error_xrep_clean5={"M2":.94}))
        save(manifest,dict(**lineage,artifacts=run.inventory(d)))
        with patch.multiple(run,SEALED_G1_SHA=lineage["parent"],STEP2_RECAL_G2_SHA=digest(gate),
                            STEP2_RECAL_MANIFEST_SHA=digest(manifest)):
            parent = run.verify(2)
            require(parent==run.verify(2,metadata_only=True) and
                    parent["step2_gate_status"]==STEP2_PARTIAL, "partial seal rejected")
            for path in (gate,manifest,d/"M2_1.h5.receipt",d/"M2_1.h5"):
                original = path.read_bytes()
                path.write_bytes(original[:-1]+b" ")
                try:
                    run.verify(2,metadata_only=path.suffix!=".h5")
                except ValueError:
                    pass
                else:
                    raise AssertionError(f"accepted corruption: {path}")
                path.write_bytes(original)
        child = dict(step=3,code_id=stamp(),parent=digest(manifest),**parent)
        status = dict(**child,verdict="G3_FAIL",metrics={"pass":False})
        save(out/"metrics.json",status["metrics"])
        run.publish(out,child,status)
        try:
            run.finish(out,status)
        except ValueError as exc:
            require(str(exc)=="G3_FAIL; see G3.json","unexpected gate error")
        else:
            raise AssertionError("accepted G3_FAIL")
        record = json.loads((out/"manifest.json").read_text())
        require(not (out/".done").exists() and json.loads((out/"G3.json").read_text())==status and
                all(record[k]==v for k,v in parent.items()) and record["artifacts"]==run.inventory(out)
                and {"metrics.json","G3.json","phase1_summary_report.md","phase1_verdict.json"}
                <= set(record["artifacts"]),"failed G3 lost evidence")
    return dict(status=STEP2_PARTIAL,rejected=4,failed_g3_preserved=True)


def t10_expression_screen_resume():
    import tempfile
    from unittest.mock import patch
    import numpy as np
    from sklearn.neighbors import BallTree
    from p1_common import expression_means,check_tpm
    import p1_counterfactual_snap as snap
    from p1_windows import Screen,max_exceedances

    rows = [dict(samples=s,GeneId="g",TPM=v) for s,v in
            [("L021A",1),("L021B",2),("L021C",9),("L0210",90),("L021AA",99),("L070",3)]]
    expr = expression_means(rows,["L021","L070"])
    require(expr=={"L021":{"g":4.},"L070":{"g":3.}},"replicate averaging")
    require(set(check_tpm())==set(CFG["train"]),"TPM coverage")
    require(max_exceedances(1019)==49,"strict p=.05 boundary")
    rng = np.random.default_rng(1031)
    for pan in (False,True):
        for ties in (False,True):
            pool = rng.normal(size=(1500,10))
            q = rng.normal(size=(301,10))
            q[:,0] = np.arange(len(q))
            pool[-1,5] = pool[-2,1] = q[0,1] = q[1,5:] = q[2,5] = np.nan
            q[2,6] = 100.
            q[3,5:] = -100.
            if ties:
                pool[:1100,1:5] = q[4:14,1:5] = 0.
            sc = Screen(pool,pan)
            valid = pool[np.isfinite(pool[:,sc.cols]).all(1)&np.isfinite(pool[:,5:]).all(1)]
            ok = np.flatnonzero(np.isfinite(q[:,sc.cols]).all(1)&np.isfinite(q[:,5:]).any(1))
            idx = BallTree(sc.scale(valid)).query(sc.scale(q[ok]),k=sc.k,
                                                  return_distance=False,sort_results=False)
            expected = np.zeros(len(q),bool)
            for j,bg in enumerate(valid[:,5:].T):
                val = q[ok,5+j]
                p = (1+(bg[idx]>=val[:,None]).sum(1))/(sc.k+1)
                expected[ok] |= np.isfinite(val)&(p<.05)
            np.testing.assert_array_equal(sc.select(q),np.flatnonzero(expected))
    units = snap.shards({ch:i for i,ch in enumerate(snap.CHROMS)})
    require(len(set(units))==len(units)==26*53 and units[0][0]==snap.CHROMS[-1],"shard schedule")
    require({snap.background_skip(key) for key in snap.KEYS}==set(range(-1,21)),"exclusions")
    with tempfile.TemporaryDirectory() as tmp, patch.object(snap,"SCRATCH",Path(tmp)):
        pair = units[:2]
        parents = ["synthetic"]
        def run(unit):
            for path in snap.stage_files(unit,"knn1"):
                snap.write_cache(path,x=np.array([unit[1]]))
            snap.checkpoint(unit,"knn1",parents)
        for unit in reversed(pair):
            run(unit)
        before = snap.stage_digest(pair,"knn1")
        require(not snap.intact((pair[0],"knn1",["stale"])),"stale checkpoint")
        snap.stage_files(pair[0],"knn1")[0].write_bytes(b"damaged")
        pending = [u for u in pair if not snap.intact((u,"knn1",parents))]
        require(pending==pair[:1],"isolated shard recovery")
        run(pending[0])
        require(snap.stage_digest(pair,"knn1")==before and
                all(snap.intact((u,"knn1",parents)) for u in pair),"resume consistency")
    return dict(cultivars=14,queries=1204,shards=len(units))


def main():
    import os
    if sys.argv[1:]==["pt","--preflight"] and os.getenv("P1_DONAU")!="1":
        import torch
        torch.set_num_threads(1)
        torch.set_num_interop_threads(1)
        import time
        import p1_train_eval
        start = time.monotonic()
        print("synthetic preflight",equivalence(),t8_g2_recal_and_clean_noise(),t9_step2_partial_seal_and_step3_compat(),t10_expression_screen_resume(),f"{time.monotonic()-start:.3f}s after imports",flush=True)
        return
    node()
    env = sys.argv[1]
    if env=="pt":
        import torch
        torch.set_num_threads(1)
        torch.set_num_interop_threads(1)
        torch.manual_seed(CFG["seed"])
    else:
        import p1_mcool_yy1
        import p1_tensor_pack
    tests = {"pt":[t1,t2,t3,t5,t7],"sn":[t4,t6]}[env]
    if "--preflight" in sys.argv[2:]:
        tests = [t7,t8_g2_recal_and_clean_noise,t9_step2_partial_seal_and_step3_compat,t10_expression_screen_resume]
    results = {}
    for test in tests:
        results[test.__name__] = test()
        print(test.__name__,results[test.__name__],flush=True)
    import argparse
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--out")
    parser.add_argument("--preflight", action="store_true")
    opts, _ = parser.parse_known_args(sys.argv[2:])
    target = Path(opts.out) if opts.out else (OUT/"step3/preflight_pt.json" if opts.preflight else OUT/f"step1/tests_{env}.json")
    save(target,dict(code_id=stamp(),passed=len(results),details=results))


if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=="pt":
        pt_cli(main)
    else:
        main()
