"""Grouped LOHPO. Read-only NumPy arrays are shared via Linux fork."""
import json
import os
import multiprocessing as mp
import time
from concurrent.futures import ProcessPoolExecutor
import h5py
import numpy as np
import torch
from p1_common import CFG, OUT, CHROMS, SWAPS, G, pt_cli, node, require, save
from p1_geometry import expected, tracks
from p1_operator import Operator, objective, pchip_knots, diamonds_triu

D, O = OUT/"step1", OUT/"step2"
DATA = {}
SAMPLES = CFG["train"]
MODES = ["M0","M1","M2","-PcG","-extr","-compaction","-wall","-res"]
SENTINEL = (1,5,11)
GROUPS = [(1,2,3),(4,5,6),(7,8,9),(10,11),(12,13)]
I,J = np.triu_indices(128,1)
H = J-I-1
HIT_TEMPLATE = np.zeros((128,127),"f4")
HIT_TEMPLATE[I,H] = 1
FIRST = [(m,(i,)) for i in SENTINEL for m in ("M0","M2")]
DEADLINE = None
SENTINEL_DEADLINE = None


def layout(cores,first=False):
    workers = min(len(FIRST),max(1,cores)) if first else min(16,max(1,cores//4))
    return workers,max(1,cores//workers)


def tasks():
    heavy = [("M2",(i,)) for i in range(1,14) if i not in SENTINEL]
    grouped = [(m,g) for m in MODES[3:] for g in GROUPS]
    light = [(m,(i,)) for i in range(1,14) for m in ("M0","M1") if (m,(i,)) not in FIRST]
    return FIRST + heavy + grouped + light


def check_epoch_one(dt_ep0,now,deadline):
    projected = dt_ep0*CFG["epochs"]
    if projected>1800 or now>=deadline:
        raise TimeoutError(f"sentinel dt_ep0={dt_ep0:.3f}s projected={projected:.3f}s "
                           f"remaining={deadline-now:.3f}s")
    return projected


def budget():
    if DEADLINE is not None and time.monotonic()>=DEADLINE:
        raise TimeoutError("sentinel exceeded 37 minutes")


def log_offsets(offset):
    return np.where(offset>0,np.log(np.maximum(offset,1e-38)),0.).astype("f4")


def load():
    for s in SAMPLES:
        with h5py.File(D/f"{s}.h5") as f:
            for ch in CHROMS:
                g = f[ch]
                a = {k:g[k][:] for k in ("windows","x","ref","ref_epi","identity","ratio","mask")}
                # One depth-matched library for every training/validation target, including
                # the four merged assemblies. Reserve replicate 2 for the paired audit.
                r = g["own0"]
                a["y"] = r["counts"][:].astype("f4")
                a["offset"] = expected(r["w"][:],r["p"][:]).astype("f4")
                a["log_offset"] = log_offsets(a["offset"])
                a["knots"] = pchip_knots(torch.from_numpy(np.log(r["p"][:]))[None])
                a["valid"] = r["valid"][:]
                a["obs"] = r["ins"][:]
                cache_observed(a)
                DATA[s,ch] = a


def batch_knots(items):
    # Log-distance grid, widths and reciprocal widths are shared.
    return tuple(items[0][i] if i in (1,2,3) else torch.cat([k[i] for k in items])
                 for i in range(len(items[0])))


BAND_OFFSETS = I*150+H


def band_values(band,starts):
    offsets = BAND_OFFSETS if band.shape[1]==150 else I*band.shape[1]+H
    return np.take(band,starts[...,None]*band.shape[1]+offsets)


def cache_observed(a):
    """Read-only after fork. Chunking bounds prefix-sum scratch per chromosome."""
    windows = a["windows"]
    a["log_obs"] = np.empty((len(windows),len(CFG["scales"]),127),a["y"].dtype)
    for start in range(0,len(windows),64):
        sl = slice(start,start+64)
        b = windows[sl].astype(np.int64,copy=False)
        counts = band_values(a["y"],b)
        mask = a["valid"][b[:,None]+I] & a["valid"][b[:,None]+J]
        obs = diamonds_triu(torch.from_numpy(counts*mask))
        a["log_obs"][sl] = obs.clamp_min(0).log1p().numpy()


def assemble(windows):
    """Gather directly from the 150 diagonals. Window ids key the observed cache."""
    x,knots,y,lo,v,obs = [],[],[],[],[],[]
    for a,k in windows:
        b = int(a["windows"][k])
        x.append(a["x"][b-32:b+160])
        knots.append(a["knots"])
        y.append(band_values(a["y"],np.int64(b)))
        lo.append(band_values(a["log_offset"],np.int64(b)))
        v.append(a["valid"][b:b+128])
        obs.append(a["log_obs"][k])
    valid = np.stack(v)
    mask = np.ascontiguousarray(valid[:,I] & valid[:,J])
    return (torch.from_numpy(np.stack(x)),batch_knots(knots),torch.from_numpy(np.stack(y)),
            torch.from_numpy(np.stack(lo)),torch.from_numpy(mask),torch.from_numpy(np.stack(obs)))


def fit(mode,held):
    seed = CFG["seed"]+held[0]
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    model = Operator(mode)
    opt = torch.optim.AdamW(model.parameters(),lr=CFG["lr"])
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(opt,T_max=CFG["epochs"],eta_min=6e-5)
    train = [a for (_,c),a in DATA.items() if int(c[1:]) not in held]
    starts = [(a,w) for a in train for w in range(len(a["windows"]))]
    batch = CFG["batch"]
    losses = []
    for epoch in range(CFG["epochs"]):
        started = time.monotonic()
        total = 0.
        order = rng.choice(len(starts),CFG["windows"],replace=False)
        for start in range(0, len(order), batch):
            ids = order[start:start+batch]
            budget()
            x,knots,y2,log_e2,mask,obs = assemble(starts[idx] for idx in ids)
            opt.zero_grad(set_to_none=True)
            upper,_ = model(x,knots,packed=True)
            loss = objective(upper,y2,log_e2,mask,obs)
            require(torch.isfinite(loss).item(),f"divergent {mode} {held} {epoch}")
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(),1.,error_if_nonfinite=True)
            opt.step()
            total += loss.item() * len(ids)
        scheduler.step()
        losses.append(total / len(order))
        if epoch==0 and (mode,held) in FIRST:
            now = time.monotonic()
            dt = now-started
            projected = check_epoch_one(dt,now,DEADLINE)
            print(f"sentinel {mode} {held} dt_ep0={dt:.3f}s projected={projected:.3f}s",flush=True)
        budget()
    return model.eval(),losses


def predict(model,a,ej=False):
    n = len(a["x"])
    band = np.zeros((n,127),a["x"].dtype)
    hits = np.zeros_like(band)
    if ej:
        grad,den = np.zeros(n),np.zeros(n)
    starts = a["windows"]
    batch = CFG["batch"]
    for i in range(0,len(starts),batch):
        budget()
        b = starts[i:i+batch]
        x = torch.from_numpy(np.stack([a["x"][j-32:j+160] for j in b]))
        p = tuple(t.expand(len(b),-1) if t.ndim==2 else t for t in a["knots"])
        with torch.enable_grad() if ej else torch.inference_mode():
            upper,diag = model(x.requires_grad_(ej),p,packed=True)
            if ej:
                # Local Jacobian of summed contact propensity wrt each mark vector.
                jac, = torch.autograd.grad((2*upper.sum()+diag.sum())/128,x)
                norm = jac[:,32:-32,G:G+3].norm(dim=2).numpy()
                rows = b[:,None]+np.arange(128)
                np.add.at(grad,rows,norm)
                np.add.at(den,rows,1)
        values = upper.detach().exp().numpy()
        require(np.isfinite(values).all(),"nonfinite predictions")
        blk = np.zeros((len(b),128,127),band.dtype)
        blk[:,I,H] = values
        for start,sb in zip(b,blk):
            band[start:start+128] += sb
            hits[start:start+128] += HIT_TEMPLATE
    band = np.divide(band,hits,out=np.full_like(band,np.nan),where=hits>0)
    return band,tracks(band,a["valid"]),grad/den.clip(1) if ej else None


def align(a,z):
    r = a["ref"]
    ix = np.flatnonzero(r>=0)
    n = len(a["ref_epi"])
    out = np.full((n,)+z.shape[1:],np.nan,"f4")
    unique = np.bincount(r[ix],minlength=n)==1
    ix = ix[unique[r[ix]]]
    out[r[ix]] = z[ix]
    return out


def bs(z):
    """Mirror v3 median strength on the PT side, including its evaluable mask."""
    out = np.full(len(z),np.nan)
    offsets = np.arange(6,26)
    for start in range(25,len(z)-25,4096):
        x = np.arange(start,min(start+4096,len(z)-25))
        left = z[x[:,None]-offsets].reshape(len(x),-1)
        right = z[x[:,None]+offsets].reshape(len(x),-1)
        share = np.minimum(np.isfinite(left).mean(1),np.isfinite(right).mean(1))
        use = (share>=.8)&(np.isfinite(z[x]).sum(1)>=8)
        if use.any():
            flank = np.concatenate([left[use],right[use]],1)
            out[x[use]] = np.nanmedian(flank,axis=1)-np.nanmedian(z[x[use]],axis=1)
    return out


def moments(x,y):
    mask = np.isfinite(x)&np.isfinite(y)
    x,y = x[mask].astype(float),y[mask].astype(float)
    return np.array([len(x),x.sum(),y.sum(),x@x,y@y,x@y,((x-y)**2).sum(),(x*y>0).sum()])


def stats(m):
    n,x,y,xx,yy,xy,s,h = np.moveaxis(m,-1,0)
    n = np.maximum(n,1)
    return [(xy-x*y/n)/np.sqrt(np.maximum((xx-x*x/n)*(yy-y*y/n),1e-24)),s/n,h/n]


def evaluate(model,ch,out,events):
    cache = {}
    for s in ["L128"]+sorted(set(SAMPLES)-{"L128"}):
        a = DATA[s,ch]
        band,ins,ej = predict(model,a,model.mode=="M2")
        obs = np.log2((a["y"][:,:32].sum(1)+.5)/(a["offset"][:,:32].sum(1)+.5))
        pred = np.log2((np.sum(band[:,:32]*a["offset"][:,:32],1)+.5)/
                       (a["offset"][:,:32].sum(1)+.5))
        obs[~a["valid"]] = np.nan
        cache[s] = [align(a,z) for z in (a["obs"],ins,obs,pred)]
        if model.mode=="M2":
            g = out.create_group(s)
            g.create_dataset("mu",data=band*a["offset"][:,:127],compression="lzf")
            g["ins"] = cache[s][1]
            g["ej"] = align(a,ej)
            # Project each replicate through the exact same PAF weights as merge.
            with h5py.File(D/f"{s}.h5") as pack:
                epi = pack[ch+"/epi"][:]
            delta = epi[a["mask"],3:5]-epi[a["mask"],5:7]
            g["mark_cov"] = np.cov(delta.T)
            for r in range(2):
                x = a["x"].copy()
                x[:,G+1:G+3] = epi[:,3+2*r:5+2*r]
                _,split,_ = predict(model,dict(a,x=x))
                g[f"rep{r}"] = align(a,split)
            for u,v in SWAPS:
                if s not in (u,v):
                    continue
                other = v if s==u else u
                x = a["x"].copy()
                ok = a["mask"]
                x[ok,G:G+3] = DATA[other,ch]["ref_epi"][a["ref"][ok],:3]
                _,swap,_ = predict(model,dict(a,x=x))
                g["swap_"+other] = align(a,swap)
        if s=="L128":
            x = a["x"].copy()
            with h5py.File(D/"anchors.h5") as anchors:
                signal = anchors[ch+"/ip"][:].mean(1)
            require(np.any(signal>0),"no XM5720 signal")
            dose = signal/np.quantile(signal[signal>0],.95).clip(1e-6)
            # Motif-scaled DAP occupancy is an inference-only virtual knockout.
            x[:,7] *= 1+dose.clip(0,1)
            _,wt,_ = predict(model,dict(a,x=x))
            x[:,7] = 0.
            _,ko,_ = predict(model,dict(a,x=x))
            out["ko"] = bs(ko)-bs(wt)
            if model.mode=="M2":
                out["wt_ins"] = wt.astype("f4")
                out["ko_ins"] = ko.astype("f4")
    totals = np.zeros((4,3,8))
    for s in SAMPLES:
        if s=="L128":
            continue
        a = DATA[s,ch]
        oi,pi,oc,pc = [x-y for x,y in zip(cache[s],cache["L128"])]
        ob = bs(cache[s][0])-bs(cache["L128"][0])
        pb = bs(cache[s][1])-bs(cache["L128"][1])
        fixed = align(a,(a["identity"]>.99)&(abs(a["ratio"]-1)<=.02))==1
        change = np.linalg.norm(a["ref_epi"][:,:3]-DATA["L128",ch]["ref_epi"][:,:3],axis=1)
        epi = fixed & (change>np.quantile(change,.9))
        te = np.zeros(len(oi),bool)
        for c,i,geno in events.values():
            if c[-3:]==ch and {geno.get(s),geno.get("L128")}=={"1","0"}:
                te[max(i-12,0):i+13] = True
        high = np.abs(oc)>np.nanquantile(abs(oc),.8)
        for i,mask in enumerate((np.ones(len(oi),bool),epi,te,high)):
            for j,(x,y) in enumerate(((oi,pi),(oc,pc),(ob,pb))):
                totals[i,j] += moments(x[mask],y[mask])
    out["moments"] = totals


def file(mode,k):
    return O/f"{mode}_{k}.h5"


def init(threads):
    torch.set_num_threads(threads)
    torch.set_num_interop_threads(1)


def read(mode,chs):
    rows,ko = [],[]
    for ch in chs:
        k = int(ch[1:])
        if mode.startswith("-"):
            k = next(g[0] for g in GROUPS if k in g)
        with h5py.File(file(mode,k)) as f:
            rows.append(f[ch+"/moments"][:])
            ko.append(f[ch+"/ko"][:])
    return np.stack(rows),np.concatenate(ko)


def perturbation(predictions,rng,observations=None):
    from scipy.stats import spearmanr
    obs,dap = [],[]
    if observations is None:
        with h5py.File(D/"anchors.h5") as f, h5py.File(D/"J668.h5") as a, h5py.File(D/"YY1.h5") as b:
            for ch in CHROMS:
                dap.append(f[ch+"/dap"][:])
                obs.append(np.mean([bs(b[f"{ch}/ref{i}/ins"][:])-bs(a[f"{ch}/ref{i}/ins"][:]) for i in range(2)],0))
    else:
        obs, dap = [np.asarray(observations[0])], [np.asarray(observations[1])]
    y,index = np.concatenate(obs),np.concatenate(dap)
    require(y.ndim==1 and index.ndim==1 and y.shape==index.shape and index.dtype==bool,"perturbation shape")
    result = {}
    for name,x in predictions.items():
        x=np.asarray(x)
        require(x.ndim==1 and x.shape==y.shape,"perturbation prediction shape")
        for label,mask in (("dap",index),("control",~index)):
            ok = mask & np.isfinite(x+y) & (y!=0)
            u,v = x[ok],y[ok]
            require(len(u)>1,"no KO observations")
            score = float(np.mean(u*v>0))
            rho = float(spearmanr(u,v).statistic) if np.ptp(u)>0 and np.ptp(v)>0 else 0.
            rec = dict(n=len(u),direction=score,rho=rho)
            if label=="dap":
                null = np.array([(u*rng.permutation(v)>0).mean() for _ in range(999)])
                rec.update(p=float((1+(null>=score).sum())/1000),shuffle=float(null.mean()))
            result[name+"_"+label] = rec
    return result


def summary():
    rng = np.random.default_rng(CFG["seed"])
    draws = rng.integers(13,size=(1000,13))
    data,boot,ko = {},{},{}
    for m in MODES:
        rows,p = read(m,CHROMS)
        if m in MODES[:3]:
            ko[m] = p
        pair = rows[:13]+rows[13:]
        data[m] = np.stack(stats(pair.sum(0)))
        boot[m] = np.stack(stats(pair[draws].sum(1)))
    report = dict(strata=["all","epiallele","TE","high"],targets=["IS","C","BS"],
                  measures=["r","MSE","direction"],scores={m:v.tolist() for m,v in data.items()},
                  CI95={m:np.quantile(v,[.025,.975],axis=1).tolist() for m,v in boot.items()})
    r,mse,_ = data["M2"]
    ci = np.quantile(boot["M2"][0]-boot["M0"][0],[.025,.975],axis=0)
    gain = r-data["M1"][0]
    reduction = 1-mse/data["M0"][1].clip(1e-12)
    phys = (np.maximum(data["-res"][0],0)/r.clip(1e-6))**2
    # Equal weight to IS and contact error, each normalized by its M0 MSE.
    ref = data["M0"][1,0,:2]
    require((ref>0).all(),"degenerate M0")
    errors = {m:float(np.mean(data[m][1,0,:2]/ref)) for m in MODES[:3]}
    success = errors["M2"]<=.90 and errors["M2"]<=errors["M1"]
    report["normalized_error"] = errors
    result = perturbation(ko,rng)
    test = result["M2_dap"]
    report.update(KO=result,CI_M2_M0=ci.tolist(),reduction=reduction.tolist(),
                  gain=gain.tolist(),physics=phys.tolist(),indirect_warning=test["direction"]<.60)
    report["pass"] = bool(success and test["direction"]>.5 and test["p"]<.01)
    return report


def observation(g, a, rep):
    r = g[rep]
    off = expected(r["w"][:],r["p"][:]).astype("f4")[:,:32].copy()
    contact = np.log2((r["counts"][:,:32].astype("f4").sum(1)+.5)/(off.sum(1)+.5))
    contact[~r["valid"][:]] = np.nan
    ins = align(a,r["ins"][:])
    if rep=="own0":
        a.update(offset=off,valid=r["valid"][:],
                 knots=pchip_knots(torch.from_numpy(np.log(r["p"][:]))[None]))
    return ins,align(a,contact),bs(ins)


def strata(s,ch,a,ref,oc,events):
    fixed = align(a,(a["identity"]>.99)&(abs(a["ratio"]-1)<=.02))==1
    change = np.linalg.norm(a["ref_epi"][:,:3]-ref["ref_epi"][:,:3],axis=1)
    epi = fixed & (change>np.quantile(change,.9))
    te = np.zeros(len(oc),bool)
    for c,i,geno in events.values():
        if c[-3:]==ch and {geno.get(s),geno.get("L128")}=={"1","0"}:
            te[max(i-12,0):i+13] = True
    return np.ones(len(oc),bool),epi,te,np.abs(oc)>np.nanquantile(abs(oc),.8)


@torch.no_grad()
def recal_chromosome(ch):
    from p1_common import CLEAN_TRAIN
    from p1_recal import clean_products, noise
    events = json.loads((D/"events.json").read_text())
    data,first,second,masks = {},{},{},{}
    for s in ["L128"]+CLEAN_TRAIN:
        with h5py.File(D/f"{s}.h5","r") as pack:
            g = pack[ch]
            a = data[s] = {key:g[key][:] for key in ("ref","ref_epi","x","windows","identity","ratio")}
            first[s] = observation(g,a,"own0")
            if s in CLEAN_TRAIN:
                second[s] = observation(g,a,"own1")
                masks[s] = strata(s,ch,a,data["L128"],first[s][1]-first["L128"][1],events)
    k = int(ch[1:])
    fits,crosses = [],[]
    for mode in MODES:
        group = next(g[0] for g in GROUPS if k in g) if mode.startswith("-") else k
        with h5py.File(file(mode,group),"r") as fold:
            if mode=="M2":
                for s in SAMPLES:
                    keys = {"ins","mu","ej","rep0","rep1","mark_cov"}
                    keys.update("swap_"+(v if u==s else u) for u,v in SWAPS if s in (u,v))
                    require(keys<=set(fold[ch][s]),f"missing Step 3 keys {ch} {s}")
                ref = data["L128"]
                ri = fold[ch]["L128"]["ins"][:]
                rc = align(ref,fold[ch]["L128"]["mu"][:,:32].sum(1))
                ref_pred = ri,rc,bs(ri)
                require({"ko_ins","wt_ins"}<=set(fold[ch]),ch)
            else:
                model = Operator(mode)
                model.load_state_dict({key:torch.from_numpy(val[()]) if val.shape else torch.as_tensor(val[()])
                                       for key,val in fold["weights"].items()},strict=True)
                model.eval().requires_grad_(False)
            pred = {}
            for s in CLEAN_TRAIN:
                a = data[s]
                if mode=="M2":
                    ins = fold[ch][s]["ins"][:]
                    mu = fold[ch][s]["mu"][:,:32]
                else:
                    band,z,_ = predict(model,a)
                    ins = align(a,z)
                    mu = band[:,:32]*a["offset"]
                c = np.log2((mu.sum(1)+.5)/(a["offset"].sum(1)+.5))
                pred[s] = ins,align(a,c),bs(ins)
        fit,cross = [],[]
        if mode=="M2":
            floors = []
        for t in range(3):
            x = {s:first[s][t] for s in CLEAN_TRAIN}
            z = {s:second[s][t] for s in CLEAN_TRAIN}
            p = {s:pred[s][t] for s in CLEAN_TRAIN}
            f,q = clean_products(x,z,p)
            fit.append(f)
            cross.append(q)
            if mode=="M2":
                # Restrict noise to evaluable reference comparisons, independently of clean pair fits.
                matched = {s:np.where(np.isfinite(first["L128"][t]) & np.isfinite(ref_pred[t]) &
                                     np.isfinite(p[s]),x[s],np.nan)
                           for s in CLEAN_TRAIN}
                floors.append(noise(matched,z,masks))
        fits.append(fit)
        crosses.append(np.stack(cross,axis=1))
    return np.stack(floors,axis=1),np.array(fits),np.array(crosses)


def recalibrate():
    from p1_recal import calculate,gate
    from p1_run import sealed_step2
    require(int(os.environ["P1_CORES"])==16,"recal allocation")
    require((O/"manifest_43891206.json").is_file(), "run via step2 --recal")
    sealed_step2(O)
    raw = summary()
    original = json.loads((O/"G2_raw_43891206.json").read_text())["metrics"]["normalized_error"]
    require(all(abs(raw["normalized_error"][m]-original[m])<1e-6 for m in MODES[:3]),
            "43891206 raw mismatch")
    # The sealed moments already contain all 13 reference comparisons for every model.
    rows = np.stack([read(m,CHROMS)[0] for m in MODES],axis=1)
    with ProcessPoolExecutor(max_workers=12,mp_context=mp.get_context("spawn"),
                             initializer=init,initargs=(1,)) as pool:
        blocks = list(pool.map(recal_chromosome,CHROMS))
    floor,fit,cross = (np.stack(part) for part in zip(*blocks))
    report = calculate(*(a[:13]+a[13:] for a in (rows,floor,fit,cross)),MODES)
    save(O/"metrics.json",gate(raw,report))


def main():
    import sys
    node()
    require(sys.argv[1:]==["--recal"],"sealed folds only")
    init(1)
    recalibrate()


if __name__=="__main__":
    pt_cli(main)
