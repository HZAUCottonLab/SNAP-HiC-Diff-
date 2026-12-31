"""Torch trains only on the measured subset. SN evaluates held-out predictions."""
import gzip
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
import os
import json
import sys
import h5py
import numpy as np
from p1_common import OUT, CFG, PAN, CHROMS, G, pt_cli, node, save, require, seal, reusable

S = CFG["train"]
D,O = OUT/"step1",OUT/"step3"


def conformal(p,y,alpha=.1):
    scores = 1-p[np.arange(len(y)),y]
    k = int(np.ceil((len(y)+1)*(1-alpha)))
    return 1. if k>len(y) else float(np.partition(scores,k-1)[k-1])


def kinship():
    sites = []
    samples = None
    for ch in CHROMS:
        with gzip.open(PAN/f"SNP/result/imputed/HC04_{ch}_impute.vcf.gz","rt") as f:
            header = next(line for line in f if line.startswith("#CHROM")).split()
            require(header[:9]=="#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split()
                    and len(set(header[9:]))==len(header)-9 and
                    set(S)-{"L128"}<=set(header[9:]),f"bad VCF header {ch}")
            if samples is None:
                samples = header[9:]
            require(samples==header[9:],f"VCF sample order changed {ch}")
            # The imputed HC04 VCF can omit its reference (Stage 0 convention).
            indices = [None if s=="L128" and s not in header else header.index(s) for s in S]
            for i,line in enumerate(f):
                if i%100:
                    continue
                fields = line.rstrip().split("\t")
                require(len(fields)==len(header) and fields[0][-3:]==ch,"VCF alignment")
                if len(fields[3])!=1 or len(fields[4])!=1 or fields[8].split(":")[0]!="GT":
                    continue
                gt = ["0/0" if j is None else fields[j].split(":")[0].replace("|","/") for j in indices]
                gt = [g+"/"+g if g in ("0","1") else g for g in gt]
                if all(g in ("0/0","0/1","1/0","1/1") for g in gt):
                    sites.append([g.count("1") for g in gt])
    z = np.asarray(sites,float)
    require(len(z)>=100,"insufficient SNPs")
    z = (z-z.mean(1,keepdims=True))/z.std(1,keepdims=True).clip(.1)
    val,vec = np.linalg.eigh(z.T@z/len(z))
    pc = vec[:,-3:][:,::-1]*val[-3:][::-1].clip(0)**.5
    pc *= np.sign(pc[abs(pc).argmax(0),np.arange(3)])
    order = pc[:,0].argsort()
    return pc,[order[[i,(i+5)%14,(i+10)%14]].tolist() for i in range(14)]


def records(s,jumps):
    features,marks,hmm,loc = [],[],[],[]
    with h5py.File(D/f"{s}.h5") as f:
        for j,ch in enumerate(CHROMS):
            g = f[ch]
            reps = [g[r] for r in ("ref0","ref1") if r in g]
            ins = np.mean([t["ins"][:] for t in reps],0)
            valid = np.logical_and.reduce([t["valid"][:] for t in reps])
            r = g["ref"][:]
            g_sv = g["sv"][:]
            require(len(reps)==2 and ins.shape==(len(valid),10) and len(ins)>1 and
                    g["x"].shape[0]==len(r) and g["ref_epi"].shape==(len(ins),7) and
                    g["hmm"].shape==(len(ins),) and (r<len(ins)).all(),f"inverse grid {s}/{ch}")
            ok = (r>=0)&g["mask"][:]
            ix = np.flatnonzero(ok)
            unique = np.bincount(r[ix],minlength=len(ins))==1
            ix = ix[unique[r[ix]] & valid[r[ix]] & np.isfinite(ins[r[ix]]).all(1)]
            k = r[ix]
            seq = g["x"][:,:G]
            delta = np.gradient(ins,axis=0)
            a = np.column_stack((seq[ix],ins[k],np.nan_to_num(delta[k])))
            features.append(a)
            marks.append(g["ref_epi"][:,:3][k])
            hmm.append(g["hmm"][:][k])
            loc.append(np.column_stack((np.full(len(k),j),k)))
            # Only one scalar per gap, based on flanking reference Hi-C.
            # No class probabilities or lifted mark values inside a gap.
            starts = np.flatnonzero(np.diff(np.r_[0,~ok,0])==1)
            ends = np.flatnonzero(np.diff(np.r_[0,~ok,0])==-1)
            gap = []
            for left,right in zip(starts,ends):
                if left>0 and right<len(r) and g_sv[left:right].any():
                    l,h = r[left-1],r[right]
                    if valid[l] and valid[h]:
                        gap.append((left,right,float(ins[h].mean()-ins[l].mean())))
            jumps.create_dataset(ch,data=np.asarray(gap).reshape(-1,3))
    x,e,h,l = map(np.concatenate,(features,marks,hmm,loc))
    require(len(x)>0 and np.isfinite(x).all() and np.isfinite(e).all() and
            (h<=6).all(), f"invalid inverse input {s}")
    return x.astype("f4"),e,h,l


def labels(data,fit):
    # All thresholds pooled across fitting cultivars, excluding calibration and test.
    e = np.concatenate([data[i][1] for i in fit])
    cuts = np.array([np.quantile(e[:,j],q) for j,q in enumerate((.7,.7,.8))])
    def label(row):
        x,m,h,l = row
        high = m>cuts
        y = np.where(high[:,0]&high[:,1],0,np.where(high[:,2],1,2))
        return x,y,h,l
    return list(map(label,data)),cuts


def classifier(data,train,seed):
    import torch
    from torch import nn
    rng = np.random.default_rng(seed)
    torch.manual_seed(seed)
    x,y = [],[]
    for i in train:
        a,b = data[i][:2]
        ix = rng.choice(len(a),min(len(a),32000),replace=False)
        x.append(a[ix])
        y.append(b[ix])
    x,y = map(torch.from_numpy,(np.concatenate(x),np.concatenate(y)))
    mu,sd = x.mean(0),x.std(0).clamp_min(.01)
    x = (x-mu)/sd
    net = nn.Sequential(nn.Linear(x.shape[1],96),nn.SiLU(),nn.Linear(96,48),nn.SiLU(),nn.Linear(48,3))
    opt = torch.optim.AdamW(net.parameters(),lr=.003)
    for _ in range(12):
        for ix in torch.randperm(len(x)).split(2048):
            logits = net(x[ix])
            loss = nn.functional.cross_entropy(logits,y[ix])
            loss += .1*(logits.softmax(1)-nn.functional.one_hot(y[ix],3)).square().mean()
            opt.zero_grad()
            loss.backward()
            opt.step()

    @torch.no_grad()
    def predict(i):
        return torch.cat([net((z-mu)/sd).softmax(1) for z in
                          torch.from_numpy(data[i][0]).split(32768)]).numpy()
    return predict,np.bincount(y.numpy(),minlength=3)/len(y)


def quantities(p,x):
    # Phase proportions and active-minus-silent mean insulation contrast.
    h = x[:,G:G+10].mean(1)
    conditional = (h@p)/p.sum(0).clip(1e-8)
    return np.r_[p.mean(0),conditional[0]-conditional[2]]


def single_thread():
    import torch
    torch.set_num_threads(1)


def decode():
    global DATA
    import torch
    single_thread()
    torch.set_num_interop_threads(1)
    torch.use_deterministic_algorithms(True)
    pc,folds = kinship()
    save(O/"folds.json",dict(pc=pc.tolist(),held=folds,samples=S,absent_L128="0/0"))
    with h5py.File(O/"jumps.h5.part","w") as f:
        DATA = [records(s,f.create_group(s)) for s in S]
    os.replace(O/"jumps.h5.part",O/"jumps.h5")
    # All parent HDF5 contexts are closed. Share read-only features by COW.
    with ProcessPoolExecutor(max_workers=14,mp_context=mp.get_context("fork"),
                             initializer=single_thread) as pool:
        list(pool.map(decode_fold,enumerate(folds)))


def decode_fold(task):
    fold,test = task
    data = DATA
    path = O/f"decode_{fold}.h5"
    if reusable(path):
        return
    seed = CFG["seed"]+fold*10
    train = sorted(set(range(14))-set(test))
    np.random.default_rng(seed).shuffle(train)
    sums = {i:np.zeros((len(data[i][0]),3)) for i in test}
    votes = {i:np.zeros_like(sums[i]) for i in test}
    priors,coverage = [],[]
    part = path.with_suffix(".h5.part")
    with h5py.File(part,"w") as out:
        truth,pred = np.zeros((14,4)),np.zeros((14,4))
        for j,valid in enumerate(np.array_split(train,6)):
            fit = sorted(set(train)-set(valid))
            labelled,cuts = labels(data,fit)
            model,prior = classifier(labelled,fit,seed+j)
            priors.append(prior)
            control = []
            for i in valid:
                p = model(i)
                x,y = labelled[i][:2]
                pred[i] = quantities(p,x)
                control.append(p)
            q = conformal(np.concatenate(control),np.concatenate([labelled[i][1] for i in valid]))
            out[f"split_{j}"] = np.r_[cuts,q]
            for i in test:
                p = model(i)
                sets = (1-p)<=q
                y = labelled[i][1]
                coverage.append([sets[np.arange(len(y)),y].sum(),len(y)])
                sums[i] += p
                votes[i] += sets
        out["split_coverage"] = coverage
        outer,cuts = labels(data,train)
        out["outer_cuts"] = cuts
        # A common target definition for all 14 cultivar summaries in this fold.
        for i,(features,target,_,_) in enumerate(outer):
            truth[i] = quantities(np.eye(3)[target],features)
        for i in test:
            x,y,h,loc = outer[i]
            p = sums[i]/6
            # Conservative union. Report both split and deployed set coverage.
            sets = votes[i]>0
            prior = np.mean(priors,0)
            ig = (p*np.log(p.clip(1e-10)/prior.clip(1e-10))).sum(1)
            state = np.where((sets.sum(1)==1)&(ig>=.1),sets.argmax(1),-1)
            group = out.create_group(S[i])
            for name,v in dict(prob=p,label=y,hmm=h,index=loc,state=state,
                               prediction_set=sets,ig=ig).items():
                group.create_dataset(name,data=v,compression="lzf")
            pred[i] = quantities(p,x)
        out["truth"],out["estimate"] = truth,pred
    os.replace(part,path)
    seal(path)


def weighted_mean_var(v,w):
    w = np.asarray(w,float)/np.sum(w)
    ess = float(1/(w@w))
    require(ess>1,"insufficient effective sample")
    avg = w@v
    return avg,w@((v-avg)**2)/(ess-1),ess


def cross_ppi(y,p,population,w):
    ipw,vi,n = weighted_mean_var(y,w)
    correction,vc,_ = weighted_mean_var(y-p,w)
    mean,vf,N = weighted_mean_var(population,np.ones(len(population)))
    require(N>n,"population ESS")
    return dict(ESS=n,ESS_N=N,ipw=ipw.tolist(),ppi=(mean+correction).tolist(),
                var_ipw=vi.tolist(),var_ppi=(vf+vc).tolist(),rectifier_var=vc.tolist())


def hajek(pc,test,y,p):
    from sklearn.linear_model import LogisticRegression
    measured = ~np.isin(np.arange(len(pc)),test)
    pi = LogisticRegression(C=1.,solver="lbfgs").fit(pc,measured).predict_proba(pc)[measured,1]
    result = cross_ppi(y[measured],p[measured],p,1/pi)
    result["truth"] = y.mean(0).tolist()
    return result


def evaluate():
    from sklearn.metrics import roc_auc_score
    from scipy.stats import t
    design = json.loads((O/"folds.json").read_text())
    require(design["samples"]==S and len(S)==14 and len(design["held"])==14 and
            all(len(set(t))==len(t)==3 and set(t)<=set(range(14)) for t in design["held"]),
            "invalid inverse cohort")
    rows,estimates = {},[]
    cover = np.zeros(2)
    for fold,test in enumerate(design["held"]):
        with h5py.File(O/f"decode_{fold}.h5") as f:
            estimates.append(hajek(np.asarray(design["pc"]),test,f["truth"][:],f["estimate"][:]))
            cover += f["split_coverage"][:].sum(0)
            for i in test:
                g = f[S[i]]
                y,p = g["label"][:],g["prob"][:]
                sets = g["prediction_set"][:]
                table = np.zeros((3,7),int)
                np.add.at(table,(y,g["hmm"][:]),1)
                rows[f"{fold}_{S[i]}"] = dict(auc=[float(roc_auc_score(y==j,p[:,j]))
                    if 0<(y==j).sum()<len(y) else None for j in range(3)],
                    hmm=table.tolist(),abstain=float((g["state"][:]<0).mean()),
                    coverage=float(sets[np.arange(len(y)),y].mean()),n=len(y))
    require(len(rows)==42 and all(sum(i in t for t in design["held"])==3 for i in range(14)),"incomplete inverse OOF")
    def values(k):
        return np.stack([r[k] for r in estimates])
    columns = zip(*(r["auc"] for r in rows.values()))
    auc = [None if None in col else float(np.mean(col)) for col in columns]
    coverage = float(np.average([r["coverage"] for r in rows.values()],
                                weights=[r["n"] for r in rows.values()]))
    m5 = values("var_ppi").mean(0)/values("var_ipw").mean(0).clip(1e-16)
    error = values("ppi")-values("truth")
    bias = error.mean(0)
    radius = t.ppf(.975,13)*error.std(0,ddof=1)/np.sqrt(14)
    ok = (cover[0]/cover[1]>=.9 and coverage>=.9 and None not in auc[:2] and auc[0]>=.80 and auc[1]>=.72 and max(m5[:3])<=.90
          and (abs(bias)<=radius).all())
    report = dict(split_coverage=cover[0]/cover[1],population="14 overlapping OOF, 11 measured; descriptive",coverage=coverage,auc=auc,M5=m5.tolist(),by_sample=rows,folds=estimates,
                  bias=bias.tolist(),descriptive_95_halfwidth=radius.tolist(),
                  estimands=["active","poised","silent","active_minus_silent_IS"],
                  fallback=None if ok else "active vs other + abstain; no PRC2 transfer")
    save(O/"inverse.json",report)
    snap = json.loads((O/"snap.json").read_text())
    save(O/"metrics.json",{"pass":bool(ok and snap["pass"]),"snap":snap,"inverse":report})


def main():
    node()
    {"decode":decode,"evaluate":evaluate}[sys.argv[1]]()


if __name__=="__main__":
    if sys.argv[1:]==["decode"]:
        pt_cli(main)
    else:
        main()
