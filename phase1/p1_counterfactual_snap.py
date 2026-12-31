"""SN-only. Diagnostics retain the calibration floor even on exploratory runs."""
import os
THREAD_VARS = ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS",
               "NUMEXPR_NUM_THREADS","NUMBA_NUM_THREADS","BLIS_NUM_THREADS")


def single_thread():
    for name in THREAD_VARS:
        os.environ[name] = "1"


# Apply before importing numerical libraries and again in each forked worker.
if __name__=="__main__":
    single_thread()

import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
import h5py
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, binomtest
from p1_common import CFG, V3, OUT, CORE, PAIRS, SWAPS, CHROMS, FILES, save, node, require
from p1_geometry import shapley
sys.path.insert(0,str(V3))
import ebmg_gls_caller as eb
import locus_fdr as lf
from p1_common import CLEAN_TRAIN, TUNE, CAL, POOL, LOAD_KEYS, EXCL_11, artifact, digest
from p1_windows import WIDTHS, windows, Screen, meltron
import multiprocessing as mp
import boundary_strength_state as strength

D,O = OUT/"step1",OUT/"step3"
EVAL = ["J668","YY1"]
REAL = PAIRS+[("J668","YY1")]
KEYS = [(s,s,0) for s in POOL+EVAL]+[(a,b,r) for a,b in REAL for r in range(2)]
CHANNELS = ("baseline","total","residual")
SCRATCH = O/"scratch"
TREES,PARAMS = {},{}


def peak_schema(calls,item):
    calls = calls.copy()
    ix = calls["bin"].to_numpy(dtype=int)
    calls["summit"] = ix*4000
    a,b = [eb.boundary_strength_track(v)[0] for v in (item.is_a,item.is_b)]
    delta = b[ix]-a[ix]
    calls["delta_bs"] = delta
    keep = (np.sign(delta)==calls.caller_direction.to_numpy()) & (np.maximum(a[ix],b[ix])>=strength.TAU)
    return calls.loc[keep]


def score(key,ch,item,params,mode):
    z = eb.score_chromosome(item,params,gate_mode=mode)
    return project_scores(key,ch,item,z)


def project_scores(key,ch,item,z):
    calls = eb.peaks_of(ch,z)
    n = len(item.is_a)
    frame = eb.project_to_20kb(peak_schema(calls,item),{ch:n*4000})
    mask = np.logical_or.reduceat(z.evaluable,np.arange(0,n,5))
    values = np.full((len(mask),2),-np.inf)
    for r in frame.itertuples():
        values[r.start//20000,int(r.delta_bs>0)] = r.locus_score
    return lf.PairScores(str(key),{ch:mask},{ch:values})


def project(g,z,n):
    r = g["ref"][:]
    require(len(r)==len(z) and (r<n).all(), "invalid reference projection")
    ix = np.flatnonzero(r>=0)
    unique = np.bincount(r[ix],minlength=n)==1
    ix = ix[unique[r[ix]]]
    out = np.full((n,)+z.shape[1:],np.nan,dtype="f4")
    out[r[ix]] = z[ix]
    return out


def library(g,rep):
    a = g[rep]
    valid = a["valid"][:]
    require(valid.dtype.kind=="b" and valid.ndim==1 and a["coverage"].shape==valid.shape and
            a["ins"].shape==(len(valid),10), f"invalid tracks {a.name}")
    cov = np.where(valid,a["coverage"][:]*1e6/CFG["depth"],np.nan)
    ins = a["ins"][:]
    ins[~valid] = np.nan
    return ins,cov


def source(g,rep,n,own):
    a = g[rep]
    ins,cov = library(g,rep)
    require(a["counts"].ndim==2 and a["counts"].shape[0]==len(ins) and
            a["w"].shape==(len(ins),), f"invalid band {a.name}")
    ix = np.where(a["valid"][:],np.arange(len(ins)),-1)
    if own:
        ins,cov,ix = (project(g,z,n) for z in (ins,cov,ix))
        ix = np.nan_to_num(ix,nan=-1).astype(int)
    return ins,cov,(a["counts"][:],a["w"][:],ix)


def evidence(ch,oof,needed):
    data = {}
    n = len(oof["L128/ins"])
    for s in CFG["train"]:
        tracks = ["rep0","rep1","ins"]+["swap_"+(b if a==s else a) for a,b in SWAPS if s in (a,b)]
        require(oof[s+"/ej"].shape==(n,) and all(oof[s+"/"+t].shape==(n,10) for t in tracks),
                f"invalid M2 grid {ch}/{s}")
    require(all(oof[t].shape==(n,10) for t in ("wt_ins","ko_ins")), "invalid perturbation grid")
    # Paired prediction differences preserve cross-mark, cross-scale and local
    # covariance after the nonlinear forward operator. Never resample marks separately.
    donors = np.stack([oof[s+"/rep0"][:]-oof[s+"/rep1"][:] for s in CLEAN_TRAIN])
    centres = np.stack([oof[s+"/ins"][:] for s in CLEAN_TRAIN])
    sensitivities = np.stack([oof[s+"/ej"][:] for s in CLEAN_TRAIN])
    require(np.nanstd(donors)>0,"zero replicate prediction variance")
    rng = np.random.default_rng(CFG["seed"]+CHROMS.index(ch))
    for s in LOAD_KEYS+EVAL:
        # Advance the original chromosome RNG even for omitted cultivars.
        if s not in CFG["train"]:
            donor = rng.integers(len(donors),size=(n+127)//128).repeat(128)[:n]
        if s not in needed:
            continue
        with h5py.File(D/f"{s}.h5") as f:
            g = f[ch]
            if s not in CFG["train"]:
                noise = donors[donor,np.arange(n)]
                ej = sensitivities[donor,np.arange(n)]
                # For a within-cultivar null both replicates share a centre.
                # Keep excluded cultivars out of synthetic calibration inputs.
                mean = (oof[{"J668":"wt_ins","YY1":"ko_ins"}[s]][:] if s in EVAL
                        else centres[donor,np.arange(n)])
            for i in range(2):
                ref = source(g,f"ref{i}",n,False)
                require(len(ref[0])==n,"reference grid")
                own = source(g,f"own{i}",n,True) if s in CORE and s!="L128" else ref
                if s in CFG["train"]:
                    prediction = oof[f"{s}/rep{i}"][:]
                    ej = oof[s+"/ej"][:]
                else:
                    prediction = mean+(.5-i)*noise
                data[s,i] = ref,own,prediction,ej
    return data


def cache(ch,k,kind):
    return SCRATCH/f"{ch}_{k}_{kind}.npz"


def write_cache(path,**arrays):
    partial = path.with_suffix(".npz.part")
    with partial.open("wb") as stream:
        np.savez(stream,**arrays)
    partial.replace(path)


def stage_files(ch,stage):
    if stage=="scores":
        return [cache(ch,"all","scores")]
    ch,k = ch
    if stage=="windows":
        kinds = [kind for j in (0,1) for kind in [f"is{j}",*[f"{j}_{w}" for w in WIDTHS]]]
        return [cache(ch,k,"counts")]+[cache(ch,k,v) for v in kinds]
    kinds = {"knn0":["track0"],"knn1":["track1","track2"]}[stage]
    return [cache(ch,k,v) for v in kinds]


def marker(ch,stage):
    unit = ch if stage=="scores" else f"{ch[0]}_{ch[1]}"
    return SCRATCH/f"{unit}_{stage}.done.json"


def checkpoint(ch,stage,parents):
    paths = stage_files(ch,stage)
    save(marker(ch,stage),dict(parents=parents,files={p.name:artifact(p) for p in paths}))


def intact(task):
    ch,stage,parents = task
    receipt = marker(ch,stage)
    if not receipt.is_file() or receipt.is_symlink():
        return False
    try:
        record = json.loads(receipt.read_text())
        paths = stage_files(ch,stage)
        return (record["parents"]==parents and
                set(record["files"])=={p.name for p in paths} and
                all(record["files"][p.name]==artifact(p) for p in paths))
    except (OSError,ValueError,KeyError,TypeError):
        return False


def comparison_input(item,reference_only):
    ref,own,prediction,ej = item
    observed = ref if reference_only else own
    return ref,observed,observed[0]-prediction,ej


def prepare(task):
    (ch,k),parents = task
    a,b,r = KEYS[k]
    with h5py.File(OUT/f"step2/M2_{int(ch[1:])}.h5") as f:
        data = evidence(ch,f[ch],{a,b})
    counts = np.empty((2,len(WIDTHS)),dtype=np.int64)
    # All 21 nulls use sealed ref0/ref1. Real comparisons retain own-coordinate data.
    reference_only = a==b and a in CAL
    left = comparison_input(data[a,r],reference_only)
    right = comparison_input(data[b,1 if a==b else r],reference_only)
    ej = (left[3]+right[3])/2
    for j in (0,1):
        (x,c,u),(y,d,v) = left[j],right[j]
        cov = np.log2(1+(c+d)/2)
        cov -= np.nanmedian(cov)
        write_cache(cache(ch,k,f"is{j}"),a=x,b=y,c=cov,ra=left[2],rb=right[2])
        for iw,w in enumerate(WIDTHS):
            path = cache(ch,k,f"{j}_{w}")
            if j and u is left[0][2] and v is right[0][2]:
                with np.load(cache(ch,k,f"0_{w}")) as f:
                    rows = f["x"]
            else:
                rows = windows(u,v,ej,w)
            write_cache(path,x=rows)
            counts[j,iw] = int(np.isfinite(rows[:,5:]).any(1).sum())
    write_cache(cache(ch,k,"counts"),counts=counts)
    checkpoint((ch,k),"windows",parents)


def load_rows(ch,k,j,w):
    with np.load(cache(ch,k,f"{j}_{w}")) as f:
        return f["x"]


def background_skip(key):
    # All configured real pairs have at most one member in the clean pool.
    members = set(key[:2]).intersection(POOL)
    require(len(members)<=1, "ambiguous KNN exclusion")
    return POOL.index(members.pop()) if members else -1


def screen(task):
    ch,k,j,ntests = task
    without = background_skip(KEYS[k])
    regions = {w:TREES[without,w].select(load_rows(ch,k,j,w)) for w in WIDTHS}
    with np.load(cache(ch,k,f"is{j}")) as f:
        for channel,x,y in ([(0,"a","b")] if not j else [(1,"a","b"),(2,"ra","rb")]):
            a,b = f[x],f[y]
            m = meltron(a,b,regions,ntests)
            write_cache(cache(ch,k,f"track{channel}"),a=a,b=b,c=f["c"],m=m)


def screen_shard(task):
    (ch,k),j,counts,parents = task
    screen((ch,k,j,dict(zip(WIDTHS,counts))))
    checkpoint((ch,k),f"knn{j}",parents)


def shards(lengths):
    return [(ch,k) for ch in sorted(CHROMS,key=lengths.__getitem__,reverse=True)
            for k in range(len(KEYS))]


def stage_digest(units,stage):
    import hashlib
    # Fixed-length hashes in fixed order, independent of completion order.
    return hashlib.sha256("".join(digest(marker(u,stage)) for u in units).encode()).hexdigest()


def track(ch,k,j):
    with np.load(cache(ch,k,f"track{j}")) as f:
        return eb.ChromInput(f["a"],f["b"],f["c"],f["m"])


def chromosome(task):
    ch,parents = task
    result = {}
    for j,channel in enumerate(CHANNELS):
        for label,mode in [(channel,"ebmg")]+([] if j else [("1d","1d_only")]):
            scores,dense = {},{}
            for k,key in enumerate(KEYS):
                t = track(ch,k,j)
                skip = key[0] if key[0]==key[1] and key[0] in TUNE else None
                params = PARAMS[j,skip]
                z = eb.score_chromosome(t,params,gate_mode=mode)
                scores[key] = project_scores(key,ch,t,z)
                if key[0]==key[1] and key[0] in CAL:
                    v = np.where(z.evaluable,z.score.max(axis=1),np.nan)
                    dense[key] = np.fmax.reduceat(v,np.arange(0,len(v),5))
            result[label+"_units"] = np.stack([scores[key].units[ch] for key in KEYS])
            result[label+"_scores"] = np.stack([scores[key].scores[ch] for key in KEYS])
            result[label+"_dense"] = np.stack([dense[s,s,0] for s in CAL])
    write_cache(cache(ch,"all","scores"),**result)
    checkpoint(ch,"scores",parents)


def read_scores(ch):
    result = {}
    with np.load(cache(ch,"all","scores"),allow_pickle=False) as f:
        for label in (*CHANNELS,"1d"):
            units,scores,dense = (f[label+"_"+name] for name in ("units","scores","dense"))
            pairs = {key:lf.PairScores(str(key),{ch:units[k]},{ch:scores[k]})
                     for k,key in enumerate(KEYS)}
            result[label] = pairs,{(s,s,0):dense[i] for i,s in enumerate(CAL)}
    return result


def pipeline():
    workers = int(os.environ["P1_CORES"])
    require(0<workers<=32,"step3 core budget")
    def executor():
        return ProcessPoolExecutor(max_workers=workers,mp_context=mp.get_context("fork"),
                                   initializer=single_thread)

    with FILES["fai"].open() as f:
        units = shards({row[0].removeprefix("HC04_"):int(row[1]) for row in map(str.split,f)})

    def pending(stage,parents,items):
        if os.getenv("P1_RESUME")!="1":
            return items
        with executor() as pool:
            ok = list(pool.map(intact,[(unit,stage,parents) for unit in items]))
        return [unit for unit,done in zip(items,ok) if not done]

    lineage = [digest(O/"start.json")]
    todo = pending("windows",lineage,units)
    if todo:
        with executor() as pool:
            list(pool.map(prepare,[(unit,lineage) for unit in todo]))
    windows_parent = lineage+[stage_digest(units,"windows")]
    counts = np.zeros((2,len(KEYS),len(WIDTHS)),dtype=np.int64)
    for ch,k in units:
        with np.load(cache(ch,k,"counts")) as stored:
            counts[:,k] += stored["counts"]
    for j in (0,1):
        todo = pending(f"knn{j}",windows_parent,units)
        if not todo:
            continue
        # Only build the exclusions still needed. Fork after closing all input files.
        skips = sorted({background_skip(KEYS[k]) for ch,k in todo})
        for w in WIDTHS:
            blocks = [np.concatenate([load_rows(ch,k,j,w) for ch in CHROMS]) for k in range(len(POOL))]
            for skip in skips:
                TREES[skip,w] = Screen(np.concatenate([x for i,x in enumerate(blocks) if i!=skip]),j)
            del blocks
        with executor() as pool:
            list(pool.map(screen_shard,[((ch,k),j,counts[j,k].tolist(),windows_parent) for ch,k in todo]))
        TREES.clear()
    scores_parent = windows_parent+[stage_digest(units,stage) for stage in ("knn0","knn1")]
    todo = pending("scores",scores_parent,CHROMS)
    if todo:
        for j in range(3):
            tuning = {s:{ch:track(ch,POOL.index(s),j) for ch in CHROMS} for s in TUNE}
            # A tuning cultivar now doubles as a null. Fit its own score on the other three.
            for skip in [None]+TUNE:
                PARAMS[j,skip],_ = eb.fit_null_params({s:v for s,v in tuning.items() if s!=skip})
            del tuning
        with executor() as pool:
            list(pool.map(chromosome,[(ch,scores_parent) for ch in todo]))
    return {ch:read_scores(ch) for ch in CHROMS}


def panel(parts,channels,calibration=CAL):
    """Max over two channels BEFORE null calibration. Common evaluable support."""
    pairs,dense = {},[]
    for k in KEYS:
        scores,units = {},{}
        for ch,p in parts.items():
            z = [p[c][0][k] for c in channels]
            units[ch] = np.logical_and.reduce([q.units[ch] for q in z])
            scores[ch] = np.maximum.reduce([q.scores[ch] for q in z])
            scores[ch][~units[ch]] = -np.inf
        pairs[k] = lf.PairScores(str(k),units,scores)
        require(pairs[k].n_bins>0,"empty query")
        if k[0]==k[1] and k[0] in calibration:
            dense.append(pd.concat([pd.DataFrame(dict(chrom=ch,start=np.arange(len(v))*20000,
                                                      locus_score=v))
                                    for ch,p in parts.items()
                                    for v in [np.maximum.reduce([p[c][1][k] for c in channels])]]))
    return pairs,dense


def pseudo_rates(nulls,method):
    """Ordered leave-two-out. Count rejections without materializing 650 pandas tables."""
    from itertools import permutations
    def flat(values):
        return np.concatenate([values[c] for c in CHROMS])
    masks = [flat(q.units) for q in nulls]
    n = sum(2*q.n_bins for q in nulls)
    folds = []
    for dilate in (False,True):
        scores = [flat(lf._dilated(q) if dilate else q.scores) for q in nulls]
        tails = [np.sort(v[m][lf._called(v[m])]) for v,m in zip(scores,masks)]
        pool = np.sort(np.concatenate(tails))
        folds.append([(v,t,lf._at_least(pool,v)-lf._at_least(t,v)) for v,t in zip(scores,tails)])
    hits,units = [],0
    for a,b in permutations(range(len(nulls)),2):
        both = masks[a]&masks[b]
        denom = 1+n-2*(nulls[a].n_bins+nulls[b].n_bins)
        p = []
        for fold,i,j in ((folds[0],a,b),(folds[1],b,a)):
            v,_,count = fold[i]
            tail = count-lf._at_least(fold[j][1],v)
            p.append(np.where(lf._called(v),(1+tail)/denom,1.)[both].ravel())
        units += len(p[0])
        if method=="adafilter":
            near = np.minimum(*p)<=.05
            q = lf.adafilter_qvalues(p[0][near],p[1][near])
        else:
            q = lf.bh_qvalues(np.maximum(*p))
        hits.append(int((q<=.05).sum()))
    require(units>0,"no joint pseudo-null support")
    return float(np.mean(np.asarray(hits)>0)),sum(hits)/units


def empirical_null_gate(fp, null_bins, alpha=0.05):
    """Finite-sample null gate with pair and locus diagnostics."""
    B = len(null_bins)
    vals = np.asarray(fp[:B], dtype=float)
    false_pairs = int(np.sum(vals > 0))
    pair_fwer = float(np.mean(vals > 0)) if B else 1.0
    binom_p = float(binomtest(false_pairs, B, p=alpha, alternative="greater").pvalue) if B else 0.0
    total_units = int(2 * sum(int(x) for x in null_bins))
    locus_fpr = float(np.sum(vals) / max(1, total_units))
    return dict(emp_loo_false_pairs=false_pairs, emp_loo_pair_fwer=pair_fwer,
                emp_loo_binom_p=binom_p, emp_loo_locus_fpr=locus_fpr,
                total_evaluable_units=total_units,
                null_ok=bool(pair_fwer <= 0.10 and binom_p >= 0.05 and locus_fpr <= 0.005))


def benchmark(parts,channels,label,calibration=CAL):
    pairs,dense = panel(parts,channels,calibration)
    require(calibration==POOL and len(set(calibration))==21 and set(calibration).isdisjoint(EXCL_11),"calibration")
    nulls = [pairs[s,s,0] for s in calibration]
    loo = lf.loo_calibration_check(nulls)
    rho = lf.compute_cross_pair_bin_corr(dense,column=lf.EBMG_SCORE)["rho"]
    pseudo = lf.pseudo_two_fold_null_check(nulls)["f_pseudo"]
    method,reasons = lf.choose_method(rho,pseudo)
    test = lf.two_fold_adafilter_fdr if method=="adafilter" else lf.two_fold_conservative_fdr
    ns = sum(x.n_bins for x in nulls)
    floor = max(lf.floor_q(x.n_bins,2*(ns-x.n_bins)) for x in nulls)
    evaluation = nulls+[pairs[s,s,0] for s in EVAL]
    fp = [int(lf.single_fold_locus_fdr(q,[u for u in nulls if u is not q]).confirmed.sum())
          for q in evaluation]
    rates = [x/(2*q.n_bins) for x,q in zip(fp,evaluation)]
    selected_pseudo,false_rate = pseudo_rates(nulls,method)
    if method=="adafilter":
        require(abs(selected_pseudo-pseudo)<1e-12,"v3 pseudo-null mismatch")
    stats = dict(loo=loo,worst_floor=floor,single_locus_floor_q=floor,two_locus_bh_floor_q=max(lf.floor_q(x.n_bins,2*(ns-x.n_bins)) for x in nulls)/2,n_calibration=len(nulls),min_required=21,
                 method=method,reasons=reasons,rho=rho,
                 ada_pseudo=pseudo,eval_pseudo=selected_pseudo,false_calls=fp,
                 fpr=max(rates),any_false=float(np.mean(np.array(fp)>0)))
    gate = empirical_null_gate(fp, [q.n_bins for q in nulls])
    stats.update(gate)
    stats["emp_loo_fpr"] = stats["emp_loo_pair_fwer"]
    stats["null_ok"] = bool(loo["status"]=="pass" and gate["null_ok"])
    calls = {}
    tested = 0
    for a,b in REAL:
        reference = [q for s,q in zip(calibration,nulls) if s not in (a,b)]
        frame = test(pairs[a,b,0],pairs[a,b,1],reference)
        require(len(reference)>=20,"query reference count")
        require(frame.attrs["M_c"]>0,"no common tests")
        frame.to_csv(O/f"{label}_{a}_{b}.tsv",sep="\t",index=False)
        calls[a,b] = frame[frame.confirmed]
        tested += 2*frame.attrs["M_c"]
    stats["loci"] = sum(int(d.locus_id.nunique()) for d in calls.values())
    # Estimate false confirmed directional units at the actual query exposure.
    discoveries = sum(len(d) for d in calls.values())
    fdp = min(1.,false_rate*tested/max(1,discoveries)) if discoveries else 0.
    stats.update(confirmed_units=discoveries,tested_units=tested,
                 pseudo_unit_rate=false_rate,empirical_fdp=fdp)
    stats["null_ok"] = bool(stats["null_ok"] and fdp<=.05)
    save(O/f"{label}_null.json",stats)
    return stats,calls


def enrichment(base,pan):
    genes = json.loads((D/"genes.json").read_text())
    from p1_common import expression_means
    with FILES["tpm"].open() as f:
        expr = expression_means(csv.DictReader(f,delimiter="\t"),CFG["train"])
    report = {}
    for a,b in REAL:
        yy = a=="J668"
        targets = [(ch,pos//5,d if yy else np.log2((expr[b][g]+1)/(expr[a][g]+1)))
                   for g,(ch,pos,d) in genes.items() if ch in CHROMS and
                   (yy or g in expr[a] and g in expr[b])]
        require(len(targets)>431,"gene ID mismatch")
        def locations(df):
            return {(r.chrom,r.start//20000) for r in df.itertuples()}
        old,new = locations(base[a,b]),locations(pan[a,b])
        for label,selected in (("v3",old),("pan",new),("added",new-old)):
            near = np.array([(c,i) in selected for c,i,_ in targets])
            effect = np.array([d for _,_,d in targets])
            for tag,hit in (("DE",abs(effect)>=1),("up",effect>=1),("down",effect<=-1)):
                n,k,t = int(near.sum()),int((near&hit).sum()),int(hit.sum())
                p = fisher_exact([[k,n-k],[t-k,len(hit)-t-n+k]],alternative="greater")[1]
                report[f"{a}_{b}_{label}_{tag}"] = dict(n=n,k=k,DE=t,N=len(hit),
                   fold=k*len(hit)/max(n*t,1),p=float(p))
    save(O/"enrichment.json",report)
    return any(v["p"]<.05 and v["fold"]>1 for k,v in report.items() if k.endswith("_added_DE"))


def attribution(calls):
    events = json.loads((D/"events.json").read_text())
    verified = json.loads((D/"sv_verified.json").read_text())
    agreements,signs = [],[]
    seen = set()
    confusion = np.zeros((4,4),int)
    with (O/"attribution.tsv").open("w") as handle:
        writer = csv.writer(handle,delimiter="\t")
        writer.writerow("chrom bin4k A B rep event map seq epi emerg observed".split())
        for ch in CHROMS:
            with h5py.File(OUT/f"step2/M2_{int(ch[1:])}.h5") as f:
                g = f[ch]
                data = {}
                for s in CFG["train"]:
                    with h5py.File(D/f"{s}.h5") as pack:
                        z = pack[ch]
                        reps = []
                        for r in range(1 if s in CFG["merged"] else 2):
                            ref = library(z,f"ref{r}")
                            own = library(z,f"own{r}")
                            ref_is = ref[0]
                            if s in CFG["merged"]:
                                ref_is = (ref_is+library(z,"ref1")[0])/2
                            reps.append((ref_is,project(z,own[0],len(ref_is))))
                        data[s] = reps
                for a,b in SWAPS:
                    sig = {r.start//4000+2 for r in calls.get((a,b),pd.DataFrame()).itertuples()
                           if r.chrom==ch}
                    loci = [(i,key) for key,(c,i,geno) in events.items()
                            if c[-3:]==ch and {geno.get(a),geno.get(b)}=={"1","0"}]
                    loci += [(i,key) for key,(c,i,geno) in verified.items()
                             if key not in events and c==ch and {geno.get(a),geno.get(b)}=={"1","0"}]
                    loci += [(i,"called") for i in sorted(sig)]
                    aa,ab,ba,bb = [g[k][:].astype(float) for k in
                        (a+"/ins",a+"/swap_"+b,b+"/swap_"+a,b+"/ins")]
                    labels = {}
                    for rep,(u,v) in enumerate(zip(data[a],data[b])):
                        dr,do = u[0].astype(float)-v[0],u[1].astype(float)-v[1]
                        terms = shapley(dr,do,aa,ab,ba,bb)
                        ok = np.isfinite(terms).all(0)
                        require(ok.any() and np.max(abs(terms.sum(0)[ok]-dr[ok]))<1e-6,"identity")
                        for i,key in loci:
                            sl = slice(max(0,i-5),i+6)
                            valid = ok[sl]
                            if not valid.any():
                                continue
                            val = terms[:,sl][:,valid].mean(1)
                            writer.writerow([ch,i,a,b,rep,key,*val,dr[sl][valid].mean()])
                            if key=="called":
                                labels.setdefault(i,[]).append(int(abs(val).argmax()))
                            else:
                                if key in events:
                                    seen.add(key)
                                if rep==0 and key in verified and len(data[a])==len(data[b])==2:
                                    # Independent replicate, same A minus B and ref minus own.
                                    x,y = data[a][1],data[b][1]
                                    empirical = (x[0][sl]-x[1][sl])-(y[0][sl]-y[1][sl])
                                    common = valid & np.isfinite(empirical)
                                    if common.any():
                                        product = terms[0,sl][common].mean()*empirical[common].mean()
                                        if product!=0:
                                            signs.append(int(product>0))
                    for pair in labels.values():
                        if len(pair)==2:
                            agreements.append(int(pair[0]==pair[1]))
                            confusion[tuple(pair)] += 1
    rate = lambda x:float(np.mean(x)) if x else None
    report = dict(eligible=len(events),evaluated=len(seen),dual_IS=rate(signs),
                  replicate=rate(agreements),n_calls=len(agreements),
                  dual_IS_n=len(signs),confusion=confusion.tolist(),
                  ambiguous=[i for i,row in enumerate(confusion) if row.sum() and row[i]/row.sum()<.70])
    save(O/"shapley.json",report)
    return report


if __name__=="__main__":
    node()
    parts = pipeline()
    base,b = benchmark(parts,["baseline"],"v3",CAL)
    one,_ = benchmark(parts,["1d"],"v3_1d",CAL)
    pan,p = benchmark(parts,["total","residual"],"pan",CAL)
    enriched = enrichment(b,p)
    attribution_report = attribution(p)
    a = attribution_report
    ok = (pan["null_ok"] and pan["loci"]>=1.15*base["loci"] and pan["loci"]>0
          and enriched and (a["dual_IS"] or 0)>=.85 and (a["replicate"] or 0)>=.80 and a["evaluated"]==267)
    save(O/"snap.json",{"pass":bool(ok),"baseline":base,"v3_1d":one,"pan":pan,"added_DE":enriched,
                        "attribution":a,"label":"drop10_h1410","clean_calibration_21":CAL})
