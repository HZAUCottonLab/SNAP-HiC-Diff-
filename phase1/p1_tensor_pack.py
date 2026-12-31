"""Compute-node packer. Separate small chromosome arrays from integer contact bands."""
import csv
import json
import re
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache

import h5py
import numpy as np
import pyBigWig
from scipy.ndimage import distance_transform_edt
from p1_common import (CHROMS, CFG, G, MARKS, FILES, OUT, cools, paths, paf,
                       POOL, PACK_KEYS, TUNE, CAL, SPLIT, pool_cool, node, require, reusable, seal, save, stamp)
from p1_geometry import B, BAND, frozen, lift, tracks, expected

D = OUT/"step1"


def put(group, **data):
    for key,value in data.items():
        a = np.asarray(value)
        if a.dtype.kind == "f":
            a = a.astype("f4")
        group.create_dataset(key,data=a,compression="lzf",shuffle=True)


def bigwig(path,ch,length):
    with pyBigWig.open(str(path)) as f:
        name = "HC04_"+ch
        require(f.chroms(name) == length, str(path))
        n = length//B
        vals = f.stats(name,0,n*B,type="mean",nBins=n,exact=True,numpy=True)
        if length % B:
            vals = np.r_[vals,f.stats(name,n*B,length,exact=True,numpy=True)]
    require(not np.isinf(vals).any() and np.isfinite(vals).any(), str(path))
    return np.arcsinh(np.nan_to_num(vals.astype(float)))


def reference():
    """External anchors and RNA labels stay outside the training feature matrix."""
    lengths = assembly_sizes("L128")
    anchors = {c: np.zeros((lengths[c]+B-1)//B,bool) for c in CHROMS}
    for row in FILES["dap"].open():
        ch,a,b,*_ = row.split()
        anchors[ch[-3:]][int(a)//B:(int(b)-1)//B+1] = True
    deg = {k:set(FILES[k].read_text().split()) for k in ("Up_geneid","Down_geneid")}
    require(deg["Up_geneid"] | deg["Down_geneid"] ==
            {r.split()[0] for r in FILES["DEG_promoter_gene"].open()}, "DEG sets")
    genes = {}
    for row in FILES["gene"].open():
        fields = row.rstrip().split("\t")
        if len(fields) == 9 and fields[2] == "gene":
            gene = fields[8].split(";")[0].split("=")[1]
            pos = int(fields[3 if fields[6]=="+" else 4])-1
            genes[gene] = [fields[0][-3:],pos//B,int(gene in deg["Up_geneid"])-int(gene in deg["Down_geneid"])]
    require(sum(abs(g[2]) for g in genes.values()) == 431, "DEG TSS alignment")
    save(D/"genes.json",genes)
    events,verified = {},{}
    with FILES["clusters"].open() as f:
        reader = csv.DictReader(f,delimiter="\t")
        label = reader.fieldnames[-1]
        samples = label.split(":")[1].split(",")
        for r in reader:
            geno = {s:g for s,g in zip(samples,r[label]) if s.startswith("L")}
            if (r["eligible"]=="1" and abs(float(r["length"]))>=1000 and
                    float(r["flank_paf_cov"])>=.98 and float(r["flank_multi_cov_frac"])<=.01):
                verified[r["cluster"]] = [r["chrom_L128"][-3:],int(r["start"])//B,geno]
            if (r["eligible"]=="1" and r["te_class"]=="TE" and
                    min(list(geno.values()).count(v) for v in "01") >= 4):
                events[r["cluster"]] = [r["chrom_L128"],int(r["start"])//B,geno]
    require(len(events)==267, f"stage0 TE cohort {len(events)}")
    require(verified,"no PAF-verified structural variants")
    save(D/"sv_verified.json",verified)
    save(D/"events.json",events)
    with h5py.File(D/"anchors.h5","w") as out:
        for ch in CHROMS:
            ips = np.stack([bigwig(FILES[k],ch,lengths[ch]) for k in ("ip1","ip2")],1)
            put(out.create_group(ch),ip=ips,dap=anchors[ch] & (ips.min(1)>0))


def annotations(s, sizes):
    data = {ch:np.zeros(((n+B-1)//B,G),np.float32) for ch,n in sizes.items()}
    lib = dict(line[1:].strip().split()[0].split("#",1) for line in FILES["te_lib"].open()
               if line.startswith(">") and "#" in line.split()[0])
    for kind in ("te","intact"):
        for line in paths(s)[kind].open():
            if line.startswith("#") or not line.strip():
                continue
            r = line.rstrip().split("\t")
            ch = r[0][-3:]
            if ch not in data:
                continue
            a,b = int(r[3])-1,int(r[4])
            g = data[ch]
            sl = slice(a//B,(b-1)//B+1)
            if kind == "intact":
                m = re.search(r"ltr_identity=([\d.]+)",r[8])
                if m and r[2]=="repeat_region":
                    g[sl,2] = 1-float(m[1])
                    g[sl,15] = 1
                continue
            hit = re.search(r"Motif:([^\" ]+)",r[8])
            family = lib.get(hit[1],"") if hit else ""
            col = 10 if "Gypsy" in family else 11 if "Copia" in family else 12 if "DNA" in family else None
            for j in range(a//B,(b-1)//B+1):
                frac = (min(b,(j+1)*B)-max(a,j*B))/B
                g[j,1] += frac
                if col:
                    g[j,col] += frac
    for g in data.values():
        g[:,1:2] = np.minimum(1,g[:,1:2])
        require(g[:,1].sum()>0 and g[:,15].sum()>0, f"unparsed TE or LTR {s}")
    return data


@lru_cache(maxsize=None)
def assembly_sizes(sample):
    """Use the 4 kb coordinate metadata for every own replicate, including L319 PCA."""
    sizes = None
    for path in cools(sample, True):
        with h5py.File(path, "r") as f:
            h = f["resolutions/4000"]
            names = [x.decode()[-3:] for x in h["chroms/name"][:]]
            lengths = list(map(int, h["chroms/length"][:]))
            require(h.attrs["bin-size"] == B and len(names) == len(lengths) == len(CHROMS)
                    and set(names) == set(CHROMS) and min(lengths) > 0, f"chromsizes {path}")
            current = dict(zip(names, lengths))
            require(sizes is None or sizes == current, f"replicate length mismatch {path}")
            sizes = current
    return sizes


def stream_fasta(stream, sizes):
    """Read binary FASTA once. Never consult or create a sidecar index."""
    require(set(sizes) == set(CHROMS), "incomplete chromosome metadata")
    seen = set()
    ch = None
    for line in stream:
        if line.startswith(b">"):
            if ch is not None:
                require(len(seq) == sizes[ch] > 0,
                        f"FASTA {ch}: {len(seq)} bp, expected {sizes[ch]}")
                yield ch, seq
            header = line[1:].split(None, 1)
            require(header, "empty FASTA identifier")
            ch = header[0].decode("ascii")
            require(ch in sizes and ch not in seen, f"unexpected or duplicate FASTA {ch}")
            seen.add(ch)
            seq = bytearray()
        else:
            require(ch is not None, "sequence before FASTA header")
            seq.extend(line.rstrip(b"\r\n"))
            require(len(seq) <= sizes[ch], f"FASTA {ch} exceeds {sizes[ch]} bp")
    require(ch is not None and len(seq) == sizes[ch] > 0, f"empty or short final FASTA {ch}")
    require(seen == set(CHROMS), f"missing FASTA {sorted(set(CHROMS)-seen)}")
    yield ch, seq


def sequence(seq,g,basis=None):
    """Fixed sequence contrasts have common orientation across folds and assemblies."""
    n = len(g)
    base = np.full(256,4,"u1")
    base[list(b"ACGT")] = np.arange(4)
    for a in range(0,n,512):
        z = min(n,a+512)
        chunk = seq[a*B:z*B].upper().ljust((z-a)*B,b"N")
        codes = base[np.frombuffer(chunk,"u1")].reshape(-1,B)
        v = g[a:z]
        v[:,0] = (codes<4).mean(1)
        v[:,3] = ((codes==1)|(codes==2)).mean(1)
        for j,pat in enumerate((b"CG",b"C[ACT]G",b"C[ACT][ACT]",b"CCAT[AT]T|A[AT]ATGG",
                                b"GG[AT]CCC|GGG[AT]CC",b"TATA[AT]A"),4):
            ix = np.fromiter((m.start()//B for m in re.finditer(pat,chunk)),int)
            v[:,j] = np.log1p(np.bincount(ix,minlength=z-a))
        key = np.zeros((z-a,B-4),"i4")
        valid = np.ones_like(key,bool)
        for j in range(5):
            part = codes[:,j:j+B-4]
            key = key*4+part
            valid &= part<4
        rows = np.arange(z-a)[:,None]
        hist = np.bincount((rows*1024+key)[valid],minlength=(z-a)*1024).reshape(-1,1024)
        if basis is None:
            require(n<=512,"PCA sampling block")
            return hist[v[:,0]>.95]/B
        v[:,16:] = (hist/B-basis["center"]) @ basis["axes"]


def fit_basis():
    """Fit a common basis on an independent assembly with no training labels."""
    source = paths("L319")
    blocks = []
    with source["fa"].open("rb", buffering=1<<20) as fasta:
        for ch, seq in stream_fasta(fasta, assembly_sizes("L319")):
            n = len(seq)//B
            require(n >= 64, f"short PCA chromosome {ch}")
            for start in np.linspace(0,n-64,8,dtype=int):
                blocks.append(sequence(seq[start*B:(start+64)*B],np.zeros((64,G))))
            del seq
    x = np.vstack(blocks)
    require(len(x)>1024,"insufficient L319 k-mer samples")
    center = x.mean(0)
    x -= center
    val,vec = np.linalg.eigh(x.T@x)
    axes = vec[:,-8:][:,::-1]
    axes *= np.sign(axes[abs(axes).argmax(0),np.arange(8)])
    require(val[-8]>0,"rank-deficient PCA")
    np.savez(D/"kmer.npz",center=center,axes=axes)


@lru_cache(maxsize=None)
def loci(s):
    data = {c:[] for c in CHROMS}
    with FILES["loci"].open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            if r["sample"] == s:
                insertion = r["cluster"].startswith("NI_") and r["allele"]=="1"
                data[r["chrom_own"][-3:]].append((int(r["start"]),int(r["end"]),insertion))
    return data


def events(s,ch,n,insertions=False):
    x = np.zeros(n,bool)
    for a,b,is_insert in loci(s)[ch]:
        if insertions and not is_insert:
            continue
        x[a//B:max(a,b-1)//B+1] = True
    return x


def features(s,out):
    files = paths(s)
    with np.load(D/"kmer.npz") as basis_file:
        basis = dict(basis_file)
    refsize = assembly_sizes("L128")
    sizes = assembly_sizes(s)
    genome = annotations(s,sizes)
    rows = {c:[] for c in CHROMS}
    if s != "L128":
        for line in paf(s).open():
            r = line.rstrip().split("\t")
            if r[0] in rows:
                rows[r[0]].append(r)
    votes = {c:np.zeros(((refsize[c]+B-1)//B,6),"i4") for c in CHROMS}
    for line in files["hmm"].open():
        ch,a,b,label = line.split()[:4]
        a,b,k = int(a),int(b),int(label.lstrip("E"))-1
        require(0<=k<6 and 0<=a<b<=refsize[ch[-3:]],"chromHMM interval")
        bins = np.arange(a//B,(b-1)//B+1)
        votes[ch[-3:]][bins,k] += np.minimum(b,(bins+1)*B)-np.maximum(a,bins*B)
    hmm = {ch:np.where(v.sum(1),1+v.argmax(1),0).astype("u1") for ch,v in votes.items()}
    used = eligible = 0
    with files["fa"].open("rb", buffering=1<<20) as fasta:
        for ch, seq in stream_fasta(fasta, sizes):
            g = genome[ch]
            n = len(g)
            sequence(seq,g,basis)
            del seq
            bw = np.stack([bigwig(files[m+"_"+r],ch,refsize[ch]) for r in ("merge","rep1","rep2")
                           for m in (MARKS[:3] if r=="merge" else MARKS[1:3])],1)
            if s == "L128":
                z = dict(epi=bw,ref=np.arange(n),mask=np.ones(n,bool),sv=np.zeros(n,bool),
                         identity=np.ones(n),ratio=np.ones(n),cov=np.ones(n),collinear=np.ones(n,bool))
            else:
                z = lift(rows.pop(ch),sizes[ch],refsize[ch],bw)
            hit = events(s,ch,n)
            # Independent Stage 0 insertion annotations override even apparently clean PAF bins.
            insert = events(s,ch,n,insertions=True)
            z["sv"][insert] = True
            z["mask"][insert] = False
            z["collinear"][insert] = False
            z["ref"][insert] = -1
            z["epi"][insert] = 0
            g[:,13] = z["sv"] | hit
            g[:,14] = np.exp(-distance_transform_edt(g[:,13]==0)/10)
            good = z["mask"]
            used += int((good & z["collinear"]).sum())
            eligible += int(z["collinear"].sum())
            require(not (z["sv"] & good).any() and not z["epi"][~good].any(),"insertion leak")
            x = np.zeros((n,G+2*len(MARKS)),np.float32)
            x[:,:G] = g
            x[:,G:G+3] = z["epi"][:,:3]
            x[:,G+len(MARKS):G+len(MARKS)+3] = good[:,None]
            require(np.isfinite(x).all() and good.any(), f"bad features {s} {ch}")
            put(out.create_group(ch),x=x,ref_epi=bw,hmm=hmm[ch],windows=np.arange(32,n-159,64),
                **z)
    return used/eligible


def band_counts(path,chrom=None):
    """Use only sparse upper-triangle integer counts, including zeros implicitly."""
    result = {}
    cis = 0
    with h5py.File(path) as f:
        h = f if chrom else f["resolutions/4000"]
        wanted = [chrom] if chrom else CHROMS
        names = [x.decode()[-3:] for x in h["chroms/name"][:]]
        require(len(set(names))==len(names) and set(wanted)<=set(names), str(path))
        require(h["pixels/count"].dtype.kind in "iu" and h.attrs["bin-size"]==B, "raw integer grid")
        offsets = h["indexes/chrom_offset"][:]
        index = h["indexes/bin1_offset"][:]
        for ch in wanted:
            i = names.index(ch)
            a,b = offsets[i:i+2]
            mat = np.zeros((b-a,BAND),"i4")
            for start in range(index[a],index[b],2_000_000):
                sl = slice(start,min(index[b],start+2_000_000))
                x,y,v = [h["pixels/"+k][sl] for k in ("bin1_id","bin2_id","count")]
                require((v>=0).all() and (v<=np.iinfo(np.int32).max).all() and
                        (y>=x).all(), "noncanonical pixels or overflow")
                cis += int(v[y<b].sum())
                d = y-x
                keep = (d>0)&(d<=BAND)&(y<b)
                mat[x[keep]-a,d[keep]-1] = v[keep]
            result[ch] = mat
    return result,cis


def thin(mats,cis,seed):
    """Binomial thinning to the configured expected cis, including off-band mass."""
    require(cis>=CFG["depth"],f"insufficient cis {cis}")
    rng = np.random.default_rng(seed)
    for mat in mats.values():
        for start in range(0,len(mat),2048):
            block = mat[start:start+2048]
            block[:] = rng.binomial(block,CFG["depth"]/cis)


def library(s,coord,rep):
    if coord=="ref" and s in PACK_KEYS:
        mats,cis = {},0
        for ch in CHROMS:
            block,count = band_counts(pool_cool(s,rep,ch),ch)
            mats.update(block)
            cis += count
        return mats,cis
    require((coord=="own" and s in CFG["train"] and s!="L128") or
            (coord=="ref" and s in ("J668","YY1")), "unexpected library source")
    return band_counts(cools(s,coord=="own")[rep])


def pack(s):
    dst = D/f"{s}.h5"
    if reusable(dst):
        with h5py.File(dst) as f:
            return dict(f.attrs.items())
    tmp = dst.with_suffix(".partial")
    training = s in CFG["train"]
    worst = 0.
    with h5py.File(tmp,"w") as out:
        if training:
            out.attrs["projection"] = features(s,out)
        for coord in (["own","ref"] if training and s!="L128" else ["ref"]):
            for rep in range(1 if coord=="own" and s in CFG["merged"] else 2):
                mats,cis = library(s,coord,rep)
                seed = CFG["seed"]+100*POOL_INDEX[s]+10*rep+int(coord=="own")
                thin(mats,cis,seed)
                for ch,mat in mats.items():
                    g = out.require_group(ch)
                    n = len(mat)
                    own = coord=="own" or s=="L128"
                    hit = events(s if own else "L128",ch,n)
                    if own:
                        require(n==len(g["x"]), "own length")
                        hit |= g["sv"][:]
                    try:
                        w,p,valid,error = frozen(mat,hit,tolerance=CFG["frozen_tolerance"],
                                                 max_iter=CFG["frozen_max_iter"])
                    except ValueError as exc:
                        raise ValueError(f"{s} {coord}{rep} {ch}: {exc}") from exc
                    worst = max(worst,error)
                    oe = mat/expected(w,p)
                    group = g.create_group(coord+str(rep))
                    put(group,w=w,p=p,valid=valid,ins=tracks(oe,valid),coverage=mat.sum(1),
                        nz=(mat>0).mean(1),counts=mat)
                    group.attrs.update(cis=cis,expected_cis=CFG["depth"],seed=seed)
                    if s=="L128":
                        g["own"+str(rep)] = group
                del mats
        out.attrs["residual"] = worst
    tmp.replace(dst)
    seal(dst)
    with h5py.File(dst) as f:
        return dict(f.attrs.items())


POOL_INDEX = {s:i for i,s in enumerate(PACK_KEYS+["J668","YY1"])}


if __name__=="__main__":
    node()
    tests = []
    for env, names in (("pt", {"t1","t2","t3","t5"}), ("sn", {"t4","t6"})):
        report = json.loads((D/f"tests_{env}.json").read_text())
        require(report["code_id"] == stamp() and report["passed"] == len(names)
                and set(report["details"]) == names, f"stale or incomplete {env} tests")
        tests.append(report)
    with SPLIT.open() as f:
        split = list(csv.DictReader(f,delimiter="\t"))
    require(len(split)==len(PACK_KEYS) and {(r["sample_a"],r["sample_b"],r["role"]) for r in split}==
            {(s+"_rep1",s+"_rep2","tuning" if s in TUNE else "calibration") for s in PACK_KEYS},
            "v3 tuning/calibration mismatch")
    reference()
    fit_basis()
    samples = list(POOL_INDEX)
    with ProcessPoolExecutor(10) as pool:
        qc = dict(zip(samples,pool.map(pack,samples)))
    counts = json.loads((D/"counts.json").read_text())
    passed = (len(qc)==34 and len(counts)==4 and
              min(qc[s]["projection"] for s in CFG["train"])>=.95 and
              max(q["residual"] for q in qc.values())<CFG["frozen_tolerance"])
    save(D/"metrics.json",{"pass":bool(passed),"samples":qc,"counts":counts,"tests":tests,
                           "fasta_tail_padded_bp":0})
