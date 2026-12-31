"""Standard library only. No array readers on the preflight path."""
import hashlib
import json
import os
import socket
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HOME = Path("/share/home/xhhuang24")
BIO = HOME / "biodata"
PAN = BIO / "pan_3Dgenome"
GEN = BIO / "genome/panGenome"
EPI = PAN / "epigenome"
S0 = HOME / "project/PanTE/pan3d_stage0/result_v1"
G2 = HOME / "project/PanTE/pan3d_gate2a/result_v2"
CHAIN = HOME / "project/pan3Dgenome/Review/reviewer3_result/S1/results/chain"
CHROMS = [f"{arm}{i:02}" for arm in "AD" for i in range(1, 14)]
CFG = json.loads((ROOT / "config_phase1.json").read_text())
OUT = Path(CFG["out_dir"])
EXCL_11 = frozenset("L134 L158 L201 L211 L230 L251 L319 L289 L128 L282 H1410".split())
TUNE, CAL = CFG["tuning"], CFG["clean_calibration_21"]
POOL = CAL
PACK_KEYS = CFG["packed_samples"]  # Fixed order defines the sealed G1 seeds.
LOAD_KEYS = list(dict.fromkeys(POOL + CFG["train"]))
CORE = [s for s in CFG["train"] if s not in CFG["merged"]]
PAIRS = [("L128", s) for s in CFG["train"] if s != "L128"] + [("L070", "L230")]
SWAPS = PAIRS.copy()
V3 = ROOT / CFG["v3"]
SPLIT = V3.parent/"config/confirmatory_null_pairs.tsv"
V3_REFS = [SPLIT,V3/"vendor/meltron/Meltron.R",V3.parent/"config/config.yaml",
           V3.parent/"docs/benchmark/benchmark_contract.yaml"]
MODULES = """compute_window_pair_covariates knn_background compute_knn_empirical_pvalue
compare_gaussian_smoothed_windows compare_iced_windows_tw masked_ssim
ebmg_gls_caller locus_fdr boundary_strength_state thin_cool code_provenance
benchmark/__init__ benchmark/cis_depth benchmark/contract benchmark/runner""".split()
MARKS = "ATAC H3K4me3 H3K27me3 mCG mCHG mCHH mCHH_edge H3K27ac".split()
# seq: non-N length, TE, age, GC, CG, CHG, CHH, YY1, TCP, TATA, Gypsy,
# Copia, DNA, SV, distance, age observed, eight compressed k-mer channels.
G = 24
K = len(MARKS)
SCALES = CFG["scales"]


def require(ok, why):
    if not ok:
        raise ValueError(why)


def node():
    require(os.environ.get("P1_DONAU") == "1" and
            not socket.gethostname().lower().startswith(("cli", "login")) and
            any(os.getenv(k) for k in ("CCS_JOBID", "CCS_JOB_ID", "BATCH_JOB_ID", "DSUB_JOB_ID")),
            "Donau compute node only")


def paths(s):
    return dict(fa=GEN/s/f"{s}.chr.fa",
                te=GEN/f"TE/panEDTA2/{s}.fa.mod.panEDTA.out.gff",
                intact=GEN/f"TE/{s}/EDTA/{s}.fa.mod.EDTA.intact.gff3",
                hmm=EPI/f"chromHMM/result6/{s}_6_segments.bed",
                **{f"{m}_{r}": EPI/("chromHMM/BwDir" if r == "merge" else "cutTags/bam") /
                   f"{s}_12D_{m}_{r}.bw" for m in MARKS[:3] for r in
                   (["merge"] if m == "ATAC" else ["merge", "rep1", "rep2"])})


def paf(s):
    return CHAIN/s/(f"{s}_vs_L128.paf" + (".zst" if s.startswith("H") and s != "H1398" else ""))


def raw(s):
    return PAN/f"HiC_result/YY1/{s}_out/hic_results/data/{s}/{s}.allValidPairs.gz"


def cools(s, own=False):
    if s in ("J668", "YY1"):
        return [OUT/f"step1/{s}_Rep{r}.mcool" for r in (1, 2)]
    if s in CFG["merged"] or (own and s == "L319"):
        return [BIO/f"PanGenome_3Dgenome/types/mcool/{s}.mcool" if own else
                PAN/f"HiC_result/12D/mcool_2k_4k_10k_20k_40k_100k/{s}.mcool"]
    coordinate = "own" if own and s != "L128" else "L128"
    return [G2/f"mcool_{coordinate}/{s}_rep{r}.mcool" for r in (1, 2)]


FILES = dict(fai=BIO/"genome/l128/l128.chr.fa.fai", gene=BIO/"genome/l128/l128.chr.gene.gff3",
             te_lib=GEN/"TE/panEDTA2/genome_list.panEDTA.txt.panEDTA.TElib.fa",
             clusters=S0/"events/clusters.tsv", loci=S0/"events/loci_own.tsv",
             dap=PAN/"HiC_result/YY1/loop/kb4_DAP_overlap.bed",
             tpm=PAN/"RNA/pan3Dgenome_all_TPM.bed",
             **{s: S0/f"readcouple/{s}.json" for s in ("L021", "L230")},
             **{s: PAN/f"RNA/YY1_DEG_promoter/{s}.bed" for s in
                ("DEG_promoter_gene", "Up_geneid", "Down_geneid")},
             **{f"ip{r}": PAN/f"figure6/DAPSeq/all_data/bigwig/XM5720-Ip-{r}.sorted.rmdup.bw"
                for r in (1, 2)})


def pool_cool(s, rep, ch):
    name = f"{s}_rep{rep+1}"
    return Path(CFG["pool_dir"])/name/f"{name}__HC04_{ch}.raw.cool"


def pt_cli(main):
    """Unwind all context managers before bypassing native process finalizers."""
    import sys
    import traceback
    code = 1
    try:
        main()
        code = 0
    except BaseException:
        traceback.print_exc()
    finally:
        try:
            sys.stdout.flush()
            sys.stderr.flush()
        except BaseException:
            code = 1
        os._exit(code)


def check():
    c = CFG
    require(c["version"] == 1 and c["bin"] == 4000 and c["depth"] == 285000000 and
            c["frozen_max_iter"] == 5000 and c["frozen_tolerance"] == 1e-4 and
            [c[k] for k in ("windows", "epochs", "batch")] == [16384, 15, 64] and c["lr"] == 6e-4 and
            SCALES == [8,15,23,30,38,45,53,60,68,75] and type(c["seed"]) is int, "config")
    require(len(set(c["train"])) == len(c["train"]) == 14 and len(CORE) == 10 and
            "L128" in CORE and set(c["merged"]) == {"L021","L129","L201","L209"} and
            len(set(c["external"])) == len(c["external"]) == 12 and
            set(c["train"]).isdisjoint(c["external"]) and
            c["yy"] == ["J668_Rep1","J668_Rep2","YY1_Rep1","YY1_Rep2"], "cohort")
    all_paths = list(FILES.values()) + [V3/(m+".py") for m in MODULES]
    all_paths += [paths("L319")["fa"], *cools("L319", True)]
    bridges = [paf(s) for s in c["train"] + c["other_paf"] if s != "L128"]
    require(len(set(bridges)) == len(bridges) == 29, "PAF count")
    members = PACK_KEYS + c["reserve"]
    require(OUT == HOME/"project/PanTE/pansnap_phase1/result_v1" and
            len(set(PACK_KEYS)) == len(PACK_KEYS) == 32 and
            len(set(CAL)) == len(CAL) == 21 and set(CAL) == set(PACK_KEYS)-EXCL_11 and
            len(c["excluded_replicate_nulls"]) == 11 and set(c["excluded_replicate_nulls"]) == EXCL_11 and
            len(set(TUNE)) == len(TUNE) == 4 and set(TUNE) <= set(CAL) and
            set(c["train"]) <= set(LOAD_KEYS) and set(c["external"]) <= set(members) and
            all(set(pair).isdisjoint(TUNE) and len(set(pair)&set(CAL)) <= 1 for pair in PAIRS),
            "pool roles or output")
    refs = c["clean_ref_mcool"]
    require(set(refs) == set(CAL), "clean mcool cohort")
    for s in CAL:
        require(len(refs[s]) == 2, s)
        for r,template in enumerate(refs[s], 1):
            require(Path(template).parts[-2:] == ("{chrom}", f"{s}_rep{r}.mcool"), template)
            all_paths.extend(Path(template.format(chrom="HC04_"+ch)) for ch in CHROMS)
    all_paths += V3_REFS + [pool_cool(s,r,ch) for s in members for r in range(2) for ch in CHROMS]
    all_paths += bridges + [raw(s) for s in c["yy"]]
    all_paths += [PAN/f"SNP/result/imputed/HC04_{ch}_impute.vcf.gz" for ch in CHROMS]
    for s in c["train"]:
        all_paths.extend(paths(s).values())
        all_paths.extend(cools(s, True))
    # Legacy reference files are checked for availability only. No fallback
    # to them for thinning: all POOL reference replicates use pool_cool().
    for s in c["train"] + c["external"] + ["L319"]:
        all_paths.extend(cools(s))
    missing = [str(p) for p in set(all_paths) if not p.is_file() or not os.access(p, os.R_OK)]
    missing += [c[k] for k in ("pt","sn") if not os.access(c[k], os.R_OK | os.X_OK)]
    require(not missing, sorted(missing))
    print("metadata OK", len(set(all_paths))+2, "paths; 14 train, 12 external, L319, 4 YY, 29 PAF, 1872 raw cools, 1092 clean mcools")


def digest(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save(path, obj):
    path = Path(path)
    require(not path.resolve().is_relative_to((OUT/"step2").resolve()), "read-only Step 2")
    step1 = OUT / "step1"
    try:
        path.resolve(strict=False).relative_to(step1.resolve())
        inside_step1 = True
    except ValueError:
        inside_step1 = False
    if (step1 / ".done").exists() and inside_step1:
        raise RuntimeError("refusing to write into sealed step1")
    tmp = path.with_suffix(path.suffix + ".partial")
    with tmp.open("w") as stream:
        json.dump(obj, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    tmp.replace(path)


def artifact(path):
    require(path.is_file() and path.stat().st_size > 0 and not path.is_symlink(), str(path))
    return {"size": path.stat().st_size, "sha256": digest(path)}


def stamp():
    return json.loads((ROOT/"PROVENANCE.json").read_text())["code_id"]


# One reviewed exception for the failed G1-c job. Keep the original receipts
# and pin the entire failed manifest, including the per-library QC JSON hashes.
G1_ARCHIVE = OUT/"step1/import_43879352.json"
G1_PREVIOUS = "0741ef11a4370bba082e20d45bcd98073bd14c4121dc828808cadac6a864d304"
G1_MANIFEST = "39ee96c6988481549f02f9fae51929d57331cce8db70358fd23eadb8ae203028"
G1_ORIGINAL = "55d9ae4bd85d17fc773fff67dc7bfa4665f06bba22078b107583b8e4efca1189"
G1_LEGACY = {"L113.h5", "H1398.h5"} | {s+".mcool" for s in CFG["yy"]}
G1_IMPORTS = G1_LEGACY | {s+".h5" for s in
                          "H1406 H1410 L021 L128 L158 L209 L230 L251 L282 L285 L319 L326".split()}


def previous_g1(path):
    require(path.is_file() and not path.is_symlink() and digest(path) == G1_MANIFEST,
            "unrecognized G1-c manifest")
    record = json.loads(path.read_text())
    require(record["code_id"] == G1_PREVIOUS and record["step"] == 1 and
            record["parent"] is None, "G1-c source")
    return record


def reusable(path):
    receipt = path.with_suffix(path.suffix+".receipt")
    if path.parent == G1_ARCHIVE.parent and path.name in G1_IMPORTS and receipt.is_file():
        require(not receipt.is_symlink() and (G1_ARCHIVE.exists() or
                json.loads(receipt.read_text())["code_id"] == stamp()), f"missing import record {path}")
    if path.parent == G1_ARCHIVE.parent and path.name in G1_IMPORTS and G1_ARCHIVE.exists():
        known = previous_g1(G1_ARCHIVE)["artifacts"]
        issuer = G1_ORIGINAL if path.name in G1_LEGACY else G1_PREVIOUS
        require(os.getenv("P1_RESUME") == "1" and receipt.is_file() and not receipt.is_symlink()
                and artifact(receipt) == known[receipt.name]
                and json.loads(receipt.read_text()) == dict(code_id=issuer, **known[path.name])
                and artifact(path) == known[path.name], f"invalid imported receipt {path}")
        if path.suffix == ".mcool":
            qc = path.with_suffix(".json")
            require(artifact(qc) == known[qc.name], f"invalid imported QC {qc}")
        print("verified reuse", path.name, flush=True)
        return True
    return (os.getenv("P1_RESUME") == "1" and path.is_file() and receipt.is_file()
            and json.loads(receipt.read_text()) == dict(code_id=stamp(), **artifact(path)))


def seal(path):
    save(path.with_suffix(path.suffix+".receipt"), dict(code_id=stamp(), **artifact(path)))

STEP2_FOLD_SEALED_CODE_ID = "f58b0f89b24bd1dfc548ee6e559af666ebed6bced7849d8ffcc2064b7e69feb2"
STEP2_MANIFEST_SHA = "2595bc1d7e8965bc5377219e963106578a70154b7405563becd6c77c968c7964"
CLEAN_TRAIN = [s for s in CORE if s not in EXCL_11]
require(CLEAN_TRAIN == ["L070","L227","L248","L339","L347"] and
        not EXCL_11.intersection(CLEAN_TRAIN), "frozen clean dual-library cohort")

# Owner e1643 permits only this failed recalibration as a Step 3 parent.
STEP2_RECAL_SEALED_CODE_ID = "f660e9183dbd8ca62dc1d72f52df4aaaa489362e0c2e875857c0bbef80c0f74a"
STEP2_RECAL_MANIFEST_SHA = "f2cfb4a14dddbc5b291e671b5dc7b09ec67b4f07b5574784f4edc078b4f1bb9a"
STEP2_RECAL_G2_SHA = "2da8b1b97c5e10e24f588eb44368969714f9c63b0f1f5072dd8cdcd932057612"
STEP2_PARTIAL = "G2_PARTIAL_IS_BS_PASS_OWNER_SEALED_E1643"


def cultivar(raw, train):
    if raw in train:
        return raw
    if len(raw)>1 and raw[-1] in "ABCDEF" and raw[:-1] in train:
        return raw[:-1]
    return None


def expression_means(rows,train):
    import math
    totals = {s:{} for s in train}
    for row in rows:
        s = cultivar(row["samples"],totals)
        if s is None:
            continue
        gene = row["GeneId"]
        value = float(row["TPM"])
        require(gene and math.isfinite(value) and value>=0, "invalid TPM")
        total,n = totals[s].get(gene,(0.,0))
        totals[s][gene] = total+value,n+1
    return {s:{g:v/n for g,(v,n) in genes.items()} for s,genes in totals.items()}


def check_tpm():
    """Probe distinct annotated genes without aggregating the expression matrix."""
    import mmap
    import math
    train = set(CFG["train"])
    annotation = json.loads((OUT/"step1/genes.json").read_text())
    eligible = {g for g,(ch,*_) in annotation.items() if ch in CHROMS}
    hits = {}
    with FILES["tpm"].open("rb") as f, mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as buf:
        require(buf.readline().rstrip()==b"GeneId\tTPM\tsamples","TPM header")
        # The published BED is grouped by library. Seek into blocks first,
        # falling back to a full search for small or interleaved libraries.
        offsets = {}
        for offset in range(0,len(buf),512*1024):
            buf.seek(offset)
            buf.readline()
            raw = buf.readline().rstrip().split(b"\t")[-1].decode()
            offsets.setdefault(cultivar(raw,train),offset)
        for s in sorted(train):
            genes = set()
            pos = offsets.get(s,0)
            retry = bool(pos)
            needle = b"\t"+s.encode()
            while len(genes)<432:
                i = buf.find(needle,pos)
                if i<0 and retry:
                    pos,retry = 0,False
                    continue
                require(i>=0,f"insufficient TPM genes: {s} ({len(genes)})")
                buf.seek(buf.rfind(b"\n",0,i)+1)
                gene,value,raw = buf.readline().decode().rstrip("\r\n").split("\t")
                pos = buf.tell()
                if cultivar(raw,train)==s and gene in eligible and math.isfinite(float(value)) and float(value)>=0:
                    genes.add(gene)
            hits[s] = genes
    require(len(train)==14,"training cohort")
    print("TPM probe:",len(hits),"cultivars, >=432 annotated genes each",flush=True)
    return hits
