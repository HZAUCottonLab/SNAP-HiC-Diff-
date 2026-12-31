"""Pure biallelic 1-bp SNP genotypes from the 300-sample imputed phased VCFs.

Lines are split on the first 9 tabs (no fixed-byte assumption: REF/ALT lengths vary because
~14 % of records are short InDels).  Only len(REF) == len(ALT) == 1 records with a single ALT
are kept.  The genotype block takes a fast path when it is exactly n x 'a|b' (4 n - 1 bytes),
otherwise each field is parsed; any record with a missing/odd allele is dropped and counted.

Coordinates: VCF POS is 1-based; `pos` returned here is 0-based (POS - 1), so the 20-kb bin of a
SNP is pos // BIN == (POS - 1) // BIN everywhere in the formal pipeline.
"""
import gzip
import os

import numpy as np

from rs_common import bare, out_path, snp_vcf_path

GENO_CACHE_VERSION = "v2_pos0"


def _slow_gt(gts, n):
    a = gts.split("\t")
    if len(a) != n:
        return None
    d = np.empty(n, np.int8)
    for i, g in enumerate(a):
        g = g.split(":", 1)[0]
        if len(g) != 3 or g[1] not in "|/" or g[0] not in "01" or g[2] not in "01":
            return None
        d[i] = (g[0] == "1") + (g[2] == "1")
    return d


def parse_snp_vcf(chrom):
    path = snp_vcf_path(chrom)
    samples, pos, fast, slow_rows, slow_idx = None, [], [], [], []
    st = dict(n_records=0, n_snp=0, n_indel_or_mnp=0, n_multiallelic=0, n_bad_gt=0, n_slow_path=0)
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                samples = line.rstrip("\n").split("\t")[9:]
                n = len(samples)
                L = 4 * n - 1
                continue
            st["n_records"] += 1
            a = line.split("\t", 9)
            ref, alt = a[3], a[4]
            if "," in alt:
                st["n_multiallelic"] += 1
                continue
            if len(ref) != 1 or len(alt) != 1:
                st["n_indel_or_mnp"] += 1
                continue
            gts = a[9].rstrip("\n")
            if len(gts) == L and a[8] == "GT":
                fast.append(gts)
                pos.append(int(a[1]) - 1)
                slow_idx.append(-1)
            else:
                d = _slow_gt(gts, n)
                st["n_slow_path"] += 1
                if d is None:
                    st["n_bad_gt"] += 1
                    continue
                slow_rows.append(d)
                slow_idx.append(len(slow_rows) - 1)
                fast.append(None)
                pos.append(int(a[1]) - 1)
    if samples is None:
        raise RuntimeError(f"{path}: no #CHROM header")
    n = len(samples)
    G = np.empty((len(pos), n), np.int8)
    fi = [i for i, g in enumerate(fast) if g is not None]
    if fi:
        buf = ("\t".join(fast[i] for i in fi) + "\t").encode()
        arr = np.frombuffer(buf, np.uint8).reshape(len(fi), n, 4)
        a1 = arr[:, :, 0].astype(np.int16) - 48
        a2 = arr[:, :, 2].astype(np.int16) - 48
        sep = arr[:, :, 1]
        good = ((a1 == 0) | (a1 == 1)) & ((a2 == 0) | (a2 == 1)) & ((sep == ord("|")) | (sep == ord("/")))
        rowok = good.all(1)
        G[fi] = (np.where(good, a1 + a2, 0)).astype(np.int8)
        bad_rows = np.array(fi)[~rowok]
    else:
        bad_rows = np.zeros(0, int)
    for i, j in enumerate(slow_idx):
        if j >= 0:
            G[i] = slow_rows[j]
    keep = np.ones(len(pos), bool)
    keep[bad_rows] = False
    st["n_bad_gt"] += int((~keep).sum())
    pos = np.array(pos, np.int64)[keep]
    G = G[keep]
    o = np.argsort(pos, kind="stable")
    st["n_snp"] = int(len(pos))
    assert st["n_snp"] == G.shape[0]
    return dict(pos=pos[o], G=G[o], samples=samples, stats=st)


def vcf_samples(chrom):
    """Sample names from the #CHROM header only (no record parsing)."""
    path = snp_vcf_path(chrom)
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
            if not line.startswith("#"):
                break
    raise RuntimeError(f"{path}: no #CHROM header")


def load_snps(chrom, use_cache=True):
    """Parse once and cache under OUT_ROOT/cache/geno (validated by source size + mtime)."""
    src = snp_vcf_path(chrom)
    s = os.stat(src)
    tag = f"{GENO_CACHE_VERSION}_{s.st_size}_{int(s.st_mtime)}"
    cp = out_path("cache", "geno", f"{bare(chrom)}.npz")
    if use_cache and cp.exists():
        z = np.load(cp, allow_pickle=False)
        if str(z["tag"]) == tag:
            d = dict(pos=z["pos"], G=z["G"], samples=[str(x) for x in z["samples"]],
                     stats={str(k): int(v) for k, v in zip(z["stat_keys"], z["stat_vals"])})
            assert d["stats"]["n_snp"] == d["G"].shape[0]
            return d
    d = parse_snp_vcf(chrom)
    tmp = str(cp) + f".tmp.{os.getpid()}.npz"
    np.savez(tmp, pos=d["pos"], G=d["G"], samples=np.array(d["samples"]), tag=np.array(tag),
             stat_keys=np.array(list(d["stats"])), stat_vals=np.array(list(d["stats"].values())))
    os.replace(tmp, cp)
    return d
