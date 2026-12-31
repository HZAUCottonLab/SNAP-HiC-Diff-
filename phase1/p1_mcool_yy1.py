"""One gzip pass, bucket by chromosome of the lesser endpoint, then exact rebin."""
import os
import json
import subprocess
from concurrent.futures import ProcessPoolExecutor
import tempfile

import numpy as np
import pandas as pd
import h5py
import cooler
from p1_common import CFG, CHROMS, FILES, OUT, node, raw, require, reusable, save, seal

D = OUT/"step1"


def reference():
    lengths = dict(line.split()[:2] for line in FILES["fai"].open())
    return pd.Series({f"HC04_{ch}": int(lengths["HC04_"+ch]) for ch in CHROMS})


def filter_pairs(frame,sizes,stats):
    stats["n_total"] += len(frame)
    quality = (frame[10]>=10) & (frame[11]>=10)
    stats["n_mapq_filtered"] += int((~quality).sum())
    main = frame[1].isin(sizes.index) & frame[4].isin(sizes.index)
    stats["n_unanchored"] += int((quality & ~main).sum())
    stats["n_main_passed"] += int((quality & main).sum())
    return frame[quality & main]


def convert(s):
    dst = D/f"{s}.mcool"
    if reusable(dst):
        return json.loads((D/f"{s}.json").read_text())
    sizes = reference()
    length = sizes.to_numpy()
    off = np.r_[0, np.cumsum((length+1999)//2000)]
    n = off[-1]
    stats = dict(library=s, n_total=0, n_main_passed=0, cis=0, n_mapq_filtered=0, n_unanchored=0)
    tmp = dst.with_suffix(".partial")
    with tempfile.TemporaryDirectory(dir=D/"scratch") as work:
        buckets = [f"{work}/{ch}" for ch in CHROMS]
        with subprocess.Popen(["gzip", "-dc", str(raw(s))], stdout=subprocess.PIPE) as proc:
            with proc.stdout as stream:
                for frame in pd.read_csv(stream, sep="\t", header=None, names=list(range(13)),
                                         usecols=[1,2,4,5,10,11],
                                         dtype={1:str,4:str,2:"i8",5:"i8",10:"i8",11:"i8"},
                                         na_filter=False, chunksize=1_000_000):
                    frame = filter_pairs(frame,sizes,stats)
                    ends = []
                    for col in (1,4):
                        c = sizes.index.get_indexer(frame[col])
                        p = frame[col+1].to_numpy()-1
                        require(((c >= 0) & (p >= 0) & (p < length[c])).all(), "invalid HC04 coordinate")
                        ends.append(off[c]+p//2000)
                    x, y = np.minimum(*ends), np.maximum(*ends)
                    left = np.searchsorted(off, x, side="right")-1
                    stats["cis"] += int((y < off[left+1]).sum())
                    key = x*n+y
                    for j in np.unique(left):
                        with open(buckets[j], "ab") as b:
                            key[left == j].tofile(b)
            require(proc.wait() == 0, f"gzip failed: {s}")
        kept = stats["n_main_passed"]
        require(kept>0 and kept+stats["n_unanchored"]+stats["n_mapq_filtered"]==stats["n_total"],stats)
        stats["unanchored_rate"] = stats["n_unanchored"]/(kept+stats["n_unanchored"])
        require(stats["unanchored_rate"]<=1e-4,stats)
        for res in (4000,10000,20000):
            bins = cooler.binnify(sizes, res)
            target = np.r_[0, np.cumsum((length+res-1)//res)]
            lookup = np.concatenate([target[j]+np.arange(k)//(res//2000)
                                     for j,k in enumerate(np.diff(off))])

            def pixels():
                for bucket in buckets:
                    keys = np.fromfile(bucket, dtype="i8") if os.path.isfile(bucket) else np.empty(0)
                    if not keys.size:
                        continue
                    compressed = lookup[keys//n]*len(bins)+lookup[keys % n]
                    unique, counts = np.unique(compressed, return_counts=True)
                    require(counts.max() <= np.iinfo(np.int32).max, "count overflow")
                    yield pd.DataFrame(dict(bin1_id=unique//len(bins), bin2_id=unique % len(bins),
                                            count=counts.astype("i4")))

            uri = f"{tmp}::/resolutions/{res}"
            cooler.create_cooler(uri, bins, pixels(), ordered=True, dtypes={"count":"int32"},
                                 mode="w" if res == 4000 else "a", assembly="HC04", metadata=stats)
            out = cooler.Cooler(uri)
            require(list(out.chromsizes.index)==list(sizes.index) and
                    np.array_equal(out.chromsizes.to_numpy(),length) and
                    np.array_equal(out.bins()[:]["start"],bins["start"]) and
                    int(out.info["sum"]) == stats["n_main_passed"],
                    f"coordinate or count mismatch {uri}")
        with h5py.File(tmp, "r+") as f:
            f.attrs.update({"format":"HDF5::MCOOL","format-version":2})
            for group in f["resolutions"].values():
                col = group["pixels/count"]
                require(col.dtype == np.int32 and sum(int(col[i:i+2000000].sum())
                        for i in range(0,len(col),2000000)) == stats["n_main_passed"], "on-disk conservation")
        tmp.replace(dst)
    save(D/f"{s}.json", stats)
    seal(dst)
    return stats


if __name__ == "__main__":
    node()
    with ProcessPoolExecutor(4) as pool:
        save(D/"counts.json", list(pool.map(convert, CFG["yy"])))
