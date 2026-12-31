"""Polymorphic structural-event catalogue (Source 1 = 30 assemblies, Source 2 = graph PAV VCF),
TE fractions (panEDTA2), and strictly exclusive 3-tier assignment of L128 20 kb bins.

Event table (dict of numpy arrays, one row per event, L128 coordinates, 0-based half open):
  chrom (int16 CHROM_INDEX), s, e (insertions: e = s + 1), L (allele length difference, bp),
  te (TE fraction; NaN = unknown), te_max, source (0 clusters.tsv, 1 PAF CIGAR, 2 PAF gap, 3 PAV VCF),
  kind (0 = D/ref_present, 1 = I/nonref_insert), n_carriers.
"""
import gzip
import os
import re
import subprocess
from collections import defaultdict

import numpy as np

from rs_common import (BIN, CHROM_INDEX, CHROMS, CLUSTERS, MINIMAP2, NONTE_CLASSES, PAV_VCF, TE_LIB, bare_or_none,
                       log, out_path, te_gff)
from rs_liftover import IntervalSet

TARGET_RE = re.compile(r'Target "?Motif:([^"\s]+)')
SRC_CLUSTERS, SRC_PAF, SRC_GAP, SRC_PAV = 0, 1, 2, 3


# ----------------------------------------------------------------------------- TE annotation
def te_lib_classes(path=TE_LIB):
    out = {}
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if "#" in name:
                    k, v = name.split("#", 1)
                    out[k] = v
    if not out:
        raise RuntimeError(f"no classified headers in {path}")
    return out


def load_te_intervals(sample, lib):
    """Merged TE intervals per chromosome (stage-0 rule: non-TE classes dropped), cached."""
    src = te_gff(sample)
    stt = os.stat(src)
    tag = f"{stt.st_size}_{int(stt.st_mtime)}"
    cp = out_path("cache", "te", f"{sample}.npz")
    if cp.exists():
        z = np.load(cp)
        if str(z["tag"]) == tag:
            return {c: IntervalSet(z[c + "_s"], z[c + "_e"]) for c in CHROMS if c + "_s" in z.files}
    S, E = defaultdict(list), defaultdict(list)
    with open(src) as f:
        for line in f:
            if line.startswith("#"):
                continue
            a = line.split("\t", 8)
            if len(a) < 9:
                continue
            c = bare_or_none(a[0])
            if c is None:
                continue
            m = TARGET_RE.search(a[8])
            name = m.group(1) if m else ""
            cls = lib.get(name)
            if cls is None:
                cls = "Simple_repeat" if name.startswith("(") else "Unknown"
            if cls.split("/")[0] in NONTE_CLASSES:
                continue
            S[c].append(int(a[3]) - 1)
            E[c].append(int(a[4]))
    out, flat = {}, {"tag": np.array(tag)}
    for c in S:
        iv = IntervalSet(S[c], E[c])
        out[c] = iv
        flat[c + "_s"], flat[c + "_e"] = iv.s, iv.e
    tmp = str(cp) + f".tmp.{os.getpid()}.npz"
    np.savez(tmp, **flat)
    os.replace(tmp, cp)
    return out


def te_frac(iv, s, e):
    s = np.asarray(s, np.int64)
    e = np.asarray(e, np.int64)
    if iv is None:
        return np.zeros(len(s))
    L = np.maximum(1, e - s)
    return iv.covered(s, e) / L


# ----------------------------------------------------------------------------- Source 1a: stage-0 clusters
def load_clusters():
    rows = defaultdict(list)
    with open(CLUSTERS) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in f:
            a = line.rstrip("\n").split("\t")
            c = bare_or_none(a[ix["chrom_L128"]])
            if c is None:
                continue
            ns = int(a[ix["n_event_samples"]])
            if ns < 1:
                continue
            s, e = int(a[ix["start"]]), int(a[ix["end"]])
            try:
                tf = float(a[ix["te_frac"]])
            except ValueError:
                tf = np.nan
            rows["chrom"].append(CHROM_INDEX[c])
            rows["s"].append(s)
            rows["e"].append(max(e, s + 1))
            rows["L"].append(int(a[ix["length"]]))
            rows["te"].append(tf)
            rows["te_max"].append(tf)
            rows["kind"].append(0 if a[ix["type"]] == "ref_present" else 1)
            rows["n_carriers"].append(ns)
    ev = {k: np.array(v) for k, v in rows.items()}
    ev["source"] = np.full(len(ev["s"]), SRC_CLUSTERS)
    return ev


# ----------------------------------------------------------------------------- Source 1b: PAF CIGAR events
def paf_sample_events(s, chrom_res, te_ref, te_own):
    """Raw per-sample events: CIGAR D/I 50-2000 bp or > 50 kb, and co-linear gaps 50 bp - 100 kb."""
    R = defaultdict(list)
    for c, d in chrom_res.items():
        ci = CHROM_INDEX[c]
        D, I = d["D"], d["I"]
        if len(D):
            L = D[:, 1] - D[:, 0]
            k = ((L >= 50) & (L < 2000)) | (L > 50000)
            if k.any():
                R["chrom"].append(np.full(int(k.sum()), ci))
                R["s"].append(D[k, 0])
                R["e"].append(D[k, 1])
                R["L"].append(L[k])
                R["te"].append(te_frac(te_ref.get(c), D[k, 0], D[k, 1]))
                R["kind"].append(np.zeros(int(k.sum()), int))
                R["source"].append(np.full(int(k.sum()), SRC_PAF))
        if len(I):
            L = I[:, 1]
            k = ((L >= 50) & (L < 2000)) | (L > 50000)
            if k.any():
                R["chrom"].append(np.full(int(k.sum()), ci))
                R["s"].append(I[k, 0])
                R["e"].append(I[k, 0] + 1)
                R["L"].append(L[k])
                R["te"].append(te_frac(te_own.get(c), I[k, 2], I[k, 3]))
                R["kind"].append(np.ones(int(k.sum()), int))
                R["source"].append(np.full(int(k.sum()), SRC_PAF))
        for kind, t0, t1, L, q0, q1 in d["gaps"]:
            R["chrom"].append(np.array([ci]))
            if kind == "D":
                R["s"].append(np.array([t0]))
                R["e"].append(np.array([t1]))
                R["te"].append(te_frac(te_ref.get(c), [t0], [t1]))
                R["kind"].append(np.array([0]))
            else:
                R["s"].append(np.array([t0]))
                R["e"].append(np.array([t0 + 1]))
                R["te"].append(te_frac(te_own.get(c), [q0], [q1]))
                R["kind"].append(np.array([1]))
            R["L"].append(np.array([L]))
            R["source"].append(np.array([SRC_GAP]))
    if not R:
        return None
    ev = {k: np.concatenate(v) for k, v in R.items()}
    ev["sample"] = np.full(len(ev["s"]), s, dtype=object)
    return ev


def merge_events(evs, tol_ins=100):
    """Merge events of the same kind that overlap (D) or whose junctions lie within tol_ins bp (I)
    across assemblies: span = union, L = max, te = carrier-mean, te_max = max, n_carriers = #samples."""
    evs = [e for e in evs if e is not None and len(e["s"])]
    if not evs:
        return None
    A = {k: np.concatenate([e[k] for e in evs]) for k in ("chrom", "s", "e", "L", "te", "kind", "source")}
    smp = np.concatenate([e["sample"] for e in evs])
    out = defaultdict(list)
    for kind, tol in ((0, 0), (1, tol_ins)):
        for ci in np.unique(A["chrom"]):
            m = np.nonzero((A["kind"] == kind) & (A["chrom"] == ci))[0]
            if len(m) == 0:
                continue
            o = m[np.lexsort((A["e"][m], A["s"][m]))]
            s, e = A["s"][o], A["e"][o]
            pm = np.maximum.accumulate(e)
            new = np.r_[True, s[1:] > pm[:-1] + tol - (1 if kind == 0 else 0)]
            gid = np.cumsum(new) - 1
            ng = int(gid[-1]) + 1
            gs = np.full(ng, np.iinfo(np.int64).max)
            np.minimum.at(gs, gid, s)
            ge = np.zeros(ng, np.int64)
            np.maximum.at(ge, gid, e)
            gL = np.zeros(ng, np.int64)
            np.maximum.at(gL, gid, A["L"][o])
            te = A["te"][o]
            cnt = np.bincount(gid, minlength=ng)
            tsum = np.bincount(gid, weights=np.nan_to_num(te, nan=0.0), minlength=ng)
            tfin = np.bincount(gid, weights=np.isfinite(te).astype(float), minlength=ng)
            tmax = np.full(ng, -np.inf)
            np.maximum.at(tmax, gid, np.nan_to_num(te, nan=-np.inf))
            _, scode = np.unique(smp[o].astype(str), return_inverse=True)
            pair = np.unique(gid.astype(np.int64) * 4096 + scode.ravel())
            ncar = np.bincount(pair // 4096, minlength=ng)
            src = np.zeros(ng, np.int64)
            np.maximum.at(src, gid, A["source"][o])
            out["chrom"].append(np.full(ng, ci))
            out["s"].append(gs)
            out["e"].append(ge)
            out["L"].append(gL)
            with np.errstate(invalid="ignore", divide="ignore"):
                out["te"].append(np.where(tfin > 0, tsum / np.maximum(tfin, 1), np.nan))
            out["te_max"].append(np.where(np.isfinite(tmax), tmax, np.nan))
            out["kind"].append(np.full(ng, kind))
            out["n_carriers"].append(ncar)
            out["source"].append(src)
    return {k: np.concatenate(v) for k, v in out.items()}


# ----------------------------------------------------------------------------- Source 2: PAV VCF
def _gt_code(x, cache):
    """Number of non-reference alleles in a diploid GT (FORMAT fields after ':' ignored); -1 if missing."""
    g = x.split(":", 1)[0].replace("|", "/").split("/")
    if len(g) != 2 or "." in g or not all(p.isdigit() for p in g):
        v = -1
    else:
        v = (g[0] != "0") + (g[1] != "0")
    cache[x] = v
    return v


def parse_pav_vcf(path=PAV_VCF, min_dl=50, min_callrate_L=0.80, af_lo=0.01, af_hi=0.99):
    rows = defaultdict(list)
    seqs = {}
    gtc = {}
    st = dict(n_records=0, n_pass=0, n_dl50=0, n_callrate=0, n_poly=0)
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                samples = line.rstrip("\n").split("\t")[9:]
                isL = np.array([s[0] == "L" for s in samples])
                continue
            st["n_records"] += 1
            a = line.split("\t", 9)
            if a[6] != "PASS":
                continue
            st["n_pass"] += 1
            ref, alts = a[3], a[4].split(",")
            diffs = [len(x) - len(ref) for x in alts]
            j = int(np.argmax(np.abs(diffs)))
            dl = abs(diffs[j])
            if dl < min_dl:
                continue
            st["n_dl50"] += 1
            c = bare_or_none(a[0])
            if c is None:
                continue
            g = a[9].rstrip("\n").split("\t")
            code = np.fromiter((gtc[x] if x in gtc else _gt_code(x, gtc) for x in g), np.int8, len(g))
            called = code >= 0
            if called[isL].mean() < min_callrate_L:
                continue
            st["n_callrate"] += 1
            cl = code[called & isL]
            af = float(cl.sum()) / (2 * len(cl)) if len(cl) else 0.0
            if not (af_lo <= af <= af_hi):
                continue
            st["n_poly"] += 1
            pos0 = int(a[1]) - 1
            rows["chrom"].append(CHROM_INDEX[c])
            rows["L"].append(dl)
            rows["af"].append(af)
            if diffs[j] < 0:
                rows["kind"].append(0)
                rows["s"].append(pos0)
                rows["e"].append(pos0 + len(ref))
                rows["seq_id"].append(-1)
            else:
                rows["kind"].append(1)
                rows["s"].append(pos0)
                rows["e"].append(pos0 + 1)
                sq = alts[j]
                sid = seqs.setdefault(sq, len(seqs))
                rows["seq_id"].append(sid)
    ev = {k: np.array(v) for k, v in rows.items()}
    return ev, seqs, st


def minimap2_te_frac(seqs, threads, tag):
    """Fraction of each ALT sequence covered by panEDTA2 TE consensus hits (non-TE classes ignored).
    Returns (frac array indexed by seq id; NaN if minimap2 failed, info dict)."""
    frac = np.full(len(seqs), np.nan)
    info = dict(n_seqs=len(seqs), minimap2=MINIMAP2, status="not_run")
    if not seqs:
        info["status"] = "no_sequences"
        return frac, info
    fa = out_path("tmp", f"pav_alt_{tag}.fa")
    paf = out_path("tmp", f"pav_alt_{tag}.paf")
    with open(fa, "w") as f:
        for sq, i in seqs.items():
            f.write(f">s{i}\n{sq}\n")
    cmd = [MINIMAP2, "-t", str(threads), "-c", "--secondary=yes", "-N", "50", "-k", "11", "-w", "5",
           "-m", "20", "-s", "30", "-p", "0.5", str(TE_LIB), str(fa)]
    info["cmd"] = " ".join(cmd)
    try:
        with open(paf, "w") as fo:
            pr = subprocess.run(cmd, stdout=fo, stderr=subprocess.PIPE, timeout=2400)
        info["returncode"] = pr.returncode
        if pr.returncode != 0:
            info["status"] = "failed"
            info["stderr_tail"] = pr.stderr.decode(errors="replace")[-500:]
            return frac, info
    except (OSError, subprocess.TimeoutExpired) as e:
        info["status"] = f"failed: {type(e).__name__}: {e}"
        return frac, info
    lens = np.zeros(len(seqs), np.int64)
    for sq, i in seqs.items():
        lens[i] = len(sq)
    hits = defaultdict(list)
    with open(paf) as f:
        for line in f:
            a = line.split("\t", 12)
            if len(a) < 12:
                continue
            cls = a[5].split("#", 1)[1] if "#" in a[5] else "Unknown"
            if cls.split("/")[0] in NONTE_CLASSES:
                continue
            hits[int(a[0][1:])].append((int(a[2]), int(a[3])))
    frac[:] = 0.0
    for i, h in hits.items():
        iv = IntervalSet([x[0] for x in h], [x[1] for x in h])
        frac[i] = iv.total / max(1, lens[i])
    info.update(status="ok", n_with_hits=len(hits))
    for p in (fa, paf):
        try:
            os.unlink(p)
        except OSError:
            pass
    return frac, info


def drop_overlapping_source1(pav, s1, slop=500):
    """PAV rows overlapping (+-500 bp) a Source-1 event of similar size (ratio 0.5-2) are dropped."""
    keep = np.ones(len(pav["s"]), bool)
    for ci in np.unique(pav["chrom"]):
        m = np.nonzero(pav["chrom"] == ci)[0]
        k = np.nonzero(s1["chrom"] == ci)[0]
        if len(k) == 0:
            continue
        o = k[np.argsort(s1["s"][k])]
        ss, ee, LL = s1["s"][o], s1["e"][o], s1["L"][o]
        emax = np.maximum.accumulate(ee)
        for i in m:
            a, b, L = pav["s"][i] - slop, pav["e"][i] + slop, pav["L"][i]
            hi = np.searchsorted(ss, b, "left")
            lo = np.searchsorted(emax, a, "right")
            for j in range(lo, hi):
                if ee[j] > a and 0.5 <= LL[j] / max(L, 1) <= 2.0:
                    keep[i] = False
                    break
    return keep


def concat_events(*evs):
    evs = [e for e in evs if e is not None and len(e["s"])]
    keys = ("chrom", "s", "e", "L", "te", "te_max", "kind", "source", "n_carriers")
    out = {}
    for k in keys:
        out[k] = np.concatenate([np.asarray(e.get(k, np.full(len(e["s"]), np.nan)), float if k in ("te", "te_max") else np.int64)
                                 for e in evs])
    return out


# ----------------------------------------------------------------------------- per-bin features & tiers
def _expand(ev, genome, mask):
    """(global bin index, event row) for every L128 bin overlapped by each selected event."""
    idx = np.nonzero(mask)[0]
    if len(idx) == 0:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    ci = ev["chrom"][idx].astype(int)
    off = np.array([genome.off[CHROMS[c]] for c in range(len(CHROMS))])[ci]
    nbc = np.array([genome.nb[CHROMS[c]] for c in range(len(CHROMS))])[ci]
    b0 = np.minimum(ev["s"][idx] // BIN, nbc - 1)
    b1 = np.minimum(np.maximum(ev["e"][idx] - 1, ev["s"][idx]) // BIN, nbc - 1)
    n = (b1 - b0 + 1).astype(np.int64)
    rep = np.repeat(np.arange(len(idx)), n)
    within = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
    return off[rep] + b0[rep] + within, idx[rep]


def _window(genome, x, w, op):
    """Sliding sum/max over +-w bins within each chromosome."""
    out = np.zeros_like(x, dtype=float)
    for c in CHROMS:
        sl = genome.sl(c)
        v = x[sl].astype(float)
        n = len(v)
        if op == "sum":
            cs = np.r_[0, np.cumsum(v)]
            lo = np.maximum(np.arange(n) - w, 0)
            hi = np.minimum(np.arange(n) + w + 1, n)
            out[sl] = cs[hi] - cs[lo]
        else:
            pad = np.r_[np.full(w, -np.inf), v, np.full(w, -np.inf)]
            st = np.lib.stride_tricks.sliding_window_view(pad, 2 * w + 1)
            out[sl] = st.max(1)
    return out


def bin_tiers(ev, genome, w_bins=5, dl_min=200, w_t3_bins=5):
    """Strictly exclusive tiers per L128 bin.  NaN te_frac counts as 'unknown' (>= 0.10, < 0.80)."""
    te = ev["te"]
    tef = np.where(np.isfinite(te), te, 0.5)
    L = ev["L"]
    any50 = L >= 50
    masks = dict(any50=any50,
                 te10=any50 & (tef >= 0.10),
                 te80=(L >= dl_min) & (tef >= 0.80),
                 te50=(L >= dl_min) & (tef >= 0.50),
                 chim=any50 & (tef >= 0.10) & (tef < 0.80),
                 nonte=(L >= dl_min) & (tef < 0.10))
    cnt = {}
    for k, m in masks.items():
        b, _ = _expand(ev, genome, m)
        cnt[k] = np.bincount(b, minlength=genome.n).astype(float)
    win = {k: _window(genome, v, w_t3_bins if k == "any50" else w_bins, "sum") for k, v in cnt.items()}
    t1 = win["te80"] > 0
    chim = ~t1 & (win["chim"] > 0)
    t2 = ~t1 & ~chim & (win["te10"] == 0) & (win["nonte"] > 0)
    t3 = win["any50"] == 0
    tier = np.full(genome.n, "Unassigned", dtype=object)
    tier[t3] = "Tier3_Pure_SNP"
    tier[t2] = "Tier2_NonTE_PAV"
    tier[chim] = "Chimeric_PAV"
    tier[t1] = "Tier1_TE_PAV"
    assert not (t1 & t3).any() and not (t2 & t3).any() and not (chim & t3).any()
    broad = win["te50"] > 0
    # length features (all events >= 50 bp in the window)
    b, r = _expand(ev, genome, any50)
    mx = np.zeros(genome.n)
    np.maximum.at(mx, b, L[r].astype(float))
    st_bins = np.zeros(genome.n)
    idx = np.nonzero(any50)[0]
    if len(idx):
        ci = ev["chrom"][idx].astype(int)
        off = np.array([genome.off[CHROMS[c]] for c in range(len(CHROMS))])[ci]
        nbc = np.array([genome.nb[CHROMS[c]] for c in range(len(CHROMS))])[ci]
        np.add.at(st_bins, off + np.minimum(ev["s"][idx] // BIN, nbc - 1), L[idx].astype(float))
    return dict(tier=tier, tier1_broad=broad, max_dl=_window(genome, mx, w_bins, "max"),
                sum_dl=_window(genome, st_bins, w_bins, "sum"), counts={k: v for k, v in win.items()})
