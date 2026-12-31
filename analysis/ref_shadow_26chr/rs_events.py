"""Polymorphic structural-event catalogue (Source 1 = 30 assemblies, Source 2 = graph PAV VCF),
TE fractions (panEDTA2), and strictly exclusive 3-tier assignment of L128 20 kb bins.

Event table (dict of numpy arrays, one row per event, L128 coordinates, 0-based half open):
  chrom (int16 CHROM_INDEX), s, e (insertions: e = s + 1), L (allele length difference, bp),
  te (TE fraction; NaN = unknown), te_max, source (0 clusters.tsv, 1 PAF CIGAR, 2 PAF gap, 3 PAV VCF),
  kind (0 = D/ref_present, 1 = I/nonref_insert), n_carriers, af (PAV allele frequency in L; NaN otherwise),
  seq_id (PAV inserted ALT core sequence id; -1 otherwise).  Every loader / merger returns this full key set
  (typed 0-length arrays when empty; see empty_event_table).
"""
import gzip
import os
import re
import subprocess
from collections import defaultdict

import numpy as np

from rs_common import (BIN, CHROM_INDEX, CHROMS, CLUSTERS, MINIMAP2, NONTE_CLASSES, PAV_VCF, TE_LIB, bare_or_none,
                       expand_ranges, log, out_path, paint_bins, te_gff)
from rs_liftover import IntervalSet

TARGET_RE = re.compile(r'Target "?Motif:([^"\s]+)')
SRC_CLUSTERS, SRC_PAF, SRC_GAP, SRC_PAV = 0, 1, 2, 3

EV_TYPES = dict(chrom=np.int64, s=np.int64, e=np.int64, L=np.int64, te=np.float64, te_max=np.float64,
                kind=np.int64, source=np.int64, n_carriers=np.int64, af=np.float64, seq_id=np.int64)
EV_DEFAULT = dict(te=np.nan, te_max=np.nan, n_carriers=-1, af=np.nan, seq_id=-1, source=-1)


def empty_event_table(with_sample=False):
    """Canonical 0-row event table (every key, fixed dtype)."""
    ev = {k: np.zeros(0, t) for k, t in EV_TYPES.items()}
    if with_sample:
        ev["sample"] = np.zeros(0, dtype=object)
    return ev


def _table(cols, with_sample=False):
    """Typed event table from columns (lists or arrays); missing optional keys get their defaults."""
    n = len(cols["s"]) if "s" in cols else 0
    if n == 0:
        return empty_event_table(with_sample)
    ev = {}
    for k, t in EV_TYPES.items():
        if k in cols:
            ev[k] = np.asarray(cols[k]).astype(t)
        elif k in EV_DEFAULT:
            ev[k] = np.full(n, EV_DEFAULT[k], t)
        else:
            raise KeyError(f"event table: missing required column {k}")
        if len(ev[k]) != n:
            raise ValueError(f"event table: column {k} has {len(ev[k])} rows, expected {n}")
    if with_sample:
        ev["sample"] = np.asarray(cols["sample"], dtype=object)
    return ev


def n_events(ev):
    return 0 if ev is None else int(len(ev["s"]))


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
def load_clusters(path=None):
    rows = defaultdict(list)
    with open(CLUSTERS if path is None else path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in f:
            if not line.strip():
                continue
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
            rows["source"].append(SRC_CLUSTERS)
    return _table(rows)


# ----------------------------------------------------------------------------- Source 1b: PAF CIGAR events
def paf_sample_events(s, chrom_res, te_ref, te_own):
    """Raw per-sample events: EVERY CIGAR D/I >= 50 bp (no length band is skipped: 2-50 kb InDels that the
    stage-0 clusters.tsv filters dropped are recovered here), plus co-linear gaps 50 bp - 100 kb."""
    R = defaultdict(list)
    for c, d in chrom_res.items():
        ci = CHROM_INDEX[c]
        D, I = d["D"], d["I"]
        if len(D):
            L = D[:, 1] - D[:, 0]
            k = L >= 50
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
            k = L >= 50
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
        return empty_event_table(with_sample=True)
    cols = {k: np.concatenate(v) for k, v in R.items()}
    n = len(cols["s"])
    cols["te_max"] = cols["te"]
    cols["n_carriers"] = np.ones(n, np.int64)
    cols["sample"] = np.full(n, s, dtype=object)
    return _table(cols, with_sample=True)


def merge_events(evs, tol_ins=100):
    """Merge events of the same kind that overlap (D) or whose junctions lie within tol_ins bp (I)
    across assemblies: span = union, L = max, te = carrier-mean, te_max = max, n_carriers = #samples."""
    evs = [e for e in evs if n_events(e)]
    if not evs:
        return empty_event_table()
    A = {k: np.concatenate([e[k] for e in evs]) for k in ("chrom", "s", "e", "L", "te", "kind", "source")}
    smp = np.concatenate([e["sample"] for e in evs]).astype(str)
    _, scode_all = np.unique(smp, return_inverse=True)
    scode_all = np.asarray(scode_all, np.int64).ravel()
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
            tsum = np.bincount(gid, weights=np.nan_to_num(te, nan=0.0), minlength=ng)
            tfin = np.bincount(gid, weights=np.isfinite(te).astype(float), minlength=ng)
            tmax = np.full(ng, -np.inf)
            np.maximum.at(tmax, gid, np.nan_to_num(te, nan=-np.inf))
            pair = np.unique(gid.astype(np.int64) * 65536 + scode_all[o])
            ncar = np.bincount(pair // 65536, minlength=ng)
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
    return _table({k: np.concatenate(v) for k, v in out.items()})


# ----------------------------------------------------------------------------- Source 2: PAV VCF
def _gt_alleles(x, cache):
    """Diploid GT -> (a1, a2) allele indices (FORMAT fields after ':' ignored); (-1, -1) if missing."""
    g = x.split(":", 1)[0].replace("|", "/").split("/")
    if len(g) != 2 or not all(p.isdigit() for p in g):
        v = (-1, -1)
    else:
        v = (int(g[0]), int(g[1]))
    cache[x] = v
    return v


def trim_alleles(ref, alt):
    """Strip the shared prefix, then the shared suffix (never past the prefix).
    Returns (prefix_len, ref_core, alt_core)."""
    n = min(len(ref), len(alt))
    p = 0
    while p < n and ref[p] == alt[p]:
        p += 1
    r, a = ref[p:], alt[p:]
    k = 0
    m = min(len(r), len(a))
    while k < m and r[-1 - k] == a[-1 - k]:
        k += 1
    if k:
        r, a = r[:len(r) - k], a[:len(a) - k]
    return p, r, a


def parse_pav_vcf(path=None, min_dl=50, min_callrate_L=0.80, af_lo=0.01, af_hi=0.99, min_seq=50):
    """Per-ALT events from the graph PAV VCF.

    For every ALT allele a of a PASS record: anchors trimmed (shared prefix, then suffix), dL_a =
    len(alt_core) - len(ref_core); kept when |dL_a| >= 50, the record's genotype call rate in L samples is
    >= 0.80 and AF_a (copies of allele a / called L alleles) is within [0.01, 0.99].
    Deletion: [pos0 + prefix, + len(ref_core)).  Insertion: junction s = pos0 + prefix, e = s + max(1,
    len(ref_core)); its alt_core (if >= 50 bp and longer than ref_core) is stored once in `seqs` for the
    minimap2 TE classification (identical cores share one seq_id)."""
    rows = defaultdict(list)
    seqs = {}
    gtc = {}
    st = dict(n_records=0, n_pass=0, n_alleles=0, n_symbolic=0, n_alleles_dl50=0, n_callrate_fail=0,
              n_alleles_poly=0, n_multiallelic_records=0)
    samples, isL = None, None
    with gzip.open(PAV_VCF if path is None else path, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                samples = line.rstrip("\n").split("\t")[9:]
                isL = np.array([x[0] == "L" for x in samples])
                continue
            st["n_records"] += 1
            a = line.split("\t", 9)
            if a[6] != "PASS":
                continue
            st["n_pass"] += 1
            c = bare_or_none(a[0])
            if c is None:
                continue
            ref, alts = a[3], a[4].split(",")
            if len(alts) > 1:
                st["n_multiallelic_records"] += 1
            pos0 = int(a[1]) - 1
            cand = []
            for ai, alt in enumerate(alts, start=1):
                st["n_alleles"] += 1
                if alt.startswith("<") or alt in ("*", ".") or "[" in alt or "]" in alt:
                    st["n_symbolic"] += 1
                    continue
                p, rc, ac = trim_alleles(ref, alt)
                dl = len(ac) - len(rc)
                if abs(dl) < min_dl:
                    continue
                st["n_alleles_dl50"] += 1
                cand.append((ai, p, rc, ac, dl))
            if not cand:
                continue
            g = a[9].rstrip("\n").split("\t")
            al = np.array([gtc[x] if x in gtc else _gt_alleles(x, gtc) for x in g], np.int64).reshape(len(g), 2)
            called = (al >= 0).all(1)
            cL = called & isL
            if isL.sum() == 0 or cL.sum() / isL.sum() < min_callrate_L:
                st["n_callrate_fail"] += 1
                continue
            aL = al[cL].ravel()
            cnt = np.bincount(aL, minlength=len(alts) + 1)
            nall = 2 * int(cL.sum())
            for ai, p, rc, ac, dl in cand:
                af = float(cnt[ai]) / nall
                if not (af_lo <= af <= af_hi):
                    continue
                st["n_alleles_poly"] += 1
                s0 = pos0 + p
                rows["chrom"].append(CHROM_INDEX[c])
                rows["L"].append(abs(dl))
                rows["af"].append(af)
                rows["s"].append(s0)
                if dl < 0:
                    rows["kind"].append(0)
                    rows["e"].append(s0 + len(rc))
                    rows["seq_id"].append(-1)
                else:
                    rows["kind"].append(1)
                    rows["e"].append(s0 + max(1, len(rc)))
                    if len(ac) >= min_seq and len(ac) > len(rc):
                        rows["seq_id"].append(seqs.setdefault(ac, len(seqs)))
                    else:
                        rows["seq_id"].append(-1)
                rows["source"].append(SRC_PAV)
    if samples is None:
        raise RuntimeError(f"{path or PAV_VCF}: no #CHROM header")
    return _table(rows), seqs, st


def minimap2_te_frac(seqs, threads, tag, timeout=600):
    """Fraction of each ALT core covered by panEDTA2 TE consensus hits (non-TE classes ignored).
    Zero alignments -> 0.0.  A missing binary, non-zero exit or timeout raises RuntimeError (never a
    fabricated value).  Temporary files live under OUT_ROOT/tmp with a per-run tag."""
    frac = np.zeros(len(seqs))
    info = dict(n_seqs=len(seqs), minimap2=MINIMAP2, threads=int(threads), timeout_s=int(timeout))
    if not seqs:
        info["status"] = "no_sequences"
        return frac, info
    if not (os.path.isfile(MINIMAP2) and os.access(MINIMAP2, os.X_OK)):
        raise RuntimeError(f"minimap2 not executable: {MINIMAP2}")
    fa = out_path("tmp", f"pav_alt_{tag}.fa")
    paf = out_path("tmp", f"pav_alt_{tag}.paf")
    with open(fa, "w") as f:
        for sq, i in seqs.items():
            f.write(f">s{i}\n{sq}\n")
    # deduplicated ALT cores vs the TE library; --secondary=no: distinct query segments still get their own
    # primary hits, so the covered-fraction union is unchanged while the output stays small (< 30 s expected)
    cmd = [MINIMAP2, "-t", str(max(1, int(threads))), "-x", "asm20", "-c", "--secondary=no", str(TE_LIB), str(fa)]
    info["cmd"] = " ".join(cmd)
    try:
        with open(paf, "w") as fo:
            pr = subprocess.run(cmd, stdout=fo, stderr=subprocess.PIPE, timeout=timeout)
    except subprocess.TimeoutExpired as e:
        raise RuntimeError(f"minimap2 timed out after {timeout} s: {info['cmd']}") from e
    except OSError as e:
        raise RuntimeError(f"minimap2 could not run: {e}") from e
    info["returncode"] = pr.returncode
    if pr.returncode != 0:
        raise RuntimeError(f"minimap2 exited {pr.returncode}: {pr.stderr.decode(errors='replace')[-800:]}")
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
    for i, h in hits.items():
        iv = IntervalSet([x[0] for x in h], [x[1] for x in h])
        frac[i] = iv.total / max(1, lens[i])
    info.update(status="ok", n_with_hits=len(hits))
    for pth in (fa, paf):
        os.unlink(pth)
    return frac, info


def subset_events(ev, keep):
    return {k: v[keep] for k, v in ev.items()}


def concat_events(*evs):
    evs = [e for e in evs if n_events(e)]
    if not evs:
        return empty_event_table()
    cols = {}
    for k, t in EV_TYPES.items():
        cols[k] = np.concatenate([np.asarray(e[k], t) if k in e else np.full(n_events(e), EV_DEFAULT[k], t)
                                  for e in evs])
    return _table(cols)


def merge_loci(ev, slop=500):
    """Cross-source same-locus merge used ONLY for event counts and sum_dL (avoids counting one event present
    in PAF, clusters.tsv and the PAV VCF two or three times).  Events of the same chromosome and kind whose
    spans lie within `slop` bp are one locus: span = union, L = max, te = te_max = max over members (NaN only
    if all members are NaN), n_carriers = max, af = max, source = min, seq_id = -1.  High-te evidence is never
    lost; tier masks do NOT use this table (bin_tiers paints the raw union)."""
    if not n_events(ev):
        return empty_event_table()
    te_all = np.fmax(ev["te"], ev["te_max"])
    out = defaultdict(list)
    for kind in (0, 1):
        for ci in np.unique(ev["chrom"]):
            m = np.nonzero((ev["kind"] == kind) & (ev["chrom"] == ci))[0]
            if len(m) == 0:
                continue
            o = m[np.lexsort((ev["e"][m], ev["s"][m]))]
            s, e = ev["s"][o], ev["e"][o]
            pm = np.maximum.accumulate(e)
            gid = np.cumsum(np.r_[True, s[1:] > pm[:-1] + slop]) - 1
            ng = int(gid[-1]) + 1

            def red(x, fn, init, dt):
                r = np.full(ng, init, dt)
                fn.at(r, gid, x)
                return r
            tmax = red(np.nan_to_num(te_all[o], nan=-np.inf), np.maximum, -np.inf, np.float64)
            amax = red(np.nan_to_num(ev["af"][o], nan=-np.inf), np.maximum, -np.inf, np.float64)
            out["chrom"].append(np.full(ng, ci))
            out["s"].append(red(s, np.minimum, np.iinfo(np.int64).max, np.int64))
            out["e"].append(red(e, np.maximum, np.iinfo(np.int64).min, np.int64))
            out["L"].append(red(ev["L"][o], np.maximum, 0, np.int64))
            tm = np.where(np.isfinite(tmax), tmax, np.nan)
            out["te"].append(tm)
            out["te_max"].append(tm.copy())
            out["kind"].append(np.full(ng, kind))
            out["n_carriers"].append(red(ev["n_carriers"][o], np.maximum, -1, np.int64))
            out["af"].append(np.where(np.isfinite(amax), amax, np.nan))
            out["source"].append(red(ev["source"][o], np.minimum, np.iinfo(np.int64).max, np.int64))
    return _table({k: np.concatenate(v) for k, v in out.items()})


# ----------------------------------------------------------------------------- per-bin features & tiers
def paint(ev, genome, mask, w_bp):
    """(global bin, event row) for every L128 bin b whose window [b*BIN - w_bp, (b+1)*BIN + w_bp)
    overlaps the selected event [s, e): exact two-sided painting b_lo = max(0, (s - W) // BIN),
    b_hi = min(nb - 1, (e + W - 1) // BIN)."""
    idx = np.nonzero(mask)[0]
    if len(idx) == 0:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    offs = np.array([genome.off[c] for c in CHROMS], np.int64)
    nbs = np.array([genome.nb[c] for c in CHROMS], np.int64)
    ci = ev["chrom"][idx].astype(np.int64)
    lo, hi = paint_bins(ev["s"][idx], ev["e"][idx], nbs[ci], int(w_bp))
    flat, rows = expand_ranges(lo, hi)
    return offs[ci][rows] + flat, idx[rows]


def _window(genome, x, w, op):
    """Sliding sum/max over +-w bins within each chromosome (used for flank multi-mapping features)."""
    out = np.zeros_like(x, dtype=float)
    for c in CHROMS:
        sl = genome.sl(c)
        v = x[sl].astype(float)
        n = len(v)
        if n == 0:
            continue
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


def _te_eff(ev):
    """Per-event TE fraction used for the tier masks: fmax(te, te_max) (merged rows keep their highest member).
    NaN (unknown: no finite te on any member) is KEPT as NaN: it never qualifies for Tier1 / Tier1_broad /
    Tier2 (finite te required) and it blocks Tier2 like a te >= 0.10 event, so such bins land in Bucket 4."""
    return np.fmax(np.asarray(ev["te"], float), np.asarray(ev["te_max"], float))


TIER1, TIER2, TIER3 = "Tier1_TE_PAV", "Tier2_NonTE_PAV", "Tier3_Pure_SNP"
BUCKET4 = "Bucket4_Chimeric_or_Subthreshold_SV"
TIER_LABELS = (TIER1, TIER2, TIER3, BUCKET4)


def _paint_any(ev, genome, m, w_bp):
    """Per-bin count of DISTINCT (chrom, s, e) intervals among the selected rows within +-w_bp.  Collapsing
    identical intervals inside one mask is exact for 'any overlap' and keeps the raw union small."""
    idx = np.nonzero(m)[0]
    if len(idx):
        key = np.stack([ev["chrom"][idx], ev["s"][idx], ev["e"][idx]], 1)
        _, first = np.unique(key, axis=0, return_index=True)
        mm = np.zeros(len(m), bool)
        mm[idx[first]] = True
    else:
        mm = m
    b, _ = paint(ev, genome, mm, w_bp)
    return np.bincount(b, minlength=genome.n).astype(float)[:genome.n]


def bin_tiers(ev, genome, w_bins=5, dl_min=200, w_t3_bins=5, summary_ev=None, te_cut=0.80):
    """Four mutually exclusive, exhaustive buckets per L128 bin (exact two-sided painting), computed from `ev` =
    the UNMERGED raw union of every qualifying event (clusters.tsv + all per-assembly PAF >= 50 bp + PASS PAV
    >= 50 bp; no cross-source dedup).  W_prox = w_bins * 20 kb, W_t3 = max(W_prox, w_t3_bins * 20 kb = 100 kb);
    te = fmax(te, te_max), NaN = unknown.
      1) Tier1_TE_PAV     +-W_prox overlaps >= 1 event with dL >= dL_min and finite te >= te_cut (0.80;
                          Tier1_broad: 0.50).
      2) Tier3_Pure_SNP   +-W_t3 overlaps ZERO events with dL >= 50 (any te, NaN included).
      3) Tier2_NonTE_PAV  not 1, not 2, +-W_prox overlaps >= 1 event with dL >= dL_min and finite te < 0.10 AND
                          ZERO events with dL >= 50 and (te >= 0.10 or te NaN).
      4) Bucket4_Chimeric_or_Subthreshold_SV  every other bin: chimeric 0.10 <= te < te_cut at dL >= dL_min,
                          only short 50 <= dL < dL_min SVs within +-W_prox (whatever their te, e.g. 100 bp
                          te 0.90 at dL_min 200), SVs only at W_prox..100 kb, or NaN te.  Reported in the tier
                          audit, excluded from the Tier 1/2/3 OR / shadow contrasts.
    max_dl from `ev`; sum_dl from `summary_ev` (the merge_loci table; defaults to ev)."""
    tef = _te_eff(ev)
    fin = np.isfinite(tef)
    L = ev["L"]
    any50 = L >= 50
    W = int(w_bins) * BIN
    Wt3 = max(int(w_bins), int(w_t3_bins)) * BIN
    with np.errstate(invalid="ignore"):
        masks = dict(te_min=(L >= dl_min) & fin & (tef >= te_cut),
                     te_broad=(L >= dl_min) & fin & (tef >= 0.50),
                     te_or_nan50=any50 & (~fin | (tef >= 0.10)),
                     nonte_min=(L >= dl_min) & fin & (tef < 0.10))
    cnt = {k: _paint_any(ev, genome, m, W) for k, m in masks.items()}
    cnt["any_sv50"] = _paint_any(ev, genome, any50, Wt3)
    t1 = cnt["te_min"] > 0
    t3 = ~t1 & (cnt["any_sv50"] == 0)
    t2 = ~t1 & ~t3 & (cnt["nonte_min"] > 0) & (cnt["te_or_nan50"] == 0)
    b4 = ~t1 & ~t3 & ~t2
    tier = np.full(genome.n, BUCKET4, dtype=object)
    tier[t3] = TIER3
    tier[t2] = TIER2
    tier[t1] = TIER1
    if (t1 & (cnt["any_sv50"] == 0)).any():
        raise AssertionError("tier exclusivity violated (W_prox must not exceed W_t3)")
    if int(t1.sum() + t2.sum() + t3.sum() + b4.sum()) != genome.n:
        raise AssertionError("tier buckets are not exhaustive / exclusive")
    broad = cnt["te_broad"] > 0
    b, r = paint(ev, genome, any50, W)
    mx = np.zeros(genome.n)
    np.maximum.at(mx, b, L[r].astype(float))
    S = ev if summary_ev is None else summary_ev
    bs, rs = paint(S, genome, S["L"] >= 50, W)
    sm = np.bincount(bs, weights=S["L"][rs].astype(float), minlength=genome.n)[:genome.n]
    return dict(tier=tier, tier1_broad=broad, max_dl=mx, sum_dl=sm, counts=cnt)


def tier_audit(T, mask):
    """Bucket counts over the bins in `mask` (e.g. Layer-0 clean); asserts sum == mask.sum()."""
    lab = T["tier"][np.asarray(mask, bool)]
    out = {t: int((lab == t).sum()) for t in TIER_LABELS}
    out["n_total"] = int(len(lab))
    if sum(out[t] for t in TIER_LABELS) != out["n_total"]:
        raise AssertionError(f"tier audit: buckets {out} do not sum to N")
    return out
