"""Base-exact, symmetric PAF CIGAR liftover between L128 (target) and each own assembly (query).

PAF orientation (checked in stage-0): query = own assembly, target = L128, bare chromosome names.
  * CIGAR D = bases present in L128, absent in own  (target-only)
  * CIGAR I = bases present in own, absent in L128  (query-only)

Primary syntenic index: tp:A:P, qname == tname, mapq >= 20, min(qe-qs, te-ts) >= 10 kb.
A position is mapped only when exactly ONE primary block covers it (depth computed from all
blocks on the chromosome -> no idx+-2 blind spot), and it is not inside a D (fwd) / I (rev)
run of >= 50 bp.  Positions inside shorter gaps map to the junction.

Base-exact convention (0-based): in a match run starting at target t0 / query-walk w0,
target base t0+k <-> query-walk w0+k; query base = qs + w (plus) or qe - 1 - w (minus).
These maps are exact inverses inside match runs.

`LegacyLift` is a verbatim port of update_dual_coord_29samples.Lift (mapq >= 5, aln >= 4 kb,
idx+-2 best overlap, block-linear interpolation), used ONLY for the A01 bridge check.
"""
import bisect
import os
import re
import subprocess
from collections import defaultdict

import numpy as np

from rs_common import (BIN, GAP_MIN, LEGACY_ALN, LEGACY_MAPQ, PAF_CACHE_RO, PAF_INV_MIN_LEN, PAF_MIN_MAPQ,
                       PAF_MIN_SPAN, S1_CHAIN, ZSTD, bare_or_none)

OP_M, OP_I, OP_D = 0, 1, 2
_NUM = re.compile(rb"\d+")
_LUT = np.full(256, 255, np.uint8)
for _c in b"M=X":
    _LUT[_c] = OP_M
_LUT[ord("I")] = OP_I
for _c in b"DN":
    _LUT[_c] = OP_D
_CS = re.compile(r"([:=*+\-~])([0-9]+|[A-Za-z]+)")
BIG = np.int64(1) << np.int64(33)       # composite key stride (> any chromosome length)

ST_OK, ST_NOBLOCK, ST_AMBIG, ST_GAP = 0, 1, 2, 3


# ----------------------------------------------------------------------------- CIGAR parsing
def parse_cg(cg):
    b = cg.encode() if isinstance(cg, str) else cg
    lens = np.array(_NUM.findall(b), dtype=np.int64)
    ops = np.frombuffer(_NUM.sub(b"", b), dtype=np.uint8)
    if len(ops) != len(lens):
        raise ValueError("malformed cg:Z: string")
    codes = _LUT[ops]
    keep = codes != 255                  # S/H/P never advance both sequences in PAF
    return codes[keep], lens[keep]


def parse_cs(cs):
    codes, lens, run = [], [], 0
    for op, val in _CS.findall(cs):
        if op == ":":
            run += int(val)
        elif op == "=":
            run += len(val)
        elif op == "*":
            run += 1
        else:
            if run:
                codes.append(OP_M)
                lens.append(run)
                run = 0
            if op == "+":
                codes.append(OP_I)
                lens.append(len(val))
            elif op == "-":
                codes.append(OP_D)
                lens.append(len(val))
            else:
                codes.append(OP_D)
                lens.append(int(re.sub(r"\D", "", val) or 0))
    if run:
        codes.append(OP_M)
        lens.append(run)
    return np.array(codes, np.uint8), np.array(lens, np.int64)


def parse_paf_fields(line):
    f = line.rstrip("\r\n").split("\t")
    if len(f) < 12:
        raise ValueError("PAF line has < 12 columns")
    rec = dict(qname=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4], tname=f[5],
               tlen=int(f[6]), ts=int(f[7]), te=int(f[8]), mapq=int(f[11]), tp=None, cg=None, cs=None)
    for t in f[12:]:
        k = t[:5]
        if k == "tp:A:":
            rec["tp"] = t[5:]
        elif k == "cg:Z:":
            rec["cg"] = t[5:]
        elif k == "cs:Z:":
            rec["cs"] = t[5:]
    return rec


def is_primary_syntenic(rec):
    return (rec["tp"] == "P" and rec["qname"] == rec["tname"] and rec["mapq"] >= PAF_MIN_MAPQ
            and min(rec["qe"] - rec["qs"], rec["te"] - rec["ts"]) >= PAF_MIN_SPAN)


# ----------------------------------------------------------------------------- interval sets
class IntervalSet:
    """Merged half-open intervals with O(log n) covered-bp queries (vectorised)."""

    def __init__(self, starts, ends):
        s = np.asarray(starts, np.int64)
        e = np.asarray(ends, np.int64)
        k = e > s
        s, e = s[k], e[k]
        o = np.argsort(s, kind="stable")
        s, e = s[o], e[o]
        if len(s):
            pm = np.maximum.accumulate(e)
            new = np.r_[True, s[1:] > pm[:-1]]
            gid = np.cumsum(new) - 1
            ms = s[new]
            me = np.zeros(len(ms), np.int64)
            np.maximum.at(me, gid, e)
        else:
            ms = me = np.zeros(0, np.int64)
        self.s, self.e = ms, me
        self.cum = np.r_[0, np.cumsum(me - ms)]

    def __len__(self):
        return len(self.s)

    def cov_upto(self, x):
        x = np.asarray(x, np.int64)
        if len(self.s) == 0:                       # empty set: nothing covered anywhere
            return np.zeros(x.shape, np.int64)
        k = np.searchsorted(self.s, x, "right")
        full = self.cum[k]
        last = np.where(k > 0, self.e[np.maximum(k - 1, 0)], 0)
        over = np.where(k > 0, np.maximum(last - x, 0), 0)
        return full - over

    def covered(self, a, b):
        if len(self.s) == 0:
            return np.zeros(np.broadcast(np.asarray(a), np.asarray(b)).shape, np.int64)
        return self.cov_upto(b) - self.cov_upto(a)

    @property
    def total(self):
        return int(self.cum[-1]) if len(self.cum) else 0


def depth_ge(starts, ends, k):
    """Half-open segments where >= k of the intervals overlap."""
    s = np.sort(np.asarray(starts, np.int64))
    e = np.sort(np.asarray(ends, np.int64))
    pts = np.unique(np.r_[s, e])
    if len(pts) < 2:
        return IntervalSet([], [])
    d = np.searchsorted(s, pts, "right") - np.searchsorted(e, pts, "right")
    m = d[:-1] >= k
    return IntervalSet(pts[:-1][m], pts[1:][m])


def per_bin_covered(iset, nb):
    if nb <= 0:
        return np.zeros(0, np.int64)
    edges = np.arange(nb + 1, dtype=np.int64) * BIN
    c = iset.cov_upto(edges)
    return np.diff(c)


# ----------------------------------------------------------------------------- the index
class CigarIndex:
    """Per-chromosome primary syntenic blocks with target- and query-walk op tables."""

    def __init__(self):
        self.ch = {}

    @staticmethod
    def _tables(rec, codes, lens):
        tadv = np.where(codes == OP_I, 0, lens)
        qadv = np.where(codes == OP_D, 0, lens)
        t0 = rec["ts"] + np.r_[0, np.cumsum(tadv)[:-1]]
        w0 = np.r_[0, np.cumsum(qadv)[:-1]]
        if rec["ts"] + int(tadv.sum()) != rec["te"]:
            raise ValueError(f"CIGAR target length mismatch {rec['tname']}:{rec['ts']}-{rec['te']}")
        if int(qadv.sum()) != rec["qe"] - rec["qs"]:
            raise ValueError(f"CIGAR query length mismatch {rec['qname']}:{rec['qs']}-{rec['qe']}")
        return t0, w0, tadv, qadv

    def add_blocks(self, recs):
        """recs: list of (rec, codes, lens) primary syntenic blocks."""
        by = defaultdict(list)
        for r in recs:
            by[r[0]["tname"]].append(r)
        for c, lst in by.items():
            lst.sort(key=lambda r: (r[0]["ts"], r[0]["te"]))
            B = dict(qs=[], qe=[], ts=[], te=[], sg=[])
            T = dict(k=[], t=[], w=[], n=[], c=[])
            Q = dict(k=[], t=[], w=[], n=[], c=[])
            for bi, (rec, codes, lens) in enumerate(lst):
                t0, w0, tadv, qadv = self._tables(rec, codes, lens)
                for nm, v in (("qs", rec["qs"]), ("qe", rec["qe"]), ("ts", rec["ts"]), ("te", rec["te"]),
                              ("sg", 1 if rec["strand"] == "+" else -1)):
                    B[nm].append(v)
                mt = codes != OP_I
                mq = codes != OP_D
                for D, m in ((T, mt), (Q, mq)):
                    D["k"].append(np.full(int(m.sum()), bi, np.int64))
                    D["t"].append(t0[m])
                    D["w"].append(w0[m])
                    D["n"].append(lens[m])
                    D["c"].append(codes[m])
            ent = {k: np.array(v, np.int64) for k, v in B.items()}
            for pre, D in (("T", T), ("Q", Q)):
                for k, v in D.items():
                    ent[pre + k] = np.concatenate(v) if v else np.zeros(0, np.int64)
            ent["Tkey"] = ent["Tk"] * BIG + ent["Tt"]
            ent["Qkey"] = ent["Qk"] * BIG + ent["Qw"]
            self.ch[c] = ent
            self._finish(c)

    def _finish(self, c):
        e = self.ch[c]
        for ax, (s, en) in (("t", ("ts", "te")), ("q", ("qs", "qe"))):
            st, nd = e[s], e[en]
            o = np.argsort(st, kind="stable")
            ss, ee = st[o], nd[o]
            pm = np.maximum.accumulate(ee) if len(ee) else ee
            arg = np.where(ee == pm, np.arange(len(ee)), 0)
            arg = np.maximum.accumulate(arg) if len(arg) else arg
            e[f"{ax}_ss"], e[f"{ax}_se"] = ss, np.sort(nd)
            e[f"{ax}_order"], e[f"{ax}_arg"] = o, arg

    def _cover(self, e, ax, x):
        ss, se = e[f"{ax}_ss"], e[f"{ax}_se"]
        depth = np.searchsorted(ss, x, "right") - np.searchsorted(se, x, "right")
        k = np.searchsorted(ss, x, "right") - 1
        blk = np.where(k >= 0, e[f"{ax}_order"][e[f"{ax}_arg"][np.maximum(k, 0)]], -1)
        return depth, blk

    def fwd(self, chrom, p):
        """L128 (target) positions -> own (query) positions on the same chromosome name."""
        p = np.asarray(p, np.int64)
        out = np.full(len(p), np.nan)
        stt = np.full(len(p), ST_NOBLOCK, np.int8)
        e = self.ch.get(chrom)
        if e is None or len(p) == 0:
            return out, stt
        depth, blk = self._cover(e, "t", p)
        stt[depth >= 2] = ST_AMBIG
        m = np.nonzero(depth == 1)[0]
        if len(m):
            b = blk[m]
            j = np.searchsorted(e["Tkey"], b * BIG + p[m], "right") - 1
            off = p[m] - e["Tt"][j]
            code, n = e["Tc"][j], e["Tn"][j]
            w = np.where(code == OP_M, e["Tw"][j] + off, e["Tw"][j])
            gap = (code == OP_D) & (n >= GAP_MIN)
            q = np.where(e["sg"][b] > 0, e["qs"][b] + w, e["qe"][b] - 1 - w).astype(float)
            q[gap] = np.nan
            out[m] = q
            stt[m] = np.where(gap, ST_GAP, ST_OK)
        return out, stt

    def rev(self, chrom, q):
        """own (query) positions -> L128 (target) positions on the same chromosome name."""
        q = np.asarray(q, np.int64)
        out = np.full(len(q), np.nan)
        stt = np.full(len(q), ST_NOBLOCK, np.int8)
        e = self.ch.get(chrom)
        if e is None or len(q) == 0:
            return out, stt
        depth, blk = self._cover(e, "q", q)
        stt[depth >= 2] = ST_AMBIG
        m = np.nonzero(depth == 1)[0]
        if len(m):
            b = blk[m]
            w = np.where(e["sg"][b] > 0, q[m] - e["qs"][b], e["qe"][b] - 1 - q[m])
            j = np.searchsorted(e["Qkey"], b * BIG + w, "right") - 1
            off = w - e["Qw"][j]
            code, n = e["Qc"][j], e["Qn"][j]
            t = np.where(code == OP_M, e["Qt"][j] + off, e["Qt"][j]).astype(float)
            gap = (code == OP_I) & (n >= GAP_MIN)
            t[gap] = np.nan
            out[m] = t
            stt[m] = np.where(gap, ST_GAP, ST_OK)
        return out, stt

    def indels(self, chrom, min_len=GAP_MIN):
        """D: target [t, t+L); I: target junction t, own forward interval [q0, q1)."""
        e = self.ch.get(chrom)
        if e is None:
            return dict(D=np.zeros((0, 2), np.int64), I=np.zeros((0, 4), np.int64))
        mD = (e["Tc"] == OP_D) & (e["Tn"] >= min_len)
        D = np.c_[e["Tt"][mD], e["Tt"][mD] + e["Tn"][mD]]
        mI = (e["Qc"] == OP_I) & (e["Qn"] >= min_len)
        b = e["Qk"][mI]
        w, n = e["Qw"][mI], e["Qn"][mI]
        q0 = np.where(e["sg"][b] > 0, e["qs"][b] + w, e["qe"][b] - w - n)
        I = np.c_[e["Qt"][mI], n, q0, q0 + n]
        return dict(D=D, I=I)

    def blocks(self, chrom):
        e = self.ch.get(chrom)
        if e is None:
            return []
        return list(zip(e["ts"].tolist(), e["te"].tolist(), e["qs"].tolist(), e["qe"].tolist(), e["sg"].tolist()))

    # -- cache
    def save(self, path):
        flat = {}
        for c, e in self.ch.items():
            for k in ("qs", "qe", "ts", "te", "sg", "Tk", "Tt", "Tw", "Tn", "Tc", "Qk", "Qt", "Qw", "Qn", "Qc"):
                flat[f"{c}|{k}"] = e[k]
        tmp = str(path) + f".tmp.{os.getpid()}.npz"
        np.savez(tmp, **flat)
        os.replace(tmp, path)

    @classmethod
    def load(cls, path):
        z = np.load(path)
        self = cls()
        for key in z.files:
            c, k = key.split("|")
            self.ch.setdefault(c, {})[k] = z[key]
        for c, e in self.ch.items():
            e["Tkey"] = e["Tk"] * BIG + e["Tt"]
            e["Qkey"] = e["Qk"] * BIG + e["Qw"]
            self._finish(c)
        return self


def build_index(records):
    """records: iterable of parsed PAF dicts (all lines).  Returns (CigarIndex, stats)."""
    keep, n_all, n_cs = [], 0, 0
    for rec in records:
        n_all += 1
        if not is_primary_syntenic(rec) or bare_or_none(rec["tname"]) is None:
            continue
        if rec["cg"] is not None:
            codes, lens = parse_cg(rec["cg"])
        elif rec["cs"] is not None:
            codes, lens = parse_cs(rec["cs"])
            n_cs += 1
        else:
            raise ValueError(f"primary PAF record without cg/cs ({rec['qname']}:{rec['qs']})")
        keep.append((rec, codes, lens))
    idx = CigarIndex()
    idx.add_blocks(keep)
    return idx, dict(n_lines=n_all, n_primary_syntenic=len(keep), n_cs_only=n_cs)


# ----------------------------------------------------------------------------- PAF input
def paf_source(s):
    p = S1_CHAIN / s / f"{s}_vs_L128.paf"
    if p.exists():
        return ("plain", str(p))
    c = PAF_CACHE_RO / p.name
    z = str(p) + ".zst"
    if os.path.exists(z) and c.exists() and c.stat().st_size > 0:
        return ("staged_cache", str(c))
    if os.path.exists(z):
        return ("zstd_stream", z)
    raise FileNotFoundError(f"missing PAF for {s}: {p}(.zst)")


def iter_paf_lines(s):
    kind, path = paf_source(s)
    if kind == "zstd_stream":
        pr = subprocess.Popen([ZSTD, "-dc", path], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
        try:
            for line in pr.stdout:
                yield line
        finally:
            pr.stdout.close()
            rc = pr.wait()
            if rc != 0:
                raise RuntimeError(f"zstd -dc {path} exited {rc}")
    else:
        with open(path) as f:
            for line in f:
                yield line


# ----------------------------------------------------------------------------- per-sample worker
def colinear_gaps(blocks, lo=GAP_MIN, hi=100000):
    """Gaps between consecutive same-strand primary blocks (sorted by target)."""
    out = []
    for (ts1, te1, qs1, qe1, sg1), (ts2, te2, qs2, qe2, sg2) in zip(blocks, blocks[1:]):
        if sg1 != sg2:
            continue
        dt = ts2 - te1
        dq = (qs2 - qe1) if sg1 > 0 else (qs1 - qe2)
        if dt < 0 or dq < 0:
            continue
        L = abs(dq - dt)
        if not (lo <= L <= hi):
            continue
        if dt > dq:
            out.append(("D", te1, ts2, L, -1, -1))
        else:
            q0, q1 = (qe1, qs2) if sg1 > 0 else (qe2, qs1)
            out.append(("I", te1, te1, L, q0, q1))
    return out


def minority_strand_breakpoints(blocks, min_len=PAF_INV_MIN_LEN):
    if not blocks:
        return []
    w = defaultdict(int)
    for ts, te, qs, qe, sg in blocks:
        w[sg] += te - ts
    major = max(w, key=w.get)
    return [(ts, te) for ts, te, qs, qe, sg in blocks if sg != major and te - ts >= min_len]


def scan_sample(s, genome, index_cache=None):
    """One pass over the PAF of `s`: primary index + multi-coverage + legacy A01 blocks."""
    recs, allaln, legacy, qlen = [], defaultdict(list), [], {}
    for line in iter_paf_lines(s):
        if not line.strip():
            continue
        rec = parse_paf_fields(line)
        tc = bare_or_none(rec["tname"])
        qlen[rec["qname"]] = rec["qlen"]
        if tc is not None:
            allaln[tc].append((rec["ts"], rec["te"], rec["tp"] == "P"))
        if rec["tname"] == "A01" and rec["mapq"] >= LEGACY_MAPQ and rec["qe"] - rec["qs"] >= LEGACY_ALN:
            legacy.append((rec["qname"], rec["qs"], rec["qe"], rec["strand"], rec["tname"], rec["ts"], rec["te"]))
        if is_primary_syntenic(rec):
            recs.append(rec)
        else:
            rec["cg"] = rec["cs"] = None
    idx, st = build_index(recs)
    del recs
    if index_cache is not None:
        idx.save(index_cache)
    res = dict(sample=s, stats=st, legacy_A01=legacy, qlen={k: v for k, v in qlen.items()}, chrom={})
    from rs_common import CHROMS
    for c in CHROMS:
        nb = genome.nb[c]
        mid = np.arange(nb, dtype=np.int64) * BIN + BIN // 2
        q, sq = idx.fwd(c, mid)
        back = np.full(nb, -1, np.int64)
        okq = np.isfinite(q)
        if okq.any():
            t2, st2 = idx.rev(c, q[okq].astype(np.int64))
            bb = np.where(np.isfinite(t2), np.floor(np.nan_to_num(t2, nan=-1) / BIN), -1).astype(np.int64)
            back[okq] = bb
        nq = int(np.ceil(qlen.get(c, 0) / BIN))
        qmid = np.arange(nq, dtype=np.int64) * BIN + BIN // 2
        t, stt = idx.rev(c, qmid)
        ind = idx.indels(c)
        blocks = idx.blocks(c)
        A = allaln.get(c, [])
        if A:
            a = np.array([(x[0], x[1]) for x in A], np.int64)
            multi = per_bin_covered(depth_ge(a[:, 0], a[:, 1], 2), nb).astype(np.float32) / BIN
            sec = np.array([x for x in A if not x[2]], dtype=object)
            dens = np.zeros(nb + 1, np.int64)
            for ts, te, _ in sec:
                b0, b1 = int(ts) // BIN, max(int(te) - 1, int(ts)) // BIN
                dens[min(b0, nb)] += 1
                dens[min(b1 + 1, nb)] -= 1
            secd = np.cumsum(dens)[:nb].astype(np.float32)
        else:
            multi = np.zeros(nb, np.float32)
            secd = np.zeros(nb, np.float32)
        res["chrom"][c] = dict(fwd_q=q, fwd_status=sq, rt_bin=back, rev_t=t, rev_status=stt,
                               D=ind["D"], I=ind["I"], gaps=colinear_gaps(blocks),
                               inv_bp=minority_strand_breakpoints(blocks), multi=multi, secd=secd)
    return res


# ----------------------------------------------------------------------------- legacy (A01 bridge only)
class LegacyLift:
    """Verbatim port of update_dual_coord_29samples.Lift restricted to lines with tname == 'A01'
    (its reverse index rv['A01'] is then identical; only reverse lifts of A01 are used)."""

    def __init__(self, blocks):
        fw, rv = defaultdict(list), defaultdict(list)
        for qn, qs, qe, sd, tn, ts, te in blocks:
            fw[qn].append((qs, qe, sd, tn, ts, te))
            rv[tn].append((ts, te, sd, qn, qs, qe))
        self.idx = {}
        for name, d in (("fw", fw), ("rv", rv)):
            for k in d:
                d[k].sort(key=lambda b: b[0])
            self.idx[name] = {k: (v, [b[0] for b in v]) for k, v in d.items()}

    def lift(self, chrom, start, end, rev=False):
        t = self.idx["rv" if rev else "fw"].get(chrom)
        if t is None:
            return None
        blocks, starts = t
        mid = (start + end) // 2
        i = max(bisect.bisect_right(starts, mid) - 1, 0)
        best, bo = None, 0
        for j in range(max(0, i - 2), min(len(blocks), i + 3)):
            b = blocks[j]
            o = min(end, b[1]) - max(start, b[0])
            if o > bo:
                best, bo = b, o
        if best is None:
            return None
        qs, qe, strand, tname, ts, te = best
        ql, tl = qe - qs, te - ts
        if ql == 0:
            return None
        f0 = max(0.0, (start - qs) / ql)
        f1 = min(1.0, (end - qs) / ql)
        if strand == "+":
            a, b = int(ts + f0 * tl), int(ts + f1 * tl)
        else:
            a, b = int(te - f1 * tl), int(te - f0 * tl)
        return (tname, min(a, b), max(a, b))


def linear_block_map(ts, te, qs, qe, strand, p):
    """Block-level linear interpolation target -> query (the drift reference in self-test 1)."""
    f = (np.asarray(p, float) - ts) / (te - ts)
    return qs + f * (qe - qs) if strand == "+" else qe - f * (qe - qs)
