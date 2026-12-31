"""26-chromosome dual-coordinate Reference Shadow + 3-tier polymorphic-TE bridge: formal run.

Usage (compute node only, via run_26chr_formal.sh):  python rs_pipeline.py --threads 16 --out formal_v1
All inputs are read-only; everything is written under OUT_ROOT (rs_common.out_path).
"""
import argparse
import hashlib
import json
import math
import multiprocessing as mp
import os
import pickle
import platform
import resource
import sys
import threading
import time
from collections import OrderedDict, defaultdict

import numpy as np
import scipy.stats

import rs_analysis as A
import rs_common as C
import rs_events as E
from rs_common import (BIN, CANONICAL_GRIDS, CHROMS, CHROM_INDEX, COHORTS, CWORLD, H15, INV_BED, INV_MIN_LEN, L14,
                       N_PC, NPERM_SCREEN, OUT_ROOT, PRIMARY, REARR_LD, REF, SAMPLES29, SCREEN_SENS_DROP, SEED,
                       SEED_BOOT, SEED_SPLIT, THIN, TRA_BED, TRA_MIN_LEN, Genome, bare_or_none, chrom_lengths,
                       covariates, cworld_path, detrend, end_mask, finite_or_none, log, native_path, out_path,
                       read_cworld_20k, read_metadata, read_native_20k, snp_vcf_path, subgenome, te_gff)
from rs_geno import load_snps, vcf_samples
from rs_liftover import CigarIndex, paf_source, scan_sample
from rs_stats import make_perms, pct

HERE = os.path.dirname(os.path.abspath(__file__))
STRATA29 = np.array([0 if s[0] == "L" else 1 for s in SAMPLES29])
SCREEN_SETS_MAIN = ["FDR<0.05", "R2>0.30", "Top5%", "Top10%"]
PERCHROM_SETS = ["FDR<0.05", "Top10%", "Top10%_within_chrom", "R2>0.20", "R2>0.30"]
ENRICH_SETS = ["R2>0.20", "R2>0.30", "FDR<0.05", "Top5%"]
TIER_SETS = ["FDR<0.05", "R2>0.30", "R2>0.20"]
EXPECTED_OUTPUTS = ["table1_26chr_summary.tsv", "table2_multithreshold_bidirectional.tsv",
                    "table3_te_3tier_decomposition.tsv", "table4_sensitivity_matrix.tsv",
                    "fig1_26chr_shadow_atlas.png", "fig1_26chr_shadow_atlas.pdf",
                    "fig2_multithreshold_bidirectional.png", "fig2_multithreshold_bidirectional.pdf",
                    "fig3_te_3tier_bridge.png", "fig3_te_3tier_bridge.pdf", "REPORT_zh.md"]


# ============================================================================= preflight
def check_paths(paths):
    """Raise FileNotFoundError listing every path that does not exist (empty list = ok)."""
    miss = [str(p) for p in paths if not os.path.exists(str(p))]
    if miss:
        raise FileNotFoundError(f"preflight: {len(miss)} required input(s) missing:\n  " + "\n  ".join(miss[:50])
                                + ("" if len(miss) <= 50 else f"\n  ... and {len(miss) - 50} more"))
    return True


def preflight_static():
    """Inputs that do not depend on the sample list: every SNP VCF, the L128 index, metadata, stage-0 tables,
    PAV VCF, TE library, rearrangement beds and the CHK bridge inputs."""
    P = [snp_vcf_path(c) for c in CHROMS]
    P += [C.L128_FAI, C.META, C.CLUSTERS, C.PAV_VCF, C.TE_LIB, C.INV_BED, C.TRA_BED, C.REARR_LD,
          C.CHK / "geno_samples.txt", C.CHK / "geno.npz", C.CHK / "is301.npz", C.CHK / "metadata301.tsv"]
    if C.BRIDGE_EXPECT is not None:
        P.append(C.LEGACY_JSON)
    return check_paths(P)


def preflight_samples(meta_samples):
    """Per-sample inputs, ALL checked before any PAF / VCF parsing: cworld 4 kb IS for every metadata301 row
    (301 x CHROMS = 7,826 formal), native 20 kb IS + TE GFF for the 29 + L128 (30 x CHROMS = 780), 29 PAFs."""
    P = []
    for s in meta_samples:
        P += [cworld_path(s, c) for c in CHROMS]
    for s in SAMPLES29 + [REF]:
        P += [native_path(s, c) for c in CHROMS] + [te_gff(s)]
    miss_paf = []
    for s in SAMPLES29:
        try:
            paf_source(s)
        except FileNotFoundError as e:
            miss_paf.append(str(e))
    check_paths(P)
    if miss_paf:
        raise FileNotFoundError("preflight: PAF missing:\n  " + "\n  ".join(miss_paf))
    return dict(n_cworld=len(meta_samples) * len(CHROMS), n_native=len(SAMPLES29 + [REF]) * len(CHROMS),
                n_paf=len(SAMPLES29))


def meta_sample_list(md, screen_samples):
    """All metadata301 accessions (formal 301); screen + 29 assemblies + L128 must be among them."""
    allm = list(md)
    if len(allm) != len(set(allm)):
        raise RuntimeError("metadata: duplicate sample IDs")
    if len(allm) != C.EXPECT_META:
        raise RuntimeError(f"metadata: {len(allm)} samples != expected {C.EXPECT_META}")
    need = set(screen_samples) | set(SAMPLES29) | {REF}
    if not need <= set(allm):
        raise RuntimeError(f"metadata lacks {sorted(need - set(allm))[:20]}")
    return allm


def verify_selftest_gate(passed, here):
    """Formal-run gate: selftest/PASSED.json must exist, list identical .py sources and carry the SHA-256 of the
    current SHA256SUMS file under `sha256sums_digest` (the key written by test_synthetic.main)."""
    if not passed.exists():
        raise RuntimeError(f"self-test has not passed ({passed} missing): run run_selftest.sh first")
    rec = json.load(open(passed))
    if rec.get("status") != "pass":
        raise RuntimeError(f"{passed} status {rec.get('status')!r} != 'pass'")
    cur = {f: sha256(os.path.join(here, f)) for f in sorted(os.listdir(here)) if f.endswith(".py")}
    ps = rec.get("source_sha256", {})
    if ps != cur:
        bad = sorted(k for k in set(ps) | set(cur) if ps.get(k) != cur.get(k))
        raise RuntimeError(f"PASSED.json was produced by different sources: {bad}")
    sums = os.path.join(here, "SHA256SUMS")
    if not os.path.exists(sums):
        raise RuntimeError("SHA256SUMS missing")
    dig = sha256(sums)
    if rec.get("sha256sums_digest") != dig:
        raise RuntimeError(f"PASSED.json sha256sums_digest {rec.get('sha256sums_digest')} != SHA256SUMS {dig}")
    return rec


def native_grid_mask(j, nbn, U, in_Ucv, YO_grid):
    """Native-grid CV bins restricted to the PRIMARY CV universe.  j: native 20 kb bin index on the grid
    assembly, nbn: that native chromosome's bin count, U: reverse-mapped global L128 bin m, in_Ucv: (genome,)
    bool membership of the primary split-half CV universe Ucv (Layer-0 clean, L128 end margin, 29/29 finite
    primary YL & YO, >= 15 polymorphic 252 L SNPs, finite 252 L screen IS), YO_grid (29, len(j)) own IS at t_j.
    Keep iff (i) native bin > 30 bins from the native ends (same END_MASK rule as the primary grid),
    (ii) in_Ucv[m], (iii) 29/29 finite YO_grid.  Returns (keep, native_end)."""
    j, nbn, U = (np.asarray(x, np.int64) for x in (j, nbn, U))
    nat_end = (j <= C.END_MASK) | (j >= nbn - C.END_MASK)
    keep = ~nat_end & np.asarray(in_Ucv, bool)[U] & np.isfinite(YO_grid).all(0)
    return keep, nat_end


# ============================================================================= telemetry
def _proc_tree(root):
    kids = defaultdict(list)
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        try:
            with open(f"/proc/{d}/stat") as f:
                st = f.read()
            ppid = int(st[st.rindex(")") + 2:].split()[1])
        except (OSError, ValueError, IndexError):
            continue
        kids[ppid].append(int(d))
    out, todo = [], [root]
    while todo:
        p = todo.pop()
        out.append(p)
        todo.extend(kids.get(p, []))
    return out


def _mem_kb(pid):
    """(Pss kB, RSS kB) of one process; Pss from smaps_rollup when readable."""
    pss = rss = None
    try:
        with open(f"/proc/{pid}/smaps_rollup") as f:
            for line in f:
                if line.startswith("Pss:"):
                    pss = int(line.split()[1])
                elif line.startswith("Rss:"):
                    rss = int(line.split()[1])
    except OSError:
        pass
    if rss is None:
        try:
            with open(f"/proc/{pid}/status") as f:
                for line in f:
                    if line.startswith("VmRSS:"):
                        rss = int(line.split()[1])
        except OSError:
            pass
    return pss, rss


class MemSampler(threading.Thread):
    """Live memory of the whole process tree (parent + pool workers + minimap2), every `dt` s."""

    def __init__(self, dt=2.0):
        super().__init__(daemon=True)
        self.dt, self.root = dt, os.getpid()
        self.peak_pss_gb = self.peak_rss_gb = 0.0
        self.peak_nproc, self.n_samples, self.pss_available = 0, 0, False
        self._halt = threading.Event()

    def run(self):
        while not self._halt.is_set():
            pss = rss = 0
            pids = _proc_tree(self.root)
            for p in pids:
                a, b = _mem_kb(p)
                if a is not None:
                    pss += a
                    self.pss_available = True
                rss += b or 0
            self.peak_pss_gb = max(self.peak_pss_gb, pss / 2 ** 20)
            self.peak_rss_gb = max(self.peak_rss_gb, rss / 2 ** 20)
            self.peak_nproc = max(self.peak_nproc, len(pids))
            self.n_samples += 1
            self._halt.wait(self.dt)

    def stop(self):
        self._halt.set()
        self.join(timeout=10)
        return dict(peak_tree_pss_gb=round(self.peak_pss_gb, 3) if self.pss_available else None,
                    peak_tree_rss_sum_gb=round(self.peak_rss_gb, 3), peak_tree_nproc=self.peak_nproc,
                    sampler_dt_s=self.dt, sampler_n=self.n_samples)


def rusage_all():
    a = resource.getrusage(resource.RUSAGE_SELF)
    b = resource.getrusage(resource.RUSAGE_CHILDREN)
    return dict(self_maxrss_gb=round(a.ru_maxrss / 2 ** 20, 3), children_maxrss_gb=round(b.ru_maxrss / 2 ** 20, 3),
                self_cpu_s=round(a.ru_utime + a.ru_stime, 1), children_cpu_s=round(b.ru_utime + b.ru_stime, 1))


# ============================================================================= helpers
def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return [jsonable(v) for v in x.tolist()]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return finite_or_none(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


def write_tsv(path, rows, cols=None):
    if cols is None:
        cols = []
        for r in rows:
            for k in r:
                if k not in cols:
                    cols.append(k)

    def fmt(v):
        if v is None:
            return "NA"
        if isinstance(v, (tuple, list)):
            return ",".join(fmt(x) for x in v)
        if isinstance(v, (float, np.floating)):
            return "NA" if not math.isfinite(v) else f"{v:.6g}"
        return str(v)
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(fmt(r.get(c)) for c in cols) + "\n")


def flat_summary(s):
    """shadow_summary dict -> flat columns (CIs split into lo/hi)."""
    out = {}
    for k, v in s.items():
        if isinstance(v, tuple) and len(v) == 2:
            out[k + "_lo"], out[k + "_hi"] = v
        else:
            out[k] = v
    return out


def src_tag(path):
    s = os.stat(path)
    return f"{s.st_size}_{int(s.st_mtime)}"


def sha256(path, bs=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(bs), b""):
            h.update(b)
    return h.hexdigest()


# ============================================================================= step 1: PAF scan
def _index_path(s):
    return out_path("cache", "index", f"{s}.npz")


def _scan_worker(args):
    s, genome = args
    kind, path = paf_source(s)
    cp = out_path("cache", "scan", f"{s}.pkl")
    tag = f"{kind}:{src_tag(path)}:v2"
    ip = _index_path(s)
    if cp.exists() and ip.exists():
        with open(cp, "rb") as f:
            d = pickle.load(f)
        if d.get("_tag") == tag and d.get("_nb") == genome.nb:
            return s, d
    t0 = time.time()
    d = scan_sample(s, genome, index_cache=ip)
    d["_tag"], d["_nb"], d["paf_kind"], d["scan_sec"] = tag, genome.nb, kind, time.time() - t0
    tmp = str(cp) + f".tmp.{os.getpid()}"
    with open(tmp, "wb") as f:
        pickle.dump(d, f, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp, cp)
    return s, d


# ============================================================================= step 2: insulation
def _is_worker(args):
    s, nb = args
    cp = out_path("cache", "is", f"cworld_{s}.npz")
    p0 = cworld_path(s, CHROMS[0])
    tag = src_tag(p0)
    if cp.exists():
        z = np.load(cp)
        if str(z["tag"]) == tag:
            return s, {c: z[c] for c in CHROMS}
    d = {c: read_cworld_20k(cworld_path(s, c), nb[c]) for c in CHROMS}
    tmp = str(cp) + f".tmp.{os.getpid()}.npz"
    np.savez(tmp, tag=np.array(tag), **d)
    os.replace(tmp, cp)
    return s, d


def _native_worker(s):
    return s, {c: read_native_20k(native_path(s, c)) for c in CHROMS}


def _grid_worker(s):
    """Own-coordinate IS of sample s at the L128 points t_j that grid g's native bins j map to (rev_t)."""
    idx = CigarIndex.load(_index_path(s))
    out = {}
    for g, per in _G["grid_t"].items():
        out[g] = {}
        for c, (j, t) in per.items():
            d = _G["nat_det"][s][c]
            if s == g:                                   # the grid's own native bin, no lift
                v = np.full(len(j), np.nan)
                ok = j < len(d)
                v[ok] = d[j[ok]]
            else:
                q, st = idx.fwd(c, t)
                jj = np.where(np.isfinite(q), np.floor(np.nan_to_num(q, nan=-1) / BIN), -1).astype(np.int64)
                ok = (st == 0) & (jj >= 0) & (jj < len(d))
                v = np.full(len(j), np.nan)
                v[ok] = d[jj[ok]]
            out[g][c] = v
    return s, out


# ============================================================================= step 5/6: SNP kernels & screen
_G = {}


def _kernel_worker(c):
    d = load_snps(c)
    gs = d["samples"]
    if d["stats"]["n_snp"] != d["G"].shape[0]:
        raise AssertionError(f"{c}: stats n_snp {d['stats']['n_snp']} != genotype rows {d['G'].shape[0]}")
    out = dict(chrom=c, stats=d["stats"])
    for name, S in _G["screens"].items():
        jj = [gs.index(s) for s in S]
        K, nk = A.thinned_kernel(d["G"][:, jj], THIN)
        out[name] = K
        out[name + "_n_thin"] = nk
    return out


def _screen_worker(c):
    d = load_snps(c)
    gs = d["samples"]
    nb = _G["genome"].nb[c]
    sl = _G["genome"].sl(c)
    res = dict(chrom=c)
    j29 = [gs.index(s) for s in SAMPLES29]
    for name, S in _G["screens"].items():
        jj = [gs.index(s) for s in S]
        Gs = d["G"][:, jj]
        f = Gs.mean(1, dtype=np.float64) / 2
        k = (f > 0.05) & (f < 0.95)
        pos = d["pos"][k]
        Gs = Gs[k]
        lo, hi = A.snp_bins(pos, nb)
        Y = _G["Yscreen"][name][:, sl]
        ok = np.isfinite(Y).all(0) & ~end_mask(nb)
        C0 = np.column_stack([np.ones(len(S)), _G["cov"][name], _G["pcs"][name][c]])
        Q0, _ = np.linalg.qr(C0)
        perms = make_perms(np.zeros(len(S)), NPERM_SCREEN, SEED)
        main = name == "screen252"
        g29 = d["G"][k][:, j29] if main else None
        r = A.screen_chrom(Gs, lo, hi, Y, ok, Q0, perms, extra=g29)
        res[name] = dict(R2=r["R2"], perm=r["perm"], nsnp=r["nsnp"], ke=r["ke"], ok=ok, n_fallback=r["n_fallback"],
                         n_snp_maf=int(k.sum()), rank_C0=int(np.linalg.matrix_rank(C0)))
        if main:
            wlo, whi = A.window_ranges(lo, hi, nb)
            res["G29"] = g29.astype(np.int8)
            res["wlo"], res["whi"] = wlo, whi
            res["gram29"] = r["gram_extra"]
    return res


# ============================================================================= step 12: events
def _events_worker(args):
    s, chrom_res = args
    lib = _G["telib"]
    te_ref = E.load_te_intervals(REF, lib)
    te_own = E.load_te_intervals(s, lib)
    return s, E.paf_sample_events(s, chrom_res, te_ref, te_own)


# ============================================================================= main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--out", default="formal_v1")
    a = ap.parse_args()
    T0 = time.time()
    tele = OrderedDict(start=time.strftime("%Y-%m-%d %H:%M:%S"), host=platform.node(), python=sys.version.split()[0],
                       numpy=np.__version__, scipy=scipy.__version__, threads=a.threads, steps=OrderedDict())
    try:
        prov = json.load(open(os.path.join(HERE, "PROVENANCE.json")))
    except OSError:
        prov = dict(error="PROVENANCE.json missing")
    if C.E2E_TEST and os.environ.get("RS_E2E_SKIP_GATE") == "1":
        tele["selftest_passed"] = "skipped (synthetic e2e run inside the self-test)"
    else:
        rec = verify_selftest_gate(OUT_ROOT / "selftest" / "PASSED.json", HERE)
        tele["selftest_passed"] = rec.get("time")
    tele["config"] = C.CONFIG_PATH
    OUT = out_path(a.out, ".keep").parent
    stale = OUT / "SUCCESS.json"
    if stale.exists():
        os.unlink(stale)                       # a failed rerun must never leave an old SUCCESS.json behind
    ctx = mp.get_context("fork")
    mem = MemSampler()
    mem.start()

    def step(name, t):
        tele["steps"][name] = dict(sec=round(time.time() - t, 1), **rusage_all(),
                                   tree_peak_pss_gb_so_far=round(mem.peak_pss_gb, 3))
        log(f"[{name}] {tele['steps'][name]}")

    t = time.time()
    preflight_static()
    step("preflight_static", t)

    genome = Genome(chrom_lengths())
    log("genome", genome.n, "bins")
    md = read_metadata()

    # ---------------------------------------------------------------- 0b full sample preflight (before ANY parsing)
    # screen samples come from the SNP VCF header only (no body parsing); then every per-sample input
    # (cworld 4 kb IS screen + 29 + L128 x CHROMS, native 20 kb IS 30 x CHROMS, TE GFF, 29 PAFs) must exist
    t = time.time()
    snp_samples = vcf_samples(CHROMS[0])
    for c in CHROMS[1:]:
        if vcf_samples(c) != snp_samples:
            raise RuntimeError(f"SNP VCF sample columns differ between {CHROMS[0]} and {c}")
    L_vcf = [s for s in snp_samples if s[0] == "L"]
    screen252 = [s for s in L_vcf if s not in set(L14)]
    screen249 = [s for s in screen252 if s not in SCREEN_SENS_DROP]
    got = (len(L_vcf), len(screen252), len(screen249))
    if got != tuple(C.EXPECT_SCREEN):
        raise RuntimeError(f"screen sample counts {got} != expected {tuple(C.EXPECT_SCREEN)}")
    if not all(s in snp_samples for s in SAMPLES29):
        raise RuntimeError(f"assemblies missing from the SNP VCF: {[s for s in SAMPLES29 if s not in snp_samples]}")
    all_meta = meta_sample_list(md, screen252)
    tele["preflight"] = preflight_samples(all_meta)         # all metadata rows (301 x CHROMS formal)
    need = sorted(set(screen252) | set(SAMPLES29) | {REF})  # IS actually loaded downstream (282 formal)
    step("preflight_samples", t)

    # ---------------------------------------------------------------- 1 PAF scan
    t = time.time()
    with ctx.Pool(min(a.threads, 8)) as pool:
        scans = dict(pool.map(_scan_worker, [(s, genome) for s in SAMPLES29], chunksize=1))
    step("paf_scan", t)

    # ---------------------------------------------------------------- 2 insulation
    t = time.time()
    with ctx.Pool(a.threads) as pool:
        raw = dict(pool.map(_is_worker, [(s, genome.nb) for s in need], chunksize=4))
        nat = dict(pool.map(_native_worker, SAMPLES29 + [REF], chunksize=1))

    def L128_matrix(samples):
        Y = np.full((len(samples), genome.n), np.nan)
        for i, s in enumerate(samples):
            for c in CHROMS:
                Y[i, genome.sl(c)] = detrend(raw[s][c])
        return Y
    YL = L128_matrix(SAMPLES29)
    YO = np.full((29, genome.n), np.nan)
    own_status = np.zeros((29, genome.n), np.int8)
    for i, s in enumerate(SAMPLES29):
        for c in CHROMS:
            d = detrend(nat[s][c])
            q = scans[s]["chrom"][c]["fwd_q"]
            stt = scans[s]["chrom"][c]["fwd_status"]
            j = np.where(np.isfinite(q), np.floor(np.nan_to_num(q, nan=-1) / BIN), -1).astype(np.int64)
            okj = (stt == 0) & (j >= 0) & (j < len(d))
            v = np.full(len(q), np.nan)
            v[okj] = d[j[okj]]
            YO[i, genome.sl(c)] = v
            own_status[i, genome.sl(c)] = stt
    Yscreen = {"screen252": L128_matrix(screen252), "screen249": L128_matrix(screen249)}
    step("insulation", t)

    # ---------------------------------------------------------------- 2b native-grid reverse check inputs
    # Bins originate on grid g's OWN native 20 kb grid (j), are lifted to L128 by g's reverse CIGAR map
    # (t_j = rev_t), and are paired with the L128 IS / local SNP Gram at bin floor(t_j / 20 kb) and with every
    # sample's own-coordinate IS at the point t_j (sample g: its native bin j itself).
    t = time.time()
    grid_t, grid_meta = {}, {}
    for g in CANONICAL_GRIDS:
        grid_t[g], grid_meta[g] = {}, {}
        for c in CHROMS:
            r = scans[g]["chrom"][c]
            ok = (r["rev_status"] == 0) & np.isfinite(r["rev_t"])
            j = np.nonzero(ok)[0].astype(np.int64)
            tt = r["rev_t"][ok].astype(np.int64)
            b = tt // BIN
            keep = (b >= 0) & (b < genome.nb[c])
            j, tt, b = j[keep], tt[keep], b[keep]
            grid_t[g][c] = (j, tt)
            grid_meta[g][c] = (b + genome.off[c], np.full(len(j), len(nat[g][c]), np.int64))
    _G.update(grid_t=grid_t, nat_det={s: {c: detrend(nat[s][c]) for c in CHROMS} for s in SAMPLES29})
    with ctx.Pool(min(a.threads, 8)) as pool:
        gv = dict(pool.map(_grid_worker, SAMPLES29, chunksize=1))
    _G.clear()
    GRID = {}
    for g in CANONICAL_GRIDS:
        U = np.concatenate([grid_meta[g][c][0] for c in CHROMS])
        nbn = np.concatenate([grid_meta[g][c][1] for c in CHROMS])
        jl = np.concatenate([grid_t[g][c][0] for c in CHROMS])
        ci = np.concatenate([np.full(len(grid_t[g][c][0]), CHROM_INDEX[c]) for c in CHROMS])
        YOg = np.array([np.concatenate([gv[s][g][c] for c in CHROMS]) for s in SAMPLES29])
        GRID[g] = dict(U=U, j=jl, nbn=nbn, chrom=ci, YO=YOg)
    del gv
    step("native_grid_inputs", t)

    # ---------------------------------------------------------------- 3 controls
    t = time.time()
    ctrlA, ctrlB = [], []
    for s in SAMPLES29:
        for c in CHROMS:
            r = scans[s]["chrom"][c]
            ok = r["fwd_status"] == 0
            rt = r["rt_bin"]
            b = np.arange(genome.nb[c])
            v = ok & (rt >= 0)                      # forward mapped AND reverse mapped
            dd = np.abs(rt - b)
            nf = int(ok.sum())
            # primary denominator: forward-mapped bins (status 0); a reverse NaN counts as a failure
            ctrlA.append(dict(sample=s, chrom=c, n_bins=int(len(b)), n_fwd_mapped=nf,
                              frac_fwd_mapped=float(ok.mean()) if len(b) else math.nan,
                              n_both_mapped=int(v.sum()),
                              pct_exact_of_fwd=100 * float((v & (dd == 0)).sum()) / nf if nf else math.nan,
                              pct_le1_of_fwd=100 * float((v & (dd <= 1)).sum()) / nf if nf else math.nan,
                              pct_exact_of_both=100 * float((dd[v] == 0).mean()) if v.any() else math.nan,
                              pct_le1_of_both=100 * float((dd[v] <= 1).mean()) if v.any() else math.nan))
    for c in CHROMS:
        x = detrend(raw[REF][c])
        y = detrend(nat[REF][c])
        n = min(len(x), len(y))
        x, y = x[:n], y[:n]
        f = np.isfinite(x) & np.isfinite(y)
        if f.sum() > 10:
            pr = float(np.corrcoef(x[f], y[f])[0, 1])
            sr = float(scipy.stats.spearmanr(x[f], y[f]).correlation)
            beta = np.polyfit(y[f], x[f], 1)
            res = x[f] - np.polyval(beta, y[f])
            vf = 1 - float(np.var(res) / np.var(x[f]))
        else:
            pr = sr = vf = math.nan
        ctrlB.append(dict(chrom=c, n=int(f.sum()), pearson=pr, spearman=sr, var_frac_explained=vf))
    write_tsv(OUT / "controlA_roundtrip_29x26.tsv", ctrlA)
    write_tsv(OUT / "controlB_cworld_vs_native_L128.tsv", ctrlB)
    my_X_A01 = {s: raw[s]["A01"] for s in need} if "A01" in CHROMS else None
    del raw, nat                                 # release the per-chromosome raw IS arrays
    step("controls", t)

    # ---------------------------------------------------------------- 4 Layer 0
    t = time.time()
    bps = defaultdict(list)
    bp_src = defaultdict(int)
    for line in open(INV_BED):
        x = line.split("\t")
        c = bare_or_none(x[0])
        if c and int(x[2]) - int(x[1]) >= INV_MIN_LEN:
            bps[c] += [int(x[1]), int(x[2])]
            bp_src["INV_bed"] += 1
    for line in open(TRA_BED):
        x = line.split("\t")
        c = bare_or_none(x[0])
        if c and int(x[2]) - int(x[1]) >= TRA_MIN_LEN:
            bps[c] += [int(x[1]), int(x[2])]
            bp_src["TRA_bed_ge50kb"] += 1
    with open(REARR_LD) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in f:
            x = line.rstrip("\n").split("\t")
            c = bare_or_none(x[ix["chrom"]])
            s0, e0 = int(x[ix["start"]]), int(x[ix["end"]])
            if c and (x[ix["kind"]] == "INV" or e0 - s0 >= TRA_MIN_LEN):
                bps[c] += [s0, e0]
                bp_src["rearrangement_ld_" + x[ix["kind"]]] += 1
    for s in SAMPLES29:
        for c in CHROMS:
            for ts, te in scans[s]["chrom"][c]["inv_bp"]:
                bps[c] += [ts, te]
                bp_src["paf_minority_strand_ge50kb"] += 1
    clean = np.zeros(genome.n, bool)
    l0 = defaultdict(lambda: np.zeros(genome.n, bool))
    map_frac = np.zeros(genome.n)
    for c in CHROMS:
        sl = genome.sl(c)
        mf = (own_status[:, sl] == 0).mean(0)
        map_frac[sl] = mf
        cm, comp = A.layer0(genome.nb[c], end_mask(genome.nb[c]), mf, bps[c])
        clean[sl] = cm
        for k, v in comp.items():
            l0[k][sl] = v
    step("layer0", t)
    log("Layer0 clean", int(clean.sum()), "of", genome.n, dict(bp_src))

    # ---------------------------------------------------------------- 5 kernels / PCs
    t = time.time()
    screens = OrderedDict(screen252=screen252, screen249=screen249)
    _G.update(screens=screens, genome=genome)
    with ctx.Pool(min(a.threads, 13)) as pool:
        ks = pool.map(_kernel_worker, CHROMS, chunksize=1)
    snp_stats = {r["chrom"]: dict(r["stats"]) for r in ks}
    pcs = {}
    for name in screens:
        K = {r["chrom"]: r[name] for r in ks}
        pcs[name] = {c: A.loco_pcs(K, c, N_PC) for c in CHROMS}
    del ks
    cov = {name: covariates(md, S) for name, S in screens.items()}
    step("kernels_pcs", t)

    # ---------------------------------------------------------------- 6 screen
    t = time.time()
    _G.update(Yscreen=Yscreen, cov=cov, pcs=pcs)
    with ctx.Pool(min(a.threads, 13)) as pool:
        scr = {r["chrom"]: r for r in pool.map(_screen_worker, CHROMS, chunksize=1)}
    _G.clear()
    SCR = {}
    for name in screens:
        R2 = np.full(genome.n, np.nan)
        P = np.full((NPERM_SCREEN, genome.n), np.nan, np.float32)
        nsnp = np.zeros(genome.n, np.int64)
        okv = np.zeros(genome.n, bool)
        nfb = 0
        for c in CHROMS:
            sl = genome.sl(c)
            r = scr[c][name]
            R2[sl], P[:, sl], nsnp[sl], okv[sl] = r["R2"], r["perm"], r["nsnp"], r["ok"]
            nfb += r["n_fallback"]
        univ = clean & okv & np.isfinite(R2)
        q = A.screen_fdr(R2, P, univ)
        SCR[name] = dict(R2=R2, perm=P, q=q, universe=univ, nsnp=nsnp, ok=okv, n_fallback=nfb,
                         q_monotone=A.q_monotone(np.where(univ, R2, np.nan), q))
        log("screen", name, "universe", int(univ.sum()), "FDR<0.05", int((q < 0.05).sum()), "fallback", nfb)
    gram29 = np.zeros((genome.n, 29, 29))
    G29, WLO, WHI = {}, {}, {}
    for c in CHROMS:
        gram29[genome.sl(c)] = scr[c]["gram29"]
        G29[c], WLO[c], WHI[c] = scr[c]["G29"], scr[c]["wlo"], scr[c]["whi"]
    del scr, Yscreen

    def fallback_X(b, S):
        c = CHROMS[int(genome.chrom_idx[b])]
        i = int(genome.local[b])
        return G29[c][WLO[c][i]:WHI[c][i]][:, S]
    step("screen", t)

    # ---------------------------------------------------------------- 7 cohort evaluation
    t = time.time()
    base = clean & ~l0["end"]
    CE = OrderedDict()
    for name, (samples, adjust, strat) in COHORTS.items():
        sidx = np.array([SAMPLES29.index(s) for s in samples])
        comp = base & np.isfinite(YL[sidx]).all(0) & np.isfinite(YO[sidx]).all(0)
        U = np.nonzero(comp)[0]
        CE[name] = A.eval_cohort(gram29, YL, YO, U, sidx, STRATA29[sidx], adjust, strat, fallback_X=fallback_X)
        CE[name].info["n_complete"] = int(len(U))
        log("cohort", name, CE[name].info)
    CE["Partial_24to29_LH_adj"] = A.eval_partial(gram29, YL, YO, np.nonzero(base)[0], STRATA29, 24,
                                                 fallback_X=fallback_X)
    log("cohort partial", CE["Partial_24to29_LH_adj"].info)
    step("cohort_eval", t)

    # ---------------------------------------------------------------- 8 bin sets & thresholds
    t = time.time()
    blk = genome.block
    SETS = {}
    for name in screens:
        S = A.threshold_sets(SCR[name]["R2"], SCR[name]["q"], SCR[name]["universe"])
        S["Top10%_within_chrom"] = A.within_chrom_top(SCR[name]["R2"], SCR[name]["universe"], genome.chrom_idx, 0.10)
        SETS[name] = S
    ce = CE[PRIMARY]
    t2 = []
    for sname, bins in SETS["screen252"].items():
        r = flat_summary(ce.summary(bins, blk))
        t2.append(OrderedDict(section="threshold_scan", screen="screen252", cohort=PRIMARY, set=sname,
                              n_set_screen=int(len(bins)), **r))
    perchrom, sub_rows = [], []
    for sname in PERCHROM_SETS:
        bins = SETS["screen252"][sname]
        shad = {}
        for c in CHROMS:
            bc = bins[genome.chrom_idx[bins] == CHROM_INDEX[c]]
            r = ce.summary(bc, blk)
            shad[c] = A.point_shadow(r)          # point-estimate status only, never ci_status
            perchrom.append(OrderedDict(set=sname, chrom=c, subgenome=subgenome(c), **flat_summary(r)))
        for sg in ("At", "Dt"):
            bs = bins[np.array([CHROMS[i][0] == sg[0] for i in genome.chrom_idx[bins]], bool)]
            t2.append(OrderedDict(section="subgenome_pooled", screen="screen252", cohort=PRIMARY, set=sname,
                                  subgenome=sg, **flat_summary(ce.summary(bs, blk))))
        st = A.subgenome_tests(shad)
        t2.append(OrderedDict(section="At_vs_Dt_test", screen="screen252", cohort=PRIMARY, set=sname, **st))
        sub_rows.append(dict(set=sname, **st))
    write_tsv(OUT / "perchrom_shadow.tsv", perchrom)
    step("thresholds", t)

    # ---------------------------------------------------------------- 9 split-half CV
    t = time.time()
    Ucv = ce.U[SCR["screen252"]["universe"][ce.U]]
    in_Ucv = np.zeros(genome.n, dtype=bool)
    in_Ucv[Ucv] = True
    subsets = OrderedDict(all=np.arange(len(Ucv)))
    for g in CANONICAL_GRIDS:
        i = SAMPLES29.index(g)
        qq = np.full(len(Ucv), np.nan)
        for c in CHROMS:
            m = genome.chrom_idx[Ucv] == CHROM_INDEX[c]
            qq[m] = scans[g]["chrom"][c]["fwd_q"][genome.local[Ucv[m]]]
        ph = np.abs(np.mod(qq, BIN) - BIN / 2)
        subsets[f"grid_{g}_phase_aligned"] = np.nonzero(np.isfinite(qq) & (ph <= 2000))[0]
        subsets[f"grid_{g}_phase_offset"] = np.nonzero(np.isfinite(qq) & (ph > 8000))[0]
        del i
    splits = A.cv_splits(STRATA29)                        # N_SPLITS (250) on the primary L128 grid
    rng = np.random.default_rng(SEED_SPLIT + 1)
    boot_ids = set(rng.choice(len(splits), min(25, len(splits)), replace=False).tolist())
    splits_nat = splits[:min(C.N_SPLITS_NATIVE, len(splits))]   # N_SPLITS_NATIVE (60) per native grid
    boot_nat = set(rng.choice(len(splits_nat), min(25, len(splits_nat)), replace=False).tolist())
    # only valid bins are decomposed: Ucv = Layer-0-clean, 29/29-complete, screen-universe bins
    A.cv_setup(gram29, YL, YO, Ucv, STRATA29, subsets, fallback_X)
    t_cv = time.time()
    with ctx.Pool(a.threads) as pool:
        outs = pool.map(A.cv_one, [(j, sp[0], sp[1], j in boot_ids) for j, sp in enumerate(splits)], chunksize=4)
    cv_rate = dict(primary=dict(n_bins=int(len(Ucv)), n_splits=len(splits), sec=round(time.time() - t_cv, 1)))
    cv_rows = [r for o in outs for r in o[0]]
    cv_vecs = [v for o in outs for v in o[1]]
    cv_nfb = int(sum(o[2] for o in outs))
    cv_sum = A.summarize_cv(cv_rows)
    cv_boot = A.cv_bootstrap(cv_vecs, blk[Ucv], nboot=C.CV_NBOOT)
    del cv_vecs, outs
    for r in cv_sum:
        b = cv_boot.get(r["q"]) if (r["subset"] == "all" and r["mode"] == "excess") else None
        rr = OrderedDict(section="split_half_cv", screen="none(discovery=half)", cohort=PRIMARY,
                         set=f"{r['subset']}|{r['mode']}|top{int(round(r['q'] * 100))}%", **r)
        rr.update(A.cv_ci_fields(r, b))
        t2.append(rr)
    # native-grid reverse check: same splits, bins defined on each canonical assembly's own grid
    grid_cv, grid_info = [], {}
    for g in CANONICAL_GRIDS:
        G_ = GRID[g]
        # primary universe: (i) native bin > 30 bins from the native chromosome ends, (ii) mapped L128 bin m in
        # the primary CV universe Ucv (Layer-0 clean, L128 end margin, 29/29 finite primary YL & YO, screen252
        # universe), (iii) 29/29 finite own IS at t_j on the native grid
        okg, nat_end = native_grid_mask(G_["j"], G_["nbn"], G_["U"], in_Ucv, G_["YO"])
        Ug = G_["U"][okg]
        assert np.all(in_Ucv[Ug]), f"native grid {g}: kept bins outside the primary CV universe"
        YLg, YOg = YL[:, Ug], G_["YO"][:, okg]
        blk_g = G_["chrom"][okg].astype(np.int64) * 100000 + G_["j"][okg] // C.BLOCK_BINS
        grid_info[g] = dict(n_native_bins_mapped=int(len(G_["U"])), n_native_end_masked=int(nat_end.sum()),
                            n_not_in_screen_universe=int((~SCR["screen252"]["universe"][G_["U"]]).sum()),
                            n_not_in_primary_Ucv=int((~in_Ucv[G_["U"]]).sum()),
                            all_kept_in_primary_Ucv=bool(np.all(in_Ucv[Ug])),
                            n_cv_bins=int(len(Ug)), n_distinct_L128_bins=int(len(np.unique(Ug))),
                            n_splits=len(splits_nat))
        if len(Ug) < 10:
            grid_info[g]["status"] = "unestimable_low_signal"
            continue
        A.cv_setup(gram29, YLg, YOg, Ug, STRATA29, OrderedDict(all=np.arange(len(Ug))), fallback_X,
                   y_cols=np.arange(len(Ug)))
        t_g = time.time()
        with ctx.Pool(a.threads) as pool:
            og = pool.map(A.cv_one, [(j, sp[0], sp[1], j in boot_nat) for j, sp in enumerate(splits_nat)],
                          chunksize=2)
        cv_rate[g] = dict(n_bins=int(len(Ug)), n_splits=len(splits_nat), sec=round(time.time() - t_g, 1))
        rows_g = [r for o in og for r in o[0]]
        bg = A.cv_bootstrap([v for o in og for v in o[1]], blk_g, nboot=C.CV_NBOOT)
        cv_nfb += int(sum(o[2] for o in og))
        del og
        for r in A.summarize_cv(rows_g):
            b = bg.get(r["q"]) if r["mode"] == "excess" else None
            rr = OrderedDict(section="grid_native_cv", screen="none(discovery=half)", cohort=PRIMARY, grid=g,
                             set=f"native_{g}|{r['mode']}|top{int(round(r['q'] * 100))}%", **r)
            rr.update(A.cv_ci_fields(r, b))
            grid_cv.append(rr)
    A._CV.clear()
    del GRID
    for v in cv_rate.values():
        v["bins_x_splits_per_sec"] = round(v["n_bins"] * v["n_splits"] / max(v["sec"], 1e-3), 1)
    tele["cv_throughput"] = cv_rate
    t2.extend(grid_cv)
    write_tsv(OUT / "cv_split_evaluations.tsv", cv_rows)
    step("split_half_cv", t)

    # ---------------------------------------------------------------- 10 A01 bridge
    t = time.time()
    from rs_bridge import run_bridge
    if "A01" not in CHROMS:
        raise RuntimeError("the A01 bridge needs chromosome A01 in CHROMS")
    bridge = run_bridge({s: scans[s]["legacy_A01"] for s in SAMPLES29}, my_X_A01)   # errors propagate
    del my_X_A01
    log("bridge", {k: v for k, v in bridge.items() if not isinstance(v, dict)})
    step("a01_bridge", t)

    # ---------------------------------------------------------------- 11 TE event catalogue & tiers
    t = time.time()
    lib = E.te_lib_classes()
    _G.update(telib=lib)
    E.load_te_intervals(REF, lib)               # build the shared cache once
    with ctx.Pool(min(a.threads, 8)) as pool:
        pev = dict(pool.map(_events_worker, [(s, {c: dict(D=scans[s]["chrom"][c]["D"], I=scans[s]["chrom"][c]["I"],
                                                            gaps=scans[s]["chrom"][c]["gaps"]) for c in CHROMS})
                                             for s in SAMPLES29], chunksize=1))
    _G.clear()
    paf_raw = E.concat_events(*pev.values())      # unmerged per-assembly PAF events (tier masks)
    paf_m = E.merge_events(list(pev.values()))    # cross-assembly merge (te_max = max; counts only)
    del pev
    clu = E.load_clusters()
    pav, seqs, pav_st = E.parse_pav_vcf()
    te_ref = E.load_te_intervals(REF, lib)
    te = np.full(E.n_events(pav), np.nan)
    for ci in np.unique(pav["chrom"]):
        m = (pav["chrom"] == ci) & (pav["kind"] == 0)
        te[m] = E.te_frac(te_ref.get(CHROMS[ci]), pav["s"][m], pav["e"][m])
    # minimap2 runs alone in the parent (no pool alive): -t = allocated threads; failures raise
    frac, mm_info = E.minimap2_te_frac(seqs, a.threads, f"{os.getpid()}_{int(time.time())}")
    del seqs
    mi = (pav["kind"] == 1) & (pav["seq_id"] >= 0)
    te[mi] = frac[pav["seq_id"][mi]]
    pav["te"], pav["te_max"] = te, te.copy()
    # tier masks: the raw union of EVERY qualifying event, no cross-source dedup (a Bucket-4/TE record next to
    # a nonTE record can never be dropped); counts / sum_dL: same-locus merge with te = max, dL = max
    EV_raw = E.concat_events(clu, paf_raw, pav)
    EV = E.merge_loci(E.concat_events(clu, paf_m, pav))
    del paf_raw
    ev_stats = dict(n_clusters=E.n_events(clu), n_paf_merged=E.n_events(paf_m), n_pav_filtered=E.n_events(pav),
                    n_events=E.n_events(EV), n_events_raw_union=E.n_events(EV_raw), pav_vcf=pav_st, minimap2=mm_info,
                    te_unknown_frac=float(np.mean(~np.isfinite(EV["te"]))) if E.n_events(EV) else math.nan,
                    paf_len_hist={f"[{lo},{hi})": int(((EV_raw["source"] == E.SRC_PAF) & (EV_raw["L"] >= lo)
                                                      & (EV_raw["L"] < hi)).sum())
                                  for lo, hi in ((50, 2000), (2000, 50001), (50001, 1 << 62))})
    log("events", {k: v for k, v in ev_stats.items() if not isinstance(v, dict)})
    TIERS = OrderedDict()
    for wn, wb in (("W100kb", 5), ("W20kb", 1)):
        for dl in (200, 50):
            TIERS[f"{wn}_dL{dl}"] = E.bin_tiers(EV_raw, genome, w_bins=wb, dl_min=dl, summary_ev=EV)
    del EV_raw
    PT = TIERS["W100kb_dL200"]
    multi = np.zeros(genome.n)
    secd = np.zeros(genome.n)
    for s in SAMPLES29:
        for c in CHROMS:
            multi[genome.sl(c)] += scans[s]["chrom"][c]["multi"] / 29
            secd[genome.sl(c)] += scans[s]["chrom"][c]["secd"] / 29
    flank_multi = E._window(genome, multi, 5, "sum") / 11
    flank_secd = E._window(genome, secd, 5, "sum") / 11
    step("te_catalogue", t)

    # ---------------------------------------------------------------- 12 TE bridge analyses
    t = time.time()
    t3 = []
    Ue = ce.U[SCR["screen252"]["universe"][ce.U]]
    tierU = PT["tier"][Ue]

    def tier_masks(T, U):
        lab = T["tier"][U]
        # Bucket 4 (chimeric / sub-threshold / NaN-te) is audited but excluded from the Tier 1/2/3 contrasts
        return OrderedDict([("Tier1_TE_PAV", lab == "Tier1_TE_PAV"),
                            ("Tier2_NonTE_PAV", lab == "Tier2_NonTE_PAV"), ("Tier3_Pure_SNP", lab == "Tier3_Pure_SNP"),
                            ("Tier1_broad_te50", T["tier1_broad"][U])])
    for vn, T in TIERS.items():
        for scope, msk in (("layer0_clean", clean), ("eval_universe", np.isin(np.arange(genome.n), Ue))):
            t3.append(OrderedDict(section="tier_audit", set=scope, variant=vn, **E.tier_audit(T, msk)))
    tm = tier_masks(PT, Ue)
    for sname in ENRICH_SETS:
        ins = np.isin(Ue, SETS["screen252"][sname])
        for r in A.enrichment(ins, tierU, blk[Ue], tm):
            t3.append(OrderedDict(section="enrichment", set=sname, variant="W100kb_dL200", **flat_summary(r)))
    for sname in TIER_SETS:
        bins = SETS["screen252"][sname]
        for tn, m in tm.items():
            for sg in ("All", "At", "Dt"):
                mm = m & np.isin(Ue, bins)
                if sg != "All":
                    mm &= np.array([CHROMS[i][0] == sg[0] for i in genome.chrom_idx[Ue]], bool)
                t3.append(OrderedDict(section="tier_shadow", set=sname, variant="W100kb_dL200", tier=tn, subgenome=sg,
                                      **flat_summary(ce.summary(Ue[mm], blk))))
        mx = PT["max_dl"][Ue]
        ins = np.isin(Ue, bins)
        for lo_, hi_ in A.LEN_STRATA:
            mm = ins & (mx >= lo_) & (mx < hi_)
            t3.append(OrderedDict(section="length_strata", set=sname, variant="W100kb_dL200",
                                  tier=f"maxdL[{lo_},{hi_})", **flat_summary(ce.summary(Ue[mm], blk))))
        mm = ins & (tierU == "Tier3_Pure_SNP")
        t3.append(OrderedDict(section="length_strata", set=sname, variant="W100kb_dL200", tier="Tier3_noPAV",
                              **flat_summary(ce.summary(Ue[mm], blk))))
    for sname in ("R2>0.20", "FDR<0.05"):
        sel = ce.local(np.intersect1d(SETS["screen252"][sname], Ue))
        b = ce.U[sel]
        d = ce.R2L[sel] - ce.R2O[sel]
        X1 = [np.log1p(PT["max_dl"][b]), np.log1p(PT["sum_dl"][b]), (PT["tier"][b] == "Tier1_TE_PAV").astype(float),
              flank_multi[b]]
        nm = ["log1p_maxdL", "log1p_sumdL", "I_T1", "flank_multi_cov"]
        for model, X, names in (("M1", X1, nm), ("M2_plus_secondary_density", X1 + [flank_secd[b]],
                                                 nm + ["secondary_density"])):
            o = A.ols_cluster(d, X, blk[b], names)
            for cf in o.get("coef", []):
                t3.append(OrderedDict(section="ols_cluster_robust", set=sname, variant="W100kb_dL200", model=model,
                                      n_bins=o["n"], n_clusters=o["n_clusters"], r2=o.get("r2"), **cf))
            if not o.get("coef"):
                t3.append(OrderedDict(section="ols_cluster_robust", set=sname, model=model, status=o["status"]))
        for r in A.decomposition(d, PT["tier"][b]):
            t3.append(OrderedDict(section="decomposition", set=sname, variant="W100kb_dL200", **r))
    step("te_bridge", t)

    # ---------------------------------------------------------------- 13 sensitivity matrix
    t = time.time()
    t4 = []
    for cname, cev in CE.items():
        for scn in screens:
            for sname in SCREEN_SETS_MAIN:
                r = cev.summary(SETS[scn][sname], blk)
                t4.append(OrderedDict(section="cohort_x_screen", cohort=cname, screen=scn, set=sname,
                                      n_samples=cev.info.get("n_samples"), **flat_summary(r)))
    for vn, T in TIERS.items():
        tmv = tier_masks(T, Ue)
        for sname in ("FDR<0.05", "R2>0.30"):
            ins = np.isin(Ue, SETS["screen252"][sname])
            for tn in ("Tier1_TE_PAV", "Tier2_NonTE_PAV", "Tier3_Pure_SNP"):
                r = ce.summary(Ue[ins & tmv[tn]], blk)
                t4.append(OrderedDict(section="tier_variant", cohort=PRIMARY, screen="screen252", set=sname,
                                      variant=vn, tier=tn, **flat_summary(r)))
    for r in cv_sum:
        if r["subset"] != "all" and r["mode"] == "excess":
            t4.append(OrderedDict(section="grid_origin_cv", cohort=PRIMARY, set=f"{r['subset']}|top{int(round(r['q'] * 100))}%",
                                  **{k: r[k] for k in ("n_evals", "delta_fwd_mean", "delta_rev_mean", "asym_mean",
                                                       "asym_p2.5", "asym_p97.5", "frac_asym_gt0", "status")},
                                  ci_status=A.cv_ci_fields(r, None)["ci_status"]))     # no bootstrap for subsets
    for r in grid_cv:
        if r["mode"] == "excess":
            t4.append(OrderedDict(section="grid_native_cv", cohort=PRIMARY, set=r["set"],
                                  **{k: r.get(k) for k in ("n_evals", "delta_fwd_mean", "delta_rev_mean", "asym_mean",
                                                           "asym_p2.5", "asym_p97.5", "frac_asym_gt0",
                                                           "asym_ci_boot_lo", "asym_ci_boot_hi", "status",
                                                           "ci_status")}))
    for tag in ("266L", "252L_drop14L"):
        if tag in bridge:
            t4.append(OrderedDict(section="A01_bridge_check", cohort="Legacy_29_unadj(A01,legacy Lift)", screen=tag,
                                  **{k: v for k, v in bridge[tag].items()}))
    step("sensitivity", t)

    # ---------------------------------------------------------------- 14 table 1
    ca = defaultdict(list)
    for r in ctrlA:
        ca[r["chrom"]].append(r)
    cb = {r["chrom"]: r for r in ctrlB}
    t1 = []
    fdr_bins = SETS["screen252"]["FDR<0.05"]
    r3_bins = SETS["screen252"]["R2>0.30"]

    def chrom_row(c, m):
        sc = SCR["screen252"]
        r = OrderedDict(chrom=c, subgenome=subgenome(c) if c != "genome" else "all", n_bins=int(m.sum()),
                        n_end_mask=int((l0["end"] & m).sum()), n_lowmap=int((l0["lowmap"] & m & ~l0["end"]).sum()),
                        n_breakpoint=int((l0["breakpoint"] & m).sum()), n_layer0_clean=int((clean & m).sum()),
                        n_screen_universe=int((sc["universe"] & m).sum()),
                        n_R2gt0p30=int((m[r3_bins]).sum()), n_FDRlt0p05=int((m[fdr_bins]).sum()),
                        median_snps_per_window=float(np.median(sc["nsnp"][m & sc["universe"]])) if (m & sc["universe"]).any() else math.nan)
        rows = ca[c] if c != "genome" else ctrlA
        nf = sum(x["n_fwd_mapped"] for x in rows)
        med = lambda k: float(np.nanmedian(v)) if np.isfinite(v := np.array([x[k] for x in rows], float)).any() else math.nan
        mn = lambda k: float(np.nanmin(v)) if np.isfinite(v := np.array([x[k] for x in rows], float)).any() else math.nan
        r["ctrlA_n_fwd_mapped"] = int(nf)
        r["ctrlA_n_both_mapped"] = int(sum(x["n_both_mapped"] for x in rows))
        r["ctrlA_pct_exact_of_fwd_median"] = med("pct_exact_of_fwd")
        r["ctrlA_pct_le1_of_fwd_median"] = med("pct_le1_of_fwd")
        r["ctrlA_pct_exact_of_fwd_min"] = mn("pct_exact_of_fwd")
        r["ctrlA_pct_exact_of_both_median"] = med("pct_exact_of_both")
        if c != "genome":
            r["ctrlB_pearson"], r["ctrlB_spearman"], r["ctrlB_var_frac"] = (cb[c]["pearson"], cb[c]["spearman"],
                                                                          cb[c]["var_frac_explained"])
        for sname, bins in (("FDR<0.05", fdr_bins), ("R2>0.30", r3_bins)):
            s = ce.summary(bins[m[bins]], blk)
            tagk = sname.replace("<", "lt").replace(">", "gt").replace(".", "p")
            for k in ("n_bins", "dR2_L", "dR2_own", "shadow", "status", "ci_status"):
                r[f"{tagk}_{k}"] = s.get(k)
            r[f"{tagk}_shadow_ci_lo"], r[f"{tagk}_shadow_ci_hi"] = s.get("shadow_ci", (math.nan, math.nan))
        return r
    for c in CHROMS:
        t1.append(chrom_row(c, genome.chrom_idx == CHROM_INDEX[c]))
    t1.append(chrom_row("genome", np.ones(genome.n, bool)))

    # ---------------------------------------------------------------- 15 write tables, figures, report
    write_tsv(OUT / "table1_26chr_summary.tsv", t1)
    write_tsv(OUT / "table2_multithreshold_bidirectional.tsv", t2)
    write_tsv(OUT / "table3_te_3tier_decomposition.tsv", t3)
    write_tsv(OUT / "table4_sensitivity_matrix.tsv", t4)
    np.savez_compressed(OUT / "per_bin_primary.npz", U=ce.U, R2L=ce.R2L, R2O=ce.R2O, nbL=ce.nbL, nbO=ce.nbO,
                        R2_screen=SCR["screen252"]["R2"], q_screen=SCR["screen252"]["q"],
                        universe=SCR["screen252"]["universe"], tier=PT["tier"].astype("U16"),
                        chrom_idx=genome.chrom_idx, local=genome.local)
    summary = dict(
        n_bins_genome=genome.n, n_layer0_clean=int(clean.sum()), breakpoint_sources=dict(bp_src),
        screen={k: dict(universe=int(v["universe"].sum()), fdr05=int((v["q"] < 0.05).sum()),
                        r2gt030=int(len(SETS[k]["R2>0.30"])), n_fallback=v["n_fallback"], q_monotone=v["q_monotone"])
                for k, v in SCR.items()},
        cohorts={k: v.info for k, v in CE.items()}, snp=snp_stats, events=ev_stats, bridge=bridge,
        cv=dict(n_splits=len(splits), n_evals=2 * len(splits), n_splits_native_grid=len(splits_nat),
                n_fallback=cv_nfb, n_universe=int(len(Ucv)),
                subsets={k: int(len(v)) for k, v in subsets.items()}, boot=cv_boot, native_grid=grid_info,
                null="exact closed-form within-stratum permutation expectation (N_perm -> infinity limit)"),
        subgenome_tests=sub_rows,
        paf={s: dict(kind=scans[s]["paf_kind"], **scans[s]["stats"]) for s in SAMPLES29})
    json.dump(jsonable(summary), open(OUT / "run_summary.json", "w"), indent=1)
    t = time.time()
    import rs_figures                                # failures propagate: no SUCCESS.json
    fig_info = rs_figures.make_all(OUT, t1, t2, t3, perchrom)
    step("figures", t)
    import rs_report
    rs_report.write_report(OUT, summary, t1, t2, t3, t4, fig_info)

    # ---------------------------------------------------------------- 16 hard gates, SUCCESS.json
    bad = [f for f in EXPECTED_OUTPUTS if not (OUT / f).is_file() or (OUT / f).stat().st_size == 0]
    if bad:
        raise RuntimeError(f"expected outputs missing or empty: {bad}")
    if C.BRIDGE_EXPECT is not None and bridge.get("reproduced_266L") is not True:
        raise RuntimeError(f"A01 bridge did not reproduce the legacy 266L result: {bridge.get('266L')} vs "
                           f"{bridge.get('expected_266L')}")
    tele["wall_sec"] = round(time.time() - T0, 1)
    tele.update(rusage_all())
    tele.update(mem.stop())
    files = sorted(p for p in OUT.iterdir() if p.is_file() and p.name != "SUCCESS.json")
    succ = dict(status="success", out_dir=str(OUT), provenance=prov,
                telemetry=tele, outputs={p.name: dict(sha256=sha256(p), bytes=p.stat().st_size) for p in files},
                bridge_reproduced_266L=bridge.get("reproduced_266L"), figures=fig_info)
    tmp = OUT / f"SUCCESS.json.tmp.{os.getpid()}"
    json.dump(jsonable(succ), open(tmp, "w"), indent=1)
    os.replace(tmp, OUT / "SUCCESS.json")
    log("DONE", tele["wall_sec"], "s")


if __name__ == "__main__":
    main()
