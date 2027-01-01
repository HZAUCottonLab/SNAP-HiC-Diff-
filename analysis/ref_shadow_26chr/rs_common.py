"""Shared constants, path guards, chromosome helpers and insulation readers.

Every upstream path below is opened read-only.  Every output path must resolve
under OUT_ROOT (checked by out_path()).  No fixed file names are ever written
in /tmp.
"""
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

# ----------------------------------------------------------------------------- frozen parameters
BIN = 20000
END_MASK = 30            # bins b <= 30 or b >= n-30 are masked (legacy is301/cisq `ok` rule)
SMOOTH_H = 25            # 51-bin moving mean, needs >= 25 finite bins
WIN = 10                 # +-10 bins (+-200 kb) local SNP window
MIN_SNP_SCREEN = 15
K_SCREEN = 3
K_LOCAL = 2
NPERM_SCREEN = 200
NPERM_EVAL = 1000
NBOOT = 1000
N_SPLITS = 250           # split-half CV on the primary L128 grid (500 directional evaluations)
N_SPLITS_NATIVE = 60     # per native grid (L021, H1389): 120 directional evaluations each
SEED = 20261231
SEED_BOOT = 20261232
SEED_SPLIT = 20261233
BLOCK_BINS = 50          # 1 Mb genomic block
SHADOW_MIN_DL = 0.005
SHADOW_MIN_BINS = 10
MAP_MIN_FRAC = 0.80      # Layer 0: >= 80 % of the 29 assemblies mapped
BP_FLANK_BINS = 5        # Layer 0: +-100 kb around macro-rearrangement breakpoints
TRA_MIN_LEN = 50000      # Layer 0: TRA_position.bed rows >= 50 kb (see SPEC.md section 2)
INV_MIN_LEN = 0          # all INV rows (169 rows, median 470 kb)
PAF_INV_MIN_LEN = 50000  # primary PAF blocks on the minority strand, target span >= 50 kb
GAP_MIN = 50             # CIGAR D/I >= 50 bp interrupts the base-exact liftover
PAF_MIN_MAPQ = 20
PAF_MIN_SPAN = 10000
LEGACY_MAPQ, LEGACY_ALN = 5, 4000
THIN = 20                # 1-in-20 SNP thinning for LOCO PCs
N_PC = 10

CHROMS = ["A%02d" % i for i in range(1, 14)] + ["D%02d" % i for i in range(1, 14)]
CHROM_INDEX = {c: i for i, c in enumerate(CHROMS)}

SAMPLES29 = sorted("""H1389 H1394 H1396 H1398 H1405 H1406 H1408 H1409 H1410 H1412 H1420 H1422 H1427
H1429 H1436 L021 L070 L129 L134 L158 L201 L209 L227 L230 L248 L289 L319 L339 L347""".split())
L14 = [s for s in SAMPLES29 if s[0] == "L"]
H15 = [s for s in SAMPLES29 if s[0] == "H"]
REF = "L128"
EXCL11 = {"L134", "L158", "L201", "L211", "L230", "L251", "L319", "L289", "L128", "L282", "H1410"}
SCREEN_SENS_DROP = {"L211", "L251", "L282"}
COOLER_BALANCED = {"L129", "L248"}
CANONICAL_GRIDS = ["L021", "H1389"]

COHORTS = {   # name -> (samples, adjust L/H, stratified permutations)
    "Primary_29_LH_adj": (SAMPLES29, True, True),
    "Legacy_29_unadj": (SAMPLES29, False, False),
    "ICE27_LH_adj": ([s for s in SAMPLES29 if s not in COOLER_BALANCED], True, True),
    "Clean22_LH_adj": ([s for s in SAMPLES29 if s not in EXCL11], True, True),
    "Cultivated14_L_only": (L14, False, False),
}
PRIMARY = "Primary_29_LH_adj"

# ----------------------------------------------------------------------------- upstream paths (read-only)
HOME = Path("/share/home/xhhuang24")
CWORLD = HOME / "project/PanTE/SNAP-HiC-Diff/results/cworld_insulation"
FEAT_TAD = HOME / "biodata/PanGenome_3Dgenome/Features/TAD"
S1_CHAIN = HOME / "project/pan3Dgenome/Review/reviewer3_result/S1/results/chain"
PAF_CACHE_RO = HOME / "project/PanTE/Features/recompute_L129_L248_20261231/staged_outputs/paf_cache"
LEGACY_JSON = HOME / "project/PanTE/Features/recompute_L129_L248_20261231/staged_outputs/dual_coord_29samples.json"
CHK = HOME / "project/PanTE/SNAP-HiC-Diff_backup_20261228/pan3d_checks_20261229"
META = CHK / "metadata301.tsv"
SNP_VCF_DIR = HOME / "biodata/pan_3Dgenome/SNP/result/imputed"     # files HC04_<A01..D13>_impute.vcf.gz
STAGE0 = HOME / "project/PanTE/pan3d_stage0"
CLUSTERS = STAGE0 / "result_v1/events/clusters.tsv"
REARR_LD = STAGE0 / "result_v1/eaglec2/rearrangement_ld.tsv"
INV_BED = HOME / "biodata/pan_3Dgenome/PanGenome/rawdata/INV_position.bed"
TRA_BED = HOME / "biodata/pan_3Dgenome/PanGenome/rawdata/TRA_position.bed"
PAV_VCF = HOME / "biodata/pan_3Dgenome/PAV/result/all_sample_merge_pav_GT.vcf.gz"
TE_DIR = HOME / "biodata/genome/panGenome/TE/panEDTA2"
TE_LIB = TE_DIR / "genome_list.panEDTA.txt.panEDTA.TElib.fa"
L128_FAI = HOME / "biodata/genome/l128/l128.chr.fa.fai"
NONTE_CLASSES = {"Simple_repeat", "Low_complexity", "Satellite", "rRNA", "tRNA"}   # = stage-0 config

READ_ONLY_ROOTS = [HOME / "biodata", HOME / "project/PanTE/pan3d_stage0", HOME / "project/PanTE/Features",
                   HOME / "project/pan3Dgenome", HOME / "project/PanTE/SNAP-HiC-Diff/results"]

# legacy A01 bridge expectation (dual_coord_29samples.json, 29_T29); None = not applicable (synthetic runs)
BRIDGE_EXPECT = dict(n=426, attenuation=0.816293, tol=1e-6)
EXPECT_META = 301                  # rows (unique accessions) of metadata301.tsv; cworld IS checked for all
EXPECT_SCREEN = (266, 252, 249)   # L in the SNP VCF, minus the 14 L assemblies, minus SCREEN_SENS_DROP
CV_NBOOT = 200
E2E_TEST = False

# ----------------------------------------------------------------------------- optional override (synthetic e2e only)
# RS_CONFIG=<json> replaces input paths / chromosome list / resampling counts.  Used only by test_synthetic.py
# Test 5 (miniature end-to-end pipeline); the formal job runs under `env -i` without it.
_PATH_KEYS = {"CWORLD", "FEAT_TAD", "S1_CHAIN", "PAF_CACHE_RO", "LEGACY_JSON", "CHK", "META", "SNP_VCF_DIR",
              "STAGE0", "CLUSTERS", "REARR_LD", "INV_BED", "TRA_BED", "PAV_VCF", "TE_DIR", "TE_LIB", "L128_FAI"}
_VALUE_KEYS = {"CHROMS", "NPERM_SCREEN", "NPERM_EVAL", "NBOOT", "N_SPLITS", "N_SPLITS_NATIVE", "CV_NBOOT",
               "BRIDGE_EXPECT", "EXPECT_SCREEN", "EXPECT_META", "E2E_TEST"}
CONFIG_PATH = os.environ.get("RS_CONFIG")
if CONFIG_PATH:
    import json as _json
    with open(CONFIG_PATH) as _f:
        _cfg = _json.load(_f)
    _bad = sorted(set(_cfg) - _PATH_KEYS - _VALUE_KEYS - {"EXTRA_READ_ONLY"})
    if _bad:
        raise RuntimeError(f"RS_CONFIG: unknown keys {_bad}")
    for _k, _v in _cfg.items():
        if _k in _PATH_KEYS:
            globals()[_k] = Path(_v)
        elif _k == "EXPECT_SCREEN":
            EXPECT_SCREEN = tuple(_v)
        elif _k in _VALUE_KEYS:
            globals()[_k] = _v
    READ_ONLY_ROOTS = READ_ONLY_ROOTS + [Path(x).resolve() for x in _cfg.get("EXTRA_READ_ONLY", [])]
    CHROM_INDEX = {c: i for i, c in enumerate(CHROMS)}

WORKTREE = Path(__file__).resolve().parents[2]
OUT_ROOT = Path(os.environ.get("RS_OUT_ROOT", str(WORKTREE / "outputs" / "ref_shadow_26chr"))).resolve()
MINIMAP2 = os.environ.get("RS_MINIMAP2", "/share/software/app/arm/minimap2/2.28/bin/minimap2")
ZSTD = os.environ.get("RS_ZSTD", str(HOME / "biosoft/miniconda3/envs/snaphic/bin/zstd"))


def te_gff(sample):
    return TE_DIR / f"{sample}.fa.mod.panEDTA.out.gff"


def out_path(*parts):
    """Path under OUT_ROOT; refuses anything else (and anything under a read-only root)."""
    p = OUT_ROOT.joinpath(*parts).resolve()
    if not str(p).startswith(str(OUT_ROOT) + os.sep) and p != OUT_ROOT:
        raise RuntimeError(f"refusing to write outside OUT_ROOT: {p}")
    for r in READ_ONLY_ROOTS:
        if str(p).startswith(str(r) + os.sep):
            raise RuntimeError(f"refusing to write under read-only root {r}: {p}")
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# ----------------------------------------------------------------------------- chromosome names
def bare(c):
    """'HC04_A01' or 'A01' -> 'A01'; anything else -> ValueError."""
    c = str(c)
    if c.startswith("HC04_"):
        c = c[5:]
    if c not in CHROM_INDEX:
        raise ValueError(f"not a canonical cotton chromosome: {c!r}")
    return c


def bare_or_none(c):
    try:
        return bare(c)
    except ValueError:
        return None


def hc04(c):
    return "HC04_" + bare(c)


bare_chr, hc04_chr = bare, hc04


def snp_vcf_path(chrom):
    """Accepts 'A01' or 'HC04_A01'; always the single-prefix file HC04_A01_impute.vcf.gz."""
    return SNP_VCF_DIR / f"{hc04(chrom)}_impute.vcf.gz"


def paint_bins(s, e, nb, w_bp):
    """Exact two-sided overlap of events [s, e) (0-based, e > s) with the windows
    [b*BIN - w_bp, (b+1)*BIN + w_bp): bins b_lo..b_hi inclusive (clipped to the chromosome)."""
    s = np.asarray(s, np.int64)
    e = np.maximum(np.asarray(e, np.int64), s + 1)
    lo = np.maximum(0, (s - w_bp) // BIN)
    hi = np.minimum(nb - 1, (e + w_bp - 1) // BIN)
    return lo, hi


def expand_ranges(lo, hi):
    """(flat bin index, row index) for inclusive ranges lo..hi (rows with hi < lo contribute nothing)."""
    lo = np.asarray(lo, np.int64)
    n = np.maximum(np.asarray(hi, np.int64) - lo + 1, 0)
    rows = np.repeat(np.arange(len(lo)), n)
    within = np.arange(int(n.sum())) - np.repeat(np.cumsum(n) - n, n)
    return lo[rows] + within, rows


def subgenome(c):
    return "At" if bare(c)[0] == "A" else "Dt"


def chrom_lengths():
    """Exact L128 lengths from the fai (HC04_ prefixed), canonical order."""
    L = {}
    with open(L128_FAI) as f:
        for line in f:
            a = line.split("\t")
            c = bare_or_none(a[0])
            if c:
                L[c] = int(a[1])
    missing = [c for c in CHROMS if c not in L]
    if missing:
        raise RuntimeError(f"fai lacks {missing}")
    return {c: L[c] for c in CHROMS}


def nbins_of(length):
    return int(math.ceil(length / BIN))


class Genome:
    """L128 20 kb grid: per-chromosome bin counts and global offsets."""

    def __init__(self, lengths):
        self.len = dict(lengths)
        self.nb = {c: nbins_of(self.len[c]) for c in CHROMS}
        self.off = {}
        o = 0
        for c in CHROMS:
            self.off[c] = o
            o += self.nb[c]
        self.n = o
        self.chrom_idx = np.concatenate([np.full(self.nb[c], CHROM_INDEX[c], np.int16) for c in CHROMS])
        self.local = np.concatenate([np.arange(self.nb[c]) for c in CHROMS])
        self.block = self.chrom_idx.astype(np.int64) * 100000 + self.local // BLOCK_BINS

    def sl(self, c):
        return slice(self.off[c], self.off[c] + self.nb[c])


# ----------------------------------------------------------------------------- detrending
def smooth(v, h=SMOOTH_H):
    """step2.py / update_dual_coord_29samples.py moving mean (51 bins, >= h finite)."""
    g = np.isfinite(v)
    x = np.where(g, v, 0)
    k = np.ones(2 * h + 1)
    a = np.convolve(x, k, "same")
    b = np.convolve(g.astype(float), k, "same")
    return np.where(b >= h, a / np.maximum(b, 1), np.nan)


def end_mask(n):
    b = np.arange(n)
    return (b <= END_MASK) | (b >= n - END_MASK)


def detrend(x):
    """Mask chromosome ends, then subtract the 51-bin local mean, along the native contiguous grid."""
    x = np.array(x, dtype=np.float64, copy=True)
    x[end_mask(len(x))] = np.nan
    return x - smooth(x)


# ----------------------------------------------------------------------------- insulation readers
def _iter_rows(path):
    hdr = None
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            a = line.rstrip("\n").split("\t")
            if hdr is None:
                hdr = a
                yield None, hdr
                continue
            yield a, hdr


def read_cworld_20k(path, nb):
    """cworld 4 kb insulation -> 20 kb: mean of 5 consecutive 4 kb bins, >= 3 finite (is301.py)."""
    v = np.full(5 * nb, np.nan)
    st = ci = None
    for a, hdr in _iter_rows(path):
        if a is None:
            st, ci = hdr.index("start"), hdr.index("insulationScore")
            continue
        try:
            i = int(float(a[st])) // 4000
            x = float(a[ci])
        except ValueError:
            continue
        if 0 <= i < len(v):
            v[i] = x
    b = v.reshape(-1, 5)
    k = np.isfinite(b).sum(1)
    return np.where(k >= 3, np.nansum(b, 1) / np.maximum(k, 1), np.nan)


def read_native_20k(path, nb=None):
    """Features native 20 kb insulation (column insulationScore, 0-based col 9)."""
    rows = {}
    st = ci = None
    for a, hdr in _iter_rows(path):
        if a is None:
            st, ci = hdr.index("start"), hdr.index("insulationScore")
            if ci != 9:
                raise RuntimeError(f"{path}: insulationScore at column {ci}, expected 9")
            continue
        j = int(a[st]) // BIN
        try:
            rows[j] = float(a[ci])
        except ValueError:
            rows[j] = math.nan
    n = nb if nb is not None else (max(rows) + 1 if rows else 0)
    v = np.full(n, np.nan)
    for j, x in rows.items():
        if j < n:
            v[j] = x
    return v


def cworld_path(sample, chrom):
    return CWORLD / sample / f"{sample}__HC04_{bare(chrom)}--is120001--nt0--ids64001--ss1--immean.insulation"


def native_path(sample, chrom):
    return FEAT_TAD / sample / "20000" / "IS" / f"{sample}_{bare(chrom)}.insulation"


def read_metadata():
    """metadata301.tsv as {accession: row}; duplicate accession IDs are an error (never silently overwritten)."""
    md = {}
    with open(META) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            if not line.strip():
                continue
            a = line.rstrip("\n").split("\t")
            if a[0] in md:
                raise RuntimeError(f"metadata: duplicate sample ID {a[0]} in {META}")
            md[a[0]] = dict(zip(hdr, a))
    return md


def covariates(md, samples):
    """4 Hi-C technical covariates: log10(cis_M), short_frac_lt20kb, trans_frac, dup_frac."""
    return np.array([[math.log10(float(md[s]["cis_M"])), float(md[s]["short_frac_lt20kb"]),
                      float(md[s]["trans_frac"]), float(md[s]["dup_frac"])] for s in samples])


def finite_or_none(x):
    if x is None:
        return None
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None
