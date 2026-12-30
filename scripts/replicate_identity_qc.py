"""Do the two Hi-C replicates of each accession come from the same material?

Signal A: at every structural-variant (SV) locus, a carrier fraction f in [0, 1] per replicate.
    s = (O_ref - C_ref) / (A_ref - C_ref)   contacts across the reference junctions; carriers lose them
    v = (O_var - A_var) / (B_var - A_var)   contacts at the variant junctions; carriers gain them
    f = v / (v + s), with s and v clipped at 0
O is a sum of raw counts. A is its expectation on the reference chromosome, B (variant junction) and C
(reference junction) on the rearranged one. Every expectation is P(distance) / (w_i * w_j): the distance
decay of the same replicate and chromosome, times the ICE biases. A different decay therefore cancels.
Signal B: a coverage fingerprint from ICE weights and masked bins. It can only withhold a pass.

All thresholds are the constants below. They were fixed before any real result was computed.
Usage (compute node only): replicate_identity_qc.py --outdir DIR [--resume OLD_DIR/partial]
"""
import argparse
import csv
import hashlib
from importlib.metadata import version
import json
from multiprocessing import Pool
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
import zipfile

import h5py
import numpy as np
import pandas as pd
from scipy import stats
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from code_provenance import VARIABLE, _from_file

HOME = Path("/share/home/xhhuang24")
MANIFEST = HOME / "project/PanTE/background_pool/mcool_10kb/mcool_manifest.tsv"
SV_DIR = HOME / "biodata/PanGenome_3Dgenome/SV"
GAPS = HOME / "biodata/genome/panGenome/L128/HC04_gap_region.bed"
FAI = HOME / "biodata/genome/l128/l128.chr.fa.fai"
QUALITY = {"old": HOME / "biodata/pan_3Dgenome/HiC_result/12D/statistics/HiC_quality_old.xlsx",
           "new": HOME / "biodata/pan_3Dgenome/HiC_result/Z_StaDir/statistics/HiC_quality_new.xlsx"}
FIGURE_SKILL = HOME / ".claude/skills/scipilot-figure-skill/scripts"
GROUP = "resolutions/10000"
BIN = 10_000
REFERENCE = "L128"
# Non-inverted share (about 1 - f) of rep1 and rep2 in the six accessions flagged by an earlier test of the known loci.
EARLIER = {"L319": {"HC04_A08": (0.017, 0.480), "HC04_A01": (0.117, 0.599)},
           "L230": {"HC04_A08": (0.018, 0.310), "HC04_A01": (0.126, 0.358)},
           "L158": {"HC04_A08": (0.293, 0.532)}, "L201": {"HC04_A01": (0.328, 0.707)},
           "L211": {"HC04_A08": (0.325, 0.034)}, "L134": {"HC04_A01": (0.235, 1.064)}}
KNOWN = [("HC04_A08", 49.55e6), ("HC04_A08", 64.18e6), ("HC04_A08", 78.22e6), ("HC04_A08", 96.44e6),
         ("HC04_A01", 18.76e6), ("HC04_A01", 20.32e6), ("HC04_A01", 21.04e6)]

# Loci
MIN_SPAN = 500_000          # a shorter event barely changes the expected contacts
MERGE_BP = 30_000           # calls of one locus
EVENT_BP = 200_000          # loci sharing a breakpoint are one event
KNOWN_BP = 100_000
WIDTH, GAP, BLOCK = 10, 2, 2    # window of 10 bins that starts 2 bins from the breakpoint; 2-bin blocks
MIN_VALID, MIN_EXPECTED, MIN_SIGNAL = 0.5, 50, 0.3
CARRIER, NONCARRIER = 0.7, 0.2
MIN_NONCARRIERS = 5         # accessions with f <= 0.2 in both replicates
# Decision
TAU = 0.05                  # SD of a replicate difference that counts alone do not explain
MIN_EVENTS, MIN_CHROMS = 5, 2
MIN_SHIFT = 0.2
ALPHA = 0.05
N_ACCESSIONS = 36           # Bonferroni factor, also when some accessions are not testable
MAX_LIMIT = 0.25            # a consistent accession must exclude this mixture ...
MIN_RESOLVED = 0.8          # ... with at least this share of the other accessions
MIN_MIXTURE = 0.1
POWER_Z = 3.29              # 1.645 + 1.645: 95 % power at a one-sided 5 % level
FINGERPRINT_MARGIN = 0.05
MIN_GROUPS = 10             # a control rate from fewer groups is not evaluable
MAX_FALSE = 0.05            # share of accessions that a control without any true shift may call discordant
MAX_NULL_DISCORDANT, MIN_NULL_EVALUABLE = 1, 30     # accessions, of the 36, on the pseudo-loci of one state
SEED = 20261230

OV, AV, BV, OR, AR, CR = range(6)
CONTROL_FAILED, CONTROL_NOT_EVALUABLE = 3, 4


# ---------------------------------------------------------------- inputs

def read_fai(path=FAI):
    with open(path) as handle:
        return {f[0]: int(f[1]) for f in (line.split("\t") for line in handle)}


def read_xlsx(path):
    """Rows of the first sheet; the environment has no openpyxl."""
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(path) as archive:
        shared = []
        if "xl/sharedStrings.xml" in archive.namelist():
            shared = ["".join(t.text or "" for t in item.iter(ns + "t"))
                      for item in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
    for row in sheet.iter(ns + "row"):
        cells = {}
        for cell in row.iter(ns + "c"):
            value = cell.find(ns + "v")
            text = "".join(t.text or "" for t in cell.iter(ns + "t")) if value is None else value.text
            cells[re.match("[A-Z]+", cell.get("r")).group()] = shared[int(text)] if cell.get("t") == "s" else text
        yield cells


def library_batches(samples, totals, tables=None):
    """{sample: (batch, note)}. rep1 is library A and rep2 is B; the matrix total must equal the table count."""
    if tables is None:
        tables = {batch: {r.get("C"): int(float(r["B"])) for r in read_xlsx(path)
                          if r.get("A") == "valid_interaction_rmdup"} for batch, path in QUALITY.items()}
    found = {}
    for sample in samples:
        accession, replicate = sample.split("_")
        library = accession + {"rep1": "A", "rep2": "B"}[replicate]
        hits = [(batch, totals[sample] / table[library]) for batch, table in tables.items() if table.get(library)]
        if len(hits) != 1:
            found[sample] = ("unknown", f"{library} is in {len(hits)} tables")
        else:
            batch, ratio = hits[0]
            found[sample] = (batch, "count matches" if abs(ratio - 1) < 0.005
                             else f"by name only: matrix has {ratio:.3f} of the contacts in the table")
    return found


def read_calls(folder, sizes):
    """Intrachromosomal calls that imply a lost reference junction, a check of the coordinates, and every call end.

    Positions are 0-based bin starts: all 52,052 are divisible by the fine-mapped resolution of their call, which
    1-based starts would not be. pos // BIN is therefore the bin that holds the start of the called bin. A breakpoint
    inside a called bin of up to 20 kb lies in that bin or the next, and both are inside the 2-bin gap of the windows.
    """
    kept, n_calls, outside, ends = [], 0, 0, []
    kinds = ("++", "+-", "-+", "--", "++/--", "+-/-+")
    for path in sorted(Path(folder).glob("*.SV_calls.txt")):
        with open(path) as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                n_calls += 1
                p1, p2 = int(r["pos1"]), int(r["pos2"])
                outside += not (p1 <= sizes.get(r["chrom1"], -1) and p2 <= sizes.get(r["chrom2"], -1))
                ends += [(r["chrom1"], p1), (r["chrom2"], p2)]
                kind = max(kinds, key=lambda k: float(r[k]))
                if (r["chrom1"] != r["chrom2"] or p2 - p1 < MIN_SPAN or kind == "-+"
                        or int(r["fine-mapped resolution"]) > 20_000):
                    continue        # a lone -+ junction (tandem duplication) keeps the reference junctions
                kept.append(dict(accession=path.name.split(".")[0], chrom=r["chrom1"], pos1=p1, pos2=p2, kind=kind,
                                 probability=float(r[kind]), resolution=int(r["fine-mapped resolution"])))
    near = [sum(c == chrom and abs(p - pos) <= 40_000 for c, p in ends) for chrom, pos in KNOWN]
    reach = pd.DataFrame(ends, columns=["chrom", "pos"]).groupby("chrom").pos.max()
    check = dict(n_calls=n_calls, n_outside_reference=outside, calls_near_known_breakpoints=near,
                 lowest_last_call_over_chromosome_length=float(min(reach[c] / sizes[c] for c in reach.index
                                                                   if c in sizes)))
    if outside or not all(near):
        raise ValueError(f"SV calls are not in {REFERENCE} coordinates: {check}")
    return kept, check, ends


def merge_calls(calls, gaps=()):
    """Non-redundant loci; `event` joins the loci that share a breakpoint.

    The representative call of a locus has the finest resolution, then the highest probability. Ties go to the smallest
    pos1, pos2 and accession name: an arbitrary choice, but one that does not depend on the order of the input rows."""
    groups = []
    for call in sorted(calls, key=lambda c: (c["resolution"], -c["probability"], c["chrom"], c["pos1"], c["pos2"],
                                             c["accession"])):
        call = {**call, "type": "inv" if call["kind"] in ("++", "--", "++/--") else "del"}
        for group in groups:
            first = group[0]
            if (first["chrom"] == call["chrom"] and first["type"] == call["type"]
                    and abs(first["pos1"] - call["pos1"]) <= MERGE_BP and abs(first["pos2"] - call["pos2"]) <= MERGE_BP):
                group.append(call)
                break
        else:
            groups.append([call])
    loci = []
    for group in groups:
        accessions = sorted({c["accession"] for c in group})
        if len(accessions) < 2 and max(c["probability"] for c in group) < 0.9:
            continue
        first, junctions = group[0], {j for c in group for j in c["kind"].split("/") if j != "-+"}
        loci.append(dict(chrom=first["chrom"], pos1=first["pos1"], pos2=first["pos2"], type=first["type"],
                         junctions="/".join(sorted(junctions)), n_callers=len(accessions), callers=",".join(accessions)))
    loci = pd.DataFrame(loci).sort_values(["chrom", "pos1", "pos2", "type"], ignore_index=True)
    ends = pd.concat([loci[["chrom", p]].rename(columns={p: "pos"}).assign(locus=loci.index) for p in ("pos1", "pos2")])
    ends = ends.sort_values(["chrom", "pos"], ignore_index=True)
    linked = ((ends.chrom == ends.chrom.shift()) & (ends.pos - ends.pos.shift() <= EVENT_BP)).to_numpy()
    a, b = ends.locus.to_numpy()[linked], ends.locus.shift().to_numpy()[linked].astype(int)
    loci["event"] = connected_components(coo_matrix((np.ones(len(a)), (a, b)), shape=(len(loci),) * 2), directed=False)[1]

    def near(points, reach):
        return np.array([any(c == row.chrom and min(abs(row.pos1 - p), abs(row.pos2 - p)) <= reach for c, p in points)
                         for row in loci.itertuples()], bool)
    loci["known"] = near(KNOWN, KNOWN_BP)
    loci["known_event"] = loci.event.isin(loci.event[loci.known])
    loci["near_gap"] = near(gaps, (WIDTH + GAP) * BIN)
    loci.insert(0, "locus", [f"SV{i + 1:04d}" for i in range(len(loci))])
    return loci


def null_loci(loci, ends, gaps, sizes):
    """Pseudo-loci without a breakpoint: one per event, with the span, orientation and, if possible, chromosome of its
    most often called locus. Both ends are at least EVENT_BP from every call end, gap and other pseudo-locus."""
    rng = np.random.default_rng(SEED)
    blocked = {chrom: [p for c, p in [*ends, *gaps] if c == chrom] for chrom in sizes}
    model = loci[~loci.near_gap].sort_values("n_callers", ascending=False, kind="stable").drop_duplicates("event")
    rows = []
    for locus in model.sort_index().itertuples():
        span = locus.pos2 - locus.pos1
        for chrom in sorted(sizes, key=lambda c: (c != locus.chrom, c)):
            starts = np.arange(EVENT_BP, sizes[chrom] - span - EVENT_BP, BIN)
            taken = np.sort(np.r_[-np.inf, blocked[chrom], np.inf])
            for points in (starts, starts + span):
                after = np.searchsorted(taken, points)
                starts = np.where(np.minimum(points - taken[after - 1], taken[after] - points) >= EVENT_BP, starts, -1)
            starts = starts[starts >= 0]
            if len(starts):
                pos1 = int(rng.choice(starts))
                blocked[chrom] += [pos1, pos1 + span]
                rows.append(dict(locus=f"NULL{len(rows) + 1:04d}", chrom=chrom, pos1=pos1, pos2=pos1 + span,
                                 type=locus.type, junctions=locus.junctions, model=locus.locus))
                break
    return pd.DataFrame(rows).sort_values(["chrom", "pos1"], ignore_index=True)


# ---------------------------------------------------------------- scoring one matrix

class Matrix:
    """Small windows of one raw-count cooler, read through its row index."""

    def __init__(self, path, group=GROUP):
        self.file = h5py.File(path, "r", rdcc_nbytes=32 * 2**20)
        g = self.file[group]
        self.bin2, self.count = g["pixels/bin2_id"], g["pixels/count"]
        self.offset = g["indexes/bin1_offset"][:]
        names = [n.decode() if isinstance(n, bytes) else n for n in g["chroms/name"][:]]
        self.lengths = dict(zip(names, map(int, g["chroms/length"][:])))
        starts = g["indexes/chrom_offset"][:]
        self.chroms = {n: (int(starts[i]), int(starts[i + 1])) for i, n in enumerate(names)}
        if not np.issubdtype(self.count.dtype, np.integer) or g.attrs["bin-size"] != BIN:
            raise ValueError(f"{path} does not hold raw counts in {BIN} bp bins")
        if g.attrs.get("storage-mode", "symmetric-upper") != "symmetric-upper":
            raise ValueError(f"{path} is not an upper triangle")
        self.weight = g["bins/weight"][:]
        self.bias = np.where(np.isfinite(self.weight) & (self.weight > 0), 1 / self.weight, 0.0)
        self.total = int(g.attrs["sum"]) if "sum" in g.attrs else int(self.count[:].sum())
        self.curves = {name: self._decay(*span) for name, span in self.chroms.items()}

    def rows(self, lo, hi):
        a, b = self.offset[lo], self.offset[hi]
        return np.repeat(np.arange(lo, hi), np.diff(self.offset[lo:hi + 1])), self.bin2[a:b], self.count[a:b]

    def _decay(self, start, end, rows=8, step=160):
        """Expected balanced contacts at each distance, from 5 % of the rows: sum(raw) / sum(bias_i * bias_j)."""
        n = end - start
        observed, exposure = np.zeros(n), np.zeros(n)
        for lo in range(start + min(step // 2, n // 2), end, step):
            hi = min(lo + rows, end)
            i, j, count = self.rows(lo, hi)
            keep = (j < end) & (self.bias[i] > 0) & (self.bias[np.minimum(j, end - 1)] > 0)
            observed += np.bincount(j[keep] - i[keep], weights=count[keep], minlength=n)
            for row in range(lo, hi):
                exposure[:end - row] += self.bias[row] * self.bias[row:end]
        return smooth_decay(observed, exposure)

    def quadrant(self, chrom, rows, cols, junction_distance):
        """Counts, valid pixels, and expectations at the reference and at the junction distance."""
        start, end = self.chroms[chrom]
        size = (len(rows), len(cols))
        inside = np.logical_and.outer((rows >= 0) & (rows < end - start), (cols >= 0) & (cols < end - start))
        i, j = np.clip(rows, 0, end - start - 1) + start, np.clip(cols, 0, end - start - 1) + start
        a, b, count = self.rows(i.min(), i.max() + 1)
        keep = (b >= j.min()) & (b <= j.max())
        dense = np.zeros((i.max() - i.min() + 1, j.max() - j.min() + 1))
        dense[a[keep] - i.min(), b[keep] - j.min()] = count[keep]
        bias = np.outer(self.bias[i], self.bias[j]) * inside
        valid = bias > 0
        curve = self.curves[chrom]
        apart = np.abs(j[None, :] - i[:, None])
        near = np.broadcast_to(junction_distance, size)
        return dense[np.ix_(i - i.min(), j - j.min())] * valid, valid, curve[apart] * bias, curve[near] * bias

    def score(self, loci):
        """Block sums [locus, quantity, row block, column block] and the valid share of both junction types."""
        step = GAP + np.arange(WIDTH)
        side = {"+": -step, "-": step}      # + keeps the sequence left of the breakpoint, - the one right of it
        junction = step[:, None] + step[None, :]
        n = WIDTH // BLOCK
        sums, share = np.zeros((len(loci), 6, n, n)), np.zeros((len(loci), 2))

        def blocks(x):
            return x.reshape(n, BLOCK, n, BLOCK).sum(axis=(1, 3))
        for k, locus in enumerate(loci.itertuples()):
            p1, p2 = locus.pos1 // BIN, locus.pos2 // BIN
            parts = locus.junctions.split("/")
            for first, second in parts:
                o, valid, far, near = self.quadrant(locus.chrom, p1 + side[first], p2 + side[second], junction)
                sums[k, [OV, AV, BV]] += [blocks(o), blocks(far), blocks(near)]
                share[k, 0] += valid.mean() / len(parts)
            for p in (p1, p2):
                o, valid, here, away = self.quadrant(locus.chrom, p + side["+"], p + side["-"], p2 - p1)
                sums[k, [OR, AR, CR]] += [blocks(o), blocks(here), blocks(away)]
                share[k, 1] += valid.mean() / 2
        return sums, share


def smooth_decay(observed, exposure):
    n = len(observed)
    edges = np.unique(np.r_[np.arange(1, 11), np.geomspace(10, max(n, 11), 70).round()].astype(int))
    edges = edges[edges < n]
    x = np.sqrt(edges * (np.r_[edges[1:], n] - 1.0))
    o, e = np.add.reduceat(observed, edges), np.add.reduceat(exposure, edges)
    good = (o > 0) & (e > 0)
    if good.sum() < 5:
        raise ValueError("too few contacts for a distance decay")
    d = np.maximum(np.arange(n), 1)
    return np.exp(np.interp(np.log(d), np.log(x[good]), np.log(o[good] / e[good])))


# ---------------------------------------------------------------- statistics

def signals(total, floor=0.0):
    """v and s from [..., quantity], clipped at `floor`"""
    with np.errstate(divide="ignore", invalid="ignore"):
        v = (total[..., OV] - total[..., AV]) / (total[..., BV] - total[..., AV])
        s = (total[..., OR] - total[..., CR]) / (total[..., AR] - total[..., CR])
    return np.maximum(v, floor), np.maximum(s, floor)


def fractions(sums, share):
    """f, NaN where unmeasured; f without each row block and column block; v; s"""
    total = sums.sum(axis=(-1, -2))
    v, s = signals(total)
    measured = ((share >= MIN_VALID).all(axis=-1) & (total[..., BV] >= MIN_EXPECTED)
                & (total[..., AR] >= MIN_EXPECTED) & (v + s >= MIN_SIGNAL))
    left_out = np.concatenate([sums.sum(axis=-1), sums.sum(axis=-2)], axis=-1)     # [..., quantity, 2 n blocks]
    vj, sj = signals(np.moveaxis(total[..., None] - left_out, -1, -2))
    with np.errstate(divide="ignore", invalid="ignore"):
        f, fj = v / (v + s), vj / (vj + sj)
    f = np.where(measured, f, np.nan)
    return f, np.where(np.isfinite(fj), fj, f[..., None]), v, s


def jackknife(left_out):
    """Two-way delete-one-block variance: rows plus columns."""
    n = left_out.shape[-1] // 2
    parts = left_out.reshape(*left_out.shape[:-1], 2, n)
    return (n - 1) / n * ((parts - parts.mean(axis=-1, keepdims=True)) ** 2).sum(axis=(-1, -2))


def interval(f, left_out):
    var = jackknife(left_out) + TAU**2 / 2
    df = np.maximum(var**2 / np.maximum(jackknife(left_out) ** 2 / 8, 1e-12), 8)
    half = stats.t.ppf(0.975, df) * np.sqrt(var)
    return np.clip(f - half, 0, 1), np.clip(f + half, 0, 1)


def difference(f1, j1, f2, j2, inflation=(1.0, 1.0)):
    """Shift f2 - f1, its variance and P value. The jackknife is paired, so shared local structure cancels."""
    shift, counted = f2 - f1, jackknife(j2 - j1)
    base = counted + TAU**2
    df = np.maximum(base**2 / np.maximum(counted**2 / 8, 1e-12), 8)
    var = base * np.where((f1 + f2) / 2 > NONCARRIER, inflation[1], inflation[0])
    return shift, var, 2 * stats.t.sf(np.abs(shift) / np.sqrt(var), df)


def inflation_factors(shift, var, mean):
    """max(1, median z^2 / 0.455) for events that are, and are not, near 0 in both replicates"""
    z2, factors = shift**2 / var, []
    for stratum in (mean <= NONCARRIER, mean > NONCARRIER):
        values = z2[stratum & np.isfinite(z2)]
        factors.append(max(1.0, float(np.median(values)) / 0.455) if len(values) >= 30 else 1.0)
    return tuple(factors)


def inflation_table(shift, var, mean, accessions):
    """[x, y]: factors from the pairs that were not flagged earlier, without accessions x and y; [x, x] judges x"""
    n = len(accessions)
    table = np.ones((n, n, 2))
    for x in range(n):
        for y in range(x, n):
            keep = ~np.isin(accessions, list(EARLIER))
            keep[[x, y]] = False
            table[x, y] = table[y, x] = inflation_factors(shift[keep], var[keep], mean[keep])
    return table


def resolvable(gap, chrom):
    """At least 3 events on 2 chromosomes where the two genotypes differ by 0.5"""
    wide = np.abs(np.nan_to_num(gap)) >= 0.5
    return np.array([w.sum() >= 3 and len(set(chrom[w])) >= 2 for w in wide.T], bool)


def mixture_fit(shift, var, own, others):
    """Regress the shift on (other - own): fraction, standard error and explained share per other accession"""
    gap = others - own[:, None]
    ok = np.isfinite(gap)
    g, w = np.where(ok, gap, 0), ok / var[:, None]
    power = (w * g**2).sum(0)
    with np.errstate(divide="ignore", invalid="ignore"):
        m = (w * g * shift[:, None]).sum(0) / power
        r2 = 1 - (w * (shift[:, None] - m * g) ** 2).sum(0) / (w * shift[:, None] ** 2).sum(0)
        return m, 1 / np.sqrt(power), r2


def judge(f1, f2, var, p, chrom, others):
    """The decision rule. `others` is [event, other accession]. Returns the verdict and what it rests on."""
    ok = np.isfinite(f1) & np.isfinite(f2)
    f1, f2, var, p, chrom, others = f1[ok], f2[ok], var[ok], p[ok], chrom[ok], others[ok]
    shift, n, chroms = f2 - f1, int(ok.sum()), np.unique(chrom)
    result = dict(verdict="not_testable", reason="", n_events=n, n_chromosomes=len(chroms),
                  median_shift=np.nan, median_abs_shift=np.nan, max_abs_shift=np.nan, n_shifted_events=0,
                  n_shifted_chromosomes=0, p_two_chromosomes=1.0, n_intermediate_in_both=0,
                  detection_limit=np.inf, share_of_accessions_resolved=0.0, best_source=-1, contaminated="",
                  mixture_fraction=np.nan, mixture_se=np.nan, mixture_r2=np.nan)
    if n:
        result.update(median_shift=np.median(shift), median_abs_shift=np.median(abs(shift)),
                      max_abs_shift=abs(shift).max(),
                      n_intermediate_in_both=int((np.minimum(f1, f2) > .2)[np.maximum(f1, f2) < .8].sum()))
    if n < MIN_EVENTS or len(chroms) < MIN_CHROMS:
        result["reason"] = "too_few_informative_events"
        return result

    large = np.abs(shift) >= MIN_SHIFT
    per_chrom = np.sort([min(1, (chrom == c).sum() * np.min(np.where(large, p, 1)[chrom == c])) for c in chroms])
    # Partial conjunction: rejecting it means that at least two chromosomes are shifted.
    result["p_two_chromosomes"] = min(1, (len(chroms) - 1) * per_chrom[1] * N_ACCESSIONS)
    shifted = large & (p * n * N_ACCESSIONS < ALPHA)
    result.update(n_shifted_events=int(shifted.sum()), n_shifted_chromosomes=len(set(chrom[shifted])))

    seen = resolvable(others - ((f1 + f2) / 2)[:, None], chrom)
    fits = [mixture_fit(sign * shift, var, own, others) for sign, own in ((1, f1), (-1, f2))]
    m, se, r2 = (np.stack(x) for x in zip(*fits))
    limit = np.where(seen, POWER_Z * se.max(axis=0), np.inf)
    if len(limit):
        result["detection_limit"] = float(np.sort(limit)[int(np.ceil(MIN_RESOLVED * len(limit))) - 1])
        result["share_of_accessions_resolved"] = float(np.mean(limit <= MAX_LIMIT))
    low_level = False
    if seen.any():
        score = np.where(seen & (m > 0), r2, -np.inf)
        side, source = np.unravel_index(np.argmax(score), score.shape)
        if np.isfinite(score[side, source]):
            result.update(best_source=int(source), contaminated=f"rep{2 - side}", mixture_fraction=m[side, source],
                          mixture_se=se[side, source], mixture_r2=r2[side, source])
        low_level = bool((seen & (m >= MIN_MIXTURE)
                          & (stats.norm.sf(m / se) * m.size * N_ACCESSIONS < ALPHA)).any())

    if result["p_two_chromosomes"] < ALPHA:
        result.update(verdict="discordant", reason="shifts_on_two_or_more_chromosomes")
    elif shifted.any():
        result["reason"] = "shift_on_one_chromosome_only"
    elif low_level:
        result["reason"] = "possible_low_level_mixture"
    elif result["share_of_accessions_resolved"] < MIN_RESOLVED:
        result["reason"] = "detection_limit_too_high"
    else:
        result.update(verdict="consistent", reason="no_shift_and_mixtures_excluded")
    return result


def patterns(result, f1, f2, var, p):
    """Explanations that the shifts of a discordant accession do not exclude"""
    ok = np.isfinite(f1) & np.isfinite(f2)
    f1, f2, var, p = f1[ok], f2[ok], var[ok], p[ok]
    shift = f2 - f1
    hit = (np.abs(shift) >= MIN_SHIFT) & (p * len(p) * N_ACCESSIONS < ALPHA)      # as in judge
    size, weight = np.abs(shift[hit]), 1 / var[hit]
    if hit.sum() < 2:
        return ["cannot_be_separated"]
    common = stats.chi2.sf((weight * (size - np.average(size, weights=weight)) ** 2).sum(), hit.sum() - 1) >= 0.01
    mixed = np.where(np.abs(f1 - .5) < np.abs(f2 - .5), f1, f2)[hit]
    fits, m = result["mixture_r2"] >= 0.8, result["mixture_fraction"]
    found = []
    if fits and m >= 0.85:
        found.append("sample_swap")
    if fits and m < 0.85:
        found.append("bulk_mixture_with_panel_accession")
    if common and size.mean() < 0.85:
        found.append("bulk_mixture_with_unknown_source")
    if np.mean((mixed > .35) & (mixed < .65)) >= 0.8:
        found.append("single_heterozygous_plant")
    if not common or not fits:
        found.append("residual_segregation")
    return found or ["cannot_be_separated"]


# ---------------------------------------------------------------- coverage fingerprint

def fingerprint(weights, batches):
    """Mate rank per replicate. Columns 2k and 2k+1 are mates."""
    with np.errstate(divide="ignore", invalid="ignore"):
        x = -np.log2(weights)
    x = np.clip(np.nan_to_num(x - np.nanmedian(x, axis=0), nan=-4.0), -4, 1)
    chosen = ((x < -1.5).sum(1) >= 4) & ((x > -0.75).sum(1) >= weights.shape[1] // 2)
    x = x[chosen] - x[chosen].mean(axis=1, keepdims=True)
    adjusted = x.copy()
    for batch in set(batches):
        member = np.array(batches) == batch
        adjusted[:, member] -= adjusted[:, member].mean(axis=1, keepdims=True)
    rows, n = [], weights.shape[1]
    enough = chosen.sum() >= 200
    plain, corrected = (np.corrcoef(y.T) if enough else np.full((n, n), np.nan) for y in (x, adjusted))
    for i in range(n):
        mate = i ^ 1
        rest = np.array([j for j in range(n) if j not in (i, mate)])
        same = rest[[batches[j] == batches[mate] for j in rest]]       # the batch of these equals the mate's
        best = rest[np.argmax(plain[i, rest])]
        rows.append(dict(n_bins=int(chosen.sum()), mate_r=plain[i, mate], best_other=int(best), best_other_r=plain[i, best],
                         rank=int(1 + (plain[i, rest] > plain[i, mate]).sum()) if enough else -1,
                         rank_same_batch=int(1 + (corrected[i, same] > corrected[i, mate]).sum()) if enough else -1,
                         margin_same_batch=corrected[i, mate] - max(corrected[i, same], default=np.nan)))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- controls

def synthetic_matrix(path, carrier, slope, seed, scale=190.0, n_chrom=3, n=1500, haplotypes=20):
    """Raw-count mcool with three inversions per chromosome; carrier = known fraction of each of them"""
    import cooler
    rng = np.random.default_rng(seed)
    decay = scale * np.maximum(np.arange(n), 0.7) ** -slope * (2.0 if slope > 1 else 1.0)
    pixels, i, j = [], *np.triu_indices(n)
    loci = pd.DataFrame([dict(chrom=f"chr{c + 1}", pos1=a * BIN, pos2=b * BIN, junctions="++/--")
                         for c in range(n_chrom) for a, b in ((150, 450), (600, 900), (1000, 1350))])
    for c in range(n_chrom):
        rate = np.zeros(len(i))
        for h in range(haplotypes):
            place = np.arange(n)
            for k in range(3):
                locus = loci.iloc[3 * c + k]
                a, b = locus.pos1 // BIN, locus.pos2 // BIN
                if h < round(carrier[3 * c + k] * haplotypes):
                    place[a:b] = place[a:b][::-1].copy()
            rate += decay[np.abs(place[i] - place[j])] / haplotypes
        bias = rng.lognormal(0, 0.2, n)
        count = rng.poisson(rate * bias[i] * bias[j])
        keep = count > 0
        pixels.append(pd.DataFrame({"bin1_id": i[keep] + c * n, "bin2_id": j[keep] + c * n, "count": count[keep]}))
    bins = pd.concat([pd.DataFrame({"chrom": f"chr{c + 1}", "start": np.arange(n) * BIN, "end": (np.arange(n) + 1) * BIN})
                      for c in range(n_chrom)], ignore_index=True)
    uri = f"{path}::/{GROUP}"
    cooler.create_cooler(uri, bins, pd.concat(pixels, ignore_index=True), dtypes={"count": np.int32}, ordered=True)
    cooler.balance_cooler(cooler.Cooler(uri), cis_only=True, store=True)
    return loci


def synthetic_control():
    """Known fractions, a pure decay difference, and a true genotype difference, through the real reader"""
    truth = np.array([0, 0.5, 1, 0.25, 0, 0.75, 1, 0.5, 0.1])
    other = truth.copy()
    other[[0, 3, 4, 7]] += 0.4
    # Twelve other accessions with the opposite genotype, each of them alike at one locus.
    others = np.repeat((truth < 0.5).astype(float)[:, None], 12, axis=1)
    others[np.arange(12) % 9, np.arange(12)] = truth.round()[np.arange(12) % 9]
    with tempfile.TemporaryDirectory() as folder:
        scored = {}
        for k, (name, carrier, slope) in enumerate((("a", truth, 1.0), ("decay", truth, 1.25), ("genotype", other, 1.0))):
            path = Path(folder) / f"{name}.mcool"
            loci = synthetic_matrix(path, carrier, slope, SEED + k)
            matrix = Matrix(path)
            scored[name] = fractions(*matrix.score(loci))[:2]
            scored[name + "_curve"] = matrix.curves["chr1"][4]
    chrom = loci.chrom.to_numpy()
    error = max(np.abs(scored[k][0] - t).max() for k, t in (("a", truth), ("decay", truth), ("genotype", other)))
    verdicts = {}
    for name in ("decay", "genotype"):
        shift, var, p = difference(*scored["a"], *scored[name])
        verdicts[name] = judge(scored["a"][0], scored[name][0], var, p, chrom, others), np.abs(shift).max()
    ratio = scored["decay_curve"] / scored["a_curve"]
    return [control("synthetic_largest_error_of_known_fraction", error, "<= 0.12", error <= 0.12),
            control("synthetic_decay_ratio_at_40kb", ratio, "differs from 1 by >= 0.15", abs(ratio - 1) >= 0.15),
            control("synthetic_decay_only_verdict", verdicts["decay"][0]["verdict"], "consistent",
                    verdicts["decay"][0]["verdict"] == "consistent"),
            control("synthetic_decay_only_largest_shift", verdicts["decay"][1], "<= 0.10", verdicts["decay"][1] <= 0.10),
            control("synthetic_genotype_verdict", verdicts["genotype"][0]["verdict"], "discordant",
                    verdicts["genotype"][0]["verdict"] == "discordant")]


def control(name, value, criterion, passed, n=None):
    """`passed` is None for a value that is only reported; `n` is the number of groups behind a rate."""
    missing = not isinstance(value, str) and not np.isfinite(value)
    result = ("report" if passed is None else "NOT EVALUABLE" if missing or (n is not None and n < MIN_GROUPS)
              else "PASS" if passed else "FAILED")
    return dict(control=name, n="" if n is None else n, value=value if isinstance(value, str) else round(float(value), 4),
                criterion=criterion, result=result)


def exit_code(results):
    """0 if every hard gate passed. A gate that could not be evaluated blocks the verdicts like a failed one."""
    results = set(results)
    return CONTROL_FAILED if "FAILED" in results else CONTROL_NOT_EVALUABLE if "NOT EVALUABLE" in results else 0


def blend(pure, other, fraction, pure_total, other_total, rng):
    """Mix two libraries at a contact share of `fraction`: thin the counts, scale the expectations"""
    keep, add = 1 - fraction, fraction * pure_total / other_total
    scale = 1 / max(1, add)
    mixed = np.zeros_like(pure)
    for sums, q in ((pure, keep * scale), (other, add * scale)):
        part = sums * q
        for k in (OV, OR):
            part[..., k, :, :] = rng.binomial(sums[..., k, :, :].astype(np.int64), q)
        mixed += part
    return mixed


def plant(sums, share, chrom, rng, fraction=0.5):
    """Give every pseudo-locus the same known carrier fraction, from observed contacts.

    The near-diagonal contacts of the next pseudo-locus on the chromosome serve as those of the variant junction, so
    its local structure enters v exactly as the structure around a real junction would."""
    donor = np.arange(len(chrom))
    for name in set(chrom):
        at = np.flatnonzero(chrom == name)
        donor[at] = np.roll(at, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        q = np.nan_to_num(fraction * sums[:, BV].sum((-1, -2)) / sums[donor, AR].sum((-1, -2)), posinf=2)
    counts = sums.astype(np.int64)
    planted, share = sums.copy(), np.c_[np.minimum(share[:, 0], share[donor, 1]), share[:, 1]]
    planted[:, OV] = (rng.binomial(counts[:, OV], 1 - fraction)
                      + rng.binomial(counts[donor, OR], np.minimum(q, 1)[:, None, None]))
    planted[:, OR] = rng.binomial(counts[:, OR], 1 - fraction) + rng.poisson(fraction * sums[:, CR])
    share[(donor == np.arange(len(chrom))) | (q > 1)] = 0       # no donor, or a donor with too few contacts
    return planted, share


def null_gate(name, group):
    """At most 1 accession discordant, and at least 30 evaluable. `group` has one row per accession."""
    wrong = group.accession[group.evaluable & (group.verdict == "discordant")].tolist()
    missing, n = group.accession[~group.evaluable].tolist(), int(group.evaluable.sum())
    value = f"{len(wrong)} discordant ({', '.join(wrong) or 'none'}); not evaluable: {', '.join(missing) or 'none'}"
    criterion = f"<= {MAX_NULL_DISCORDANT} discordant and >= {MIN_NULL_EVALUABLE} evaluable"
    result = ("FAILED" if len(wrong) > MAX_NULL_DISCORDANT else "NOT EVALUABLE" if n < MIN_NULL_EVALUABLE else "PASS")
    return dict(control=name, n=n, value=value, criterion=criterion, result=result)


def null_guard(table, null_rows):
    """No verdict for an accession that is discordant or not evaluable on its own pseudo-loci in either state"""
    table["verdict_before_null_guard"], table["reason_before_null_guard"] = table.verdict, table.reason
    shifted = null_rows.accession[null_rows.evaluable & (null_rows.verdict == "discordant")]
    for accessions, reason in ((null_rows.accession[~null_rows.evaluable], "null_control_not_evaluable"),
                               (shifted, "null_control_shift")):       # a shift is the stronger reason
        table.loc[table.accession.isin(accessions), ["verdict", "reason"]] = ["not_testable", reason]


def null_control(sums, share, loci, accessions, inflation):
    """Pseudo-loci in the real pairs. Neither a mixture nor a swap can shift them, so all accessions are valid nulls.

    State 0.0 is the pseudo-locus as it is. There v is near 0 and f hides changes of s, so state 0.5 repeats the test
    with a planted fraction of one half in both replicates, where f responds most to local structure. The gate is the
    decision rule itself: `judge`, with the variance and inflation of the verdicts; see null_gate and null_guard."""
    rng, chrom, rows, parts, checks = np.random.default_rng(SEED), loci.chrom.to_numpy(), [], [], []
    nobody = np.zeros((len(loci), 0))
    for state in (0.0, 0.5):
        for x, accession in enumerate(accessions):
            pair = [(sums[k], share[k]) if state == 0 else plant(sums[k], share[k], chrom, rng, state)
                    for k in (2 * x, 2 * x + 1)]
            (f1, j1, *_), (f2, j2, *_) = (fractions(*one) for one in pair)
            shift, var, p = difference(f1, j1, f2, j2, inflation[x, x])
            result = judge(f1, f2, var, p, chrom, nobody)
            (v1, s1), (v2, s2) = (signals(one[0].sum((-1, -2)), -np.inf) for one in pair)
            ok = np.isfinite(shift)
            parts.append(pd.DataFrame(dict(accession=accession, state=state, locus=loci.locus, f_rep1=f1, f_rep2=f2, shift=shift,
                                           p_uncorrected=p, raw_v_rep1=v1, raw_v_rep2=v2, raw_v_shift=v2 - v1,
                                           raw_s_rep1=s1, raw_s_rep2=s2, raw_s_shift=s2 - s1))[ok])
            row = dict(accession=accession, state=state, n_events=result["n_events"], n_chromosomes=result["n_chromosomes"],
                       evaluable=result["reason"] != "too_few_informative_events", verdict=result["verdict"],
                       n_shifted_events=result["n_shifted_events"], p_two_chromosomes=result["p_two_chromosomes"],
                       max_abs_shift=result["max_abs_shift"])
            for name, d in (("v", (v2 - v1)[ok]), ("s", (s2 - s1)[ok])):
                row[f"raw_{name}_median_shift"] = np.median(d) if len(d) else np.nan
                row[f"raw_{name}_abs_shift_95"] = np.quantile(np.abs(d), 0.95) if len(d) else np.nan
            rows.append(row)
    rows, parts = pd.DataFrame(rows), pd.concat(parts, ignore_index=True)
    for state in (0.0, 0.5):
        group, tests = rows[(rows.state == state) & rows.evaluable], parts[parts.state == state]
        name = f"null_loci_state_{state:.1f}"
        checks += [null_gate(f"{name}_discordant_accessions", rows[rows.state == state]),
                   control(f"{name}_accessions_with_a_shifted_event", (group.n_shifted_events > 0).mean(), "reported", None,
                           len(group)),
                   control(f"{name}_events_shifted_by_{MIN_SHIFT}", (tests["shift"].abs() >= MIN_SHIFT).mean(), "reported",
                           None, len(tests))]
        checks += [control(f"{name}_raw_{k}_abs_shift_95_percentile", tests[f"raw_{k}_shift"].abs().quantile(.95), "reported",
                           None, len(tests)) for k in "vs"]
    return checks, rows, parts


def real_controls(data, events, inflation):
    """Mixtures of real counts, pairs of different accessions, and the reference accession against itself"""
    sums, share, total, accessions = data["sums"], data["share"], data["total"], data["accessions"]
    f, left = data["f"], data["left"]
    chrom = data["loci"].chrom.to_numpy()[events]
    mean = np.nanmean(np.stack([f[0::2], f[1::2]]), axis=0)[:, events].T        # [event, accession]
    rng = np.random.default_rng(SEED)
    n, rows = len(accessions), []

    for x in range(n):
        panel = [k for k in range(n) if k != x]
        half = sums[2 * x][events].copy()
        for k in (OV, OR):
            half[:, k] = rng.binomial(half[:, k].astype(np.int64), 0.5)
        rest = sums[2 * x][events] - half
        for k in (AV, BV, AR, CR):
            half[:, k] = rest[:, k] = sums[2 * x][events][:, k] / 2
        fh, jh, *_ = fractions(half, share[2 * x][events])
        for y in rng.choice(panel, 3, replace=False):
            both = np.minimum(share[2 * x], share[2 * y])[events]
            for m in (0.0, 0.10, 0.25, 0.50):
                mixed = blend(rest, sums[2 * y][events], m, total[2 * x] / 2, total[2 * y], rng)
                fm, jm, *_ = fractions(mixed, both)
                shift, var, p = difference(fh, jh, fm, jm, inflation[x, y])
                ok = np.isfinite(shift) & np.isfinite(f[2 * y][events])
                gap = (f[2 * y][events] - fh)[:, None]
                estimate = mixture_fit(shift[ok], var[ok], fh[ok], f[2 * y][events][ok][:, None])[0][0]
                verdict = judge(fh, fm, var, p, chrom, mean[:, panel])
                rows.append(dict(kind="mixture", accession=accessions[x], other=accessions[y], fraction=m,
                                 resolvable=bool(resolvable(gap, chrom)[0]), estimate=estimate,
                                 verdict=verdict["verdict"], reason=verdict["reason"]))
    for x in range(n):
        for y in range(x + 1, n):
            shift, var, p = difference(f[2 * x][events], left[2 * x][events], f[2 * y][events], left[2 * y][events],
                                       inflation[x, y])
            verdict = judge(f[2 * x][events], f[2 * y][events], var, p, chrom,
                            mean[:, [k for k in range(n) if k not in (x, y)]])
            kind = "H-L" if accessions[x][0] != accessions[y][0] else accessions[x][0] + "-" + accessions[y][0]
            rows.append(dict(kind="different_" + kind, accession=accessions[x], other=accessions[y], fraction=1.0,
                             resolvable=bool(resolvable((f[2 * y] - f[2 * x])[events][:, None], chrom)[0]),
                             estimate=np.nan, verdict=verdict["verdict"], reason=verdict["reason"]))
    rows = pd.DataFrame(rows)

    checks = []
    r = accessions.index(REFERENCE)
    # The reference accession has calls of its own: assembly errors or true differences. Their events cannot test it.
    loci = data["loci"]
    called = loci.event.isin(loci.event[[REFERENCE in c.split(",") for c in loci.callers]]).to_numpy()
    for replicate in (0, 1):
        values = f[2 * r + replicate][~called]
        values = values[np.isfinite(values)]
        middle, high = (np.median(values), np.mean(values >= 0.5)) if len(values) else (np.nan, np.nan)
        name = f"{REFERENCE}_rep{replicate + 1}"
        checks += [control(f"{name}_median_fraction", middle, "<= 0.10", middle <= 0.10, len(values)),
                   control(f"{name}_share_of_loci_above_0.5", high, "<= 0.20", high <= 0.20, len(values))]
    mixtures = rows[rows.kind == "mixture"]
    for m, group in mixtures.groupby("fraction"):
        usable = group if m == 0 else group[group.resolvable]
        k = len(usable)
        rate, alarm = (usable.verdict == "discordant").mean(), (usable.verdict != "consistent").mean()
        bias = usable.estimate.median() - m
        checks += [control(f"mixture_{m:.2f}_discordant_rate", rate, {0: f"<= {MAX_FALSE}", 0.5: ">= 0.90"}.get(m, "reported"),
                           {0: rate <= MAX_FALSE, 0.5: rate >= 0.90}.get(m), k),
                   control(f"mixture_{m:.2f}_not_passed_as_consistent", alarm, "reported", None, k),
                   control(f"mixture_{m:.2f}_median_bias_of_estimate", bias, "within 0.10" if m >= .25 else "reported",
                           abs(bias) <= 0.10 if m >= .25 else None, k)]
    detected = [m for m in (0.10, 0.25, 0.50) if (lambda g: len(g) >= MIN_GROUPS and (g.verdict != "consistent").mean() >= .9)(
        mixtures[(mixtures.fraction == m) & mixtures.resolvable])]
    checks.append(control("smallest_mixture_not_passed_in_90_percent", min(detected, default=np.nan), "reported", None))
    for kind, group in rows[rows.kind.str.startswith("different")].groupby("kind"):
        rate = (group.verdict == "discordant").mean()
        strict = kind == "different_H-L"
        checks.append(control(f"{kind}_discordant_rate", rate, ">= 0.80" if strict else "reported",
                              rate >= 0.80 if strict else None, len(group)))
    return checks, rows


# ---------------------------------------------------------------- run

def score_sample(task):
    """One replicate; the result is saved at once so that a timeout loses only unfinished replicates."""
    sample, path, loci, target, resume, key = task
    began, temporary = time.time(), Path(target).with_suffix(".tmp.npz")
    for old in filter(None, (target, resume and Path(resume) / Path(target).name)):
        if Path(old).exists():
            with np.load(old) as saved:
                if str(saved["key"]) != key:
                    continue
                result = {k: saved[k] for k in ("sums", "share", "weight", "total")}
            if Path(old) != Path(target):           # so that this run can be resumed in turn
                shutil.copyfile(old, temporary)
                os.replace(temporary, target)
            return sample, result, 0.0
    matrix = Matrix(path)
    sizes = read_fai()
    if any(sizes.get(c) != length for c, length in matrix.lengths.items()):
        raise ValueError(f"{path}: chromosome lengths differ from {FAI}")
    sums, share = matrix.score(loci)
    result = dict(sums=sums, share=share, weight=matrix.weight, total=matrix.total)
    np.savez_compressed(temporary, key=key, **result)
    os.replace(temporary, target)
    return sample, result, time.time() - began


def pick_events(loci, usable, f, sums):
    """One locus per event: the most often measured, then the best covered. Never looks at replicate shifts."""
    table = loci[["event"]].assign(measured=np.isfinite(f).sum(0), depth=np.median(sums[:, :, BV].sum((-1, -2)), axis=0))
    table = table[usable].sort_values(["measured", "depth"], ascending=False)
    return np.sort(table.drop_duplicates("event").index.to_numpy())


def classify_loci(loci, f, v, accessions):
    """Why each locus is used or not. L128 counts as a carrier only if both of its replicates do, and as unmeasured
    unless both are measured. Non-carriers are counted as accessions, with f <= 0.2 in both replicates."""
    r = 2 * accessions.index(REFERENCE)
    reference = np.minimum(f[r], f[r + 1])          # NaN if either replicate is NaN
    noncarriers = (np.maximum(f[0::2], f[1::2]) <= NONCARRIER).sum(0)
    polymorphic = ((f >= CARRIER) & (v >= MIN_SIGNAL)).any(0) & (noncarriers >= MIN_NONCARRIERS)
    return np.select([loci.near_gap.to_numpy(), ~np.isfinite(reference), ~polymorphic, reference >= NONCARRIER],
                     ["reference_gap", "unmeasured_in_L128", "not_polymorphic", "L128_carrier"], "used")


def judge_accessions(data, events, inflation):
    f, left, accessions = data["f"], data["left"], data["accessions"]
    chrom = data["loci"].chrom.to_numpy()[events]
    mean = np.nanmean(np.stack([f[0::2], f[1::2]]), axis=0)[:, events].T
    results = []
    for x, accession in enumerate(accessions):
        a, b = 2 * x, 2 * x + 1
        shift, var, p = difference(f[a][events], left[a][events], f[b][events], left[b][events], inflation[x, x])
        panel = [k for k in range(len(accessions)) if k != x]
        result = judge(f[a][events], f[b][events], var, p, chrom, mean[:, panel])
        result["patterns"] = (";".join(patterns(result, f[a][events], f[b][events], var, p))
                              if result["verdict"] == "discordant" else "")
        result["best_source"] = accessions[panel[result["best_source"]]] if result["best_source"] >= 0 else ""
        results.append({"accession": accession, **result})
    return pd.DataFrame(results)


def flagged_table(verdicts, sensitivity, per_locus):
    """The accessions flagged earlier: is the shift seen again at the known loci, and what do both verdicts say?"""
    def say(row):
        return "NOT TESTABLE, not a pass" if row.verdict == "not_testable" else row.verdict
    rows = []
    for accession, earlier in EARLIER.items():
        first, wide = (table[table.accession == accession].iloc[0] for table in (verdicts, sensitivity))
        for chrom, (rep1, rep2) in earlier.items():
            here = per_locus[per_locus.known & (per_locus.accession == accession) & (per_locus.chrom == chrom)]
            seen = here[here["shift"].notna()]
            again = seen["shift"] * np.sign(rep1 - rep2) >= MIN_SHIFT       # f is about 1 - the earlier share
            rows.append(dict(
                accession=accession, chrom=chrom, earlier_shift_of_f=round(rep1 - rep2, 3),
                shift_now="; ".join(f"{x.locus} {x.f_rep1:.2f} to {x.f_rep2:.2f} ({x.why})"
                                    for x in seen.itertuples()) or "none measured",
                reproduced="not measured" if seen.empty else f"{'yes' if again.any() else 'no'}, {again.sum()} of {len(seen)} loci",
                primary=say(first), primary_reason=first.reason, primary_events=first.n_events,
                primary_chromosomes=first.n_chromosomes, sensitivity=say(wide), sensitivity_reason=wide.reason,
                sensitivity_events=wide.n_events, sensitivity_chromosomes=wide.n_chromosomes))
    return pd.DataFrame(rows)


def write(table, path):
    temporary = Path(f"{path}.tmp")
    table.to_csv(temporary, sep="\t", index=False, float_format="%.5g", na_rep="NA")
    os.replace(temporary, path)


def overview(path, data, events, verdicts, prints, control_rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if FIGURE_SKILL.is_dir():
        sys.path.insert(0, str(FIGURE_SKILL))
        from setup_style import setup_style
        setup_style(journal="nature", lang="en")
    colors = {"consistent": "#009E73", "discordant": "#D55E00", "not_testable": "#999999"}
    figure, axes = plt.subplots(2, 2, figsize=(7.2, 7.0), layout="constrained")
    (one, two), (three, four) = axes
    order = verdicts.sort_values(["verdict", "max_abs_shift"]).index
    for place, x in enumerate(order):
        color = colors[verdicts.verdict[x]]
        f1, f2 = data["f"][2 * x][events], data["f"][2 * x + 1][events]
        one.plot(f1, f2, ".", ms=3, color=color, alpha=0.6)
        two.plot(f2 - f1, np.full(len(events), place), ".", ms=3, color=color, alpha=0.6)
        three.plot(prints.best_other_r[2 * x:2 * x + 2], prints.mate_r[2 * x:2 * x + 2], ".", ms=5, color=color)
    one.plot([0, 1], [0, 1], "k-", lw=0.5)
    one.set(xlabel="Carrier fraction, rep1", ylabel="Carrier fraction, rep2")
    two.set(xlabel="Shift, rep2 - rep1", yticks=range(len(order)), ylim=(-1, len(order)))
    two.set_yticklabels(verdicts.accession[order], fontsize=5)
    for edge in (-MIN_SHIFT, MIN_SHIFT):
        two.axvline(edge, color="k", lw=0.5, ls=":")
    three.axline((0.5, 0.5), slope=1, color="k", lw=0.5)
    three.set(xlabel="Best other replicate (coverage r)", ylabel="Mate (coverage r)")
    mixtures = control_rows[(control_rows.kind == "mixture") & control_rows.resolvable]
    levels = sorted(mixtures.fraction.unique())
    four.boxplot([mixtures.estimate[mixtures.fraction == m].dropna() for m in levels], positions=[100 * m for m in levels],
                 widths=5, manage_ticks=False, showfliers=False)
    four.plot([0, 50], [0, 0.5], "k:", lw=0.7)
    four.set(xlabel="Mixture made in silico (%)", ylabel="Estimated fraction", xticks=[100 * m for m in levels])
    one.legend(handles=[plt.Line2D([], [], marker="o", ls="", ms=4, color=c, label=k.replace("_", " "))
                        for k, c in colors.items()], loc="upper left", fontsize=6)
    for letter, axis in zip("abcd", axes.flat):
        axis.set_title(letter, loc="left", fontweight="bold")
    if FIGURE_SKILL.is_dir():
        from visual_qa import audit_layout
        print("[INFO] figure audit:", audit_layout(figure) or "clean", flush=True)
        from export_figure import export_figure
        export_figure(figure, str(path), formats=["pdf", "png"], grayscale_preview=False, tight=False)
    else:
        for kind in ("pdf", "png"):
            figure.savefig(f"{path}.{kind}", dpi=300)
    plt.close(figure)


def markdown(table):
    lines = ["| " + " | ".join(table.columns) + " |", "|" + "---|" * len(table.columns)]
    return "\n".join(lines + ["| " + " | ".join(f"{x:.3g}" if isinstance(x, float) else str(x) for x in row) + " |"
                              for row in table.itertuples(index=False)])


def report(path, verdicts, status, checks, details, known_table, batch_lines, flagged):
    counts = verdicts.verdict.value_counts()
    short = verdicts[["accession", "verdict", "reason", "verdict_before_null_guard", "n_events", "n_chromosomes", "max_abs_shift", "n_intermediate_in_both", "detection_limit",
                      "patterns", "best_source", "mixture_fraction", "verdict_without_known_loci", "verdict_with_L128_carrier_loci"]]
    text = f"""# Replicate identity QC

{', '.join(f'{counts.get(k, 0)} {k}' for k in ('consistent', 'discordant', 'not_testable'))}, of {len(verdicts)} accessions.
`not_testable` is not a pass; `reason` says what is missing or suspicious.

{markdown(short)}

`verdict_with_L128_carrier_loci` is a sensitivity analysis: it adds the loci where {REFERENCE} itself carries the variant.
A pattern is listed if the data do not exclude it. Several patterns mean that they cannot be separated.
An accession that is discordant or not evaluable on its own null loci is `not_testable` in all three verdicts.
`verdict_before_null_guard` shows what the loci alone said; for such an accession the patterns belong to that column.

## The six accessions flagged earlier
{markdown(flagged)}

- **Not testable is not a pass.** It leaves the earlier flag of that accession standing.
- "Reproduced" means a shift of at least {MIN_SHIFT} in the earlier direction at a known locus on that chromosome. It is
  descriptive: these loci raised the flag, so they are no independent confirmation.
  `verdict_without_known_loci` in `accession_verdicts.tsv` is the independent one.
- L211 has no SV call file. It is tested only at loci called in other accessions, so its private variants are missing.
- L201 was flagged on HC04_A01 only. {REFERENCE} has calls of its own there, so these loci are expected to leave the primary
  verdict as `L128_carrier` and to count only in the sensitivity verdict (the status is given after each shift above).

## Loci
{markdown(pd.Series(status).value_counts().rename_axis("status").reset_index(name="loci"))}

SV coordinate check: `{json.dumps(details["coordinates"])}`
A locus is polymorphic if a replicate has f >= {CARRIER} and at least {MIN_NONCARRIERS} accessions have f <= {NONCARRIER} in both replicates.
Variance inflation (events near 0, other events), estimated without the six flagged accessions and the tested one:
{details["inflation"]}. From all 36 pairs, for comparison only: {details["inflation_all"]}.

## Loci at the 7 breakpoints that were known before
{markdown(known_table)}

## Batch
{batch_lines}

## Controls
{markdown(checks)}

## Limits
- Consistent means that no mixture of {MAX_LIMIT:.0%} or more with {MIN_RESOLVED:.0%} of the other accessions fits. Contamination by a
  close relative, by an unsampled accession, or equal contamination of both replicates can be missed.
- The mixture control splits one library, so it lacks the noise between two libraries and its detection rate is optimistic.
- The two-way jackknife adds the row and column variances and ignores the covariance between row and column deletions.
  The empirical controls (null loci, 0 % mixtures) are what calibrate it.
- The representative locus of an event is chosen from all samples, including the tested one, but never from the shift.
- The null loci avoid every SV call, but 14 accessions have no call file; an uncalled variant at a null locus would count
  against the method, not for it. They test local structure at random positions, not at the real breakpoints themselves.
- The null loci avoid the ends of SV calls but not the inside of the called intervals. A deletion or copy-number difference
  that spans a null locus could still disturb it.
- The fingerprint is relative evidence. It can withhold a pass and never gives one.
"""
    Path(path).write_text(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--resume", type=Path, help="folder `partial` of an earlier run that timed out")
    parser.add_argument("--processes", type=int, default=6)
    args = parser.parse_args()
    out = args.outdir
    if out.exists() and any(out.iterdir()):
        sys.exit(f"[ERROR] {out} exists and is not empty")
    code = _from_file(os.environ.get(VARIABLE, "")) or {"commit": None, "uncommitted_changes": None}
    if code["commit"] is None or code["uncommitted_changes"]:
        sys.exit(f"[ERROR] {VARIABLE} must name the provenance file of a clean commit")
    (out / "partial").mkdir(parents=True)

    def finish_controls(checks):
        table = pd.DataFrame(checks)
        write(table, out / "control_results.tsv")
        print(table.to_string(index=False), flush=True)
        status = exit_code(table.result)
        if status:
            for kind in ("FAILED", "NOT EVALUABLE"):
                print(f"[ERROR] {kind}: {', '.join(table.control[table.result == kind]) or 'none'}", flush=True)
            print(f"[ERROR] no verdict was made. Finished replicates stay in {out / 'partial'}; pass that folder as RESUME "
                  "with a new OUTDIR to skip reading the matrices", flush=True)
            sys.exit(status)
        return table

    checks = synthetic_control()
    finish_controls(checks)

    sizes = read_fai()
    calls, coordinates, ends = read_calls(SV_DIR, sizes)
    gaps = [(f[0], (int(f[1]) + int(f[2])) / 2) for f in (line.split() for line in open(GAPS)) if f]
    loci = merge_calls(calls, gaps)
    write(loci, out / "loci.tsv")
    pseudo = null_loci(loci, ends, gaps, sizes)
    write(pseudo, out / "null_loci.tsv")
    targets = pd.concat([loci, pseudo], ignore_index=True)[["locus", "chrom", "pos1", "pos2", "junctions"]]
    with open(MANIFEST) as handle:
        paths = {r["sample"]: r["mcool_path"] for r in csv.DictReader(handle, delimiter="\t")}
    accessions = sorted({s.split("_")[0] for s in paths})
    samples = [f"{a}_rep{k}" for a in accessions for k in (1, 2)]
    if sorted(paths) != sorted(samples) or len(accessions) != N_ACCESSIONS:
        sys.exit("[ERROR] the manifest does not hold 36 accessions x 2 replicates")
    print(f"[INFO] {len(calls)} calls, {len(loci)} loci, {loci.event.nunique()} events, {len(pseudo)} null loci", flush=True)

    parameters = {k: v for k, v in globals().items() if k.isupper() and isinstance(v, (int, float))}
    tasks = []
    for sample in samples:
        stat = os.stat(paths[sample])
        key = hashlib.sha256(json.dumps([targets.to_csv(), paths[sample], stat.st_size, stat.st_mtime_ns,
                                         BIN, WIDTH, GAP, BLOCK]).encode()).hexdigest()
        tasks.append((sample, paths[sample], targets, str(out / "partial" / f"{sample}.npz"), args.resume, key))
    provenance = dict(code=code, parameters=parameters, coordinates=coordinates,
                      script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), python=sys.version,
                      packages={p: version(p) for p in ("numpy", "scipy", "pandas", "h5py", "cooler", "matplotlib")},
                      inputs={str(p): os.stat(p).st_size for p in [MANIFEST, GAPS, FAI, *QUALITY.values(),
                              *sorted(SV_DIR.glob("*.SV_calls.txt")), *paths.values()]})
    (out / "provenance.json").write_text(json.dumps(provenance, indent=1))

    scored = {}
    with Pool(args.processes) as pool:
        for sample, result, seconds in pool.imap_unordered(score_sample, tasks):
            scored[sample] = result
            print(f"[INFO] {len(scored)}/{len(tasks)} {sample} {seconds:.0f} s", flush=True)
    data = dict(loci=loci, accessions=accessions, **{k: np.stack([scored[s][k] for s in samples])
                                                    for k in ("sums", "share", "total")})
    null_data = [data[k][:, len(loci):] for k in ("sums", "share")]
    data.update({k: data[k][:, :len(loci)] for k in ("sums", "share")})
    data["f"], data["left"], v, s = fractions(data["sums"], data["share"])
    f, left = data["f"], data["left"]

    status = classify_loci(loci, f, v, accessions)
    events = pick_events(loci, status == "used", f, data["sums"])
    wider = pick_events(loci, np.isin(status, ["used", "L128_carrier"]), f, data["sums"])
    novel = events[~loci.known_event.to_numpy()[events]]
    print(f"[INFO] {len(events)} informative events, {len(novel)} without the known loci", flush=True)
    shift, var, _ = difference(f[0::2, events], left[0::2, events], f[1::2, events], left[1::2, events])
    mean = (f[0::2, events] + f[1::2, events]) / 2
    inflation = inflation_table(shift, var, mean, accessions)
    every = np.round(inflation_factors(shift, var, mean), 2).tolist()
    applied = np.array([inflation[x, x] for x in range(len(accessions))])
    ranges = " and ".join(f"{a:.2f} to {b:.2f}" for a, b in zip(applied.min(0), applied.max(0)))
    print(f"[INFO] inflation without the flagged and the tested accession: {ranges}; from all pairs: {every}", flush=True)

    null_checks, null_rows, null_parts = null_control(*null_data, pseudo, accessions, inflation)
    write(null_rows, out / "null_accessions.tsv")
    write(null_parts, out / "null_locus_differences.tsv")
    more, control_rows = real_controls(data, events, inflation)
    write(control_rows, out / "control_pairs.tsv")
    checks = finish_controls(checks + null_checks + more)

    # Real comparisons start here.
    batches = library_batches(samples, dict(zip(samples, data["total"].tolist())))
    prints = fingerprint(np.stack([scored[x]["weight"] for x in samples], axis=1), [batches[x][0] for x in samples])
    verdicts = judge_accessions(data, events, inflation)
    verdicts["verdict_from_loci"] = verdicts.verdict
    without, sensitivity = judge_accessions(data, novel, inflation), judge_accessions(data, wider, inflation)
    conflict = np.array([((prints.rank_same_batch[2 * x:2 * x + 2] > 1)
                          & (prints.margin_same_batch[2 * x:2 * x + 2] < -FINGERPRINT_MARGIN)).all()
                         for x in range(len(accessions))])
    for table in (verdicts, without, sensitivity):
        held = conflict & (table.verdict == "consistent").to_numpy()
        table.loc[held, ["verdict", "reason"]] = ["not_testable", "fingerprint_conflict"]
        null_guard(table, null_rows)
    verdicts["verdict_without_known_loci"], verdicts["reason_without_known_loci"] = without.verdict, without.reason
    verdicts["verdict_with_L128_carrier_loci"] = sensitivity.verdict
    verdicts["verdict_without_known_loci_before_null_guard"] = without.verdict_before_null_guard
    verdicts["verdict_with_L128_carrier_loci_before_null_guard"] = sensitivity.verdict_before_null_guard
    verdicts["n_events_with_L128_carrier_loci"] = sensitivity.n_events
    for k in (0, 1):
        rows, own = prints.iloc[k::2].reset_index(drop=True), samples[k::2]
        verdicts[f"rep{k + 1}_mate_rank"] = rows["rank"]
        verdicts[f"rep{k + 1}_mate_rank_same_batch"] = rows.rank_same_batch
        verdicts[f"rep{k + 1}_best_other"] = [samples[j] for j in rows.best_other]
        verdicts[f"rep{k + 1}_batch"] = [batches[x][0] for x in own]
        verdicts[f"rep{k + 1}_batch_note"] = [batches[x][1] for x in own]
    write(verdicts, out / "accession_verdicts.tsv")

    low, high = interval(f, left)
    chosen = np.isin(np.arange(len(loci)), events)
    parts = []
    for x, accession in enumerate(accessions):
        a, b = 2 * x, 2 * x + 1
        d, var, p = difference(f[a], left[a], f[b], left[b], inflation[x, x])
        measured = np.isfinite(d)
        why = np.where(status != "used", status, np.where(~measured, "unmeasured_in_a_replicate",
                       np.where(chosen, "informative", "same_event_as_another_locus")))
        parts.append(loci.drop(columns="callers").assign(
            accession=accession, f_rep1=f[a], f_rep1_low=low[a], f_rep1_high=high[a], f_rep2=f[b], f_rep2_low=low[b],
            f_rep2_high=high[b], shift=d, shift_se=np.sqrt(var), p_uncorrected=p, gained_rep1=v[a], gained_rep2=v[b],
            kept_rep1=s[a], kept_rep2=s[b], informative=why == "informative", why=why))
    per_locus = pd.concat(parts, ignore_index=True)
    write(per_locus[["accession", *per_locus.columns.drop("accession")]], out / "locus_fractions.tsv")

    first, second = verdicts.rep1_batch, verdicts.rep2_batch
    crossed = first != second
    lines = []
    for name, group in (("both replicates in one batch", ~crossed), ("replicates in two batches", crossed)):
        ranks = np.r_[verdicts.rep1_mate_rank[group], verdicts.rep2_mate_rank[group]]
        fair = np.r_[verdicts.rep1_mate_rank_same_batch[group], verdicts.rep2_mate_rank_same_batch[group]]
        lines.append(f"- {name}: {group.sum()} accessions, {(verdicts.verdict[group] == 'discordant').sum()} discordant; "
                     f"nearest neighbour is the mate in {np.mean(ranks == 1):.0%} of replicates, "
                     f"{np.mean(fair == 1):.0%} when batch-adjusted and compared only with the mate's batch")
    label = np.array([batches[x][0] for x in samples])
    lines.append(f"- best other replicate is from the same batch in {np.mean(label == label[prints.best_other]):.0%} "
                 f"(expected without a batch effect: {np.mean([(label == b).sum() - 1 for b in label]) / (len(label) - 1):.0%})")
    lines += [f"- {x}: {batches[x][1]}" for x in samples if batches[x][1] != "count matches"]
    known_rows = per_locus[per_locus.known & (per_locus["shift"].abs() >= MIN_SHIFT)]
    flagged = flagged_table(verdicts, sensitivity, per_locus)
    write(flagged, out / "flagged_accessions.tsv")
    report(out / "REPORT.md", verdicts, status, checks, dict(coordinates=coordinates, inflation=ranges, inflation_all=every),
           known_rows[["accession", "locus", "chrom", "pos1", "pos2", "f_rep1", "f_rep2", "shift", "why"]], "\n".join(lines), flagged)
    provenance.update(inflation=dict(zip(accessions, applied.tolist())), inflation_all_pairs=every,
                      n_events=len(events), n_loci=len(loci))
    (out / "provenance.json").write_text(json.dumps(provenance, indent=1))
    try:
        overview(out / "overview", data, events, verdicts, prints, control_rows)
    except Exception as error:          # every table is already written
        print(f"[WARN] no overview figure: {error!r}", flush=True)
    print("[INFO] finished", flush=True)


if __name__ == "__main__":
    main()
