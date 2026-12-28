#!/usr/bin/env python3
"""Tool-agnostic enrichment of calls near assembly, mappability, coverage and balancing gaps.

Gap tiers come from sequence, public annotation or the raw matrices, never from a caller:
  G1_sequence     N runs of the FASTA; UCSC gap and centromere (cytoBand acen) intervals
  G2_mappability  ENCODE blacklist or a low-mappability BED
  G3_raw_zero     bins whose raw contacts sum to zero
  G4_ice_nan      bins whose standard ``cooler balance`` weight is NaN
G3 and G4 are also split into A_only, B_only and both.
"""
import argparse
import gzip
import json
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cooler
import numpy as np
import pandas as pd

from benchmark.contract import load_contract
from benchmark.resampling import block_labels, bootstrap_ratio
from benchmark.schema import TRACK_BP, read_bed, read_table, write_table

BASE_BP = TRACK_BP["native_4kb"]
MIN_GAP_FRACTION = 0.25
MIN_EXPECTED = 5
MATRIX_TIERS = ("G3_raw_zero", "G4_ice_nan")
SIDES = ("A_only", "B_only", "both")


# ── gap sources ──────────────────────────────────────────────────────────────

def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def fasta_n_runs(path, chroms=None):
    """Every run of N of at least 1 bp, as 0-based half-open intervals."""
    rows, chrom, offset, start = [], None, 0, None

    def close():
        if chrom is not None and start is not None:
            rows.append((chrom, start, offset))

    with _open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                close()
                chrom, offset, start = line[1:].split()[0], 0, None
                if chroms is not None and chrom not in chroms:
                    chrom = None
                continue
            if chrom is None:
                continue
            for run in re.finditer(r"[Nn]+|[^Nn]+", line):
                is_gap = run.group()[0] in "Nn"
                if is_gap and start is None:
                    start = offset + run.start()
                elif not is_gap and start is not None:
                    rows.append((chrom, start, offset + run.start()))
                    start = None
            offset += len(line)
    close()
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def ucsc_gap(path):
    """UCSC gap.txt(.gz): bin, chrom, chromStart, chromEnd, ..."""
    return pd.read_csv(path, sep="\t", header=None, usecols=[1, 2, 3], comment="#").set_axis(
        ["chrom", "start", "end"], axis=1)


def ucsc_centromeres(path):
    """Centromere bands (gieStain acen) of cytoBand.txt(.gz)."""
    bands = pd.read_csv(path, sep="\t", header=None, names=["chrom", "start", "end", "name", "stain"], comment="#")
    return bands.loc[bands["stain"].eq("acen"), ["chrom", "start", "end"]]


# ── gap bins ─────────────────────────────────────────────────────────────────

def _n_bins(length, size):
    return -(-length // size)


def covered_fraction(intervals, chrom_sizes, size):
    """Fraction of the bases of each bin covered by the merged intervals."""
    result = {}
    for chrom, length in chrom_sizes.items():
        rows = intervals[intervals["chrom"].eq(chrom)].sort_values("start")
        # Clipping each start to the last covered end keeps overlapping intervals from counting twice.
        covered = np.zeros(_n_bins(length, size))
        last = 0
        for start, end in rows[["start", "end"]].to_numpy():
            start, end = max(int(start), last), min(int(end), length)
            if end <= start:
                continue
            first, final = start // size, (end - 1) // size
            covered[first] += min(end, (first + 1) * size) - start
            if final > first:
                covered[first + 1:final] += size
                covered[final] += end - final * size
            last = end
        width = np.full(len(covered), size, dtype=float)
        width[-1] = length - (len(covered) - 1) * size
        result[chrom] = covered / width
    return result


def interval_gap_bins(intervals, chrom_sizes, size, any_overlap=False):
    fraction = covered_fraction(intervals, chrom_sizes, size)
    return {chrom: value > 0 if any_overlap else value >= MIN_GAP_FRACTION for chrom, value in fraction.items()}


def matrix_flags(uri, chroms):
    """4 kb rows that are raw-zero and rows whose balancing weight is NaN."""
    clr = cooler.Cooler(str(uri))
    if clr.binsize != BASE_BP:
        raise ValueError(f"gap tiers G3 and G4 are defined on {BASE_BP} bp matrices, found {clr.binsize}")
    total = np.zeros(clr.info["nbins"])
    pixels = clr.pixels()[["bin1_id", "bin2_id", "count"]]
    for start in range(0, clr.info["nnz"], 10_000_000):
        part = pixels[start:start + 10_000_000]
        for column in ("bin1_id", "bin2_id"):
            total += np.bincount(part[column], part["count"], len(total))
    weight = clr.bins()["weight"][:].to_numpy()
    zero, missing = {}, {}
    for chrom in chroms:
        first, last = clr.extent(chrom)
        zero[chrom], missing[chrom] = total[first:last] == 0, np.isnan(weight[first:last])
    return {"G3_raw_zero": zero, "G4_ice_nan": missing}


def coarsen_flags(flags, size, any_overlap=False):
    """A wide bin is a gap when at least 25% of its 4 kb bins are flagged."""
    step = size // BASE_BP
    if step == 1:
        return flags.copy()
    edges = np.arange(0, len(flags), step)
    share = np.add.reduceat(flags.astype(float), edges) / np.diff(np.append(edges, len(flags)))
    return share > 0 if any_overlap else share >= MIN_GAP_FRACTION


def gap_tiers(chrom_sizes, track, *, sequence=None, mappability=None, uri_a=None, uri_b=None, any_overlap=False):
    """Boolean gap bins per tier and chromosome. A tier without a source is absent, never empty."""
    size, tiers = TRACK_BP[track], {}
    for name, intervals in (("G1_sequence", sequence), ("G2_mappability", mappability)):
        if intervals is not None:
            tiers[name] = interval_gap_bins(intervals, chrom_sizes, size, any_overlap)
    if (uri_a is None) != (uri_b is None):
        raise ValueError("G3 and G4 need both matrices")
    if uri_a is not None:
        a, b = matrix_flags(uri_a, chrom_sizes), matrix_flags(uri_b, chrom_sizes)
        for name in MATRIX_TIERS:
            parts = {"": lambda x, y: x | y, "A_only": lambda x, y: x & ~y,
                     "B_only": lambda x, y: ~x & y, "both": lambda x, y: x & y}
            for side, combine in parts.items():
                tiers[f"{name}.{side}" if side else name] = {
                    chrom: coarsen_flags(combine(a[name][chrom], b[name][chrom]), size, any_overlap)
                    for chrom in chrom_sizes}
    main = [name for name in tiers if "." not in name]
    if main:
        tiers["G1_4_union"] = {chrom: np.logical_or.reduce([tiers[name][chrom] for name in main])
                               for chrom in chrom_sizes}
    return tiers


# ── queries ──────────────────────────────────────────────────────────────────

def near_gap(flags, points, size, flank):
    """Whether an equal-width query of one bin width, centred at each point, touches a gap bin."""
    points = np.asarray(points, dtype="int64")
    total = np.concatenate([[0], np.cumsum(flags)])
    first = np.clip((points - size // 2 - flank) // size, 0, len(flags))
    last = np.clip(-((-(points + size // 2 + flank)) // size), 0, len(flags))
    return total[last] > total[first]


def _unit_bins(units, chrom_sizes, size):
    """Evaluable bins per chromosome; ``None`` means the whole genome."""
    result = {}
    for chrom, length in chrom_sizes.items():
        mask = np.zeros(_n_bins(length, size), dtype=bool)
        if units is None:
            mask[:] = True
        else:
            mask[units.loc[units["chrom"].eq(chrom), "start"].to_numpy() // size] = True
        result[chrom] = mask
    return result


def _summary(observed, permuted, n_queries, iterations):
    mean = permuted.mean()
    low = (1 + (permuted <= observed).sum()) / (iterations + 1)
    high = (1 + (permuted >= observed).sum()) / (iterations + 1)
    result = {"n_queries": int(n_queries), "observed": int(observed), "expected": float(mean),
              "obs_exp": np.nan, "log2_obs_exp": np.nan, "null_low": np.nan, "null_high": np.nan, "pvalue": np.nan}
    if mean >= MIN_EXPECTED:
        ratio = observed / mean
        result.update(obs_exp=ratio, log2_obs_exp=np.log2(ratio) if ratio > 0 else -np.inf,
                      null_low=np.percentile(permuted, 2.5) / mean, null_high=np.percentile(permuted, 97.5) / mean,
                      pvalue=min(1.0, 2 * min(low, high)))
    return result


def boundary_enrichment(points, tiers, chrom_sizes, track, units=None, iterations=None, seed=None):
    """Observed over expected gap proximity of boundary points, per tier and flank.

    Calls are placed at random, without replacement, among the evaluable bins of their own
    chromosome with the number of calls kept. The number of hits of such a placement is
    hypergeometric, so the permutations are drawn from that distribution directly.
    """
    settings = load_contract()["gap_benchmark"]
    iterations = iterations or settings["permutation"]["iterations"]
    seed = settings["permutation"]["seed"] if seed is None else seed
    size, universe = TRACK_BP[track], _unit_bins(units, chrom_sizes, TRACK_BP[track])
    groups = {chrom: group["point_bp"].to_numpy() for chrom, group in points.groupby("chrom")}
    outside = sum(int((~universe[chrom][np.minimum(values, chrom_sizes[chrom] - 1) // size]).sum())
                  for chrom, values in groups.items())
    if outside:
        raise ValueError(f"{outside} calls lie outside the evaluable units of the tool")
    rows = []
    for tier, flags in tiers.items():
        for flank in settings["flanks_bp"]:
            rng = np.random.default_rng(seed)
            permuted, hits, expected, where, in_bins, all_bins = np.zeros(iterations), [], [], [], 0, 0
            for chrom, values in groups.items():
                bins = np.flatnonzero(universe[chrom])
                marked = near_gap(flags[chrom], bins * size + size // 2, size, flank)
                permuted += rng.hypergeometric(marked.sum(), (~marked).sum(), len(values), iterations)
                hits.append(near_gap(flags[chrom], values, size, flank))
                expected.append(np.full(len(values), marked.mean()))
                where += [(chrom, value) for value in values]
            for chrom, mask in universe.items():
                bins = np.flatnonzero(mask)
                in_bins += int(near_gap(flags[chrom], bins * size + size // 2, size, flank).sum())
                all_bins += len(bins)
            hit = np.concatenate(hits) if hits else np.zeros(0, bool)
            row = {"tier": tier, "flank_bp": flank, **_summary(hit.sum(), permuted, len(hit), iterations)}
            # Haldane-corrected odds of being near a gap: calls against evaluable bins that are not calls.
            a, b = hit.sum() + 0.5, (~hit).sum() + 0.5
            c, d = max(in_bins - hit.sum(), 0) + 0.5, max(all_bins - in_bins - (~hit).sum(), 0) + 0.5
            row["odds_ratio"] = (a / b) / (c / d)
            blocks = block_labels(*zip(*where), chrom_sizes, short_as_one=False) if where else np.array([])
            interval = bootstrap_ratio(hit, np.concatenate(expected) if expected else [], blocks)
            enough = np.isfinite(row["obs_exp"])
            row["obs_exp_ci_low"] = interval["ci_low"] if enough else np.nan
            row["obs_exp_ci_high"] = interval["ci_high"] if enough else np.nan
            row["n_blocks"] = interval["n_blocks"]
            rows.append(row)
    return pd.DataFrame(rows)


def domain_enrichment(domains, tiers, chrom_sizes, track, units=None, iterations=None, seed=None):
    """The same for intervals: random starts on the chromosome, exact length and count kept.

    Each endpoint is one query. A placement is allowed when both endpoint bins are evaluable.
    """
    settings = load_contract()["gap_benchmark"]
    iterations = iterations or settings["permutation"]["iterations"]
    seed = settings["permutation"]["seed"] if seed is None else seed
    size, universe = TRACK_BP[track], _unit_bins(units, chrom_sizes, TRACK_BP[track])
    rng = np.random.default_rng(seed)
    placed = []  # one shared set of placements, so tiers and flanks are compared on the same draws
    for (chrom, length), group in domains.assign(length=domains["end"] - domains["start"]).groupby(["chrom", "length"]):
        starts = np.arange(0, chrom_sizes[chrom] - length + 1, size)
        last = np.minimum(starts + length, chrom_sizes[chrom] - 1) // size
        starts = starts[universe[chrom][starts // size] & universe[chrom][last]]
        if not len(starts):
            raise ValueError(f"no evaluable placement for a {length} bp domain on {chrom}")
        placed.append((chrom, length, group["start"].to_numpy(), rng.choice(starts, (iterations, len(group)))))
    rows = []
    for tier, flags in tiers.items():
        for flank in settings["flanks_bp"]:
            observed, permuted = 0, np.zeros(iterations)
            for chrom, length, real, draws in placed:
                for shift in (0, length):
                    observed += near_gap(flags[chrom], real + shift, size, flank).sum()
                    permuted += near_gap(flags[chrom], (draws + shift).ravel(), size, flank).reshape(draws.shape).sum(1)
            rows.append({"tier": tier, "flank_bp": flank,
                         **_summary(observed, permuted, 2 * len(domains), iterations)})
    return pd.DataFrame(rows)


def null_attribution(pairs, chrom_sizes, track):
    """Where null calls fall, for (points, units, tiers) of each null pair, then median and range.

    ``share`` is the fraction of null calls near a gap; ``rate_ratio`` divides the call rate
    near gaps by the call rate elsewhere, so a large gap territory alone does not raise it.
    The tier G1_4_union gives the split "in tiers 1-4" against "outside".
    """
    size, rows = TRACK_BP[track], []
    for pair, (points, units, tiers) in pairs.items():
        universe = _unit_bins(units, chrom_sizes, size)
        for tier, flags in tiers.items():
            for flank in load_contract()["gap_benchmark"]["flanks_bp"]:
                calls_in = bins_in = bins_all = 0
                for chrom, mask in universe.items():
                    bins = np.flatnonzero(mask)
                    bins_in += int(near_gap(flags[chrom], bins * size + size // 2, size, flank).sum())
                    bins_all += len(bins)
                    values = points.loc[points["chrom"].eq(chrom), "point_bp"].to_numpy()
                    calls_in += int(near_gap(flags[chrom], values, size, flank).sum())
                calls_out, bins_out = len(points) - calls_in, bins_all - bins_in
                rate_in = calls_in / bins_in if bins_in else np.nan
                rate_out = calls_out / bins_out if bins_out else np.nan
                rows.append({"pair": pair, "tier": tier, "flank_bp": flank, "null_calls": len(points),
                             "in_tier": calls_in, "outside": calls_out,
                             "share": calls_in / len(points) if len(points) else np.nan,
                             "rate_ratio": rate_in / rate_out if rate_out else np.nan})
    table = pd.DataFrame(rows)
    summary = table.groupby(["tier", "flank_bp"], sort=False)[["share", "rate_ratio"]].agg(["median", "min", "max"])
    summary.columns = ["_".join(names) for names in summary.columns]
    return table, summary.reset_index()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--calls", required=True, help="boundary call table of the unified schema")
    parser.add_argument("--evaluable", required=True)
    parser.add_argument("--cool-a", required=True, help="balanced 4 kb cooler URI of A")
    parser.add_argument("--cool-b", required=True)
    parser.add_argument("--chrom", action="append")
    parser.add_argument("--fasta")
    parser.add_argument("--ucsc-gap")
    parser.add_argument("--cytoband")
    parser.add_argument("--blacklist", help="G2 BED: ENCODE blacklist v2 or mappability < 0.5")
    parser.add_argument("--all-calls", action="store_true", help="use every ranked call, not only default calls")
    parser.add_argument("--any-overlap", action="store_true", help="sensitivity rule for gap bins")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    sizes = {chrom: int(length) for chrom, length in cooler.Cooler(args.cool_a).chromsizes.items()
             if not args.chrom or chrom in args.chrom}
    calls = read_table(args.calls, "boundary")
    if not args.all_calls:
        calls = calls[calls["called_default"]]
    sequence = [fasta_n_runs(args.fasta, sizes)] if args.fasta else []
    sequence += [ucsc_gap(args.ucsc_gap)] if args.ucsc_gap else []
    sequence += [ucsc_centromeres(args.cytoband)] if args.cytoband else []
    track = Path(args.calls).name.split(".")[-3]
    units = read_bed(args.evaluable)
    tiers = gap_tiers(sizes, track, sequence=pd.concat(sequence) if sequence else None,
                      mappability=read_bed(args.blacklist) if args.blacklist else None,
                      uri_a=args.cool_a, uri_b=args.cool_b, any_overlap=args.any_overlap)
    tables = [boundary_enrichment(calls, tiers, sizes, track, universe).assign(universe=name)
              for name, universe in (("tool_evaluable", units), ("whole_genome", None))]
    write_table(pd.concat(tables, ignore_index=True), args.out)
    print(json.dumps({"calls": len(calls), "tiers": list(tiers)}))


if __name__ == "__main__":
    main()
