#!/usr/bin/env python3
"""Quality of replicate pairs, judged on the contact matrices alone and before any caller runs.

For replicate pairs of ONE condition only. Never use it on treatment against control: a degradation
changes P(s) for real, and the check would discard biology.

    decay_log2               max over 20 kb-2 Mb of |log2(P_A(s) / P_B(s)) - its median|, where P(s) sums the
                             ICE-balanced contacts weight_i * weight_j * count over the bins valid in both
    cis_fraction_difference  difference in cis / total
    one_sided_mask_fraction  bins that ICE rejected in one replicate only / bins valid in at least one

The exclusion list is the interface for the structure QC of the replicates, for example an inversion
that only one of them carries. Its evidence may be a matrix or metadata, never a score, a number of
peaks, a threshold or a leave-one-out result. This file therefore imports no caller.
"""
import argparse
import datetime
import json
from pathlib import Path

import numpy as np
import pandas as pd

SCHEMA = "snap_pair_qc_v1"
CONTACT_METRIC = "ice_balanced"        # contract v1.2.1; v1.2.0 summed raw counts
EVIDENCE = ("structure_qc", "contact_qc", "metadata")
EXCLUSION_COLUMNS = ["pair_id", "evidence", "reason", "source", "decided_on"]
LIMITS = {"decay_log2": "max_decay_log2", "cis_fraction_difference": "max_cis_fraction_difference",
          "one_sided_mask_fraction": "max_one_sided_mask_fraction"}
NEAR_BP, FAR_BP, N_DISTANCES = 20_000, 2_000_000, 12
CHUNK = 10_000_000


def read_exclusions(path):
    """{pair_id: row}; the list is refused as a whole when one entry has no admissible evidence."""
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if list(table.columns) != EXCLUSION_COLUMNS:
        raise ValueError(f"{path} needs the columns {', '.join(EXCLUSION_COLUMNS)}")
    if table["pair_id"].duplicated().any() or table.eq("").any(axis=None):
        raise ValueError(f"{path}: one complete row per pair is needed")
    wrong = sorted(set(table["evidence"]) - set(EVIDENCE))
    if wrong:
        raise ValueError(f"{path}: evidence must be one of {', '.join(EVIDENCE)}, not {', '.join(wrong)}; "
                         "a pair may not leave because of its scores")
    for day in table["decided_on"]:
        datetime.date.fromisoformat(day)
    return {row["pair_id"]: row for row in table.to_dict("records")}


# ── metrics ──────────────────────────────────────────────────────────────────

def distance_edges(resolution):
    """Inner edges in bins of 12 logarithmic distance classes from 20 kb to 2 Mb."""
    edges = np.unique(np.round(np.geomspace(NEAR_BP, FAR_BP, N_DISTANCES + 1) / resolution).astype(int))
    if len(edges) != N_DISTANCES + 1:
        raise ValueError(f"{resolution} bp bins are too coarse for the decay check")
    return edges


def decay_difference(counts_a, counts_b):
    """Largest deviation from the median log2 ratio; arrays are (regions, distance classes) of balanced contacts.

    Both arrays count the same bin pairs, so the number of possible pairs cancels. None without data.
    """
    a, b = np.asarray(counts_a, dtype=float), np.asarray(counts_b, dtype=float)
    known = (a > 0) & (b > 0)
    if not known.any(axis=0).all():
        return None
    ratio = np.log2(a, out=np.zeros_like(a), where=known) - np.log2(b, out=np.zeros_like(b), where=known)
    profile = np.nanmedian(np.where(known, ratio, np.nan), axis=0)
    return float(np.max(np.abs(profile - np.median(profile))))


def one_sided_mask(valid_a, valid_b):
    either = (valid_a | valid_b).sum()
    return float((valid_a ^ valid_b).sum() / either) if either else None


def judge(metrics, limits, exclusion=None):
    """(status, reasons). A metric that was not measured fails; an exclusion overrules everything."""
    if exclusion:
        return "excluded", [f"{exclusion['evidence']}: {exclusion['reason']} ({exclusion['source']}, {exclusion['decided_on']})"]
    reasons = []
    for name, limit in LIMITS.items():
        value = metrics.get(name)
        if value is None:
            reasons.append(f"{name} was not measured")
        elif not abs(value) <= limits[limit]:
            reasons.append(f"{name} = {value:.4g} exceeds {limits[limit]}")
    return ("fail" if reasons else "pass"), reasons


# ── matrices ─────────────────────────────────────────────────────────────────

def read_valid(paths):
    """{chrom: valid bins} of one replicate and the resolution; no contact is read."""
    import cooler
    valid, resolutions = {}, set()
    for path in paths:
        matrix = cooler.Cooler(str(path))
        resolutions.add(matrix.binsize)
        bins = matrix.bins()[["chrom", "weight"]][:]
        for chrom, own in bins.groupby("chrom", observed=True):
            if chrom in valid:
                raise ValueError(f"two coolers hold {chrom}")
            weight = own["weight"].to_numpy(dtype=float)
            valid[chrom] = np.isfinite(weight) & (weight > 0)
    if len(resolutions) != 1 or None in resolutions:
        raise ValueError("the matrices of a replicate need one fixed bin size")
    return valid, resolutions.pop()


def distance_counts(paths, regions, common, resolution):
    """ICE-balanced contacts per (region, distance class) between bins that are valid in both replicates.

    A raw count also carries the visibility of its two bins, so replicates with another bin bias would
    differ in raw P(s) without differing in decay. A product that is not finite is skipped.
    """
    import cooler
    edges = distance_edges(resolution)
    total = np.zeros((len(regions), len(edges) - 1))
    for path in paths:
        matrix = cooler.Cooler(str(path))
        weight = matrix.bins()["weight"][:].to_numpy(dtype=float)
        label = np.full(matrix.info["nbins"], -1)
        for number, region in enumerate(regions):
            if region["chrom"] not in matrix.chromnames:
                continue
            offset = matrix.offset(region["chrom"])
            valid = common[region["chrom"]]
            index = np.arange(region["start"] // resolution, min(-(-region["end"] // resolution), len(valid)))
            label[offset + index[valid[index]]] = number
        with matrix.open("r") as group:
            pixels = group["pixels"]
            for first in range(0, len(pixels["count"]), CHUNK):
                part = slice(first, first + CHUNK)
                one, two = pixels["bin1_id"][part], pixels["bin2_id"][part]
                own = (label[one] >= 0) & (label[one] == label[two]) & (two - one >= edges[0]) & (two - one < edges[-1])
                one, two = one[own], two[own]
                value = weight[one] * weight[two] * pixels["count"][part][own]
                known = np.isfinite(value)
                place = label[one] * total.shape[1] + np.searchsorted(edges, two - one, side="right") - 1
                total += np.bincount(place[known], weights=value[known], minlength=total.size).reshape(total.shape)
    return total


def cis_fraction(uri):
    """cis / total of a genome-wide matrix, None without contacts; its coarsest resolution is enough."""
    import cooler
    matrix = cooler.Cooler(str(uri))
    if len(matrix.chromnames) < 2:
        raise ValueError(f"{uri} holds one chromosome, so it has no trans contacts")
    chrom = np.repeat(np.arange(len(matrix.chromnames)), [np.diff(matrix.extent(name))[0] for name in matrix.chromnames])
    cis = every = 0
    with matrix.open("r") as group:
        pixels = group["pixels"]
        for first in range(0, len(pixels["count"]), CHUNK):
            part = slice(first, first + CHUNK)
            count = pixels["count"][part]
            cis += count[chrom[pixels["bin1_id"][part]] == chrom[pixels["bin2_id"][part]]].sum()
            every += count.sum()
    if every <= 0:
        return None
    return float(cis / every)


def read_regions(path):
    """BED with an optional fourth column that names a group, for example the A or D subgenome."""
    table = pd.read_csv(path, sep="\t", header=None, dtype={0: str})
    if table.shape[1] not in (3, 4):
        raise ValueError(f"{path} needs chrom, start, end and optionally a group")
    rows = [{"chrom": row[0], "start": int(row[1]), "end": int(row[2]), "group": str(row[3]) if len(row) > 3 else "all"}
            for row in table.itertuples(index=False, name=None)]
    for own in {row["chrom"] for row in rows}:
        parts = sorted((row["start"], row["end"]) for row in rows if row["chrom"] == own)
        if any(end <= start for start, end in parts) or any(a[1] > b[0] for a, b in zip(parts, parts[1:])):
            raise ValueError(f"{path}: regions of {own} are empty or overlap")
    return rows


def measure(cool_a, cool_b, regions=None, total_a=None, total_b=None):
    (valid_a, resolution), (valid_b, other) = read_valid(cool_a), read_valid(cool_b)
    if resolution != other or {c: len(v) for c, v in valid_a.items()} != {c: len(v) for c, v in valid_b.items()}:
        raise ValueError("the two replicates are not on the same bins")
    common = {chrom: valid_a[chrom] & valid_b[chrom] for chrom in valid_a}
    regions = regions or [{"chrom": chrom, "start": 0, "end": len(own) * resolution, "group": "all"}
                          for chrom, own in common.items()]
    unknown = sorted({region["chrom"] for region in regions} - set(common))
    if unknown:
        raise ValueError(f"no matrix holds the regions on {', '.join(unknown)}")
    a, b = (distance_counts(paths, regions, common, resolution) for paths in (cool_a, cool_b))
    group = np.array([region["group"] for region in regions])
    chroms = list(common)
    fractions = [cis_fraction(uri) if uri else None for uri in (total_a, total_b)]
    return {
        "decay_log2": decay_difference(a, b),
        "decay_log2_by_group": {name: decay_difference(a[group == name], b[group == name]) for name in sorted(set(group))},
        "cis_fraction": fractions,
        "cis_fraction_difference": None if None in fractions else fractions[0] - fractions[1],
        "one_sided_mask_fraction": one_sided_mask(*(np.concatenate([v[c] for c in chroms]) for v in (valid_a, valid_b)))}


def _table(path, columns):
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if not set(columns) <= set(table.columns) or table.empty or table["pair_id"].duplicated().any():
        raise ValueError(f"{path} needs unique pairs and the columns {', '.join(columns)}")
    return table


def main(argv=None):
    from benchmark.contract import load_contract
    from compute_knn_empirical_pvalue import atomic_json
    from knn_background import sha256
    from thin_cool import refuse_existing
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", required=True, help="TSV with pair_id, cool_a and cool_b (comma-separated balanced "
                        "coolers, relative to the file); a fit-null manifest works as it is")
    parser.add_argument("--totals", required=True, help="TSV with pair_id, total_a, total_b: genome-wide cooler URIs, or NA")
    parser.add_argument("--regions", help="BED of chromosome arms, optionally with a group; default: whole chromosomes")
    parser.add_argument("--exclusions", help=f"TSV with {', '.join(EXCLUSION_COLUMNS)}")
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    refuse_existing([args.out])
    limits = load_contract()["v3_1_validation"]["pair_qc"]["limits"]
    exclusions = read_exclusions(args.exclusions) if args.exclusions else {}
    manifest = _table(args.manifest, ["pair_id", "cool_a", "cool_b"])
    totals = _table(args.totals, ["pair_id", "total_a", "total_b"]).set_index("pair_id")
    regions = read_regions(args.regions) if args.regions else None
    folder, pairs = Path(args.manifest).resolve().parent, {}
    for row in manifest.to_dict("records"):
        name = row["pair_id"]
        cools = [[str(folder / part) for part in row[side].split(",") if part] for side in ("cool_a", "cool_b")]
        uris = [totals.loc[name, side] if name in totals.index and totals.loc[name, side] != "NA" else None
                for side in ("total_a", "total_b")]
        metrics = measure(*cools, regions, *uris)
        status, reasons = judge(metrics, limits, exclusions.get(name))
        pairs[name] = {"status": status, "reasons": reasons, "metrics": metrics, "totals": uris,
                       "matrices": {side: [sha256(path) for path in paths] for side, paths in zip("ab", cools)}}
        print(f"{name}\t{status}\t{'; '.join(reasons)}")
    atomic_json({"schema": SCHEMA, "contact_metric": CONTACT_METRIC, "limits": limits, "code_sha256": sha256(__file__),
                 "exclusions": sorted(exclusions.values(), key=lambda own: own["pair_id"]),
                 "exclusions_sha256": sha256(args.exclusions) if args.exclusions else None,
                 "regions_sha256": sha256(args.regions) if args.regions else None, "pairs": pairs}, args.out)


if __name__ == "__main__":
    main()
