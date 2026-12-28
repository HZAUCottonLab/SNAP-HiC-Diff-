#!/usr/bin/env python3
"""Cis depth, binomial depth matching and re-balancing of a pair of contact matrices.

Depth is the sum of raw upper-triangle counts, diagonal included, over pixels with
chrom(bin1) == chrom(bin2). The total stored in the file attributes is never used: on a
genome-wide file it also counts trans contacts.
"""
import argparse
import json
from pathlib import Path
import sys
import zlib

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cooler
import numpy as np
import pandas as pd

from benchmark.contract import load_contract
from benchmark.runner import Limits, run_command

CHUNK_PIXELS = 10_000_000


def iter_cis_pixels(clr, chrom, chunk=CHUNK_PIXELS):
    """Yield (bin1, bin2, count) arrays of one chromosome in file order, trans pixels removed."""
    first_bin, last_bin = clr.extent(chrom)
    with clr.open("r") as group:
        first, last = group["indexes/bin1_offset"][[first_bin, last_bin]] if last_bin > first_bin else (0, 0)
        pixels = group["pixels"]
        for start in range(int(first), int(last), chunk):
            stop = min(start + chunk, int(last))
            bin2 = pixels["bin2_id"][start:stop]
            cis = bin2 < last_bin
            yield pixels["bin1_id"][start:stop][cis], bin2[cis], pixels["count"][start:stop][cis]


def _integer_counts(counts):
    if not np.issubdtype(counts.dtype, np.integer):
        if not np.array_equal(counts, np.rint(counts)):
            raise ValueError("counts are not integers; depth matching needs raw counts")
        counts = counts.astype("int64")
    if (counts < 0).any():
        raise ValueError("negative contact counts")
    return counts


def cis_contacts(uri):
    """Genome-wide cis contacts of a raw matrix."""
    clr = cooler.Cooler(str(uri))
    return int(sum(int(_integer_counts(count).sum()) for chrom in clr.chromnames
                   for _, _, count in iter_cis_pixels(clr, chrom)))


def matching_probabilities(depth_a, depth_b, target=None, max_ratio=None):
    """One genome-wide keep probability per sample. Only a deeper matrix is thinned."""
    if max_ratio is None:
        max_ratio = load_contract()["samples"]["depth_matching"]["max_cis_depth_ratio"]
    if min(depth_a, depth_b) <= 0:
        raise ValueError("a sample has no cis contacts")
    if target is None:
        shallow = min(depth_a, depth_b)
        target = shallow if max(depth_a, depth_b) / shallow > max_ratio else max(depth_a, depth_b)
    p_a, p_b = min(1.0, target / depth_a), min(1.0, target / depth_b)
    expected = (depth_a * p_a, depth_b * p_b)
    if max(expected) / min(expected) > max_ratio:
        raise ValueError(f"cis depth ratio stays above {max_ratio} at target {target}")
    return p_a, p_b


def downsample_cis(uri, output, probability, seed, chroms=None):
    """Binomially thin raw cis counts and write a raw cooler with the requested chromosomes.

    The random stream depends on (seed, chromosome name) only, so one chromosome gives the
    same pixels alone or within the genome.
    """
    if not 0 < probability <= 1:
        raise ValueError("probability must be in (0, 1]")
    clr = cooler.Cooler(str(uri))
    chroms = list(chroms or clr.chromnames)
    unknown = set(chroms) - set(clr.chromnames)
    if unknown:
        raise ValueError(f"unknown chromosomes: {sorted(unknown)}")
    chroms = [chrom for chrom in clr.chromnames if chrom in set(chroms)]
    bins = pd.concat([clr.bins()[["chrom", "start", "end"]].fetch(chrom) for chrom in chroms], ignore_index=True)
    bins["chrom"] = bins["chrom"].astype(str)

    def pixels():
        offset = 0
        for chrom in chroms:
            first, last = clr.extent(chrom)
            rng = np.random.default_rng([seed, zlib.crc32(chrom.encode())])
            for bin1, bin2, count in iter_cis_pixels(clr, chrom):
                count = _integer_counts(count)
                if probability < 1:
                    count = rng.binomial(count, probability)
                keep = count > 0
                yield pd.DataFrame({"bin1_id": bin1[keep] - first + offset, "bin2_id": bin2[keep] - first + offset,
                                    "count": count[keep].astype("int32")})
            offset += last - first

    cooler.create_cooler(str(output), bins, pixels(), ordered=True, dtypes={"count": "int32"})
    return output


def balance(uri, log_path, limits=None, extra=()):
    """Standard ``cooler balance`` with its default filters, cis only."""
    limits = limits or Limits.from_contract(1)
    return run_command(["cooler", "balance", "--cis-only", "--force", "-p", str(limits.cpus), *extra, str(uri)],
                       log_path, limits)


def prepare_pair(uri_a, uri_b, out_dir, *, chroms=None, target=None, seed=11, resolutions=(4000, 20000),
                 limits=None, balance_options=()):
    """Depth-matched, re-balanced .mcool files of A and B plus a JSON depth record."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    uris = {"A": str(uri_a), "B": str(uri_b)}
    base = {label: cooler.Cooler(uri).binsize for label, uri in uris.items()}
    if set(base.values()) != {min(resolutions)}:
        raise ValueError(f"both inputs must be raw {min(resolutions)} bp matrices, found {base}")
    depth = {label: cis_contacts(uri) for label, uri in uris.items()}
    kept = dict(zip("AB", matching_probabilities(depth["A"], depth["B"], target)))
    report = {"depth_unit": "cis contacts", "target": target, "seed": seed, "chroms": list(chroms or []),
              "inputs": uris, "genome_cis_contacts": depth, "probability": kept, "output": {}, "commands": []}
    for index, label in enumerate("AB"):
        raw = out_dir / f"{label}.raw.cool"
        mcool = out_dir / f"{label}.mcool"
        # A and B need independent streams, or equal inputs would lose the same contacts.
        downsample_cis(uris[label], raw, kept[label], seed * 2 + index, chroms)
        cooler.zoomify_cooler(str(raw), str(mcool), list(resolutions), chunksize=CHUNK_PIXELS)
        for resolution in resolutions:
            report["commands"].append(balance(f"{mcool}::resolutions/{resolution}", out_dir / "balance.log",
                                              limits, balance_options))
        report["output"][label] = {"mcool": str(mcool), "cis_contacts": cis_contacts(raw)}
        raw.unlink()
    matched = [report["output"][label]["cis_contacts"] for label in "AB"]
    report["matched_ratio_on_chroms"] = max(matched) / max(1, min(matched))
    (out_dir / "depth.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cool-a", required=True, help="raw 4 kb cooler URI of sample A")
    parser.add_argument("--cool-b", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--chrom", action="append")
    parser.add_argument("--target", type=int, help="common cis depth; default: the shallower sample")
    parser.add_argument("--seed", type=int, default=11)
    args = parser.parse_args()
    report = prepare_pair(args.cool_a, args.cool_b, args.out_dir, chroms=args.chrom, target=args.target,
                          seed=args.seed)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
