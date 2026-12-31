#!/usr/bin/env python3
"""Cis depth, binomial depth matching and re-balancing of a pair of contact matrices.

Depth is the sum of raw upper-triangle counts, diagonal included, over pixels with
chrom(bin1) == chrom(bin2). The total stored in the file attributes is never used: on a
genome-wide file it also counts trans contacts.

Two scopes, limits in samples.depth_matching.scopes of the contract:
  genome_wide  one keep probability from genome-wide depth; full-genome runs
  per_chrom    depth, target and probability of the one chromosome that is run
"""
import argparse
import json
import os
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
RECORD = "depth.json"
SCOPE_HELP = "default: per_chrom for one chromosome of a larger genome, genome_wide otherwise"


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


def cis_contacts(uri, chroms=None):
    """Cis contacts of a raw matrix, genome-wide or on the named chromosomes."""
    clr = cooler.Cooler(str(uri))
    return int(sum(int(_integer_counts(count).sum()) for chrom in chroms or clr.chromnames
                   for _, _, count in iter_cis_pixels(clr, chrom)))


def scope_limit(scope):
    scopes = load_contract()["samples"]["depth_matching"]["scopes"]
    if scope not in scopes:
        raise ValueError(f"unknown depth_match_scope: {scope}")
    return scopes[scope]["max_ratio"]


def default_scope(chroms, all_chroms):
    """per_chrom for a run on one chromosome of a larger genome, genome_wide otherwise."""
    return "per_chrom" if len(set(chroms or [])) == 1 and len(all_chroms) > 1 else "genome_wide"


def library_streams(uris, seed):
    """Random stream per library, from its file name, so it is thinned alike in every comparison."""
    names = [Path(str(uri).split("::")[0]).name for uri in uris]
    streams = [[seed, zlib.crc32(name.encode())] for name in names]
    # Files with one name could be the same data, which must not lose the same contacts twice.
    return [streams[0], [*streams[1], 1]] if names[0] == names[1] else streams


def matching_probabilities(depth_a, depth_b, target=None, max_ratio=None):
    """One keep probability per sample. Only a deeper matrix is thinned."""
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

    ``seed`` is an integer or a list of them. The random stream depends on (seed, chromosome
    name) only, so one chromosome gives the same pixels alone or within the genome.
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
            rng = np.random.default_rng([*np.atleast_1d(seed), zlib.crc32(chrom.encode())])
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
                 limits=None, balance_options=(), scope="genome_wide"):
    """Depth-matched, re-balanced .mcool files of A and B plus a JSON depth record.

    depth.json is written last and by a rename, so it exists only when the depths match and every balancing step ended
    well; read it through ``verify_matched``. A failure leaves neither depth.json nor a .mcool file.
    """
    max_ratio = scope_limit(scope)
    if scope == "per_chrom" and len(set(chroms or [])) != 1:
        raise ValueError("per_chrom depth matching needs exactly one chromosome")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    raws, mcools = ({label: out_dir / f"{label}{suffix}" for label in "AB"} for suffix in (".raw.cool", ".mcool"))
    present = [str(path) for path in (out_dir / RECORD, *mcools.values()) if path.exists()]
    if present:
        raise FileExistsError(f"matched matrices are never overwritten: {', '.join(present)}")
    uris = {"A": str(uri_a), "B": str(uri_b)}
    base = {label: cooler.Cooler(uri).binsize for label, uri in uris.items()}
    if set(base.values()) != {min(resolutions)}:
        raise ValueError(f"both inputs must be raw {min(resolutions)} bp matrices, found {base}")
    depth = {label: cis_contacts(uri, chroms if scope == "per_chrom" else None) for label, uri in uris.items()}
    kept = dict(zip("AB", matching_probabilities(depth["A"], depth["B"], target, max_ratio)))
    streams = dict(zip("AB", library_streams(uris.values(), seed)))
    report = {"depth_unit": "cis contacts", "depth_match_scope": scope, "max_ratio": max_ratio, "target": target,
              "seed": seed, "streams": streams, "chroms": list(chroms or []), "inputs": uris,
              "scope_cis_contacts": depth, "probability": kept, "output": {}, "commands": []}
    partial = out_dir / f".{RECORD}.partial"
    try:
        for label in "AB":
            downsample_cis(uris[label], raws[label], kept[label], streams[label], chroms)
            report["output"][label] = {"mcool": str(mcools[label]), "cis_contacts": cis_contacts(raws[label])}
        matched = [report["output"][label]["cis_contacts"] for label in "AB"]
        report["matched_ratio_on_chroms"] = max(matched) / max(1, min(matched))
        if scope == "per_chrom" and report["matched_ratio_on_chroms"] > max_ratio:      # before any balanced matrix exists
            raise ValueError(f"cis depth ratio stays above {max_ratio} after thinning")
        for label in "AB":
            cooler.zoomify_cooler(str(raws[label]), str(mcools[label]), list(resolutions), chunksize=CHUNK_PIXELS)
            for resolution in resolutions:
                report["commands"].append(balance(f"{mcools[label]}::resolutions/{resolution}", out_dir / "balance.log",
                                                  limits, balance_options))
        partial.write_text(json.dumps(report, indent=2) + "\n")
        os.replace(partial, out_dir / RECORD)
    except BaseException:
        for path in (partial, *mcools.values()):       # this call made them; what was there before is refused above
            path.unlink(missing_ok=True)
        raise
    finally:
        for path in raws.values():
            path.unlink(missing_ok=True)
    return report


def converged(uri):
    """Whether ICE converged on every chromosome of one balanced matrix; a matrix without weights has not."""
    with cooler.Cooler(str(uri)).open("r") as group:
        return bool(np.all(group["bins"]["weight"].attrs["converged"])) if "weight" in group["bins"] else False


def verify_matched(folder, *, target, chroms, inputs=None, converged_at=None):
    """The record of a finished ``prepare_pair``, or an error. Whoever reads matched matrices later calls this first.

    ``inputs``: the two source URIs. ``converged_at``: the resolution, or several, at which ICE must have converged on every
    chromosome of both matrices.
    """
    folder = Path(folder)
    absent = [name for name in (RECORD, "A.mcool", "B.mcool") if not (folder / name).is_file()]
    if absent:
        raise ValueError(f"ERROR[MATCHED_DEPTH] {folder} is not a finished matched pair, it lacks {', '.join(absent)}")
    record = json.loads((folder / RECORD).read_text())
    wrong = []
    if record["target"] != target or set(record["chroms"]) != set(chroms):
        wrong.append(f"made for {record['target']} contacts on {record['chroms']}")
    if inputs is not None and record["inputs"] != dict(zip("AB", map(str, inputs))):
        wrong.append(f"made from {record['inputs']}")
    if set(record["output"]) != {"A", "B"}:
        wrong.append("one side is missing")
    if record["depth_match_scope"] == "per_chrom" and not record["matched_ratio_on_chroms"] <= scope_limit("per_chrom"):
        wrong.append(f"depth ratio {record['matched_ratio_on_chroms']}")
    if wrong:
        raise ValueError(f"ERROR[MATCHED_DEPTH] {folder}: {'; '.join(wrong)}")
    failed = [f"{label}.mcool at {resolution} bp"
              for resolution in ([] if converged_at is None else np.atleast_1d(converged_at)) for label in "AB"
              if not converged(f"{folder}/{label}.mcool::resolutions/{resolution}")]
    if failed:
        raise ValueError(f"ERROR[ICE_NOT_CONVERGED] {folder}: {', '.join(failed)}")
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cool-a", required=True, help="raw 4 kb cooler URI of sample A")
    parser.add_argument("--cool-b", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--chrom", action="append")
    parser.add_argument("--target", type=int, help="common cis depth; default: the shallower sample")
    parser.add_argument("--seed", type=int, default=11)
    parser.add_argument("--depth-match-scope", choices=["genome_wide", "per_chrom"], help=SCOPE_HELP)
    args = parser.parse_args()
    scope = args.depth_match_scope or default_scope(args.chrom, cooler.Cooler(args.cool_a).chromnames)
    report = prepare_pair(args.cool_a, args.cool_b, args.out_dir, chroms=args.chrom, target=args.target,
                          seed=args.seed, scope=scope)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
