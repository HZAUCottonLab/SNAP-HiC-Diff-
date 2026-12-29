#!/usr/bin/env python3
"""Thin one sample to a fixed genome-wide cis depth and balance it again.

  thin     binomial thinning to --target-cis, one keep probability for all chromosomes
  measure  the same depth record for a sample that is used as it is
  table    collect depth records into the table that the KNN background check reads

A single chromosome can stand for its genome: thin with --genome-cis gives it the same pixels
as thinning all chromosomes together.

Depth is the sum of raw upper-triangle cis counts, diagonal included. The total in the file
attributes is never used, because in a genome-wide file it also counts trans contacts. The
input is one genome-wide matrix or one file per chromosome; both give the same pixels.
Outputs follow rules/extract_chrom.smk, and OUT/depth/{sample}.depth.json is written last,
so its presence means that the sample is complete. Nothing is ever overwritten.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile

import cooler
import h5py
import numpy as np
import pandas as pd
import yaml

from benchmark.cis_depth import CHUNK_PIXELS, _integer_counts, cis_contacts, iter_cis_pixels
from knn_background import DEPTH_COLUMNS, merged_samples, sha256

METHOD = "snap-thin-v1"
MAX_RELATIVE_ERROR = 0.01
FIRST_BALANCED_DIAGONAL = 2          # ICE ignores the two diagonals before it
NAN_GROWTH_CONDITIONAL, NAN_GROWTH_FAIL = 0.02, 0.05
BALANCE_OPTIONS = ("--mode gw --ignore-diags 2 --mad-max 5 --min-nnz 10 --min-count 0 --tolerance 1e-5 "
                   "--max-iters 500 --name weight --no-create-weight-link").split()
REPO = Path(__file__).resolve().parents[1]


def chrom_seed(sample_id, target_cis, seed, chrom):
    """Eight integers for the random stream of one chromosome of one sample."""
    text = f"{METHOD}|{sample_id}|{int(target_cis)}|{int(seed)}|{chrom}"
    return np.frombuffer(hashlib.sha256(text.encode()).digest(), dtype="<u4").tolist()


def locate_chromosomes(inputs, expected_chroms=None):
    """{chromosome: uri} in expected order, and the {chromosome: uri} left out.

    A set of files must hold exactly the expected chromosomes, because a missing one would
    lower the depth and raise the keep probability. One genome-wide file may hold more
    (unplaced contigs); they are left out, as they are when the genome was split before.
    """
    found = {}
    for uri in map(str, inputs):
        for chrom in cooler.Cooler(uri).chromnames:
            if chrom in found:
                raise ValueError(f"chromosome {chrom} occurs in two input files")
            found[chrom] = uri
    if expected_chroms is None:
        if len(inputs) > 1:
            raise ValueError("several input files need the expected chromosomes")
        return found, {}
    expected = list(expected_chroms)
    if not expected or len(set(expected)) != len(expected):
        raise ValueError("expected chromosomes must be a non-empty list without repeats")
    missing, extra = sorted(set(expected) - set(found)), sorted(set(found) - set(expected))
    if missing:
        raise ValueError(f"input lacks chromosomes: {', '.join(missing)}")
    if extra and len(inputs) > 1:
        raise ValueError(f"input has unexpected chromosomes: {', '.join(extra)}")
    return {chrom: found[chrom] for chrom in expected}, {chrom: found[chrom] for chrom in extra}


def effective_contacts(uri, chrom):
    """Cis contacts that take part in balancing, |i - j| >= 2."""
    return int(sum(int(_integer_counts(count[bin2 - bin1 >= FIRST_BALANCED_DIAGONAL]).sum())
                   for bin1, bin2, count in iter_cis_pixels(cooler.Cooler(str(uri)), chrom)))


def _depth(located):
    by_chrom = {chrom: {"cis": cis_contacts(uri, [chrom]), "effective": effective_contacts(uri, chrom)}
                for chrom, uri in located.items()}
    return {**{key: sum(entry[key] for entry in by_chrom.values()) for key in ("cis", "effective")},
            "by_chrom": by_chrom}


def genome_depth(inputs, expected_chroms=None):
    if expected_chroms is None and len(inputs) > 1:
        expected_chroms = [chrom for uri in inputs for chrom in cooler.Cooler(str(uri)).chromnames]
    return _depth(locate_chromosomes(inputs, expected_chroms)[0])


def thin_probability(genome_cis, target_cis):
    if target_cis <= 0:
        raise ValueError("target cis depth must be positive")
    if genome_cis < target_cis:
        raise ValueError(f"ERROR[DEPTH_BELOW_TARGET] {genome_cis} cis contacts are fewer than {target_cis}")
    return target_cis / genome_cis


def thin_pixels(uri, chrom, probability, rng, chunk=CHUNK_PIXELS):
    """Thinned pixels of one chromosome, with bins counted from its own first bin."""
    clr = cooler.Cooler(str(uri))
    first_bin, _ = clr.extent(chrom)
    for bin1, bin2, count in iter_cis_pixels(clr, chrom, chunk):
        count = _integer_counts(count)
        if probability < 1:
            count = rng.binomial(count, probability)
        keep = count > 0
        yield pd.DataFrame({"bin1_id": bin1[keep] - first_bin, "bin2_id": bin2[keep] - first_bin,
                            "count": count[keep].astype("int32")})


def balance_command(path, threads, tmpdir):
    return ["hictk", "balance", "ice", str(path), *BALANCE_OPTIONS, "--threads", str(threads), "--tmpdir", str(tmpdir)]


def run_balance(path, threads, tmpdir):
    """The balancing of the pipeline and of the background pool, every option spelled out."""
    done = subprocess.run(balance_command(path, threads, tmpdir), capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(f"hictk balance failed on {Path(path).name}: {done.stderr.strip()[-500:]}")


def _weights(uri, chrom):
    """Balancing weights of one chromosome and their converged flag; None without weights."""
    clr = cooler.Cooler(str(uri))
    first, last = clr.extent(chrom)
    with h5py.File(clr.filename, "r") as handle:
        bins = handle[clr.root]["bins"]
        if "weight" not in bins:
            return None, None
        flag = bins["weight"].attrs.get("converged")
        return bins["weight"][first:last], None if flag is None else bool(np.all(flag))


def balance_audit(before_uri, after_uri, chrom=None):
    """Convergence and the share of bins without a weight, before and after thinning."""
    chrom = chrom or cooler.Cooler(str(after_uri)).chromnames[0]
    weights, converged = _weights(after_uri, chrom)
    if weights is None:
        raise ValueError(f"{after_uri} is not balanced")
    before = _weights(before_uri, chrom)[0] if before_uri is not None else None
    after_share = float((~np.isfinite(weights)).mean())
    before_share = None if before is None else float((~np.isfinite(before)).mean())
    growth = None if before is None else round(after_share - before_share, 9)
    status = None if growth is None else (
        "FAIL" if growth > NAN_GROWTH_FAIL else "CONDITIONAL" if growth > NAN_GROWTH_CONDITIONAL else "PASS")
    return {"converged": converged, "nan_weight_frac_before": before_share, "nan_weight_frac_after": after_share,
            "nan_weight_frac_increase": growth, "nan_weight_status": status,
            "evaluable_bins": int(np.isfinite(weights).sum())}


def _expand(paths):
    """Files stay as they are; a folder stands for the *.cool files in it."""
    result = []
    for path in map(str, paths or []):
        result += sorted(map(str, Path(path).glob("*.cool"))) if Path(path).is_dir() else [path]
    return result


def git_state():
    def git(*command):
        done = subprocess.run(["git", "-C", str(REPO), *command], capture_output=True, text=True)
        return done.stdout.strip() if done.returncode == 0 else None
    changes = git("status", "--porcelain", "--untracked-files=no")
    return {"commit": git("rev-parse", "HEAD"), "uncommitted_changes": None if changes is None else bool(changes)}


def _versions():
    versions = {"cooler": cooler.__version__, "numpy": np.__version__, "hictk": None}
    if shutil.which("hictk"):
        versions["hictk"] = subprocess.run(["hictk", "--version"], capture_output=True, text=True).stdout.strip()
    return versions


def _record(sample_id, inputs, depth, before, audits, binsize, *, target_cis, seed, probability, is_merged, ignored):
    cis = depth["cis"]
    evaluable_mb = sum(a["evaluable_bins"] for a in audits.values()) * binsize / 1e6 if audits else None
    by_chrom = {}
    for chrom, entry in depth["by_chrom"].items():
        audit = audits.get(chrom, dict.fromkeys(("converged", "nan_weight_frac_before", "nan_weight_frac_after",
                                                 "nan_weight_frac_increase")))
        by_chrom[chrom] = {"cis_before": before[chrom], "cis_after": entry["cis"],
                           **{key: value for key, value in audit.items()
                              if key not in ("evaluable_bins", "nan_weight_status")}}
    statuses = {audit["nan_weight_status"] for audit in audits.values()} - {None}
    files = dict.fromkeys(str(uri).split("::")[0] for uri in inputs)
    return {
        "sample_id": sample_id, "method": METHOD,
        "inputs": [{"path": str(Path(path).resolve()), "sha256": sha256(path)} for path in files],
        "target_cis": target_cis, "seed": seed, "probability": probability,
        "cis_before": sum(before.values()), "cis_contacts": cis,
        "relative_error": None if target_cis is None else cis / target_cis - 1,
        "effective_cis_contacts": depth["effective"], "effective_fraction": depth["effective"] / cis if cis else None,
        "evaluable_mb": evaluable_mb, "cis_per_mb": cis / evaluable_mb if evaluable_mb else None,
        "is_merged": bool(is_merged), "ignored_chroms": ignored,
        "nan_weight_status": max(statuses, key=("PASS", "CONDITIONAL", "FAIL").index) if statuses else None,
        "by_chrom": by_chrom, "versions": _versions(), **git_state(),
    }


def refuse_existing(paths):
    existing = [str(path) for path in paths if os.path.lexists(path)]
    if existing:
        raise FileExistsError(f"output already exists: {existing[0]}")


def publish(moves):
    """Hard-link every finished file into place; a link never replaces a file. All or nothing."""
    done = []
    try:
        for source, target in moves:
            target.parent.mkdir(parents=True, exist_ok=True)
            os.link(source, target)
            done.append(target)
    except BaseException:
        for target in done:
            target.unlink(missing_ok=True)
        raise


def fixed_binsize(located):
    binsizes = {cooler.Cooler(uri).binsize for uri in set(located.values())}
    if len(binsizes) != 1 or None in binsizes:
        raise ValueError("inputs must share one fixed bin size")
    return binsizes.pop()


def thin_sample(sample_id, inputs, target_cis, seed, out_dir, *, expected_chroms=None, threads=1, balance=True,
                balanced_before=None, is_merged=False, genome_cis=None):
    """Write raw, balanced and depth files of one thinned sample; returns the depth record.

    With ``genome_cis``, the cis contacts of the whole genome, the input is one chromosome of it.
    ``target_cis`` stays the genome-wide target. The record then has no target_cis of its own,
    which keeps a single chromosome out of confirmatory runs.
    """
    out_dir, inputs = Path(out_dir), list(inputs)
    located, left_out = locate_chromosomes(inputs, expected_chroms)
    raw_name, iced_name = f"{sample_id}__{{}}.raw.cool", f"{sample_id}__{{}}_iced.cool"
    raw_target = {c: out_dir / "raw" / sample_id / raw_name.format(c) for c in located}
    iced_target = {c: out_dir / "balanced" / sample_id / iced_name.format(c) for c in located} if balance else {}
    json_target = out_dir / "depth" / f"{sample_id}.depth.json"
    refuse_existing([*raw_target.values(), *iced_target.values(), json_target])

    earlier = {}
    if balance:
        if balanced_before:
            earlier = locate_chromosomes(_expand(balanced_before), list(located))[0]
        else:       # a balanced genome-wide input carries its own earlier weights
            earlier = {chrom: uri for chrom, uri in located.items() if _weights(uri, chrom)[0] is not None}
    before = {chrom: cis_contacts(uri, [chrom]) for chrom, uri in located.items()}
    if genome_cis is not None and (len(located) != 1 or left_out):
        raise ValueError("genome_cis needs a single chromosome")
    if genome_cis is not None and genome_cis < sum(before.values()):
        raise ValueError("genome_cis is smaller than the cis contacts of the chromosome")
    probability = thin_probability(sum(before.values()) if genome_cis is None else genome_cis, target_cis)
    expected = target_cis if genome_cis is None else sum(before.values()) * probability
    if expected <= 0:
        raise ValueError(f"{', '.join(located)} has no cis contacts to thin")
    ignored = {chrom: cis_contacts(uri, [chrom]) for chrom, uri in left_out.items()}
    binsize = fixed_binsize(located)

    out_dir.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(dir=out_dir, prefix=f".thin-{sample_id}-"))
    try:
        raw = {}
        for chrom, uri in located.items():
            bins = cooler.Cooler(uri).bins()[["chrom", "start", "end"]].fetch(chrom).reset_index(drop=True)
            bins["chrom"] = bins["chrom"].astype(str)
            rng = np.random.default_rng(chrom_seed(sample_id, target_cis, seed, chrom))
            raw[chrom] = work / raw_name.format(chrom)
            cooler.create_cooler(str(raw[chrom]), bins, thin_pixels(uri, chrom, probability, rng),
                                 ordered=True, dtypes={"count": "int32"})
        depth = _depth(raw)
        error = depth["cis"] / expected - 1
        if abs(error) > MAX_RELATIVE_ERROR:
            raise ValueError(f"ERROR[DEPTH_MISMATCH] {depth['cis']} cis contacts, {error:+.2%} from the expected depth")

        iced, audits = {}, {}
        for chrom in raw if balance else ():
            iced[chrom] = work / iced_name.format(chrom)
            shutil.copyfile(raw[chrom], iced[chrom])
            run_balance(iced[chrom], threads, work)
            audits[chrom] = balance_audit(earlier.get(chrom), iced[chrom], chrom)
            if audits[chrom]["converged"] is not True:
                raise ValueError(f"ERROR[ICE_NOT_CONVERGED] {sample_id} {chrom}")
            if audits[chrom]["nan_weight_status"] == "FAIL":
                raise ValueError(f"ERROR[NAN_WEIGHT_GROWTH] {sample_id} {chrom}: the share of bins without a weight "
                                 f"grew by {audits[chrom]['nan_weight_frac_increase']:.3f}")
        record = _record(sample_id, inputs, depth, before, audits, binsize,
                         target_cis=int(target_cis) if genome_cis is None else None,
                         seed=int(seed), probability=probability, is_merged=is_merged, ignored=ignored)
        if genome_cis is not None:
            record.update(genome_cis_before=int(genome_cis), genome_target_cis=int(target_cis),
                          expected_cis=expected, relative_error=error)
        record["balance_command"] = shlex.join(balance_command("FILE", threads, "DIR")) if balance else None
        report = work / json_target.name
        report.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
        publish([*((raw[c], raw_target[c]) for c in raw), *((iced[c], iced_target[c]) for c in iced),
                  (report, json_target)])
        return record
    finally:
        shutil.rmtree(work, ignore_errors=True)


def measure_sample(sample_id, inputs, balanced, *, expected_chroms=None, is_merged=False):
    """Depth record of a sample that is not thinned."""
    located, left_out = locate_chromosomes(inputs, expected_chroms)
    binsize = fixed_binsize(located)
    weights = locate_chromosomes(_expand(balanced), list(located))[0]
    depth = _depth(located)
    audits = {chrom: balance_audit(None, weights[chrom], chrom) for chrom in located}
    before = {chrom: entry["cis"] for chrom, entry in depth["by_chrom"].items()}
    ignored = {chrom: cis_contacts(uri, [chrom]) for chrom, uri in left_out.items()}
    return {**_record(sample_id, inputs, depth, before, audits, binsize,
                      target_cis=None, seed=None, probability=1, is_merged=is_merged, ignored=ignored),
            "balance_command": None}


def depth_table(paths):
    rows = []
    for path in paths:
        record = json.loads(Path(path).read_text())
        rows.append({**{key: record[key] for key in DEPTH_COLUMNS if key != "depth_json"},
                     "depth_json": str(Path(path).resolve())})
    table = pd.DataFrame(rows, columns=DEPTH_COLUMNS)
    if table["sample_id"].duplicated().any():
        raise ValueError("two depth records describe one sample")
    return table


def read_expected_chroms(value):
    """A YAML file with a ``chroms`` list, or comma-separated names."""
    if value is None:
        return None
    return yaml.safe_load(Path(value).read_text())["chroms"] if Path(value).is_file() else value.split(",")


def _write_new(path, text):
    path = Path(path)
    refuse_existing([path])
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "x") as handle:
        handle.write(text)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("thin", "measure"):
        command = commands.add_parser(name)
        command.add_argument("--sample-id", required=True)
        command.add_argument("--input", required=True, nargs="+", help="raw .cool files or one .mcool::/resolutions/N")
        command.add_argument("--expected-chroms", help="YAML file with a chroms list, or comma-separated names")
        command.add_argument("--is-merged", action="store_true", help="the sample pools several replicates")
        command.add_argument("--sample-units", help="sample unit table; bio_rep 'merged' also marks a pooled sample")
        if name == "thin":
            command.add_argument("--target-cis", required=True, type=int)
            command.add_argument("--genome-cis", type=int,
                                 help="cis contacts of the whole genome when the input is one chromosome of it")
            command.add_argument("--seed", required=True, type=int)
            command.add_argument("--out-dir", required=True)
            command.add_argument("--threads", type=int, default=1)
            command.add_argument("--balanced-before", nargs="+",
                                 help="balanced files, or their folder, from before thinning; compares missing weights")
        else:
            command.add_argument("--balanced", required=True, nargs="+", help="balanced files or their folder")
            command.add_argument("--out", required=True)
    command = commands.add_parser("table")
    command.add_argument("--depth-json", required=True, nargs="+")
    command.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    if args.command == "table":
        _write_new(args.out, depth_table(args.depth_json).to_csv(sep="\t", index=False))
        return
    options = {"expected_chroms": read_expected_chroms(args.expected_chroms),
               "is_merged": args.is_merged or bool(args.sample_units
                                                   and args.sample_id in merged_samples(args.sample_units))}
    if args.command == "thin":
        record = thin_sample(args.sample_id, args.input, args.target_cis, args.seed, args.out_dir,
                             threads=args.threads, balanced_before=args.balanced_before,
                             genome_cis=args.genome_cis, **options)
        print(f"[INFO] {args.sample_id}: {record['cis_contacts']} cis contacts kept, "
              f"{record['effective_cis_contacts']} of them at |i-j| >= 2 ({record['effective_fraction']:.1%})")
        if record["nan_weight_status"] == "CONDITIONAL":
            print(f"[WARN] {args.sample_id}: more bins lost their weight; the sample is CONDITIONAL at best")
    else:
        refuse_existing([args.out])
        record = measure_sample(args.sample_id, args.input, args.balanced, **options)
        _write_new(args.out, json.dumps(record, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
