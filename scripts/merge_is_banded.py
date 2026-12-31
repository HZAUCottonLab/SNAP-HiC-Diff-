#!/usr/bin/env python3
"""Merge the bedGraphs of the banded insulation backend into IS.tsv, after checking every chromosome's record.

convert_cworld_IS_to_meltron_IS.py does the merge. It runs in a hidden folder; a record of the table is written
before the table gets its final name, so an IS.tsv never stands without one.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from code_provenance import git_state
from cworld_is_backend import (CONTRACT, MANIFEST_SUFFIX, RECORD_SUFFIX, InvalidRecord, check_output_root,
                               covered_files, sha256)

CONVERT = Path(__file__).with_name("convert_cworld_IS_to_meltron_IS.py")


def merge(args):
    folder, target = args.outdir / "cworld_insulation" / args.sample, args.outdir / "IS" / args.sample
    if len(set(args.chroms)) != len(args.chroms):
        raise InvalidRecord("a chromosome is repeated")
    check_output_root(args.outdir, "banded", args.sample)
    records = {chrom: folder / f"{args.sample}__{chrom}{RECORD_SUFFIX}" for chrom in args.chroms}
    for path in records.values():
        covered_files(path, contents=True)
    target.mkdir(parents=True, exist_ok=True)
    name = f"{args.sample}_IS.tsv"
    with tempfile.TemporaryDirectory(dir=target, prefix=".merge.") as work:
        command = [sys.executable, "-B", str(CONVERT), "--sample", args.sample, "--chroms", *args.chroms, "--manifests",
                   *(str(folder / f"{args.sample}__{chrom}{MANIFEST_SUFFIX}") for chrom in args.chroms),
                   "--outdir", work, "--is-distances", args.is_distances,
                   "--expected-bin-size", str(args.expected_bin_size)]
        subprocess.run(command + (["--log", str(args.log)] if args.log else []), check=True)
        table = Path(work, "IS", args.sample, name)
        record = {"backend": "banded", "contract": CONTRACT, "code": git_state(), "sample": args.sample, "file": name,
                  "bytes": table.stat().st_size, "sha256": sha256(table),
                  "chroms": {chrom: {"record_sha256": sha256(path)} for chrom, path in records.items()}}
        described = Path(work, "record.json")
        described.write_text(json.dumps(record, indent=1) + "\n")
        (target / name).unlink(missing_ok=True)          # an old table does not fit the new record
        os.replace(described, target / f"{args.sample}_IS{RECORD_SUFFIX}")
        os.replace(table, target / name)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--chroms", required=True, nargs="+")
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--is-distances", required=True, help="comma-separated, in bp")
    parser.add_argument("--expected-bin-size", required=True, type=int)
    parser.add_argument("--log", type=Path)
    args = parser.parse_args()
    try:
        merge(args)
    except (ValueError, subprocess.CalledProcessError) as error:
        print(f"[ERROR] merge_is_banded {args.sample}: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
