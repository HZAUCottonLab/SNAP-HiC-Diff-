#!/usr/bin/env python3
"""Compare the insulation files of two output folders byte for byte (docs/perf-accel/contract_is_v1.md).

For each sample: the manifest of every chromosome, the bedGraphs it names, and the merged IS.tsv. Only the
path inside the track line of a bedGraph may differ. Prints one JSON report; exit code 1 on any difference.
"""
import argparse
import json
from itertools import zip_longest
from pathlib import Path
import sys

MANIFEST = ".is_manifest.tsv"
EXAMPLES = 5


def lines(path):
    return path.read_bytes().splitlines(keepends=True)


def neutral_track(line, path):
    """The track line with its path replaced, provided that path ends with the name of this file."""
    try:
        written = line.split(b"name='", 1)[1].split(b"'", 1)[0]
    except IndexError:
        return line
    if written.rsplit(b"/", 1)[-1] + b".bedGraph" != path.name.encode():
        return line
    return line.replace(b"'" + written + b"'", b"'PATH'").replace(b"'" + written + b" - ", b"'PATH - ")


def compare_file(reference, candidate, name):
    """(rows compared, None or a description of the difference)"""
    a, b = reference / name, candidate / name
    missing = [str(p) for p in (a, b) if not p.is_file()]
    if missing:
        return 0, {"file": name, "rows": None, "examples": [f"missing: {path}" for path in missing]}
    old, new = lines(a), lines(b)
    rows = max(len(old), len(new))
    if name.endswith(".bedGraph"):
        rows -= 1
        old[:1], new[:1] = [neutral_track(x, a) for x in old[:1]], [neutral_track(x, b) for x in new[:1]]
    differ = [(i, x, y) for i, (x, y) in enumerate(zip_longest(old, new), 1) if x != y]
    if not differ:
        return rows, None
    return rows, {"file": name, "rows": len(differ), "examples": [
        {"line": i, "reference": x and x.decode(errors="replace"), "candidate": y and y.decode(errors="replace")}
        for i, x, y in differ[:EXAMPLES]]}


def names_of(root, sample, merged):
    folder = Path("cworld_insulation") / sample
    names = set()
    for path in (root / folder).glob("*" + MANIFEST):
        names.add(str(folder / path.name))
        names.update(str(folder / row.split("\t")[1]) for row in path.read_text().splitlines() if "\t" in row)
    return names | ({f"IS/{sample}/{sample}_IS.tsv"} if merged else set())


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference", required=True, type=Path, help="output folder of the reference backend")
    parser.add_argument("--candidate", required=True, type=Path)
    parser.add_argument("--samples", required=True, nargs="+")
    parser.add_argument("--without-merged", action="store_true", help="do not compare IS.tsv")
    parser.add_argument("--report", type=Path, help="also write the report here")
    args = parser.parse_args()
    roots = (args.reference, args.candidate)
    files = rows = 0
    differences, bare = [], []
    for sample in args.samples:
        names = set().union(*(names_of(root, sample, not args.without_merged) for root in roots))
        if not any(name.endswith(".bedGraph") for name in names):
            bare.append(sample)
        for name in sorted(names):
            count, difference = compare_file(*roots, name)
            files, rows = files + 1, rows + count
            if difference:
                differences.append(difference)
    report = {"identical": not differences and not bare, "reference": str(args.reference),
              "candidate": str(args.candidate), "samples": args.samples, "files_compared": files,
              "rows_compared": rows, "files_different": len(differences),
              "rows_different": sum(d["rows"] or 0 for d in differences),
              "samples_without_bedgraphs": bare, "differences": differences}
    text = json.dumps(report, indent=1) + "\n"
    if args.report:
        args.report.write_text(text)
    sys.stdout.write(text)
    return 0 if report["identical"] else 1


if __name__ == "__main__":
    sys.exit(main())
