#!/usr/bin/env python3
"""Compare the insulation files of two output folders byte for byte (docs/perf-accel/contract_is_v1.md).

For each sample: the manifest of every chromosome, the bedGraphs it names, and the merged IS.tsv. The track line of
every bedGraph has to be CWorld's, with the path of that very file, absolute or relative, in both places; only this
path may differ between the folders. Two distances with the same file, missing files, files that neither backend writes, and files without data rows count as differences, also when both folders
agree on them. Prints one JSON report; exit code 1 on any difference.
"""
import argparse
import json
from itertools import zip_longest
import os
from pathlib import Path
import re
import sys

MANIFEST, RECORD, BEDGRAPH = ".is_manifest.tsv", ".backend.json", ".bedGraph"
EXAMPLES = 5
# As matrix2insulation.pl writes it without --yb, misspelling included. Not imported from the program under test.
TRACK = re.compile(rb"track type=bedGraph name='(.+)' description='\1 - insutation score' maxHeightPixels=128:64:32 "
                   rb"visibility=full autoScale=on color=0,0,0 altColor=100,100,100\n")


class Side:
    """One output folder. `moved_from` is the folder where its bedGraphs were written, if they were moved later."""

    def __init__(self, root, moved_from=None):
        self.root, self.moved_from = root, moved_from

    def written_as(self, name, distance):
        """The absolute path in the track line: the file as it was written, without `.bedGraph`."""
        path = self.root / name
        if self.moved_from:
            path = Path(self.moved_from.replace("{distance}", str(distance))) / path.name
        return os.path.abspath(path).removesuffix(BEDGRAPH)

    def manifests(self, sample):
        """{chromosome: [(distance, bedGraph)]}, and the malformed rows"""
        found, malformed = {}, []
        for path in sorted((self.root / "cworld_insulation" / sample).glob("*" + MANIFEST)):
            chrom = path.name.removesuffix(MANIFEST).removeprefix(f"{sample}__")
            rows = [row.split("\t") for row in path.read_text().splitlines()]
            good = [row for row in rows if len(row) == 2 and row[1].endswith(BEDGRAPH) and "/" not in row[1]]
            malformed += [f"{path}: {row}" for row in rows if row not in good]
            found[chrom] = [tuple(row) for row in good]
        return found, malformed


def valid_track(line, path):
    """CWorld's track line, naming `path`. A relative path counts if it leads there from some working folder."""
    match = TRACK.fullmatch(line)
    if not match:
        return False
    written = os.path.normpath(os.fsdecode(match[1]))
    if os.path.isabs(written):
        return written == path
    parts = Path(written).parts
    while parts and parts[0] == "..":
        parts = parts[1:]
    return bool(parts) and Path(path).parts[-len(parts):] == parts


def compare_file(reference, candidate, name, distance=None):
    """(rows compared, None or a description of the difference)"""
    sides = (reference, candidate)
    missing = [f"missing: {side.root / name}" for side in sides if not (side.root / name).is_file()]
    if missing:
        return 0, {"file": name, "rows": None, "examples": missing}
    texts = [(side.root / name).read_bytes().splitlines(keepends=True) for side in sides]
    headers = 0 if name.endswith(MANIFEST) else 1
    empty = [f"no data rows: {side.root / name}" for side, text in zip(sides, texts)
             if not any(line.strip() for line in text[headers:])]
    if empty:
        return 0, {"file": name, "rows": None, "examples": empty}
    rows, keys = max(map(len, texts)), [list(text) for text in texts]
    if distance is not None:
        rows -= 1
        for side, key in zip(sides, keys):
            # An object() equals nothing else, so a wrong line differs even from the same wrong line.
            key[0] = "valid" if valid_track(key[0], side.written_as(name, distance)) else object()
    pairs = zip(zip_longest(*keys), zip_longest(*texts))
    differ = [(i, *lines) for i, ((x, y), lines) in enumerate(pairs, 1) if x != y]
    if not differ:
        return rows, None
    return rows, {"file": name, "rows": len(differ), "examples": [
        {"line": i, "reference": x and x.decode(errors="replace"), "candidate": y and y.decode(errors="replace")}
        for i, x, y in differ[:EXAMPLES]]}


def shared_files(side, sample, manifests):
    """Distances that lead to one and the same file, by its name or by a link."""
    seen, shared = {}, []
    for chrom, rows in manifests.items():
        for distance, name in rows:
            path = side.root / "cworld_insulation" / sample / name
            key = (path.stat().st_dev, path.stat().st_ino) if path.exists() else name
            if key in seen:
                shared.append(f"{chrom}: distances {seen[key]} and {distance} are the same file {name}")
            seen.setdefault(key, distance)
    return shared


def expected_companions(side, sample, manifests):
    """Files a backend writes beside the compared ones; which backend is told by the record."""
    names = set()
    for chrom, rows in manifests.items():
        prefix = f"cworld_insulation/{sample}/{sample}__{chrom}"
        if (side.root / (prefix + RECORD)).exists():
            names |= {prefix + RECORD, f"IS/{sample}/{sample}_IS{RECORD}"}
        else:
            names.add(prefix + ".log")
            names |= {f"cworld_insulation/{sample}/{name.removesuffix(BEDGRAPH)}{suffix}"
                      for _, name in rows for suffix in ("", ".boundaries", ".boundaries.bed")}
    return names


def compare_sample(reference, candidate, sample, merged, chroms, distances):
    """(files, rows, differences)"""
    files = rows = 0
    differences, bedgraphs, names, manifests = [], {}, set(), []

    def problem(name, *examples):
        differences.append({"file": name, "rows": None, "examples": list(examples)})
    for side in (reference, candidate):
        found, malformed = side.manifests(sample)
        manifests.append(found)
        folder = f"{side.root}/cworld_insulation/{sample}"
        if malformed:
            problem(folder, *(f"malformed manifest row: {row}" for row in malformed[:EXAMPLES]))
        if shared := shared_files(side, sample, found):
            problem(folder, *shared[:EXAMPLES])
        if not any(found.values()):
            problem(folder, "no manifest that names a bedGraph")
        if chroms is not None and sorted(found) != sorted(chroms):
            problem(folder, f"chromosomes {sorted(found)}, expected {sorted(chroms)}")
        for chrom, entries in found.items():
            if distances is not None and [distance for distance, _ in entries] != distances:
                problem(f"{folder}/{sample}__{chrom}{MANIFEST}",
                        f"distances {[distance for distance, _ in entries]}, expected {distances}")
            names.add(f"cworld_insulation/{sample}/{sample}__{chrom}{MANIFEST}")
            for distance, name in entries:
                bedgraphs.setdefault(f"cworld_insulation/{sample}/{name}", distance)
    names |= bedgraphs.keys()
    if merged:
        names.add(f"IS/{sample}/{sample}_IS.tsv")
    for name in sorted(names):
        count, difference = compare_file(reference, candidate, name, bedgraphs.get(name))
        files, rows = files + 1, rows + count
        if difference:
            differences.append(difference)
    for side, found in zip((reference, candidate), manifests):
        allowed = names | expected_companions(side, sample, found)
        for step in ("cworld_insulation", "IS") if merged else ("cworld_insulation",):
            for path in sorted((side.root / step / sample).glob("*")):
                name = str(path.relative_to(side.root))
                if name not in allowed:
                    problem(name, f"unexpected: {path}")
    return files, rows, differences


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference", required=True, type=Path, help="output folder of the reference backend")
    parser.add_argument("--candidate", required=True, type=Path)
    parser.add_argument("--samples", required=True, nargs="+")
    parser.add_argument("--chroms", nargs="+", help="the chromosomes that have to be there, no more and no fewer")
    parser.add_argument("--distances", nargs="+", help="the distances every manifest has to list, in this order")
    parser.add_argument("--reference-moved-from", metavar="FOLDER", help="the reference's bedGraphs were written in "
                        "this folder and moved afterwards; {distance} stands for the distance in bp")
    parser.add_argument("--without-merged", action="store_true", help="do not compare IS.tsv")
    parser.add_argument("--report", type=Path, help="also write the report here")
    args = parser.parse_args()
    sides = Side(args.reference, args.reference_moved_from), Side(args.candidate)
    files = rows = 0
    differences = []
    for sample in args.samples:
        found = compare_sample(*sides, sample, not args.without_merged, args.chroms, args.distances)
        files, rows, differences = files + found[0], rows + found[1], differences + found[2]
    report = {"identical": not differences, "reference": str(args.reference), "candidate": str(args.candidate),
              "samples": args.samples, "chroms": args.chroms, "distances": args.distances, "files_compared": files,
              "rows_compared": rows, "files_different": len({d["file"] for d in differences}),
              "rows_different": sum(d["rows"] or 0 for d in differences), "differences": differences}
    text = json.dumps(report, indent=1) + "\n"
    if args.report:
        args.report.write_text(text)
    sys.stdout.write(text)
    return 0 if report["identical"] else 1


if __name__ == "__main__":
    sys.exit(main())
