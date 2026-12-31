#!/usr/bin/env python3
"""Run the reference insulation backend (real converter, real Perl) outside Snakemake, for comparisons.

  crop       cut a block of bins out of a balanced cooler, as a cooler of its own
  reference  converter, matrix2insulation.pl per distance (in parallel), manifest

The CWorld environment is found through CWORLD_PREFIX.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys

import cooler
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
CWORLD = REPO / "env/cworld-dekker"
RESOLUTION = 4000


def prefix():
    path = Path(os.environ["CWORLD_PREFIX"])
    if not (path / "bin/perl").exists():
        raise FileNotFoundError(f"no Perl in CWORLD_PREFIX={path}")
    return path


def environment():
    return {**os.environ, "PATH": f"{prefix()}/bin:/usr/bin:/bin", "PERL5LIB": str(CWORLD / "lib")}


def write_cool(path, chrom, rows, columns, values, weights, last_width=RESOLUTION):
    """A one-chromosome cooler with float counts; `rows <= columns`; NaN weights mask bins."""
    n = len(weights)
    starts = np.arange(n) * RESOLUTION
    ends = starts + RESOLUTION
    ends[-1] = starts[-1] + last_width
    bins = pd.DataFrame({"chrom": chrom, "start": starts, "end": ends, "weight": np.asarray(weights, float)})
    pixels = pd.DataFrame({"bin1_id": rows, "bin2_id": columns, "count": np.asarray(values, float)})
    pixels = pixels.sort_values(["bin1_id", "bin2_id"], ignore_index=True)
    cooler.create_cooler(str(path), bins, pixels, dtypes={"count": np.float64}, ordered=True)


def crop(source, chrom, first, count, target):
    """Bins `first .. first+count-1` of the source, moved to coordinate 0. The last bin keeps its width."""
    clr = cooler.Cooler(str(source))
    lo, hi = clr.extent(chrom)
    if first < 0:                                         # counted from the end of the chromosome
        first = hi - lo - count
    bins = clr.bins()[lo + first:lo + first + count]
    block = clr.matrix(balance=False, sparse=True)[lo + first:lo + first + count, lo + first:lo + first + count]
    upper = block.row <= block.col
    write_cool(target, chrom, block.row[upper], block.col[upper], block.data[upper], bins["weight"].to_numpy(),
               int(bins["end"].iloc[-1] - bins["start"].iloc[-1]))
    return first, int(bins["weight"].isna().sum())


def densest_mask(source, chrom, count):
    """First bin of the window with the most masked bins, ends of the chromosome excluded."""
    clr = cooler.Cooler(str(source))
    masked = clr.bins().fetch(chrom)["weight"].isna().to_numpy()
    total = np.concatenate([[0], np.cumsum(masked)])
    windows = total[count:] - total[:-count]
    return count + int(np.argmax(windows[count:-count]))


def run_distance(matrix, name, distance, divisor, folder):
    folder.mkdir(parents=True)
    script = CWORLD / "scripts/perl/matrix2insulation.pl"
    done = subprocess.run(["perl", "-I", str(CWORLD / "lib"), str(script), "--is", str(distance),
                           "--ids", str(distance // divisor), "-i", str(matrix), "-o", str(folder / name)],
                          env=environment(), capture_output=True, text=True, cwd=folder)
    (folder / "perl.log").write_text(done.stdout + done.stderr)
    found = list(folder.glob("*.insulation.bedGraph"))
    if done.returncode == 0 and len(found) != 1:
        raise RuntimeError(f"Perl succeeded but wrote {len(found)} bedGraphs in {folder}")
    return done.returncode, found[0] if done.returncode == 0 else None


def reference(cool, chrom, distances, work, name, divisor=2, jobs=4):
    """{distance: (exit code, bedGraph or None)} from the real converter and the real Perl."""
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    matrix = work / f"{name}.matrix.gz"
    subprocess.run([str(prefix() / "bin/python"), "-B", str(REPO / "scripts/convert_cool_to_cworld.py"),
                    "--cool", str(cool), "--chrom", chrom, "--out", str(matrix),
                    "--expected-bin-size", str(RESOLUTION)], env=environment(), check=True, capture_output=True)
    with ThreadPoolExecutor(jobs) as pool:                # the widest box takes longest, so it starts first
        waiting = {d: pool.submit(run_distance, matrix, name, d, divisor, work / f"d{d}")
                   for d in sorted(distances, reverse=True)}
        return {d: waiting[d].result() for d in distances}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    cut = sub.add_parser("crop")
    cut.add_argument("--region", choices=["start", "masked", "end"], required=True)
    cut.add_argument("--bins", type=int, default=3000)
    ref = sub.add_parser("reference")
    ref.add_argument("--sample", required=True)
    ref.add_argument("--distances", nargs="+", type=int, required=True)
    ref.add_argument("--work", type=Path, required=True)
    ref.add_argument("--jobs", type=int, default=4)
    for command in (cut, ref):
        command.add_argument("--cool", type=Path, required=True)
        command.add_argument("--chrom", required=True)
        command.add_argument("--out", type=Path, required=True, help="crop: cooler; reference: output root")
    args = parser.parse_args()
    if args.command == "crop":
        first = {"start": lambda: 0, "end": lambda: -1,
                 "masked": lambda: densest_mask(args.cool, args.chrom, args.bins)}[args.region]()
        args.out.parent.mkdir(parents=True, exist_ok=True)
        first, masked = crop(args.cool, args.chrom, first, args.bins, args.out)
        print(f"[INFO] {args.region}: bins {first}..{first + args.bins - 1}, {masked} masked")
        return 0
    name = f"{args.sample}__{args.chrom}"
    results = reference(args.cool, args.chrom, args.distances, args.work, name, jobs=args.jobs)
    failed = [d for d, (code, _) in results.items() if code]
    if failed:
        print(f"[ERROR] Perl failed for distances {failed}", file=sys.stderr)
        return 1
    folder = args.out / "cworld_insulation" / args.sample
    folder.mkdir(parents=True)
    rows = []
    for distance, (_, path) in results.items():
        os.replace(path, folder / path.name)
        rows.append(f"{distance}\t{path.name}\n")
    (folder / f"{name}.is_manifest.tsv").write_text("".join(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
