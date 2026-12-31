#!/usr/bin/env python3
"""Ten CWorld insulation scores of one chromosome from the diagonal band of a balanced cooler.

The bedGraphs equal those of convert_cool_to_cworld.py + matrix2insulation.pl byte for byte, except for
the path in the track line. The rules, and what is deliberately not written, are in
docs/perf-accel/contract_is_v1.md. Every distance is computed and checked before a file is written.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import sys

import cooler
import numpy as np

from code_provenance import git_state
from cworld_is_backend import (CONTRACT, MANIFEST_SUFFIX, RECORD_SUFFIX, bedgraph_name, box_bins, check_output_root,
                               covered_files, delta_bins, manifest_text, sha256)

MAX_CELLS = 20000 * 20000              # CWorld refuses to store more
BLOCK_CELLS = 2 ** 20                  # box cells held at a time
LOG2 = math.log(2)


class InputError(ValueError):
    """Input the contract does not cover."""


class ReferenceWouldFail(ValueError):
    """matrix2insulation.pl exits with an error on this input, so this program does too."""


def track_line(stem):
    """`stem` is the output path without `.bedGraph`. The misspelling is CWorld's."""
    return (f"track type=bedGraph name='{stem}' description='{stem} - insutation score' "
            "maxHeightPixels=128:64:32 visibility=full autoScale=on color=0,0,0 altColor=100,100,100\n")


# ── input ────────────────────────────────────────────────────────────────────

def read_bins(clr, chrom, resolution):
    if clr.info["bin-size"] is None or int(clr.info["bin-size"]) != resolution:
        raise InputError(f"expected bins of {resolution} bp, found {clr.info['bin-size']}")
    if chrom not in clr.chromnames:
        raise InputError(f"chromosome {chrom} not found")
    if not re.fullmatch(r"[A-Za-z0-9_.]+", chrom) or chrom == "NA":
        raise InputError(f"unsupported chromosome name {chrom!r}")
    bins = clr.bins()[["start", "end"]].fetch(chrom)
    starts, ends = bins["start"].to_numpy(np.int64), bins["end"].to_numpy(np.int64)
    n = len(starts)
    if (not np.array_equal(starts, np.arange(n) * resolution) or (ends[:-1] != starts[:-1] + resolution).any()
            or not 0 < ends[-1] - starts[-1] <= resolution):
        raise InputError("bins are not of equal width")
    return starts, ends


def as_cworld_reads(value):
    """The number Perl computes with: written with "%.6g", read, written with "%.8f", read again."""
    return float("%.8f" % float("%.6g" % value))


def read_band(clr, chrom, width, block=1000):
    """band[i, k] is the value of cell (i, i + k) for 0 <= k <= width, before rounding; NaN and cells outside are 0."""
    lo, hi = clr.extent(chrom)
    n = hi - lo
    balanced = clr.matrix(balance=True)
    band = np.zeros((n, width + 1))
    for start in range(0, n, block):
        stop = min(start + block, n)
        right = min(stop + width, n)
        dense = balanced[lo + start:lo + stop, lo + start:lo + right].astype(np.float64)
        rows, offsets = np.ogrid[0:stop - start, 0:width + 1]
        columns = rows + offsets
        inside = columns < right - start
        band[start:stop] = np.where(inside, dense[rows, np.where(inside, columns, 0)], 0.0)
    band = np.nan_to_num(band, nan=0.0, posinf=np.inf, neginf=-np.inf)
    if not np.isfinite(band).all() or (band < 0).any():
        raise InputError("negative or infinite values near the diagonal")
    return band


def round_like_cworld(band):
    """Both text steps of the reference applied to every cell, in place; no negative zeros."""
    filled = band != 0
    band[~filled] = 0.0
    band[filled] = [as_cworld_reads(value) for value in band[filled].tolist()]
    return band


# ── CWorld's arithmetic ──────────────────────────────────────────────────────

def sequential_mean(values):
    """listStats: ascending order, one addition after another, division by the count."""
    ordered = np.sort(np.asarray(values, dtype=np.float64))
    return float(np.add.accumulate(ordered)[-1] / len(ordered))


def box_means(band, w):
    """Mean of the w x w box of every bin w .. N-w-1: rows y-w..y-1, columns y+1..y+w."""
    n, stride = band.shape
    above = np.arange(1, w + 1)[:, None]                                 # row y - above
    offset = above + np.arange(1, w + 1)[None, :]                        # column y + 1 .. y + w
    cells = (offset - above * stride).ravel()                            # relative to band[y, 0]
    flat = band.ravel()
    centers = np.arange(w, n - w, dtype=np.int64) * stride
    means = np.empty(len(centers))
    step = max(1, BLOCK_CELLS // len(cells))
    for first in range(0, len(centers), step):
        box = flat[centers[first:first + step, None] + cells]
        box.sort(axis=1)
        np.add.accumulate(box, axis=1, out=box)
        means[first:first + step] = box[:, -1] / len(cells)
    return means


def normalized(raw, n, w):
    """log2(raw / chromosome mean) for each of the n bins; NaN where CWorld prints NA."""
    mean = sequential_mean(raw)
    scores = np.full(n, np.nan)
    if mean != 0:
        scores[w:n - w] = [math.log(value / mean) / LOG2 if value != 0 else math.nan for value in raw.tolist()]
    if np.isnan(scores).all():
        raise ReferenceWouldFail("every score is NA")
    return scores


def side_means(scores, half, side):
    """Mean of (neighbour - self) over the `half` bins on one side, NaN if there is none."""
    n = len(scores)
    neighbours = np.full((n, half), np.nan)
    for step in range(1, min(half, n - 1) + 1):
        if side < 0:
            neighbours[step:, step - 1] = scores[:-step]
        else:
            neighbours[:-step, step - 1] = scores[step:]
    difference = np.sort(neighbours - scores[:, None], axis=1)           # NaN last
    count = (~np.isnan(difference)).sum(axis=1)
    total = np.add.accumulate(difference, axis=1)[np.arange(n), np.maximum(count, 1) - 1]
    return total / np.maximum(count, 1)


def require_boundary(scores, k):
    """detectInsulationBoundaries, reduced to the question whether it ends without an error."""
    half = math.ceil(k / 2)
    delta = (side_means(scores, half, -1) - side_means(scores, half, 1)).tolist()
    n, last = len(delta), 0
    strengths = directions = 0
    for y, value in enumerate(delta):
        if math.isnan(value):
            continue
        sign = (value > 0) - (value < 0)
        crossing = last != 0 and sign != last
        last = sign
        if not crossing:
            continue
        left = right = y                                                 # comparisons with NaN are false
        while left > 0 and delta[left - 1] >= delta[left]:
            left -= 1
        while right < n - 2 and delta[right + 1] <= delta[right]:
            right += 1
        if not delta[left] - delta[right] > 0:
            continue
        strengths += 1
        if delta[left] != 0 and delta[right] != 0:
            if abs(delta[left]) / abs(delta[right]) == 0:
                raise ReferenceWouldFail("logarithm of 0 in the boundary directionality")
            directions += 1
    if not strengths:
        raise ReferenceWouldFail("no boundary found")
    if not directions:
        raise ReferenceWouldFail("no boundary with a directionality found")


def check_sizes(n, distances, divisor, resolution):
    for distance in distances:
        w, k = box_bins(distance, resolution), delta_bins(distance, divisor, resolution)
        if w > n or k > n:
            raise ReferenceWouldFail(f"distance {distance}: box ({w}) or delta window ({k}) is wider than {n} bins")
    for distance in distances:
        w = box_bins(distance, resolution)
        if n <= 2 * w:
            raise ReferenceWouldFail(f"distance {distance}: no bin has a complete box ({n} bins, box {w})")
        if n * (4 * w + 3) > MAX_CELLS:
            raise InputError(f"distance {distance}: more cells than CWorld accepts")


def compute(cool, chrom, distances, divisor, resolution):
    """(number of bins, one entry per distance with its data rows); raises before returning anything partial."""
    clr = cooler.Cooler(str(cool))
    starts, ends = read_bins(clr, chrom, resolution)
    n = len(starts)
    check_sizes(n, distances, divisor, resolution)
    band = round_like_cworld(read_band(clr, chrom, 2 * max(box_bins(d, resolution) for d in distances)))
    left = [f"{chrom}\t{start}\t{end}\t" for start, end in zip(starts.tolist(), ends.tolist())]
    results = []
    for distance in distances:
        w, k = box_bins(distance, resolution), delta_bins(distance, divisor, resolution)
        try:
            scores = normalized(box_means(band, w), n, w)
            require_boundary(scores, k)
        except ReferenceWouldFail as error:
            raise ReferenceWouldFail(f"distance {distance}: {error}") from None
        rows = "".join(f"{text}NA\n" if score != score else f"{text}{score:.15g}\n"
                       for text, score in zip(left, scores.tolist()))
        results.append({"distance": distance, "w": w, "k": k, "rows": rows})
    return n, results


# ── output ───────────────────────────────────────────────────────────────────

def render(prefix, results, divisor, resolution):
    """[(name, bytes)] of the bedGraphs, track line included."""
    files = []
    for result in results:
        name = bedgraph_name(prefix.name, result["distance"], divisor, resolution)
        stem = f"{prefix}{name[len(prefix.name):-len('.bedGraph')]}"
        files.append((name, (track_line(stem) + result["rows"]).encode()))
    return files


def write(prefix, bedgraphs, record):
    """The record, then the bedGraphs, then the manifest, each complete on disk under a hidden name before.

    Results of an earlier run go first, the manifest before all others. So at every moment each visible file is named
    by a valid record, and a manifest stands only beside finished files: a run killed anywhere can be repeated.
    """
    folder = prefix.parent
    folder.mkdir(parents=True, exist_ok=True)
    described, manifest = (folder / (prefix.name + suffix) for suffix in (RECORD_SUFFIX, MANIFEST_SUFFIX))
    files = [(described.name, (json.dumps(record, indent=1) + "\n").encode()), *bedgraphs,
             (manifest.name, manifest_text(record["distances"]).encode())]
    temporary = [folder / f".{name}.tmp.{os.getpid()}" for name, _ in files]
    try:
        for path, (_, content) in zip(temporary, files):
            path.write_bytes(content)
        old = covered_files(described) if described.exists() else set()
        for path in [manifest, *sorted(old - {manifest, described})]:
            path.unlink(missing_ok=True)
        for path, (name, _) in zip(temporary, files):
            os.replace(path, folder / name)
    finally:
        for path in temporary:
            path.unlink(missing_ok=True)


def make_record(args, sample, n, results, bedgraphs):
    return {"backend": "banded", "contract": CONTRACT, "code": git_state(), "script_sha256": sha256(__file__),
            "cool": str(args.cool), "cool_sha256": sha256(args.cool), "sample": sample, "chrom": args.chrom, "bins": n,
            "resolution": args.expected_bin_size, "ids_divisor": args.ids_divisor,
            "distances": [{"distance": r["distance"], "w": r["w"], "k": r["k"], "file": name, "bytes": len(content),
                           "sha256": hashlib.sha256(content).hexdigest(),
                           "rows_sha256": hashlib.sha256(r["rows"].encode()).hexdigest()}
                          for r, (name, content) in zip(results, bedgraphs, strict=True)],
            "python": platform.python_version(), "numpy": np.__version__, "cooler": cooler.__version__,
            "machine": platform.machine()}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cool", required=True, type=Path)
    parser.add_argument("--chrom", required=True)
    parser.add_argument("--distances", required=True, nargs="+", type=int)
    parser.add_argument("--ids-divisor", required=True, type=int)
    parser.add_argument("--expected-bin-size", required=True, type=int)
    parser.add_argument("--prefix", required=True, help="output path up to and including SAMPLE__CHROM")
    parser.add_argument("--log", type=Path)
    args = parser.parse_args()

    def say(message, stream=sys.stdout):
        print(message, file=stream)
        if args.log:
            args.log.parent.mkdir(parents=True, exist_ok=True)
            with open(args.log, "a") as handle:
                handle.write(message + "\n")
    prefix = Path(args.prefix)
    try:
        sample, step = prefix.parent.name, prefix.parent.parent
        if step.name != "cworld_insulation" or prefix.name != f"{sample}__{args.chrom}":
            raise InputError(f"--prefix has to be ROOT/cworld_insulation/SAMPLE/SAMPLE__{args.chrom}, got {prefix}")
        check_output_root(step.parent, "banded", sample)
        n, results = compute(args.cool, args.chrom, args.distances, args.ids_divisor, args.expected_bin_size)
        bedgraphs = render(prefix, results, args.ids_divisor, args.expected_bin_size)
        write(prefix, bedgraphs, make_record(args, sample, n, results, bedgraphs))
    except ValueError as error:
        say(f"[ERROR] compute_is_banded {args.cool} {args.chrom}: {error}", sys.stderr)
        return 1
    say(f"[INFO] compute_is_banded {args.chrom}: {n} bins, {len(results)} distances written to {prefix}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
