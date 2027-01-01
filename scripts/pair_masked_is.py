#!/usr/bin/env python3
"""Insulation (IS) of a pair of balanced coolers on the 4 kb grid, with an explicit rule for bins that ICE rejected.

    legacy_zero_nan       a rejected bin counts as 0, as in convert_cool_to_cworld.py; v2, v3 and v3.1 use this
    single_na             a rejected bin of the sample itself is missing; diagnostic arm M1 only
    bilateral_valid_mask  a bin that either sample rejected is missing in BOTH; caller v3.2 requires this

The diamond is the one of matrix2insulation.pl (cworld-dekker): for a half width of w bins, rows y-w..y-1 and columns
y+1..y+w, for viewpoints y in [w, n-w). In the two masked modes

    valid pixel    finite weight > 0 of its row bin and of its column bin; a valid pixel without contacts is a true 0
    mean           over the valid pixels: a masked pixel is in neither the numerator nor the denominator
    viewpoint      its own bin is valid, and at least half of the w * w pixels are valid
    IS             log2(mean / chromosome mean), where the chromosome mean runs over the viewpoints that are kept;
                   a mean of 0 has no logarithm, so that viewpoint is missing

In bilateral_valid_mask a viewpoint is kept in both samples or in neither, so both means run over the same pixels and
both chromosome means over the same viewpoints. Nothing is smoothed, and coordinates are never closed up over a gap.

Every table has a sidecar <table>.mask.json with the mode, the rules, the pair, the side, the sample, the chromosomes, the
matrices and the SHA-256 of the table. A reader names all of them itself (require_pair); a missing or another value is an
error. The mode is also a part of the file name, so a masked table never takes the place of a legacy one.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

RESOLUTION = 4_000
SCALES = (32_000, 60_000, 92_000, 120_000, 152_000, 180_000, 212_000, 240_000, 272_000, 300_000)
LEGACY, SINGLE, JOINT = "legacy_zero_nan", "single_na", "bilateral_valid_mask"
MODES = (LEGACY, SINGLE, JOINT)
MIN_VALID_SHARE = 0.5
SCHEMA = "pair_masked_is/2"
FIELDS = ("schema", "mask_mode", "rules", "pair", "side", "sample", "chroms", "cool_sha256", "table_sha256")       # all needed


def half_width(scale_bp):
    """Bins per side of the diamond, as matrix2insulation.pl rounds them."""
    return -(-scale_bp // RESOLUTION)


REACH = 2 * half_width(SCALES[-1])          # the widest distance inside any diamond


# ── arrays ───────────────────────────────────────────────────────────────────

def valid_bins(weight):
    weight = np.asarray(weight, dtype=float)
    return np.isfinite(weight) & (weight > 0)


def band_from_pixels(row, col, value, n, reach=REACH):
    """band[i, k] is the contact of bins i and i + k, k = 0..reach. A pixel that is not finite is 0 here."""
    distance = col - row
    near = (distance >= 0) & (distance <= reach)
    band = np.zeros((n, reach + 1))
    band[row[near], distance[near]] = np.nan_to_num(value[near], nan=0.0)
    return band


def diamond_sums(band, widths):
    """Sum of rows y-w..y-1, columns y+1..y+w per viewpoint and width; NaN where the diamond leaves the chromosome."""
    n = len(band)
    along = np.cumsum(band, axis=1)
    result = np.full((n, len(widths)), np.nan)
    for number, w in enumerate(widths):
        y = np.arange(w, n - w)
        if len(y):
            result[y, number] = sum(along[y - a, a + w] - along[y - a, a] for a in range(1, w + 1))
    return result


def valid_pixels(valid, widths):
    """Valid pixels of every diamond. Validity belongs to bins, so the count is (valid rows) x (valid columns)."""
    n, count = len(valid), np.concatenate([[0], np.cumsum(valid)])
    result = np.zeros((n, len(widths)))
    for number, w in enumerate(widths):
        y = np.arange(w, n - w)
        result[y, number] = (count[y] - count[y - w]) * (count[y + w + 1] - count[y + 1])
    return result


def masked_means(band, valid, widths):
    """Mean over the valid pixels of each diamond, NaN where the viewpoint is not admitted."""
    clean = band * valid[:, None]
    for k in range(min(band.shape[1], len(valid))):          # a scaffold can be shorter than the band
        clean[:len(valid) - k, k] *= valid[k:]
    pixels = valid_pixels(valid, widths)
    admitted = valid[:, None] & (pixels >= MIN_VALID_SHARE * np.square(widths)) & (pixels > 0)
    sums = diamond_sums(clean, widths)
    return np.divide(sums, pixels, out=np.full(pixels.shape, np.nan), where=admitted & np.isfinite(sums))


def _normalised(means, kept):
    """log2(mean / mean over the kept viewpoints) per scale; a mean of 0 is missing."""
    result = np.full(means.shape, np.nan)
    for column in range(means.shape[1]):
        own = means[kept[:, column], column]
        level = own.mean() if len(own) else 0.0
        use = kept[:, column] & (np.nan_to_num(means[:, column]) > 0)
        if level > 0:
            result[use, column] = np.log2(means[use, column] / level)
    return result


def insulation_pair(bands, weights, mode, scales=SCALES):
    """(IS of A, IS of B), each (bins, scales), from the bands of band_from_pixels and the ICE weights."""
    if mode not in MODES:
        raise ValueError(f"mask mode must be one of {', '.join(MODES)}")
    if len({len(part) for part in (*bands, *weights)}) != 1:
        raise ValueError("the two samples differ in their number of bins")
    widths = np.array([half_width(scale) for scale in scales])
    if mode == LEGACY:
        means = [diamond_sums(band, widths) / np.square(widths) for band in bands]
        return tuple(_normalised(mean, np.isfinite(mean)) for mean in means)
    valid = [valid_bins(weight) for weight in weights]
    if mode == JOINT:
        valid = [valid[0] & valid[1]] * 2
    means = [masked_means(band, own, widths) for band, own in zip(bands, valid)]
    kept = [np.nan_to_num(mean) > 0 for mean in means]
    if mode == JOINT:
        kept = [kept[0] & kept[1]] * 2
    return tuple(_normalised(mean, own) for mean, own in zip(means, kept))


# ── files ────────────────────────────────────────────────────────────────────

def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for part in iter(lambda: handle.read(1 << 20), b""):
            digest.update(part)
    return digest.hexdigest()


def read_chromosome(path, chrom):
    """(band, weight, chromosome length) of one balanced cooler."""
    import cooler
    clr = cooler.Cooler(str(path))
    if clr.binsize != RESOLUTION:
        raise ValueError(f"{path} has bins of {clr.binsize} bp, {RESOLUTION} needed")
    weight = clr.bins().fetch(chrom)["weight"].to_numpy(dtype=float)
    pixels = clr.matrix(balance=False, sparse=True).fetch(chrom).tocoo()
    near = (pixels.col >= pixels.row) & (pixels.col - pixels.row <= REACH)
    row, col = pixels.row[near], pixels.col[near]
    return band_from_pixels(row, col, pixels.data[near] * weight[row] * weight[col], len(weight)), weight, int(clr.chromsizes[chrom])


def chromosome_files(paths):
    """{chromosome: cooler}; each chromosome must come from exactly one file."""
    import cooler
    found = {}
    for path in paths:
        for chrom in cooler.Cooler(str(path)).chromnames:
            if chrom in found:
                raise ValueError(f"{chrom} is in {found[chrom]} and in {path}")
            found[chrom] = str(path)
    return found


def _table(values, chrom, length, scales=SCALES):
    """Rows of the pipeline's IS table. The incomplete last bin has none, as in the Meltron converter."""
    n = length // RESOLUTION
    return pd.DataFrame({"chrom": chrom, "viewpoint": np.repeat(np.arange(n) * RESOLUTION, len(scales)),
                         "IS_distance": np.tile(scales, n), "IS": values[:n].ravel()})


def _chromosome_job(job):
    chrom, path_a, path_b, mode = job
    (band_a, weight_a, length), (band_b, weight_b, other) = read_chromosome(path_a, chrom), read_chromosome(path_b, chrom)
    if length != other:
        raise ValueError(f"{chrom} has {length} bp in {path_a} and {other} bp in {path_b}")
    return [_table(values, chrom, length) for values in insulation_pair((band_a, band_b), (weight_a, weight_b), mode)]


def rules():
    return {"resolution_bp": RESOLUTION, "scales_bp": list(SCALES), "min_valid_share": MIN_VALID_SHARE, "smoothing": None}


def sidecar(table):
    return Path(f"{table}.mask.json")


def table_path(folder, sample, pair, mode):
    return Path(folder) / f"{sample}.{pair}.{mode}_IS.tsv"


def write_pair(cools_a, cools_b, samples, pair, folder, mode, workers=1):
    """Both IS tables of one pair with their sidecars; returns the two paths."""
    from concurrent.futures import ProcessPoolExecutor
    targets = [table_path(folder, sample, pair, mode) for sample in samples]
    if len(set(targets)) != 2 or any(path.exists() for path in targets):
        raise ValueError(f"the tables exist already, or both samples have one name: {targets}")
    files = [chromosome_files(paths) for paths in (cools_a, cools_b)]
    if set(files[0]) != set(files[1]):
        raise ValueError("the two samples differ in their chromosomes")
    jobs = [(chrom, files[0][chrom], files[1][chrom], mode) for chrom in files[0]]
    with ProcessPoolExecutor(workers) as pool:
        parts = list(pool.map(_chromosome_job, jobs))
        unique = [sorted({str(path) for path in paths}) for paths in (cools_a, cools_b)]
        hashes = [sorted(set(pool.map(sha256, paths))) for paths in unique]
    Path(folder).mkdir(parents=True, exist_ok=True)
    for number, target in enumerate(targets):
        partial = target.with_name(f".{target.name}.part")
        pd.concat([part[number] for part in parts], ignore_index=True).to_csv(partial, sep="\t", index=False)
        record = {"schema": SCHEMA, "mask_mode": mode, "rules": rules(), "pair": pair, "side": "ab"[number],
                  "sample": samples[number], "chroms": list(files[0]), "cool_sha256": {"a": hashes[0], "b": hashes[1]}, "table_sha256": sha256(partial)}
        sidecar(target).write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
        partial.rename(target)
    return targets


def read_record(table, *, mode, pair, side, sample, chroms):
    """The sidecar of one table, after every field was compared with what the reader expects. Nothing has a default."""
    path = sidecar(table)
    if not path.is_file():
        raise ValueError(f"ERROR[IS_MASK] {table} has no {path.name}; its mask mode, pair and sample are unknown")
    record = json.loads(path.read_text())
    absent = [name for name in FIELDS if not record.get(name)]
    if absent:
        raise ValueError(f"ERROR[IS_MASK] {path} does not state {', '.join(absent)}")
    expected = {"schema": SCHEMA, "mask_mode": mode, "rules": rules(), "pair": pair, "side": side, "sample": sample}
    unset = [name for name, value in expected.items() if not value] + ([] if chroms else ["chroms"])
    if unset:
        raise ValueError(f"ERROR[IS_MASK] {table}: the reader has to say which {', '.join(unset)} it needs")
    wrong = [f"{name} {record[name]}, {value} needed" for name, value in expected.items() if record[name] != value]
    held, needed = list(record["chroms"]), set(chroms)
    wrong += [f"{text} {', '.join(names)}" for text, names in (
        ("no chromosome", sorted(needed - set(held))), ("unexpected chromosome", sorted(set(held) - needed)),
        ("repeated chromosome", sorted({chrom for chrom in held if held.count(chrom) > 1}))) if names]
    if wrong:
        raise ValueError(f"ERROR[IS_MASK] {table}: {'; '.join(wrong)}")
    if record["table_sha256"] != sha256(table):
        raise ValueError(f"ERROR[IS_MASK] {table} was changed after it was written")
    return record


def require_pair(is_a, is_b, cools, *, mode, pair, samples, chroms):
    """Refuse two IS tables that are not sides a and b of this pair in this mode; returns what was checked.

    ``cools`` are the matrices (of A, of B) of the reader. They are hashed here: two sidecars that agree with each other
    prove nothing about the matrices.
    """
    if len(samples or ()) != 2:
        raise ValueError("ERROR[IS_MASK] the two samples of the pair have to be named, A first")
    records = [read_record(table, mode=mode, pair=pair, side=side, sample=sample, chroms=chroms)
               for table, side, sample in zip((is_a, is_b), "ab", samples)]
    found = {side: sorted({sha256(path) for path in paths}) for side, paths in zip("ab", cools, strict=True)}
    if not all(found.values()) or any(record["cool_sha256"] != found for record in records):
        raise ValueError(f"ERROR[IS_MASK] the tables of {pair} were not written together from the matrices of this query")
    if records[0]["chroms"] != records[1]["chroms"]:
        raise ValueError(f"ERROR[IS_MASK] the tables of {pair} hold different chromosomes")
    return {"mask_mode": mode, "pair": pair, "samples": list(samples), "chroms": records[0]["chroms"], "rules": records[0]["rules"],
            "table_sha256": [record["table_sha256"] for record in records]}


def require_joint(is_a, is_b, cools_a, cools_b, *, pair, samples, chroms):
    """require_pair for caller v3.2: bilateral_valid_mask, and exactly these matrices."""
    return require_pair(is_a, is_b, (cools_a, cools_b), mode=JOINT, pair=pair, samples=samples, chroms=chroms)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cool-a", required=True, nargs="+", help="balanced 4 kb coolers of sample A")
    parser.add_argument("--cool-b", required=True, nargs="+")
    parser.add_argument("--samples", required=True, nargs=2)
    parser.add_argument("--pair", required=True, help="name of the pair, a part of both file names")
    parser.add_argument("--mask-mode", required=True, choices=MODES)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args(argv)
    for path in write_pair(args.cool_a, args.cool_b, args.samples, args.pair, args.out_dir, args.mask_mode, args.workers):
        print(path)


if __name__ == "__main__":
    main()
