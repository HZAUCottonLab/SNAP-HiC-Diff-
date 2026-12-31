"""Whole-chromosome multi-scale insulation arrays for the boundary-strength formula."""
import numpy as np
import pandas as pd

import boundary_strength_state as strength
from benchmark.adapters import base
from benchmark.contract import load_contract

RESOLUTION = 4000


def distances():
    return load_contract()["resolution_tracks"]["native_4kb"]["snap_is_distances_bp"]


def _n_bins(size):
    return -(-size // RESOLUTION)


def from_pipeline(path, chrom_sizes):
    """SNAP-HiC-Diff IS table (chrom, viewpoint, IS_distance, IS) as {chrom: (bins, scales)}."""
    table = pd.read_csv(path, sep="\t", usecols=["chrom", "viewpoint", "IS_distance", "IS"], dtype={"chrom": str})
    table = table[table["chrom"].isin(chrom_sizes)]
    if table.duplicated(["chrom", "viewpoint", "IS_distance"]).any() or (table["viewpoint"] % RESOLUTION).any():
        raise ValueError(f"{path} is not a {RESOLUTION} bp insulation table")
    missing = set(distances()) - set(table["IS_distance"])
    if missing:
        raise ValueError(f"{path} lacks the scales {sorted(missing)}")
    result = {}
    for chrom, size in chrom_sizes.items():
        values = np.full((_n_bins(size), len(distances())), np.nan)
        rows = table[table["chrom"].eq(chrom)]
        for column, distance in enumerate(distances()):
            scale = rows[rows["IS_distance"].eq(distance)]
            values[scale["viewpoint"].to_numpy(int) // RESOLUTION, column] = pd.to_numeric(scale["IS"], errors="coerce")
        values[~np.isfinite(values)] = np.nan
        result[chrom] = values
    return result


def from_cooltools(context, label):
    """The same array from cooltools insulation at the ten distances."""
    table = base.insulation(context, label, RESOLUTION, distances())
    columns = [f"log2_insulation_score_{distance}" for distance in distances()]
    result = {}
    for chrom, size in context.chrom_sizes.items():
        rows = table[table["chrom"].eq(chrom)]
        values = np.full((_n_bins(size), len(columns)), np.nan)
        values[rows["start"].to_numpy(int) // RESOLUTION] = rows[columns].to_numpy(float)
        values[~np.isfinite(values)] = np.nan
        result[chrom] = values
    return result


def evaluable_mask(values):
    """``boundary_strength_state.evaluable`` for every bin at once."""
    n, scales = values.shape
    finite = np.isfinite(values).sum(axis=1)
    total = np.concatenate([[0], np.cumsum(finite)])
    x = np.arange(strength.FLANK_FAR, n - strength.FLANK_FAR)
    result = np.zeros(n, dtype=bool)
    if not len(x):
        return result
    near, far = strength.FLANK_NEAR, strength.FLANK_FAR
    cells = (far - near + 1) * scales
    left = (total[x - near + 1] - total[x - far]) / cells
    right = (total[x + far + 1] - total[x + near]) / cells
    result[x] = ((finite[x] >= strength.MIN_SCALES) & (left >= strength.MIN_FLANK_FINITE)
                 & (right >= strength.MIN_FLANK_FINITE))
    return result


def evaluable_units(track_a, track_b):
    """4 kb bins where the direction rule has enough data in both samples."""
    return pd.concat([
        pd.DataFrame({"chrom": chrom,
                      "start": np.flatnonzero(evaluable_mask(track_a[chrom]) & evaluable_mask(track_b[chrom])) * RESOLUTION})
        for chrom in track_a], ignore_index=True)
