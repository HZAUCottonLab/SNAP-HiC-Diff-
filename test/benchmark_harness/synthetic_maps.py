"""Synthetic contact matrices with known domain borders, shared by the harness tests.

A module of its own: several test folders have a ``conftest``, so importing from that name depends on
which folder pytest collects first.
"""
import cooler
import numpy as np
import pandas as pd


def bin_table(sizes, resolution):
    return pd.concat([
        pd.DataFrame({"chrom": chrom, "start": np.arange(0, size, resolution)}).assign(
            end=lambda frame, size=size: np.minimum(frame["start"] + resolution, size))
        for chrom, size in sizes.items()
    ], ignore_index=True)


def write_cool(path, sizes, borders, *, seed, resolution=4000, gaps=(), max_bins=300, trans=0, depth=60.0):
    """Power-law cis map, doubled inside the domains between ``borders``; ``gaps`` have no contact."""
    rng = np.random.default_rng(seed)
    bins = bin_table(sizes, resolution)
    pixels, offset, spans = [], 0, {}
    for chrom, size in sizes.items():
        n = -(-size // resolution)
        spans[chrom] = (offset, n)
        domain = np.searchsorted(np.asarray(borders[chrom]) // resolution, np.arange(n), side="right")
        i = np.repeat(np.arange(n), max_bins)
        j = i + np.tile(np.arange(max_bins), n)
        i, j = i[j < n], j[j < n]
        mean = depth * (j - i + 1.0) ** -0.9 * np.where(domain[i] == domain[j], 2.0, 0.6)
        count = rng.poisson(mean)
        empty = np.zeros(n, bool)
        for name, start, end in gaps:
            if name == chrom:
                empty[start // resolution:-(-end // resolution)] = True
        count[empty[i] | empty[j]] = 0
        pixels.append(pd.DataFrame({"bin1_id": i + offset, "bin2_id": j + offset, "count": count}))
        offset += n
    if trans:
        (first, n1), (second, n2) = list(spans.values())[:2]
        cells = rng.choice(n1 * n2, trans, replace=False)
        pixels.append(pd.DataFrame({"bin1_id": first + cells // n2, "bin2_id": second + cells % n2, "count": 7}))
    table = pd.concat(pixels).query("count > 0").sort_values(["bin1_id", "bin2_id"])
    cooler.create_cooler(str(path), bins, table.reset_index(drop=True), ordered=True, dtypes={"count": "int32"})
    return str(path)


def balance(uri, **options):
    cooler.balance_cooler(cooler.Cooler(uri), store=True, cis_only=True, **{"mad_max": 0, "min_nnz": 5, **options})
    return uri


BORDERS = [300_000, 700_000, 1_200_000, 1_600_000, 2_100_000, 2_500_000, 2_900_000, 3_300_000, 3_700_000]
LOST = (1_600_000, 2_900_000)
SIZES = {"chr1": 4_000_000}
