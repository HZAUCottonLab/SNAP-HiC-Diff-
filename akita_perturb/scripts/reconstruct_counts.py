#!/usr/bin/env python3
"""Turn Akita's predicted log2(O/E) back into integer contact counts.

Akita is trained on observed/expected ratios, so its head does not emit contact
counts. The downstream Snakemake Hi-C rules, however, expect a count matrix:
cooler only stores counts, and hictk balance ice only balances counts. This
module bridges the two.

Reconstruction follows the definition of O/E for a symmetric count matrix C at
bin distance d = |i - j|:

    O/E(i, j) = C_ij / E_d          =>   C_ij = E_d * O/E(i, j)

with E_d modelled as the usual genomic-distance baseline E_d = C / d, C = 1e6
(a scale chosen so the largest counts stay far below the int64 limit and the
smallest ones still round to at least one contact). Hence

    count_ij = C * (1/d) * 2**log2OE_ij

The diagonal band d <= 1 is set to zero and excluded: Akita predicts from
d = 2 outward, and hictk balance masks those diagonals anyway
(--ignore-diags 2), so inventing values there would only distort ICE.

Rows whose every pixel rounds to zero get a single contact (count 1) to their
nearest in-band partner. ICE cannot balance a bin with an empty marginal, and
dropping the bin instead would silently change the matrix shape the rest of the
pipeline indexes by. One contact is the minimum that keeps the bin present; a
larger fill would fabricate a contact of realistic strength.
"""
import numpy as np

try:  # imported as akita_perturb.scripts.reconstruct_counts (tests, library use)
    from akita_perturb.scripts.write_cool import write_cool
except ImportError:  # executed as a script, with akita_perturb/scripts on sys.path
    from write_cool import write_cool

# Bins closer than this to the diagonal carry no prediction.
MIN_DISTANCE = 2

# 2**x is clipped to this range before the count is formed. The upper bound
# keeps C/d * 2**x below int64 max; the lower bound keeps the power finite for
# wildly negative predictions, where the count is zero either way.
_LOG2_MIN = -1022.0
_LOG2_MAX = 40.0


def reconstruct_counts(log2_oe, c=1e6):
    """Reconstruct a symmetric int64 count matrix from predicted log2(O/E).

    Parameters
    ----------
    log2_oe : (n, n) array
        Predicted log2(O/E) at 4 kb resolution. Non-finite pixels (positions
        the model did not score) are treated as "no contact" rather than as a
        number; an asymmetric matrix is symmetrised by averaging.
    c : float
        Scale of the distance baseline, ``C`` in ``count = C * (1/d) * 2**x``.

    Returns
    -------
    (n, n) int64
        Symmetric, non-negative, with the d <= 1 band zeroed. Every row holds
        at least one non-zero pixel.
    """
    x = np.asarray(log2_oe, dtype=np.float64)
    if x.ndim != 2 or x.shape[0] != x.shape[1]:
        raise ValueError(f"log2_oe must be square, got shape {x.shape}")
    n = x.shape[0]
    if n == 0:
        raise ValueError("log2_oe is empty")

    finite = np.isfinite(x)
    # Each pixel is scored if at least one triangle carries a prediction. When
    # both do, they are averaged: a disagreement means the two triangles were
    # filled by different code paths and neither side is authoritative.
    both = finite & finite.T
    one_sided = finite & ~both
    xs = np.where(both, 0.5 * (x + x.T), 0.0)
    xs = xs + np.where(one_sided, x, 0.0) + np.where(one_sided.T, x.T, 0.0)
    scored = finite | finite.T

    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n))).astype(np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        val = c * (1.0 / d) * np.power(2.0, np.clip(xs, _LOG2_MIN, _LOG2_MAX))

    off_band = d >= MIN_DISTANCE
    val = np.where(off_band & scored, val, 0.0)
    val = np.where(np.isfinite(val), val, 0.0)

    counts = np.rint(val)
    np.clip(counts, 0.0, float(np.iinfo(np.int64).max), out=counts)
    counts = counts.astype(np.int64)
    # The diagonal band is excluded by contract, not just by construction.
    counts[~off_band] = 0
    np.fill_diagonal(counts, 0)

    _repair_empty_rows(counts)
    return counts


def _repair_empty_rows(counts):
    """Backfill rows that are entirely zero, in place.

    ICE requires every bin to contribute at least one interaction; a zero row
    makes the balance weights undefined.

    The fill is a single contact (count 1), not a count borrowed from the rest
    of the matrix. Any larger value would be an invented contact of ordinary
    strength -- at this resolution the smallest real count is several thousand,
    so a "realistic" fill would look like genuine structure and would feed ICE a
    weight for a bin the model never scored. One contact keeps the bin present
    and the marginal negligible, which is the minimum the balancer needs.
    """
    n = counts.shape[0]
    empty = np.flatnonzero(counts.sum(axis=1) == 0)
    if empty.size == 0 or n < MIN_DISTANCE + 1:
        return

    for i in empty:
        # Nearest valid partner outside the excluded band. i + 2 is in range
        # unless i is one of the last two bins, where i - 2 is.
        j = i + MIN_DISTANCE if i + MIN_DISTANCE < n else i - MIN_DISTANCE
        counts[i, j] = 1
        counts[j, i] = 1


def _assert_no_empty_rows(counts):
    empty = np.flatnonzero(np.asarray(counts).sum(axis=1) == 0)
    if empty.size:
        raise ValueError(
            f"{empty.size} bin(s) have an all-zero row (first: {empty[0]}); "
            "ICE cannot balance such a matrix. Call reconstruct_counts() first, "
            "or repair the rows before writing."
        )


def write_counts_cool(counts, out_path, bin_size=4096, chrom="chr1",
                      chrom_offset=0):
    """Persist an integer count matrix as a .cool file.

    Counts are written as int64 because hictk load and hictk balance reject
    float counts by default; the file is stamped ``value_type="counts"`` so
    downstream rules know ICE still has to run.

    Returns the output path.
    """
    counts = np.asarray(counts)
    if counts.ndim != 2 or counts.shape[0] != counts.shape[1]:
        raise ValueError(f"counts must be square, got shape {counts.shape}")
    if counts.size and not np.issubdtype(counts.dtype, np.integer):
        raise ValueError(
            f"counts must be integer (hictk rejects floats), got {counts.dtype}"
        )
    if counts.size and (counts < 0).any():
        raise ValueError("counts must be non-negative")
    _assert_no_empty_rows(counts)

    return write_cool(
        counts.astype(np.int64, copy=False),
        chrom,
        chrom_offset,
        out_path,
        bin_size=bin_size,
        count_dtype=np.int64,
        value_type="counts",
        balanced="no",
    )


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cool", required=True, help="input log2(O/E) .cool")
    ap.add_argument("--out", required=True, help="output counts .cool")
    ap.add_argument("--bin-size", type=int, default=4096)
    args = ap.parse_args()

    import cooler

    cool = cooler.Cooler(args.cool)
    mat = cool.matrix(balance=False)[:]
    counts = reconstruct_counts(mat)
    out = write_counts_cool(counts, args.out, bin_size=args.bin_size)
    print(f"wrote {out}: {counts.shape[0]} bins, "
          f"sum={int(counts.sum())}, max={int(counts.max())}")
