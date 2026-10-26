#!/usr/bin/env python3
"""Choose the genomic loci the benchmark simulates on.

Geometry
--------
The benchmark wants 300 loci on chr1, each 1,048,576 bp -- one full Akita input
window. What a reviewer should not assume is that 300 such windows tile the
chromosome: 300 x 1,048,576 bp is 314.6 Mb, against 249 Mb of chr1. They cannot
tile. Any layout that keeps every locus in-bounds therefore has to let
neighbours overlap.

The invariant that matters downstream is COVERAGE, not tiling: consecutive
loci must leave no gap, so no part of chr1 falls outside the benchmark. With
``spacing = (chr1_len - start - length) // (n - 1)`` the loci run from
2,000,000 to 248,956,342 and neighbours overlap by 226,142 bp.

``spacing`` is measured start-to-start and is constant, so it is stored on every
row; the actual overlap follows from ``length - spacing``.
"""
import pandas as pd

CHR1_LEN = 248_956_422
DEFAULT_LENGTH = 1_048_576
DEFAULT_START = 2_000_000
DEFAULT_N = 300


def select_loci(n: int = DEFAULT_N, chrom: str = "chr1",
                length: int = DEFAULT_LENGTH, start: int = DEFAULT_START,
                chrom_len: int = CHR1_LEN) -> pd.DataFrame:
    """Return ``n`` evenly spaced, gap-free loci of ``length`` bp on ``chrom``.

    Parameters
    ----------
    n : int
        Number of loci. Must be positive.
    chrom : str
    length : int
        Locus length in bp; 1,048,576 is Akita's native input size.
    start : int
        Genomic start of the first locus.
    chrom_len : int
        Chromosome length the last locus must not run past.

    Returns
    -------
    DataFrame
        Columns ``locus_id, chrom, start, end, spacing``, ascending by start.
        ``locus_id`` is ``L00000``-style and matches the manifest naming the
        pipeline rules expect.
    """
    n = int(n)
    if n < 1:
        raise ValueError(f"n must be positive, got {n}")
    length = int(length)
    start = int(start)
    if length < 1:
        raise ValueError(f"length must be positive, got {length}")
    if start < 0:
        raise ValueError(f"start must be non-negative, got {start}")
    if start + length > chrom_len:
        raise ValueError(
            f"first locus [{start}, {start + length}) already runs past "
            f"{chrom} (length {chrom_len})"
        )

    if n == 1:
        spacing = 0
    else:
        # Spread the n starts over the span left between the first start and
        # the last position at which a full-length locus still fits.
        spacing = (chrom_len - start - length) // (n - 1)

    starts = start + spacing * pd.Series(range(n), dtype="int64")
    df = pd.DataFrame({
        "locus_id": [f"L{k:05d}" for k in range(n)],
        "chrom": chrom,
        "start": starts.astype("int64"),
        "end": (starts + length).astype("int64"),
        "spacing": pd.Series([spacing] * n, dtype="int64"),
    })
    if df["end"].max() > chrom_len:
        # Cannot happen with the formula above; kept so a future edit to the
        # spacing rule fails loudly here instead of at simulation time.
        raise ValueError(
            f"last locus ends at {int(df['end'].max())}, past {chrom} "
            f"(length {chrom_len})"
        )
    return df


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n-loci", type=int, default=DEFAULT_N)
    ap.add_argument("--chrom", default="chr1")
    ap.add_argument("--length", type=int, default=DEFAULT_LENGTH)
    ap.add_argument("--start", type=int, default=DEFAULT_START)
    ap.add_argument("--out", help="TSV path; default prints to stdout")
    args = ap.parse_args()

    loci = select_loci(n=args.n_loci, chrom=args.chrom,
                       length=args.length, start=args.start)
    if args.out:
        loci.to_csv(args.out, sep="\t", index=False)
    else:
        print(loci.to_string(index=False))
