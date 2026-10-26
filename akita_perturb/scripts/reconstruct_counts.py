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


def reconstruct_counts(log2_oe, c=1e6, balance="sinkhorn", sinkhorn_iters=30):
    """Reconstruct a symmetric int64 count matrix from predicted log2(O/E).

    Parameters
    ----------
    log2_oe : (n, n) array
        Predicted log2(O/E) at 4 kb resolution. Non-finite pixels (positions
        the model did not score) are treated as "no contact" rather than as a
        number; an asymmetric matrix is symmetrised by averaging.
    c : float
        Scale of the distance baseline, ``C`` in ``count = C * (1/d) * 2**x``.
    balance : {"sinkhorn", "none"}
        "sinkhorn" (default) pre-balances the counts with
        :func:`sinkhorn_balance` before returning them, so that the ICE step
        downstream has almost nothing left to correct. That matters for
        differential work: ICE balances each arm of a pair independently, and
        independent weights absorb part of the perturbation, which degrades the
        control-vs-perturbed difference even when each arm looks fine on its
        own. "none" is the plain single-pass reconstruction, kept for
        comparison and for callers that want raw counts.
    sinkhorn_iters : int
        Sinkhorn iterations used when ``balance="sinkhorn"``.

    Returns
    -------
    (n, n) int64
        Symmetric, non-negative, with the d <= 1 band zeroed. Every row holds
        at least one non-zero pixel.
    """
    if balance not in ("sinkhorn", "none"):
        raise ValueError(f"balance must be 'sinkhorn' or 'none', got {balance!r}")
    x = np.asarray(log2_oe, dtype=np.float64)
    if x.ndim != 2 or x.shape[0] != x.shape[1]:
        raise ValueError(f"log2_oe must be square, got shape {x.shape}")
    n = x.shape[0]
    if n == 0:
        raise ValueError("log2_oe is empty")

    counts = _counts_from_log2oe(x, c)
    if balance == "sinkhorn":
        counts = sinkhorn_balance(counts, iters=sinkhorn_iters)
    return counts


def sinkhorn_balance(counts, iters=30, target_max=1e6):
    """Pre-balance counts with Sinkhorn scaling so ICE has nothing to correct.

    Repeatedly scales rows and then columns towards uniform marginals on the
    ``d >= MIN_DISTANCE`` band, which is exactly the band hictk balances
    (``--ignore-diags 2``). For a symmetric matrix the row and column scalings
    are the same vector, so the update is applied as ``D C D`` to keep the
    result symmetric rather than scaling rows and columns independently.

    The matrix is then rescaled so its largest count is ``target_max``, rounded
    to int64 and empty rows are repaired. Rescaling to a fixed maximum matters:
    hictk balance ice has a minimum count and a MAD-max filter, so a matrix
    whose scale drifts with the prediction would change which bins get masked.

    The scaling factors come out close to 1 (the reconstruction already has
    uniform marginals by construction), which is the point: the per-arm weights
    ICE then computes are near 1 as well, so they cannot absorb much of a
    perturbation.
    """
    m = np.asarray(counts, dtype=np.float64).copy()
    n = m.shape[0]
    off_band = np.abs(np.subtract.outer(np.arange(n), np.arange(n))) >= MIN_DISTANCE
    m = np.where(off_band & np.isfinite(m), m, 0.0)

    for _ in range(int(iters)):
        marginal = m.sum(axis=1)
        scale = np.where(marginal > 0, 1.0 / np.sqrt(np.maximum(marginal, 1e-300)), 1.0)
        m = m * np.outer(scale, scale)

    peak = float(m.max()) if m.size else 0.0
    if peak > 0:
        m = m * (float(target_max) / peak)

    out = np.rint(np.where(np.isfinite(m), m, 0.0))
    np.clip(out, 0.0, float(np.iinfo(np.int64).max), out=out)
    out = out.astype(np.int64)
    out[~off_band] = 0
    np.fill_diagonal(out, 0)
    _repair_empty_rows(out)
    return out


def _counts_from_log2oe(x, c):
    """One-pass ``count = C/d * 2**log2OE``. No I/O, no balancing."""
    n = x.shape[0]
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


def balanced_oe_gain(counts, log2_oe, bin_size=4096):
    """Measure how much of the input's O/E amplitude survives ICE.

    Writes ``counts`` to a temporary .cool, runs ``hictk balance ice`` on it,
    recovers log2(O/E) from the balanced matrix (per-diagonal expected, the
    same convention ``check_roundtrip`` uses) and fits

        log2(recovered) = gain * log2_oe

    per diagonal, on diagonal-centred values, pooling the diagonals.

    Returns ``(gain, n_pixels)``. A gain of 1 means the balancing step
    reproduced the predicted amplitude exactly; below 1 means ICE flattened
    part of it. The fit is on centred values because the recovered map is
    mean-zero on each diagonal by construction, while the input is not: an
    uncentred fit would be dominated by the distance trend rather than by the
    attenuation.
    """
    import tempfile
    from pathlib import Path

    import cooler

    counts = np.asarray(counts)
    n = counts.shape[0]
    with tempfile.TemporaryDirectory(prefix="akita_gain_") as td:
        path = str(Path(td) / "counts.cool")
        write_counts_cool(counts, path, bin_size=bin_size)
        weights = _hictk_balance_ice(path)
        balanced = cooler.Cooler(path).matrix(balance=False)[:]
    if not np.isfinite(weights).any():
        raise RuntimeError("ICE produced no finite weights; cannot measure gain")

    balanced = balanced.astype(np.float64) * np.outer(weights, weights)
    x = np.asarray(log2_oe, dtype=np.float64)
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    recovered = np.full((n, n), np.nan)
    for k in range(MIN_DISTANCE, n):
        band = d == k
        vals = balanced[band]
        good = np.isfinite(vals) & (vals > 0)
        if good.any():
            out = np.full(vals.shape, np.nan)
            out[good] = np.log2(vals[good] / vals[good].mean())
            recovered[band] = out
    return diagonal_gain(recovered, x)


def diagonal_gain(measured, reference, min_distance=MIN_DISTANCE):
    """Per-diagonal-centred fit of ``measured`` against ``reference``.

    Both maps are log2(O/E) on the same grid. Each diagonal is centred on its
    own mean before pooling, because a recovered log2(O/E) is mean-zero per
    diagonal by construction while the prediction is not; without centring the
    fit would follow the distance trend instead of the amplitude.

    Returns ``(gain, n_pixels)``. ``gain == 1`` means the amplitudes match.
    """
    y = np.asarray(measured, dtype=np.float64)
    x = np.asarray(reference, dtype=np.float64)
    if x.shape != y.shape or x.ndim != 2:
        raise ValueError(f"shape mismatch: {y.shape} vs {x.shape}")
    n = x.shape[0]
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))

    num = 0.0
    den = 0.0
    npx = 0
    for k in range(min_distance, n):
        band = (d == k) & np.isfinite(y) & np.isfinite(x)
        if band.sum() < 3:
            continue
        xc = x[band] - x[band].mean()
        yc = y[band] - y[band].mean()
        num += float(np.dot(xc, yc))
        den += float(np.dot(xc, xc))
        npx += int(band.sum())
    if den <= 0:
        raise RuntimeError("reference has no variance left to fit a gain against")
    return num / den, npx


def offband_std(log2_oe, min_distance=MIN_DISTANCE):
    """Standard deviation of the finite off-band pixels: the map's amplitude."""
    x = np.asarray(log2_oe, dtype=np.float64)
    n = x.shape[0]
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    vals = x[(d >= min_distance) & np.isfinite(x)]
    return float(vals.std()) if vals.size else float("nan")


def _hictk_balance_ice(path, weight_name="GW_ICE", mode="gw"):
    """Run ``hictk balance ice`` in place; return the weight vector."""
    import shutil
    import subprocess

    import h5py

    exe = shutil.which("hictk")
    if exe is None:
        raise RuntimeError(
            "hictk not found on PATH; balancing needs it "
            "(add /share/home/xhhuang24/biosoft/miniconda3/bin)"
        )
    # hictk balance ice has no --threads option in v2.2.0.
    proc = subprocess.run([exe, "balance", "ice", "--mode", mode, str(path)],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"hictk balance ice failed ({proc.returncode})\n"
                           f"{proc.stdout}\n{proc.stderr}")
    with h5py.File(path, "r") as h:
        if "bins" not in h or weight_name not in h["bins"]:
            raise RuntimeError(f"hictk wrote no {weight_name} weights")
        return np.asarray(h["bins"][weight_name][:], dtype=np.float64)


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
