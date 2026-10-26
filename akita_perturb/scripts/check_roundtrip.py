#!/usr/bin/env python3
"""End-to-end regression check for the log2(O/E) -> counts -> ICE round trip.

The reconstruction in ``reconstruct_counts.py`` is only useful if the pipeline's
balancing step can undo it. This script closes the loop:

    1. read an Akita .cool (float log2(O/E)),
    2. reconstruct integer counts and write them as a counts .cool,
    3. balance that .cool with a real ``hictk balance ice`` run,
    4. turn the balanced counts back into log2(O/E) and correlate against the
       input.

The correlation is not expected to be 1. The predicted O/E is not actually
consistent with a distance-only baseline ``E_d = C / d``: real chromatin has
distance-dependent decay and the ICE weights absorb whatever the baseline gets
wrong. What the check asserts is that the information survives, i.e. that the
balanced matrix still recovers the structure of the input prediction.

The GATE is the detrended correlation (``pearson_detrended``), because the
recovered map is normalised per diagonal while the input is not. Comparing the
two raw would mostly measure how much distance decay the input happens to carry:
a map with a strong trend scores 0.41 raw but 0.78 detrended, a flat one 0.83
raw and 0.85 detrended, and only the detrended value is comparable across
inputs. ``pearson`` is still reported as a diagnostic.

    pearson_detrended < 0.85  -> the round trip destroys the signal; investigate.

Before any of that, the input is checked for actually being log2(O/E): a map
that is still log-linear in counts (or carries a global offset) is rejected
rather than silently producing a number.

Requires hictk on PATH (v2.2.0). ``hictk balance ice`` has no ``--threads``
option; the minimum-of-2-threads rule belongs to ``hictk load``, which this
script does not call. No thread flag is passed.
"""
import argparse
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import cooler
import h5py
import numpy as np

try:
    from akita_perturb.scripts.reconstruct_counts import (
        reconstruct_counts,
        write_counts_cool,
    )
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from reconstruct_counts import reconstruct_counts, write_counts_cool

# Pixels this close to the diagonal are excluded from the comparison: the
# reconstruction zeroes them and hictk balance masks them (--ignore-diags 2).
MIN_DISTANCE = 2

# A log2(O/E) map has no global offset: log2(1) = 0, so the median off-band
# value sits near zero. Observed medians for real Akita output span
# [-0.42, +0.04] over the pilot, background and null maps in results/, so 0.5
# accepts every one of them while rejecting a map that is really
# log2(counts*C) or that had a constant added.
#
# The check is deliberately on the whole map, not on each diagonal: real
# predictions do carry distance decay (per-diagonal means reach -0.67 in
# results/background/ctrl00.cool), which is a shape, not an offset. The
# detrended gate below is what makes that shape irrelevant.
MAX_INPUT_OFFSET = 0.5


def input_offset(log2oe, min_distance=MIN_DISTANCE):
    """Median off-band value, i.e. how far the map sits from log2(O/E) = 0."""
    x = np.asarray(log2oe, dtype=np.float64)
    n = x.shape[0]
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    vals = x[(d >= min_distance) & np.isfinite(x)]
    if vals.size == 0:
        raise ValueError("input has no finite off-band pixels")
    return float(np.median(vals))


def assert_input_is_log2oe(log2oe, tol=MAX_INPUT_OFFSET,
                           min_distance=MIN_DISTANCE):
    """Reject inputs that are not log2(O/E) before any number is produced.

    Without this the round trip happily returns a plausible-looking Pearson for
    a map that was never O/E to begin with -- for example raw log2 counts, whose
    offset is several units -- and a caller reads that as a pass.
    """
    offset = input_offset(log2oe, min_distance)
    if abs(offset) <= tol:
        return offset

    x = np.asarray(log2oe, dtype=np.float64)
    n = x.shape[0]
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    diag_means = np.array([
        np.nanmean(x[d == k]) for k in range(min_distance, n)
    ])
    raise ValueError(
        f"input does not look like log2(O/E): median off-band value is "
        f"{offset:+.3f}, outside +/-{tol}. Expected a map with no global "
        f"offset (log2(1) = 0). Per-diagonal means span "
        f"[{np.nanmin(diag_means):+.3f}, {np.nanmax(diag_means):+.3f}], so this "
        f"is a constant shift, not distance decay; a shifted map is probably "
        f"log2 counts or an unbalanced matrix. Convert it to O/E first."
    )


def _hictk():
    exe = shutil.which("hictk")
    if exe is None:
        raise RuntimeError(
            "hictk not found on PATH; add /share/home/xhhuang24/biosoft/miniconda3/bin"
        )
    return exe


def _run(cmd):
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"{' '.join(map(str, cmd))} failed ({proc.returncode})\n"
            f"stdout:\n{proc.stdout}\nstderr:\n{proc.stderr}"
        )
    return proc


def balance_ice(cool_path, weight_name="GW_ICE"):
    """Run hictk balance ice in place and return the weight vector."""
    exe = _hictk()
    _run([exe, "balance", "ice", "--mode", "gw", str(cool_path)])
    with h5py.File(cool_path, "r") as h:
        if "bins" not in h or weight_name not in h["bins"]:
            raise RuntimeError(
                f"hictk wrote no {weight_name} weights to {cool_path}; "
                f"bins keys: {list(h['bins'].keys()) if 'bins' in h else 'missing'}"
            )
        weights = np.asarray(h["bins"][weight_name][:], dtype=np.float64)
    return weights


def balanced_to_log2oe(counts, weights, min_distance=MIN_DISTANCE):
    """Balanced counts -> log2(O/E) using a per-diagonal observed/expected.

    The expected value of diagonal d is the mean balanced count on that
    diagonal. Using the per-diagonal mean (rather than a d-only or C/d
    baseline) is what makes the comparison two-sided: it asks whether the
    balanced matrix reproduces the relative pattern the prediction described,
    not whether the baseline constant was recovered.
    """
    balanced = np.asarray(counts, dtype=np.float64) * np.outer(weights, weights)
    n = balanced.shape[0]
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    log2oe = np.full((n, n), np.nan)
    for k in range(min_distance, n):
        band = d == k
        vals = balanced[band]
        good = np.isfinite(vals) & (vals > 0)
        if not good.any():
            continue
        expected = vals[good].mean()
        out = np.full(vals.shape, np.nan)
        out[good] = np.log2(vals[good] / expected)
        log2oe[band] = out
    return log2oe


def remove_distance_baseline(log2oe, min_distance=MIN_DISTANCE):
    """Subtract each diagonal's mean, i.e. re-express the map as O/E/E_d.

    ``balanced_to_log2oe`` normalises per diagonal, so the recovered map is
    mean-zero on every diagonal by construction. Comparing it directly against
    an input that still carries its distance decay would measure whether the
    decay was reproduced -- something the reconstruction never claims, because
    it uses ``E_d = C / d`` as a *scale*, and ICE is free to redistribute. Both
    sides are therefore reduced to the same quantity: the deviation of each
    pixel from its own diagonal's baseline.
    """
    out = np.asarray(log2oe, dtype=np.float64).copy()
    n = out.shape[0]
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    for k in range(min_distance, n):
        band = d == k
        vals = out[band]
        good = np.isfinite(vals)
        if good.any():
            out[band] = np.where(good, vals - vals[good].mean(), np.nan)
    out[d < min_distance] = np.nan
    return out


def pearson(a, b, mask):
    x = np.asarray(a, dtype=np.float64)[mask]
    y = np.asarray(b, dtype=np.float64)[mask]
    good = np.isfinite(x) & np.isfinite(y)
    x, y = x[good], y[good]
    if x.size < 3:
        raise RuntimeError(f"only {x.size} comparable pixels; cannot correlate")
    if x.std() == 0 or y.std() == 0:
        raise RuntimeError("one side is constant; Pearson is undefined")
    return float(np.corrcoef(x, y)[0, 1]), int(x.size)


def check(cool_path, min_pearson=0.85, keep=None, bin_size=4096,
          chrom=None, chrom_offset=None):
    """Run the full round trip and return a result dict.

    Raises ValueError if the input is not a log2(O/E) map; a map with a global
    offset is rejected before any correlation is computed.
    """
    cool = cooler.Cooler(str(cool_path))
    original = cool.matrix(balance=False)[:]
    if chrom is None:
        chrom = str(cool.chromnames[0])
    if chrom_offset is None:
        with h5py.File(cool_path, "r") as h:
            chrom_offset = int(h.attrs.get("genomic_offset", 0))

    offset = assert_input_is_log2oe(original)
    counts = reconstruct_counts(original)

    tmpdir = Path(tempfile.mkdtemp(prefix="akita_roundtrip_"))
    try:
        counts_path = tmpdir / "counts.cool"
        write_counts_cool(counts, str(counts_path), bin_size=bin_size,
                          chrom=chrom, chrom_offset=chrom_offset)
        weights = balance_ice(counts_path, weight_name="GW_ICE")
        balanced = cooler.Cooler(str(counts_path)).matrix(balance=False)[:]
        recovered = balanced_to_log2oe(balanced, weights)
        if keep:
            Path(keep).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(counts_path, keep)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    n = original.shape[0]
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    mask = (d >= MIN_DISTANCE) & np.isfinite(original) & np.isfinite(recovered)
    r, npix = pearson(original, recovered, mask)

    # The gate. With the distance baseline removed from both sides, the
    # correlation gets no credit for reproducing whatever decay the input
    # happens to carry, only for reproducing the per-bin pattern. The raw
    # correlation above is reported as a diagnostic: it is not comparable
    # between a flat prediction (0.83) and one with a strong trend (0.41) even
    # when both round trips are equally faithful.
    det_original = remove_distance_baseline(original)
    det_recovered = remove_distance_baseline(recovered)
    det_mask = (np.isfinite(det_original) & np.isfinite(det_recovered)
                & np.asarray(mask))
    r_det, npix_det = pearson(det_original, det_recovered, det_mask)

    return {
        "cool": str(cool_path),
        "nbins": int(n),
        "input_offset": offset,
        "n_pixels": npix,
        "pearson": r,
        "pearson_detrended": r_det,
        "n_pixels_detrended": npix_det,
        "min_pearson": min_pearson,
        "pass": bool(r_det >= min_pearson),
        "n_weights": int(np.isfinite(weights).sum()),
        "n_empty_weights": int((~np.isfinite(weights)).sum()),
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cool", required=True,
                    help="input float log2(O/E) .cool")
    ap.add_argument("--min-pearson", type=float, default=0.85,
                    help="detrended-correlation threshold (measured baseline "
                         "0.9209 on the pilot map)")
    ap.add_argument("--keep", default=None,
                    help="optional path to keep the reconstructed counts .cool")
    ap.add_argument("--bin-size", type=int, default=4096)
    ap.add_argument("--chrom", default=None)
    ap.add_argument("--chrom-offset", type=int, default=None)
    ap.add_argument("--json", default=None, help="write the result dict here")
    args = ap.parse_args(argv)

    result = check(args.cool, min_pearson=args.min_pearson, keep=args.keep,
                   bin_size=args.bin_size, chrom=args.chrom,
                   chrom_offset=args.chrom_offset)
    print(json.dumps(result, indent=2))
    if args.json:
        Path(args.json).write_text(json.dumps(result, indent=2) + "\n")
    if not result["pass"]:
        print(f"FAIL: pearson_detrended {result['pearson_detrended']:.4f} < "
              f"{result['min_pearson']:.2f} (raw pearson "
              f"{result['pearson']:.4f})", file=sys.stderr)
        return 1
    print(f"OK: pearson_detrended {result['pearson_detrended']:.4f} >= "
          f"{result['min_pearson']:.2f} over {result['n_pixels_detrended']} "
          f"pixels (raw pearson {result['pearson']:.4f})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
