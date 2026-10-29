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
import sys
import tempfile
from pathlib import Path

import cooler
import h5py
import numpy as np

try:
    from akita_perturb.scripts.write_cool import read_log2_cool
    from akita_perturb.scripts.reconstruct_counts import (
        _hictk_balance_ice,
        diagonal_gain,
        offband_std,
        reconstruct_counts,
        write_counts_cool,
    )
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from write_cool import read_log2_cool
    from reconstruct_counts import (
        _hictk_balance_ice,
        diagonal_gain,
        offband_std,
        reconstruct_counts,
        write_counts_cool,
    )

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

# Pairs between the gate and this value pass, but are called out explicitly so
# a near-miss never disappears into a green table.
WARN_DELTA = 0.90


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


def balance_ice(cool_path, weight_name="GW_ICE"):
    """Run hictk balance ice in place and return the weight vector.

    Delegates to the reconstruction module so the iteration in
    ``reconstruct_counts(balance_correct=...)`` and this check balance files
    through exactly the same call.
    """
    weights = _hictk_balance_ice(cool_path, weight_name=weight_name)
    if not np.isfinite(weights).any():
        raise RuntimeError(f"hictk wrote no finite {weight_name} weights "
                           f"to {cool_path}")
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
          chrom=None, chrom_offset=None, balance="sinkhorn"):
    """Run the full round trip and return a result dict.

    Raises ValueError if the input is not a log2(O/E) map; a map with a global
    offset is rejected before any correlation is computed.

    ``balance`` is forwarded to :func:`reconstruct_counts`: "sinkhorn"
    pre-balances before writing, "none" reproduces the plain reconstruction.

    The returned ``pass`` is ABSOLUTE fidelity and is a diagnostic only. Use
    :func:`check_pair` for the gate: what this benchmark measures is whether
    the difference between two arms survives, and a pair can pass here on both
    arms while the difference between them is destroyed.
    """
    cool = cooler.Cooler(str(cool_path))
    original = read_log2_cool(cool_path)
    if chrom is None:
        chrom = str(cool.chromnames[0])
    if chrom_offset is None:
        with h5py.File(cool_path, "r") as h:
            chrom_offset = int(h.attrs.get("genomic_offset", 0))

    offset = assert_input_is_log2oe(original)
    counts = reconstruct_counts(original, balance=balance)

    tmpdir = Path(tempfile.mkdtemp(prefix="akita_roundtrip_"))
    try:
        counts_path = tmpdir / "counts.cool"
        write_counts_cool(counts, str(counts_path), bin_size=bin_size,
                          chrom=chrom, chrom_offset=chrom_offset)
        if keep:
            # Before balancing: --keep promises the reconstructed COUNTS, and
            # balance_ice mutates the file in place (it adds bins/weight).
            Path(keep).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(counts_path, keep)
        weights = balance_ice(counts_path, weight_name="GW_ICE")
        balanced = cooler.Cooler(str(counts_path)).matrix(balance=False)[:]
        recovered = balanced_to_log2oe(balanced, weights)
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

    # O/E gain: 1 means the balanced matrix reproduces the input's amplitude.
    # Estimated on diagonal-centred values for the same reason the gate is
    # detrended: the recovered map is mean-zero per diagonal by construction.
    gain, _ = diagonal_gain(recovered, original)

    return {
        "cool": str(cool_path),
        "nbins": int(n),
        "input_offset": offset,
        "input_std": offband_std(original),
        "n_pixels": npix,
        "pearson": r,
        "pearson_detrended": r_det,
        "n_pixels_detrended": npix_det,
        # gain==1 <=> slope==ln2: how much of the input's O/E amplitude the
        # balanced matrix reproduces.
        "gain": gain,
        "slope": gain * float(np.log(2.0)),
        "min_pearson": min_pearson,
        "pass": bool(r_det >= min_pearson),
        "n_weights": int(np.isfinite(weights).sum()),
        "n_empty_weights": int((~np.isfinite(weights)).sum()),
    }


def _arm_through_pipeline(cool_path, balance="sinkhorn", bin_size=4096,
                          chrom=None, chrom_offset=None):
    """One arm: read prediction -> counts -> .cool -> ICE -> ln(O/E) maps.

    Returns ``(true_ln_oe, balanced_ln_oe, weights, info)`` where both maps are
    natural-log O/E over the distance-expected baseline, restricted to the
    off-band pixels. The balanced map goes through the real
    ``hictk balance ice``, so it carries whatever distortion the pipeline
    introduces.
    """
    cool = cooler.Cooler(str(cool_path))
    original = read_log2_cool(cool_path)
    if chrom is None:
        chrom = str(cool.chromnames[0])
    if chrom_offset is None:
        with h5py.File(cool_path, "r") as h:
            chrom_offset = int(h.attrs.get("genomic_offset", 0))

    assert_input_is_log2oe(original)
    # ``balance`` is normally a mode string; tests pass a callable so they can
    # sweep the pre-balancing without patching module state.
    if callable(balance):
        counts = balance(original)
    else:
        counts = reconstruct_counts(original, balance=balance)

    tmpdir = Path(tempfile.mkdtemp(prefix="akita_pair_"))
    try:
        counts_path = tmpdir / "counts.cool"
        write_counts_cool(counts, str(counts_path), bin_size=bin_size,
                          chrom=chrom, chrom_offset=chrom_offset)
        weights = balance_ice(counts_path, weight_name="GW_ICE")
        balanced = cooler.Cooler(str(counts_path)).matrix(balance=False)[:]
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    n = original.shape[0]
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    off_band = d >= MIN_DISTANCE

    def _ln_oe(mat):
        """ln(O/E) with the per-diagonal mean as expected value."""
        out = np.full((n, n), np.nan)
        m = np.asarray(mat, dtype=np.float64)
        for k in range(MIN_DISTANCE, n):
            band = d == k
            vals = m[band]
            good = np.isfinite(vals) & (vals > 0)
            if good.any():
                cur = np.full(vals.shape, np.nan)
                cur[good] = np.log(vals[good] / vals[good].mean())
                out[band] = cur
        return out

    balanced = balanced.astype(np.float64) * np.outer(weights, weights)
    # The truth is the prediction itself, in natural-log units: ln(2)*log2(O/E).
    # Working in ln and multiplying by ln(2) is exact and avoids 2**x overflow
    # on the strong negative predictions a null map contains.
    true_ln = np.where(off_band & np.isfinite(original),
                       float(np.log(2.0)) * original, np.nan)
    bal_ln = _ln_oe(balanced)
    return true_ln, bal_ln, weights, {"nbins": n, "counts": counts}


def check_pair(ctrl_cool, pert_cool, min_delta=0.85, balance="sinkhorn",
               bin_size=4096):
    """Measure whether the CONTROL-vs-PERTURBED difference survives the pipeline.

    This is the gate. Each arm is reconstructed and balanced independently, as
    the real pipeline does, so each arm gets its own ICE weights; whatever part
    of the perturbation those weights absorb is lost, and no per-arm
    correlation can see it.

    Reported:

      * ``delta_r``     -- Pearson of (balanced pert - balanced ctrl) against
        (true pert - true ctrl) in ln(O/E), i.e. whether the *change* survives;
      * ``amplitude``   -- std of the balanced delta over std of the true delta;
        how much the pipeline damps the effect. Damping is expected (ICE cannot
        fully preserve an arm difference), so this is reported, not gated;
      * per-arm absolute correlations, as diagnostics only.

    Raises ValueError if either arm is not a log2(O/E) map or the two arms do
    not share a bin grid.
    """
    t_ctrl, b_ctrl, w_ctrl, i_ctrl = _arm_through_pipeline(
        ctrl_cool, balance=balance, bin_size=bin_size)
    t_pert, b_pert, w_pert, i_pert = _arm_through_pipeline(
        pert_cool, balance=balance, bin_size=bin_size)
    if t_ctrl.shape != t_pert.shape:
        raise ValueError(f"arms have different bin grids: "
                         f"{t_ctrl.shape} vs {t_pert.shape}")

    delta_true = t_pert - t_ctrl
    delta_bal = b_pert - b_ctrl
    # The recovered maps are per-diagonal centred; the truth is not. Compare
    # like with like: a perturbation component that is constant along a
    # diagonal cannot be seen by the pipeline at all, so leaving it in the
    # truth would penalise a faithful reconstruction for missing something ICE
    # removes by construction.
    delta_true = remove_distance_baseline(delta_true)
    mask = np.isfinite(delta_true) & np.isfinite(delta_bal)
    npx = int(mask.sum())
    sd_true = float(delta_true[mask].std()) if npx else float("nan")
    sd_bal = float(delta_bal[mask].std()) if npx else float("nan")

    # A pair with no perturbation (the identity control) has a constant true
    # delta, so Pearson is undefined. That is not a pipeline failure and must
    # not abort a scan: report it as degenerate.
    if npx < 10 or not np.isfinite(sd_true) or sd_true == 0:
        return {
            "ctrl": str(ctrl_cool),
            "pert": str(pert_cool),
            "n_pixels": npx,
            "delta_r": float("nan"),
            "amplitude": float("nan"),
            "delta_std_true": sd_true,
            "delta_std_balanced": sd_bal,
            "abs_r_ctrl": float("nan"),
            "abs_r_pert": float("nan"),
            "min_delta": min_delta,
            "pass": False,
            "degenerate": True,
            "ice_weight_iqr_std": float("nan"),
            "ice_weight_iqr_pert": float("nan"),
        }

    r, _ = pearson(delta_true, delta_bal, mask)
    amplitude = sd_bal / sd_true

    def _abs_r(t, b):
        m = np.isfinite(t) & np.isfinite(b)
        return pearson(t, b, m)[0] if m.sum() >= 10 else float("nan")

    return {
        "ctrl": str(ctrl_cool),
        "pert": str(pert_cool),
        "n_pixels": int(npx),
        "delta_r": r,
        "amplitude": amplitude,
        "delta_std_true": sd_true,
        "delta_std_balanced": sd_bal,
        "abs_r_ctrl": _abs_r(t_ctrl, b_ctrl),
        "abs_r_pert": _abs_r(t_pert, b_pert),
        "min_delta": min_delta,
        "pass": bool(r >= min_delta),
        "degenerate": False,
        "ice_weight_iqr_std": float(np.subtract(*np.nanpercentile(
            w_ctrl[np.isfinite(w_ctrl)], [75, 25]))),
        "ice_weight_iqr_pert": float(np.subtract(*np.nanpercentile(
            w_pert[np.isfinite(w_pert)], [75, 25]))),
    }


def discover_pairs(root):
    """Find ``<name>.ctrl.cool`` / ``<name>.pert.cool`` siblings under ``root``."""
    root = Path(root)
    pairs = []
    for ctrl in sorted(root.rglob("*.ctrl.cool")):
        pert = ctrl.with_name(ctrl.name.replace(".ctrl.cool", ".pert.cool"))
        if pert.exists():
            pairs.append((ctrl, pert))
    return pairs


def scan(root, min_delta=0.85, balance="sinkhorn", bin_size=4096):
    """Round-trip every control/perturbed pair under ``root`` and apply the gate.

    The gate is DELTA fidelity: for every pair, ``check_pair`` must reach a
    Pearson of ``min_delta`` between the true (pert - ctrl) difference and the
    difference measured after reconstruction and independent ICE balancing of
    both arms. Absolute per-arm fidelity is computed and printed, but it is a
    diagnostic: it cannot see arm-level distortion, which is exactly what a
    differential benchmark has to survive.

    Returns ``(pair_rows, arm_rows, failures, warnings)``. ``warnings`` holds
    pairs between ``min_delta`` and :data:`WARN_DELTA`: they pass, but are
    called out so a near miss is never folded into a green table.
    """
    root = Path(root)
    pairs = discover_pairs(root)
    if not pairs:
        raise RuntimeError(f"no <name>.ctrl.cool / <name>.pert.cool pairs under {root}")

    pair_rows = []
    failures = []
    warnings = []
    seen = set()
    for ctrl, pert in pairs:
        seen.update({str(ctrl), str(pert)})
        try:
            r = check_pair(ctrl, pert, min_delta=min_delta, balance=balance,
                           bin_size=bin_size)
        except Exception as exc:  # one broken pair must not abort the scan
            pair_rows.append({"name": ctrl.name.replace(".ctrl.cool", ""),
                              "error": f"{type(exc).__name__}: {exc}"})
            failures.append(f"{ctrl.stem}: {type(exc).__name__}: {exc}")
            continue
        r["name"] = ctrl.name.replace(".ctrl.cool", "")
        pair_rows.append(r)
        if r.get("degenerate"):
            continue  # no perturbation to survive; reported, not a failure
        if not r["pass"]:
            failures.append(
                f"{r['name']}: delta r {r['delta_r']:.4f} < {min_delta} "
                f"(amplitude {r['amplitude']:.3f})")
        elif r["delta_r"] < WARN_DELTA:
            warnings.append(
                f"{r['name']}: delta r {r['delta_r']:.4f} is between "
                f"{min_delta} and {WARN_DELTA}")

    arm_rows = []
    for p in sorted(root.rglob("*.cool")):
        if str(p) in seen:
            continue
        try:
            a = check(p, balance=balance, bin_size=bin_size)
        except Exception as exc:
            arm_rows.append({"path": str(p), "error": f"{type(exc).__name__}: {exc}"})
            continue
        a["path"] = a.pop("cool")
        arm_rows.append(a)
    return pair_rows, arm_rows, failures, warnings


def _print_scan(pair_rows, arm_rows, failures, warnings, min_delta, balance):
    hdr = (f"{'pair':30s} {'delta_r':>8s} {'ampl':>6s} {'n':>7s} "
           f"{'abs ctrl':>9s} {'abs pert':>9s} {'wIQR':>6s} {'ok':>3s}")
    print(f"--scan over akita_perturb/results, balance={balance}")
    print(hdr)
    print("-" * len(hdr))
    for r in pair_rows:
        if "error" in r:
            print(f"{r['name']:30s} ERROR {r['error']}")
            continue
        if r.get("degenerate"):
            print(f"{r['name']:30s} {'--':>8s} {'--':>6s} {r['n_pixels']:7d} "
                  f"{'--':>9s} {'--':>9s} {'--':>6s}  . (no perturbation)")
            continue
        print(f"{r['name']:30s} {r['delta_r']:8.4f} {r['amplitude']:6.3f} "
              f"{r['n_pixels']:7d} {r['abs_r_ctrl']:9.4f} {r['abs_r_pert']:9.4f} "
              f"{r['ice_weight_iqr_std']:6.3f} {'  ' if r['pass'] else ' !'}")

    if arm_rows:
        print()
        print(f"{'unpaired arm':30s} {'std':>5s} {'raw':>6s} {'detrended':>9s} "
              f"{'gain':>6s}  (diagnostic)")
        print("-" * 74)
        for a in arm_rows:
            if "error" in a:
                print(f"{Path(a['path']).name:30s} ERROR {a['error']}")
                continue
            print(f"{Path(a['path']).name:30s} {a['input_std']:5.3f} "
                  f"{a['pearson']:6.4f} {a['pearson_detrended']:9.4f} "
                  f"{a['gain']:6.3f}")

    print()
    print(f"gate: delta r >= {min_delta} on every pair")
    if warnings:
        print(f"WARNING: {len(warnings)} pair(s) between {min_delta} and "
              f"{WARN_DELTA} -- passing, but with little margin:")
        for w in warnings:
            print(f"  - {w}")
    print("ampl = std(post-pipeline delta) / std(true delta): the damping ICE "
          "applies to the effect")
    print("abs ctrl / abs pert = per-arm absolute fidelity, diagnostic only")
    if failures:
        print(f"FAIL: {len(failures)} finding(s)")
        for f in failures:
            print(f"  - {f}")
    else:
        print("OK: every pair passes")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--cool", help="single map: absolute-fidelity diagnostic")
    src.add_argument("--pair", nargs=2, metavar=("CTRL_COOL", "PERT_COOL"),
                     help="measure the control-vs-perturbed difference through "
                          "the pipeline (this is the gate)")
    src.add_argument("--scan", nargs="?", const="akita_perturb/results",
                     default=None, metavar="ROOT",
                     help="every .ctrl/.pert pair under ROOT "
                          "(default akita_perturb/results)")
    ap.add_argument("--balance", choices=("sinkhorn", "none"),
                    default="sinkhorn",
                    help="pre-balance counts with Sinkhorn before writing")
    ap.add_argument("--min-delta", type=float, default=0.85,
                    help="delta-r threshold for --pair and --scan")
    ap.add_argument("--min-pearson", type=float, default=0.85,
                    help="absolute-fidelity threshold for --cool (diagnostic)")
    ap.add_argument("--keep", default=None,
                    help="optional path to keep the reconstructed counts .cool")
    ap.add_argument("--bin-size", type=int, default=4096)
    ap.add_argument("--chrom", default=None)
    ap.add_argument("--chrom-offset", type=int, default=None)
    ap.add_argument("--json", default=None, help="write the result dict here")
    args = ap.parse_args(argv)

    def _dump(obj):
        if args.json:
            Path(args.json).write_text(json.dumps(obj, indent=2) + "\n")

    if args.scan is not None:
        pair_rows, arm_rows, failures, warnings = scan(
            args.scan, min_delta=args.min_delta, balance=args.balance,
            bin_size=args.bin_size)
        _print_scan(pair_rows, arm_rows, failures, warnings, args.min_delta,
                    args.balance)
        _dump({"balance": args.balance, "pairs": pair_rows,
               "unpaired": arm_rows, "failures": failures,
               "warnings": warnings})
        return 1 if failures else 0

    if args.pair is not None:
        ctrl, pert = args.pair
        result = check_pair(ctrl, pert, min_delta=args.min_delta,
                            balance=args.balance, bin_size=args.bin_size)
        print(json.dumps(result, indent=2))
        _dump(result)
        if result.get("degenerate"):
            print(f"DEGENERATE: the two arms are identical, so there is no "
                  f"perturbed difference to measure "
                  f"(true delta std {result['delta_std_true']:.3g})",
                  file=sys.stderr)
            return 0
        if not result["pass"]:
            print(f"FAIL: delta r {result['delta_r']:.4f} < "
                  f"{result['min_delta']:.2f}", file=sys.stderr)
            return 1
        print(f"OK: delta r {result['delta_r']:.4f} >= "
              f"{result['min_delta']:.2f} over {result['n_pixels']} pixels "
              f"(amplitude {result['amplitude']:.3f})")
        return 0

    result = check(args.cool, min_pearson=args.min_pearson, keep=args.keep,
                   bin_size=args.bin_size, chrom=args.chrom,
                   chrom_offset=args.chrom_offset, balance=args.balance)
    print(json.dumps(result, indent=2))
    _dump(result)
    print(f"{'OK' if result['pass'] else 'BELOW'}: absolute pearson_detrended "
          f"{result['pearson_detrended']:.4f} vs {result['min_pearson']:.2f} "
          f"(diagnostic; the gate is --pair / --scan delta r)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
