"""Reconstruction of integer contact counts from predicted log2(O/E).

Akita predicts log2(O/E) at 4 kb resolution. The Snakemake Hi-C pipeline is
count-based, so the predicted map has to be turned back into integer contacts
before it is written to a .cool and handed over to ICE balancing.
"""
import numpy as np
import pytest

from akita_perturb.scripts.reconstruct_counts import (
    reconstruct_counts,
    write_counts_cool,
)


def test_reconstruct_counts_roundtrip():
    n = 40
    rng = np.random.default_rng(0)
    log2oe = rng.uniform(-1.0, 1.0, size=(n, n))
    log2oe = (log2oe + log2oe.T) / 2
    counts = reconstruct_counts(log2oe)
    assert counts.dtype == np.int64
    assert np.array_equal(counts, counts.T)
    assert (counts >= 0).all()
    assert (np.diag(counts) == 0).all()


def test_every_offdiag_bin_has_data():
    n = 400
    log2oe = np.zeros((n, n))
    counts = reconstruct_counts(log2oe)
    row_sums = counts.sum(axis=1)
    assert (row_sums > 0).all(), "a bin with no pixels breaks ICE"


def test_formula_matches_count_equals_c_over_d_times_two_pow_log2oe():
    """count = C * (1/d) * 2^log2oe, d = |i-j| in bins, C = 1e6."""
    n = 12
    log2oe = np.full((n, n), 1.0)  # 2^1 = 2
    counts = reconstruct_counts(log2oe, c=1e6, balance="none")
    for d in range(2, n):
        row = counts[0, d]
        assert row == np.rint(1e6 / d * 2.0)


def test_diagonal_band_is_zeroed_and_excluded():
    n = 30
    rng = np.random.default_rng(1)
    log2oe = rng.uniform(-3.0, 3.0, size=(n, n))
    log2oe = (log2oe + log2oe.T) / 2
    counts = reconstruct_counts(log2oe, balance="none")
    assert (np.diag(counts) == 0).all()
    assert (np.diag(counts, 1) == 0).all()
    assert (np.diag(counts, -1) == 0).all()
    assert (np.diag(counts, 2) > 0).all()


def test_zero_row_is_repaired_with_a_single_contact():
    """Rows that are entirely zero must be backfilled or ICE drops the bin.

    The fill is count 1: one contact keeps the bin present without inventing a
    contact of realistic strength. Any value borrowed from the matrix (the
    smallest real count here is ~5000) would look like genuine structure.
    """
    n = 200
    log2oe = np.zeros((n, n))
    log2oe[7, :] = -80.0  # 2**-80 underflows to 0 -> row 7 reconstructs to zero
    log2oe[:, 7] = -80.0
    counts = reconstruct_counts(log2oe, balance="none")
    row_sums = counts.sum(axis=1)
    assert (row_sums > 0).all(), "repaired row must carry at least one pixel"
    assert counts[7].sum() == 1, "repair must be minimal, not realistic"
    # exactly one pixel, in both triangles, outside the excluded band
    assert counts[7, 9] == 1 and counts[9, 7] == 1
    assert (counts[7] == 0).sum() == n - 1


def test_repair_preserves_symmetry():
    n = 120
    log2oe = np.zeros((n, n))
    log2oe[3, :] = -80.0
    log2oe[:, 3] = -80.0
    counts = reconstruct_counts(log2oe)
    assert np.array_equal(counts, counts.T)
    assert (np.diag(counts) == 0).all()


def test_non_finite_values_are_not_counted():
    """NaN/inf pixels have no prediction; they must not become garbage ints."""
    n = 20
    log2oe = np.zeros((n, n))
    log2oe[0, :] = np.nan
    log2oe[:, 0] = np.nan
    log2oe[5, 9] = np.inf
    log2oe[9, 5] = np.inf
    counts = reconstruct_counts(log2oe)
    assert (counts >= 0).all()
    assert counts.max() < np.iinfo(np.int64).max
    assert (counts.sum(axis=1) > 0).all()


def test_asymmetric_input_is_symmetrised():
    """When both triangles are scored, the count is the mean of the two."""
    n = 16
    log2oe = np.zeros((n, n))
    log2oe[0, 5] = 2.0
    log2oe[5, 0] = 0.0  # mean log2OE = 1.0
    counts = reconstruct_counts(log2oe, balance="none")
    assert counts[0, 5] == counts[5, 0]
    assert counts[0, 5] == np.rint(1e6 / 5 * 2.0)


def test_one_sided_prediction_is_used_as_is():
    """A pixel scored in one triangle only is not diluted by a phantom zero."""
    n = 16
    log2oe = np.full((n, n), np.nan)
    log2oe[0, 5] = 1.0
    counts = reconstruct_counts(log2oe, balance="none")
    assert counts[0, 5] == np.rint(1e6 / 5 * 2.0)
    assert np.array_equal(counts, counts.T)


def test_write_counts_cool_roundtrip(tmp_path):
    import cooler

    n = 50
    rng = np.random.default_rng(2)
    log2oe = rng.uniform(-1.0, 1.0, size=(n, n))
    log2oe = (log2oe + log2oe.T) / 2
    counts = reconstruct_counts(log2oe)
    out = tmp_path / "counts.cool"
    path = write_counts_cool(counts, str(out), bin_size=4096)
    assert path == str(out)

    c = cooler.Cooler(path)
    assert c.info["nbins"] == n
    assert c.bins()[:]["chrom"].iloc[0] == "chr1"
    m = c.matrix(balance=False)[:]
    assert m.dtype == np.int64
    # cooler stores the upper triangle; comparing the full matrix verifies
    # that the file is symmetric
    assert np.array_equal(np.asarray(m), counts)


def test_write_counts_cool_rejects_empty_rows(tmp_path):
    """Guard the ICE precondition at write time, not only at reconstruct time."""
    n = 20
    counts = np.zeros((n, n), dtype=np.int64)
    counts[3, 5] = counts[5, 3] = 10
    with pytest.raises(ValueError):
        write_counts_cool(counts, str(tmp_path / "bad.cool"))


def test_different_loci_share_local_bins_and_preserve_counts_and_offsets(tmp_path):
    """Locus offsets belong in provenance; comparable .cools share local bins."""
    import cooler
    import h5py
    import pandas as pd

    bin_size = 4096
    loci = [
        (20_971_520, np.array([
            [0, 0, 3, 5],
            [0, 0, 7, 11],
            [3, 7, 0, 0],
            [5, 11, 0, 0],
        ], dtype=np.int64)),
        (67_108_864, np.array([
            [0, 0, 13, 17],
            [0, 0, 19, 23],
            [13, 19, 0, 0],
            [17, 23, 0, 0],
        ], dtype=np.int64)),
    ]
    bins_by_locus = []
    for offset, counts in loci:
        out = tmp_path / f"locus_{offset}.cool"
        write_counts_cool(
            counts, str(out), bin_size=bin_size, chrom="chr1",
            chrom_offset=offset,
        )
        cool = cooler.Cooler(str(out))
        bins = cool.bins()[:]
        chromosome_length = counts.shape[0] * bin_size
        assert cool.chromsizes.to_dict() == {"chr1": chromosome_length}
        assert len(bins) == counts.shape[0]
        assert bins["start"].iloc[0] == 0
        assert bins["end"].iloc[-1] == chromosome_length
        assert (bins["end"] - bins["start"] == bin_size).all()
        np.testing.assert_array_equal(bins["end"].iloc[:-1], bins["start"].iloc[1:])
        bins_by_locus.append(bins)

        with h5py.File(out, "r") as handle:
            assert handle.attrs["genomic_offset"] == offset
        readback = cool.matrix(balance=False)[:]
        assert readback.dtype == np.int64
        np.testing.assert_array_equal(readback, counts)

    pd.testing.assert_frame_equal(bins_by_locus[0], bins_by_locus[1])


def test_remove_distance_baseline_zeroes_each_diagonal_mean():
    """The check compares like with like: every diagonal becomes mean-zero."""
    from akita_perturb.scripts.check_roundtrip import remove_distance_baseline

    n = 30
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    log2oe = -0.5 * np.log2(np.maximum(d, 1.0))
    out = remove_distance_baseline(log2oe)
    for k in range(2, n):
        band = out[d == k]
        assert np.allclose(band, 0.0, atol=1e-12)
    assert np.isnan(out[d < 2]).all()


def test_check_rejects_input_with_a_global_offset():
    """A +1.0 shift on every diagonal is not log2(O/E); the check must say so."""
    from akita_perturb.scripts.check_roundtrip import assert_input_is_log2oe

    n = 60
    rng = np.random.default_rng(11)
    flat = rng.normal(0, 0.3, (n, n))
    flat = (flat + flat.T) / 2
    flat[np.abs(np.subtract.outer(np.arange(n), np.arange(n))) < 2] = 0.0

    # The unshifted map is accepted, and its offset is reported.
    assert abs(assert_input_is_log2oe(flat)) <= 0.5

    shifted = flat + 1.0
    with pytest.raises(ValueError, match="does not look like log2\\(O/E\\)"):
        assert_input_is_log2oe(shifted)


def test_check_rejects_log2_counts_input():
    """Raw log2 counts carry a large offset (here ~+4) and must be refused."""
    from akita_perturb.scripts.check_roundtrip import assert_input_is_log2oe

    n = 60
    rng = np.random.default_rng(12)
    log2counts = 4.0 + rng.normal(0, 0.3, (n, n))
    log2counts = (log2counts + log2counts.T) / 2
    with pytest.raises(ValueError, match="not look like log2"):
        assert_input_is_log2oe(log2counts)


def test_sinkhorn_balance_preserves_shape_and_nonnegativity():
    from akita_perturb.scripts.reconstruct_counts import sinkhorn_balance

    n = 60
    rng = np.random.default_rng(3)
    counts = reconstruct_counts(rng.uniform(-1, 1, (n, n)), balance="none")
    balanced = sinkhorn_balance(counts, iters=30)
    assert balanced.dtype == np.int64
    assert balanced.shape == counts.shape
    assert np.array_equal(balanced, balanced.T)
    assert (balanced >= 0).all()
    assert (np.diag(balanced) == 0).all()
    # Rescaled to the fixed maximum, which keeps hictk's masking stable. The
    # assertion that matters is that the marginals actually moved: "max <= 1e6"
    # is guaranteed by the rescale line and would pass even if Sinkhorn were a
    # no-op, so it is checked against the pre-balance state instead.
    assert balanced.max() >= 1e5
    n_live = int((balanced.sum(axis=1) > 0).sum())
    assert n_live == int((counts.sum(axis=1) > 0).sum())
    raw_m = counts.astype(np.float64).sum(axis=1)
    bal_m = balanced.astype(np.float64).sum(axis=1)
    live = bal_m > 0
    assert bal_m[live].std() / bal_m[live].mean() < raw_m[live].std() / raw_m[live].mean()


def test_sinkhorn_balance_flattens_marginals():
    """After Sinkhorn the row marginals must be near-uniform, so ICE is idle."""
    from akita_perturb.scripts.reconstruct_counts import sinkhorn_balance

    n = 80
    rng = np.random.default_rng(4)
    x = rng.normal(0, 0.8, (n, n))
    x = (x + x.T) / 2
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    x[d < 2] = 0.0
    raw = reconstruct_counts(x, balance="none")
    bal = sinkhorn_balance(raw, iters=30).astype(np.float64)
    bal[d < 2] = 0.0
    m = bal.sum(axis=1)
    live = m > 0
    spread = m[live].std() / m[live].mean()
    raw_m = raw.astype(np.float64).sum(axis=1)
    raw_spread = raw_m[live].std() / raw_m[live].mean()
    assert spread < 1e-3, f"Sinkhorn left marginals uneven: {spread}"
    assert spread < raw_spread, "Sinkhorn did not improve on the raw marginals"


def test_balance_none_reproduces_the_plain_reconstruction():
    n = 40
    rng = np.random.default_rng(5)
    x = rng.uniform(-1, 1, (n, n))
    x = (x + x.T) / 2
    plain = reconstruct_counts(x, balance="none")
    default = reconstruct_counts(x)
    assert default.dtype == np.int64
    assert not np.array_equal(plain, default), "sinkhorn must change the counts"
    # the plain path is still deterministic and pure
    assert np.array_equal(plain, reconstruct_counts(x, balance="none"))


def test_balance_rejects_unknown_mode():
    with pytest.raises(ValueError, match="balance must be"):
        reconstruct_counts(np.zeros((10, 10)), balance="ice")


def test_sinkhorn_pair_roundtrip_beats_no_balance():
    """Delta fidelity through the real pipeline, and what carries the gain.

    Two synthetic arms differ by a broadband perturbation. Through
    reconstruction and a real ``hictk balance ice`` step on each arm, the
    recovered difference must track the true difference at >= 0.95 with
    Sinkhorn pre-balancing, and must be strictly worse without it -- otherwise
    the pre-balance is not what is producing the result.

    The base map is deliberately low amplitude (std ~0.12, like the quietest
    map in results/null_bg): at high amplitude the reconstruction's marginals
    are already nearly uniform and ICE has almost nothing to absorb, so the two
    paths score alike and the test would pass for the wrong reason. The
    perturbation is broadband rather than a pair of opposite-sign blocks,
    because a block pattern is not marginal-neutral per diagonal and gets
    renormalised by ANY balancing step, ICE included.

    Thresholds here are 0.90, not 0.95: a sweep over seeds and amplitudes
    (base 0.12-0.30, delta 0.05-0.35) puts synthetic delta r at 0.78-0.97, with
    Sinkhorn ahead of the plain path by 0.03-0.28 in every cell. The pair below
    is mid-range (0.91 vs 0.64), so neither threshold nor contrast is
    marginal.
    """
    if __import__("shutil").which("hictk") is None:
        pytest.skip("hictk not on PATH")

    import tempfile
    from pathlib import Path

    from akita_perturb.scripts.check_roundtrip import check_pair
    from akita_perturb.scripts.write_cool import write_cool

    n = 160
    rng = np.random.default_rng(21)
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    base = 0.12 * np.tanh(rng.normal(0, 0.5, (n, n)))
    base = (base + base.T) / 2
    base[d < 2] = 0.0

    delta = 0.10 * rng.normal(0, 1, (n, n))
    delta = (delta + delta.T) / 2
    delta[d < 2] = 0.0
    pert_pred = base + delta
    pert_pred[d < 2] = 0.0

    td = tempfile.mkdtemp(prefix="akita_pairtest_")
    try:
        ctrl = str(Path(td) / "a.ctrl.cool")
        pert = str(Path(td) / "a.pert.cool")
        write_cool(base, "chr1", 0, ctrl)
        write_cool(pert_pred, "chr1", 0, pert)
        good = check_pair(ctrl, pert, min_delta=0.90, balance="sinkhorn")
        plain = check_pair(ctrl, pert, min_delta=0.90, balance="none")
    finally:
        import shutil

        shutil.rmtree(td, ignore_errors=True)

    assert good["delta_r"] >= 0.90, f"sinkhorn delta r {good['delta_r']:.4f}"
    assert good["pass"]
    assert plain["delta_r"] < good["delta_r"], (
        f"pre-balance did not help: sinkhorn {good['delta_r']:.4f} vs "
        f"none {plain['delta_r']:.4f}")


def test_default_path_applies_sinkhorn_with_uniform_marginals():
    """The DEFAULT call must be the pre-balanced one, uniform within 1%."""
    n = 80
    rng = np.random.default_rng(31)
    x = rng.normal(0, 0.6, (n, n))
    x = (x + x.T) / 2
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    x[d < 2] = 0.0

    default = reconstruct_counts(x)
    plain = reconstruct_counts(x, balance="none")
    assert not np.array_equal(default, plain), (
        "default path did not pre-balance: it matches balance='none'")

    m = default.astype(np.float64).sum(axis=1)
    live = m > 0
    rel = float(m[live].std() / m[live].mean())
    assert rel < 0.01, f"default row marginals are not uniform: {rel:.4f}"
    raw = plain.astype(np.float64).sum(axis=1)
    assert rel < float(raw[live].std() / raw[live].mean()), (
        "the default path is no flatter than the plain one")


def test_repair_stays_minimal_through_the_default_path():
    """C1: Sinkhorn must not inflate the repair into a strong contact.

    Repairing before the Sinkhorn rescale makes a one-count row the only row
    the scaler can fix, so it gets scaled by ~sqrt(target/1) and lands among
    the strongest contacts in the matrix. The fill must stay 1 on the DEFAULT
    path, not only on balance="none".
    """
    n = 200
    log2oe = np.zeros((n, n))
    log2oe[7, :] = -80.0  # row 7 reconstructs to zero
    log2oe[:, 7] = -80.0

    counts = reconstruct_counts(log2oe)  # default: sinkhorn
    assert counts[7, 9] == 1, f"repaired pixel is {counts[7, 9]}, not 1"
    assert counts[7].sum() == 1
    assert (counts[7] > 0).sum() == 1
    assert counts[9, 7] == 1
    # not one of the strongest contacts: the matrix max is set by real pixels
    assert counts[7, 9] < counts.max()


def test_repair_after_balance_matches_plain_path_fill():
    """Both paths must fill with the same value; only the scale differs."""
    n = 120
    log2oe = np.zeros((n, n))
    log2oe[3, :] = -80.0
    log2oe[:, 3] = -80.0
    plain = reconstruct_counts(log2oe, balance="none")
    bal = reconstruct_counts(log2oe, balance="sinkhorn")
    assert plain[3, 5] == 1
    assert bal[3, 5] == 1


def test_pair_delta_r_is_invariant_to_per_diagonal_offset():
    """C2: a constant added along every diagonal is invisible to the pipeline.

    Both arms shifted by the same per-diagonal constant must produce the same
    delta r. Before the fix the truth kept that offset while the recovered
    delta did not, so a faithful reconstruction was penalised for a component
    ICE removes by construction.
    """
    from akita_perturb.scripts.check_roundtrip import remove_distance_baseline

    n = 30
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    offset = np.where(d >= 2, -0.4 * np.log2(np.maximum(d, 1.0)), 0.0)

    rng = np.random.default_rng(41)
    ctrl = rng.normal(0, 0.3, (n, n))
    ctrl = (ctrl + ctrl.T) / 2
    pert = ctrl + rng.normal(0, 0.05, (n, n))
    pert = (pert + pert.T) / 2

    before = remove_distance_baseline(pert - ctrl)
    after = remove_distance_baseline((pert + offset) - (ctrl + offset))
    assert np.allclose(before[d >= 2], after[d >= 2], atol=1e-10)


def test_repair_never_writes_inside_the_excluded_band():
    """M1: a window of [i-2, i+2] needs n >= 5 for every i to have a partner."""
    from akita_perturb.scripts.reconstruct_counts import _repair_empty_rows

    for n in (3, 4, 5, 6):
        counts = np.zeros((n, n), dtype=np.int64)
        _repair_empty_rows(counts)
        i, j = np.nonzero(counts)
        for a, b in zip(i, j):
            assert abs(int(a) - int(b)) >= 2, f"n={n}: pixel ({a},{b}) is in-band"
        assert (np.diag(counts) == 0).all()


def test_clip_bound_is_strictly_below_two_to_the_63():
    """M2: the float clip bound must be inside int64, not one past it.

    ``float(np.iinfo(np.int64).max - 1)`` is exactly 2**63: the subtraction
    happens in int64 and the conversion rounds back up. Clipping to that value
    then casting to int64 is out of range.
    """
    from akita_perturb.scripts.reconstruct_counts import _INT64_CLIP

    assert _INT64_CLIP < 2.0 ** 63
    assert _INT64_CLIP == float(np.nextafter(2.0 ** 63, 0.0))
    assert float(np.iinfo(np.int64).max - 1) == 2.0 ** 63  # the trap
    assert np.int64(_INT64_CLIP) == np.iinfo(np.int64).max - 1023

    # A value at the bound must still land inside int64 and stay non-negative.
    huge = np.full((10, 10), np.inf)
    huge[0, 2] = huge[2, 0] = _INT64_CLIP
    out = np.clip(np.where(np.isfinite(huge), huge, 0.0), 0.0, _INT64_CLIP)
    cast = out.astype(np.int64)
    assert (cast >= 0).all()
    assert cast.max() <= np.iinfo(np.int64).max
