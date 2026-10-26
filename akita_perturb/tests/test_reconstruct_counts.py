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
    counts = reconstruct_counts(log2oe, c=1e6)
    for d in range(2, n):
        row = counts[0, d]
        assert row == np.rint(1e6 / d * 2.0)


def test_diagonal_band_is_zeroed_and_excluded():
    n = 30
    rng = np.random.default_rng(1)
    log2oe = rng.uniform(-3.0, 3.0, size=(n, n))
    log2oe = (log2oe + log2oe.T) / 2
    counts = reconstruct_counts(log2oe)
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
    counts = reconstruct_counts(log2oe)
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
    counts = reconstruct_counts(log2oe)
    assert counts[0, 5] == counts[5, 0]
    assert counts[0, 5] == np.rint(1e6 / 5 * 2.0)


def test_one_sided_prediction_is_used_as_is():
    """A pixel scored in one triangle only is not diluted by a phantom zero."""
    n = 16
    log2oe = np.full((n, n), np.nan)
    log2oe[0, 5] = 1.0
    counts = reconstruct_counts(log2oe)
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
