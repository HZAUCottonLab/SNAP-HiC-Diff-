"""Bug 2: absent pixels are missing data, not ln(O/E) = 0 (spec sections 2.1-2.4)."""
from pathlib import Path
import sys

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import compute_oe_matrix
import plot_locus_heatmap as plotter
import sliding_window as sliding
from locus_heatmap_config import LocusHeatmapSettings, parse_locus_heatmap_settings

RES = 4000


def distance(n):
    index = np.arange(n)
    return np.abs(index[:, None] - index[None, :])


def symmetric(rng, n, missing=0.0):
    values = rng.normal(size=(n, n))
    values = np.triu(values, 1) + np.triu(values, 1).T
    drop = np.triu(rng.random((n, n)) < missing, 1)
    values[drop | drop.T | (distance(n) <= 1)] = np.nan
    return values


def stored(values, dtype=np.float32):
    i, j = np.where(np.isfinite(values))
    return sp.csr_matrix((values[i, j], (i, j)), shape=values.shape, dtype=dtype)


def bins(n, *gap):
    mask = np.zeros(n, dtype=bool)
    mask[list(gap)] = True
    return mask


# ── 2.1 presence ─────────────────────────────────────────────────────────────

def test_explicit_zero_survives_the_oe_round_trip(tmp_path):
    """A pixel at exactly the expected value is stored as 0.0 and read as 0.0."""
    n = 6
    frame = pd.DataFrame({"chrom": "chr1", "start": np.arange(n) * RES,
                          "end": (np.arange(n) + 1) * RES, "weight": 1.0})
    pixels = pd.DataFrame({"bin1_id": [0, 0, 1], "bin2_id": [2, 3, 4], "count": [5, 7, 14]})
    cool = tmp_path / "s__chr1_iced.cool"
    cooler.create_cooler(str(cool), frame, pixels)
    expected = tmp_path / "expected.npz"
    np.savez(expected, expected=np.array([1, 1, 5, 7, 1, 1], dtype=float))
    out = tmp_path / "s__chr1_oe.npz"
    assert compute_oe_matrix.main(str(cool), str(expected), str(out))

    matrix = sp.load_npz(out)
    assert matrix.nnz == 6                                  # two explicit zeros, both triangles
    dense = sliding.densify_ln_oe(matrix)
    assert dense[0, 2] == dense[2, 0] == 0.0
    assert dense[1, 4] == pytest.approx(np.log(2))
    assert np.isfinite(dense).sum() == 6                    # everything else is missing
    assert np.isnan(dense[0, 5])


def test_oe_producers_and_readers_never_drop_explicit_zeros():
    for name in ("compute_oe_matrix.py", "compute_oe_matrix_batch.py", "sliding_window.py",
                 "plot_locus_heatmap.py"):
        assert "eliminate_zeros" not in (REPO / "scripts" / name).read_text()


def test_densify_matches_the_heatmap_reader(tmp_path):
    values = symmetric(np.random.default_rng(0), 30, 0.3)
    values[4, 9] = values[9, 4] = 0.0
    path = tmp_path / "x_oe.npz"
    sp.save_npz(path, stored(values))
    whole = sliding.densify_ln_oe(sp.load_npz(path))
    np.testing.assert_array_equal(whole, plotter._densify_ln_oe(str(path), "chr1", 0, 30 * RES, RES))
    np.testing.assert_array_equal(np.isnan(whole), np.isnan(values))


def test_asymmetric_oe_is_rejected(tmp_path):
    values = symmetric(np.random.default_rng(1), 30)
    gaps = tmp_path / "gaps.tsv"
    gaps.write_text("chrom\tbin_start\tbin_end\n")
    for name, change in (("value", 1.0), ("pattern", np.nan)):
        broken = values.copy()
        broken[2, 9] = change
        path = tmp_path / f"{name}.npz"
        sp.save_npz(path, stored(broken))
        with pytest.raises(ValueError, match="symmetric"):
            sliding.process_chromosome(str(gaps), str(path), str(tmp_path), "chr1", "s",
                                       RES, 25 * RES, 5 * RES, 1.0, None, 1)


# ── 2.2 gap filling ──────────────────────────────────────────────────────────

FILLERS = [sliding._fill_gaps_2d_nearest, plotter.fill_gaps_vectorized]


@pytest.mark.parametrize("fill", FILLERS)
def test_missing_pixels_outside_gaps_stay_missing(fill):
    values = symmetric(np.random.default_rng(2), 25, 0.3)
    np.testing.assert_array_equal(fill(values, bins(25)), values)


@pytest.mark.parametrize("fill", FILLERS)
@pytest.mark.parametrize("length", [1, 2, 3])
def test_only_runs_of_one_or_two_bins_are_filled(fill, length):
    values = symmetric(np.random.default_rng(3), 25)
    gap = bins(25, *range(8, 8 + length))
    values[gap, :] = values[:, gap] = np.nan
    filled = fill(values, gap)
    off_diagonal = distance(25) > 1
    touched = gap[:, None] | gap[None, :]
    assert np.isfinite(filled[touched & off_diagonal]).all() == (length < 3)
    assert np.isnan(filled[touched]).all() == (length == 3)
    np.testing.assert_array_equal(filled[~touched], values[~touched])


@pytest.mark.parametrize("fill", FILLERS)
def test_finite_pixels_inside_a_short_gap_keep_their_value(fill):
    values = symmetric(np.random.default_rng(4), 25)
    np.testing.assert_array_equal(fill(values, bins(25, 8)), values)


@pytest.mark.parametrize("fill", FILLERS)
def test_zero_is_a_valid_source_and_no_source_gives_nan(fill):
    values = np.full((12, 12), np.nan)
    assert np.isnan(fill(values, bins(12, 5))).all()
    values[1, 9] = values[9, 1] = 0.0
    filled = fill(values, bins(12, 5))
    assert filled[5, 9] == filled[9, 5] == 0.0
    assert np.isnan(filled[2, 9])


@pytest.mark.parametrize("seed", range(50))
def test_vectorised_fill_equals_the_reference_loop(seed):
    rng = np.random.default_rng(seed)
    values = symmetric(rng, 18, 0.35)
    gap = rng.random(18) < 0.2
    values[gap, :] = values[:, gap] = np.nan
    reference = sliding._fill_gaps_2d_nearest(values, gap)
    np.testing.assert_array_equal(plotter.fill_gaps_vectorized(values, gap), reference)
    np.testing.assert_array_equal(reference, reference.T)


# ── 2.3 z-score ──────────────────────────────────────────────────────────────

def test_zscore_uses_finite_values_only():
    values = np.array([[np.nan, 1.0, 2.0], [3.0, np.nan, 4.0], [100.0, np.inf, np.nan]])
    z = sliding.global_robust_zscore(values)
    np.testing.assert_allclose(z[np.isfinite(z)], [-2, -1, 0, 1, 97])     # median 3, MAD 1
    assert np.isnan(z[2, 1])


def test_zscore_without_spread_is_missing():
    assert np.isnan(sliding.global_robust_zscore(np.full((5, 5), 0.3))).all()
    assert np.isnan(sliding.global_robust_zscore(np.full((5, 5), np.nan))).all()


# ── 2.4 normalised smoothing ─────────────────────────────────────────────────

@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_smoothing_preserves_a_constant(dtype):
    values = symmetric(np.random.default_rng(5), 50, 0.3).astype(dtype)
    values[np.isfinite(values)] = 2.0
    smoothed = sliding.normalized_gaussian(values, 1.0)
    kept = np.isfinite(smoothed)
    assert smoothed.dtype == dtype and kept.sum() > 1000
    assert np.abs(smoothed[kept] - 2.0).max() < 1e-6


def test_smoothing_never_creates_pixels_and_drops_weak_support():
    values = np.full((21, 21), np.nan)
    values[10, 10] = 5.0
    assert np.isnan(sliding.normalized_gaussian(values, 1.0)).all()
    values[:, :11] = 1.0
    smoothed = sliding.normalized_gaussian(values, 1.0)
    assert np.isfinite(smoothed[:, :11]).all() and np.isnan(smoothed[:, 11:]).all()


def test_near_diagonal_band_keeps_support():
    values = symmetric(np.random.default_rng(6), 50)
    assert np.isfinite(sliding.normalized_gaussian(values, 1.0)[distance(50) == 2]).all()


# ── pipeline and heatmap agree ───────────────────────────────────────────────

def test_window_stages_equal_the_heatmap_panels(tmp_path):
    values = symmetric(np.random.default_rng(7), 25, 0.3).astype(np.float32)
    gap = bins(25, 6, 14, 15, 16)
    values[gap, :] = values[:, gap] = np.nan
    values[3, 20] = values[20, 3] = 0.0
    oe, gaps = tmp_path / "oe.npz", tmp_path / "gaps.tsv"
    sp.save_npz(oe, stored(values))
    pd.DataFrame({"chrom": "chr1", "bin_start": np.flatnonzero(gap) * RES,
                  "bin_end": (np.flatnonzero(gap) + 1) * RES}).to_csv(gaps, sep="\t", index=False)
    assert sliding.process_chromosome(str(gaps), str(oe), str(tmp_path), "chr1", "s",
                                      RES, 25 * RES, 25 * RES, 1.0, None, 1)
    stages = {}
    for stage in ("ln_oe", "gap_filled", "zscore", "gaussian"):
        with h5py.File(tmp_path / f"s__chr1_{stage}.h5") as handle:
            stages[stage] = handle["w000000/matrix"][:]
    np.testing.assert_array_equal(stages["ln_oe"], values)
    for stage, panel in zip(("gap_filled", "zscore", "gaussian"),
                            plotter.build_panels(values, gap, 1.0)):
        np.testing.assert_array_equal(stages[stage], panel)


def test_gap_run_is_classified_before_the_window_cuts_it(tmp_path):
    """Three gap bins stay masked in a window that contains only two of them."""
    n = 50
    values = symmetric(np.random.default_rng(8), n)
    oe, gaps = tmp_path / "oe.npz", tmp_path / "gaps.tsv"
    sp.save_npz(oe, stored(values))
    starts = np.array([23, 24, 25]) * RES
    pd.DataFrame({"chrom": "chr1", "bin_start": starts, "bin_end": starts + RES}).to_csv(
        gaps, sep="\t", index=False)
    assert sliding.process_chromosome(str(gaps), str(oe), str(tmp_path), "chr1", "s",
                                      RES, 25 * RES, 25 * RES, 1.0, None, 1)
    with h5py.File(tmp_path / "s__chr1_gap_filled.h5") as handle:
        assert np.isnan(handle["w000000/matrix"][23:]).all()
        assert np.isnan(handle["w000001/matrix"][0]).all()


# ── one short-gap limit ──────────────────────────────────────────────────────

def test_short_gap_limit_is_two_everywhere():
    config = yaml.safe_load((REPO / "config" / "config.yaml").read_text())
    assert config["locus_heatmap"]["max_fill_gap_bins"] == 2
    assert LocusHeatmapSettings.__dataclass_fields__["max_fill_gap_bins"].default == 2
    del config["locus_heatmap"]["max_fill_gap_bins"]
    assert parse_locus_heatmap_settings(config, config["resolution"]).max_fill_gap_bins == 2
    short, hard = sliding.classify_gap_bins(bins(10, 1, 2, 5, 6, 7))
    assert np.flatnonzero(short).tolist() == [1, 2] and np.flatnonzero(hard).tolist() == [5, 6, 7]
