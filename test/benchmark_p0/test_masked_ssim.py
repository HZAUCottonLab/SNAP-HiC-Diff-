"""Bug 3b: SSIM on the real n x n window under one joint mask (sections 2.5, 3.2)."""
from pathlib import Path
import subprocess
import sys
import warnings

import h5py
import numpy as np
import pandas as pd
import pytest
from scipy.ndimage import gaussian_filter
from skimage.metrics import structural_similarity

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
sys.path.insert(0, str(SCRIPTS))
import compare_gaussian_smoothed_windows as compare
import merge_window_pair_metrics as merge
from masked_ssim import masked_ssim

METRICS = ["MSE", "SSIM", "Spearman", "NCC"]


def pair(seed, n):
    rng = np.random.default_rng(seed)
    a = gaussian_filter(rng.normal(size=(n, n)), 2)
    b = a + 0.3 * gaussian_filter(rng.normal(size=(n, n)), 2)
    return a + a.T, b + b.T


def distance(n):
    index = np.arange(n)
    return np.abs(index[:, None] - index[None, :])


# ── masked_ssim ──────────────────────────────────────────────────────────────

@pytest.mark.parametrize("n", [7, 25, 50, 75, 100, 125])
@pytest.mark.parametrize("seed", range(3))
def test_complete_matrices_match_skimage(seed, n):
    a, b = pair(seed, n)
    low = min(a.min(), b.min())
    span = max(a.max(), b.max()) - low
    reference = structural_similarity((a - low) / span, (b - low) / span, data_range=1.0)
    assert masked_ssim(a, b) == pytest.approx(reference, abs=1e-10)


def test_identity_symmetry_and_joint_affine_invariance():
    a, b = pair(1, 50)
    assert masked_ssim(a, a) == pytest.approx(1.0, abs=1e-12)
    assert masked_ssim(a, b) == pytest.approx(masked_ssim(b, a), abs=1e-12)
    assert masked_ssim(3 * a + 5, 3 * b + 5) == pytest.approx(masked_ssim(a, b), abs=1e-10)


def test_shuffling_bins_changes_the_score():
    """The replaced formula had no spatial term, so shuffling left it unchanged."""
    a, b = pair(2, 75)
    order = np.random.default_rng(2).permutation(75)
    shuffled = np.ix_(order, order)
    assert abs(masked_ssim(a, b) - masked_ssim(a[shuffled], b[shuffled])) > 1e-3


def test_missing_pixels_barely_move_the_score_and_do_not_depend_on_side():
    a, b = pair(3, 75)
    drop = np.triu(np.random.default_rng(3).random(a.shape) < 0.3)
    drop |= drop.T
    holes_a, holes_b = np.where(drop, np.nan, a), np.where(drop, np.nan, b)
    assert masked_ssim(holes_a, holes_b) == pytest.approx(masked_ssim(a, b), abs=0.01)
    assert masked_ssim(holes_a, b) == masked_ssim(a, holes_b)


def test_degenerate_inputs():
    a, b = pair(4, 25)
    assert np.isnan(masked_ssim(a[:6, :6], b[:6, :6]))
    assert np.isnan(masked_ssim(a, np.full_like(b, np.nan)))
    flat = np.full((25, 25), 0.4)
    assert masked_ssim(flat, flat) == 1.0
    near = masked_ssim(1 + 1e-9 * a, 1 + 1e-9 * b)
    assert np.isfinite(near) and near <= 1 + 1e-12
    with pytest.raises(ValueError, match="shape"):
        masked_ssim(a, b[:20, :20])


# ── window metrics ───────────────────────────────────────────────────────────

def test_metrics_ignore_the_diagonal_band():
    a, b = pair(5, 25)
    expected = compare.compute_window_metrics(a, b)
    changed = b.copy()
    changed[distance(25) <= 1] += 50
    assert compare.compute_window_metrics(a, changed) == expected
    assert expected["joint_valid_fraction"] == 1.0
    assert all(np.isfinite(expected[m]) for m in METRICS)


def test_metrics_are_symmetric_and_perfect_for_identical_windows():
    a, b = pair(6, 50)
    forward, backward = compare.compute_window_metrics(a, b), compare.compute_window_metrics(b, a)
    for metric in METRICS:
        assert forward[metric] == pytest.approx(backward[metric], abs=1e-12)
    same = compare.compute_window_metrics(a, a)
    assert [same[m] for m in METRICS] == pytest.approx([0, 1, 1, 1], abs=1e-12)


@pytest.mark.parametrize("fraction,finite", [(0.29, False), (0.31, True)])
def test_joint_fraction_threshold(fraction, finite):
    n = 50
    a, b = pair(7, n)
    i, j = np.triu_indices(n, 2)
    keep = np.random.default_rng(7).permutation(i.size)[:round(fraction * i.size)]
    mask = np.zeros((n, n), dtype=bool)
    mask[i[keep], j[keep]] = mask[j[keep], i[keep]] = True
    # SSIM is not checked at 0.31: scattered pixels rarely fill half of a 7 x 7
    # neighbourhood. The next test covers it with contiguous coverage.
    result = compare.compute_window_metrics(np.where(mask, a, np.nan), b)
    assert result["joint_valid_fraction"] == pytest.approx(fraction, abs=1e-3)
    assert [np.isfinite(result[m]) for m in ("MSE", "Spearman", "NCC")] == [finite] * 3
    if not finite:
        assert np.isnan(result["SSIM"])


def test_joint_fraction_above_threshold_gives_all_four_metrics():
    n = 50
    a, b = pair(8, n)
    a[:20, :] = a[:, :20] = np.nan
    result = compare.compute_window_metrics(a, b)
    assert 0.30 < result["joint_valid_fraction"] < 0.40
    assert all(np.isfinite(result[m]) for m in METRICS)


def test_fewer_than_100_pixels_and_short_windows_are_missing():
    a, b = pair(9, 15)                              # 91 usable pixels
    for size in (15, 6, 2):
        result = compare.compute_window_metrics(a[:size, :size], b[:size, :size])
        assert all(np.isnan(result[m]) for m in METRICS)


def test_constant_window_has_no_correlation():
    a, _ = pair(10, 25)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = compare.compute_window_metrics(a, np.full_like(a, 2.0))
    assert np.isnan(result["Spearman"]) and np.isnan(result["NCC"])
    assert np.isfinite(result["MSE"])


def test_shape_mismatch_is_an_error():
    a, b = pair(11, 25)
    with pytest.raises(ValueError, match="shape"):
        compare.compute_window_metrics(a, b[:24, :24])


# ── command line and merge ───────────────────────────────────────────────────

def write_windows(path, matrices):
    with h5py.File(path, "w") as handle:
        for window, matrix in matrices.items():
            handle.create_dataset(f"w{window:06d}/matrix", data=matrix)


@pytest.fixture
def windows(tmp_path):
    a, b = pair(12, 25)
    write_windows(tmp_path / "A__chr1_gaussian.h5", {0: a, 1: a[:6, :6], 2: a})
    write_windows(tmp_path / "B__chr1_gaussian.h5", {0: b, 1: b[:6, :6]})
    covariates = pd.DataFrame({"chrom": "chr1", "window_id": [0, 1, 2],
                               "window_start": [0, 20000, 40000], "window_end": [100000, 44000, 140000]})
    covariates.to_csv(tmp_path / "cov.tsv", sep="\t", index=False)
    return tmp_path, compare.compute_window_metrics(a, b)


def run_compare(root, jobs):
    return subprocess.run(
        [sys.executable, str(SCRIPTS / "compare_gaussian_smoothed_windows.py"),
         "--comparison", "A_vs_B", "--sample-a", "A", "--sample-b", "B", "--chroms", "chr1",
         "--covariates", str(root / "cov.tsv"), "--h5-a-files", str(root / "A__chr1_gaussian.h5"),
         "--h5-b-files", str(root / "B__chr1_gaussian.h5"), "--out", str(root / "out/g.tsv"),
         "--n-jobs", str(jobs), "--log", str(root / "log.txt")], capture_output=True, text=True)


def test_short_or_absent_windows_do_not_stop_the_chromosome(windows):
    root, expected = windows
    done = run_compare(root, 2)
    assert done.returncode == 0, done.stderr
    table = pd.read_csv(root / "out/g.tsv", sep="\t")
    assert table.loc[0, METRICS + ["joint_valid_fraction"]].tolist() == pytest.approx(
        [expected[m] for m in METRICS + ["joint_valid_fraction"]])
    assert table.loc[1:, METRICS].isna().all(axis=None)
    assert table.loc[1, "joint_valid_fraction"] == 1.0 and np.isnan(table.loc[2, "joint_valid_fraction"])


def test_unexpected_problems_fail_the_run(windows):
    root, _ = windows
    write_windows(root / "B__chr1_gaussian.h5", {0: np.zeros((24, 24)), 1: np.zeros((6, 6)), 2: np.zeros((25, 25))})
    done = run_compare(root, 1)
    assert done.returncode == 1 and "shape" in done.stdout + done.stderr
    (root / "B__chr1_gaussian.h5").unlink()
    assert run_compare(root, 1).returncode == 1


def merge_inputs(root, gaussian):
    keys = {"chrom": "chr1", "window_id": [0, 1], "window_start": [0, 4], "window_end": [8, 12]}
    pd.DataFrame({**keys, "EC": 1.0}).to_csv(root / "c.tsv", sep="\t", index=False)
    pd.DataFrame({**keys, "tw_statistic": 1.0, "tw_pvalue": 0.5}).to_csv(root / "t.tsv", sep="\t", index=False)
    pd.DataFrame({**keys, **gaussian}).to_csv(root / "g.tsv", sep="\t", index=False)
    return merge.merge_window_pair_metrics("A_vs_B", "A", "B", root / "c.tsv", root / "g.tsv",
                                           root / "t.tsv", root / "m.tsv", None)


def test_merge_keeps_joint_valid_fraction(tmp_path):
    values = {m: [0.1, 0.2] for m in METRICS}
    assert merge_inputs(tmp_path, {**values, "joint_valid_fraction": [0.9, np.nan]})
    column = pd.read_csv(tmp_path / "m.tsv", sep="\t")["joint_valid_fraction"]
    assert column[0] == 0.9 and np.isnan(column[1])


def test_merge_rejects_metrics_without_joint_valid_fraction(tmp_path):
    assert not merge_inputs(tmp_path, {m: [0.1, 0.2] for m in METRICS})
    assert not (tmp_path / "m.tsv").exists()
