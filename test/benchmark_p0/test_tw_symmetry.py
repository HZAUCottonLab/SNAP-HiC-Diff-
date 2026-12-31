"""Bug 4: symmetric ln(A) - ln(B) Tracy-Widom test and exact bin slices (section 4)."""
from pathlib import Path
import subprocess
import sys

import cooler
import numpy as np
import pandas as pd
import pytest

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
sys.path.insert(0, str(SCRIPTS))
import compare_iced_windows_tw as tw

RES = 4000
N_BINS = 160
CHROM_LENGTH = N_BINS * RES - 678        # the last bin is partial


def counts(seed, n, depth=200.0):
    rng = np.random.default_rng(seed)
    index = np.arange(n)
    values = rng.poisson(depth / (1 + np.abs(index[:, None] - index[None, :]))).astype(float)
    return np.triu(values) + np.triu(values, 1).T


def statistic(a, b, min_nbin=10, na_fraction=0.5):
    return tw.tracy_widom_difference(a, b, min_nbin, na_fraction)


@pytest.mark.parametrize("n", [25, 50, 125])
@pytest.mark.parametrize("seed", range(4))
def test_swapping_samples_changes_nothing(seed, n):
    a, b = counts(seed, n), counts(seed + 100, n)
    a[3, :] = a[:, 3] = np.nan
    b[7, 12] = b[12, 7] = np.nan
    a[5, 15] = a[15, 5] = b[6, 18] = b[18, 6] = 0
    forward, backward = statistic(a, b), statistic(b, a)
    assert forward[2] == backward[2] == "OK"
    assert forward[0] == pytest.approx(backward[0], abs=1e-8)
    assert forward[1] == pytest.approx(backward[1], abs=1e-8)


@pytest.mark.parametrize("n", [25, 50, 125])
def test_identical_or_rescaled_samples_have_zero_difference(n):
    """No difference means every eigenvalue is 0, so T is its minimum -2 n^(2/3)."""
    a = counts(1, n, 5000)
    for other in (a, 3.7 * a, a / 7):
        value, pvalue, status = statistic(a, other)
        assert status == "OK"
        assert value == pytest.approx(-2 * n ** (2 / 3), abs=1e-9)
        assert pvalue == pytest.approx(1.0)


def test_scaling_one_sample_changes_nothing():
    a, b = counts(2, 50), counts(3, 50)
    assert statistic(5.3 * a, b)[0] == pytest.approx(statistic(a, b)[0], abs=1e-8)
    assert statistic(a, 0.01 * b)[0] == pytest.approx(statistic(a, b)[0], abs=1e-8)


def test_a_zero_on_either_side_is_missing():
    a, b = counts(4, 50, 5000), counts(5, 50, 5000)
    results = []
    for zero_a, zero_b in ((True, False), (False, True), (True, True)):
        x, y = a.copy(), b.copy()
        if zero_a:
            x[4, 20] = x[20, 4] = 0
        if zero_b:
            y[4, 20] = y[20, 4] = 0
        results.append(statistic(x, y)[0])
    assert results[0] == results[1] == results[2]
    assert np.isfinite(results[0])


def test_matches_the_written_formula():
    n = 25
    a, b = counts(6, n), counts(7, n)
    d = np.full((n, n), np.nan)
    ok = (a > 0) & (b > 0)
    d[ok] = np.log(a[ok]) - np.log(b[ok])
    z = np.zeros((n, n))
    for k in range(1, n):
        values = np.diagonal(d, k)
        finite = values[np.isfinite(values)]
        if finite.size > 1 and finite.std(ddof=1) > 1e-12:
            for i, value in enumerate(values):
                if np.isfinite(value):
                    z[i, i + k] = z[i + k, i] = (value - finite.mean()) / finite.std(ddof=1)
    top = np.abs(np.linalg.eigvalsh(z / np.sqrt(n))).max()
    expected = n ** (2 / 3) * (top - 2)
    value, pvalue, _ = statistic(a, b)
    assert value == pytest.approx(expected, abs=1e-9)
    assert pvalue == pytest.approx(1 - tw.TW_DIST.cdf(expected) ** 2, abs=1e-12)


def test_a_planted_block_raises_the_statistic():
    a, b = counts(8, 50, 5000), counts(9, 50, 5000)
    changed = b.copy()
    changed[:25, 25:] *= 2
    changed[25:, :25] *= 2
    assert statistic(a, changed)[0] > statistic(a, b)[0] + 1


def test_failures_return_nan_for_statistic_and_pvalue(monkeypatch):
    a, b = counts(10, 25), counts(11, 25)
    sparse = a.copy()
    sparse[:18, :] = sparse[:, :18] = np.nan
    value, pvalue, status = statistic(sparse, b)
    assert np.isnan(value) and np.isnan(pvalue) and status == "INSUFFICIENT_VALID"

    def fail(_):
        raise np.linalg.LinAlgError("no convergence")
    monkeypatch.setattr(tw.np.linalg, "eigvalsh", fail)
    value, pvalue, status = statistic(a, b)
    assert np.isnan(value) and np.isnan(pvalue) and status == "EIGENVALUE_ERROR"


# ── bin slices ───────────────────────────────────────────────────────────────

def write_cool(root, sample, matrix):
    """Two chromosomes, so that a slice must respect the chromosome offset."""
    starts = np.arange(N_BINS) * RES
    chr1 = pd.DataFrame({"chrom": "chr1", "start": starts, "end": np.minimum(starts + RES, CHROM_LENGTH)})
    bins = pd.concat([pd.DataFrame({"chrom": "chr0", "start": [0, RES], "end": [RES, 2 * RES]}), chr1],
                     ignore_index=True)
    bins["weight"] = 0.5
    i, j = np.nonzero(np.triu(matrix))
    path = root / "balanced" / sample / f"{sample}__chr1_iced.cool"
    path.parent.mkdir(parents=True)
    cooler.create_cooler(str(path), bins, pd.DataFrame(
        {"bin1_id": i + 2, "bin2_id": j + 2, "count": matrix[i, j]}), dtypes={"count": float})


@pytest.mark.parametrize("start,end,n", [
    (0, 100_000, 25),
    (200_000, 300_000, 25),
    (560_000, CHROM_LENGTH, 20),               # true end, as compute_gap_qc writes it
    (560_000, N_BINS * RES, 20),               # rounded end, as sliding_window writes it
])
def test_slices_hold_exactly_the_window_bins(tmp_path, start, end, n):
    matrix = counts(12, N_BINS) + 1
    write_cool(tmp_path, "A", matrix)
    observed = tw.fetch_ice_matrix("A", "chr1", start, end, RES, str(tmp_path))
    starts = np.arange(N_BINS) * RES
    ends = np.minimum(starts + RES, CHROM_LENGTH)
    inside = (starts >= start) & (ends <= end)
    assert observed.shape == (n, n) and inside.sum() == n
    np.testing.assert_allclose(observed, matrix[np.ix_(inside, inside)] * 0.25)


def test_window_start_off_the_grid_is_rejected(tmp_path):
    write_cool(tmp_path, "A", counts(12, N_BINS) + 1)
    with pytest.raises(ValueError, match="grid"):
        tw.fetch_ice_matrix("A", "chr1", 1000, 101_000, RES, str(tmp_path))


def test_shallow_query_gives_missing_rows_and_exit_zero(tmp_path):
    """Most windows lack coverage: they become NaN rows, and the run succeeds."""
    deep = counts(13, N_BINS, 5000) + 1
    shallow = counts(14, N_BINS, 5000) + 1
    shallow[50:, :] = shallow[:, 50:] = 0
    write_cool(tmp_path, "A", deep)
    write_cool(tmp_path, "B", shallow)
    starts = np.arange(0, 7) * 25 * RES
    windows = pd.DataFrame({"chrom": "chr1", "window_id": range(7), "window_start": starts,
                            "window_end": np.minimum(starts + 25 * RES, CHROM_LENGTH)}).iloc[:6]
    windows.to_csv(tmp_path / "cov.tsv", sep="\t", index=False)
    done = subprocess.run(
        [sys.executable, str(SCRIPTS / "compare_iced_windows_tw.py"), "--comparison", "A_vs_B",
         "--sample-a", "A", "--sample-b", "B", "--chroms", "chr1", "--covariates", str(tmp_path / "cov.tsv"),
         "--out", str(tmp_path / "tw.tsv"), "--outdir", str(tmp_path), "--resolution", str(RES),
         "--n-jobs", "1", "--log", str(tmp_path / "log")], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    table = pd.read_csv(tmp_path / "tw.tsv", sep="\t")
    assert table.window_id.tolist() == list(range(6))
    assert table.status.tolist() == ["OK"] * 2 + ["INSUFFICIENT_VALID"] * 4
    assert table[["tw_statistic", "tw_pvalue"]].notna().all(axis=1).tolist() == [True] * 2 + [False] * 4
    assert table[["tw_statistic", "tw_pvalue"]].iloc[2:].isna().all(axis=None)
    assert "4/6" in done.stdout                   # the missing share is reported


def test_missing_matrix_file_stops_the_run(tmp_path):
    with pytest.raises(OSError):
        tw.process_single_window({"window_id": 0, "window_start": 0, "window_end": 100_000},
                                 "chr1", "A", "B", RES, str(tmp_path), 10, 0.5, None)


def test_swapping_samples_is_symmetric_from_cooler_to_result(tmp_path):
    write_cool(tmp_path, "A", counts(15, N_BINS))
    write_cool(tmp_path, "B", counts(16, N_BINS))
    window = {"window_id": 3, "window_start": 540_000, "window_end": CHROM_LENGTH}
    run = [tw.process_single_window(window, "chr1", *order, RES, str(tmp_path), 10, 0.5, None)
           for order in (("A", "B"), ("B", "A"))]
    assert run[0]["n_bins"] == run[1]["n_bins"] == 25
    assert run[0]["status"] == "OK"
    assert run[0]["tw_statistic"] == pytest.approx(run[1]["tw_statistic"], abs=1e-8)
    assert run[0]["tw_pvalue"] == pytest.approx(run[1]["tw_pvalue"], abs=1e-8)
