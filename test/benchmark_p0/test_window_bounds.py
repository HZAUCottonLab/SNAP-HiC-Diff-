"""Bug 3a: windows must span exactly window_bins bins (spec section 3.1)."""
from pathlib import Path
import sys

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import compute_gap_qc
import sliding_window

RES = 4000
N_BINS = 160
CHROM_LENGTH = N_BINS * RES - 678        # the last bin is partial
STAGES = ("ln_oe", "gap_filled", "zscore", "gaussian")


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    root = tmp_path_factory.mktemp("bounds")
    rng = np.random.default_rng(3)
    starts = np.arange(N_BINS) * RES
    bins = pd.DataFrame({"chrom": "chr1", "start": starts,
                         "end": np.minimum(starts + RES, CHROM_LENGTH), "weight": 1.0})
    i, j = np.triu_indices(N_BINS)
    counts = rng.poisson(400 / (1 + j - i)) + 1
    cool = root / "s__chr1_iced.cool"
    cooler.create_cooler(str(cool), bins, pd.DataFrame({"bin1_id": i, "bin2_id": j, "count": counts}))
    values = rng.normal(size=(N_BINS, N_BINS))
    oe = root / "s__chr1_oe.npz"
    sp.save_npz(oe, sp.csr_matrix(((values + values.T) / 2).astype(np.float32)))
    gaps = root / "gaps.tsv"
    gaps.write_text("chrom\tbin_start\tbin_end\n")
    return cool, oe, gaps


def run_both(inputs, out, window_bins, step_bins=20):
    cool, oe, gaps = inputs
    size, step = window_bins * RES, step_bins * RES
    assert compute_gap_qc.process_chromosome(
        str(cool), str(out / "qc"), "chr1", "s", RES, size, step,
        0.1, 0.01, 0, 1.0, 1.0, None, 1)
    assert sliding_window.process_chromosome(
        str(gaps), str(oe), str(out / "win"), "chr1", "s", RES, size, step, 1.0, None, 1)
    qc = pd.read_csv(out / "qc" / "s__chr1_window_qc.tsv", sep="\t")
    shapes = {}
    for stage in STAGES:
        with h5py.File(out / "win" / f"s__chr1_{stage}.h5") as handle:
            shapes[stage] = {int(key[1:]): handle[key]["matrix"].shape for key in handle}
    return qc, shapes


@pytest.mark.parametrize("bins", [25, 50, 75, 100, 125])
def test_complete_windows_are_exactly_n_by_n(inputs, tmp_path, bins):
    qc, shapes = run_both(inputs, tmp_path, bins)
    complete = qc[qc.window_end - qc.window_start == bins * RES]
    assert len(complete)
    assert (complete.bin_end - complete.bin_start == bins).all()
    for stage in STAGES:
        assert all(shapes[stage][w] == (bins, bins) for w in complete.window_id)


@pytest.mark.parametrize("bins", [25, 50, 75, 100, 125])
def test_qc_and_matrix_windows_agree_for_every_window(inputs, tmp_path, bins):
    qc, shapes = run_both(inputs, tmp_path, bins)
    expected = {r.window_id: (r.bin_end - r.bin_start,) * 2 for r in qc.itertuples()}
    for stage in STAGES:
        assert shapes[stage] == expected
    # bin_end is an exclusive index, so it follows from the genomic interval.
    ends = np.ceil(qc.window_end / RES).astype(int)
    assert (qc.bin_start == qc.window_start // RES).all() and (qc.bin_end == ends).all()


def test_terminal_window_contains_the_partial_last_bin(inputs, tmp_path):
    qc, shapes = run_both(inputs, tmp_path, 25)
    last = qc.iloc[-1]
    assert last.window_end == CHROM_LENGTH
    assert last.bin_end == N_BINS
    assert shapes["gaussian"][last.window_id] == (20, 20)


def test_minimum_half_window_rule_is_unchanged(inputs, tmp_path):
    qc, _ = run_both(inputs, tmp_path, 100)
    counts = qc.bin_end - qc.bin_start
    assert counts.min() >= 50
    assert qc.window_start.max() == 100 * RES          # start 120 leaves 40 < 50 bins
