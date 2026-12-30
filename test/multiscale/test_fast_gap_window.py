"""The fast gap QC and sliding windows against the reference programs, on small made-up chromosomes.

Contract: docs/perf-accel/contract_gap_window_v1.md. Tables have to be equal byte for byte, HDF5 objects bit for bit.
"""
import os
from pathlib import Path
import signal
import socket
import sys
import warnings

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import compute_gap_qc
import compute_gap_qc_fast
import sliding_window
import sliding_window_fast
from compare_numeric_outputs import h5_objects
from detect_breakpoint_by_nan_density import detect_breakpoint_by_nan_density
from window_backend import STEPS, covered_files, dense_diagonal, done_path, load_record

RES, CHROM, SAMPLE = 4000, "chr1", "s"
SCALES = {"w12": (12, 3), "w25": (25, 5), "w50": (50, 10)}     # bins per window, bins per step
STAGES = ("ln_oe", "gap_filled", "zscore", "gaussian")
pytestmark = pytest.mark.filterwarnings("ignore:Mean of empty slice", "ignore:invalid value")


# ── gap QC ───────────────────────────────────────────────────────────────────

def write_cool(path, counts, weights, keep_zeros=False, last_bin=RES - 678):
    """Upper triangle of `counts` as a balanced cooler whose last bin is `last_bin` long."""
    n = len(counts)
    starts = np.arange(n) * RES
    ends = starts + RES
    ends[-1] = starts[-1] + last_bin
    bins = pd.DataFrame({"chrom": CHROM, "start": starts, "end": ends, "weight": weights})
    i, j = np.triu_indices(n)
    values = np.asarray(counts)[i, j]
    keep = np.ones(len(i), bool) if keep_zeros else values != 0
    cooler.create_cooler(str(path), bins, pd.DataFrame({"bin1_id": i[keep], "bin2_id": j[keep], "count": values[keep]}),
                         dtypes={"count": values.dtype})


def chromosome(kind, n=173):
    rng = np.random.default_rng(len(kind) * 1000 + n)
    distance = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    counts = rng.poisson(60 / (1 + distance)).astype(np.int64)
    weights = rng.uniform(0.3, 1.7, n)
    options = {}
    if kind == "masked":                    # NaN weights, singly and in runs, and bins with almost no signal
        weights[[7, 40, 41, 42, 43, 44, 45, 90, 91]] = np.nan
        weights[[60, 61, 62, 63, 120, 121]] = 1e-4
    elif kind == "ties":                    # many bins with exactly the same coverage, high and low
        counts, weights = np.ones((n, n), np.int64), np.ones(n)
        weights[::7] = 2 ** -20
        weights[1::7] = 0
        weights[2::11] = np.nan
    elif kind == "both_ends":
        weights[:9] = weights[-9:] = np.nan
        counts[20:24], counts[:, 20:24] = 0, 0
    elif kind == "constant":                # no gradient anywhere, so no gaps
        counts, weights = np.ones((n, n), np.int64), np.ones(n)
    elif kind == "all_masked":
        weights[:] = np.nan
    elif kind == "one_empty_stretch":       # windows in which every 5 x 5 square is left out or empty
        weights[50:120] = np.nan
    elif kind == "stored_zeros":
        counts[rng.random((n, n)) < 0.4] = 0
        weights[::5] = 0
        options["keep_zeros"] = True
    elif kind == "negative_zero":           # -0.0 is stored and has to become 0.0
        counts = -(counts % 2).astype(np.float64) * 0.0 + (counts % 3)
        weights[3::9] = -0.0
        options["keep_zeros"] = True
    elif kind == "breakpoint":              # nothing crosses bin 80
        counts[:80, 80:] = 0
        weights[80:82] = np.nan
    return counts, weights, options


KINDS = ("random", "masked", "ties", "both_ends", "constant", "all_masked", "one_empty_stretch", "stored_zeros",
         "negative_zero", "breakpoint")
LIMITS = dict(gradient_threshold=10.0, min_low_ratio=0.001, max_bad_bin_frac=0.5, nan_abnormal_threshold=0.6)


def gap_tables(root):
    return {str(p.relative_to(root)): p.read_bytes() for p in sorted(root.glob("*/windows/*/*"))}


def both_gap_qc(tmp_path, cool, percentile=10, **limits):
    limits = {**LIMITS, **limits}
    for scale, (bins, step) in SCALES.items():
        assert compute_gap_qc.process_chromosome(
            str(cool), str(tmp_path / "reference" / scale / "windows" / SAMPLE), CHROM, SAMPLE, RES, bins * RES, step * RES,
            dynamic_raw_sum_cpm_pct=percentile, log_file=None, n_jobs=1, **limits)
    command = ["--sample", SAMPLE, "--chroms", CHROM, "--balanced-cool-files", str(cool), "--scale-root",
               str(tmp_path / "fast"), "--resolution", str(RES), "--dynamic-raw-sum-cpm-pct", str(percentile)]
    command += ["--scales", *(f"{name}:{bins * RES}:{step * RES}" for name, (bins, step) in SCALES.items())]
    for name, value in limits.items():
        command += ["--" + name.replace("_", "-"), str(value)]
    assert compute_gap_qc_fast.main(command) == 0
    return gap_tables(tmp_path / "reference"), gap_tables(tmp_path / "fast")


@pytest.mark.parametrize("kind", KINDS)
def test_gap_tables_are_byte_identical(tmp_path, kind):
    counts, weights, options = chromosome(kind)
    write_cool(tmp_path / "c.cool", counts, weights, **options)
    reference, fast = both_gap_qc(tmp_path, tmp_path / "c.cool")
    assert len(reference) == 2 * len(SCALES) and fast == reference
    rows = {name: len(text.splitlines()) - 1 for name, text in reference.items() if name.endswith("_gaps.tsv")}
    if kind in ("masked", "ties", "both_ends", "breakpoint"):
        assert all(rows.values()), "the case has to contain gaps"
    if kind in ("constant", "all_masked"):
        assert not any(rows.values())


@pytest.mark.parametrize("limits", [
    dict(percentile=0), dict(percentile=20, gradient_threshold=0.1), dict(gradient_threshold=2.0, max_bad_bin_frac=0.05),
    dict(percentile=0, min_low_ratio=0.3), dict(percentile=0, nan_abnormal_threshold=0.05)])
def test_gap_tables_are_byte_identical_with_other_thresholds(tmp_path, limits):
    for kind in ("masked", "ties"):
        folder = tmp_path / kind
        folder.mkdir()
        counts, weights, options = chromosome(kind)
        write_cool(folder / "c.cool", counts, weights, **options)
        reference, fast = both_gap_qc(folder, folder / "c.cool", **limits)
        assert reference and fast == reference


@pytest.mark.parametrize("n", [1, 2, 4, 5, 6, 9, 11, 12, 13, 24, 26, 65])
def test_gap_tables_of_tiny_chromosomes(tmp_path, n):
    """Below half a window there is no table at all; from there on there is one incomplete window."""
    counts, weights, _ = chromosome("random", n)
    weights[n // 2] = np.nan
    write_cool(tmp_path / "c.cool", counts, weights, last_bin=1)
    reference, fast = both_gap_qc(tmp_path, tmp_path / "c.cool")
    assert fast == reference
    assert len(reference) == 2 * sum(n >= bins // 2 for bins, _ in SCALES.values())


def test_coverage_is_the_sum_over_the_full_dense_row():
    """numpy adds in pairs: leaving out zeros, or cutting the row, changes the last bits."""
    rng = np.random.default_rng(5)
    n = 1200
    dense = np.where(rng.random((n, n)) < 0.3, rng.lognormal(0, 4, (n, n)), 0.0)
    dense[rng.random((n, n)) < 0.05] = np.nan
    matrix = sp.csr_matrix(dense)
    expected = np.nansum(dense, axis=1)
    assert np.array_equal(compute_gap_qc_fast.coverage(matrix), expected)
    assert np.array_equal(compute_gap_qc_fast.coverage(matrix, block=7), expected)
    stored_only = np.array([np.nansum(matrix.data[a:b]) for a, b in zip(matrix.indptr, matrix.indptr[1:])])
    assert not np.array_equal(stored_only, expected), "this input cannot show the difference"


def test_breakpoint_equals_the_reference_function():
    rng = np.random.default_rng(6)
    for trial in range(400):
        n = int(rng.integers(3, 40))
        matrix = rng.integers(0, 3, (n, n)).astype(float)
        matrix[rng.random((n, n)) < rng.choice([0, 0.3, 0.9])] = np.nan
        gaps = rng.random(n) < rng.choice([0, 0.2, 0.8, 1.0])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            expected = detect_breakpoint_by_nan_density(matrix, gaps[:, None] | gaps[None, :], RES, 0, 0.4)
        best, fraction = compute_gap_qc_fast.breakpoint(matrix, gaps)
        assert best == expected["best_K"], trial
        assert np.array_equal(fraction, expected["upper_zero_frac"], equal_nan=True), trial


# ── sliding windows ──────────────────────────────────────────────────────────

def ln_oe(kind, n=173):
    """(symmetric ln(O/E) as it is stored, gap bins)"""
    rng = np.random.default_rng(len(kind) * 100 + n)
    values = np.triu(rng.normal(size=(n, n)).astype(np.float32))
    values = values + np.triu(values, 1).T
    stored = np.triu(rng.random((n, n)) < 0.8)
    stored |= stored.T
    gaps = np.zeros(n, bool)
    if kind == "zeros":                     # a stored 0.0 is an observation, -0.0 as well
        some = np.triu(rng.random((n, n)) < 0.3)
        values[some | some.T] = 0.0
        other = np.triu(rng.random((n, n)) < 0.1)
        values[other | other.T] = -0.0
    elif kind == "constant":                # no spread, so the z-score is NaN everywhere
        values[:] = 0.25
    elif kind == "gaps":                    # one, two, three and many bins; a long run across window edges
        for start, length in ((10, 1), (20, 2), (30, 3), (57, 9), (100, 2), (103, 1), (120, 30)):
            gaps[start:start + length] = True
    elif kind == "both_ends":
        gaps[:2] = gaps[-1:] = gaps[4:12] = True
    elif kind == "long_ends":
        gaps[:40] = gaps[-40:] = True
    elif kind == "empty_windows":           # windows without any stored pixel, with and without gap bins
        stored[40:110], stored[:, 40:110] = False, False
        gaps[60:62] = gaps[80:100] = True
    elif kind == "sparse":                  # far sources and many equal distances
        stored = np.triu(rng.random((n, n)) < 0.05)
        stored |= stored.T
        gaps[::6] = True
    if gaps.any() and kind != "sparse":
        stored[gaps], stored[:, gaps] = False, False
    row, column = np.where(stored)
    return sp.csr_matrix((values[row, column], (row, column)), shape=(n, n)), gaps


def write_inputs(folder, matrix, gaps):
    folder.mkdir(parents=True, exist_ok=True)
    sp.save_npz(folder / "oe.npz", matrix)
    starts = np.flatnonzero(gaps) * RES
    # A gap bin is listed once for every window that holds it.
    pd.DataFrame({"sample": SAMPLE, "chrom": CHROM, "bin_start": np.repeat(starts, 2)}).to_csv(
        folder / "gaps.tsv", sep="\t", index=False)
    return folder / "gaps.tsv", folder / "oe.npz"


def both_sliding(tmp_path, matrix, gaps, bins, step, sigma=1.0):
    table, oe = write_inputs(tmp_path, matrix, gaps)
    found = {}
    for name, program in (("reference", sliding_window), ("fast", sliding_window_fast)):
        out = tmp_path / name / f"w{bins}" / "windows" / SAMPLE
        assert program.main(chroms=[CHROM], sample=SAMPLE, gap_tsv_files=[str(table)], ln_oe_files=[str(oe)],
                            outdir=str(out), resolution=RES, window_size=bins * RES, step_size=step * RES, sigma=sigma,
                            log_file=str(tmp_path / f"{name}.log"), n_jobs=1)
        found[name] = {path.name: path for path in sorted(out.glob("*"))}
    return found["reference"], found["fast"]


def assert_same_h5(reference, fast, windows=True):
    assert fast.keys() == reference.keys()
    assert len(fast) == (len(STAGES) if windows else 0)
    for name in fast:
        old, new = h5_objects(reference[name]), h5_objects(fast[name])
        assert new == old and len(new) > 1, name


@pytest.mark.parametrize("bins, step", [(12, 3), (25, 5), (50, 10)])
@pytest.mark.parametrize("kind", ["random", "zeros", "constant", "gaps", "both_ends", "long_ends", "empty_windows", "sparse"])
def test_windows_are_bit_identical(tmp_path, kind, bins, step):
    assert_same_h5(*both_sliding(tmp_path, *ln_oe(kind), bins, step))


def test_windows_with_another_kernel_width(tmp_path):
    assert_same_h5(*both_sliding(tmp_path, *ln_oe("gaps"), 25, 5, sigma=2.5))


@pytest.mark.parametrize("n", [1, 2, 3, 5, 11, 12, 13, 24, 26, 65])
def test_windows_of_tiny_chromosomes(tmp_path, n):
    matrix, gaps = ln_oe("random", n)
    gaps[n // 2] = True
    assert_same_h5(*both_sliding(tmp_path, matrix, gaps, 25, 5), windows=n >= 12)


def test_duplicate_entries_are_added_as_in_the_reference(tmp_path):
    matrix, gaps = ln_oe("gaps", 60)
    coo = matrix.tocoo()
    twice = sp.csr_matrix((60, 60), dtype=np.float32)
    order = np.argsort(np.r_[coo.row, coo.row], kind="stable")
    twice.data = np.r_[coo.data, coo.data / 3][order]
    twice.indices = np.r_[coo.col, coo.col][order].astype(np.int32)
    twice.indptr = (matrix.indptr * 2).astype(np.int32)
    assert not twice.has_canonical_format
    assert_same_h5(*both_sliding(tmp_path, twice, gaps, 25, 5))


@pytest.mark.parametrize("dtype, rest", [(np.float32, 1e-7), (np.float64, 1e-16)])
@pytest.mark.parametrize("layout", ["coo", "csr"])
def test_duplicates_that_cancel_are_added_in_the_order_of_the_reference(tmp_path, layout, dtype, rest):
    """16 - 16 + rest: a conversion before the sum may add in another order, and rest is lost or not."""
    values, one, other = np.array([16, -16, rest] * 2, dtype), [1] * 3 + [8] * 3, [8] * 3 + [1] * 3
    starts = np.searchsorted(one, np.arange(26))
    matrix = {"coo": sp.coo_matrix((values, (one, other)), shape=(25, 25)),
              "csr": sp.csr_matrix((values, other, starts), shape=(25, 25))}[layout]
    assert matrix.nnz == 6
    assert_same_h5(*both_sliding(tmp_path, matrix, np.zeros(25, bool), 25, 5))
    # The reference reads invalid memory for this one, so there is nothing to be equal to.
    sp.save_npz(tmp_path / "csc.npz", sp.csc_matrix((values, other, starts), shape=(25, 25)))
    with pytest.raises(ValueError, match="CSC"):
        sliding_window_fast.read_ln_oe(tmp_path / "csc.npz")


def test_a_matrix_without_bins_stops_the_program_before_it_publishes_anything(tmp_path):
    good = write_inputs(tmp_path / "good", *ln_oe("random", 60))
    empty = write_inputs(tmp_path / "empty", sp.csr_matrix((0, 0), dtype=np.float32), np.zeros(0, bool))
    out = tmp_path / "out/w25/windows" / SAMPLE
    with pytest.raises(ValueError, match="empty.*oe.npz.*0 x 0"):
        sliding_window_fast.main(["c", "d"], SAMPLE, [str(good[0]), str(empty[0])], [str(good[1]), str(empty[1])],
                                 str(out), RES, 25 * RES, 5 * RES, 1.0, str(tmp_path / "log"), 1)
    assert not [path for path in (tmp_path / "out").rglob("*") if path.is_file() and path.suffix != ".lock"]


def test_an_asymmetric_matrix_is_refused_by_both(tmp_path):
    matrix, gaps = ln_oe("random", 60)
    matrix.data[5] += 1
    table, oe = write_inputs(tmp_path, matrix, gaps)
    for program in (sliding_window, sliding_window_fast):
        out = tmp_path / program.__name__ / "w25/windows" / SAMPLE
        with pytest.raises(ValueError, match="not symmetric"):
            program.main([CHROM], SAMPLE, [str(table)], [str(oe)], str(out), RES, 25 * RES, 5 * RES, 1.0,
                         str(tmp_path / "log"), 1)
        assert not list(out.glob("*"))


def test_readers_and_container(tmp_path):
    """The readers of the workflow get the same arrays; filters and chunks are those of the reference."""
    from compare_gaussian_smoothed_windows import load_window_matrix
    from plot_knn_significant_heatmap import load_gaussian_matrix, load_ln_oe_matrix
    reference, fast = both_sliding(tmp_path, *ln_oe("gaps"), 50, 10)
    name = f"{SAMPLE}__{CHROM}_gaussian.h5"
    for window in (0, 3, 14):
        a, b = (load_window_matrix(str(files[name]), window) for files in (reference, fast))
        assert a.tobytes() == b.tobytes() and a.dtype == b.dtype
        for load in (load_gaussian_matrix, load_ln_oe_matrix):
            a, b = (load(SAMPLE, CHROM, window, tmp_path / side / "w50") for side in ("reference", "fast"))
            assert a.tobytes() == b.tobytes()
    assert load_window_matrix(str(fast[name]), 999) is None
    with h5py.File(reference[name]) as old, h5py.File(fast[name]) as new:
        for key in old:
            x, y = old[key]["matrix"], new[key]["matrix"]
            assert (x.chunks, x.compression, x.compression_opts) == (y.chunks, y.compression, y.compression_opts)


def test_stretches_of_the_diagonal_give_every_square():
    rng = np.random.default_rng(8)
    dense = rng.random((97, 97))
    matrix = sp.csr_matrix(dense)
    spans = [(int(a), int(min(a + w, 97))) for w in (5, 30, 12) for a in range(0, 97, 4)]
    for stretch in (1, 10, 500):
        found = {k: square.copy() for k, square in dense_diagonal(matrix, spans, lambda m: m.toarray(), stretch)}
        assert sorted(found) == list(range(len(spans)))
        assert all(np.array_equal(found[k], dense[a:b, a:b]) for k, (a, b) in enumerate(spans))


# ── two runs on the same target ──────────────────────────────────────────────

BOTH = pytest.mark.parametrize("step", list(STEPS))
PLACES = {"gap_qc": ("w12", "w25", "w50"), "sliding_window": ("w25",)}


@pytest.fixture
def program(tmp_path):
    """run(step, sample, other): the program itself, with another parameter for `other`; True if it succeeded"""
    counts, weights, _ = chromosome("masked")
    write_cool(tmp_path / "c.cool", counts, weights)
    table, oe = write_inputs(tmp_path, *ln_oe("gaps", 60))
    root = tmp_path / "root"

    def run(step, sample=SAMPLE, other=False, scale="w25"):
        if step == "gap_qc":
            limits = {**LIMITS, "resolution": RES, "dynamic_raw_sum_cpm_pct": 0 if other else 10}
            return compute_gap_qc_fast.main([
                "--sample", sample, "--chroms", CHROM, "--balanced-cool-files", str(tmp_path / "c.cool"), "--scale-root",
                str(root), "--scales", *(f"{name}:{bins * RES}:{by * RES}" for name, (bins, by) in SCALES.items()),
                *(text for name, value in limits.items() for text in ("--" + name.replace("_", "-"), str(value)))]) == 0
        try:
            return sliding_window_fast.main([CHROM], sample, [str(table)], [str(oe)], str(root / scale / "windows" / sample),
                                            RES, 25 * RES, 5 * RES, 2.0 if other else 1.0, str(tmp_path / "log"), 1)
        except ValueError as error:
            print(error, file=sys.stderr)
            return False
    return root, run


class Paused:
    """The program in a child that stops right after the first rename, which publishes the first record."""

    def __init__(self, action):
        stopped, self.go = os.pipe(), os.pipe()
        self.child = os.fork()
        if self.child == 0:
            code, rename, count = 1, os.replace, [0]

            def replace(*args):
                rename(*args)
                count[0] += 1
                if count[0] == 1:
                    os.write(stopped[1], b"x")
                    os.read(self.go[0], 1)
            os.replace = replace
            try:
                code = 0 if action() else 1
            finally:
                os._exit(code)
        os.close(stopped[1])
        assert os.read(stopped[0], 1) == b"x", "the program ended before it published anything"

    def end(self, kill=False):
        os.kill(self.child, signal.SIGKILL) if kill else os.write(self.go[1], b"x")
        return os.waitstatus_to_exitcode(os.waitpid(self.child, 0)[1])


def parameter(root, step, scale="w25"):
    found = load_record(root / scale, step, SAMPLE)["chroms"][CHROM]["parameters"]
    return found["dynamic_raw_sum_cpm_pct"] == 0 if step == "gap_qc" else found["sigma"] == 2.0


@BOTH
def test_a_second_run_on_the_same_target_is_refused_until_the_first_has_ended(tmp_path, step, program, capfd):
    root, run = program
    assert run(step)
    first = Paused(lambda: run(step))
    assert not any(done_path(root / scale, step, SAMPLE).exists() for scale in PLACES[step])
    capfd.readouterr()
    assert not run(step, other=True)
    message = capfd.readouterr().err
    assert all(word in message for word in (SAMPLE, socket.gethostname(), str(first.child), "djob", "do not delete"))
    assert run(step, sample="t", other=True), "another sample is another target"
    if step == "sliding_window":
        assert run(step, scale="w50", other=True), "another scale is another target"
    assert first.end() == 0
    for other in (False, True):
        for scale in PLACES[step]:
            covered_files(root / scale, step, SAMPLE, contents=True)
            assert parameter(root, step, scale) == other and done_path(root / scale, step, SAMPLE).exists()
        assert run(step, other=True)


@BOTH
def test_a_killed_run_does_not_block_the_next_one(tmp_path, step, program):
    root, run = program
    assert Paused(lambda: run(step)).end(kill=True) == -signal.SIGKILL
    assert not done_path(root / "w25", step, SAMPLE).exists()
    assert run(step, other=True) and parameter(root, step)
    for scale in PLACES[step]:
        covered_files(root / scale, step, SAMPLE, contents=True)
