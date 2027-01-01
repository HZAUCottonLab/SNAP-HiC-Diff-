"""Insulation with one bin mask for both samples: against a pixel-by-pixel computation, beside gaps, and its provenance."""
import json
from pathlib import Path
import sys

import cooler
import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import pair_masked_is as masked_is

N, WIDTHS = 60, (2, 4, 7)
SCALES = tuple(w * masked_is.RESOLUTION for w in WIDTHS)
ONES = np.ones(N)


def sparse_map(seed, n=N, mean=1.2):
    """A symmetric count matrix with many true zeros."""
    counts = np.random.default_rng(seed).poisson(mean, (n, n)).astype(float)
    return np.triu(counts) + np.triu(counts, 1).T


def band_of(matrix):
    row, col = np.nonzero(np.triu(np.ones_like(matrix)))
    return masked_is.band_from_pixels(row, col, matrix[row, col], len(matrix))


def without(*bins):
    weight = np.ones(N)
    weight[list(bins)] = np.nan
    return weight


def by_hand(matrices, masks, joint):
    """IS of both samples from the definition alone."""
    means = np.full((2, N, len(WIDTHS)), np.nan)
    for side, (matrix, valid) in enumerate(zip(matrices, masks)):
        for k, w in enumerate(WIDTHS):
            for x in range(w, N - w):
                values = [matrix[i, j] for i in range(x - w, x) for j in range(x + 1, x + w + 1) if valid[i] and valid[j]]
                if valid[x] and len(values) >= w * w / 2:
                    means[side, x, k] = np.mean(values)
    kept = np.nan_to_num(means) > 0
    if joint:
        kept[:] = kept.all(axis=0)
    means[~kept] = np.nan
    return np.log2(means / np.nanmean(means, axis=1, keepdims=True))


@pytest.mark.parametrize("mode", [masked_is.SINGLE, masked_is.JOINT])
def test_masked_insulation_equals_the_definition(mode):
    maps, weights = [sparse_map(1), sparse_map(2)], [without(20, 21, 40), without(33)]
    valid = [np.isfinite(weight) for weight in weights]
    if mode == masked_is.JOINT:
        valid = [valid[0] & valid[1]] * 2
    found = masked_is.insulation_pair([band_of(one) for one in maps], weights, mode, SCALES)
    assert np.allclose(found, by_hand(maps, valid, mode == masked_is.JOINT), rtol=1e-12, atol=1e-12, equal_nan=True)
    assert np.isfinite(found[0]).any() and np.isnan(found[0][20]).all()


def test_the_legacy_mode_counts_a_rejected_bin_as_zero():
    weight = without(30, 31)
    matrix = sparse_map(3)
    matrix[[30, 31]] = matrix[:, [30, 31]] = np.nan
    found = masked_is.insulation_pair([band_of(matrix)] * 2, [weight, ONES], masked_is.LEGACY, SCALES)[0]
    means, zeros = np.full((N, len(WIDTHS)), np.nan), np.nan_to_num(matrix)
    for k, w in enumerate(WIDTHS):
        for x in range(w, N - w):
            means[x, k] = zeros[x - w:x, x + 1:x + w + 1].mean()
    with np.errstate(divide="ignore"):
        expected = np.log2(means / np.nanmean(means, axis=0))
    assert np.allclose(found, np.where(np.isfinite(expected), expected, np.nan), equal_nan=True)


@pytest.mark.parametrize("gap", [1, 2, 3])
def test_equal_maps_with_a_gap_in_one_sample_differ_nowhere_under_the_joint_mask(gap):
    """Skipping the gap in its own sample only moves the artefact to about 24 kb; one mask for both removes it."""
    n = 200
    distance = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    band, full, holed = band_of(1.0 / np.maximum(distance, 1)), np.ones(n), np.ones(n)
    holed[100:100 + gap] = np.nan
    change = {mode: np.subtract(*masked_is.insulation_pair([band, band], [full, holed], mode, (32_000,)))[:, 0]
              for mode in (masked_is.SINGLE, masked_is.JOINT)}
    near = 99 - np.arange(1, 9)                            # 4 to 32 kb before the gap, 24 kb included
    assert np.abs(change[masked_is.SINGLE][near]).max() > 0.02
    assert np.isfinite(change[masked_is.JOINT][near]).any()
    assert np.nanmax(np.abs(change[masked_is.JOINT])) == 0
    assert np.isnan(change[masked_is.JOINT][100:100 + gap]).all()


def test_both_samples_miss_the_same_viewpoints():
    bands = [band_of(sparse_map(seed, mean=0.15)) for seed in (4, 5)]
    a, b = masked_is.insulation_pair(bands, [without(10), without(44, 45)], masked_is.JOINT, SCALES)
    assert np.array_equal(np.isnan(a), np.isnan(b)) and np.isnan(a[[10, 44, 45]]).all()


def test_a_true_zero_lowers_the_mean_and_a_masked_pixel_does_not():
    matrix = np.ones((N, N))
    matrix[28, 31] = matrix[31, 28] = 0
    valid = np.ones(N, dtype=bool)
    assert masked_is.masked_means(band_of(matrix), valid, np.array([2]))[30, 0] == 3 / 4
    valid[28] = False
    assert masked_is.masked_means(band_of(matrix), valid, np.array([2]))[30, 0] == 1


def test_a_viewpoint_needs_half_of_its_pixels():
    valid = np.ones(N, dtype=bool)
    valid[[26, 27]] = False                                # 2 of 4 rows of the diamond at 30
    assert np.isfinite(masked_is.masked_means(band_of(np.ones((N, N))), valid, np.array([4]))[30, 0])
    valid[28] = False
    assert np.isnan(masked_is.masked_means(band_of(np.ones((N, N))), valid, np.array([4]))[30, 0])


def test_bins_without_a_positive_finite_weight_are_not_valid():
    assert masked_is.valid_bins([1, 0, -1, np.nan, np.inf]).tolist() == [True, False, False, False, False]


# ── files ────────────────────────────────────────────────────────────────────

def write_cool(path, seed, rejected, n=400):
    rng = np.random.default_rng(seed)
    bins = pd.DataFrame({"chrom": "chr1", "start": np.arange(n) * 4000, "end": np.arange(1, n + 1) * 4000, "weight": 1.0})
    bins.loc[list(rejected), "weight"] = np.nan
    row, col = np.triu_indices(n)
    near = col - row <= masked_is.REACH
    counts = rng.poisson(40 / np.maximum(col - row, 1)[near])
    cooler.create_cooler(str(path), bins, pd.DataFrame({"bin1_id": row[near], "bin2_id": col[near], "count": counts})[counts > 0],
                         ordered=True)
    return str(path)


@pytest.fixture(scope="module")
def written(tmp_path_factory):
    root = tmp_path_factory.mktemp("masked")
    cools = [write_cool(root / "a.cool", 1, [200]), write_cool(root / "b.cool", 2, [90, 91])]
    tables = {mode: masked_is.write_pair([cools[0]], [cools[1]], ("A", "B"), "P", root, mode) for mode in masked_is.MODES}
    return root, cools, tables


WANTED = {"pair": "P", "samples": ("A", "B"), "chroms": ["chr1"]}


def test_every_mode_has_its_own_files_and_a_sidecar(written):
    _, cools, tables = written
    assert len({path for pair in tables.values() for path in pair}) == 6
    for mode, pair in tables.items():
        for side, path in zip("ab", pair):
            record = json.loads(masked_is.sidecar(path).read_text())
            assert mode in path.name and (record["mask_mode"], record["side"]) == (mode, side)
            assert record["table_sha256"] == masked_is.sha256(path)
    a, b = (pd.read_csv(path, sep="\t") for path in tables[masked_is.JOINT])
    assert len(a) == 400 * 10 and a["IS"].isna().equals(b["IS"].isna())
    assert masked_is.require_joint(*tables[masked_is.JOINT], [cools[0]], [cools[1]], **WANTED)["mask_mode"] == masked_is.JOINT
    for mode, pair in tables.items():
        found = masked_is.require_pair(*pair, [[cool] for cool in cools], mode=mode, **WANTED)
        assert (found["mask_mode"], found["pair"], found["samples"], found["chroms"]) == (mode, "P", ["A", "B"], ["chr1"])
    with pytest.raises(ValueError, match="exist already"):
        masked_is.write_pair([cools[0]], [cools[1]], ("A", "B"), "P", written[0], masked_is.JOINT)


def test_only_the_joint_tables_of_these_matrices_are_admitted(written, tmp_path):
    _, cools, tables = written
    a, b = tables[masked_is.JOINT]
    for one, other, cool_a, cool_b, message in (
            (*tables[masked_is.LEGACY], *cools, "legacy_zero_nan"), (*tables[masked_is.SINGLE], *cools, "single_na"),
            (b, a, *cools, "side b, a needed"), (a, b, *cools[::-1], "not written together")):
        with pytest.raises(ValueError, match=rf"ERROR\[IS_MASK\].*{message}"):
            masked_is.require_joint(one, other, [cool_a], [cool_b], **WANTED)
    bare = tmp_path / "bare.tsv"
    bare.write_bytes(a.read_bytes())
    with pytest.raises(ValueError, match="has no bare.tsv.mask.json"):
        masked_is.require_joint(bare, b, [cools[0]], [cools[1]], **WANTED)
    masked_is.sidecar(bare).write_bytes(masked_is.sidecar(a).read_bytes())
    bare.write_text(bare.read_text() + "\n")
    with pytest.raises(ValueError, match="was changed after it was written"):
        masked_is.require_joint(bare, b, [cools[0]], [cools[1]], **WANTED)


def test_every_field_of_the_sidecar_is_needed(written, tmp_path):
    a, b = (tmp_path / path.name for path in written[2][masked_is.JOINT])
    for copy, path in zip((a, b), written[2][masked_is.JOINT]):
        copy.write_bytes(path.read_bytes())
        masked_is.sidecar(copy).write_bytes(masked_is.sidecar(path).read_bytes())
    cools, good = [[cool] for cool in written[1]], json.loads(masked_is.sidecar(a).read_text())
    assert set(good) == set(masked_is.FIELDS)
    masked_is.require_joint(a, b, *cools, **WANTED)
    for name in masked_is.FIELDS:
        for record in ({key: value for key, value in good.items() if key != name}, {**good, name: None}):
            masked_is.sidecar(a).write_text(json.dumps(record))
            with pytest.raises(ValueError, match=rf"ERROR\[IS_MASK\].*does not state {name}"):
                masked_is.require_joint(a, b, *cools, **WANTED)


@pytest.mark.parametrize("changes, message", [
    ({"pair": "Q"}, "pair P, Q needed"), ({"samples": ("B", "A")}, "sample A, B needed"), ({"samples": ("A", "C")}, "sample B, C needed"),
    ({"chroms": ["chr1", "chr2"]}, "no chromosome chr2"), ({"pair": None}, "which pair"), ({"samples": ("A", "")}, "which sample"),
    ({"samples": None}, "have to be named"), ({"chroms": []}, "which chroms")])
def test_tables_of_another_pair_sample_or_chromosome_are_refused(written, changes, message):
    with pytest.raises(ValueError, match=rf"ERROR\[IS_MASK\].*{message}"):
        masked_is.require_joint(*written[2][masked_is.JOINT], *([cool] for cool in written[1]), **{**WANTED, **changes})


def copied(written, folder, mode, **changes):
    """Both tables of a mode in a new folder, with the same change in both sidecars."""
    copies = [folder / path.name for path in written[2][mode]]
    for copy, path in zip(copies, written[2][mode]):
        copy.write_bytes(path.read_bytes())
        masked_is.sidecar(copy).write_text(json.dumps({**json.loads(masked_is.sidecar(path).read_text()), **changes}))
    return copies


@pytest.mark.parametrize("mode", masked_is.MODES)
@pytest.mark.parametrize("chroms, message", [
    (["chr1", "chrX"], "unexpected chromosome chrX"), (["chr1", "chr1"], "repeated chromosome chr1"),
    (["chrX"], "no chromosome chr1; unexpected chromosome chrX")])
def test_the_chromosomes_are_exactly_the_wanted_ones(written, tmp_path, mode, chroms, message):
    with pytest.raises(ValueError, match=rf"ERROR\[IS_MASK\].*{message}"):
        masked_is.require_pair(*copied(written, tmp_path, mode, chroms=chroms), [[cool] for cool in written[1]], mode=mode, **WANTED)


@pytest.mark.parametrize("mode", masked_is.MODES)
@pytest.mark.parametrize("hashes", [{"a": ["0" * 64], "b": ["1" * 64]}, {"a": ["0" * 64]}])
def test_two_sidecars_that_agree_on_wrong_matrices_are_refused(written, tmp_path, mode, hashes):
    pair, cools = copied(written, tmp_path, mode, cool_sha256=hashes), [[cool] for cool in written[1]]
    with pytest.raises(ValueError, match=r"ERROR\[IS_MASK\].*matrices of this query"):
        masked_is.require_pair(*pair, cools, mode=mode, **WANTED)
    with pytest.raises(TypeError):                 # the matrices cannot be left out
        masked_is.require_pair(*pair, mode=mode, **WANTED)


def test_the_tables_of_m1_and_m2_are_never_exchanged(written):
    for mode, other in ((masked_is.SINGLE, masked_is.JOINT), (masked_is.JOINT, masked_is.SINGLE)):
        with pytest.raises(ValueError, match=f"mask_mode {other}, {mode} needed"):
            masked_is.require_pair(*written[2][other], [[cool] for cool in written[1]], mode=mode, **WANTED)
