"""Full-source balanced scale against the literal pre-task wrapper.

Science imports/tests execute only on compute nodes. The oracle is loaded from
the pre-refactor source snapshot, not reconstructed from the new helper.
"""
import importlib.util
import json
from pathlib import Path
import sys

import cooler
import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from staged_backend import tad_from_mcool as current
from tad_window_inputs import read_cis_pixels


@pytest.fixture(scope="module")
def oracle():
    path = REPO / ".superpowers/3dnetmod-staged/base-current/scripts/tad_from_mcool.py"
    if not path.is_file():
        pytest.fail("literal frozen pre-task wrapper is required: " + str(path))
    spec = importlib.util.spec_from_file_location("pre_task_tad_wrapper", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def make_cooler(tmp_path, weights, pixels, *, name="full", missing_weight=False):
    bins = pd.DataFrame({"chrom": ["A01", "A01", "A02", "A02", "EXCLUDED", "EXCLUDED"],
                         "start": [0, 4000] * 3, "end": [4000, 8000] * 3})
    if not missing_weight:
        bins["weight"] = weights
    frame = pd.DataFrame(pixels, columns=["bin1_id", "bin2_id", "count"])
    frame["bin1_id"] = frame["bin1_id"].astype("int64")
    frame["bin2_id"] = frame["bin2_id"].astype("int64")
    frame["count"] = frame["count"].astype("float64")
    path = tmp_path / (name + ".mcool")
    cooler.create_cooler(f"{path}::/resolutions/4000", bins, frame, ordered=True, dtypes={"count": "float64"})
    return cooler.Cooler(f"{path}::/resolutions/4000")


def assert_triples_exact(left, right):
    a, b = np.asarray(left, dtype=np.float64), np.asarray(right, dtype=np.float64)
    assert a.shape == b.shape and a.dtype == b.dtype
    assert np.array_equal(np.isnan(a), np.isnan(b))
    mask = ~np.isnan(a)
    assert a[mask].tobytes() == b[mask].tobytes()


def six_decimal_counts(triples):
    return "".join(f"{bin1}\t{bin2}\t{value:f}\n" for bin1, bin2, value in triples)


def six_decimal_matrix(triples, n_bins):
    matrix = np.zeros((n_bins, n_bins), dtype=np.float64)
    for bin1, bin2, value in triples:
        # Match the legacy %f chromosome text conversion before matrix input.
        matrix[bin1 - 1, bin2 - 1] = matrix[bin2 - 1, bin1 - 1] = float("%f" % value)
    return "".join("\t".join("%f" % value for value in row) + "\n" for row in matrix)


def test_full_scale_includes_trans_and_downstream_excluded_chromosomes(tmp_path, oracle):
    clr = make_cooler(tmp_path, [.01, .02, .5, 2., 1., 3.], [
        (0, 0, 100), (0, 1, 40), (0, 2, 200), (0, 4, 300), (1, 1, 60),
        (2, 2, 90), (2, 3, 10), (4, 4, 500), (4, 5, 60)])
    expected = list(oracle.iter_pixels_as_triples(clr, "balanced"))
    observed = list(current.iter_pixels_as_triples(clr, "balanced"))
    assert_triples_exact(expected, observed)
    assert six_decimal_counts(expected) == six_decimal_counts(observed)
    artifact = current.global_scale_artifact(clr)
    assert artifact["status"] == "ready" and artifact["kept_pixels"] == 9
    assert artifact["raw_sum"] == 1360.0
    assert 1.0 < artifact["scale"] < 3.0
    cis_only_scale = 200.0 / (.01 + .008 + .024)
    assert abs(artifact["scale"] - cis_only_scale) > 4000
    assert artifact["scale_hex"] == float(artifact["scale"]).hex()
    assert artifact["resolution"] == 4000
    assert "including trans" in artifact["scope"] and "no chromosome exclusions" in artifact["scope"]
    assert set(artifact["hashes"]) == {"bin1_id", "bin2_id", "count", "weight", "keep"}
    for chrom in clr.chromnames:
        first, last = clr.extent(chrom)
        reference_cis = [(b1 - first, b2 - first, value) for b1, b2, value in expected
                         if first < b1 <= last and first < b2 <= last]
        b1, b2, values = read_cis_pixels(clr.uri, chrom, "balanced", artifact["scale"])
        actual_cis = [(int(a), int(b), float(value)) for a, b, value in zip(b1, b2, values)]
        assert values.dtype == np.dtype("float64")
        assert_triples_exact(reference_cis, actual_cis)
        assert six_decimal_counts(reference_cis) == six_decimal_counts(actual_cis)
        assert six_decimal_matrix(reference_cis, last - first) == six_decimal_matrix(actual_cis, last - first)


@pytest.mark.parametrize("signal", ["raw", "balanced"])
def test_invalid_weights_and_nonpositive_nonfinite_counts_preserve_oracle(tmp_path, oracle, signal):
    clr = make_cooler(tmp_path, [-.5, 0., np.nan, np.inf, .25, .5], [
        (0, 0, 9), (0, 1, 2), (1, 1, 8), (2, 2, 10), (3, 3, 20),
        (4, 4, 100), (4, 5, 0), (5, 5, np.nan)])
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        expected = list(oracle.iter_pixels_as_triples(clr, signal))
        observed = list(current.iter_pixels_as_triples(clr, signal))
        artifact = current.global_scale_artifact(clr, signal)
    assert_triples_exact(expected, observed)
    assert six_decimal_counts(expected) == six_decimal_counts(observed)
    if signal == "balanced":
        assert artifact["kept_pixels"] == 1
        assert artifact["scale"] == 16.0
        assert observed == [(5, 5, 100.0)]
    else:
        assert artifact["status"] == "not-required" and artifact["scale"] is None


@pytest.mark.parametrize("weights,counts", [
    ([1.] * 6, [0., -1., np.nan, np.inf]),
    ([np.nan, 0., -1., np.inf, np.nan, 0.], [10., 20., 30., 40.]),
    ([1e-300] * 6, [1., 2., 3., 4.]),
])
def test_empty_keep_keeps_original_empty_iterator_and_does_not_invent_scale(tmp_path, oracle, weights, counts):
    clr = make_cooler(tmp_path, weights, [(i, i, value) for i, value in enumerate(counts)])
    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        assert list(oracle.iter_pixels_as_triples(clr, "balanced")) == []
        assert list(current.iter_pixels_as_triples(clr, "balanced")) == []
        artifact = current.global_scale_artifact(clr)
    assert artifact["status"] == "empty-keep"
    assert artifact["scale"] is None and artifact["scale_hex"] is None
    assert artifact["raw_sum"] is None and artifact["weighted_sum"] is None
    assert artifact["kept_pixels"] == 0


def test_missing_weights_keep_original_error_and_raw_does_not_rebalance(tmp_path, oracle):
    clr = make_cooler(tmp_path, None, [(0, 0, 5)], missing_weight=True)
    for module in (oracle, current):
        with pytest.raises(KeyError, match="weight"):
            list(module.iter_pixels_as_triples(clr, "balanced"))
    with pytest.raises(KeyError, match="weight"):
        current.global_scale_artifact(clr, "balanced")
    assert list(current.iter_pixels_as_triples(clr, "raw")) == [(1, 1, 5.0)]
    with clr.open("r") as group:
        assert "weight" not in group["bins"]


def test_raw_artifact_never_scans_pixels_or_weights():
    class NoScan:
        uri = "readonly-source.mcool::/resolutions/4000"
        def pixels(self):
            pytest.fail("raw scale requested a pixel scan")
        def bins(self):
            pytest.fail("raw scale requested weights")
    artifact = current.global_scale_artifact(NoScan(), "raw")
    assert artifact["scale"] is None and artifact["status"] == "not-required"


@pytest.mark.parametrize("weights,count,status", [
    ([1.] * 6, 1e308, "nonfinite-scale"),
    ([1e4] * 6, 1e300, "nonpositive-scale"),
])
def test_overflow_or_zero_factor_does_not_change_legacy_iterator(tmp_path, oracle, weights, count, status):
    clr = make_cooler(tmp_path, weights, [(0, 0, count), (1, 1, count)])
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        expected = list(oracle.iter_pixels_as_triples(clr, "balanced"))
        observed = list(current.iter_pixels_as_triples(clr, "balanced"))
        artifact = current.global_scale_artifact(clr)
    assert_triples_exact(expected, observed)
    assert six_decimal_counts(expected) == six_decimal_counts(observed)
    assert artifact["status"] == status
    # Strict portable JSON preserves nonfinite values in hexadecimal metadata,
    # never silently treating them as a valid positive staged factor.
    json.dumps(artifact, allow_nan=False)
    if status == "nonfinite-scale":
        assert artifact["scale"] is None and artifact["scale_hex"] == "nan"
    else:
        assert artifact["scale"] == 0.0


def test_factor_is_published_once_and_reusable_without_another_source_scan(tmp_path):
    clr = make_cooler(tmp_path, [.01, .02, .5, 2., 1., 3.], [(0, 0, 100), (0, 2, 200), (4, 4, 500)])
    target = tmp_path / "global-scale.json"
    artifact = current.write_global_scale_artifact(clr, target)
    saved = json.loads(target.read_text())
    assert saved == artifact and saved["status"] == "ready"
    assert saved["source"]["path"] == str(Path(clr.filename).resolve())
    assert len(saved["source_code_sha256"]) == 64
    before = target.read_bytes()
    with pytest.raises(FileExistsError):
        current.write_global_scale_artifact(clr, target)
    assert target.read_bytes() == before
    # A saved factor is an ordinary portable float/hex/provenance artifact; the
    # per-chromosome indexed reader consumes it without a new global scan.
    actual = read_cis_pixels(clr.uri, "A01", "balanced", saved["scale"])
    assert len(actual[0]) == 1


def test_scale_artifact_cannot_write_into_legacy_account():
    with pytest.raises(ValueError, match="this account"):
        current.write_global_scale_artifact(None, "/share/home/xhhuang24/project/PanTE/global-scale.json")
