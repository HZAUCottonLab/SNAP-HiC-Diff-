from pathlib import Path
import gzip
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest


REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import convert_cool_to_cworld as converter


def test_rejects_wrong_bin_size_before_loading_matrix(monkeypatch, tmp_path):
    fake = SimpleNamespace(chromnames=["HC04_A01"], info={"bin-size": 20000})
    monkeypatch.setattr(converter.cooler, "Cooler", lambda _: fake)

    with pytest.raises(ValueError, match="expected 4000 bp, found 20000 bp"):
        converter.convert_cool_to_cworld(
            "wrong.cool",
            "HC04_A01",
            tmp_path / "wrong.matrix.gz",
            expected_bin_size=4000,
        )


def test_writes_cworld_header_and_labels(monkeypatch, tmp_path):
    bins = pd.DataFrame(
        {
            "chrom": ["HC04_A01", "HC04_A01"],
            "start": [0, 4000],
            "end": [4000, 8000],
        }
    )

    class FakeMatrix:
        def fetch(self, chrom):
            assert chrom == "HC04_A01"
            return np.array([[1.0, np.nan], [2.0, 3.0]])

    fake = SimpleNamespace(
        chromnames=["HC04_A01"],
        info={"bin-size": 4000},
        bins=lambda: bins,
        matrix=lambda balance: FakeMatrix(),
    )
    monkeypatch.setattr(converter.cooler, "Cooler", lambda _: fake)
    output = tmp_path / "nested" / "matrix.gz"

    converter.convert_cool_to_cworld(
        "ok.cool", "HC04_A01", output, expected_bin_size=4000
    )

    with gzip.open(output, "rt") as handle:
        lines = handle.read().splitlines()
    assert lines[0] == "\tHiC_1|aaa|HC04_A01:0-4000\tHiC_2|aaa|HC04_A01:4000-8000"
    assert lines[1] == "HiC_1|aaa|HC04_A01:0-4000\t1\t0"
    assert lines[2] == "HiC_2|aaa|HC04_A01:4000-8000\t2\t3"
    assert output.parent.is_dir()


def test_cli_reports_bin_size_mismatch(monkeypatch, capsys, tmp_path):
    fake = SimpleNamespace(chromnames=["HC04_A01"], info={"bin-size": 20000})
    monkeypatch.setattr(converter.cooler, "Cooler", lambda _: fake)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "convert_cool_to_cworld.py",
            "--cool", "wrong.cool",
            "--chrom", "HC04_A01",
            "--out", str(tmp_path / "out.matrix.gz"),
            "--expected-bin-size", "4000",
        ],
    )

    with pytest.raises(SystemExit) as exc_info:
        converter.run()

    assert exc_info.value.code == 2
    assert "expected 4000 bp, found 20000 bp" in capsys.readouterr().err


def masked_pair(monkeypatch):
    """Two 3-bin coolers; ICE rejected bin 1 in A and bin 2 in B. The pixel (0, 0) of A has no contacts."""
    nan = np.nan
    maps = {"a.cool": ([[0, nan, 2], [nan, nan, nan], [2, nan, 1]], [1.0, nan, 1.0]),
            "b.cool": ([[1, 1, nan], [1, 1, nan], [nan, nan, nan]], [1.0, 1.0, nan])}

    def cooler_of(path):
        values, weight = maps[path]
        bins = pd.DataFrame({"chrom": "c", "start": [0, 4000, 8000], "end": [4000, 8000, 12000], "weight": weight})

        class Bins(pd.DataFrame):
            def fetch(self, chrom):
                return bins

        return SimpleNamespace(chromnames=["c"], info={"bin-size": 4000}, bins=lambda: Bins(bins),
                               matrix=lambda balance: SimpleNamespace(fetch=lambda chrom: np.array(values, dtype=float)))

    monkeypatch.setattr(converter.cooler, "Cooler", cooler_of)


def rows_of(path):
    with gzip.open(path, "rt") as handle:
        return [line.split("\t")[1:] for line in handle.read().splitlines()[1:]]


def test_the_joint_mask_writes_na_for_either_gap_and_keeps_true_zeros(monkeypatch, tmp_path):
    masked_pair(monkeypatch)
    converter.convert_cool_to_cworld("a.cool", "c", tmp_path / "legacy.gz")
    assert rows_of(tmp_path / "legacy.gz") == [["0", "0", "2"], ["0", "0", "0"], ["2", "0", "1"]]
    out = tmp_path / "a.bilateral_valid_mask.gz"
    converter.convert_cool_to_cworld("a.cool", "c", out, mask_mode="bilateral_valid_mask", partner_cool="b.cool")
    assert rows_of(out) == [["0", "NA", "NA"], ["NA"] * 3, ["NA"] * 3]


@pytest.mark.parametrize("name, options, message", [
    ("m.gz", {"mask_mode": "bilateral_valid_mask", "partner_cool": "b.cool"}, "name of a masked matrix"),
    ("bilateral_valid_mask.gz", {"mask_mode": "bilateral_valid_mask"}, "partner"), ("m.gz", {"partner_cool": "b.cool"}, "partner"),
    ("m.gz", {"mask_mode": "other"}, "mask mode")])
def test_a_masked_matrix_never_takes_a_legacy_name(monkeypatch, tmp_path, name, options, message):
    masked_pair(monkeypatch)
    with pytest.raises(ValueError, match=message):
        converter.convert_cool_to_cworld("a.cool", "c", tmp_path / name, **options)
    assert not (tmp_path / name).exists()
