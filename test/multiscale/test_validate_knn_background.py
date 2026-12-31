import csv
import json
from pathlib import Path
import subprocess
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from scripts.validate_knn_background import REQUIRED_COLUMNS, validate_background


SCALE = {
    "resolution_bp": 4000,
    "window_bins": 25,
    "window_size_bp": 100000,
    "step_bins": 5,
    "step_size_bp": 20000,
}


def row(start=0, end=100000, comparison="a_vs_b"):
    values = {
        "comparison": comparison,
        "chrom": "HC04_A01",
        "window_start": str(start),
        "window_end": str(end),
    }
    for column in REQUIRED_COLUMNS:
        values.setdefault(column, "0.5")
    return values


def many(n=1000, first=0, comparison="a_vs_b"):
    """dynamic k needs at least 1,000 complete windows."""
    return [row(20000 * i, 20000 * i + 100000, comparison) for i in range(first, first + n)]


def write_table(path: Path, rows, columns=REQUIRED_COLUMNS):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=columns, delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def test_validate_background_returns_scale_audit(tmp_path):
    path = tmp_path / "background.tsv"
    write_table(path, [*many(), row(20000, 120000, "c_vs_d")])
    audit = validate_background(path, SCALE, knn_k_cap=10000)
    assert audit["row_count"] == 1001
    assert audit["valid_knn_rows"] == 1001
    assert audit["resolution_bp"] == 4000
    assert audit["window_bins"] == 25
    assert audit["step_bins"] == 5


def test_validate_background_accepts_the_existing_partial_tail_rule(tmp_path):
    path = tmp_path / "background.tsv"
    write_table(path, [row(20000, 67999), *many(first=2)])
    assert validate_background(path, SCALE, knn_k_cap=10000)["row_count"] == 1001


@pytest.mark.parametrize(
    ("rows", "message"),
    [
        ([row(1, 100001)], "not on the 20000 bp step grid"),
        ([row(0, 40000)], "window length 40000 is outside"),
        ([row(), row()], "duplicate logical background row"),
        ([{**row(), "MSE": "nan"}], "valid KNN rows 0 is smaller than k 1000"),
    ],
)
def test_validate_background_rejects_invalid_rows(tmp_path, rows, message):
    path = tmp_path / "background.tsv"
    write_table(path, rows)
    with pytest.raises(ValueError, match=message):
        validate_background(path, SCALE, knn_k_cap=10000)


def test_validate_background_rejects_missing_columns(tmp_path):
    path = tmp_path / "background.tsv"
    write_table(path, [row()], columns=["chrom", "window_start", "window_end"])
    with pytest.raises(ValueError, match="background missing columns"):
        validate_background(path, SCALE, knn_k_cap=10000)


def test_cli_rejects_zero_step_bins_before_validating_rows(tmp_path):
    background = tmp_path / "background.tsv"
    audit = tmp_path / "audit.json"
    write_table(background, [row()])

    result = subprocess.run(
        [
            sys.executable,
            "scripts/validate_knn_background.py",
            "--background",
            str(background),
            "--resolution-bp",
            "4000",
            "--window-bins",
            "25",
            "--step-bins",
            "0",
            "--knn-k-cap",
            "10000",
            "--out",
            str(audit),
        ],
        capture_output=True,
        cwd=Path(__file__).parents[2],
        text=True,
    )

    assert result.returncode == 2
    assert "argument --step-bins: must be a positive integer" in result.stderr
    assert "ZeroDivisionError" not in result.stderr
    assert not audit.exists()


def test_cli_writes_the_scale_audit(tmp_path):
    background = tmp_path / "background.tsv"
    audit = tmp_path / "audit.json"
    write_table(background, many())

    result = subprocess.run(
        [
            sys.executable,
            "scripts/validate_knn_background.py",
            "--background",
            str(background),
            "--resolution-bp",
            "4000",
            "--window-bins",
            "25",
            "--step-bins",
            "5",
            "--knn-k-cap",
            "10000",
            "--out",
            str(audit),
        ],
        capture_output=True,
        cwd=Path(__file__).parents[2],
        text=True,
    )

    assert result.returncode == 0
    assert json.loads(audit.read_text()) == {
        "background_file": str(background.resolve()),
        "background_mode": "knn",
        "valid_rows": 1000,
        "below_knn_floor": False,
        "empirical_p_resolution": 1 / 1001,
        "observed_window_lengths_bp": [100000],
        "resolution_bp": 4000,
        "row_count": 1000,
        "dynamic_k": 1000,
        "meets_window_minimum": False,
        "step_bins": 5,
        "step_size_bp": 20000,
        "valid_knn_rows": 1000,
        "window_bins": 25,
        "window_size_bp": 100000,
    }


def test_cli_preserves_an_existing_audit_after_validation_failure(tmp_path):
    background = tmp_path / "background.tsv"
    audit = tmp_path / "audit.json"
    previous_audit = '{"previous": true}\n'
    write_table(background, [row(0, 40000)])
    audit.write_text(previous_audit)

    result = subprocess.run(
        [
            sys.executable,
            "scripts/validate_knn_background.py",
            "--background",
            str(background),
            "--resolution-bp",
            "4000",
            "--window-bins",
            "25",
            "--step-bins",
            "5",
            "--knn-k-cap",
            "10000",
            "--out",
            str(audit),
        ],
        capture_output=True,
        cwd=Path(__file__).parents[2],
        text=True,
    )

    assert result.returncode == 1
    assert "window length 40000 is outside" in result.stderr
    assert audit.read_text() == previous_audit
