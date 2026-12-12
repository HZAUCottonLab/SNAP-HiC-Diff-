from pathlib import Path
import subprocess
import sys

import pandas as pd


REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "prepare_meltron_intervals.py"


def test_prepare_intervals_maps_window_coordinates_and_significant_metric_count(tmp_path):
    enriched = tmp_path / "knn_enriched.tsv"
    enriched.write_text(
        "chrom\twindow_id\twindow_start\twindow_end\tMSE_empirical_pvalue\t"
        "resolution_bp\twindow_bins\twindow_size_bp\tstep_bins\tstep_size_bp\n"
        "HC04_A01\t6\t192000\t492000\t0.001\t4000\t75\t300000\t15\t60000\n"
        "HC04_A01\t7\t492000\t792000\t0.9\t4000\t75\t300000\t15\t60000\n"
    )
    intervals = tmp_path / "comparison_intervals.tsv"

    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--enriched",
            str(enriched),
            "--out",
            str(intervals),
            "--min-significant",
            "1",
            "--fdr-threshold",
            "0.05",
        ],
        text=True,
        capture_output=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    assert pd.read_csv(intervals, sep="\t").to_dict("records") == [
        {"chrom": "HC04_A01", "start": 192000, "end": 492000, "ID": "r4000_w75_HC04_A01_6"}
    ]
    interval_map = pd.read_csv(
        tmp_path / "comparison_interval_map.tsv", sep="\t"
    )
    assert interval_map.to_dict("records") == [
        {
            "chrom": "HC04_A01",
            "interval_start": 192000,
            "interval_end": 492000,
            "window_start": 192000,
            "window_end": 492000,
            "window_id": 6,
            "ID": "r4000_w75_HC04_A01_6",
            "n_significant": 1,
            "resolution_bp": 4000,
            "window_bins": 75,
            "window_size_bp": 300000,
            "step_bins": 15,
            "step_size_bp": 60000,
        }
    ]



def test_prepare_empty_intervals_keeps_interval_map_schema(tmp_path):
    enriched = tmp_path / "knn_enriched.tsv"
    enriched.write_text(
        "chrom\twindow_id\twindow_start\twindow_end\tMSE_empirical_pvalue\t"
        "resolution_bp\twindow_bins\twindow_size_bp\tstep_bins\tstep_size_bp\n"
        "HC04_A01\t6\t192000\t492000\t0.9\t4000\t75\t300000\t15\t60000\n"
    )
    intervals = tmp_path / "comparison_intervals.tsv"

    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--enriched",
            str(enriched),
            "--out",
            str(intervals),
            "--min-significant",
            "1",
            "--fdr-threshold",
            "0.05",
        ],
        text=True,
        capture_output=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    interval_map = pd.read_csv(
        tmp_path / "comparison_interval_map.tsv", sep="\t"
    )
    assert list(interval_map.columns) == [
        "resolution_bp",
        "window_bins",
        "window_size_bp",
        "step_bins",
        "step_size_bp",
        "chrom",
        "interval_start",
        "interval_end",
        "window_start",
        "window_end",
        "window_id",
        "ID",
        "n_significant",
    ]
