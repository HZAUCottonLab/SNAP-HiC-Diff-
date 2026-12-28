from pathlib import Path
import subprocess
import sys

import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = REPO_ROOT / "scripts" / "merge_meltron_scores.py"


def write_tsv(path: Path, frame: pd.DataFrame) -> None:
    frame.to_csv(path, sep="\t", index=False)


def test_merger_accepts_real_meltron_directional_score_columns(tmp_path):
    decond = tmp_path / "decond.tsv"
    condens = tmp_path / "condens.tsv"
    interval_map = tmp_path / "interval_map.tsv"
    output = tmp_path / "merged.tsv"

    write_tsv(
        decond,
        pd.DataFrame(
            {
                "chrom": ["HC04_A01"],
                "start": [0],
                "end": [4000],
                "ID": ["r4000_w25_HC04_A01_1"],
                "melting_score": [2.5],
                "perc_na_or_missing_ref": [0.1],
                "perc_na_or_missing_inp": [0.2],
            }
        ),
    )
    write_tsv(
        condens,
        pd.DataFrame(
            {
                "chrom": ["HC04_A01"],
                "start": [0],
                "end": [4000],
                "ID": ["r4000_w25_HC04_A01_1"],
                "compaction_score": [4.0],
                "perc_na_or_missing_ref": [0.3],
                "perc_na_or_missing_inp": [0.4],
            }
        ),
    )
    write_tsv(
        interval_map,
        pd.DataFrame(
            {
                "ID": ["r4000_w25_HC04_A01_1"],
                "window_id": [1], "n_significant_metrics": [3],
                "resolution_bp": [4000], "window_bins": [25],
                "window_size_bp": [100000], "step_bins": [5],
                "step_size_bp": [20000], "window_start": [0], "window_end": [4000],
            }
        ),
    )

    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--comparison",
            "H1398_vs_L134",
            "--decondensation",
            str(decond),
            "--condensation",
            str(condens),
            "--interval-map",
            str(interval_map),
            "--out",
            str(output),
        ],
        check=True,
    )

    merged = pd.read_csv(output, sep="\t")
    assert merged.loc[0, "meltron_melting_score"] == 2.5
    assert merged.loc[0, "meltron_compaction_score"] == 4.0
    assert merged.loc[0, "meltron_best_score"] == 4.0
    assert merged.loc[0, "meltron_best_direction"] == "condensation"
    assert merged.loc[0, "ID"] == "r4000_w25_HC04_A01_1"
    assert merged.loc[0, "n_significant_metrics"] == 3
    assert merged.loc[0, ["resolution_bp", "window_bins", "window_start", "window_end"]].tolist() == [4000, 25, 0, 4000]
