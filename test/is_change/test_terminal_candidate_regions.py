"""Exercise chromosome-clipped candidates through the production caller CLI."""
import sys
from pathlib import Path

import cooler
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_call_is_change_loci import (
    run_caller, write_all_scale_is_tracks, write_candidate_regions, write_config,
)
from call_is_change_loci import read_regions


def partial_cooler(root, name, end=639322):
    starts = np.arange(160) * 4000
    ends = starts + 4000
    ends[-1] = end
    bins = pd.DataFrame({"chrom": "chr1", "start": starts, "end": ends,
                         "weight": np.ones(160)})
    pixels = pd.DataFrame({"bin1_id": np.arange(160), "bin2_id": np.arange(160),
                           "count": np.ones(160, dtype=int)})
    path = root / name
    cooler.create_cooler(str(path), bins, pixels, ordered=True)
    return path


def test_cli_accepts_true_terminal_candidate_and_includes_last_bin(tmp_path):
    config = write_config(tmp_path)
    cool_a = partial_cooler(tmp_path, "a.cool")
    cool_b = partial_cooler(tmp_path, "b.cool")
    write_all_scale_is_tracks(tmp_path)
    regions = write_candidate_regions(tmp_path, [(1, "chr1", 636000, 639322)])
    result = run_caller(tmp_path, config, cool_a, cool_b, regions)
    assert result.returncode == 0, result.stderr
    masks = pd.read_csv(tmp_path / "masked.bed", sep="\t", header=None)
    assert set(masks[1]) == {636000}
    assert set(masks[2]) == {639322}
    assert "FLANK_COVERAGE" in set(masks[3])


@pytest.mark.parametrize("start,end", [(0, 633322), (1, 639322), (0, 644000)])
def test_region_reader_rejects_internal_offsets_and_out_of_bounds(tmp_path, start, end):
    path = write_candidate_regions(tmp_path, [(1, "chr1", start, end)])
    with pytest.raises(ValueError):
        read_regions(path, 4000, chrom_sizes={"chr1": 639322})


def test_cli_rejects_disagreeing_sample_chromosome_lengths(tmp_path):
    config = write_config(tmp_path)
    cool_a = partial_cooler(tmp_path, "a.cool")
    cool_b = partial_cooler(tmp_path, "b.cool", end=639323)
    write_all_scale_is_tracks(tmp_path)
    regions = write_candidate_regions(tmp_path, [(1, "chr1", 636000, 639322)])
    result = run_caller(tmp_path, config, cool_a, cool_b, regions)
    assert result.returncode != 0
    assert "chromosome lengths disagree" in result.stderr


def test_without_chromosome_metadata_non_grid_end_is_rejected(tmp_path):
    path = write_candidate_regions(tmp_path, [(1, "chr1", 636000, 639322)])
    with pytest.raises(ValueError, match="align to bin size"):
        read_regions(path, 4000)
