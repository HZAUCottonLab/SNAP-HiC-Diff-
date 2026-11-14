"""Read old caches without changing their existing boundary calls."""
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from is_boundary_errors import ISBoundaryError
from is_boundary_io import (
    UNIFIED_BOUNDARY_COLUMNS, BOUNDARY_VIEW_COLUMNS,
    read_unified_boundaries, read_boundary_views,
)


@pytest.mark.parametrize("columns,reader", [
    (UNIFIED_BOUNDARY_COLUMNS, read_unified_boundaries),
    (BOUNDARY_VIEW_COLUMNS, read_boundary_views),
])
def test_legacy_tie_metadata_is_explicit_and_coordinates_are_unchanged(tmp_path, columns, reader):
    row = dict(sample="S", view="unified", chrom="chr1", start=4000, end=12000,
               unified_boundary_id="b1", center_bp=8000, component_state="simple",
               signal_support="both", raw_boundary_ids="r1", balanced_boundary_ids="b1",
               support_resolutions="4000", n_supporting_resolutions=1, n_source_boundaries=2)
    old = pd.DataFrame([row], columns=[c for c in columns if c != "tie_resolution"])
    path = tmp_path / "legacy.tsv"
    old.to_csv(path, sep="\t", index=False)
    result = reader(path)
    assert tuple(result.columns) == columns
    assert result.tie_resolution.tolist() == ["legacy_unrecorded"]
    assert result[["start", "end", "center_bp"]].iloc[0].tolist() == [4000, 12000, 8000]
    assert result.unified_boundary_id.tolist() == ["b1"]
    old.drop(columns="signal_support").to_csv(path, sep="\t", index=False)
    with pytest.raises(ISBoundaryError):
        reader(path)
