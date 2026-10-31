from pathlib import Path
import sys
import pandas as pd
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))


def test_fifty_one_loci_make_two_batches():
    from locus_heatmap_common import assign_batches
    frame = pd.DataFrame(dict(point_state=["lost_in_B"] * 51))
    assert assign_batches(frame, 50).groupby("batch_id").size().tolist() == [50, 1]
    assert assign_batches(frame.iloc[:0], 50).empty


def test_regression_rejects_classification_change(tmp_path):
    from cohort_acceptance import compare_numeric_tables
    old = tmp_path / "old.tsv"; new = tmp_path / "new.tsv"
    old.write_text("id\tvalue\tpoint_state\n1\t0.5\tlost_in_B\n")
    new.write_text("id\tvalue\tpoint_state\n1\t0.500000000001\tlost_in_B\n")
    compare_numeric_tables(old, new)
    new.write_text("id\tvalue\tpoint_state\n1\t0.5\tgained_in_B\n")
    with pytest.raises(ValueError, match="regression"):
        compare_numeric_tables(old, new)
