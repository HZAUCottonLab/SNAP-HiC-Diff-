from pathlib import Path
import sys

import pandas as pd
import pytest


REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from locus_heatmap_common import BATCH_COLUMNS
from scan_locus_heatmap import build_batches, load_primary


def locus_row(index, tier="primary", region_id=None, rank=None, chrom="chr1"):
    return {
        "comparison": "A__vs__B",
        "region_id": region_id if region_id is not None else 100 + index,
        "chrom": chrom,
        "event_start": 1_000_000 + index * 4000,
        "event_end": 1_000_000 + index * 4000 + 4000,
        "summit": 1_000_000 + index * 4000,
        "is_change_type": "transition",
        "confidence_tier": tier,
        "rank_within_region": rank if rank is not None else 1,
        "position_state": "gained_in_B",
        "strength_state": "not_applicable",
        "evidence_tier": "high",
    }


def write_loci(path, rows):
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


def test_batches_cover_every_locus_exactly_once(tmp_path):
    path = write_loci(tmp_path / "loci.tsv", [locus_row(i) for i in range(137)])
    primary = load_primary(path)
    batches = build_batches(primary, tmp_path / "out", ("png", "pdf"), 50)
    assert len(batches) == 137
    assert list(batches.columns) == list(BATCH_COLUMNS)
    assert batches["locus_id"].is_unique
    assert batches["batch_id"].tolist() == ["b0000"] * 50 + ["b0001"] * 50 + ["b0002"] * 37


def test_batch_count_matches_ceiling(tmp_path):
    path = write_loci(tmp_path / "loci.tsv", [locus_row(i) for i in range(501)])
    primary = load_primary(path)
    batches = build_batches(primary, tmp_path / "out", ("png", "pdf"), 50)
    assert batches["batch_id"].nunique() == 11
    assert (batches["batch_id"] == "b0010").sum() == 1


def test_preliminary_tier_is_excluded(tmp_path):
    rows = [locus_row(0), locus_row(1, tier="single_band_preliminary")]
    path = write_loci(tmp_path / "loci.tsv", rows)
    primary = load_primary(path)
    assert len(primary) == 1
    assert primary["confidence_tier"].tolist() == ["primary"]


def test_two_loci_in_one_region_get_distinct_ids_and_paths(tmp_path):
    rows = [locus_row(0, region_id=7, rank=1), locus_row(1, region_id=7, rank=2)]
    path = write_loci(tmp_path / "loci.tsv", rows)
    primary = load_primary(path)
    batches = build_batches(primary, tmp_path / "out", ("png", "pdf"), 50)
    assert batches["locus_id"].nunique() == 2
    assert batches["png"].nunique() == 2
    assert batches["png"].str.contains("_locus_1").sum() == 1
    assert batches["png"].str.contains("_locus_2").sum() == 1


def test_order_is_deterministic_regardless_of_input_order(tmp_path):
    rows = [locus_row(i) for i in range(10)]
    forward = write_loci(tmp_path / "forward.tsv", rows)
    reverse = write_loci(tmp_path / "reverse.tsv", list(reversed(rows)))
    first = build_batches(load_primary(forward), tmp_path / "a", ("png",), 3)
    second = build_batches(load_primary(reverse), tmp_path / "b", ("png",), 3)
    assert first["locus_id"].tolist() == second["locus_id"].tolist()
    assert first["batch_id"].tolist() == second["batch_id"].tolist()


def test_missing_annotation_columns_are_named(tmp_path):
    row = locus_row(0)
    del row["position_state"]
    path = write_loci(tmp_path / "loci.tsv", [row])
    with pytest.raises(ValueError, match="position_state"):
        load_primary(path)


def test_empty_table_produces_empty_batches(tmp_path):
    path = write_loci(tmp_path / "loci.tsv", [locus_row(0, tier="single_band_preliminary")])
    primary = load_primary(path)
    batches = build_batches(primary, tmp_path / "out", ("png",), 50)
    assert batches.empty
    assert list(batches.columns) == list(BATCH_COLUMNS)


def test_batch_directories_are_relative_to_outdir(tmp_path):
    path = write_loci(tmp_path / "loci.tsv", [locus_row(0)])
    batches = build_batches(load_primary(path), tmp_path / "out", ("png", "pdf"), 50)
    png = Path(batches.loc[0, "png"])
    assert png.parent.name == "b0000"
    assert png.suffix == ".png"
    assert batches.loc[0, "pdf"].endswith(".pdf")
