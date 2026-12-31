from pathlib import Path
import sys

import pandas as pd
import pytest


REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from locus_heatmap_common import BATCH_COLUMNS, assign_batches, sort_loci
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
        "point_state": "gained_in_B",
        "point_source": "summit",
        "point_bp": 1_000_000 + index * 4000,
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
    del row["evidence_tier"]
    path = write_loci(tmp_path / "loci.tsv", [row])
    with pytest.raises(ValueError, match="evidence_tier"):
        load_primary(path)


def test_missing_point_state_is_named(tmp_path):
    row = locus_row(0)
    del row["point_state"]
    path = write_loci(tmp_path / "loci.tsv", [row])
    with pytest.raises(ValueError, match="point_state"):
        load_primary(path)


def test_batches_are_stratified_across_states(tmp_path):
    rows = []
    for i in range(12):
        r = locus_row(i)
        r["point_state"] = ["strengthened_in_B", "weakened_in_B", "lost_in_B",
                            "gained_in_B", "not_at_boundary", "gained_in_B"][i % 6]
        rows.append(r)
    batches = build_batches(load_primary(write_loci(tmp_path / "l.tsv", rows)),
                            tmp_path / "out", ("png",), 4)
    first = set(batches.loc[batches.batch_id == "b0000", "point_state"])
    assert {"strengthened_in_B", "weakened_in_B", "lost_in_B", "gained_in_B"} <= first


def test_unknown_state_is_rejected(tmp_path):
    row = locus_row(0)
    row["point_state"] = "complex"
    with pytest.raises(ValueError, match="unknown point_state"):
        load_primary(write_loci(tmp_path / "l.tsv", [row]))


def test_states_absent_from_this_dataset_are_accepted(tmp_path):
    for state in ("shifted_in_B", "boundary_in_both"):
        row = locus_row(0)
        row["point_state"] = state
        assert len(load_primary(write_loci(tmp_path / f"{state}.tsv", [row]))) == 1


def test_point_bp_survives_batching(tmp_path):
    rows = [locus_row(0), locus_row(1)]
    rows[1]["point_bp"] = 2_345_678
    batches = build_batches(load_primary(write_loci(tmp_path / "l.tsv", rows)),
                            tmp_path / "out", ("png",), 50)
    assert 2_345_678 in set(batches["point_bp"])


def test_first_batch_mixes_states_when_input_is_blocked(tmp_path):
    rows = []
    for i in range(6):
        r = locus_row(i)
        r["point_state"] = "strengthened_in_B"
        rows.append(r)
    for i, state in enumerate(
        ["weakened_in_B", "lost_in_B", "gained_in_B", "not_at_boundary", "lost_in_B", "gained_in_B"],
        start=6,
    ):
        r = locus_row(i)
        r["point_state"] = state
        rows.append(r)
    batches = build_batches(load_primary(write_loci(tmp_path / "l.tsv", rows)),
                            tmp_path / "out", ("png",), 4)
    first = set(batches.loc[batches.batch_id == "b0000", "point_state"])
    assert {"strengthened_in_B", "weakened_in_B", "lost_in_B", "gained_in_B"} <= first


def test_mixed_states_keep_ceil_batch_count(tmp_path):
    """Uneven states must not inflate the job count past ceil(N / per_batch)."""
    weights = [40, 30, 25, 22, 5, 8, 7]
    rows = []
    index = 0
    for state, weight in zip(
        ["strengthened_in_B", "weakened_in_B", "lost_in_B", "gained_in_B",
         "shifted_in_B", "boundary_in_both", "not_at_boundary"],
        weights,
    ):
        for _ in range(weight):
            row = locus_row(index)
            row["point_state"] = state
            rows.append(row)
            index += 1
    primary = load_primary(write_loci(tmp_path / "l.tsv", rows))
    batches = assign_batches(sort_loci(primary), 50)
    assert len(batches) == 137
    assert batches["batch_id"].nunique() == 3
    assert batches["batch_id"].value_counts().sort_index().tolist() == [50, 50, 37]
    assert batches["batch_id"].drop_duplicates().tolist() == ["b0000", "b0001", "b0002"]
    plots = build_batches(primary, tmp_path / "out", ("png",), 50)
    assert plots["batch_id"].value_counts().sort_index().tolist() == [50, 50, 22]
    assert not plots.point_state.isin(["not_at_boundary", "boundary_in_both"]).any()


def test_batch_ids_stay_contiguous_when_states_are_unequal(tmp_path):
    rows = []
    for i in range(11):
        r = locus_row(i)
        r["point_state"] = "strengthened_in_B" if i < 9 else "lost_in_B"
        rows.append(r)
    batches = build_batches(load_primary(write_loci(tmp_path / "l.tsv", rows)),
                            tmp_path / "out", ("png",), 4)
    ids = batches["batch_id"].drop_duplicates().tolist()
    assert ids == ["b{:04d}".format(i) for i in range(len(ids))]
    assert batches.groupby("batch_id").size().min() > 0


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
    assert png.parent.parent.name == "gained_in_B"
    assert png.suffix == ".png"
    assert batches.loc[0, "pdf"].endswith(".pdf")
