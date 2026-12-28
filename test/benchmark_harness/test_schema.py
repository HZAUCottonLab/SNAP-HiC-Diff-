import numpy as np
import pandas as pd
import pytest

from benchmark import schema
from benchmark.contract import load_contract

SIZES = {"chr1": 1_010_000}
CELL = dict(tool="SNAP-HiC-Diff", tool_version="v2", comparison="a_vs_b", split="null")


def native(points, scores, **extra):
    return pd.DataFrame({"chrom": "chr1", "point_bp": points, "score": scores, "information_resolution": 4000,
                         "native_unit": "boundary_point", "called_default": True, **extra})


def table(frame, track="unified_20kb", **cell):
    return schema.boundary_table(frame, SIZES, track=track, **{**CELL, **cell})


def test_columns_and_order_come_from_the_contract():
    result = table(native([5000], [1.0]))
    wanted = [column["name"] for column in load_contract()["output_schema"]["boundary_calls"]["columns"]]
    assert list(result.columns) == wanted
    assert "information_resolution" in wanted and "point_bp" in wanted


def test_unified_projection_keeps_the_best_of_five_calls():
    result = table(native([2000, 6000, 18000, 22000], [0.2, 0.9, 0.5, 0.4]))
    assert result[["start", "end", "point_bp", "score", "rank"]].values.tolist() == [
        [0, 20000, 10000, 0.9, 1], [20000, 40000, 30000, 0.4, 2]]


def test_native_track_keeps_the_point_and_ties_follow_the_locked_order():
    # same score and bin: larger |delta_bs| wins, missing last, then the smaller point
    frame = native([4100, 4200, 4300, 4400], [1.0] * 4, delta_bs=[np.nan, -0.3, 0.3, 0.1])
    result = table(frame, "native_4kb")
    assert result[["start", "end", "point_bp", "delta_bs"]].values.tolist() == [[4000, 8000, 4200, -0.3]]


def test_equal_scores_are_ranked_by_raw_p_then_coordinate():
    result = table(native([90000, 50000, 10000], [3.0] * 3, pvalue=[0.0, 1e-9, 1e-9]))
    assert result.sort_values("rank")["start"].tolist() == [80000, 0, 40000]


def test_last_partial_bin_and_an_endpoint_at_the_chromosome_end():
    result = table(native([1_010_000], [1.0]))
    assert result[["start", "end"]].values.tolist() == [[1_000_000, 1_010_000]]


@pytest.mark.parametrize("point", [-1, 1_010_001])
def test_points_outside_the_chromosome_are_rejected(point):
    with pytest.raises(schema.SchemaError, match="outside"):
        table(native([point], [1.0]))


def test_null_split_and_missing_values_survive_a_file_round_trip(tmp_path):
    frame = table(native([5000, 45000], [1.0, 2.0]))
    path = schema.write_table(frame, tmp_path / "x.tsv")
    assert "\tnull\t" in path.read_text() and "\tNA\t" in path.read_text()
    again = schema.read_table(path, "boundary")
    assert again["split"].eq("null").all() and again["parent_id"].isna().all()
    assert again["score"].tolist() == [1.0, 2.0]


def test_an_empty_call_set_is_a_valid_file(tmp_path):
    empty = table(native([], []).astype({"point_bp": int}))
    path = schema.write_table(empty, tmp_path / "x.tsv")
    assert len(schema.read_table(path, "boundary")) == 0


@pytest.mark.parametrize("column, value, message", [
    ("change_class", "shifted_in_B", "change_class"),
    ("direction", "up", "direction"),
    ("split", "fold1", "split"),
    ("score", np.inf, "finite"),
    ("pvalue", 1.5, "pvalue"),
    ("rank", 7, "rank"),
    ("start", 4000, "grid"),
    ("point_bp", 5000, "centre"),
    ("change_class", "lost_in_B", "contradicts"),
    ("tool_version", None, "missing"),
])
def test_validator_rejects_contract_violations(column, value, message):
    frame = table(native([5000], [1.0], direction="strengthened_in_B", change_class="gained_in_B"))
    frame[column] = value
    with pytest.raises(schema.SchemaError, match=message):
        schema.validate_boundary(frame)


def test_validator_rejects_duplicate_bins_and_foreign_native_tools():
    frame = table(native([5000], [1.0]))
    with pytest.raises(schema.SchemaError, match="unique_key"):
        schema.validate_boundary(pd.concat([frame, frame.assign(rank=2)], ignore_index=True))
    with pytest.raises(schema.SchemaError, match="no native_4kb"):
        table(native([5000], [1.0]), "native_4kb", tool="DiffDomain")


def domains():
    return pd.DataFrame({"domain_id": ["d1", "d2"], "chrom": "chr1", "start": [100000, 300000],
                         "end": [300000, 500000], "domain_source": ["A", "both"], "score": [5.0, 9.0],
                         "pvalue": [1e-5, 1e-9], "information_resolution": 20000, "called_default": True})


def test_shared_domain_endpoint_keeps_the_best_score():
    result = table(schema.domain_endpoints(domains()), tool="DiffDomain")
    assert result.set_index("start")["score"].to_dict() == {100000: 5.0, 300000: 9.0, 500000: 9.0}
    assert result["derived"].all()
    assert result.set_index("start")["parent_id"][300000] == "d2"


def test_boundary_calls_map_to_domains_within_the_primary_tolerance():
    calls = table(native([325000, 135000], [4.0, 7.0]))  # bin centres 330000 (30 kb away) and 130000
    assert schema.boundaries_to_domains(calls, domains()).empty
    calls = table(native([315000, 135000], [4.0, 7.0]))  # 310000 is within 20 kb of both domains
    derived = schema.boundaries_to_domains(calls, domains())
    assert derived[["domain_id", "score"]].values.tolist() == [["d1", 4.0], ["d2", 4.0]]
    cell = {**CELL, "tool": "TADCompare"}
    assert schema.domain_table(derived, **cell)["derived"].all()


def outcome(**changes):
    record = dict(tool="CHESS", comparison="c", split="null", track="unified_20kb", outcome="oom", exit_code=-9,
                  wall_seconds=1.0, cpu_seconds=1.0, peak_rss_gb=0.1, tool_version="0.3.8", command="x",
                  log_path="l", reason="killed")
    return {**record, **changes}


def test_outcomes_are_logged_once_and_failures_need_a_reason(tmp_path):
    path = tmp_path / "outcomes.tsv"
    schema.record_outcome(path, outcome())
    schema.record_outcome(path, outcome(tool="DiffDomain", outcome="success", exit_code=0, reason=""))
    with pytest.raises(schema.SchemaError, match="already"):
        schema.record_outcome(path, outcome())
    with pytest.raises(schema.SchemaError, match="reason"):
        schema.record_outcome(path, outcome(tool="x", reason=""))
    with pytest.raises(schema.SchemaError, match="invalid outcome"):
        schema.record_outcome(path, outcome(tool="x", outcome="skipped"))
    logged = schema.read_table(path)
    assert logged["split"].tolist() == ["null", "null"]
    expected = [(tool, "c", "null", "unified_20kb") for tool in ("CHESS", "DiffDomain", "TADCompare")]
    assert schema.missing_cells(expected, logged) == [expected[2]]
