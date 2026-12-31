"""Boundary direction from the change in boundary strength (section 5.3)."""
import inspect
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import annotate_is_change_boundaries as annotate
import boundary_strength_state as bss
import call_is_change_loci as caller
import is_boundary_point_state as point
import locus_heatmap_common
import verify_locus_heatmap_provenance as provenance
from is_boundary_io import BOUNDARY_EVENT_COLUMNS, UNIFIED_BOUNDARY_COLUMNS, read_unified_boundaries

SCALES = (32000, 60000, 92000, 120000, 152000, 180000, 212000, 240000, 272000, 300000)
X = 60


def track(depth=0.0, n_bins=121, x=X, half_width=3):
    """Flat IS with a valley (depth > 0) or a peak (depth < 0) at bin x."""
    values = np.zeros((n_bins, 10))
    values[max(0, x - half_width):x + half_width + 1] = -depth
    return values


def call(depth_a, depth_b, **kwargs):
    row = bss.summit_state(track(depth_a), track(depth_b), X, **kwargs)
    return row["boundary_state"], row["insulation_direction"]


# ── formula ──────────────────────────────────────────────────────────────────

def test_boundary_strength_matches_the_written_formula():
    values = np.random.default_rng(1).normal(size=(121, 10))
    values[40, 3] = np.nan
    flank = np.concatenate([values[X - 25:X - 5], values[X + 6:X + 26]])
    assert bss.boundary_strength(values, X) == pytest.approx(
        np.nanmedian(flank) - np.nanmedian(values[X]))
    near = values.copy()
    near[X - 5:X] = near[X + 1:X + 6] = 99     # 1..5 bins away are not flank
    near[X - 26] = near[X + 26] = 99
    assert bss.boundary_strength(near, X) == bss.boundary_strength(values, X)


@pytest.mark.parametrize("depth_a, depth_b, state, direction", [
    (0.5, 0.0, "lost_in_B", "weaker_in_B"),
    (0.0, 0.5, "gained_in_B", "stronger_in_B"),
    (0.5, 0.3, "weakened_in_B", "weaker_in_B"),
    (0.3, 0.5, "strengthened_in_B", "stronger_in_B"),
    (0.5, 0.48, "boundary_in_both", ""),
    (0.0, 0.0, "not_at_boundary", ""),
    (-0.5, 0.0, "not_at_boundary", ""),       # a TAD interior flattening: the v1 error
    (0.0, -0.5, "not_at_boundary", ""),
])
def test_states(depth_a, depth_b, state, direction):
    assert call(depth_a, depth_b) == (state, direction)


@pytest.mark.parametrize("a, b, state", [
    (0.099, 0.101, "boundary_in_both"), (0.101, 0.099, "boundary_in_both"),
    (0.1, 0.3, "strengthened_in_B"), (0.0999, 0.3, "gained_in_B"),
    (0.3, 0.1, "weakened_in_B"), (0.3, 0.0999, "lost_in_B"),
    (0.0999, 0.0999, "not_at_boundary"), (0.25, 0.5, "strengthened_in_B")])
def test_threshold_edges(a, b, state):
    assert bss.classify_state(a, b, True)[0] == state


def test_delta_equal_to_the_threshold_is_unresolved_and_the_threshold_is_configurable():
    assert bss.classify_state(0.5, 0.25, True, delta=0.25) == ("boundary_in_both", "")
    assert bss.classify_state(0.5, 0.25, True, delta=0.2) == ("weakened_in_B", "weaker_in_B")
    assert bss.classify_state(0.5, 0.0, False) == ("not_at_boundary", "")


def test_swapping_the_samples_mirrors_the_state():
    mirror = {"gained_in_B": "lost_in_B", "lost_in_B": "gained_in_B",
              "strengthened_in_B": "weakened_in_B", "weakened_in_B": "strengthened_in_B"}
    rng = np.random.default_rng(4)
    for a, b in rng.uniform(-0.3, 0.6, (200, 2)):
        forward = bss.summit_state(track(a), track(b), X)
        backward = bss.summit_state(track(b), track(a), X)
        assert backward["boundary_state"] == mirror.get(forward["boundary_state"], forward["boundary_state"])
        assert backward["delta_bs"] == -forward["delta_bs"]


def test_a_constant_shift_of_one_sample_changes_nothing():
    base = bss.summit_state(track(0.5), track(0.2), X)
    moved = bss.summit_state(track(0.5), track(0.2) + 3.0, X)
    assert moved["boundary_state"] == base["boundary_state"]
    assert moved["delta_bs"] == pytest.approx(base["delta_bs"])


# ── evaluable loci ───────────────────────────────────────────────────────────

@pytest.mark.parametrize("x, ok", [(24, False), (25, True), (95, True), (96, False)])
def test_chromosome_edges(x, ok):
    assert bss.evaluable(np.zeros((121, 10)), x) is ok


@pytest.mark.parametrize("finite, ok", [(7, False), (8, True)])
def test_scales_at_the_locus(finite, ok):
    values = track(0.5)
    values[X, finite:] = np.nan
    assert bss.evaluable(values, X) is ok


@pytest.mark.parametrize("missing", [np.nan, np.inf])
@pytest.mark.parametrize("side", [slice(X - 25, X - 5), slice(X + 6, X + 26)])
@pytest.mark.parametrize("finite, ok", [(159, False), (160, True)])
def test_each_flank_needs_80_percent_of_its_200_cells(side, finite, ok, missing):
    values = track(0.5)
    flank = values[side].ravel()
    flank[finite:] = missing
    values[side] = flank.reshape(20, 10)
    assert bss.evaluable(values, X) is ok      # the other flank is complete
    for pair in ((values, track(0.0)), (track(0.0), values)):
        row = bss.summit_state(*pair, X)
        assert row["direction_evaluable"] is ok
        if not ok:
            assert np.isnan([row["bs_a"], row["bs_b"], row["delta_bs"]]).all()
            assert (row["boundary_state"], row["insulation_direction"]) == ("not_at_boundary", "")
        else:
            assert np.isfinite([row["bs_a"], row["bs_b"], row["delta_bs"]]).all()


# ── configuration ────────────────────────────────────────────────────────────

def test_thresholds_come_from_one_config_section():
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    assert config["is_change"]["boundary_strength"] == {"tau": 0.1, "delta_threshold": 0.05}
    assert bss.parse_boundary_strength(config) == bss.BoundaryStrengthSettings(0.1, 0.05)
    config["is_change"]["boundary_strength"]["delta_threshold"] = 0.08
    assert bss.parse_boundary_strength(config).delta == 0.08


@pytest.mark.parametrize("section", [
    None, {}, {"tau": 0.1}, {"tau": 0.2, "delta_threshold": 0.05}, {"tau": 0.1, "delta_threshold": -1},
    {"tau": 0.1, "delta_threshold": True}, {"tau": 0.1, "delta_threshold": float("nan")},
    {"tau": 0.1, "delta_threshold": 0.05, "extra": 1}])
def test_bad_thresholds_are_rejected(section):
    config = {"is_change": {} if section is None else {"boundary_strength": section}}
    with pytest.raises(ValueError, match="boundary_strength"):
        bss.parse_boundary_strength(config)


# ── caller output ────────────────────────────────────────────────────────────

def cluster(event_type="transition", summit=X * 4000.0, start=236000, end=248000):
    return {"chrom": "chr1", "event_start": start, "event_end": end, "summit": summit,
            "event_type": event_type, "confidence_tier": "primary", "support_scale_bands": "small,medium",
            "support_scales": "32000,120000", "max_amplitude_percentile": 0.99,
            "max_transition_percentile": 0.99, "max_pulse_percentile": 0.5}


@pytest.fixture
def run_caller(monkeypatch):
    def run(is_a, is_b, clusters, region=(200000, 280000), boundary=None):
        monkeypatch.setattr(caller, "_event_rows_for_region",
                            lambda *args: (pd.DataFrame(clusters), [], {}))
        monkeypatch.setattr(caller, "recover_residual_events",
                            lambda residuals, *args: {key: pd.DataFrame() for key in residuals})
        n = len(is_a)
        starts = np.arange(n) * 4000

        def index(values):
            return caller.index_is_track(pd.concat([
                pd.DataFrame({"chrom": "chr1", "start": starts, "IS_distance": scale, "IS": values[:, i]})
                for i, scale in enumerate(SCALES)]))
        bins = pd.DataFrame({"chrom": "chr1", "start": starts, "available": True})
        regions = pd.DataFrame([{"region_id": 1, "chrom": "chr1",
                                 "region_start": region[0], "region_end": region[1]}])
        config = yaml.safe_load((REPO / "config/config.yaml").read_text())
        settings = caller.parse_is_change_settings(config, caller.parse_cworld_is_settings(config))
        extra = {} if boundary is None else {"boundary": boundary}
        return caller.output_rows(regions, settings, index(is_a), index(is_b), bins, bins, "A_vs_B", **extra)[0]
    return run


def test_the_caller_writes_strength_columns_last(run_caller):
    result = run_caller(track(0.5), track(0.0), [cluster()])
    assert tuple(result.columns[-5:]) == bss.BOUNDARY_STATE_COLUMNS == (
        "bs_a", "bs_b", "delta_bs", "direction_evaluable", "boundary_state")
    row = result.iloc[0]
    assert (row["bs_a"], row["bs_b"], row["delta_bs"]) == (0.5, 0.0, -0.5)
    assert row["direction_evaluable"] and row["boundary_state"] == "lost_in_B"
    assert row["insulation_direction"] == "weaker_in_B"
    assert not hasattr(caller, "INSULATION_DIRECTION")


def test_the_caller_uses_the_configured_threshold(run_caller):
    result = run_caller(track(0.5), track(0.3), [cluster()], boundary=bss.BoundaryStrengthSettings(0.1, 0.3))
    assert result.loc[0, "boundary_state"] == "boundary_in_both"


def test_broad_shift_never_gets_a_direction(run_caller, tmp_path):
    # A real loss sits exactly on event_start; it must not be borrowed.
    result = run_caller(track(0.5), track(0.0), [cluster("broad_shift", np.nan, start=X * 4000)])
    row = result.iloc[0]
    assert row[["bs_a", "bs_b", "delta_bs"]].isna().all()
    assert not row["direction_evaluable"] and row["boundary_state"] == "not_at_boundary"
    assert row["insulation_direction"] == ""
    paths = [tmp_path / name for name in ("p", "q", "m")]
    caller.atomic_write(result, result.iloc[:0], pd.DataFrame(columns=caller.MASK_COLUMNS), paths)
    text = pd.read_csv(paths[0], sep="\t", dtype=str, keep_default_na=False).iloc[0]
    assert text[["bs_a", "bs_b", "delta_bs"]].tolist() == ["", "", ""]
    assert text["direction_evaluable"] == "False"


def test_the_candidate_region_does_not_truncate_the_flanks(run_caller):
    rng = np.random.default_rng(8)
    is_a, is_b = track(0.5) + rng.normal(0, 0.05, (121, 10)), track(0.0) + rng.normal(0, 0.05, (121, 10))
    row = run_caller(is_a, is_b, [cluster()], region=(X * 4000, X * 4000 + 4000)).iloc[0]
    assert row["bs_a"] == bss.boundary_strength(is_a, X) and row["bs_b"] == bss.boundary_strength(is_b, X)


def test_missing_track_rows_are_missing_values_not_shifted_bins(run_caller):
    is_a = track(0.5)
    is_a[30:33] = np.nan
    row = run_caller(is_a, track(0.0), [cluster()]).iloc[0]
    assert row["bs_a"] == 0.5
    short = run_caller(track(0.5, n_bins=80), track(0.0, n_bins=80), [cluster()]).iloc[0]
    assert not short["direction_evaluable"]    # the right flank would leave the chromosome


# ── point layer ──────────────────────────────────────────────────────────────

BOUNDARIES = [("chr1", 236000, 244000, "U1", 240000, "matched", "raw,balanced", "R1", "B1", "4000", 1, 2, "")]


def locus_frame(depths=((0.5, 0.0),), start=X, **updates):
    rows = []
    for number, (a, b) in enumerate(depths):
        row = {"comparison": "A_vs_B", "region_id": "r1", "chrom": "chr1",
               "event_start": (start + number) * 4000 - 4000, "event_end": (start + number) * 4000 + 4000,
               "summit": float((start + number) * 4000), "is_change_type": "transition",
               "rank_within_region": number + 1, "discovery_mode": "original", "refinement_direction": "valley",
               **bss.summit_state(track(a), track(b), X)}
        rows.append({**row, **updates})
    return pd.DataFrame(rows)


def attach(frame, boundaries=BOUNDARIES):
    table = pd.DataFrame(boundaries, columns=UNIFIED_BOUNDARY_COLUMNS)
    return point.attach_point_state(frame, table, table, "A", "B", "A_vs_B", 4000, 12000)


def test_tad_overlap_is_provenance_and_never_the_state():
    frame = locus_frame([(0.5, 0.0), (0.0, 0.5), (0.5, 0.3), (0.3, 0.5), (0.5, 0.5), (0.0, 0.0)])
    with_tads, _ = attach(frame)
    without, _ = attach(frame, [])
    expected = ["lost_in_B", "gained_in_B", "weakened_in_B", "strengthened_in_B",
                "boundary_in_both", "not_at_boundary"]
    assert with_tads["point_state"].tolist() == without["point_state"].tolist() == expected
    assert with_tads.loc[0, "point_at_boundary_a"] and not without.loc[0, "point_at_boundary_a"]


def test_neighbouring_loss_and_gain_are_never_renamed_a_shift():
    result, _ = attach(locus_frame([(0.5, 0.0), (0.0, 0.5)]))
    assert result["point_state"].tolist() == ["lost_in_B", "gained_in_B"]
    assert result["point_shift_partner"].tolist() == ["", ""]
    assert not hasattr(point, "mark_shifts") and not hasattr(point, "classify_point")
    assert "shifted_in_B" not in inspect.getsource(point) + inspect.getsource(caller) + inspect.getsource(bss)
    assert "shifted_in_B" in inspect.getsource(locus_heatmap_common)    # old tables stay readable


def test_the_point_layer_refuses_tables_without_a_valid_state():
    with pytest.raises(KeyError, match="boundary_state"):
        attach(locus_frame().drop(columns="boundary_state"))
    for state in ("shifted_in_B", "", np.nan):
        with pytest.raises(ValueError, match="boundary_state"):
            attach(locus_frame(boundary_state=state))


def test_annotation_tells_v1_tables_to_be_rerun(tmp_path):
    path = tmp_path / "v1.tsv"
    columns = [c for c in caller.PRIMARY_COLUMNS if c not in bss.BOUNDARY_STATE_COLUMNS]
    pd.DataFrame(columns=columns).to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match="bs_a.*rerun call_is_change_loci"):
        annotate._read_loci(path)


def test_annotation_reads_strengths_exactly(tmp_path):
    values = np.random.default_rng(5).normal(0.1, 1e-3, 500)
    frame = pd.DataFrame("", index=range(500), columns=caller.PRIMARY_COLUMNS).assign(bs_a=values)
    frame.to_csv(tmp_path / "loci.tsv", sep="\t", index=False)
    np.testing.assert_array_equal(annotate._read_loci(tmp_path / "loci.tsv")["bs_a"], values)


# ── provenance v2 ────────────────────────────────────────────────────────────

@pytest.fixture
def published(tmp_path, monkeypatch):
    monkeypatch.setattr(provenance, "REPO", tmp_path)
    (tmp_path / "data").mkdir()
    pd.DataFrame({"sample_id": ["A", "B"], "cool_uri": ["a.mcool", "b.mcool"]}).to_csv(
        tmp_path / "data/manifest_mcool.tsv", sep="\t", index=False)
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    config["tad"]["badregionfilter"] = False
    config_path = tmp_path / "config.yaml"
    config_path.write_text(yaml.safe_dump(config))
    unified = {}
    for side in "ab":
        unified[side] = str(tmp_path / f"{side}.tsv")
        pd.DataFrame(BOUNDARIES, columns=UNIFIED_BOUNDARY_COLUMNS).to_csv(unified[side], sep="\t", index=False)
    boundaries = {side: read_unified_boundaries(path) for side, path in unified.items()}
    broad = locus_frame([(0.5, 0.5)], start=90, summit=np.nan, is_change_type="broad_shift",
                        **bss.blank_state())
    frame = pd.concat([locus_frame([(0.5, 0.0), (1 / 3, 0.7)]), broad], ignore_index=True)
    annotated, mapping = attach(frame)
    paths = {name: str(tmp_path / f"{name}.tsv") for name in
             ("primary", "preliminary", "point_map", "events", "matching_qc")}
    annotated.to_csv(paths["primary"], sep="\t", index=False)
    annotated.iloc[:0].to_csv(paths["preliminary"], sep="\t", index=False)
    mapping.to_csv(paths["point_map"], sep="\t", index=False)
    pd.DataFrame(columns=BOUNDARY_EVENT_COLUMNS).to_csv(paths["events"], sep="\t", index=False)
    pd.DataFrame({"metric": ["jitter_threshold_bp"], "value": [12000]}).to_csv(
        paths["matching_qc"], sep="\t", index=False)
    return paths, boundaries, config_path, unified


def verify(published, **kwargs):
    paths, boundaries, *_ = published
    return provenance.verify_compatibility(paths, boundaries, "A_vs_B", ("A", "B"), 4000, 12000, **kwargs)


def test_a_v2_table_verifies(published):
    assert verify(published) == []


@pytest.mark.parametrize("column, value, message", [
    ("boundary_state", "gained_in_B", "boundary_state disagrees"),
    ("bs_b", "0.9", "delta_bs disagrees"),
    ("delta_bs", "0.1", "delta_bs disagrees"),
    ("direction_evaluable", "", "direction_evaluable must be True or False"),
    ("direction_evaluable", "False", "boundary_state disagrees")])
def test_an_edited_row_is_refused(published, column, value, message):
    path = published[0]["primary"]
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    frame.loc[0, column] = value
    frame.to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match=message):
        verify(published)


def test_verification_uses_the_same_threshold_as_the_caller(published):
    with pytest.raises(ValueError, match="boundary_state disagrees"):
        verify(published, strength=bss.BoundaryStrengthSettings(0.1, 0.6))


def test_v1_tables_and_reports_are_refused(published):
    paths, _, config_path, unified = published
    relevant = provenance.scientific_configuration(config_path, paths["matching_qc"], ("A", "B"))[0]
    assert relevant["boundary_strength"] == {"tau": 0.1, "delta_threshold": 0.05}
    report = {"schema_version": 2, "comparison": "A_vs_B", "sample_a": "A", "sample_b": "B",
              "compatible": True, "point_state_equal": True, "point_map_equal": True, "event_members_equal": True,
              "source_paths": paths, "source_hashes": {k: provenance.sha256(v) for k, v in paths.items()},
              "unified_paths": unified, "unified_sha256": {k: provenance.sha256(v) for k, v in unified.items()},
              "scientific_config_sha256": provenance._json_hash(relevant)}
    path = config_path.with_name("report.json")

    def validate():
        path.write_text(json.dumps(report))
        return provenance.validate_report(path, "A_vs_B", "A", "B", unified["a"], unified["b"], config_path)
    assert set(validate()) == {"a", "b"}
    config = yaml.safe_load(config_path.read_text())
    config["is_change"]["boundary_strength"]["delta_threshold"] = 0.06
    config_path.write_text(yaml.safe_dump(config))
    with pytest.raises(ValueError, match="configuration mismatch"):
        validate()
    report["schema_version"] = 1
    with pytest.raises(ValueError, match="incompatible"):
        validate()
    frame = pd.read_csv(paths["primary"], sep="\t", dtype=str, keep_default_na=False)
    frame.drop(columns=list(bss.BOUNDARY_STATE_COLUMNS)).to_csv(paths["primary"], sep="\t", index=False)
    with pytest.raises(ValueError, match="rerun call_is_change_loci"):
        verify(published)


def test_code_hashes_cover_the_classifier():
    assert provenance.SCHEMA_VERSION == 2
    assert {"boundary_strength_state.py", "call_is_change_loci.py"} <= set(provenance.CODE_FILES)
