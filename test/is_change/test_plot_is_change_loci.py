from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import yaml
import pytest
import cooler
import matplotlib.pyplot as plt


REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "plot_is_change_loci.py"
SCALES = (32000, 60000, 92000, 120000, 152000, 180000, 212000, 240000, 272000, 300000)
sys.path.insert(0, str(REPO / "scripts"))
import plot_is_change_loci as plotter
from is_boundary_errors import ISBoundaryError


def test_draw_boundary_support_uses_sample_specific_endpoint():
    figure, axes = plt.subplots(2, 1)
    event = pd.Series({
        "a_start": 100000, "a_end": 108000,
        "b_start": 180000, "b_end": 188000,
        "position_state": "shifted",
    })

    plotter.draw_boundary_support(axes[0], event, "a")
    plotter.draw_boundary_support(axes[1], event, "b")

    assert axes[0].patches[0].get_xy()[0][0] == 100000
    assert axes[1].patches[0].get_xy()[0][0] == 180000
    plt.close(figure)


def test_annotation_plot_selection_keeps_one_representative_per_position_state():
    rows = []
    for index, state in enumerate(("conserved", "gained_in_B", "lost_in_B", "shifted")):
        rows.append({
            "comparison": "A_vs_B", "region_id": index, "chrom": "chr1",
            "event_start": 320000 + index * 4000, "event_end": 324000 + index * 4000,
            "summit": 320000 + index * 4000, "is_change_type": "transition",
            "rank_within_region": 1, "position_state": state,
            "support_scale_bands": "small,medium",
            "max_transition_percentile": 0.99 - index / 100,
            "max_pulse_percentile": 0.99, "max_amplitude_percentile": 0.99,
        })

    selected = plotter.select_plot_loci(pd.DataFrame(rows), diagnostic_plot_top_n=1)

    assert set(selected["position_state"]) == {"conserved", "gained_in_B", "lost_in_B", "shifted"}
    assert selected["region_id"].is_unique


def test_all_region_plot_selection_keeps_every_candidate_region(recovered_primary_row):
    second = {**recovered_primary_row, "region_id": 2, "event_start": 332_000, "event_end": 336_000}
    selected = plotter.select_plot_regions(pd.DataFrame([recovered_primary_row, second]))

    assert selected["region_id"].drop_duplicates().tolist() == [1, 2]


def test_locus_manifest_id_is_stable_when_region_id_is_shared():
    common = pd.Series({
        "comparison": "A_vs_B", "region_id": 1, "chrom": "chr1", "summit": 320000,
        "is_change_type": "transition", "rank_within_region": 1,
    })
    first = common.copy()
    first["event_start"], first["event_end"] = 320000, 324000
    second = common.copy()
    second["event_start"], second["event_end"] = 324000, 328000

    assert plotter.locus_manifest_id(first) != plotter.locus_manifest_id(second)


def test_boundary_figure_draws_endpoints_and_annotation_title(tmp_path):
    locus = {
        "event_start": 320_000, "event_end": 324_000, "summit": 320_000,
        "is_change_type": "transition", "position_state": "shifted",
        "strength_state": "not_applicable",
        "is_consistency_state": "bidirectional_shift_support", "evidence_tier": "high",
    }
    inputs = plot_inputs(tmp_path, pd.DataFrame([locus]))
    boundary_events = pd.DataFrame([{
        "boundary_event_id": "e1", "position_state": "shifted",
        "a_start": 100_000, "a_end": 108_000,
        "b_start": 180_000, "b_end": 188_000,
        "event_span_start": 100_000, "event_span_end": 188_000,
    }])

    figure, heatmap_axes, is_axes = plotter.build_region_figure(
        **inputs, sample_a="H1398", sample_b="L134", boundary_events=boundary_events
    )

    assert heatmap_axes[0].patches[0].get_xy()[0][0] == 100_000
    assert heatmap_axes[1].patches[0].get_xy()[0][0] == 180_000
    assert {patch.get_xy()[0][0] for patch in is_axes[0].patches}.issuperset({100_000, 180_000})
    title = figure._suptitle.get_text()
    assert "position_state=shifted" in title
    assert "strength_state=not_applicable" in title
    assert "is_consistency_state=bidirectional_shift_support" in title
    assert "evidence_tier=high" in title
    labels = {line.get_label() for line in is_axes[0].lines}
    assert {"H1398 (A)", "L134 (B)", "L134 - H1398"}.issubset(labels)
    plt.close(figure)


def test_complex_boundary_support_is_hatched():
    figure, axis = plt.subplots()
    event = pd.DataFrame([{
        "position_state": "complex", "a_start": 100_000, "a_end": 108_000,
        "b_start": 180_000, "b_end": 188_000,
        "event_span_start": 100_000, "event_span_end": 188_000,
    }])

    plotter.draw_boundary_overlays(axis, event, "a")

    assert axis.patches[0].get_hatch() == "//"
    plt.close(figure)


def test_boundary_event_reader_and_annotated_ids_are_validated(tmp_path):
    path = tmp_path / "incomplete-boundary-events.tsv"
    pd.DataFrame({"boundary_event_id": ["e1"]}).to_csv(path, sep="\t", index=False)

    with pytest.raises(ISBoundaryError, match="IS_BOUNDARY_INPUT_SCHEMA_INVALID") as error:
        plotter.read_boundary_events(path)
    assert error.value.context["reason"] == "boundary_events_missing_columns"
    with pytest.raises(ValueError, match="unknown boundary events: missing"):
        plotter.validate_annotation_event_ids(
            pd.DataFrame({"boundary_event_id": ["missing"]}),
            pd.DataFrame({"boundary_event_id": ["e1"]}),
        )


def boundary_event_row(**updates):
    row = {column: "" for column in plotter.BOUNDARY_EVENT_COLUMNS}
    row.update({
        "boundary_event_id": "e1", "position_state": "shifted",
        "a_start": 100_000, "a_end": 108_000,
        "b_start": 180_000, "b_end": 188_000,
        "event_span_start": 100_000, "event_span_end": 188_000,
    })
    row.update(updates)
    return row


@pytest.mark.parametrize("identifier", [np.nan, "   "])
def test_boundary_event_reader_rejects_missing_or_blank_identifiers(tmp_path, identifier):
    path = tmp_path / "boundary-events.tsv"
    pd.DataFrame([boundary_event_row(boundary_event_id=identifier)]).to_csv(
        path, sep="\t", index=False
    )

    with pytest.raises(ISBoundaryError, match="IS_BOUNDARY_INPUT_SCHEMA_INVALID") as error:
        plotter.read_boundary_events(path)

    assert error.value.context["reason"] == "boundary_events_blank_boundary_event_id"


@pytest.mark.parametrize(
    ("updates", "reason"),
    [
        ({"a_start": np.inf}, "boundary_events_a_start_not_finite"),
        ({"event_span_end": np.inf}, "boundary_events_event_span_end_not_finite"),
        ({"a_start": np.nan}, "boundary_events_a_endpoints_partial"),
    ],
)
def test_boundary_event_reader_rejects_nonfinite_or_partial_coordinates(tmp_path, updates, reason):
    path = tmp_path / "boundary-events.tsv"
    pd.DataFrame([boundary_event_row(**updates)]).to_csv(path, sep="\t", index=False)

    with pytest.raises(ISBoundaryError, match="IS_BOUNDARY_INPUT_SCHEMA_INVALID") as error:
        plotter.read_boundary_events(path)

    assert error.value.context["reason"] == reason


def write_config(root):
    config = {
        "meltron": {"cworld_is": {
            "source_resolution_bp": 4000, "is_distances_bp": list(SCALES),
            "ids_divisor": 2, "chrom_job_threads": 1, "merge_job_threads": 1,
        }},
        "is_change": {
            "meltron_score_threshold": 5.0,
            "merge_gap_bp": 0, "context_bp": 300000, "local_radius_bins": 1,
            "min_local_valid_fraction": 2 / 3, "flank_fraction_of_scale": 0.25,
            "min_flank_bins": 2, "min_flank_valid_fraction": 0.80,
            "max_missing_run_bins": 1, "high_percentile": 0.95,
            "broad_percentile": 0.90, "spatial_cluster_tolerance_bp": 12000,
            "min_primary_scale_bands": 2,
            "scale_bands": {
                "small": [32000, 60000, 92000],
                "medium": [120000, 152000, 180000],
                "large": [212000, 240000, 272000, 300000],
            }, "diagnostic_plot_top_n": 1,
        },
    }
    path = root / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def settings_from_config(path):
    config = yaml.safe_load(path.read_text())
    return plotter.parse_is_change_settings(
        config, plotter.parse_cworld_is_settings(config)
    )


def region_row(start=320_000, end=324_000):
    return pd.Series(
        {"region_id": 1, "chrom": "chr1", "region_start": start, "region_end": end}
    )


@pytest.fixture
def recovered_primary_row():
    return {
        "comparison": "A__vs__B", "region_id": 1, "chrom": "chr1",
        "event_start": 324_000, "event_end": 328_000, "summit": 324_000,
        "is_change_type": "recovered_valley", "confidence_tier": "primary",
        "support_scale_bands": "small,medium", "support_scales": "32000,120000",
        "max_amplitude_percentile": 0.99, "max_transition_percentile": 0.99,
        "max_pulse_percentile": 0.1, "broad_shift_length_bp": 0,
        "mask_status": "clean", "coverage_state_summary": "clean", "rank_within_region": 1,
        "discovery_mode": "recovered", "original_summit": 320_000,
        "refinement_status": "recovered", "refinement_direction": "valley",
        "refinement_support_scale_bands": "small,medium",
    }


def write_tracks(root, nan_weight_bin=None):
    starts = np.arange(160) * 4000
    rows_a, rows_b = [], []
    for scale in SCALES:
        values = np.zeros(len(starts))
        values[80:] = 1.0
        rows_a.extend(("chr1", start, scale, 0.0) for start in starts)
        rows_b.extend(("chr1", start, scale, value) for start, value in zip(starts, values))
    columns = ["chrom", "viewpoint", "IS_distance", "IS"]
    for name, rows in (("is_a.tsv", rows_a), ("is_b.tsv", rows_b)):
        pd.DataFrame(rows, columns=columns).to_csv(root / name, sep="\t", index=False)
    bins = pd.DataFrame({"chrom": "chr1", "start": starts, "end": starts + 4000, "weight": 1.0})
    if nan_weight_bin is not None:
        bins.loc[nan_weight_bin, "weight"] = np.nan
    diagonal = pd.DataFrame({"bin1_id": np.arange(len(bins)), "bin2_id": np.arange(len(bins)), "count": 20})
    adjacent = pd.DataFrame({"bin1_id": np.arange(len(bins) - 1), "bin2_id": np.arange(1, len(bins)), "count": 10})
    pixels_a = pd.concat((diagonal, adjacent), ignore_index=True)
    pixels_b = pixels_a.copy()
    pixels_b.loc[pixels_b.bin1_id + 1 == pixels_b.bin2_id, "count"] = 5
    cooler.create_cooler(str(root / "a_iced.cool"), bins, pixels_a, ordered=True)
    cooler.create_cooler(str(root / "b_iced.cool"), bins, pixels_b, ordered=True)
    return {
        "is_a": root / "is_a.tsv", "is_b": root / "is_b.tsv",
        "cool_a": root / "a_iced.cool", "cool_b": root / "b_iced.cool",
    }



def plot_inputs(tmp_path, events):
    config = write_config(tmp_path)
    paths = write_tracks(tmp_path, nan_weight_bin=10)
    settings = settings_from_config(config)
    return {
        "region": region_row(),
        "events": events,
        "track_a": plotter.read_track(paths["is_a"], settings),
        "track_b": plotter.read_track(paths["is_b"], settings),
        "bins_a": plotter.read_balanced_bins([str(paths["cool_a"])], settings.resolution_bp),
        "bins_b": plotter.read_balanced_bins([str(paths["cool_b"])], settings.resolution_bp),
        "coolers_a": plotter.open_coolers_by_chrom([str(paths["cool_a"])], "H1398"),
        "coolers_b": plotter.open_coolers_by_chrom([str(paths["cool_b"])], "L134"),
        "settings": settings,
    }


def test_region_figure_places_two_aligned_contact_heatmaps_above_is_tracks(tmp_path):
    events = pd.DataFrame([{
        "event_start": 320_000, "event_end": 324_000, "summit": 320_000,
        "is_change_type": "transition",
    }])
    inputs = plot_inputs(tmp_path, events)

    figure, heatmap_axes, is_axes = plotter.build_region_figure(
        **inputs, sample_a="H1398", sample_b="L134"
    )

    start, end = plotter.plot_interval(inputs["region"], inputs["settings"])
    assert len(heatmap_axes) == 2
    assert len(is_axes) == 10
    assert all(axis.get_xlim() == (start, end) for axis in (*heatmap_axes, *is_axes))
    assert all(tuple(axis.images[0].get_extent()) == (start, end, end, start) for axis in heatmap_axes)
    assert heatmap_axes[0].images[0].norm.vmax == heatmap_axes[1].images[0].norm.vmax
    assert "H1398" in heatmap_axes[0].get_ylabel()
    assert "L134" in heatmap_axes[1].get_ylabel()
    assert any(np.allclose(line.get_xdata(), [320_000, 320_000]) for line in heatmap_axes[0].lines)
    assert any(np.allclose(line.get_ydata(), [320_000, 320_000]) for line in heatmap_axes[1].lines)
    plt.close(figure)


def test_region_figure_clips_to_the_shared_chromosome_extent(tmp_path):
    events = pd.DataFrame([{
        "event_start": 320_000, "event_end": 324_000, "summit": 320_000,
        "is_change_type": "transition",
    }])
    inputs = plot_inputs(tmp_path, events)
    starts = np.arange(120) * 4000
    bins = pd.DataFrame({"chrom": "chr1", "start": starts, "end": starts + 4000, "weight": 1.0})
    pixels = pd.DataFrame({"bin1_id": np.arange(len(bins)), "bin2_id": np.arange(len(bins)), "count": 1})
    short_cooler = tmp_path / "short_b_iced.cool"
    cooler.create_cooler(str(short_cooler), bins, pixels, ordered=True)
    inputs["coolers_b"] = plotter.open_coolers_by_chrom([str(short_cooler)], "L134")

    figure, heatmap_axes, is_axes = plotter.build_region_figure(
        **inputs, sample_a="H1398", sample_b="L134"
    )

    assert all(axis.get_xlim() == (20_000, 480_000) for axis in (*heatmap_axes, *is_axes))
    assert all(
        tuple(axis.images[0].get_extent()) == (20_000, 480_000, 480_000, 20_000)
        for axis in heatmap_axes
    )
    plt.close(figure)


def test_broad_event_has_vertical_and_horizontal_heatmap_bands(tmp_path):
    events = pd.DataFrame([{
        "event_start": 320_000, "event_end": 324_000, "summit": np.nan,
        "is_change_type": "broad_shift",
    }])
    inputs = plot_inputs(tmp_path, events)

    figure, heatmap_axes, _ = plotter.build_region_figure(
        **inputs, sample_a="H1398", sample_b="L134"
    )

    assert any(patch.get_alpha() == pytest.approx(0.22) for patch in heatmap_axes[0].patches)
    assert any(patch.get_alpha() == pytest.approx(0.22) for patch in heatmap_axes[1].patches)
    plt.close(figure)


def test_region_figure_marks_recovered_final_summit_not_original(tmp_path, recovered_primary_row):
    final_summit = recovered_primary_row["summit"]
    original_summit = recovered_primary_row["original_summit"]
    inputs = plot_inputs(tmp_path, pd.DataFrame([recovered_primary_row]))

    figure, heatmap_axes, is_axes = plotter.build_region_figure(
        **inputs, sample_a="H1398", sample_b="L134"
    )

    def has_marker(axis, coordinate, value, color):
        return any(
            line.get_color() == color
            and len(getattr(line, f"get_{coordinate}data")()) == 2
            and np.allclose(getattr(line, f"get_{coordinate}data")(), [value] * 2)
            for line in axis.lines
        )

    for axis in heatmap_axes:
        assert has_marker(axis, "x", final_summit, "red")
        assert has_marker(axis, "y", final_summit, "red")
        assert not has_marker(axis, "x", original_summit, "red")
        assert not has_marker(axis, "y", original_summit, "red")
    for axis in is_axes:
        assert has_marker(axis, "x", final_summit, "#dc2626")
        assert not has_marker(axis, "x", original_summit, "#dc2626")
    plt.close(figure)


def test_plotter_keeps_existing_png_when_target_chromosome_cooler_is_missing(tmp_path):
    events = pd.DataFrame([{
        "event_start": 320_000, "event_end": 324_000, "summit": 320_000,
        "is_change_type": "transition",
    }])
    inputs = plot_inputs(tmp_path, events)
    output = tmp_path / "plots" / "chr1_region.png"
    output.parent.mkdir()
    output.write_bytes(b"previous-valid-png")

    with pytest.raises(ValueError, match="no iced cooler is available for chr1"):
        plotter.plot_region(
            inputs["region"], inputs["events"], inputs["track_a"], inputs["track_b"],
            inputs["bins_a"], inputs["bins_b"], {}, inputs["coolers_b"], "H1398", "L134",
            inputs["settings"], output,
        )

    assert output.read_bytes() == b"previous-valid-png"

def test_plot_interval_is_4kb_aligned_and_shared_by_all_panels(tmp_path):
    settings = settings_from_config(write_config(tmp_path))
    region = region_row()

    start, end = plotter.plot_interval(region, settings)

    assert start == 20_000
    assert end == 624_000
    assert (start % 4_000, end % 4_000) == (0, 0)


def test_open_coolers_by_chrom_rejects_non_iced_path(tmp_path):
    paths = write_tracks(tmp_path)
    uniced_path = paths["cool_a"].with_name("a.cool")
    paths["cool_a"].rename(uniced_path)

    with pytest.raises(ValueError, match=r"requires _iced.cool"):
        plotter.open_coolers_by_chrom([str(uniced_path)], "sample A")

def test_balanced_contact_matrix_masks_unavailable_bins_and_uses_log1p(tmp_path):
    paths = write_tracks(tmp_path, nan_weight_bin=10)
    coolers = plotter.open_coolers_by_chrom([str(paths["cool_a"])], "sample A")

    matrix = plotter.load_log_contact_matrix(coolers, "chr1", 0, 640_000, "sample A")

    assert np.ma.isMaskedArray(matrix)
    assert np.ma.getmaskarray(matrix)[10].all()
    assert float(matrix.max()) == pytest.approx(np.log1p(20.0))


def test_shared_contact_norm_uses_pooled_finite_2_to_98_percentiles_and_ylorrd():
    matrix_a = np.ma.masked_array(
        [[0.0, 1.0], [2.0, np.nan]], mask=[[False, False], [False, True]]
    )
    matrix_b = np.ma.masked_array([[3.0, 4.0], [5.0, 6.0]])

    norm = plotter.shared_contact_norm(matrix_a, matrix_b)

    values = [0, 1, 2, 3, 4, 5, 6]
    assert plotter.CONTACT_CMAP == "YlOrRd"
    assert norm.vmin == pytest.approx(np.percentile(values, 2.0))
    assert norm.vmax == pytest.approx(np.percentile(values, 98.0))


def test_shared_contact_norm_uses_unit_range_for_all_zero_contacts():
    norm = plotter.shared_contact_norm(
        np.ma.masked_array([[0.0, 0.0]]), np.ma.masked_array([[0.0, 0.0]])
    )

    assert (norm.vmin, norm.vmax) == (0.0, 1.0)


def test_balanced_contact_matrix_rejects_interval_over_dense_matrix_limit():
    chrom_size = (plotter.MAX_CONTACT_MATRIX_BINS + 1) * 4000
    cooler_stub = type("CoolerStub", (), {"chromsizes": {"chr1": chrom_size}, "binsize": 4000})()

    with pytest.raises(ValueError, match="dense plotting limit"):
        plotter.load_log_contact_matrix(
            {"chr1": cooler_stub}, "chr1", 0, chrom_size, "sample A"
        )


def test_balanced_contact_matrix_rejects_unaligned_interval_that_fetches_over_dense_limit():
    class MatrixSelector:
        fetch_called = False

        def fetch(self, region):
            self.fetch_called = True
            raise AssertionError(f"fetch should not be called for {region}")

    class CoolerStub:
        chromsizes = {"chr1": (plotter.MAX_CONTACT_MATRIX_BINS + 1) * 4000}
        binsize = 4000

        def __init__(self):
            self.selector = MatrixSelector()

        def matrix(self, balance):
            return self.selector

    cooler_stub = CoolerStub()
    end = 1 + plotter.MAX_CONTACT_MATRIX_BINS * cooler_stub.binsize

    with pytest.raises(ValueError, match="dense plotting limit"):
        plotter.load_log_contact_matrix(
            {"chr1": cooler_stub}, "chr1", 1, end, "sample A"
        )

    assert not cooler_stub.selector.fetch_called


def test_balanced_contact_matrix_rejects_interval_beyond_chromosome(tmp_path):
    paths = write_tracks(tmp_path)
    coolers = plotter.open_coolers_by_chrom([str(paths["cool_a"])], "sample A")

    with pytest.raises(ValueError, match="invalid plotting interval"):
        plotter.load_log_contact_matrix(coolers, "chr1", 0, 644_000, "sample A")



def test_plot_manifest_contains_existing_pngs(tmp_path, recovered_primary_row):
    config = write_config(tmp_path)
    write_tracks(tmp_path)
    primary = pd.DataFrame([recovered_primary_row])
    primary.to_csv(tmp_path / "primary.tsv", sep="\t", index=False)
    pd.DataFrame([{"region_id": 1, "chrom": "chr1", "region_start": 324000, "region_end": 328000}]).to_csv(
        tmp_path / "candidate_regions.tsv", sep="\t", index=False
    )

    result = subprocess.run(
        [
            sys.executable, str(SCRIPT), "--primary", str(tmp_path / "primary.tsv"),
            "--candidate-regions", str(tmp_path / "candidate_regions.tsv"),
            "--is-a", str(tmp_path / "is_a.tsv"), "--is-b", str(tmp_path / "is_b.tsv"),
            "--cool-a", str(tmp_path / "a_iced.cool"), "--cool-b", str(tmp_path / "b_iced.cool"),
            "--config", str(config), "--outdir", str(tmp_path / "plots"),
            "--manifest", str(tmp_path / "plots" / "manifest.tsv"),
        ], text=True, capture_output=True, check=False,
    )

    assert result.returncode == 0, result.stderr
    paths = pd.read_csv(tmp_path / "plots" / "manifest.tsv", sep="\t")["plot_path"]
    assert all(Path(path).is_file() for path in paths)


@pytest.mark.parametrize("limit, options", [(2, []), (0, []), (2, ["--diagnostic-plot-top-n", "0"])])
def test_annotated_boundary_plots_write_one_png_per_primary_locus(tmp_path, recovered_primary_row, limit, options):
    config = write_config(tmp_path)
    config_data = yaml.safe_load(config.read_text())
    config_data["is_change"]["diagnostic_plot_top_n"] = limit
    config.write_text(yaml.safe_dump(config_data))
    write_tracks(tmp_path)
    annotation = {column: "" for column in plotter.ANNOTATION_COLUMNS}
    annotation.update({
        "position_state": "shifted", "strength_state": "not_applicable",
        "is_consistency_state": "bidirectional_shift_support", "evidence_tier": "high",
    })
    first = {**recovered_primary_row, **annotation, "boundary_event_id": "e1"}
    second = {
        **first, "event_start": 332_000, "event_end": 336_000, "summit": 332_000,
        "boundary_event_id": "e2",
    }
    pd.DataFrame([first, second]).to_csv(tmp_path / "primary.tsv", sep="\t", index=False)
    pd.DataFrame([{
        "region_id": 1, "chrom": "chr1", "region_start": 324000, "region_end": 328000,
    }]).to_csv(tmp_path / "candidate_regions.tsv", sep="\t", index=False)
    rows = []
    for identifier, a_start, b_start in (("e1", 100_000, 180_000), ("e2", 200_000, 280_000)):
        row = {column: "" for column in plotter.BOUNDARY_EVENT_COLUMNS}
        row.update({
            "boundary_event_id": identifier, "position_state": "shifted",
            "a_start": a_start, "a_end": a_start + 8_000,
            "b_start": b_start, "b_end": b_start + 8_000,
            "event_span_start": a_start, "event_span_end": b_start + 8_000,
        })
        rows.append(row)
    pd.DataFrame(rows).to_csv(tmp_path / "boundary-events.tsv", sep="\t", index=False)

    result = subprocess.run(
        [
            sys.executable, str(SCRIPT), "--primary", str(tmp_path / "primary.tsv"),
            "--candidate-regions", str(tmp_path / "candidate_regions.tsv"),
            "--boundary-events", str(tmp_path / "boundary-events.tsv"),
            "--is-a", str(tmp_path / "is_a.tsv"), "--is-b", str(tmp_path / "is_b.tsv"),
            "--cool-a", str(tmp_path / "a_iced.cool"), "--cool-b", str(tmp_path / "b_iced.cool"),
            "--config", str(config), "--outdir", str(tmp_path / "plots"),
            "--manifest", str(tmp_path / "plots" / "manifest.tsv"), *options,
        ], text=True, capture_output=True, check=False,
    )

    assert result.returncode == 0, result.stderr
    manifest = pd.read_csv(tmp_path / "plots" / "manifest.tsv", sep="\t")
    if limit == 0 or options:
        assert manifest.region_id.tolist() == [1]
        assert sorted((tmp_path / "plots").glob("*.png")) == [Path(manifest.plot_path.iloc[0])]
        assert Path(manifest.plot_path.iloc[0]).name == f"{first['comparison']}_region_1.png"
        return
    assert len(manifest) == 2
    assert manifest.plot_path.nunique() == 2
    assert manifest.locus_id.nunique() == 2
    assert manifest.boundary_event_id.tolist() == ["e1", "e2"]
    assert all(Path(path).is_file() for path in manifest.plot_path)



def test_plotter_keeps_legacy_primary_columns_required_with_audit_fields(tmp_path, recovered_primary_row):
    config = write_config(tmp_path)
    pd.DataFrame([recovered_primary_row]).drop(columns="rank_within_region").to_csv(
        tmp_path / "primary.tsv", sep="\t", index=False
    )
    pd.DataFrame([{"region_id": 1, "chrom": "chr1", "region_start": 324000, "region_end": 328000}]).to_csv(
        tmp_path / "candidate_regions.tsv", sep="\t", index=False
    )

    result = subprocess.run(
        [
            sys.executable, str(SCRIPT), "--primary", str(tmp_path / "primary.tsv"),
            "--candidate-regions", str(tmp_path / "candidate_regions.tsv"),
            "--is-a", "unused_a.tsv", "--is-b", "unused_b.tsv",
            "--cool-a", "unused_a_iced.cool", "--cool-b", "unused_b_iced.cool",
            "--config", str(config), "--outdir", str(tmp_path / "plots"),
            "--manifest", str(tmp_path / "plots" / "manifest.tsv"),
        ], text=True, capture_output=True, check=False,
    )

    assert result.returncode != 0
    assert "rank_within_region" in result.stderr

def test_plotter_prefers_three_band_primary_event_across_regions(tmp_path):
    config = write_config(tmp_path)
    write_tracks(tmp_path)
    pd.DataFrame([
        {
            "comparison": "A__vs__B", "region_id": 1, "chrom": "chr1",
            "event_start": 320000, "event_end": 324000, "summit": 320000,
            "is_change_type": "transition", "confidence_tier": "primary",
            "support_scale_bands": "small,medium", "support_scales": "32000,120000",
            "max_amplitude_percentile": 0.99, "max_transition_percentile": 0.99,
            "max_pulse_percentile": 0.99, "broad_shift_length_bp": 0,
            "mask_status": "clean", "coverage_state_summary": "clean", "rank_within_region": 1,
        },
        {
            "comparison": "A__vs__B", "region_id": 2, "chrom": "chr1",
            "event_start": 320000, "event_end": 324000, "summit": 320000,
            "is_change_type": "transition", "confidence_tier": "primary",
            "support_scale_bands": "small,medium,large", "support_scales": "32000,120000,212000",
            "max_amplitude_percentile": 0.90, "max_transition_percentile": 0.90,
            "max_pulse_percentile": 0.90, "broad_shift_length_bp": 0,
            "mask_status": "clean", "coverage_state_summary": "clean", "rank_within_region": 1,
        },
    ]).to_csv(tmp_path / "primary.tsv", sep="\t", index=False)
    pd.DataFrame([
        {"region_id": 1, "chrom": "chr1", "region_start": 320000, "region_end": 324000},
        {"region_id": 2, "chrom": "chr1", "region_start": 320000, "region_end": 324000},
    ]).to_csv(tmp_path / "candidate_regions.tsv", sep="\t", index=False)

    result = subprocess.run(
        [
            sys.executable, str(SCRIPT), "--primary", str(tmp_path / "primary.tsv"),
            "--candidate-regions", str(tmp_path / "candidate_regions.tsv"),
            "--is-a", str(tmp_path / "is_a.tsv"), "--is-b", str(tmp_path / "is_b.tsv"),
            "--cool-a", str(tmp_path / "a_iced.cool"), "--cool-b", str(tmp_path / "b_iced.cool"),
            "--config", str(config), "--outdir", str(tmp_path / "plots"),
            "--manifest", str(tmp_path / "plots" / "manifest.tsv"),
        ], text=True, capture_output=True, check=False,
    )

    assert result.returncode == 0, result.stderr
    manifest = pd.read_csv(tmp_path / "plots" / "manifest.tsv", sep="\t")
    assert manifest["region_id"].tolist() == [2]

def test_plotter_rejects_preliminary_rows(tmp_path):
    config = write_config(tmp_path)
    write_tracks(tmp_path)
    pd.DataFrame([{
        "region_id": 1, "chrom": "chr1", "event_start": 320000,
        "event_end": 324000, "summit": 320000, "is_change_type": "transition",
        "confidence_tier": "single_band_preliminary",
        "comparison": "A__vs__B", "support_scale_bands": "small", "support_scales": "32000",
        "max_amplitude_percentile": 0.99, "max_transition_percentile": 0.99,
        "max_pulse_percentile": 0.1, "broad_shift_length_bp": 0,
        "mask_status": "clean", "coverage_state_summary": "clean", "rank_within_region": 1,
    }]).to_csv(tmp_path / "primary.tsv", sep="\t", index=False)
    pd.DataFrame([{"region_id": 1, "chrom": "chr1", "region_start": 320000, "region_end": 324000}]).to_csv(
        tmp_path / "candidate_regions.tsv", sep="\t", index=False
    )

    result = subprocess.run(
        [
            sys.executable, str(SCRIPT), "--primary", str(tmp_path / "primary.tsv"),
            "--candidate-regions", str(tmp_path / "candidate_regions.tsv"),
            "--is-a", str(tmp_path / "is_a.tsv"), "--is-b", str(tmp_path / "is_b.tsv"),
            "--cool-a", str(tmp_path / "a_iced.cool"), "--cool-b", str(tmp_path / "b_iced.cool"),
            "--config", str(config), "--outdir", str(tmp_path / "plots"),
            "--manifest", str(tmp_path / "plots" / "manifest.tsv"),
        ], text=True, capture_output=True, check=False,
    )

    assert result.returncode != 0
    assert "preliminary" in result.stderr


def test_plotter_rejects_off_grid_track_coordinates(tmp_path):
    config = write_config(tmp_path)
    write_tracks(tmp_path)
    track = pd.read_csv(tmp_path / "is_a.tsv", sep="\t")
    track["viewpoint"] = track["viewpoint"].astype(float)
    track.loc[0, "viewpoint"] = 0.5
    track.to_csv(tmp_path / "is_a.tsv", sep="\t", index=False)
    pd.DataFrame([{
        "comparison": "A__vs__B", "region_id": 1, "chrom": "chr1",
        "event_start": 320000, "event_end": 324000, "summit": 320000,
        "is_change_type": "transition", "confidence_tier": "primary",
        "support_scale_bands": "small,medium", "support_scales": "32000,120000",
        "max_amplitude_percentile": 0.99, "max_transition_percentile": 0.99,
        "max_pulse_percentile": 0.1, "broad_shift_length_bp": 0,
        "mask_status": "clean", "coverage_state_summary": "clean", "rank_within_region": 1,
    }]).to_csv(tmp_path / "primary.tsv", sep="\t", index=False)
    pd.DataFrame([{"region_id": 1, "chrom": "chr1", "region_start": 320000, "region_end": 324000}]).to_csv(
        tmp_path / "candidate_regions.tsv", sep="\t", index=False
    )

    result = subprocess.run(
        [
            sys.executable, str(SCRIPT), "--primary", str(tmp_path / "primary.tsv"),
            "--candidate-regions", str(tmp_path / "candidate_regions.tsv"),
            "--is-a", str(tmp_path / "is_a.tsv"), "--is-b", str(tmp_path / "is_b.tsv"),
            "--cool-a", str(tmp_path / "a_iced.cool"), "--cool-b", str(tmp_path / "b_iced.cool"),
            "--config", str(config), "--outdir", str(tmp_path / "plots"),
            "--manifest", str(tmp_path / "plots" / "manifest.tsv"),
        ], text=True, capture_output=True, check=False,
    )

    assert result.returncode != 0
    assert "integers" in result.stderr


@pytest.mark.parametrize(
    ("column", "value", "message"),
    [
        ("viewpoint", np.inf, "finite integers"),
        ("viewpoint", -4000, "non-negative"),
        ("IS_distance", 32000.5, "finite integers"),
        ("IS_distance", 40000, "unconfigured scales"),
    ],
)
def test_plotter_strictly_validates_track_coordinates_and_scales(tmp_path, column, value, message):
    sys.path.insert(0, str(REPO / "scripts"))
    import plot_is_change_loci as plotter
    from types import SimpleNamespace

    write_tracks(tmp_path)
    path = tmp_path / "is_a.tsv"
    track = pd.read_csv(path, sep="\t")
    track[column] = track[column].astype(float)
    track.loc[0, column] = value
    track.to_csv(path, sep="\t", index=False)

    settings = SimpleNamespace(resolution_bp=4000, scales_bp=SCALES)
    with pytest.raises(ValueError, match=message):
        plotter.read_track(path, settings)



def test_plotter_removes_partial_png_after_render_failure(tmp_path, monkeypatch):
    def fail_savefig(self, path, *args, **kwargs):
        Path(path).write_bytes(b"partial")
        raise OSError("render failed")

    monkeypatch.setattr(plotter.plt.Figure, "savefig", fail_savefig)
    inputs = plot_inputs(
        tmp_path,
        pd.DataFrame(columns=["event_start", "event_end", "summit", "is_change_type"]),
    )
    output = tmp_path / "plot.png"

    with pytest.raises(OSError, match="render failed"):
        plotter.plot_region(
            inputs["region"], inputs["events"], inputs["track_a"], inputs["track_b"],
            inputs["bins_a"], inputs["bins_b"], inputs["coolers_a"], inputs["coolers_b"],
            "H1398", "L134", inputs["settings"], output,
        )

    assert not output.exists()
    assert not list(tmp_path.glob(".plot.png.*.png"))

def test_plot_cli_requires_cooler_lists(monkeypatch):
    sys.path.insert(0, str(REPO / "scripts"))
    import plot_is_change_loci as plotter

    monkeypatch.setattr(
        sys,
        "argv",
        [
            "plot_is_change_loci.py", "--primary", "primary.tsv",
            "--candidate-regions", "regions.tsv", "--is-a", "a.tsv", "--is-b", "b.tsv",
            "--config", "config.yaml", "--outdir", "plots", "--manifest", "manifest.tsv",
        ],
    )

    with pytest.raises(SystemExit):
        plotter.parse_args()


def test_plot_data_grays_invalid_cooler_weight_but_not_zero_is():
    sys.path.insert(0, str(REPO / "scripts"))
    import plot_is_change_loci as plotter
    from types import SimpleNamespace

    tracks = pd.DataFrame(
        {"chrom": ["chr1", "chr1"], "start": [0, 4000], "IS_distance": [32000, 32000], "IS": [0.0, 1.0]}
    )
    region = SimpleNamespace(chrom="chr1", region_start=0, region_end=4000)
    settings = SimpleNamespace(scales_bp=(32000,), resolution_bp=4000, context_bp=4000)
    bins_a = pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [0, 4000], "available": [True, False]})
    bins_b = pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [0, 4000], "available": [True, True]})

    frame = plotter.scale_plot_frame(region, tracks, tracks, bins_a, bins_b, 32000, settings)
