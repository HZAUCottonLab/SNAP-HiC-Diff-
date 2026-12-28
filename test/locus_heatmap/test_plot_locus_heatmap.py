from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp


REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import plot_locus_heatmap as plotter
from track_fixture import seed_tracks
from locus_heatmap_tracks import track_source_paths
from locus_heatmap_config import parse_locus_heatmap_settings


@pytest.mark.parametrize("value", [None, float("nan"), "", "  ", pd.NA])
def test_requested_output_path_must_be_real(value):
    with pytest.raises(ValueError, match="output path"):
        plotter.output_paths({"locus_id": "x", "png": value}, ("png",))


def test_output_paths_only_checks_requested_formats(tmp_path):
    png = str(tmp_path / "x.png")
    assert plotter.output_paths({"locus_id": "x", "png": png, "pdf": float("nan")}, ("png",)) == {"png": png}


@pytest.mark.parametrize('kind', ['directory_image', 'non_directory_parent', 'non_directory_root'])
def test_output_paths_rejects_blocked_nonregular_destination(tmp_path, kind):
    root = tmp_path / 'figures'
    root.mkdir()
    image = root / 'batch' / 'image.png'
    if kind == 'directory_image':
        image.mkdir(parents=True)
    elif kind == 'non_directory_parent':
        image.parent.write_bytes(b'blocked parent')
    else:
        root.rmdir()
        root.write_bytes(b'blocked root')
    with pytest.raises(ValueError, match='output'):
        plotter.output_paths({'locus_id': 'x', 'png': str(image)}, ('png',), root)


@pytest.mark.parametrize("name", ["../escape.png", "wrong.pdf", "link/x.png"])
def test_output_paths_rejects_wrong_suffix_or_output_root_escape(tmp_path, name):
    outside = tmp_path.parent / (tmp_path.name + "-outside")
    outside.mkdir()
    (tmp_path / "link").symlink_to(outside, target_is_directory=True)
    with pytest.raises(ValueError, match="output path"):
        plotter.output_paths({"locus_id": "x", "png": str(tmp_path / name)}, ("png",), tmp_path)


SETTINGS = parse_locus_heatmap_settings(
    {
        "resolution": 4000,
        "locus_heatmap": {
            "enabled": True,
            "loci_per_batch": 50,
            "context_bp": 8000,
            "resolution": 4000,
            "panels": ["raw", "iced", "ln_oe", "gap_filled", "zscore", "gaussian", "delta"],
            "colour_percentiles": [2, 98],
            "delta_percentiles": [1, 99],
            "dpi": 100,
            "formats": ["png"],
            "gap_scale": "w100",
            "max_bins": 2000,
        },
    },
    4000,
)


# ── interval ──────────────────────────────────────────────────────────────────

def test_interval_expands_by_context_and_snaps_to_grid():
    locus = {"chrom": "chr1", "event_start": 100_000, "event_end": 108_000}
    start, end = plotter.locus_interval(pd.Series(locus), SETTINGS, {"chr1": 1_000_000})
    assert (start, end) == (92_000, 116_000)


def test_interval_clips_at_zero_and_chromosome_end():
    locus = {"chrom": "chr1", "event_start": 4_000, "event_end": 8_000}
    start, end = plotter.locus_interval(pd.Series(locus), SETTINGS, {"chr1": 20_000})
    assert start == 0
    assert end == 16_000

    locus = {"chrom": "chr1", "event_start": 12_000, "event_end": 16_000}
    start, end = plotter.locus_interval(pd.Series(locus), SETTINGS, {"chr1": 20_000})
    assert end == 20_000


# ── comparison parsing ────────────────────────────────────────────────────────

def test_sample_pair_accepts_the_pipeline_comparison_name():
    """The rule passes the comparison name from `data/window_compare_pairs.yaml`.

    That name is `H1398_vs_L134` — a single underscore before `vs` — because it
    also names the results directory. Splitting only on `__vs__` killed every
    batch of the real run with a `ValueError`.
    """
    assert plotter.sample_pair("H1398_vs_L134") == ("H1398", "L134")


def test_sample_pair_accepts_the_double_underscore_form():
    assert plotter.sample_pair("H1398__vs__L134") == ("H1398", "L134")


def test_sample_pair_rejects_a_name_without_a_separator():
    with pytest.raises(ValueError, match="H1398"):
        plotter.sample_pair("H1398")


# ── presence handling ─────────────────────────────────────────────────────────

def test_densify_keeps_reported_ln_oe_of_zero_as_present(tmp_path):
    path = tmp_path / "s__chr1_oe.npz"
    rows = np.array([0, 0, 1])
    cols = np.array([1, 2, 2])
    data = np.array([0.0, 0.5, -0.25])
    sp.save_npz(str(path), sp.csr_matrix((data, (rows, cols)), shape=(4, 4)))

    block = plotter._densify_ln_oe(str(path), "chr1", 0, 16_000, 4000)
    assert block[0, 1] == 0.0
    assert np.isfinite(block[0, 1])
    assert block[1, 2] == pytest.approx(-0.25)
    assert np.isnan(block[3, 3])


def test_densify_rejects_out_of_range_grid(tmp_path):
    path = tmp_path / "s__chr1_oe.npz"
    sp.save_npz(str(path), sp.csr_matrix((4, 4)))
    with pytest.raises(ValueError, match="grid"):
        plotter._densify_ln_oe(str(path), "chr1", 16_000, 32_000, 4000)


def test_densify_slices_the_requested_bins(tmp_path):
    path = tmp_path / "s__chr1_oe.npz"
    matrix = np.full((6, 6), np.nan)
    matrix[2, 3] = 1.5
    coo = sp.coo_matrix(np.nan_to_num(matrix))
    sp.save_npz(str(path), coo.tocsr())
    block = plotter._densify_ln_oe(str(path), "chr1", 8000, 16_000, 4000)
    assert block.shape == (2, 2)
    assert block[0, 1] == pytest.approx(1.5)


def test_mask_diagonal_blanks_only_short_range():
    matrix = np.ones((4, 4))
    masked = plotter._mask_diagonal(matrix, 1)
    assert np.isnan(masked[0, 0]) and np.isnan(masked[0, 1]) and np.isnan(masked[1, 0])
    assert np.isnan(masked[1, 2])
    assert masked[0, 2] == 1.0
    assert masked[0, 3] == 1.0


# ── derived panels ────────────────────────────────────────────────────────────

def test_build_panels_preserves_hard_gaps_as_nan():
    ln_oe = np.full((6, 6), 0.5)
    gap = np.zeros(6, dtype=bool)
    gap[2] = True
    gap[3] = True
    gap[4] = True
    filled, zscore, smoothed = plotter.build_panels(ln_oe, gap, 1.0)
    assert np.isnan(filled[2, 5])
    assert np.isnan(zscore[2, 5])
    assert np.isnan(smoothed[2, 5])


def test_build_panels_fills_short_gaps():
    ln_oe = np.full((6, 6), 0.5)
    gap = np.zeros(6, dtype=bool)
    gap[2] = True
    filled, _, _ = plotter.build_panels(ln_oe, gap, 1.0)
    assert np.isfinite(filled[2, 5])


def test_vectorized_fill_matches_the_reference_loop():
    """Same masking, and every filled value comes from an equally near source.

    The reference loop breaks distance ties by scan order and the vectorised
    version breaks them by the distance transform's order, so values may differ
    exactly where several sources are equidistant. Everything else must match.
    """
    from sliding_window import _build_2d_gap_masks, _fill_gaps_2d_nearest

    rng = np.random.default_rng(11)
    ln_oe = rng.normal(size=(10, 10))
    ln_oe = (ln_oe + ln_oe.T) / 2
    ln_oe[np.abs(np.subtract.outer(np.arange(10), np.arange(10))) <= 1] = np.nan
    ln_oe[rng.random((10, 10)) < 0.25] = np.nan
    gap = np.zeros(10, dtype=bool)
    gap[4] = True

    reference = _fill_gaps_2d_nearest(ln_oe, gap)
    vectorized = plotter.fill_gaps_vectorized(ln_oe, gap)

    assert np.array_equal(np.isnan(reference), np.isnan(vectorized))

    n = ln_oe.shape[0]
    diag = np.abs(np.subtract.outer(np.arange(n), np.arange(n))) <= 1
    _, hard = _build_2d_gap_masks(gap, n)
    fill_input = ln_oe.copy()
    fill_input[np.isnan(fill_input)] = 0.0
    fill_input[diag] = 0.0
    fill_input[hard] = 0.0
    source = fill_input != 0.0
    src_y, src_x = np.where(source)
    source_values = np.round(fill_input[src_y, src_x], 10)

    both = np.isfinite(reference) & np.isfinite(vectorized)
    differing = both & ~np.isclose(reference, vectorized, atol=1e-10)
    for y, x in zip(*np.where(differing)):
        distances = (np.sqrt((y - src_y) ** 2 + (x - src_x) ** 2)
                     - 0.5 * (src_y == y) - 0.5 * (src_x == x))
        nearest = distances.min()
        tied_values = set(source_values[distances == nearest])
        assert round(reference[y, x], 10) in tied_values
        assert round(vectorized[y, x], 10) in tied_values


def test_vectorized_fill_hard_masks_three_bin_gaps():
    ln_oe = np.full((8, 8), 0.5)
    gap = np.zeros(8, dtype=bool)
    gap[[2, 3, 4]] = True
    filled = plotter.fill_gaps_vectorized(ln_oe, gap)
    assert np.isnan(filled[2, 7])


def test_zscore_is_centred_on_the_filled_matrix():
    rng = np.random.default_rng(7)
    ln_oe = rng.normal(size=(12, 12))
    ln_oe = (ln_oe + ln_oe.T) / 2
    _, zscore, _ = plotter.build_panels(ln_oe, np.zeros(12, dtype=bool), 1.0)
    assert abs(np.nanmedian(zscore)) < 1e-9


# ── colour ────────────────────────────────────────────────────────────────────

def test_shared_norm_is_one_scale_for_both_samples():
    a = np.array([[1.0, 2.0], [3.0, 4.0]])
    b = np.array([[10.0, 20.0], [30.0, 40.0]])
    norm = plotter.shared_norm(a, b, (0.0, 100.0), False)
    assert norm.vmin == 1.0
    assert norm.vmax == 40.0


def test_shared_norm_is_symmetric_for_delta():
    delta = np.array([[-3.0, 0.0], [1.0, 2.0]])
    norm = plotter.shared_norm(delta, delta, (0.0, 100.0), True)
    assert norm.vmin == -3.0
    assert norm.vmax == 3.0


def test_shared_norm_returns_none_without_finite_values():
    empty = np.full((3, 3), np.nan)
    assert plotter.shared_norm(empty, empty, (2, 98), False) is None


def test_shared_norm_handles_degenerate_range():
    flat = np.full((3, 3), 2.0)
    norm = plotter.shared_norm(flat, flat, (2, 98), False)
    assert norm.vmax > norm.vmin


# ── delta ─────────────────────────────────────────────────────────────────────

def test_delta_restores_hard_gaps_to_nan():
    gap = np.zeros(6, dtype=bool)
    gap[[2, 3, 4]] = True
    hard = plotter.hard_gap_mask(gap, 6)
    delta = np.zeros((6, 6))
    delta[hard] = np.nan
    assert np.isnan(delta[2, 5])
    assert delta[0, 1] == 0.0


# ── input indexing ────────────────────────────────────────────────────────────

def test_index_by_chrom_parses_every_input_family():
    raw = plotter._index_by_chrom(["x/S__chr1.raw.cool"], ".raw.cool")
    iced = plotter._index_by_chrom(["x/S__chr1_iced.cool"], "_iced.cool")
    oe = plotter._index_by_chrom(["x/S__chr1_oe.npz"], "_oe.npz")
    gaps = plotter._index_by_chrom(["x/S__chr1_gaps.tsv"], "_gaps.tsv")
    for mapping in (raw, iced, oe, gaps):
        assert list(mapping) == ["chr1"]


def test_index_by_chrom_rejects_duplicates():
    with pytest.raises(ValueError, match="duplicate"):
        plotter._index_by_chrom(["a/S__chr1.raw.cool", "b/T__chr1.raw.cool"], ".raw.cool")


def test_index_by_chrom_rejects_wrong_suffix():
    with pytest.raises(ValueError, match="does not end with"):
        plotter._index_by_chrom(["x/S__chr1.iced.cool"], ".raw.cool")


# ── iced structural zeros ─────────────────────────────────────────────────────

def test_iced_block_masks_a_zero_like_a_nan(monkeypatch):
    """A structural zero is absent data, not a low signal at the axis floor.

    A no-contact pixel in the balanced matrix comes back as an exact 0.0, not
    as NaN. Painting it at the bottom of `YlOrRd` reads as real low signal;
    the raw panel two columns left already masks it grey via `matrix > 0`, and
    the iced panel must agree.
    """
    matrix = np.array([[1.0, 0.0], [np.nan, 2.0]])

    class _Handle:
        def matrix(self, balance=True):
            return self

        def fetch(self, region):
            return matrix

    monkeypatch.setattr(plotter.cooler, "Cooler", lambda path: _Handle())
    block = plotter._iced_block("x.cool", "chr1", 0, 8000)
    assert np.isnan(block[0, 1])
    assert np.isnan(block[1, 0])
    assert block[0, 0] == 1.0
    assert block[1, 1] == 2.0


# ── boundaries ────────────────────────────────────────────────────────────────

def test_boundaries_only_inside_the_window_are_kept():
    events = pd.DataFrame({
        "chrom": ["chr1", "chr1", "chr1"],
        "a_start": [0, 100_000, 500_000],
        "a_end": [4000, 104_000, 504_000],
        "b_start": [0, 108_000, 500_000],
        "b_end": [4000, 112_000, 504_000],
    })
    spans = plotter.boundary_spans(events.rename(columns={"a_start": "start", "a_end": "end"}), "chr1", 90_000, 200_000)
    assert spans == [(100_000, 104_000)]


def test_boundaries_missing_table_is_rejected():
    with pytest.raises(TypeError):
        plotter.boundary_spans(None, "chr1", 0, 1000)


# ── point state chip ──────────────────────────────────────────────────────────

def test_state_chip_uses_point_state_not_position_state():
    locus = {"comparison": "A__vs__B", "chrom": "chr1", "event_start": 0, "event_end": 8000,
             "point_state": "gained_in_B", "point_source": "summit", "evidence_tier": "high",
             "position_state": "complex", "strength_state": "not_applicable"}
    title = plotter.state_chip(locus)
    assert title == "gained_in_B / summit / high"
    assert "complex" not in title


def test_state_chip_fails_loudly_without_point_state():
    """A stale table must break the figure, not render a plausible blank."""
    locus = {"point_state": "", "point_source": "", "evidence_tier": "high",
             "position_state": "complex", "strength_state": "not_applicable"}
    del locus["point_state"]
    with pytest.raises(KeyError, match="point_state"):
        plotter.state_chip(locus)


# ── point marker ──────────────────────────────────────────────────────────────

def test_point_marker_is_drawn_at_point_bp():
    fig, ax = plt.subplots(2, 1)
    plotter._draw(ax[0], np.zeros((4, 4)), 0, 16000, None, "YlOrRd", [], point_bp=8000)
    xs = [line.get_xdata()[0] for line in ax[0].get_lines()]
    assert 8000 in xs
    plt.close(fig)


def test_point_marker_only_spans_vertical_axis():
    fig, ax = plt.subplots(2, 1)
    plotter._draw(ax[0], np.zeros((4, 4)), 0, 16000, None, "YlOrRd", [], point_bp=8000)
    vertical = [line for line in ax[0].get_lines()
                if line.get_xdata()[0] == 8000 and len(set(line.get_xdata())) == 1]
    horizontal = [line for line in ax[0].get_lines()
                  if line.get_ydata()[0] == 8000 and len(set(line.get_ydata())) == 1]
    assert len(vertical) == 1 and len(horizontal) == 0
    assert vertical[0].get_linestyle() == "--"
    plt.close(fig)


def test_point_marker_is_absent_without_a_point():
    fig, ax = plt.subplots(2, 1)
    plotter._draw(ax[0], np.zeros((4, 4)), 0, 16000, None, "YlOrRd", [])
    assert ax[0].get_lines() == []
    plt.close(fig)


def test_point_bp_prefers_the_column_over_summit():
    locus = {"event_start": 4000, "event_end": 8000, "summit": 6000,
             "point_source": "summit", "point_bp": 7000}
    assert plotter.point_bp_for(locus) == 7000


def test_point_bp_falls_back_to_summit_then_event_start():
    summit = {"event_start": 4000, "event_end": 8000, "summit": 6000,
              "point_source": "summit"}
    unrefined = {"event_start": 4000, "event_end": 8000, "summit": float("nan"),
                 "point_source": "event_start"}
    assert plotter.point_bp_for(summit) == 6000
    assert plotter.point_bp_for(unrefined) == 4000


def test_point_bp_ignores_an_empty_column_value():
    locus = {"event_start": 4000, "event_end": 8000, "summit": 6000,
             "point_source": "summit", "point_bp": float("nan")}
    assert plotter.point_bp_for(locus) == 6000


# ── rendered figure ───────────────────────────────────────────────────────────

def _synthetic_panels():
    rng = np.random.default_rng(3)
    base = rng.normal(size=(4, 4))
    base = (base + base.T) / 2
    panels = {"delta": base}
    for key in ("raw", "iced", "ln_oe", "filled", "zscore", "gaussian"):
        panels[key + "_a"] = base
        panels[key + "_b"] = base + 0.1
    return panels


def _synthetic_tracks():
    return {'boundaries_a': pd.DataFrame({'center_bp': [8000]}),
            'boundaries_b': pd.DataFrame({'center_bp': [12000]}),
            'is': pd.DataFrame({'a': [0., 1., 2., 0.], 'b': [1., 2., 3., 1.],
                                'delta': [1., 1., 1., 1.]}, index=[0, 4000, 8000, 12000])}


def _empty_gaps(root, chrom_sizes):
    paths = {}
    for side in ('a', 'b'):
        paths[side] = {}
        for chrom in chrom_sizes:
            path = root / f'{side}__{chrom}_gaps.tsv'
            path.write_text('chrom\tbin_start\tbin_end\n')
            paths[side][chrom] = str(path)
    return paths


def test_render_locus_records_point_state_and_marks_the_point(monkeypatch, tmp_path):
    captured = {}
    monkeypatch.setattr(plotter, "_save", lambda figure, paths, dpi: captured.update(figure=figure))
    locus = {"comparison": "A__vs__B", "chrom": "chr1", "event_start": 4000, "event_end": 8000,
             "point_state": "gained_in_B", "point_source": "summit", "evidence_tier": "high"}
    plotter.render_locus(
        _synthetic_panels(), SETTINGS, locus, "A", "B", [], [], 0, 16000,
        {"png": str(tmp_path / "x.png")}, point_bp=6000, tracks=_synthetic_tracks(),
    )
    figure = captured["figure"]
    assert figure._suptitle is None
    assert figure.locus_diagnostics["classification"] == "gained_in_B / summit / high"
    assert [t.get_text() for t in figure.axes[13].get_xticklabels()] == ["0", "Chr1", "16 kb"]
    marked = [
        axis for axis in figure.axes
        if any(line.get_xdata()[0] == 6000 for line in axis.get_lines())
    ]
    # Six columns in two sample rows, plus the difference and insulation panels.
    assert len(marked) == 14
    plt.close(figure)


def test_delta_panel_carries_no_sample_boundaries(monkeypatch, tmp_path):
    """The Δ column spans both rows and has no y-label; A's lines must not appear.

    A white span in Δ would read as "a boundary in this difference", with
    nothing saying it belongs to sample A, and the design forbids cross-drawing
    boundaries. The point crosshair stays, since it marks the locus on every
    panel.
    """
    calls = []
    real_draw = plotter._draw

    def spy(axis, matrix, start, end, norm, cmap, boundaries, point_bp=None):
        calls.append({"boundaries": list(boundaries), "point_bp": point_bp})
        return real_draw(axis, matrix, start, end, norm, cmap, boundaries, point_bp)

    monkeypatch.setattr(plotter, "_draw", spy)
    monkeypatch.setattr(plotter, "_save", lambda figure, paths, dpi: plt.close(figure))
    locus = {"comparison": "A__vs__B", "chrom": "chr1", "event_start": 4000, "event_end": 8000,
             "point_state": "gained_in_B", "point_source": "summit", "evidence_tier": "high"}
    plotter.render_locus(
        _synthetic_panels(), SETTINGS, locus, "A", "B",
        [(1000, 2000)], [(3000, 4000)], 0, 16000,
        {"png": str(tmp_path / "x.png")}, point_bp=6000, tracks=_synthetic_tracks(),
    )
    # Six two-row columns then Δ: raw_a, raw_b, iced_a, ..., gaussian_b, delta.
    assert len(calls) == 13
    assert calls[0]["boundaries"] == []
    assert calls[1]["boundaries"] == []
    assert calls[-1]["boundaries"] == []
    assert calls[-1]["point_bp"] == 6000


def test_render_placeholder_closes_its_figure_when_saving_fails(monkeypatch):
    """A placeholder write failure must not leak the figure it drew."""
    def boom(figure, paths, dpi):
        raise OSError("disk full")

    monkeypatch.setattr(plotter, "_save", boom)
    before = set(plt.get_fignums())
    with pytest.raises(OSError, match="disk full"):
        plotter.render_placeholder({"png": "unused.png"}, "failed: x", 100)
    assert set(plt.get_fignums()) == before


# ── batch reuse ───────────────────────────────────────────────────────────────
#
# One batch is one process. Without a cache, every locus re-opens the same four
# coolers and re-loads the same whole-chromosome ln(O/E) npz, which on a real
# genome is what pushed a 50-locus job through its 5 GB ceiling.

def _write_oe_band(path, n_bins=250):
    """A sparse ln(O/E) with finite values at distance 2..5 from the diagonal."""
    rows, cols, data = [], [], []
    for i in range(n_bins):
        for j in range(i + 2, min(i + 6, n_bins)):
            value = 0.01 * i + 0.1 * (j - i)
            rows.extend([i, j])
            cols.extend([j, i])
            data.extend([value, value])
    sp.save_npz(str(path), sp.csr_matrix((data, (rows, cols)), shape=(n_bins, n_bins)))


class _FakeSelector:
    def __init__(self, value):
        self.value = value

    def fetch(self, region):
        _, span = region.split(":")
        start, end = (int(part) for part in span.split("-"))
        bins = (end - start) // 4000
        return np.full((bins, bins), self.value, dtype=float)


class _FakeCooler:
    def __init__(self, path, opens, chrom_sizes):
        opens[path] = opens.get(path, 0) + 1
        self.chromsizes = pd.Series(chrom_sizes)
        self.info = {"sum": 1_000_000.0}
        self.binsize = 4000

    def bins(self):
        return _FakeBinsSelector()

    def matrix(self, balance=False):
        return _FakeSelector(1.0)


def _snapshot_main(monkeypatch, tmp_path):
    root, batches, config, *_ = _batch_fixture(tmp_path)
    frame = pd.read_csv(batches, sep="\t").iloc[:1].copy()
    frame["comparison"] = "opaque_label"
    frame.to_csv(batches, sep="\t", index=False)
    import yaml
    snapshot = yaml.safe_load(config.read_text())
    snapshot.update(comparison="opaque_label", sample_a="actual_A", sample_b="actual_B")
    seed_tracks(root, ('actual_A', 'actual_B'), snapshot['chroms'])
    snapshot['track_source_paths'] = track_source_paths(root, 'actual_A', 'actual_B', snapshot['chroms'], 32000)
    config.write_text(yaml.safe_dump(snapshot))
    monkeypatch.setattr(plotter, "validate_report", lambda *a, **kw: {
        side: pd.DataFrame(columns=["chrom", "start", "end"]) for side in ("a", "b")})
    argv = ["--batches", str(batches), "--batch-id", "b0000", "--manifest", str(root / "manifest.tsv"),
            "--config", str(config), "--comparison", "opaque_label", "--boundaries-a", str(root / "validated-a.tsv"),
            "--boundaries-b", str(root / "validated-b.tsv"), "--provenance-report", str(root / "validated.json")]
    gaps = _empty_gaps(root, snapshot['chroms'])
    for side in ('a', 'b'):
        argv.extend(['--gaps-' + side, *gaps[side].values()])
    return root, batches, config, argv


@pytest.mark.parametrize("dpi,context,sigma", [(60, 8000, 1.0), (72, 16000, 2.5), (84, 12000, 3.5)])
def test_snapshot_settings_and_samples_reach_render_call(monkeypatch, tmp_path, dpi, context, sigma):
    import yaml
    root, _, config, argv = _snapshot_main(monkeypatch, tmp_path)
    snapshot = yaml.safe_load(config.read_text())
    snapshot["locus_heatmap"].update(dpi=dpi, context_bp=context)
    snapshot["smoothing"]["sigma"] = sigma
    config.write_text(yaml.safe_dump(snapshot))
    assembled, rendered = [], []
    def assemble(locus, settings, actual_sigma, inputs, sample_a, sample_b, *rest):
        assembled.append((settings.context_bp, actual_sigma, sample_a, sample_b))
        return {"status": "ok", "start": 0, "end": 4000, "panels": {}}
    def render(panels, settings, locus, sample_a, sample_b, *rest, **kwargs):
        rendered.append((settings.dpi, settings.formats, sample_a, sample_b))
    monkeypatch.setattr(plotter, "assemble_panels", assemble)
    monkeypatch.setattr(plotter, "render_locus", render)
    plotter.main(argv)
    assert assembled == [(context, sigma, "actual_A", "actual_B")]
    assert rendered == [(dpi, ("png",), "actual_A", "actual_B")]


def test_invalid_output_path_fails_before_rendering_or_placeholder(monkeypatch, tmp_path):
    _, batches, _, argv = _snapshot_main(monkeypatch, tmp_path)
    frame = pd.read_csv(batches, sep="\t")
    frame["png"] = str(tmp_path / "outside.png")
    frame.to_csv(batches, sep="\t", index=False)
    def forbidden(*args, **kwargs):
        pytest.fail("invalid path must fail before a rendering/placeholder call")
    monkeypatch.setattr(plotter, "assemble_panels", forbidden)
    monkeypatch.setattr(plotter, "render_placeholder", forbidden)
    with pytest.raises(ValueError, match="output path"):
        plotter.main(argv)


@pytest.mark.parametrize("failure", ["no_coverage", "missing_weight", "exception"])
def test_placeholder_manifest_records_reason(monkeypatch, tmp_path, failure):
    root, _, _, argv = _snapshot_main(monkeypatch, tmp_path)
    def assemble(*args):
        if failure == "missing_weight":
            raise plotter.MissingWeightError("weights absent")
        if failure == "exception":
            raise ValueError("scientific failure")
        return {"status": "no_coverage"}
    monkeypatch.setattr(plotter, "assemble_panels", assemble)
    monkeypatch.setattr(plotter, "render_placeholder", lambda *a: None)
    exit_code = plotter.main(argv)
    if failure == "exception":
        assert exit_code == 1
        assert not (root / "manifest.tsv").exists()
        manifest = root / "batch_b0000.failed.tsv"
    else:
        manifest = root / "manifest.tsv"
    row = pd.read_csv(manifest, sep="\t", keep_default_na=False).iloc[0]
    assert row["status_detail"]
    expected = {"no_coverage": "no_coverage", "missing_weight": "weights absent", "exception": "scientific failure"}[failure]
    assert expected in row["status_detail"]


def _batch_fixture(tmp_path):
    """Five loci, three on chr1 then two on chr2, plus one file per input family."""
    root = tmp_path / "batch"
    (root / "oe").mkdir(parents=True)
    (root / "out").mkdir()
    chrom_sizes = {"chr1": 1_000_000, "chr2": 1_000_000}

    oe = {}
    for sample in ("A", "B"):
        oe[sample] = {}
        for chrom in ("chr1", "chr2"):
            path = root / "oe" / f"{sample}__{chrom}_oe.npz"
            _write_oe_band(path)
            oe[sample][chrom] = str(path)

    raw = {s: {c: str(root / "raw" / f"{s}__{c}.raw.cool") for c in chrom_sizes}
           for s in ("A", "B")}
    iced = {s: {c: str(root / "balanced" / f"{s}__{c}_iced.cool") for c in chrom_sizes}
            for s in ("A", "B")}

    rows = []
    loci = [("chr1", 100_000), ("chr1", 200_000), ("chr1", 300_000),
            ("chr2", 100_000), ("chr2", 200_000)]
    for index, (chrom, start) in enumerate(loci):
        rows.append({
            "batch_id": "b0000",
            "locus_id": f"locus{index}",
            "comparison": "A__vs__B",
            "region_id": f"region{index}",
            "chrom": chrom,
            "event_start": start,
            "event_end": start + 8_000,
            "point_state": "gained_in_B",
            "point_source": "summit",
            "point_bp": start + 4_000,
            "evidence_tier": "high",
            "png": str(root / "out" / f"locus{index}.png"),
        })
    batches = root / "batches.tsv"
    pd.DataFrame(rows).to_csv(batches, sep="\t", index=False)

    config = root / "config.yaml"
    config.write_text(
        "resolution: 4000\n"
        "comparison: A__vs__B\nsample_a: A\nsample_b: B\n"
        f"source_outdir: {root}\noutput_outdir: {root / 'out'}\n"
        "smoothing: {sigma: 1.0}\n"
        "locus_heatmap:\n"
        "  enabled: true\n"
        "  loci_per_batch: 50\n"
        "  context_bp: 8000\n"
        "  resolution: 4000\n"
        "  panels: [raw, iced, ln_oe, gap_filled, zscore, gaussian, delta]\n"
        "  colour_percentiles: [2, 98]\n"
        "  delta_percentiles: [1, 99]\n"
        "  dpi: 60\n"
        "  formats: [png]\n"
        "  gap_scale: w100\n"
        "  max_bins: 2000\n"
    )
    for name in ("validated-a.tsv", "validated-b.tsv", "validated.json"):
        (root / name).write_text("validated by isolated test\n")
    import yaml
    seed_tracks(root, ('A', 'B'), chrom_sizes)
    snapshot = yaml.safe_load(config.read_text())
    snapshot['chroms'] = list(chrom_sizes)
    snapshot['track_source_paths'] = track_source_paths(root, 'A', 'B', chrom_sizes, 32000)
    config.write_text(yaml.safe_dump(snapshot))
    return root, batches, config, chrom_sizes, raw, iced, oe


def test_a_batch_opens_and_loads_each_input_once(monkeypatch, tmp_path):
    """Per-chromosome work belongs to the chromosome, not to every locus on it.

    Three loci on chr1 and two on chr2 must cost one cooler open and one npz
    load per (path, chromosome). Re-doing them per locus is the defect: ~200
    cooler opens and ~100 whole-chromosome sparse loads in a 50-locus batch.
    """
    root, batches, config, chrom_sizes, raw, iced, oe = _batch_fixture(tmp_path)

    # This test isolates matrix reuse; scientific report validation has its own
    # fixtures and source-replacement regressions in test_locus_heatmap_provenance.
    monkeypatch.setattr(plotter, "validate_report", lambda *a, **kw: {
        side: pd.DataFrame(columns=["chrom", "start", "end"]) for side in ("a", "b")})

    opens = {}
    monkeypatch.setattr(
        plotter.cooler, "Cooler",
        lambda path: _FakeCooler(path, opens, chrom_sizes),
    )
    loads = {}
    real_load_npz = sp.load_npz

    def counting_load_npz(path, *args, **kwargs):
        loads[str(path)] = loads.get(str(path), 0) + 1
        return real_load_npz(path, *args, **kwargs)

    monkeypatch.setattr(plotter.sp, "load_npz", counting_load_npz)

    manifest = root / "batch_b0000.manifest.tsv"
    plotter.main([
        "--batches", str(batches),
        "--batch-id", "b0000",
        "--manifest", str(manifest),
        "--config", str(config),
        "--comparison", "A__vs__B",
        "--boundaries-a", str(root / "validated-a.tsv"), "--boundaries-b", str(root / "validated-b.tsv"),
        "--provenance-report", str(root / "validated.json"),
        "--raw-a", *raw["A"].values(),
        "--raw-b", *raw["B"].values(),
        "--iced-a", *iced["A"].values(),
        "--iced-b", *iced["B"].values(),
        "--oe-a", *oe["A"].values(),
        "--oe-b", *oe["B"].values(),
        "--gaps-a", *_empty_gaps(root, chrom_sizes)['a'].values(),
        "--gaps-b", *_empty_gaps(root, chrom_sizes)['b'].values(),
    ])

    assert {path: count for path, count in loads.items() if count != 1} == {}
    assert set(loads) == set(oe["A"].values()) | set(oe["B"].values())
    assert {path: count for path, count in opens.items() if count != 1} == {}
    assert set(opens) == set(raw["A"].values()) | set(raw["B"].values()) \
        | set(iced["A"].values()) | set(iced["B"].values())

    rendered = pd.read_csv(manifest, sep="\t")
    assert list(rendered["status"]) == ["ok"] * 5
    assert all(Path(path).exists() for path in rendered["png"])


def test_a_cached_locus_assembles_the_same_panels_as_an_uncached_one(monkeypatch, tmp_path):
    """Reuse is a performance fix, not a redesign: the panels must not move."""
    root, _, _, chrom_sizes, raw, iced, oe = _batch_fixture(tmp_path)
    monkeypatch.setattr(
        plotter.cooler, "Cooler", lambda path: _FakeCooler(path, {}, chrom_sizes)
    )
    locus = {
        "locus_id": "locus0", "comparison": "A__vs__B", "region_id": "region0",
        "chrom": "chr1", "event_start": 100_000, "event_end": 108_000,
        "point_state": "gained_in_B", "point_source": "summit",
        "point_bp": 104_000, "evidence_tier": "high",
    }
    inputs = {
        "raw": {"a": raw["A"], "b": raw["B"]},
        "iced": {"a": iced["A"], "b": iced["B"]},
        "oe": {"a": oe["A"], "b": oe["B"]},
        "gaps": _empty_gaps(root, chrom_sizes), "sample_sizes": {"a": chrom_sizes, "b": chrom_sizes},
        "sizes": chrom_sizes,
    }

    uncached = plotter.assemble_panels(
        locus, SETTINGS, 1.0, inputs, "A", "B", {"a": 1e6, "b": 1e6}
    )
    cached = plotter.assemble_panels(
        locus, SETTINGS, 1.0, inputs, "A", "B", {"a": 1e6, "b": 1e6},
        plotter.BatchCache(),
    )

    assert uncached["status"] == cached["status"] == "ok"
    assert uncached["start"] == cached["start"] and uncached["end"] == cached["end"]
    explicit = plotter.assemble_panels(
        locus, SETTINGS, 1.0, inputs, "A", "B", {"a": 1e6, "b": 1e6},
        plotter.BatchCache(), viewport=(uncached['start'], uncached['end']),
    )
    assert set(uncached["panels"]) == set(cached["panels"])
    for key, expected in uncached["panels"].items():
        actual = cached["panels"][key]
        assert expected.shape == actual.shape, key
        assert np.array_equal(np.isnan(expected), np.isnan(actual)), key
        assert np.allclose(expected, actual, equal_nan=True), key
        assert np.allclose(expected, explicit['panels'][key], equal_nan=True), key


def test_the_matrix_cache_holds_one_chromosome_at_a_time(tmp_path):
    """Holding every chromosome would hold the genome; the batch moves on."""
    paths = {
        ("chr1", "A"): tmp_path / "A__chr1_oe.npz",
        ("chr1", "B"): tmp_path / "B__chr1_oe.npz",
        ("chr2", "A"): tmp_path / "A__chr2_oe.npz",
    }
    for path in paths.values():
        sp.save_npz(str(path), sp.csr_matrix((6, 6)))

    cache = plotter.BatchCache()
    first = cache.oe_matrix(str(paths[("chr1", "A")]), "chr1")
    cache.oe_matrix(str(paths[("chr1", "B")]), "chr1")
    assert len(cache.matrices) == 2
    assert cache.oe_matrix(str(paths[("chr1", "A")]), "chr1") is first

    cache.oe_matrix(str(paths[("chr2", "A")]), "chr2")
    assert list(path for path, _ in cache.matrices) == [str(paths[("chr2", "A")])]
    assert cache.oe_matrix(str(paths[("chr2", "A")]), "chr2") is not first


def test_render_locus_closes_its_figure_when_the_chip_raises():
    """A stale table must not leave one half-built figure per locus registered.

    `_save` closes on the success path. The chip is read before `_save`, so a
    `KeyError` there used to escape with the figure still in matplotlib's
    registry, and `main`'s per-locus handler then drew a placeholder on top of
    it.
    """
    locus = {"comparison": "A__vs__B", "chrom": "chr1", "event_start": 4000, "event_end": 8000,
             "point_source": "summit", "evidence_tier": "high"}
    before = set(plt.get_fignums())
    with pytest.raises(KeyError, match="point_state"):
        plotter.render_locus(
            _synthetic_panels(), SETTINGS, locus, "A", "B", [], [], 0, 16000,
            {"png": "unused.png"}, point_bp=6000, tracks=_synthetic_tracks(),
        )
    assert set(plt.get_fignums()) == before


# ── shared complete-bin grid ──────────────────────────────────────────────────

def test_terminal_partial_bin_is_excluded():
    locus = pd.Series({"chrom": "chr1", "event_start": 8000, "event_end": 12000})
    assert plotter.locus_interval(locus, SETTINGS, {"chr1": 18000}) == (0, 16000)


def test_non_aligned_event_snaps_inward():
    locus = pd.Series({"chrom": "chr1", "event_start": 100001, "event_end": 108001})
    assert plotter.locus_interval(locus, SETTINGS, {"chr1": 1000000}) == (96000, 116000)


def test_common_chrom_sizes_uses_only_shared_shorter_chromosomes():
    assert plotter.common_chrom_sizes(
        {"chr1": 18000, "only_a": 4000}, {"chr1": 20000, "only_b": 8000}
    ) == {"chr1": 18000}


@pytest.mark.parametrize("shape", [(3, 3), (4, 5)])
def test_oe_grid_rejects_missing_tail_or_non_square_source(tmp_path, shape):
    path = tmp_path / "short_oe.npz"
    sp.save_npz(path, sp.csr_matrix(shape))
    with pytest.raises(ValueError, match="grid"):
        plotter._densify_ln_oe(path, "chr1", 0, 16000, 4000)


def test_gap_grid_rejects_off_grid_start_in_window(tmp_path):
    path = tmp_path / "gaps.tsv"
    pd.DataFrame({"chrom": ["chr1"], "bin_start": [4001]}).to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match="grid"):
        plotter._gap_bin_mask(path, "chr1", 0, 16000, 4000, 4)


def _real_terminal_batch(monkeypatch, tmp_path, size_a=18000, size_b=20000):
    root, batches, _, argv = _snapshot_main(monkeypatch, tmp_path)
    frame = pd.read_csv(batches, sep="\t")
    frame.loc[:, "event_start"] = 8000
    frame.loc[:, "event_end"] = 12000
    frame.loc[:, "point_bp"] = 10000
    frame.to_csv(batches, sep="\t", index=False)
    paths = {}
    for side, size in (("a", size_a), ("b", size_b)):
        chrom = "chr2" if size is None else "chr1"
        size = 20000 if size is None else size
        starts = np.arange(0, size, 4000)
        bins = pd.DataFrame({"chrom": chrom, "start": starts,
                             "end": np.minimum(starts + 4000, size), "weight": 1.0})
        rows, cols = np.triu_indices(len(starts))
        pixels = pd.DataFrame({"bin1_id": rows, "bin2_id": cols, "count": rows + cols + 1})
        for family, suffix in (("raw", ".raw.cool"), ("iced", "_iced.cool")):
            path = root / f"{side}__{chrom}{suffix}"
            plotter.cooler.create_cooler(str(path), bins, pixels)
            argv.extend([f"--{family}-{side}", str(path)])
            paths[(family, side)] = path
        path = root / f"{side}__{chrom}_oe.npz"
        _write_oe_band(path, len(starts))
        argv.extend([f"--oe-{side}", str(path)])
        paths[("oe", side)] = path
    return root, batches, argv, paths


@pytest.mark.parametrize("size_a,size_b", [(18000, 20000), (20000, 18000)])
def test_real_coolers_render_all_panels_on_shared_complete_grid(monkeypatch, tmp_path, size_a, size_b):
    root, _, argv, _ = _real_terminal_batch(monkeypatch, tmp_path, size_a, size_b)
    observed = []
    original_render = plotter.render_locus
    def render(panels, settings, locus, sample_a, sample_b, boundaries_a, boundaries_b,
               start, end, output_paths, **kwargs):
        observed.append((start, end, {key: value.shape for key, value in panels.items()}))
        # Exercise the real plotting extents and point lines as well as assembly.
        original_render(panels, settings, locus, sample_a, sample_b,
                        boundaries_a, boundaries_b, start, end, output_paths, **kwargs)
    monkeypatch.setattr(plotter, "render_locus", render)
    plotter.main(argv)
    row = pd.read_csv(root / "manifest.tsv", sep="\t").iloc[0]
    assert row["status"] == "ok"
    assert (row["plot_start"], row["plot_end"]) == (0, 16000)
    assert len(observed) == 1
    assert observed[0][:2] == (0, 16000)
    assert set(observed[0][2].values()) == {(4, 4)}
    assert Path(row["png"]).is_file()


def test_missing_sample_a_chromosome_is_not_borrowed_from_b(monkeypatch, tmp_path):
    root, _, argv, _ = _real_terminal_batch(monkeypatch, tmp_path, None, 20000)
    observed = []
    original = plotter.assemble_panels
    def assemble(locus, settings, sigma, inputs, *rest):
        observed.append(inputs["sizes"])
        return original(locus, settings, sigma, inputs, *rest)
    monkeypatch.setattr(plotter, "assemble_panels", assemble)
    plotter.main(argv)
    row = pd.read_csv(root / "manifest.tsv", sep="\t").iloc[0]
    assert observed == [{}]
    assert row["status"] == "missing_cooler"


@pytest.mark.parametrize("point", [16000, 17000, -1])
def test_point_outside_full_bin_window_has_specific_manifest_reason(monkeypatch, tmp_path, point):
    root, batches, argv, _ = _real_terminal_batch(monkeypatch, tmp_path)
    frame = pd.read_csv(batches, sep="\t")
    frame.loc[:, "point_bp"] = point
    frame.to_csv(batches, sep="\t", index=False)
    monkeypatch.setattr(plotter, "render_locus", lambda *a, **kw: pytest.fail("outside point rendered"))
    plotter.main(argv)
    row = pd.read_csv(root / "manifest.tsv", sep="\t").iloc[0]
    assert row["status"] == "no_coverage"
    assert row["status_detail"] == "point_outside_full_bin_window"


def test_empty_clipped_window_skips_matrix_reads():
    locus = {"chrom": "chr1", "event_start": 20000, "event_end": 22000}
    result = plotter.assemble_panels(locus, SETTINGS, 1.0, {"sizes": {"chr1": 2000}},
                                     "A", "B", {"a": 1e6, "b": 1e6})
    assert result["status"] == "no_coverage"
    assert result["panels"] == {}


@pytest.mark.parametrize("defect", ["resolution", "start", "end", "shape"])
@pytest.mark.parametrize("family,side", [("raw", "a"), ("raw", "b"), ("iced", "a"), ("iced", "b")])
def test_panel_grid_rejects_misaligned_cooler(monkeypatch, tmp_path, defect, family, side):
    root, _, _, chrom_sizes, raw, iced, oe = _batch_fixture(tmp_path)
    paths = {"raw": {"a": raw["A"], "b": raw["B"]},
             "iced": {"a": iced["A"], "b": iced["B"]},
             "oe": {"a": oe["A"], "b": oe["B"]},
             "gaps": _empty_gaps(root, chrom_sizes), "sample_sizes": {"a": chrom_sizes, "b": chrom_sizes}, "sizes": chrom_sizes}
    broken = paths[family][side]["chr1"]
    def handle(path):
        result = _FakeCooler(path, {}, chrom_sizes)
        if path == broken:
            if defect == "resolution":
                result.binsize = 2000
            elif defect == "shape":
                result.matrix = lambda **kw: _WrongShapeSelector()
            else:
                normal = result.bins
                def bins():
                    selector = normal()
                    original = selector.fetch
                    def fetch(region):
                        frame = original(region)
                        frame.loc[frame.index[0], defect] += 1
                        return frame
                    selector.fetch = fetch
                    return selector
                result.bins = bins
        return result
    monkeypatch.setattr(plotter.cooler, "Cooler", handle)
    monkeypatch.setattr(plotter, "build_panels", lambda *a: pytest.fail("invalid grid reached derived panels"))
    locus = {"chrom": "chr1", "event_start": 100000, "event_end": 108000, "point_bp": 104000}
    with pytest.raises(ValueError, match="grid"):
        plotter.assemble_panels(locus, SETTINGS, 1.0, paths, "A", "B", {"a": 1e6, "b": 1e6})


class _WrongShapeSelector:
    def fetch(self, region):
        return np.ones((5, 5))


class _FakeBinsSelector:
    def fetch(self, region):
        chrom, span = region.split(":")
        lo, hi = map(int, span.split("-"))
        starts = np.arange(lo, hi, 4000)
        return pd.DataFrame({"chrom": chrom, "start": starts, "end": starts + 4000, "weight": 1.0})


@pytest.mark.parametrize('reason', ['no_coverage', 'missing_weight'])
def test_placeholder_write_failure_keeps_failed_diagnostic(monkeypatch, tmp_path, reason):
    root, _, _, argv = _snapshot_main(monkeypatch, tmp_path)
    def assemble(*args):
        if reason == 'missing_weight':
            raise plotter.MissingWeightError('no weights')
        return {'status': reason}
    def failed_write(*args):
        raise OSError('disk write failure')
    monkeypatch.setattr(plotter, 'assemble_panels', assemble)
    monkeypatch.setattr(plotter, 'render_placeholder', failed_write)
    assert plotter.main(argv) == 1
    assert not (root / 'manifest.tsv').exists()
    table = pd.read_csv(root / 'batch_b0000.failed.tsv', sep='\t')
    assert table['status'].tolist() == ['failed']
    assert 'disk write failure' in table.iloc[0]['status_detail']


def test_weighted_fill_prefers_unique_same_row_minimum():
    from sliding_window import _fill_gaps_2d_nearest
    matrix = np.full((16, 16), np.nan)
    matrix[5, 13] = matrix[13, 5] = 1.0
    matrix[7, 12] = matrix[12, 7] = 2.0
    gap = np.zeros(16, dtype=bool)
    gap[10] = True          # only short-gap pixels are filled
    assert _fill_gaps_2d_nearest(matrix, gap)[5, 10] == 1.0
    assert plotter.fill_gaps_vectorized(matrix, gap)[5, 10] == 1.0


@pytest.mark.parametrize("seed", range(6))
def test_weighted_lookup_sparse_asymmetric_and_tied_sources(seed):
    rng = np.random.default_rng(seed)
    source = rng.random((19, 23)) < 0.035
    source[3, 8] = source[5, 6] = True
    target = ~source
    yy, xx = plotter._nearest_source_indices(source, target)
    sy, sx = np.where(source)
    for y, x, actual_y, actual_x in zip(*np.where(target), yy, xx):
        score = np.hypot(sy-y, sx-x) - 0.5*(sy == y) - 0.5*(sx == x)
        actual = np.hypot(actual_y-y, actual_x-x) - 0.5*(actual_y == y) - 0.5*(actual_x == x)
        assert actual == pytest.approx(score.min())


@pytest.mark.parametrize("value", [0.0, np.nan])
@pytest.mark.parametrize("gap_bins", [[], [3], [3, 4], [3, 4, 5]])
def test_weighted_fill_empty_zero_and_exact_masks(value, gap_bins):
    from sliding_window import _fill_gaps_2d_nearest
    matrix = np.full((12, 12), value)
    gap = np.zeros(12, dtype=bool)
    gap[gap_bins] = True
    assert np.allclose(plotter.fill_gaps_vectorized(matrix, gap),
                       _fill_gaps_2d_nearest(matrix, gap), equal_nan=True)


def test_rendered_asymmetric_signed_columns_share_zero_centred_norm(monkeypatch, tmp_path):
    captured = {}
    monkeypatch.setattr(plotter, "_save", lambda figure, paths, dpi: captured.update(figure=figure))
    panels = _synthetic_panels()
    for key in panels:
        panels[key] = np.linspace(-1, 5, 16).reshape(4, 4)
    for key in ("raw_a", "raw_b", "iced_a", "iced_b"):
        panels[key] = np.linspace(1, 5, 16).reshape(4, 4)
    locus = {"comparison": "A_vs_B", "chrom": "chr1", "event_start": 4000, "event_end": 8000,
             "point_state": "gained_in_B", "point_source": "summit", "evidence_tier": "high"}
    plotter.render_locus(panels, SETTINGS, locus, "A", "B", [], [], 0, 16000,
                        {"png": str(tmp_path / "norm.png")}, point_bp=6000, tracks=_synthetic_tracks())
    images = [axis.images[0] for axis in captured["figure"].axes if axis.images]
    assert len(images) == 13
    for column in range(6):
        norm = images[column].norm
        assert norm is images[column+6].norm
        if column >= 2:
            # The accepted publication template keeps the empirical negative
            # and positive tails for log ratios and fills. Zero stays neutral.
            assert norm(0.0) == pytest.approx(0.5)
            if column in (2, 3):
                assert (norm.vmin, norm.vmax) == pytest.approx((-1.0, 5.0))
                np.testing.assert_allclose(norm([-8.0, -1.0, 0.0, 5.0, 8.0]),
                                           [0.0, 0.0, 0.5, 1.0, 1.0])
            else:
                assert (norm.vmin, norm.vmax) == pytest.approx((-5.0, 5.0))
        else:
            assert (norm.vmin, norm.vmax) == pytest.approx((1.0, 5.0))
    assert (images[-1].norm.vmin, images[-1].norm.vmax) == pytest.approx((-5.0, 5.0))
    plt.close(captured["figure"])


def test_too_wide_manifest_preserves_aligned_interval_and_limit(monkeypatch, tmp_path):
    root, _, config, argv = _snapshot_main(monkeypatch, tmp_path)
    from dataclasses import replace
    settings = replace(SETTINGS, context_bp=8000, max_bins=2)
    original_assemble = plotter.assemble_panels
    def assemble(locus, *args):
        return original_assemble(locus, settings, 1.0, {"sizes": {"chr1": 1_000_000}},
                                 "A", "B", {})
    monkeypatch.setattr(plotter, "assemble_panels", assemble)
    monkeypatch.setattr(plotter, "render_placeholder", lambda *a: None)
    plotter.main(argv)
    row = pd.read_csv(root / "manifest.tsv", sep="\t").iloc[0]
    assert row.status == "too_wide"
    assert (row.plot_start, row.plot_end) == (92000, 116000)
    assert "width_bins=6" in row.status_detail and "max_bins=2" in row.status_detail
