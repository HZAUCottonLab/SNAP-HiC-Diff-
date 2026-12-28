import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import sliding_window as sliding
import plot_locus_heatmap as plot

@pytest.mark.parametrize('length', [1, 2, 3, 4])
def test_runs_classified_before_clipping(length):
    mask = np.zeros(16, bool)
    mask[5:5+length] = True
    short, hard = sliding.classify_gap_bins(mask, max_fill_bins=3)
    assert short[5:5+length].all() == (length <= 3)
    assert hard[5:5+length].all() == (length > 3)
    for lo, hi in ((0, 7), (7, 16)):
        result = plot.fill_gaps_classified(np.full((hi-lo, hi-lo), .5), short[lo:hi], hard[lo:hi])
        assert np.isnan(result[hard[lo:hi], :]).all()

def test_explicit_sources():
    values = np.full((8, 8), np.nan)
    off = np.zeros(8, bool)
    assert np.isnan(plot.fill_gaps_classified(values, off, off)).all()
    values[0, 7] = 0.0
    gap = off.copy()
    gap[4] = True
    assert plot.fill_gaps_classified(values, gap, off)[0, 4] == 0.0
    assert np.isnan(plot.fill_gaps_classified(values, off, off)[0, 4])
    values[0, 7] = np.inf
    values[2, 2] = -2
    assert np.isnan(plot.fill_gaps_classified(values, gap, off)).all()

def test_cache_full_chromosome_and_validation(tmp_path):
    path = tmp_path / 'gaps.tsv'
    path.write_text('chrom\tbin_start\tbin_end\nchr1\t12\t16\nchr1\t8\t12\nchr1\t4\t8\nchr1\t0\t4\nchr1\t4\t8\n')
    cache = plot.BatchCache()
    short, hard = cache.gap_classes(path, 'chr1', 24, 4, 3)
    assert hard[:4].all() and not short.any()
    path.write_text('chrom\tbin_start\tbin_end\nchr1\t1\t4\n')
    with pytest.raises(ValueError):
        plot.BatchCache().gap_classes(path, 'chr1', 24, 4, 3)

def test_default_and_separate_samples():
    a = np.zeros(12, bool)
    b = np.zeros(12, bool)
    a[2:5] = True
    b[5:8] = True
    sa, ha = sliding.classify_gap_bins(a, max_fill_bins=3)
    sb, hb = sliding.classify_gap_bins(b, max_fill_bins=3)
    assert sa[2:5].all() and sb[5:8].all() and not (ha | hb).any()
    assert sliding.classify_gap_bins(a)[1][2:5].all()

@pytest.mark.parametrize('row', ['chr1\t1\t4', 'chr1\t0\t5', 'chr2\t0\t4', 'chr1\t-4\t0', 'chr1\t24\t28'])
def test_invalid_gap_coordinates(tmp_path, row):
    path = tmp_path / 'gaps.tsv'
    path.write_text('chrom\tbin_start\tbin_end\n' + row + '\n')
    with pytest.raises(ValueError):
        plot.BatchCache().gap_classes(path, 'chr1', 24, 4, 3)

def test_empty_missing_and_cache_release(tmp_path):
    path = tmp_path / 'empty.tsv'
    path.write_text('chrom\tbin_start\tbin_end\n')
    cache = plot.BatchCache()
    short, hard = cache.gap_classes(path, 'chr1', 25, 4, 3)
    assert len(short) == 7 and not (short | hard).any()
    cache._release_chromosomes_other_than('chr2')
    assert not cache.gap_cache
    with pytest.raises(FileNotFoundError):
        cache.gap_classes(tmp_path / 'missing', 'chr1', 24, 4, 3)

def test_fill_negative_infinity_and_short_hard_intersection():
    values = np.full((12, 12), np.nan)
    values[0, 11] = -2
    values[0, 10] = -np.inf
    short = np.zeros(12, bool)
    hard = np.zeros(12, bool)
    short[4] = True
    hard[8] = True
    filled = plot.fill_gaps_classified(values, short, hard)
    assert np.isnan(filled[0, 10]) and filled[4, 11] == -2
    assert np.isnan(filled[4, 8]) and np.isnan(filled[8, :]).all()
    with pytest.raises(ValueError):
        plot.fill_gaps_classified(values, short, short)

def test_build_panels_uses_supplied_classification():
    values = np.ones((12, 12))
    short = np.zeros(12, bool)
    hard = np.zeros(12, bool)
    hard[3:5] = True
    filled, zscore, smooth = plot.build_panels(values, hard, 1, gap_classes=(short, hard))
    assert all(np.isnan(panel[3, :]).all() for panel in (filled, zscore, smooth))

def test_v2_layout_physical_geometry():
    fig = plot.plt.figure(figsize=plot.figure_size('H1398', 'L134'))
    try:
        axes = plot.layout_axes(fig)
        report = plot.geometry_report(fig, axes)
        assert len(report['heatmaps']) == 13
        assert all(abs(item['ratio'] - 1) < 1e-3 for item in report['heatmaps'])
        assert all(abs(item['ratio'] - 8) < 1e-3 for item in report['boundaries'])
        assert all(item['y1'] - item['y0'] == pytest.approx(plot.TRACK * fig.dpi) for item in report['boundaries'])
        assert axes['delta'].get_position().y0 > axes['is'].get_position().y1
        for row in range(2):
            for col in range(6):
                assert axes['boundaries'][row][col].get_position().x0 == pytest.approx(axes['heatmaps'][row][col].get_position().x0)
    finally:
        plot.plt.close(fig)


def test_v2_render_tracks_and_missing_tracks(monkeypatch, tmp_path):
    from types import SimpleNamespace
    import pandas as pd
    values = np.arange(16, dtype=float).reshape(4, 4) - 8
    panels = {'delta': values}
    for key in ('raw', 'iced', 'ln_oe', 'filled', 'zscore', 'gaussian'):
        panels[key + '_a'] = values
        panels[key + '_b'] = values + 1
    settings = SimpleNamespace(layout_version='tracks_v2', is_window_bp=32000, colour_percentiles=(5, 95), delta_percentiles=(5, 95), dpi=72)
    locus = {'chrom': 'chr1', 'point_state': 'gained_in_B', 'point_source': 'summit', 'evidence_tier': 'high'}
    tracks = {'boundaries_a': pd.DataFrame({'center_bp': [4000]}), 'boundaries_b': pd.DataFrame({'center_bp': [12000]}),
              'is': pd.DataFrame({'a': [-0.6, np.nan, 0.2, 0.8], 'b': [-0.4, 0.1, 0.4, 0.7], 'delta': [0.2, np.nan, 0.2, -0.1]}, index=[0, 4000, 8000, 12000])}
    args = (panels, settings, locus, 'H1398', 'L134', [], [], 0, 16000, {'png': str(tmp_path / 'x.png')})
    with pytest.raises(ValueError, match='requires tracks'):
        plot.render_locus(*args)
    captured = {}
    monkeypatch.setattr(plot, '_save', lambda figure, paths, dpi: captured.update(figure=figure))
    plot.render_locus(*args, point_bp=6000, tracks=tracks)
    fig = captured['figure']
    try:
        assert fig._suptitle is None
        assert [ax.get_xlabel() for ax in fig.axes[20:26]] == ['Raw','Iced','Ln(O/E)','Fill gap','Z-score','Gaussian']
        axes = fig.axes
        assert axes[0].get_ylabel() == 'H1398' and axes[6].get_ylabel() == 'L134'
        assert axes[0].images[0].norm is axes[6].images[0].norm
        assert axes[2].images[0].norm.vmin == -axes[2].images[0].norm.vmax
        assert len(axes[0].lines) == 1 and list(axes[0].lines[0].get_xdata()) == [6000, 6000]
        assert axes[12].get_ylabel() == 'Differentiation'
        assert axes[13].get_ylabel() == 'Insulation score'
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        np.testing.assert_allclose(fig.get_size_inches(), plot.figure_size('H1398', 'L134'))
        gaussian_box = axes[11].get_window_extent(renderer)
        is_box = axes[13].get_window_extent(renderer)
        canvas_box = fig.bbox
        labels = [label for label in axes[13].get_yticklabels() if label.get_visible() and label.get_text()]
        assert labels
        for label in labels:
            box = label.get_window_extent(renderer)
            assert not box.overlaps(gaussian_box)
            assert box.x0 >= is_box.x1
            assert canvas_box.x0 <= box.x0 and box.x1 <= canvas_box.x1
            assert canvas_box.y0 <= box.y0 and box.y1 <= canvas_box.y1
        assert [x.get_text() for x in axes[13].get_legend().get_texts()] == ['H1398', 'L134', 'L134 − H1398']
        for line, key, color, style in zip(axes[13].lines[:3], ('a', 'b', 'delta'), ('#66D3C0', '#3C4252', '#fb8500'), ('--', '--', '-')):
            np.testing.assert_array_equal(line.get_xdata(), tracks['is'].index.to_numpy())
            np.testing.assert_equal(line.get_ydata(), tracks['is'][key].to_numpy())
            assert line.get_color() == color and line.get_linestyle() == style
        for row, sample, color, center in ((0, 'H1398', '#66D3C0', 4000), (1, 'L134', '#3C4252', 12000)):
            row_axes = axes[14 + row * 6:20 + row * 6]
            assert row_axes[0].get_ylabel() == sample
            label = row_axes[0].yaxis.label
            box = label.get_window_extent(renderer)
            axis_box = row_axes[0].get_window_extent(renderer)
            assert label.get_ha() == 'right' and label.get_va() == 'center'
            assert box.x1 < axis_box.x0
            assert (box.y0 + box.y1) / 2 == pytest.approx((axis_box.y0 + axis_box.y1) / 2)
            assert canvas_box.contains(box.x0, box.y0) and canvas_box.contains(box.x1, box.y1)
            for axis in row_axes:
                assert len(axis.lines) == 1 and axis.lines[0].get_color() == color
                np.testing.assert_array_equal(axis.lines[0].get_xdata(), [center, center])
                if row == 0:
                    assert len(axis.get_xticks()) == 0
                    assert not any(tick.tick1line.get_visible() or tick.tick2line.get_visible()
                                   for tick in axis.xaxis.get_major_ticks())
                    assert not any(label.get_visible() for label in axis.get_xticklabels())
        assert all(len(axis.get_xticks()) == 0 for axis in axes[20:26])
        for axis in [axes[13]]:
            np.testing.assert_array_equal(axis.get_xticks(), [0, 8000, 16000])
            assert [label.get_text() for label in axis.get_xticklabels()] == ['0', 'Chr1', '16 kb']
    finally:
        plot.plt.close(fig)


def test_v2_real_genomic_tick_labels_stay_within_each_track(monkeypatch, tmp_path):
    from types import SimpleNamespace
    import pandas as pd
    values = np.ones((4, 4))
    panels = {'delta': values}
    for key in ('raw', 'iced', 'ln_oe', 'filled', 'zscore', 'gaussian'):
        panels[key + '_a'] = values
        panels[key + '_b'] = values
    settings = SimpleNamespace(is_window_bp=32000, colour_percentiles=(5, 95), delta_percentiles=(5, 95), dpi=72)
    locus = {'chrom': 'chr1', 'point_state': 'gained_in_B', 'point_source': 'summit', 'evidence_tier': 'high'}
    tracks = {'boundaries_a': pd.DataFrame({'center_bp': []}), 'boundaries_b': pd.DataFrame({'center_bp': []}),
              'is': pd.DataFrame({'a': [1.], 'b': [2.], 'delta': [1.]}, index=[71190000])}
    captured = {}
    monkeypatch.setattr(plot, '_save', lambda figure, paths, dpi: captured.update(figure=figure))
    plot.render_locus(panels, settings, locus, 'H1398', 'L134', [], [], 71040000, 71340000,
                      {'png': str(tmp_path / 'x.png')}, point_bp=71190000, tracks=tracks)
    fig = captured['figure']
    try:
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        for axis in [fig.axes[13]]:
            np.testing.assert_array_equal(axis.get_xticks(), [71040000, 71190000, 71340000])
            labels = axis.get_xticklabels()
            assert [label.get_text() for label in labels] == ['71,040', 'Chr1', '71,340 kb']
            assert [label.get_ha() for label in labels] == ['left', 'center', 'right']
            axis_box = axis.get_window_extent(renderer)
            boxes = [label.get_window_extent(renderer) for label in labels]
            assert all(box.x0 >= axis_box.x0 - 1e-6 and box.x1 <= axis_box.x1 + 1e-6 for box in boxes)
            assert all(left.x1 < right.x0 for left, right in zip(boxes, boxes[1:]))
    finally:
        plot.plt.close(fig)


def test_v2_all_nan_panels_keep_genomic_axes_and_point(monkeypatch, tmp_path):
    from types import SimpleNamespace
    import pandas as pd
    values = np.ones((4, 4))
    panels = {'delta': np.full((4, 4), np.nan)}
    for key in ('raw', 'iced', 'ln_oe', 'filled', 'zscore', 'gaussian'):
        panels[key + '_a'] = values.copy()
        panels[key + '_b'] = values.copy()
    panels['raw_a'][:] = np.nan
    panels['raw_b'][:] = np.nan
    settings = SimpleNamespace(layout_version='tracks_v2', is_window_bp=32000, colour_percentiles=(5, 95), delta_percentiles=(5, 95), dpi=72)
    locus = {'chrom': 'chr1', 'point_state': 'gained_in_B', 'point_source': 'summit', 'evidence_tier': 'high'}
    tracks = {'boundaries_a': pd.DataFrame({'center_bp': []}), 'boundaries_b': pd.DataFrame({'center_bp': []}),
              'is': pd.DataFrame({'a': [1.], 'b': [2.], 'delta': [1.]}, index=[4000])}
    captured = {}
    monkeypatch.setattr(plot, '_save', lambda fig, paths, dpi: captured.update(fig=fig))
    plot.render_locus(panels, settings, locus, 'H1398', 'L134', [], [], 0, 16000,
                      {'png': str(tmp_path / 'x.png')}, point_bp=6000, tracks=tracks)
    fig = captured['fig']
    try:
        for axis in (fig.axes[0], fig.axes[6], fig.axes[12]):
            assert axis.get_xlim() == (0, 16000) and axis.get_ylim() == (16000, 0)
            assert len(axis.get_xticks()) == len(axis.get_yticks()) == 0
            assert len(axis.lines) == 1 and list(axis.lines[0].get_xdata()) == [6000, 6000]
            box = axis.get_window_extent(fig.canvas.get_renderer())
            assert box.width / box.height == pytest.approx(1, abs=1e-3)
    finally:
        plot.plt.close(fig)


def test_v2_save_empty_is_and_error_close(monkeypatch, tmp_path):
    from types import SimpleNamespace
    import pandas as pd
    values = np.eye(4)
    panels = {'delta': values}
    for key in ('raw', 'iced', 'ln_oe', 'filled', 'zscore', 'gaussian'):
        panels[key + '_a'] = values.copy()
        panels[key + '_b'] = values.copy()
    panels['raw_a'][0, 1] = np.nan
    settings = SimpleNamespace(layout_version='tracks_v2', is_window_bp=32000, colour_percentiles=(5, 95), delta_percentiles=(5, 95), dpi=72)
    locus = {'chrom': 'chr1', 'point_state': 'gained_in_B', 'point_source': 'summit', 'evidence_tier': 'high'}
    tracks = {'boundaries_a': pd.DataFrame({'center_bp': []}), 'boundaries_b': pd.DataFrame({'center_bp': []}),
              'is': pd.DataFrame({'a': [np.nan] * 4, 'b': [np.nan] * 4, 'delta': [np.nan] * 4}, index=[0, 4000, 8000, 12000])}
    paths = {'png': str(tmp_path / 'x.png'), 'pdf': str(tmp_path / 'x.pdf')}
    args = (panels, settings, locus, 'H1398', 'L134', [], [], 0, 16000, paths)
    before = set(plot.plt.get_fignums())
    plot.render_locus(*args, point_bp=6000, tracks=tracks)
    assert all(Path(path).stat().st_size > 0 for path in paths.values())
    assert set(plot.plt.get_fignums()) == before
    captured = {}
    def fail(fig, paths, dpi):
        captured['fig'] = fig
        raise OSError('disk full')
    monkeypatch.setattr(plot, '_save', fail)
    with pytest.raises(OSError, match='disk full'):
        plot.render_locus(*args, point_bp=6000, tracks=tracks)
    assert captured['fig'].locus_diagnostics['no_finite_is']
    assert any(t.get_text() == 'no finite IS' for t in captured['fig'].axes[13].texts)
    assert captured['fig'].axes[0].images[0].cmap.get_bad()[:3] == pytest.approx((.85, .85, .85))
    assert set(plot.plt.get_fignums()) == before
