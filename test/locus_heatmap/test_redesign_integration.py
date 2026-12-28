"""Contracts shared by explicit examples and production batches."""
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import plot_locus_heatmap as plotter
import locus_heatmap_workflow as workflow
from track_fixture import seed_tracks
from test_plot_locus_heatmap import SETTINGS, _real_terminal_batch


def test_full_sample_long_run_survives_shorter_common_viewport(monkeypatch, tmp_path):
    root, _, argv, paths = _real_terminal_batch(monkeypatch, tmp_path, 32000, 20000)
    gaps = {}
    for side in ('a', 'b'):
        path = root / f'{side}__chr1_gaps.tsv'
        pd.DataFrame({'chrom': ['chr1'] * (4 if side == 'a' else 0),
                      'bin_start': [16000, 20000, 24000, 28000] if side == 'a' else [],
                      'bin_end': [20000, 24000, 28000, 32000] if side == 'a' else []}).to_csv(path, sep='\t', index=False)
        gaps[side] = {'chr1': str(path)}
    inputs = {family: {side: {'chr1': str(paths[(family, side)])} for side in ('a', 'b')}
              for family in ('raw', 'iced', 'oe')}
    inputs.update(gaps=gaps, sizes={'chr1': 20000}, sample_sizes={'a': {'chr1': 32000}, 'b': {'chr1': 20000}})
    locus = {'chrom': 'chr1', 'event_start': 8000, 'event_end': 12000, 'point_bp': 10000}
    totals = {'a': 10000, 'b': 20000}
    results = [plotter.assemble_panels(locus, SETTINGS, 1, inputs, 'A', 'B', totals, cache,
                                     viewport=(0, 20000)) for cache in (None, plotter.BatchCache())]
    assert all(result['status'] == 'ok' for result in results)
    assert np.isnan(results[0]['panels']['filled_a'][4, 0])
    assert np.isfinite(results[0]['panels']['filled_b'][4, 0])
    assert np.isnan(results[0]['panels']['delta'][4, 0])
    for key in results[0]['panels']:
        np.testing.assert_allclose(results[0]['panels'][key], results[1]['panels'][key], equal_nan=True)
    runs = results[0]['diagnostics']['a']['gap_runs']
    assert runs == [{'start': 16000, 'end': 32000, 'bins': 4, 'fillable': False}]
    json.dumps(results[0]['diagnostics'], allow_nan=False)


def test_predictable_track_dependencies_do_not_read_missing_manifests(tmp_path):
    import locus_heatmap_tracks as tracks
    paths = tracks.track_source_paths(tmp_path, 'A', 'B', ['chr1'], 32000, resolve_bedgraphs=False)
    assert len(paths) == 10 and all(not key.endswith('/bedgraph') for key in paths)
    with pytest.raises((OSError, ValueError)):
        tracks.track_source_paths(tmp_path, 'A', 'B', ['chr1'], 32000)


def test_renderer_rejects_missing_tracks_even_without_version(tmp_path):
    from types import SimpleNamespace
    from test_plot_locus_heatmap import _synthetic_panels
    with pytest.raises(ValueError, match='tracks'):
        plotter.render_locus(_synthetic_panels(), SimpleNamespace(), {}, 'A', 'B', [], [], 0, 16000, {})


def test_diagnostics_keep_missing_causes_separate(tmp_path, monkeypatch):
    import scipy.sparse as sp
    path = tmp_path / 'oe.npz'
    sp.save_npz(path, sp.coo_matrix(([0., np.nan, .5], ([0, 0, 1], [2, 3, 3])), shape=(4, 4)).tocsr())
    causes = {}
    values = plotter._densify_ln_oe(path, 'chr1', 0, 16000, 4000, diagnostics=causes)
    assert values[0, 2] == 0 and causes == {'sparse_unstored_pixels': 13, 'stored_nonfinite_pixels': 1}
    matrix = np.array([[1., 0.], [np.nan, -1.]])
    class Handle:
        def matrix(self, **kwargs):
            return self
        def fetch(self, region):
            return matrix
        def bins(self):
            class Bins:
                def fetch(self, region):
                    return pd.DataFrame({'weight': [1., np.nan]})
            return Bins()
    monkeypatch.setattr(plotter.cooler, 'Cooler', lambda path: Handle())
    raw, iced = {}, {}
    plotter._raw_block('raw', 'chr1', 0, 8000, 10, diagnostics=raw)
    plotter._iced_block('iced', 'chr1', 0, 8000, diagnostics=iced)
    assert raw == {'nonpositive_pixels': 2, 'nonfinite_pixels': 1}
    assert iced == {**raw, 'nonfinite_weight_bins': 1}


@pytest.mark.parametrize('viewport', [('-1', '16000'), ('1', '16000'), ('0', '24000'), ('12000', '16000')])
def test_explicit_cli_viewport_rejects_range_grid_and_point(monkeypatch, tmp_path, viewport):
    _, _, argv, _ = _real_terminal_batch(monkeypatch, tmp_path)
    with pytest.raises(ValueError, match='viewport'):
        plotter.main([*argv, '--viewport', *viewport])


def test_explicit_cli_viewport_rejects_multiple_rows(monkeypatch, tmp_path):
    _, batches, argv, _ = _real_terminal_batch(monkeypatch, tmp_path)
    frame = pd.read_csv(batches, sep='\t')
    pd.concat([frame, frame]).to_csv(batches, sep='\t', index=False)
    with pytest.raises(ValueError, match='exactly one'):
        plotter.main([*argv, '--viewport', '0', '16000'])
