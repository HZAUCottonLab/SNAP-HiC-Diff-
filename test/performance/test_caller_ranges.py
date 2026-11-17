"""IS caller joins must stay local without changing detected events or masks."""
import importlib.util
import os
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


code = Path(os.environ.get('FASTPATH_CODE_ROOT', str(ROOT)))
candidate = load('_candidate_caller_ranges', code / 'scripts/call_is_change_loci.py')
reference = load('_frozen_caller_ranges', ROOT.parents[1] / '.worktrees/cohort301-parallel-is/scripts/call_is_change_loci.py')
fixtures = load('_caller_range_fixtures', ROOT / 'test/is_change/test_call_is_change_loci.py')


def test_context_joins_only_matching_context_keys(monkeypatch):
    bins = pd.DataFrame({'chrom': np.repeat(['chr1', 'chr2'], 12000),
                         'start': np.tile(np.arange(12000) * 4000, 2),
                         'available': True})
    settings = SimpleNamespace(context_bp=300000, resolution_bp=4000)
    original = pd.DataFrame.merge
    sizes = []

    def recording_merge(left, right, *args, **kwargs):
        sizes.append(len(right))
        return original(left, right, *args, **kwargs)

    monkeypatch.setattr(pd.DataFrame, 'merge', recording_merge)
    frame = candidate.context_frame('chr1', 400000, 408000, settings,
                                    None, None, bins, bins)
    assert max(sizes) <= len(frame), 'Caller hashed full-genome bins for a local context'
    assert frame['balanced_a'].all() and frame['balanced_b'].all()


def test_full_caller_output_matches_frozen_events_and_masks(tmp_path):
    settings = candidate.parse_is_change_settings(
        yaml.safe_load(fixtures.write_config(tmp_path).read_text()),
        candidate.parse_cworld_is_settings(yaml.safe_load((tmp_path/'config.yaml').read_text())))
    a, b = fixtures.write_all_scale_is_tracks(tmp_path, n_bins=600)
    tracks = [candidate.index_is_track(candidate.read_is_track(path, settings)) for path in [a, b]]
    bins_a = pd.DataFrame({'chrom': 'chr1', 'start': np.arange(600)*4000,
                           'available': np.arange(600) % 29 != 0})
    bins_b = bins_a.copy()
    bins_b['available'] = np.arange(600) % 31 != 0
    regions = pd.DataFrame([(1, 'chr1', 0, 32000), (2, 'chr1', 320000, 324000),
                            (3, 'chr1', 400000, 456000), (4, 'chr1', 2392000, 2400000)],
                            columns=['region_id', 'chrom', 'region_start', 'region_end'])
    expected = reference.output_rows(regions, settings, *tracks, bins_a, bins_b, 'a_vs_b')
    actual = candidate.output_rows(regions, settings, *tracks, bins_a, bins_b, 'a_vs_b')
    for old, new in zip(expected, actual):
        pd.testing.assert_frame_equal(new, old, check_exact=True)
