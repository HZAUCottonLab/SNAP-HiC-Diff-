"""Reuse strength-track indices without changing coverage or classification."""
from dataclasses import replace
import importlib.util
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'scripts'))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


code = Path(os.environ.get('FASTPATH_CODE_ROOT', str(ROOT)))
candidate = load('_strength_candidate', code/'scripts/is_boundary_strength.py')
reference = load('_strength_reference', ROOT.parents[1]/'.worktrees/cohort301-parallel-is/scripts/is_boundary_strength.py')
fixtures = load('_strength_index_fixtures', ROOT/'test/is_boundary/test_strength.py')


def inputs():
    boundary, settings = fixtures.settings()
    boundary = replace(boundary, strength=replace(boundary.strength, min_reference_boundaries=5))
    rng = np.random.default_rng(79)
    tracks = [{}, {}]
    for chrom in ['chr1', 'chr2']:
        for scale in settings.scales_bp:
            for sample in range(2):
                starts = np.arange(1024)*4000
                values = np.sin(np.arange(1024)/5) + rng.normal(0, .15+sample*.05, 1024)
                values[17:20] = np.nan
                frame = pd.DataFrame({'start': starts, 'IS': values})
                tracks[sample][(chrom, scale)] = frame.drop(index=[33, 502]).sample(frac=1, random_state=12)
    events = []
    states = ['conserved', 'conserved', 'shifted', 'lost_in_B', 'gained_in_B', 'complex', 'ambiguous']
    for i in range(70):
        start = (80+i*4)*4000
        state = states[i % len(states)]
        events.append(('a_vs_b', f'e{i}', 'chr1' if i%2 else 'chr2', state,
                       start if state!='gained_in_B' else np.nan,
                       start+4000 if state!='gained_in_B' else np.nan,
                       start+12000 if state!='lost_in_B' else np.nan,
                       start+16000 if state!='lost_in_B' else np.nan))
    return fixtures.event_frame(events), tracks, boundary, settings


def test_strength_indices_built_once_per_track(monkeypatch):
    events, tracks, boundary, settings = inputs()
    calls = []
    original = pd.DataFrame.set_index

    def counted(frame, *args, **kwargs):
        calls.append(len(frame))
        return original(frame, *args, **kwargs)

    monkeypatch.setattr(pd.DataFrame, 'set_index', counted)
    candidate.compute_strength_long(events.iloc[:7], *tracks, boundary, settings)
    assert len(calls) <= sum(map(len, tracks)), 'Strength rebuilt full-track index for every boundary'


def test_strength_values_and_summary_are_bit_exact():
    events, tracks, boundary, settings = inputs()
    old = reference.compute_strength_long(events, *tracks, boundary, settings)
    new = candidate.compute_strength_long(events, *tracks, boundary, settings)
    pd.testing.assert_frame_equal(new, old, check_exact=True)
    pd.testing.assert_frame_equal(candidate.summarize_strength(new, events, boundary, settings),
                                  reference.summarize_strength(old, events, boundary, settings),
                                  check_exact=True)
