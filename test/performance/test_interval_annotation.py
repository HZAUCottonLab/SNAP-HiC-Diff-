"""Indexed overlap queries retain endpoint, mask and output-order semantics."""
import importlib.util
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from interval_lookup import OrderedIntervalIndex
from is_boundary_annotation import annotate_loci


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


fixtures = load('_annotation_fixtures', ROOT / 'test/is_boundary/test_annotation.py')
reference = load('_frozen_annotation', ROOT.parents[1] / '.worktrees/cohort301-parallel-is/scripts/is_boundary_annotation.py')


def test_interval_index_matches_brute_force_in_original_order():
    rng = np.random.default_rng(721)
    intervals = [(int(a), int(a + length), i) for i, (a, length) in enumerate(zip(
        rng.integers(-100, 10000, 600), rng.integers(0, 4000, 600)))]
    intervals += [(0, 100000, 600), (4000, 8000, 601), (4000, 8000, 601)]
    index = OrderedIntervalIndex(intervals)
    queries = [(-100, 0), (4000, 4000), (8000, 8001), (3999, 4000)]
    queries += [(int(a), int(a + n)) for a, n in zip(rng.integers(-100, 12000, 600), rng.integers(0, 800, 600))]
    for start, end in queries:
        expected = sorted({i for a, b, i in intervals if max(start, a) < min(end, b)})
        assert index.query(start, end) == expected


def test_annotation_is_bit_exact_with_frozen_masks_and_shifted_endpoints():
    rng = np.random.default_rng(771)
    events, strengths, loci = [], [], []
    for i in range(80):
        start = int(rng.integers(0, 250)) * 4000
        chrom = 'chr1' if i % 2 else 'chr2'
        shift = 20000 if i % 3 else 0
        events.append(fixtures._event(boundary_event_id=f'e{i}', chrom=chrom,
            a_start=start, a_end=start+4000, b_start=start+shift, b_end=start+shift+4000,
            event_span_start=start, event_span_end=start+shift+4000,
            position_state='shifted' if shift else 'conserved', shift_bp=shift))
        strengths.append(fixtures._strength(boundary_event_id=f'e{i}'))
    for i in range(150):
        start = int(rng.integers(0, 250)) * 4000
        loci.append(fixtures._locus(region_id=f'r{i}', chrom='chr1' if i % 2 else 'chr2',
            summit=start, event_start=start, event_end=start+(24000 if i % 4 == 0 else 4000),
            is_change_type='broad_shift' if i % 4 == 0 else 'transition', support_scales='32000,60000,120000'))
    masked = pd.DataFrame([('chr1', 40000, 80000, 'GAP', 32000),
                           ('chr2', 0, 20000, 'MISSING', np.nan),
                           ('chr1', 400000, 400000, 'EMPTY', np.nan)],
                          columns=['chrom', 'start', 'end', 'reason', 'scale_bp'])
    coverage = pd.DataFrame([('chr1', 20000, 60000, 'A', 'LOW')],
                            columns=['chrom', 'start', 'end', 'sample', 'reason'])
    args = [pd.DataFrame(loci), pd.DataFrame(events), pd.DataFrame(strengths), masked,
            type('S', (), {'base_bin_bp': 4000})()]
    kwargs = {'tad_unevaluable': coverage, 'is_change_settings': fixtures._ChangeSettings()}
    expected = reference.annotate_loci(*args, **kwargs)
    actual = annotate_loci(*args, **kwargs)
    pd.testing.assert_frame_equal(actual, expected, check_exact=True)
