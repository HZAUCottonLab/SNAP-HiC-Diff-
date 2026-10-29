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
    assert plot.fill_gaps_classified(values, off, off)[0, 4] == 0.0
    values[0, 7] = np.inf
    values[2, 2] = -2
    assert np.isnan(plot.fill_gaps_classified(values, off, off)).all()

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
    assert filled[0, 10] == -2 and filled[4, 11] == -2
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
