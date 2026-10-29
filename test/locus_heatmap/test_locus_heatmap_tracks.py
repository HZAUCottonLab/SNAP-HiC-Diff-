import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
from locus_heatmap_tracks import (read_boundary_files, select_boundary_centers, read_is,
                                  align_is, track_source_paths, track_inputs_sha256, TrackCache)


def test_containment_and_deduplication():
    rows = [('coarse', 0, 40, 20, 'raw'), ('fine1', 8, 16, 4, 'raw'),
            ('fine1_bal', 8, 16, 4, 'balanced'), ('fine2', 24, 32, 4, 'raw'),
            ('partial', 28, 44, 8, 'balanced'), ('touch', 44, 52, 8, 'raw')]
    records = pd.DataFrame(rows, columns=['row_key', 'start', 'end', 'resolution', 'signal'])
    records['chrom'] = 'chr1'; records['sample'] = 's'
    centers, audit = select_boundary_centers(records.iloc[::-1])
    assert centers.center_bp.tolist() == [12, 28, 36, 48]
    assert centers.iloc[0].source_keys == ['fine1', 'fine1_bal']
    assert audit.set_index('row_key').loc['coarse', 'replaced_by'] == ['fine1', 'fine1_bal', 'fine2']
    with pytest.raises(ValueError):
        select_boundary_centers(pd.concat([records, records.assign(chrom='chr2')]))


def test_boundary_validation(tmp_path):
    p = tmp_path / 'b'; p.write_text('chr1\t0\t8\tid\t4\t1\n')
    frame = read_boundary_files({('raw', 4): p}, 's')
    assert frame.iloc[0].row_key == 'raw/4/1'
    p.write_text('')
    assert read_boundary_files({('raw', 4): p}, 's').empty
    for line in ['chr1\t-1\t8\tid\t4\t1\n', 'chr1\t0\t8\tid\t8\t1\n', 'chr1\t0\t8\tid\t4\n', 'chr1\t0\t8\tid\t4\tx\n']:
        p.write_text(line)
        with pytest.raises(ValueError): read_boundary_files({('raw', 4): p}, 's')
    with pytest.raises(FileNotFoundError): read_boundary_files({('raw', 4): tmp_path / 'missing'}, 's')


def test_is_grid_and_alignment(tmp_path):
    p = tmp_path / 'is.bg'; m = tmp_path / 'manifest'; m.write_text('32\tis.bg\n')
    p.write_text('chr1\t0\t4\t1\nchr1\t8\t12\t3\n')
    a = read_is(m, 'chr1', 32, 4)
    b = pd.Series([4., 5.], index=[0, 4])
    aligned = align_is(a, b, np.arange(0, 12, 4))
    assert aligned.loc[0, 'delta'] == 3
    assert np.isnan(aligned.loc[4, 'delta']) and np.isnan(aligned.loc[8, 'delta'])
    for text in ['chr1\t0\t4\t1\nchr1\t0\t4\t2\n', 'chr1\t1\t5\t1\n', 'chr2\t0\t4\t1\n']:
        p.write_text(text)
        with pytest.raises(ValueError): read_is(m, 'chr1', 32, 4)


def test_paths_fingerprint_and_cache(tmp_path, monkeypatch):
    for sample in ['a', 'b']:
        for signal in ['raw', 'balanced']:
            for res, label in [(4000, '4kb'), (8000, '8kb'), (20000, '20kb')]:
                p = tmp_path / 'tad_boundaries' / f'{sample}.{label}.{signal}.boundaries.bed'
                p.parent.mkdir(exist_ok=True); p.write_text(f'chr1\t0\t8000\tid\t{res}\t1\nchr2\t0\t8000\tid\t{res}\t1\n')
        for chrom in ['chr1', 'chr2']:
            d = tmp_path / 'cworld_insulation' / sample; d.mkdir(parents=True, exist_ok=True)
            (d / f'{chrom}.bg').write_text(f'{chrom}\t0\t4000\t1\n{chrom}\t4000\t8000\t2\n')
            (d / f'{sample}__{chrom}.is_manifest.tsv').write_text(f'32000\t{chrom}.bg\n')
    paths = track_source_paths(tmp_path, 'a', 'b', ['chr1', 'chr2'], 32000)
    assert len(paths) == 20
    digest = track_inputs_sha256(paths)
    assert digest == track_inputs_sha256(dict(reversed(list(paths.items()))))
    changed = dict(paths)
    key = next(iter(changed))
    changed[key + '-renamed'] = changed.pop(key)
    assert digest != track_inputs_sha256(changed)
    changed = dict(paths)
    original = Path(changed[key])
    copy = tmp_path / 'identical-copy'
    copy.write_bytes(original.read_bytes())
    changed[key] = str(copy)
    assert digest != track_inputs_sha256(changed)
    for kind in ['boundary', 'manifest', 'bedgraph']:
        path = Path(next(v for k, v in paths.items() if k.endswith('/' + kind)))
        old = path.read_text(); path.write_text(old + '\n')
        assert digest != track_inputs_sha256(paths)
        path.write_text(old)
    import locus_heatmap_tracks as tracks_module
    select = tracks_module.select_boundary_centers
    calls = []
    def recording_select(records):
        calls.append((records['sample'].iloc[0], records['chrom'].iloc[0]))
        return select(records)
    monkeypatch.setattr(tracks_module, 'select_boundary_centers', recording_select)
    cache = TrackCache(paths, 'a', 'b', resolution=4000, window_bp=32000)
    assert calls == []
    result = cache.for_locus('chr1', 0, 4000)
    cache.for_locus('chr1', 0, 4000)
    assert calls == [('a', 'chr1'), ('b', 'chr1')]
    assert result['boundaries_a'].empty  # center equals right edge
    assert len(result['audit_a']) == 6
    cache.for_locus('chr2', 0, 4000)
    assert calls == [('a', 'chr1'), ('b', 'chr1'), ('a', 'chr2'), ('b', 'chr2')]
    assert all(key[1] == 'chr2' for key in cache._is_cache)


def test_multilevel_same_resolution_and_isolation():
    records = pd.DataFrame([
        ('coarse', 0, 100, 20, 'raw'), ('middle', 0, 60, 8, 'raw'),
        ('fine', 8, 16, 4, 'raw'), ('near', 9, 17, 4, 'raw'),
        ('duplicate', 8, 16, 4, 'balanced'), ('touch', 100, 108, 8, 'raw'),
    ], columns=['row_key', 'start', 'end', 'resolution', 'signal'])
    records['sample'] = 'a'; records['chrom'] = 'chr1'
    centers, audit = select_boundary_centers(records)
    assert centers.center_bp.tolist() == [12, 13, 104]
    decisions = audit.set_index('row_key')
    assert decisions.loc['coarse', 'replaced_by'] == ['duplicate', 'fine', 'middle', 'near']
    assert decisions.loc['middle', 'replaced_by'] == ['duplicate', 'fine', 'near']
    assert not decisions.loc['middle', 'retained']
    for field in ['sample', 'chrom']:
        mixed = pd.concat([records, records.iloc[[0]].assign(**{field: 'other', 'row_key': 'other'})])
        with pytest.raises(ValueError): select_boundary_centers(mixed)


def test_is_na_and_missing_source(tmp_path):
    manifest = tmp_path / 'manifest'
    bedgraph = tmp_path / 'is.bg'
    manifest.write_text('32\tis.bg\n')
    bedgraph.write_text('chr1\t0\t4\tNA\nchr1\t4\t8\t2\n')
    series = read_is(manifest, 'chr1', 32, 4)
    assert np.isnan(series.loc[0]) and series.loc[4] == 2
    bedgraph.unlink()
    with pytest.raises(ValueError): read_is(manifest, 'chr1', 32, 4)
