from pathlib import Path
import sys

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
from locus_heatmap_config import display_labels
from locus_heatmap_common import POINT_STATES
from scan_locus_heatmap import build_batches, load_primary
from summarize_locus_states import count_states, plot_summary


def test_names_and_invalid_overrides():
    def labels(value):
        return display_labels({'locus_heatmap': {'labels': {'example': value}}}, 'example', 'a', 'b')
    assert labels([' UT ', 'IAA']) == ('UT', 'IAA')
    with pytest.warns(UserWarning, match="using sample ID"):
        assert display_labels({'locus_heatmap': {}}, 'A_vs_B', 'A', 'B') == ('A', 'B')
    for invalid in ([], ['A'], 'AB', [' ', 'B'], ['a', 'a'], ['A', 2]):
        with pytest.raises(ValueError):
            labels(invalid)


def test_grouped_pdf_and_primary_counts(tmp_path):
    data = tmp_path / 'in.tsv'
    rows = [dict(comparison='A_vs_B', region_id=i, chrom='chr1', event_start=4000*i,
                 event_end=4000*i+4000, summit=4000*i, point_bp=4000*i, point_source='summit',
                 is_change_type='mixed', evidence_tier='high', confidence_tier='primary',
                 rank_within_region=1, point_state=s) for i, s in enumerate(POINT_STATES, 1)]
    rows.append(dict(rows[0], confidence_tier='single_band_preliminary'))
    pd.DataFrame(rows).to_csv(data, sep='\t', index=False)
    primary = load_primary(data)
    batches = build_batches(primary, tmp_path, ('pdf',), 3)
    assert set(batches.point_state) == {'strengthened_in_B', 'weakened_in_B', 'lost_in_B',
                                        'gained_in_B', 'shifted_in_B'}
    assert len(batches) == 5
    nonboundary = primary[primary.point_state == 'not_at_boundary']
    assert build_batches(nonboundary, tmp_path, ('pdf',), 3).empty
    example = build_batches(nonboundary, tmp_path, ('pdf',), 1, single_example=True)
    assert example.locus_id.tolist() == nonboundary.locus_id.tolist()
    assert Path(example.iloc[0].pdf).parent == tmp_path / 'b0000'
    with pytest.raises(ValueError, match='exactly one'):
        build_batches(primary, tmp_path, ('pdf',), 1, single_example=True)
    for r in batches.itertuples():
        assert r.png == ''
        assert Path(r.pdf).relative_to(tmp_path).parts[:2] == (r.point_state, r.batch_id)
    for frame in (primary, primary.iloc[:0], primary[primary.point_state == 'not_at_boundary']):
        t = count_states(frame, 'A_vs_B')
        assert t['all_primary_n_including_not_at_boundary'].eq(len(frame)).all()
        assert t['boundary_primary_n_excluding_not_at_boundary'].eq(
            (frame.point_state != 'not_at_boundary').sum()).all()
        assert t[t.scope == 'boundary_primary'].point_state.ne('not_at_boundary').all()
        for scope, group in t.groupby('scope'):
            n = len(frame) if scope == 'all_primary' else (frame.point_state != 'not_at_boundary').sum()
            assert group.total.eq(n).all() and group['count'].sum() == n
            assert group.fraction.sum() == pytest.approx(1 if n else 0)
        plot_summary(t, ['A', 'B'], tmp_path / 'counts.pdf')
        assert (tmp_path / 'counts.pdf').read_bytes().startswith(b'%PDF-')
    with pytest.raises(ValueError):
        count_states(primary, 'other')


def test_display_label_precedence_and_id_integrity(tmp_path):
    import yaml
    from locus_heatmap_workflow import effective_heatmap_config

    root = Path(__file__).resolve().parents[2]
    config = yaml.safe_load((root / 'config/config.yaml').read_text())
    manifest = tmp_path / 'manifest.tsv'
    manifest.write_text('sample_id\tshort_name\tname\n001\tshort A\tname A\nNA\t\tname B\n')
    pairs = tmp_path / 'pairs.yaml'
    config.update(manifest=str(manifest), locus_heatmap_pairs_file=str(pairs),
                  chroms=['chr1'], outdir=str(tmp_path / 'out'))
    aliases = config['locus_heatmap']['labels'] = {}

    def render(**overrides):
        row = dict(name='example', sample_a='001', sample_b='NA', **overrides)
        pairs.write_text(yaml.safe_dump({'comparisons': [row]}))
        snapshot = effective_heatmap_config(config, 'example', resolve_tracks=False)
        assert [snapshot['sample_a'], snapshot['sample_b']] == ['001', 'NA']
        assert snapshot['comparison'] == 'example'
        return snapshot['display_labels']

    assert render() == ['short A', 'name B']
    assert render(short_name_b='custom') == ['short A', 'custom']
    aliases['example'] = ['label A', 'label B']
    assert render() == ['label A', 'label B']
    assert render(short_name_a='pair A') == ['pair A', 'label B']
    assert render(short_name_a='pair A', short_name_b='pair B') == ['pair A', 'pair B']
    with pytest.raises(ValueError, match='distinct'):
        render(short_name_a='label B')
    for bad in (' ', 'multi\nline', 'trailing\n', 3, None):
        with pytest.raises(ValueError, match='nonempty'):
            render(short_name_a=bad)
    aliases.clear()
    manifest.write_text('sample_id\tname\nNA\tname B\n')
    with pytest.warns(UserWarning, match='sample ID 001'):
        assert render() == ['001', 'name B']
    manifest.write_text('sample_id\tname\nNA\tone\nNA\ttwo\n')
    with pytest.raises(ValueError, match='duplicate sample_id'):
        render()


@pytest.mark.parametrize('formats', [('pdf',), ('png',), ('png', 'pdf')])
def test_explicit_output_formats(tmp_path, formats):
    from test_scan_locus_heatmap import locus_row, write_loci
    primary = load_primary(write_loci(tmp_path / 'input.tsv', [locus_row(0)]))
    r = build_batches(primary, tmp_path, formats, 50).iloc[0]
    for fmt in ('png', 'pdf'):
        if fmt in formats:
            assert Path(r[fmt]).suffix == '.' + fmt
            assert Path(r[fmt]).parent.parent.name == 'gained_in_B'
        else:
            assert r[fmt] == ''


@pytest.mark.parametrize('chrom, label', [('1', 'Chr1'), ('chr2L', 'Chr2L'),
                                           ('ChrX', 'ChrX'), ('scaffold_7', 'scaffold_7')])
def test_chromosome_label_does_not_shift_axis(chrom, label):
    import matplotlib.pyplot as plt
    from plot_locus_heatmap import _set_genomic_ticks
    fig, ax = plt.subplots()
    try:
        _set_genomic_ticks(ax, 3124000, 3728000, chrom)
        assert list(ax.get_xticks()) == [3124000, 3426000, 3728000]
        assert [x.get_text() for x in ax.get_xticklabels()] == ['3,124', label, '3,728 kb']
    finally:
        plt.close(fig)
