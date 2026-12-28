"""Real Cooler / Snakemake tests for shared example and batch contracts."""
import json
import os
from pathlib import Path
import sys

import cooler
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import yaml

from test_locus_heatmap_isolation import _fixture, _fixture_provenance, _run, _assert_isolated, COMPARISON, REPO
from test_audit_locus_heatmaps import audit_fixture, run_audit
from track_fixture import seed_tracks
sys.path.insert(0, str(REPO / 'scripts'))
import plot_locus_heatmap as plotter
import render_locus_heatmap_example as example
from locus_heatmap_tracks import track_inputs_sha256


def three_chrom_fixture(tmp_path):
    root, cfg, loci, figures = _fixture(tmp_path)
    config = yaml.safe_load(cfg.read_text())
    config['chroms'] = ['chr1', 'chr2', 'chr3']
    cfg.write_text(yaml.safe_dump(config))
    for sample in ('H1398', 'L134'):
        for chrom, size in [('chr2', 32000 if sample == 'H1398' else 20000), ('chr3', 24000)]:
            starts = np.arange(0, size, 4000)
            bins = pd.DataFrame({'chrom': chrom, 'start': starts, 'end': starts+4000, 'weight': 1.0})
            rows, cols = np.triu_indices(len(starts))
            pixels = pd.DataFrame({'bin1_id': rows, 'bin2_id': cols, 'count': (rows+cols+1)*10})
            for folder, suffix in [('raw', '.raw.cool'), ('balanced', '_iced.cool')]:
                cooler.create_cooler(str(root / f'source/{folder}/{sample}/{sample}__{chrom}{suffix}'), bins, pixels)
            sp.save_npz(root / f'source/oe/{sample}/{sample}__{chrom}_oe.npz', sp.csr_matrix(np.ones((len(starts), len(starts)))*0.5))
            gap = root / f'source/window_scales/r4000/w100/windows/{sample}/{sample}__{chrom}_gaps.tsv'
            positions = [16000, 20000, 24000, 28000] if sample == 'H1398' and chrom == 'chr2' else []
            pd.DataFrame({'chrom': [chrom]*len(positions), 'bin_start': positions,
                          'bin_end': [p+4000 for p in positions]}).to_csv(gap, sep='\t', index=False)
    frame = pd.read_csv(loci, sep='\t')
    frame['chrom'] = 'chr2'
    frame.to_csv(loci, sep='\t', index=False)
    _fixture_provenance(root, cfg, loci)
    seed_tracks(root / 'source', chroms=config['chroms'])
    return root, cfg, loci, figures


def test_three_chrom_example_and_default_batch_share_arrays_and_full_raw_denominator(tmp_path, monkeypatch):
    root, cfg, loci, _ = three_chrom_fixture(tmp_path)
    captured, calls = [], []
    original_assemble, original_main = plotter.assemble_panels, plotter.main
    def assemble(*args, **kwargs):
        result = original_assemble(*args, **kwargs)
        captured.append(result)
        return result
    def main(argv):
        calls.append(list(argv))
        return original_main(argv)
    monkeypatch.setattr(plotter, 'assemble_panels', assemble)
    monkeypatch.setattr(plotter, 'main', main)
    output = root / 'example' / 'results'
    assert example.main(['--config', str(cfg), '--source-outdir', str(root / 'source'),
        '--output-outdir', str(output), '--comparison', COMPARISON, '--chrom', 'chr2',
        '--start', '0', '--end', '20000', '--region-id', '1', '--rank', '1']) == 0
    args = calls[0]
    pos = args.index('--viewport')
    default_args = args[:pos] + args[pos+3:]
    assert original_main(default_args) is None
    assert len(captured) == 2
    assert captured[0]['start'] == captured[1]['start'] == 0
    assert captured[0]['end'] == captured[1]['end'] == 20000
    for key in captured[0]['panels']:
        np.testing.assert_array_equal(captured[0]['panels'][key], captured[1]['panels'][key])
    assert np.isnan(captured[0]['panels']['filled_a'][4, 0])
    assert np.isfinite(captured[0]['panels']['filled_b'][4, 0])
    diagnostics = json.loads((output / 'batch_b0000.manifest.diagnostics.json').read_text())
    for side, sample in [('a', 'H1398'), ('b', 'L134')]:
        raws = [str(root / f'source/raw/{sample}/{sample}__{chrom}.raw.cool') for chrom in ('chr1', 'chr2', 'chr3')]
        total = plotter.genome_raw_total(raws)
        assert diagnostics['raw_genome_totals'][side] == total
        assert total > plotter.genome_raw_total([raws[1]])
        expected = cooler.Cooler(raws[1]).matrix(balance=False).fetch('chr2:0-20000') / total * 1e6
        np.testing.assert_allclose(captured[0]['panels']['raw_' + side], expected)
    original = pd.read_csv(loci, sep='\t').iloc[0]
    saved = pd.read_csv(output / 'original_primary.tsv', sep='\t').iloc[0]
    assert (saved.event_start, saved.event_end, saved.point_bp) == (original.event_start, original.event_end, original.point_bp)
    report = diagnostics['loci'][0]
    assert len(report['render']['geometry']['heatmaps']) == 13
    assert len(report['render']['geometry']['boundaries']) == 12
    assert (output / 'boundary_audit_a.tsv').is_file()
    assert not (output / 'prune_report.tsv').exists()


@pytest.mark.parametrize('kind', ['boundary', 'manifest', 'bedgraph'])
def test_missing_track_inputs_fail_in_dedicated_dag_without_upstream_jobs(tmp_path, kind):
    root, cfg, _, figures = _fixture(tmp_path)
    paths = {'boundary': root / 'source/tad_boundaries/H1398.4kb.raw.boundaries.bed',
             'manifest': root / 'source/cworld_insulation/H1398/H1398__chr1.is_manifest.tsv',
             'bedgraph': root / 'source/cworld_insulation/H1398/chr1.bg'}
    paths[kind].unlink()
    result, text = _run(root, cfg, figures, 'missing-' + kind, extra=['-n'], cluster=False)
    assert result.returncode != 0
    assert str(paths[kind]) in text
    assert 'compute_gap_qc' not in text and 'threads: 80' not in text
    assert not (root / 'UPSTREAM_SENTINEL').exists()


def test_empty_boundary_files_are_valid_actual_render_inputs(tmp_path):
    root, cfg, _, figures = _fixture(tmp_path)
    for path in (root / 'source/tad_boundaries').glob('*.boundaries.bed'):
        path.write_text('')
    result, text = _run(root, cfg, figures, 'no-boundaries', cluster=False)
    assert result.returncode == 0, text
    assert pd.read_csv(figures / 'batch_b0000.manifest.tsv', sep='\t').status.tolist() == ['ok']


@pytest.mark.parametrize('kind', ['boundary', 'bedgraph'])
def test_same_mtime_track_content_replacement_is_repairable(tmp_path, kind):
    fixture = audit_fixture(tmp_path)
    config = json.loads(fixture[3].read_text())
    path = Path(next(value for key, value in config['track_source_paths'].items() if key.endswith('/' + kind)))
    old = path.stat()
    path.write_text(path.read_text().replace('\t1\n', '\t2\n', 1))
    os.utime(path, ns=(old.st_atime_ns, old.st_mtime_ns))
    report = run_audit(fixture)
    assert report['repairable'] and report['missing_batch_ids'] == ['b0000', 'b0001']


def test_old_manifest_without_layout_and_track_hash_requires_repair(tmp_path):
    fixture = audit_fixture(tmp_path)
    path = fixture[2][0]
    frame = pd.read_csv(path, sep='\t').drop(columns=['track_inputs_sha256', 'layout_version'])
    frame.to_csv(path, sep='\t', index=False)
    assert run_audit(fixture)['missing_batch_ids'] == ['b0000']


def test_track_updates_and_fill_threshold_trigger_actual_snakemake_redraw(tmp_path):
    root, cfg, _, figures = _fixture(tmp_path)
    result, text = _run(root, cfg, figures, 'initial')
    assert result.returncode == 0, text
    _assert_isolated(root, text)
    manifest = figures / 'batch_b0000.manifest.tsv'
    prior = pd.read_csv(manifest, sep='\t').iloc[0]
    image = Path(prior.png)
    for kind, relative in [('bed', 'tad_boundaries/H1398.4kb.raw.boundaries.bed'),
                           ('is', 'cworld_insulation/H1398/chr1.bg'), ('threshold', None)]:
        stamp = image.stat().st_mtime_ns
        if relative:
            path = root / 'source' / relative
            path.write_text(path.read_text().replace('\t1\n', '\t2\n', 1))
        else:
            config = yaml.safe_load(cfg.read_text())
            config['locus_heatmap']['max_fill_gap_bins'] = 1
            cfg.write_text(yaml.safe_dump(config))
        result, text = _run(root, cfg, figures, 'update-' + kind)
        assert result.returncode == 0, text
        assert image.stat().st_mtime_ns != stamp
        actual = pd.read_csv(manifest, sep='\t').iloc[0]
        if relative:
            assert actual.track_inputs_sha256 != prior.track_inputs_sha256
        else:
            assert actual.config_sha256 != prior.config_sha256
        prior = actual
    stamp = image.stat().st_mtime_ns
    result, text = _run(root, cfg, figures, 'unchanged')
    assert result.returncode == 0 and 'Nothing to be done' in text, text
    assert image.stat().st_mtime_ns == stamp
