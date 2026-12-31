"""Exercise filtering, checkpoint population and rendering in the real DAG."""
import json
import os
from pathlib import Path
import sys

import pandas as pd
import yaml

from test_locus_heatmap_isolation import _fixture, _fixture_provenance, _run

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
from boundary_strength_state import blank_state


def test_filtered_population_drives_plots_and_percent_changes_reselect(tmp_path):
    root, cfg, loci, figures = _fixture(tmp_path)
    row = pd.read_csv(loci, sep='\t').iloc[0].to_dict()
    rows = [{**row, 'region_id': i + 1} for i in range(5)]
    rows.append({**row, 'region_id': 6, 'event_start': 20000, 'event_end': 24000, 'summit': 20000,
                 **blank_state()})
    pd.DataFrame(rows).to_csv(loci, sep='\t', index=False)
    _fixture_provenance(root, cfg, loci)
    original = loci.read_bytes()
    config = yaml.safe_load(cfg.read_text())
    config['locus_heatmap']['formats'] = ['png']
    cfg.write_text(yaml.safe_dump(config))
    for percent, expected in [(20, [1, 2, 3, 4]), (40, [1, 2, 3])]:
        config['locus_heatmap']['drop_lowest_delta_is_percent'] = percent
        cfg.write_text(yaml.safe_dump(config))
        result, text = _run(root, cfg, figures, f'filter-{percent}', cluster=False)
        assert result.returncode == 0, text
        assert (figures / 'filtered_loci.tsv').is_file(), 'DAG did not select loci before plotting'
        kept = pd.read_csv(figures / 'filtered_loci.tsv', sep='\t')
        batches = pd.read_csv(figures / 'batches.tsv', sep='\t')
        excluded = pd.read_csv(figures / 'excluded_loci.tsv', sep='\t')
        assert kept.region_id.tolist() == expected
        assert set(batches.locus_id) == set(kept.locus_id)
        assert excluded.set_index('region_id').loc[6, 'filter_reason'] == 'no_boundary'
        assert len(list(figures.rglob('*.png'))) == len(expected)
        manifest = pd.read_csv(figures / 'batch_b0000.manifest.tsv', sep='\t')
        assert set(manifest.locus_id) == set(kept.locus_id)
        assert manifest.status.eq('ok').all()
        summary = json.loads((figures / 'locus_filter_summary.json').read_text())
        assert summary['ranked_boundary_loci'] == 5 and summary['retained'] == len(expected)
        assert loci.read_bytes() == original
        assert not (root / 'UPSTREAM_SENTINEL').exists()
    result, text = _run(root, cfg, figures, 'filter-unchanged', cluster=False)
    assert result.returncode == 0 and 'Nothing to be done' in text, text


def test_all_filtered_loci_produce_empty_checkpoint_without_plot_jobs(tmp_path):
    root, cfg, loci, figures = _fixture(tmp_path)
    config = yaml.safe_load(cfg.read_text())
    config['locus_heatmap']['drop_lowest_delta_is_percent'] = 100
    cfg.write_text(yaml.safe_dump(config))
    result, text = _run(root, cfg, figures, 'filter-all', cluster=False)
    assert result.returncode == 0, text
    assert pd.read_csv(figures / 'batches.tsv', sep='\t').empty
    assert pd.read_csv(figures / 'filtered_loci.tsv', sep='\t').empty
    assert pd.read_csv(figures / 'excluded_loci.tsv', sep='\t').filter_reason.tolist() == ['lowest_delta_is']
    assert not list(figures.rglob('*.png'))
    assert 'rule plot_locus_heatmap_batch:' not in text
    assert not (root / 'UPSTREAM_SENTINEL').exists()


def test_driver_reselects_after_is_bytes_change_with_original_mtime(tmp_path):
    from test_locus_heatmap_repair import driver_fixture
    root, cfg, loci, figures, run = driver_fixture(tmp_path)
    row = pd.read_csv(loci, sep='\t').iloc[0].to_dict()
    rows = [{**row, 'region_id': i + 1, 'summit': 8000 if i < 4 else 12000} for i in range(5)]
    pd.DataFrame(rows).to_csv(loci, sep='\t', index=False)
    _fixture_provenance(root, cfg, loci)
    config = yaml.safe_load(cfg.read_text())
    config['locus_heatmap']['loci_per_batch'] = 50
    cfg.write_text(yaml.safe_dump(config))
    result = run('filter-initial')
    assert result.returncode == 0, result.stdout + result.stderr
    assert pd.read_csv(figures / 'filtered_loci.tsv', sep='\t').region_id.tolist() == [1, 2, 3, 4]
    track = root / 'source/cworld_insulation/L134/chr1.bg'
    stamp = track.stat()
    track.write_text(track.read_text().replace('chr1\t12000\t16000\t3\n', 'chr1\t12000\t16000\t20\n'))
    os.utime(track, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
    import audit_locus_heatmaps as auditor
    stale = auditor.audit(figures / 'batches.tsv', list(figures.glob('batch_*.manifest.tsv')),
                          figures / 'effective_config.json', figures)
    assert not stale['complete'] and any('selection inputs changed' in error for error in stale['fatal_errors'])
    result = run('filter-reselect')
    assert result.returncode == 0, result.stdout + result.stderr
    kept = pd.read_csv(figures / 'filtered_loci.tsv', sep='\t')
    assert kept.region_id.tolist() == [1, 2, 3, 5]
    batches = pd.read_csv(figures / 'batches.tsv', sep='\t')
    assert set(batches.locus_id) == set(kept.locus_id)
    assert len(list(figures.rglob('*.png'))) == 4
    assert json.loads((figures / 'audit_report.json').read_text())['complete'] is True
