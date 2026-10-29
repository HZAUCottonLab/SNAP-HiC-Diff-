"""Artifact audits use the expected scan and validated scientific provenance."""
import json
from pathlib import Path
import sys

import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'scripts'))
from test_locus_heatmap_isolation import _fixture, COMPARISON
import locus_heatmap_common as common
import locus_heatmap_workflow as workflow
import scan_locus_heatmap as scanner
from verify_locus_heatmap_provenance import sha256
from locus_heatmap_tracks import track_inputs_sha256


def audit_fixture(tmp_path, formats=('png', 'pdf')):
    root, cfg, loci, figures = _fixture(tmp_path)
    config = yaml.safe_load(cfg.read_text())
    config['locus_heatmap'].update(formats=list(formats), loci_per_batch=1)
    effective = workflow.effective_heatmap_config(config, COMPARISON)
    snapshot = figures / 'effective_config.json'
    common.write_json_if_changed(snapshot, effective)
    frame = scanner.load_primary(loci)
    second = frame.iloc[0].copy()
    second['locus_id'] = 'second'
    second['region_id'] = 2
    frame = pd.concat([frame, second.to_frame().T], ignore_index=True)
    batches = scanner.build_batches(frame, figures, formats, 1)
    batch_path = figures / 'batches.tsv'
    common.write_atomic(batches, batch_path, common.BATCH_COLUMNS)
    manifests = []
    for row in batches.to_dict('records'):
        paths = {fmt: row[fmt] for fmt in formats}
        for fmt, value in paths.items():
            path = Path(value)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(b'\x89PNG\r\n\x1a\nfixture' if fmt == 'png' else b'%PDF-1.4\nfixture')
        item = {**row, 'status': 'ok', 'status_detail': '', 'plot_start': 0, 'plot_end': 20000,
                'gap_scale': 'w100', 'config_sha256': sha256(snapshot),
                'track_inputs_sha256': track_inputs_sha256(effective['track_source_paths']),
                'layout_version': effective['locus_heatmap']['layout_version'],
                'boundaries_a_sha256': sha256(effective['boundaries_a']),
                'boundaries_b_sha256': sha256(effective['boundaries_b']),
                'provenance_sha256': sha256(effective['provenance_report'])}
        path = figures / f"batch_{row['batch_id']}.manifest.tsv"
        common.write_atomic(pd.DataFrame([item]), path, common.MANIFEST_COLUMNS)
        manifests.append(path)
    return figures, batch_path, manifests, snapshot


def run_audit(fixture):
    import audit_locus_heatmaps as auditor
    root, batches, manifests, config = fixture
    return auditor.audit(batches, manifests, config, root)


def test_complete_png_only_never_requires_pdf(tmp_path):
    fixture = audit_fixture(tmp_path, ('png',))
    report = run_audit(fixture)
    assert report['complete'] is True
    assert report['repairable'] is False
    assert report['status_counts'] == {'ok': 2}
    assert not list(fixture[0].rglob('*.pdf'))
    assert not (fixture[0] / 'nan').exists()


@pytest.mark.parametrize('damage', ['missing_png', 'empty_pdf', 'bad_header', 'failed', 'unknown_status',
    'missing_manifest', 'missing_locus', 'duplicate_locus', 'unexpected_locus', 'config_hash', 'boundary_hash'])
def test_incomplete_artifact_returns_only_owning_batch(tmp_path, damage):
    fixture = audit_fixture(tmp_path)
    root, batches, manifests, config = fixture
    table = pd.read_csv(manifests[0], sep='\t', keep_default_na=False)
    batch = table.iloc[0]['batch_id']
    if damage == 'missing_png': Path(table.iloc[0]['png']).unlink()
    elif damage == 'empty_pdf': Path(table.iloc[0]['pdf']).write_bytes(b'')
    elif damage == 'bad_header': Path(table.iloc[0]['png']).write_bytes(b'not a PNG')
    elif damage == 'missing_manifest': manifests[0].unlink()
    else:
        if damage == 'failed': table['status'] = 'failed'
        elif damage == 'unknown_status': table['status'] = 'surprise'
        elif damage == 'missing_locus': table = table.iloc[:0]
        elif damage == 'duplicate_locus': table = pd.concat([table, table])
        elif damage == 'unexpected_locus': table['locus_id'] = 'intruder'
        elif damage == 'config_hash': table['config_sha256'] = 'old'
        elif damage == 'boundary_hash': table['boundaries_a_sha256'] = 'old'
        table.to_csv(manifests[0], sep='\t', index=False)
    report = run_audit(fixture)
    assert report['complete'] is False
    assert report['repairable'] is True, report
    assert report['missing_batch_ids'] == [batch]


@pytest.mark.parametrize('damage', ['outside', 'suffix', 'symlink', 'source', 'unrequested'])
def test_fatal_inputs_are_never_repairable(tmp_path, damage):
    fixture = audit_fixture(tmp_path, ('png',))
    root, batches, manifests, config = fixture
    table = pd.read_csv(manifests[0], sep='\t', keep_default_na=False)
    if damage == 'source':
        payload = json.loads(config.read_text())
        Path(payload['boundaries_a']).write_text('changed')
    elif damage == 'symlink':
        image = Path(table.iloc[0]['png'])
        image.unlink()
        image.symlink_to(tmp_path / 'outside.png')
    else:
        column = 'pdf' if damage == 'unrequested' else 'png'
        table[column] = str(tmp_path / 'outside.png') if damage == 'outside' else str(root / 'bad.txt')
        table.to_csv(manifests[0], sep='\t', index=False)
    report = run_audit(fixture)
    assert not report['complete'] and not report['repairable']
    assert report['fatal_errors'], report


def test_cli_exit_contract_and_report(tmp_path):
    import audit_locus_heatmaps as auditor
    fixture = audit_fixture(tmp_path)
    root, batches, manifests, config = fixture
    receipt = root / 'audit.json'
    argv = ['--batches', str(batches), '--manifests', *map(str, manifests), '--config', str(config),
            '--root', str(root), '--report', str(receipt)]
    assert auditor.main(argv) == 0
    Path(pd.read_csv(manifests[0], sep='\t').iloc[0]['png']).unlink()
    assert auditor.main(argv) == 2
    assert json.loads(receipt.read_text())['complete'] is False
    assert auditor.main([*argv[:-1], str(root)]) == 1


@pytest.mark.parametrize('kind', ['directory_image', 'non_directory_parent'])
def test_blocked_destination_is_fatal_instead_of_repairable(tmp_path, kind):
    fixture = audit_fixture(tmp_path)
    table = pd.read_csv(fixture[2][0], sep='\t')
    image = Path(table.iloc[0]['png'])
    if kind == 'directory_image':
        image.unlink()
        image.mkdir()
    else:
        for child in image.parent.iterdir():
            child.unlink()
        image.parent.rmdir()
        image.parent.write_bytes(b'blocked parent')
    report = run_audit(fixture)
    assert report['complete'] is False
    assert report['repairable'] is False
    assert report['fatal_errors']
    assert str(image) in report['invalid_paths']
