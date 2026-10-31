"""Regression cases raised by the single pre-production review."""
from pathlib import Path
import sys
import json
import h5py
import numpy as np
import pytest
import yaml
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))


def test_stable_science_config_across_batches(tmp_path):
    from cohort_runner import Controller
    (tmp_path / 'config').mkdir()
    (tmp_path / 'config/base.yaml').write_text(yaml.safe_dump(dict(outdir='/r', window_compare={}, meltron=dict(cworld_is={}))))
    (tmp_path / 'manifest.tsv').write_text('sample_id\tcool_uri\nA\ta.mcool\n')
    c = Controller(tmp_path)
    _, a = c.snapshot('prepare', tmp_path / 'none.yaml')
    _, b = c.snapshot('pilot', tmp_path / 'pilot.yaml')
    assert a['effective_config_path'] == b['effective_config_path']


def test_broken_bedgraph_forces_its_chromosome_and_merge(tmp_path):
    from cohort_repair import is_repairs
    root = tmp_path / 'r'
    manifest = root / 'cworld_insulation/S/S__c1.is_manifest.tsv'
    manifest.parent.mkdir(parents=True)
    manifest.write_text('32000\tmissing.bg\n')
    merged = root / 'IS/S/S_IS.tsv'
    merged.parent.mkdir(parents=True)
    merged.write_text('chrom\tviewpoint\tIS_distance\tIS\nc1\t0\t32000\t1\n')
    config = dict(outdir=str(root), chroms=['c1'], meltron=dict(cworld_is=dict(is_distances_bp=[32000])))
    assert str(manifest) in is_repairs('S', config)
    assert str(merged) in is_repairs('S', config)


def test_missing_h5_with_marker_forces_window_checkpoint(tmp_path):
    from cohort_repair import prepare_repairs
    config = dict(outdir=str(tmp_path), resolution=4000, chroms=['c1'], window_analysis=dict(window_bins=[25]))
    marker = tmp_path / 'window_scales/r4000/w25/logs/windows/S.done'
    marker.parent.mkdir(parents=True)
    marker.touch()
    assert str(marker) in prepare_repairs('S', config)


def test_window_validator_checks_consumer_schema_and_scale(tmp_path):
    from cohort_cache_validation import validate_windows
    path = tmp_path / 'bad.h5'
    with h5py.File(path, 'w') as f:
        f.create_dataset('unrelated', data=[1])
    with pytest.raises(ValueError):
        validate_windows(path, bins=25, resolution=4000, chrom_bins=100)


def test_source_baseline_detects_same_mtime_change(tmp_path):
    import os
    from cohort_provenance import bind_sources
    source = tmp_path / 'A.mcool'; source.write_bytes(b'one')
    manifest = tmp_path / 'manifest.tsv'
    manifest.write_text(f'sample_id\tcool_uri\nA\t{source}\n')
    config = dict(mcool_manifest=str(manifest), resolution=4000)
    bind_sources(tmp_path, config)
    stamp = source.stat()
    source.write_bytes(b'two')
    os.utime(source, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
    with pytest.raises(ValueError, match='source'):
        bind_sources(tmp_path, config)


def test_storage_gate_checks_current_file_capacity():
    from cohort_runner import capacity_gate
    report = dict(max_pair_bytes=10, max_pair_files=20)
    policy = dict(no_user_storage_quota=True, no_user_file_quota=True)
    with pytest.raises(ValueError, match='file|inode'):
        capacity_gate(report, policy, 10, free_bytes=10000, free_files=30)


def test_regression_requires_complete_reference(tmp_path):
    from cohort_acceptance import freeze_reference
    source = tmp_path / 'results/multiscale/r4000/H1398_vs_L134/is_change'
    source.mkdir(parents=True)
    (source / 'H1398_vs_L134_is_change_loci.tsv').write_text('x\n1\n')
    with pytest.raises(ValueError, match='reference'):
        freeze_reference(tmp_path / 'run', tmp_path / 'results')


def test_reduced_is_budget_accounts_for_extraction():
    from cohort_runner import is_concurrency
    assert is_concurrency(dict(cpu_budget=80, is_jobs=64), extraction_threads=10) == 8


def test_cohort_requires_canonical_complete_batch_union(tmp_path):
    from cohort_catalog import validate_cohort
    (tmp_path / 'pairs/batches').mkdir(parents=True)
    (tmp_path / 'manifest.tsv').write_text('sample_id\tcool_uri\nA\ta\nB\tb\nC\tc\n')
    pairs = [dict(name='A_vs_B', sample_a='A', sample_b='B')]
    (tmp_path / 'pairs/all.yaml').write_text(yaml.safe_dump(dict(comparisons=pairs)))
    (tmp_path / 'pairs/batches/b0001.yaml').write_text(yaml.safe_dump(dict(comparisons=pairs)))
    with pytest.raises(ValueError, match='coverage'):
        validate_cohort(tmp_path)


def test_compute_node_verifies_frozen_code_without_git(tmp_path, monkeypatch):
    from cohort_runner import verify_execution
    import hashlib
    config = tmp_path / 'config/base.yaml'; config.parent.mkdir()
    config.write_text('resolution: 4000\n')
    source = tmp_path / 'code.py'; source.write_text('print(1)\n')
    digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    (tmp_path / 'execution.json').write_text(json.dumps(dict(code_commit='a'*40,
        base_config_sha256=digest(config), code_hashes={'code.py': digest(source)})))
    import subprocess
    monkeypatch.setattr(subprocess, 'check_output', lambda *a, **kw: pytest.fail('Git must not be called on a worker'))
    assert verify_execution(tmp_path, tmp_path)['code_commit'] == 'a'*40
    source.write_text('print(2)\n')
    with pytest.raises(ValueError, match='source'):
        verify_execution(tmp_path, tmp_path)
