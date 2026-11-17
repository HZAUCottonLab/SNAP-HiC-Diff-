import json
from pathlib import Path

import pytest
import yaml

from equivalent_cache import digest, rerun_arguments


def setup(tmp_path):
    reference, run, repo = [tmp_path/name for name in ['reference', 'optimized', 'repo']]
    for folder in [reference, run]:
        (folder/'config').mkdir(parents=True)
        (folder/'provenance').mkdir()
        (folder/'execution.json').write_text('{}')
        (folder/'config/base.yaml').write_text(yaml.safe_dump({'k': 10000, 'cohort_run_dir': str(folder)}))
        (folder/'provenance/source_inventory.json').write_text(json.dumps({
            'science': str(folder), 'sources': {'a': {'size': 17}},
            'backgrounds': {'x': {'size': 29}}, 'manifest_sha256': 'abc'}))
    (repo/'scripts').mkdir(parents=True)
    source = repo/'scripts/a.py'; source.write_text('pass\n')
    evidence = tmp_path/'parity.json'; evidence.write_text('{"exact": true}')
    receipt = {'schema_version': 1, 'equivalent': True, 'optimized_repo': str(repo),
               'reference_run': str(reference), 'evidence_hashes': {str(evidence): digest(evidence)},
               'optimized_execution_sha256': digest(run/'execution.json'),
               'reference_execution_sha256': digest(reference/'execution.json'),
               'input_mtimes_ns': {'scripts/a.py': source.stat().st_mtime_ns}}
    (run/'cache_equivalence.json').write_text(json.dumps(receipt))
    return reference, run, repo, evidence


def test_no_receipt_keeps_default_rerun_checks(tmp_path):
    assert rerun_arguments(tmp_path, tmp_path) == []


def test_equivalent_config_allows_relocation_and_preserves_mtime_checks(tmp_path):
    _, run, repo, _ = setup(tmp_path)
    assert rerun_arguments(run, repo) == ['--rerun-triggers', 'mtime']


@pytest.mark.parametrize('change', ['science', 'sources', 'backgrounds', 'evidence', 'execution', 'mtime'])
def test_equivalence_gate_rejects_changed_bindings(tmp_path, change):
    _, run, repo, evidence = setup(tmp_path)
    if change == 'science':
        (run/'config/base.yaml').write_text('k: 9999\n')
    elif change in ('sources', 'backgrounds'):
        p = run/'provenance/source_inventory.json'; data = json.loads(p.read_text())
        data[change] = {}; p.write_text(json.dumps(data))
    elif change == 'evidence':
        evidence.write_text('changed')
    elif change == 'execution':
        (run/'execution.json').write_text('changed')
    else:
        import os
        p = repo/'scripts/a.py'; os.utime(p, ns=(1, 1))
    with pytest.raises(ValueError):
        rerun_arguments(run, repo)
