"""Enable cache reuse only for a frozen, numerically validated transition.

File mtime and incomplete-job checks remain active. Scientific configuration,
code bytes, original inputs and validation evidence have independent hash gates,
so relocating an equivalent checkout need not invalidate finished comparisons.
"""
from hashlib import sha256
import json
from pathlib import Path

import yaml

RUNTIME_PATHS = frozenset({'cohort_run_dir', 'cohort_sample_baselines',
                           'cohort_code_provenance', 'effective_config_path'})


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def computation_config(path):
    value = yaml.safe_load(Path(path).read_text())
    return {key: item for key, item in value.items() if key not in RUNTIME_PATHS}


def rerun_arguments(run, work):
    run, work = Path(run).resolve(), Path(work).resolve()
    path = run/'cache_equivalence.json'
    if not path.exists():
        return []
    receipt = json.loads(path.read_text())
    if receipt.get('schema_version') != 1 or receipt.get('equivalent') is not True:
        raise ValueError('Invalid numerical cache equivalence receipt')
    if str(work) != receipt['optimized_repo']:
        raise ValueError('Cache equivalence belongs to a different checkout')
    reference = Path(receipt['reference_run'])
    for filename, expected in receipt['evidence_hashes'].items():
        if digest(filename) != expected:
            raise ValueError(f'Cache equivalence evidence changed: {filename}')
    if digest(run/'execution.json') != receipt['optimized_execution_sha256']:
        raise ValueError('Optimized execution changed after equivalence validation')
    if digest(reference/'execution.json') != receipt['reference_execution_sha256']:
        raise ValueError('Reference execution changed after equivalence validation')
    if computation_config(reference/'config/base.yaml') != computation_config(run/'config/base.yaml'):
        raise ValueError('Cache equivalence cannot change scientific configuration')
    original = json.loads((reference/'provenance/source_inventory.json').read_text())
    current = json.loads((run/'provenance/source_inventory.json').read_text())
    for key in ('sources', 'backgrounds', 'manifest_sha256'):
        if original[key] != current[key]:
            raise ValueError(f'Cache equivalence input bindings changed: {key}')
    for name, expected in receipt['input_mtimes_ns'].items():
        if (work/name).stat().st_mtime_ns != expected:
            raise ValueError(f'Equivalent source timestamp changed: {name}')
    return ['--rerun-triggers', 'mtime']
