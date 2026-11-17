"""Bound nested BLAS parallelism even when Snakemake exports the rule CPU count."""
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'scripts'))
import compare_iced_windows_tw as candidate
from window_parallel import window_workers


def test_parent_and_loky_workers_cap_blas_threads_with_snakemake_environment():
    program = """
import json
import numpy as np
from joblib import Parallel, delayed
from threadpoolctl import threadpool_info
from window_parallel import window_workers

def probe():
    return [p['num_threads'] for p in threadpool_info()]

with window_workers():
    parent = probe()
    children = Parallel(n_jobs=2)(delayed(probe)() for _ in range(4))
print(json.dumps({'parent': parent, 'children': children}))
"""
    env = {**os.environ, 'PYTHONPATH': str(ROOT/'scripts'),
           'OPENBLAS_NUM_THREADS': '4', 'OMP_NUM_THREADS': '4', 'MKL_NUM_THREADS': '4'}
    result = subprocess.run([sys.executable, '-c', program], capture_output=True, text=True, env=env)
    assert result.returncode == 0, result.stderr
    report = json.loads(result.stdout.strip())
    assert report['parent'] and all(n == 1 for n in report['parent'])
    assert all(values and all(n == 1 for n in values) for values in report['children'])


def test_tw_statistics_remain_equivalent_across_blas_thread_counts():
    path = ROOT.parents[1]/'.worktrees/cohort301-parallel-is/scripts/compare_iced_windows_tw.py'
    spec = importlib.util.spec_from_file_location('_tw_thread_reference', path)
    reference = importlib.util.module_from_spec(spec); spec.loader.exec_module(reference)
    rng = np.random.default_rng(189)
    for n in [25, 50, 75, 100, 125]:
        for _ in range(4):
            matrices = {}
            for sample in ['A', 'B']:
                matrix = rng.lognormal(size=(n, n))
                matrices[sample] = (matrix+matrix.T)/2
            row = pd.Series({'window_id': 1, 'window_start': 4000, 'window_end': (n+1)*4000})
            def fetch(sample, *args):
                return matrices[sample].copy()
            args = [row, 'chr1', 'A', 'B', 4000, '', 10, .5, None]
            with patch.object(reference, 'fetch_ice_matrix', fetch), threadpool_limits(4):
                old = reference.process_single_window(*args)
            with patch.object(candidate, 'fetch_ice_matrix', fetch), window_workers():
                new = candidate.process_single_window(*args)
            assert old['status'] == new['status'] and old['n_bins'] == new['n_bins']
            np.testing.assert_allclose(new['tw_statistic'], old['tw_statistic'], rtol=1e-12, atol=1e-12)
            np.testing.assert_allclose(new['tw_pvalue'], old['tw_pvalue'], rtol=1e-12, atol=1e-12)
            assert (new['tw_pvalue'] < .05) == (old['tw_pvalue'] < .05)
