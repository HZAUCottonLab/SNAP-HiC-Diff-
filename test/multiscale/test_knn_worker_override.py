"""A scheduler worker override must reach the CLI and preserve KNN results."""
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import yaml


def test_cli_worker_override_preserves_numerical_results(tmp_path):
    rng = np.random.default_rng(17)
    data = pd.DataFrame(rng.uniform(0.1, 0.9, (40, 8)),
                        columns=['EC', 'IB', 'SP', 'MSE', 'SSIM', 'Spearman', 'tw_pvalue', 'NCC'])
    background = tmp_path / 'background.tsv'
    data.to_csv(background, sep='\t', index=False)
    query = data.iloc[:8].copy()
    query['chrom'] = 'chr1'
    query['window_id'] = np.arange(8)
    query['window_start'] = np.arange(8) * 20000
    query['window_end'] = query.window_start + 100000
    query['comparison'] = 'a_vs_b'
    query.to_csv(tmp_path / 'query.tsv', sep='\t', index=False)
    config = {'knn_empirical_pvalue': {'knn_k': 5, 'n_jobs': 80,
              'score_columns': ['MSE'], 'derive_scores': {}}}
    (tmp_path / 'config.yaml').write_text(yaml.safe_dump(config))
    repo = Path(__file__).resolve().parents[2]
    outputs = []
    for workers in [1, 2]:
        output, log = tmp_path / f'{workers}.tsv', tmp_path / f'{workers}.log'
        result = subprocess.run([sys.executable, str(repo / 'scripts/compute_knn_empirical_pvalue.py'),
            '--comparison', 'a_vs_b', '--input', str(tmp_path / 'query.tsv'),
            '--background', str(background), '--config', str(tmp_path / 'config.yaml'),
            '--resolution-bp', '4000', '--window-bins', '25', '--step-bins', '5',
            '--n-jobs', str(workers), '--out', str(output), '--log', str(log)],
            capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
        assert f'with {workers} loky workers' in log.read_text()
        outputs.append(pd.read_csv(output, sep='\t'))
    pd.testing.assert_frame_equal(*outputs, check_exact=True)
