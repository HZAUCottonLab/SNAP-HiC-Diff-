"""A scheduler worker override must reach the CLI and preserve KNN results."""
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import yaml


def test_cli_worker_override_preserves_numerical_results(tmp_path):
    rng = np.random.default_rng(17)
    data = pd.DataFrame(rng.uniform(0.1, 0.9, (62500, 9)),
                        columns=['EC', 'IB', 'SP', 'MSE', 'SSIM', 'Spearman', 'tw_statistic', 'tw_pvalue', 'NCC'])
    samples = np.repeat([f'S{i}' for i in range(5)], 12500)
    data['sample_a'], data['sample_b'] = np.char.add(samples, '_rep1'), np.char.add(samples, '_rep2')
    background = tmp_path / 'background.tsv'
    data.to_csv(background, sep='\t', index=False)
    query = data.iloc[:8].copy()
    query['chrom'] = 'chr1'
    query['window_id'] = np.arange(8)
    query['window_start'] = np.arange(8) * 20000
    query['window_end'] = query.window_start + 100000
    query['comparison'] = 'a_vs_b'
    query['joint_valid_fraction'] = 1.0
    query['sample_a'], query['sample_b'] = 'S0_rep1', 'S0_rep2'
    units = [(f'S{i}_rep{r}', f'S{i}', 'x', 'Hi-C', r, 'NA') for i in range(5) for r in (1, 2)]
    pd.DataFrame(units, columns=['sample_id', 'exclusion_unit', 'species', 'protocol', 'bio_rep',
                                 'library_ids']).to_csv(tmp_path / 'units.tsv', sep='\t', index=False)
    query.to_csv(tmp_path / 'query.tsv', sep='\t', index=False)
    config = {'knn_empirical_pvalue': {'knn_k': 1000, 'n_jobs': 80,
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
            '--sample-units', str(tmp_path / 'units.tsv'), '--exclude-accessions', 'S0',
            '--background-json', str(tmp_path / f'{workers}.json'), '--n-jobs', str(workers), '--out', str(output), '--log', str(log)],
            capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
        assert f'with {workers} loky workers' in log.read_text()
        outputs.append(pd.read_csv(output, sep='\t'))
    pd.testing.assert_frame_equal(*outputs, check_exact=True)
