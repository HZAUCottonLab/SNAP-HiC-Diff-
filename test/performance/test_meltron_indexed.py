"""The indexed R range join must preserve every Meltron output field."""
import os
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
REFERENCE = ROOT.parents[1] / '.worktrees/cohort301-parallel-is/env/Meltron/command_line_apps/Meltron.R'


@pytest.mark.parametrize('direction', ['decondensation', 'condensation'])
def test_indexed_meltron_matches_frozen_output_bytes(tmp_path, direction):
    rscript = os.environ.get('FASTPATH_RSCRIPT')
    if not rscript:
        pytest.skip('Use the production Meltron R environment for equivalence validation')
    rows = [(chrom, pos, scale, np.sin(pos/8000.) + scale/32000.)
            for chrom in ['chr1', 'chr2'] for pos in range(0, 52000, 4000)
            for scale in [8000, 16000]]
    a = pd.DataFrame(rows, columns=['chrom', 'viewpoint', 'IS_distance', 'IS'])
    b = a.copy()
    b['IS'] = b['IS'] * 1.13
    a.loc[1:3, 'IS'] = np.nan
    b.loc[8:10, 'IS'] = np.nan
    a = a.drop(index=[16, 17])
    b = b.drop(index=[16, 17])
    a.sample(frac=1, random_state=1).to_csv(tmp_path/'a.tsv', sep='\t', index=False, na_rep='NA')
    b.sample(frac=1, random_state=2).to_csv(tmp_path/'b.tsv', sep='\t', index=False, na_rep='NA')
    pd.DataFrame([('chr1', 0, 10000, 'first'), ('chr1', 8000, 32000, 'overlap'),
                  ('chr2', 18000, 45001, 'partial'), ('chr2', 60000, 68000, 'missing'),
                  ('chr3', 0, 8000, 'absent_chrom')],
                 columns=['chrom', 'start', 'end', 'ID']).to_csv(tmp_path/'intervals.tsv', sep='\t', index=False)
    outputs = []
    for name, script in [('reference', REFERENCE), ('indexed', ROOT/'scripts/meltron_indexed.R')]:
        output = tmp_path / (name+'.tsv')
        command = [rscript, str(script), '--referenceIS', str(tmp_path/'a.tsv'),
                   '--inputIS', str(tmp_path/'b.tsv'), '--genomicIntervals', str(tmp_path/'intervals.tsv'),
                   '--outfile', str(output), '--comparison', direction, '--cutoff_NA', '.5', '--cores', '1']
        result = subprocess.run(command, capture_output=True, text=True)
        assert result.returncode == 0, result.stdout + result.stderr
        outputs.append(output.read_bytes())
    assert outputs[0] == outputs[1]
