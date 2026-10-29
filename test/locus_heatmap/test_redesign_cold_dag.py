"""The full analysis entry must parse before generated track manifests exist."""
import os
from pathlib import Path
import subprocess

from test_locus_heatmap_workflow import _isolated_workdir, REPO


def test_full_snakefile_cold_track_inputs_are_dependencies_not_eager_reads(tmp_path):
    root = _isolated_workdir(tmp_path / 'work')
    output = root / 'cold-results'
    target = output / 'multiscale/r4000/H1398_vs_L134/is_change/locus_heatmaps/effective_config.json'
    result = subprocess.run(['snakemake', '-n', '-s', str(REPO / 'Snakefile'),
        '--config', 'outdir=' + str(output), 'chroms=[chr1]',
        '--allowed-rules', 'effective_locus_heatmap_config', '--', str(target)],
        cwd=root, env={**os.environ, 'PYTHONDONTWRITEBYTECODE': '1'},
        capture_output=True, text=True, timeout=180)
    text = result.stdout + result.stderr
    (root / 'cold-main.log').write_text(text)
    assert result.returncode != 0
    assert 'MissingInputException' in text, text
    assert '.boundaries.bed' in text and '.is_manifest.tsv' in text
    assert 'InputFunctionException' not in text and 'manifest missing' not in text
    assert not target.exists()
