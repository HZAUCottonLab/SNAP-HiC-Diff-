"""The full analysis entry must parse before generated track manifests exist."""
import os
from pathlib import Path
import subprocess
import sys

import pytest

from test_locus_heatmap_workflow import _isolated_workdir, REPO

sys.path.insert(0, str(REPO / 'scripts'))


@pytest.mark.parametrize("entry", ["Snakefile", "Snakefile.locus_heatmap"])
def test_full_snakefile_cold_track_inputs_are_dependencies_not_eager_reads(tmp_path, entry):
    root = _isolated_workdir(tmp_path / 'work')
    output = root / 'cold-results'
    target = output / 'multiscale/r4000/H1398_vs_L134/is_change/locus_heatmaps/effective_config.json'
    # Use an independent source that no upstream rule can produce. Restricting
    # --allowed-rules alone can still schedule producers under Snakemake 9.
    source = root / 'absent-source'
    result = subprocess.run(['snakemake', '-n', '-s', str(REPO / entry),
        '--config', 'outdir=' + str(output), 'chroms=[chr1]',
        'locus_heatmap_source_outdir=' + str(source), '--', str(target)],
        cwd=root, env={**os.environ, 'PYTHONDONTWRITEBYTECODE': '1'},
        capture_output=True, text=True, timeout=180)
    text = result.stdout + result.stderr
    (root / 'cold-main.log').write_text(text)
    assert result.returncode != 0
    assert 'MissingInputException' in text, text
    for sample in ('H1398', 'L134'):
        for label in ('4kb', '20kb'):
            for signal in ('raw', 'balanced'):
                assert f'{sample}.{label}.{signal}.boundaries.bed' in text
        assert f'{sample}__chr1.is_manifest.tsv' in text
    assert '.8kb.' not in text
    assert 'InputFunctionException' not in text and 'manifest missing' not in text
    assert not target.exists()


def test_rule_path_spelling_preserves_canonical_snapshot_and_hash(tmp_path, monkeypatch):
    from locus_heatmap_tracks import track_source_paths, track_inputs_sha256
    from track_fixture import seed_tracks
    monkeypatch.chdir(tmp_path)
    seed_tracks('results', samples=('A', 'B'))
    canonical = track_source_paths('results', 'A', 'B', ['chr1'], 32000)
    dependencies = track_source_paths('results', 'A', 'B', ['chr1'], 32000, canonical_paths=False)
    assert all(Path(path).is_absolute() for path in canonical.values())
    for key, path in dependencies.items():
        if key.endswith(('/boundary', '/manifest')):
            assert not Path(path).is_absolute()
        assert str(Path(path).resolve()) == canonical[key]
    assert track_inputs_sha256(dependencies) == track_inputs_sha256(canonical)
    assert track_source_paths(str(tmp_path / 'results'), 'A', 'B', ['chr1'], 32000,
                              canonical_paths=False) == canonical


def test_relative_cold_dependencies_match_actual_main_producer_patterns(tmp_path):
    import re
    # Use the actual rules' output expressions, without their scientific jobs.
    boundary = next(line.strip().split('=', 1)[1].rstrip(',') for line in
                    (REPO / 'rules/tad.smk').read_text().splitlines()
                    if 'bed=OUTDIR + "/tad_boundaries/{sample}.{resolution_label}.{signal}.boundaries.bed"' in line)
    manifest = next(line.strip().split('=', 1)[1].rstrip(',') for line in
                    (REPO / 'rules/compute_IS.smk').read_text().splitlines()
                    if 'manifest=OUTDIR + "/cworld_insulation/' in line)
    # Copy the actual dependency function, so this catches accidentally omitting
    # canonical_paths=False at its call sites as well as helper regressions.
    rules = (REPO / 'rules/locus_heatmap.smk').read_text()
    dependency_function = rules.split('def heatmap_track_inputs(', 1)[1].split('\ndef heatmap_pair_samples', 1)[0]
    snakefile = tmp_path / 'Snakefile'
    snakefile.write_text(
        'from pathlib import Path\nfrom types import SimpleNamespace\nimport sys\n'
        f'sys.path.insert(0, {str(REPO / "scripts")!r})\n'
        'from locus_heatmap_tracks import track_source_paths\n'
        "OUTDIR = HEATMAP_SOURCE_OUTDIR = 'results'\nHEATMAP_CHROMS = ['chr1']\n"
        "LOCUS_HEATMAP = SimpleNamespace(is_window_bp=32000)\n"
        "def heatmap_pair_samples(comparison):\n    return ('A', 'B')\n"
        'def heatmap_track_inputs(' + dependency_function + '\n'
        "rule all:\n    input: 'snapshot.json'\n"
        "rule snapshot:\n    input: heatmap_track_inputs('A_vs_B')\n    output: 'snapshot.json'\n    shell: 'touch {output}'\n"
        f"rule boundary:\n    output: {boundary}\n    shell: 'touch {{output}}'\n"
        f"rule manifest:\n    output: {manifest}\n    shell: 'touch {{output}}'\n")
    result = subprocess.run(['snakemake', '-n', '-s', str(snakefile)], cwd=tmp_path,
        env={**os.environ, 'PYTHONDONTWRITEBYTECODE': '1'}, capture_output=True, text=True, timeout=120)
    text = result.stdout + result.stderr
    assert result.returncode == 0, text
    assert re.search(r'boundary\s+8', text) and re.search(r'manifest\s+2', text)
    assert 'MissingInputException' not in text
    assert not (tmp_path / 'results').exists() and not (tmp_path / 'snapshot.json').exists()
