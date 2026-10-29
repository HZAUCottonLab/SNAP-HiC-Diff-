"""Support and operational regressions from the whole-feature review."""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import cooler
import numpy as np
import pandas as pd
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
from write_cool import write_cool
from batch_simulate import _convert_arm
from reconstruct_counts import reconstruct_counts
import check_roundtrip as rt
import run_bench
import evaluate as ev


def test_log2_roundtrip_preserves_missing_and_valid_zero(tmp_path):
    x = np.zeros((16, 16))
    x[0, 15] = x[15, 0] = np.nan
    path = tmp_path / 'raw.cool'
    write_cool(x, 'chr1', 0, str(path))
    actual = cooler.Cooler(str(path)).matrix(balance=False)[:]
    assert np.isnan(actual[0, 15])
    assert actual[0, 5] == 0
    out = tmp_path / 'counts.cool'
    _convert_arm(str(path), str(out), 30)
    counts = cooler.Cooler(str(out)).matrix(balance=False)[:]
    assert counts[0, 15] == 0
    assert counts[0, 5] > 0
    assert np.array_equal(counts, reconstruct_counts(x))


def test_fidelity_reference_preserves_support(tmp_path, monkeypatch):
    x = np.zeros((16, 16))
    x[0, 15] = x[15, 0] = np.nan
    path = tmp_path / 'raw.cool'
    write_cool(x, 'chr1', 0, str(path))
    monkeypatch.setattr(rt, 'balance_ice', lambda *a, **k: np.ones(16))
    truth, balanced, _, info = rt._arm_through_pipeline(path)
    assert np.isnan(truth[0, 15])
    assert truth[0, 5] == 0
    assert info['counts'][0, 15] == 0


@pytest.mark.parametrize('dry_failure', [False, True])
def test_runner_preserves_existing_locks(tmp_path, monkeypatch, dry_failure):
    locks = tmp_path / '.snakemake' / 'locks'
    locks.mkdir(parents=True)
    marker = locks / '0.input.lock'
    marker.write_text('owned')
    monkeypatch.setattr(run_bench, 'REPO', str(tmp_path))
    monkeypatch.setattr(run_bench, '_run_snakemake', lambda *a, **k: (1 if dry_failure else 0, ''))
    run_bench.run_bench('unused', ['T'])
    assert marker.read_text() == 'owned'


@pytest.mark.parametrize('problem', ['missing_file', 'missing_window'])
def test_explicit_knn_requires_all_windows(tmp_path, problem):
    labels = pd.DataFrame(dict(chrom=['chr1', 'chr1'], start=[0, 100], end=[100, 200],
                               truth_effect=[0.3, np.nan], scale=['w25'] * 2,
                               perturbation=['ctcf_insert'] * 2, locus=['L0'] * 2))
    if problem == 'missing_window':
        path = tmp_path / 'w25' / 'knn_empirical_pvalue' / 'pair' / 'pair_knn_enriched.tsv'
        path.parent.mkdir(parents=True)
        frame = labels.iloc[:1].rename(columns={'start':'window_start', 'end':'window_end'})
        for metric in ev.KNN_SCORE_COLUMNS:
            frame[f'{metric}_empirical_pvalue'] = 0.01
        frame.drop(columns=['truth_effect', 'scale', 'perturbation', 'locus']).to_csv(path, sep='\t', index=False)
    with pytest.raises((ValueError, FileNotFoundError), match='(?i)missing|coverage|incomplete'):
        ev._knn_windows(str(tmp_path), 'w25', 'pair', labels)


def test_null_pairs_keep_actual_successful_ids(tmp_path, monkeypatch):
    import build_null_background as bg
    import perturb
    import simulate
    fake_predict = SimpleNamespace(Akita=lambda *a, **k: object())
    monkeypatch.setitem(sys.modules, 'predict', fake_predict)
    monkeypatch.setitem(sys.modules, 'pysam', SimpleNamespace(FastaFile=lambda *a: object()))
    monkeypatch.setattr(perturb, 'read_motif', lambda *a: object())
    def simulate_locus(**kwargs):
        if kwargs['out'].endswith('nul01'):
            raise RuntimeError('deliberate middle failure')
    monkeypatch.setattr(simulate, 'simulate_region', simulate_locus)
    monkeypatch.setattr(sys, 'argv', ['build_null_background.py', '--n-loci', '3', '--out-dir', str(tmp_path)])
    assert bg.main() == 0
    import yaml
    manifest = pd.read_csv(tmp_path / 'manifest_null.tsv', sep='\t')
    pairs = yaml.safe_load((tmp_path / 'pairs_null.yaml').read_text())['comparisons']
    assert {p[k] for p in pairs for k in ['sample_a', 'sample_b']} == set(manifest.sample_id)
    assert {p['sample_a'] for p in pairs} == {'nul00_ctrl', 'nul02_ctrl'}


def test_unaudited_legacy_reference_is_refused(tmp_path):
    from write_cool import read_log2_cool
    import h5py
    path = tmp_path / 'old.cool'
    write_cool(np.zeros((16,16)), 'chr1', 0, str(path))
    with h5py.File(path, 'r+') as handle:
        del handle.attrs['prediction_support']
    with pytest.raises(ValueError, match='support missing'):
        read_log2_cool(path)
    with pytest.raises(ValueError, match='support missing'):
        _convert_arm(str(path), str(tmp_path / 'counts.cool'), 30)


def test_direct_log2_truth_uses_same_support_preserving_counts(tmp_path):
    from groundtruth import load_counts
    x = np.zeros((16,16))
    x[0,15] = x[15,0] = np.nan
    path = tmp_path / 'raw.cool'
    write_cool(x, 'chr1', 0, str(path))
    np.testing.assert_array_equal(load_counts(str(path)), reconstruct_counts(x))


def test_resume_refuses_legacy_support_even_with_existing_counts(tmp_path, monkeypatch):
    import batch_simulate as batch
    import h5py
    raw = tmp_path / 'log2'
    raw.mkdir()
    stem = 'L0__identity'
    for arm in ['ctrl', 'pert']:
        path = raw / f'{stem}.{arm}.cool'
        write_cool(np.zeros((16,16)), 'chr1', 0, str(path))
        with h5py.File(path, 'r+') as handle:
            del handle.attrs['prediction_support']
        (tmp_path / f'{stem}__{arm}.cool').touch()
    (raw / f'{stem}.index.json').write_text(json.dumps({'edits':[], 'n_frac':0}))
    monkeypatch.setattr(batch, 'n_fraction', lambda *a: 0)
    loci = pd.DataFrame([dict(locus_id='L0', chrom='chr1', start=0, end=65536)])
    with pytest.raises(ValueError, match='support missing'):
        batch._run_loci(loci, ['identity'], str(tmp_path), str(raw), object(), object(), object(),
                        sinkhorn_iters=30, seed=0, verbose=False, resume=True)
