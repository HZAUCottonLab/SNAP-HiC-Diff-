"""Source weights must survive extraction exactly, without another ICE fit."""
from pathlib import Path
import sys

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))


def matrices(tmp_path):
    source = tmp_path / 'S.mcool'
    bins = pd.DataFrame(dict(chrom=['c1'] * 2 + ['c2'] * 3,
                             start=[0, 4000, 0, 4000, 8000],
                             end=[4000, 8000, 4000, 8000, 12000]))
    pixels = pd.DataFrame(dict(bin1_id=[0, 0, 1, 2, 2, 3, 4],
                               bin2_id=[0, 1, 2, 2, 3, 4, 4],
                               count=[3, 4, 5, 6, 7, 8, 9]))
    uri = str(source) + '::/resolutions/4000'
    cooler.create_cooler(uri, bins, pixels)
    with h5py.File(source, 'r+') as h:
        w = h['resolutions/4000/bins'].create_dataset('weight', data=[9., 8., .25, np.nan, .75])
        w.attrs.update(converged=True, cis_only=False, divisive_weights=False, scale=123.5)
    raw = tmp_path / 'c2.raw.cool'
    local = pixels.loc[pixels.bin1_id.ge(2) & pixels.bin2_id.ge(2)].copy()
    local[['bin1_id', 'bin2_id']] -= 2
    cooler.create_cooler(str(raw), bins.iloc[2:], local)
    return uri, raw


def test_chromosome_weights_and_balanced_counts_equal_source_slice(tmp_path):
    from copy_source_weights import copy_source_weights
    uri, raw = matrices(tmp_path)
    destination = tmp_path / 'c2_iced.cool'
    copy_source_weights(uri, 'c2', raw, destination)
    np.testing.assert_allclose(cooler.Cooler(uri).matrix(balance=True).fetch('c2'),
                               cooler.Cooler(str(destination)).matrix(balance=True)[:],
                               rtol=0, atol=0, equal_nan=True)
    with h5py.File(destination) as h, h5py.File(uri.split('::')[0]) as source:
        np.testing.assert_equal(h['bins/weight'][:], [.25, np.nan, .75])
        assert dict(h['bins/weight'].attrs) == dict(source['resolutions/4000/bins/weight'].attrs)
        assert h.attrs['normalization-method'] == 'source_mcool_weights'
    np.testing.assert_array_equal(cooler.Cooler(str(raw)).matrix(balance=False)[:],
                                  cooler.Cooler(str(destination)).matrix(balance=False)[:])
    with h5py.File(raw) as h:
        assert 'weight' not in h['bins']


def test_missing_weights_fail_without_creating_output(tmp_path):
    from copy_source_weights import copy_source_weights
    uri, raw = matrices(tmp_path)
    with h5py.File(uri.split('::')[0], 'r+') as h:
        del h['resolutions/4000/bins/weight']
    output = tmp_path / 'out.cool'
    with pytest.raises(ValueError, match='weight'):
        copy_source_weights(uri, 'c2', raw, output)
    assert not output.exists()


def test_raw_reuse_requires_all_source_pixel_counts_to_match(tmp_path):
    from copy_source_weights import verify_raw_counts
    uri, raw = matrices(tmp_path)
    verify_raw_counts(uri, 'c2', raw, chunk_size=2)
    with h5py.File(raw, 'r+') as h:
        h['pixels/count'][1] += 1
    with pytest.raises(ValueError, match='counts/pixel'):
        verify_raw_counts(uri, 'c2', raw, chunk_size=2)


def test_mismatched_bins_do_not_replace_existing_result(tmp_path):
    from copy_source_weights import copy_source_weights
    uri, raw = matrices(tmp_path)
    with h5py.File(raw, 'r+') as h:
        h['bins/end'][0] = 3999
    output = tmp_path / 'existing.cool'
    output.write_bytes(b'preserve-me')
    with pytest.raises(ValueError, match='bin'):
        copy_source_weights(uri, 'c2', raw, output)
    assert output.read_bytes() == b'preserve-me'


def test_extraction_workflow_has_no_ice_solver():
    rule = (Path(__file__).resolve().parents[2] / 'rules/extract_chrom.smk').read_text()
    assert 'hictk balance ice' not in rule
    assert 'copy_source_weights.py' in rule


def test_receipt_and_audit_reject_old_or_tampered_weights(tmp_path):
    from copy_source_weights import copy_source_weights, finalize
    from audit_cohort import normalization_problems
    uri, raw = matrices(tmp_path)
    folder = tmp_path / 'balanced/S'
    destination = folder / 'S__c2_iced.cool'
    marker = tmp_path / 'logs/extract_balance/S.done'
    marker.parent.mkdir(parents=True)
    marker.touch()  # historical re-ICE checkpoint
    config = dict(normalization=dict(method='source_mcool_weights'), resolution=4000, chroms=['c2'])
    assert normalization_problems('S', tmp_path, config)
    copy_source_weights(uri, 'c2', raw, destination)
    finalize(uri, 'S', ['c2'], folder, marker)
    assert normalization_problems('S', tmp_path, config, deep=True) == []
    with h5py.File(destination, 'r+') as h:
        h['bins/weight'][0] = .5
    assert normalization_problems('S', tmp_path, config, deep=True)


def test_new_normalization_builds_its_own_repeatability_reference(tmp_path, monkeypatch):
    import yaml
    from cohort_runner import Controller
    from cohort_acceptance import check_reference
    run = tmp_path / 'run'
    root = tmp_path / 'new-results'
    (run / 'config').mkdir(parents=True)
    (run / 'pairs').mkdir()
    (run / 'manifest.tsv').write_text('sample_id\tcool_uri\nH1398\ta\nL134\tb\n')
    (run / 'config/base.yaml').write_text(yaml.safe_dump(dict(outdir=str(root), cohort_reference_mode='bootstrap_current', normalization=dict(method='source_mcool_weights'))))
    (run / 'pairs/pilot.yaml').write_text(yaml.safe_dump(dict(comparisons=[dict(name='H1398_vs_L134', sample_a='H1398', sample_b='L134')])))
    controller = Controller(run)
    calls = []
    def compute(*args, **kwargs):
        calls.append(args[0])
        folder = root / 'multiscale/r4000/H1398_vs_L134/is_change'
        folder.mkdir(parents=True)
        for suffix in ['_is_change_loci.tsv', '_is_change_loci_preliminary.tsv']:
            (folder / ('H1398_vs_L134' + suffix)).write_text('chrom\tIS\nc2\t0.25\n')
        (folder / 'H1398_vs_L134_is_change_masked.bed').write_text('c2\t0\t4000\n')
    monkeypatch.setattr(controller, 'snakemake', compute)
    controller.freeze_pilot_reference()
    controller.freeze_pilot_reference()
    assert calls == ['pilot-reference']
    check_reference(run, root)
