"""Audited legacy recovery must prove support and preserve cohort identity."""
import json
from pathlib import Path
import sys

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))


def legacy_fixture(tmp_path, problem=None):
    raw = tmp_path / 'old' / 'log2'
    raw.mkdir(parents=True)
    stem = 'L0__identity'
    bins = pd.DataFrame(dict(chrom=['chr1'] * 256, start=np.arange(256) * 4096,
                             end=(np.arange(256)+1)*4096))
    ii, jj = np.triu_indices(256, 2)
    keep = ((ii < 224) & (jj < 224)) | ((ii >= 32) & (jj >= 32))
    ii, jj = ii[keep], jj[keep]
    if problem == 'ambiguous':
        ii, jj = ii[1:], jj[1:]
    rows = []
    meta = dict(chrom='chr1', start=2000000, genomic_start=2000000, length=1048576,
                bin_size=4096, target='HFF', value_type='log2_oe', perturbation='identity',
                pseudo_coord=True, frame_start=0, edits=[])
    index_meta = dict(locus_id='L0', perturbation='identity', chrom='chr1', edits=[],
                      length=1048576, bin_size=4096, genomic_start=2000000,
                      genomic_offset=0, n_frac=0.125)
    for arm in ['ctrl', 'pert']:
        path = raw / f'{stem}.{arm}.cool'
        cooler.create_cooler(str(path), bins, pd.DataFrame(dict(bin1_id=ii, bin2_id=jj,
                                                              count=np.full(len(ii), .2))),
                             dtypes={'count':'float64'})
        with h5py.File(path, 'r+') as h:
            h.attrs['value_type'] = 'log2_oe'
            h.attrs['genomic_offset'] = 0
        meta[f'{arm}_cool'] = str(path)
        sid = f'{stem}__{arm}'
        index_meta[f'sample_id_{arm}'] = sid
        rows.append(dict(locus_id='L0', perturbation='identity', arm=arm,
                         sample_id=sid, cool_uri=str(raw.parent / f'{sid}.cool'), n_frac=.125))
    if problem == 'geometry':
        meta['length'] = 1000000
    if problem == 'provenance':
        index_meta['edits'] = [{'type':'invented'}]
    (raw / f'{stem}.json').write_text(json.dumps(meta))
    (raw / f'{stem}.index.json').write_text(json.dumps(index_meta))
    index = raw.parent / 'index.tsv'
    pd.DataFrame(rows).to_csv(index, sep='\t', index=False)
    return raw, index


def test_recovery_provenance_and_new_reference(tmp_path):
    from recover_predictions import recover_cohort
    from write_cool import read_log2_cool
    raw, index = legacy_fixture(tmp_path)
    before = {p.name:p.read_bytes() for p in raw.iterdir()}
    out = tmp_path / 'support_v2'
    receipt = recover_cohort(index, raw, out)
    assert receipt['status'] == 'recovered'
    assert receipt['n_samples'] == 2
    assert receipt['samples'][0]['ambiguous_offband_pixels'] == 0
    assert receipt['samples'][0]['source_sha256']
    assert receipt['samples'][0]['support_sha256']
    assert receipt['samples'][0]['counts_sha256']
    mat = read_log2_cool(out / 'log2' / 'L0__identity.ctrl.cool')
    assert np.isnan(mat[0,255]) and mat[0,2] == .2
    counts = cooler.Cooler(str(out / 'L0__identity__ctrl.cool')).matrix(balance=False)[:]
    assert counts[0,255] == 0 and counts[0,2] > 0
    new_index = pd.read_csv(out / 'index.tsv', sep='\t')
    assert list(new_index.sample_id) == ['L0__identity__ctrl', 'L0__identity__pert']
    assert new_index.n_frac.eq(.125).all()
    assert before == {p.name:p.read_bytes() for p in raw.iterdir()}
    with pytest.raises((ValueError, FileExistsError), match='(?i)exist|empty'):
        recover_cohort(index, raw, out)


@pytest.mark.parametrize('problem', ['ambiguous', 'geometry', 'provenance'])
def test_recovery_refuses_unproved_inputs(tmp_path, problem):
    from recover_predictions import recover_cohort
    raw, index = legacy_fixture(tmp_path, problem)
    out = tmp_path / 'support_v2'
    with pytest.raises(ValueError, match='(?i)ambig|geometry|provenance'):
        recover_cohort(index, raw, out)
    assert not list(out.rglob('*.cool'))


def test_interrupted_generation_receipt_is_not_success(tmp_path, monkeypatch):
    import recover_predictions as recovery
    raw, index = legacy_fixture(tmp_path)
    out = tmp_path / 'support_v2'
    def fail(*args, **kwargs):
        raise RuntimeError('deliberate interrupted generation')
    monkeypatch.setattr(recovery, 'write_counts_cool', fail)
    with pytest.raises(RuntimeError, match='interrupted'):
        recovery.recover_cohort(index, raw, out)
    receipt = json.loads((out / 'recovery_receipt.json').read_text())
    assert receipt['status'] == 'generating'
    assert not (out / 'index.tsv').exists()


def test_audit_only_generates_no_scientific_files(tmp_path):
    from recover_predictions import recover_cohort
    raw, index = legacy_fixture(tmp_path)
    out = tmp_path / 'audit'
    receipt = recover_cohort(index, raw, out, audit_only=True)
    assert receipt['status'] == 'audit_pass'
    assert [p.name for p in out.iterdir()] == ['recovery_receipt.json']
