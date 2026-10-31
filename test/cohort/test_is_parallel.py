"""IS scheduling must expose every missing material to Snakemake together."""
from pathlib import Path
import sys
import pandas as pd
import pytest
import yaml
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))


def test_all_265_missing_materials_enter_one_parallel_dag(tmp_path, monkeypatch):
    from cohort_runner import Controller
    import cohort_repair
    (tmp_path / 'config').mkdir()
    config = dict(outdir='/unused', hictk=dict(threads=10))
    (tmp_path / 'config/base.yaml').write_text(yaml.safe_dump(config))
    missing = ['H1387'] + [f'N{i:03d}' for i in range(264)]
    ready = [f'R{i:03d}' for i in range(36)]
    pd.DataFrame(dict(sample_id=ready+missing, cool_uri=['unused']*301)).to_csv(tmp_path/'manifest.tsv',sep='\t',index=False)
    controller = Controller(tmp_path, dry=True)
    frame = pd.DataFrame(dict(sample_id=ready+missing,status=['ready']*36+['missing']*265))
    monkeypatch.setattr(controller, 'audit_samples', lambda *args, **kwargs: frame)
    monkeypatch.setattr(cohort_repair, 'is_repairs', lambda *args: [])
    calls = []
    monkeypatch.setattr(controller, 'snakemake', lambda label, phase, samples, pairs, **kw: calls.append(dict(samples=samples,phase=phase,**kw)))
    controller.is_phase()
    assert len(calls) == 1, 'No complete-material pilot may gate other missing materials'
    assert set(calls[0]['samples']) == set(missing)
    assert calls[0]['jobs'] == 64
    assert calls[0]['phase'] == 'is'
