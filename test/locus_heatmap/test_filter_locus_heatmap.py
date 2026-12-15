"""Rank-based plot selection must not change the scientific source tables."""
from pathlib import Path
import importlib
import json
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from test_scan_locus_heatmap import locus_row, write_loci
from test_locus_heatmap_config import base_config
from track_fixture import seed_tracks

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'scripts'))
from scan_locus_heatmap import load_primary, build_batches
from locus_heatmap_config import parse_locus_heatmap_settings
from locus_heatmap_tracks import track_source_paths


def select(frame, tracks, percent=20, **kwargs):
    return importlib.import_module('filter_locus_heatmap').filter_loci(
        frame, tracks, percent, **kwargs)


def primary(tmp_path, rows):
    return load_primary(write_loci(tmp_path/'original.tsv', rows))


def track(rows, deltas):
    return {'chr1': pd.DataFrame({'a': 1., 'b': np.array(deltas) + 1.},
                                index=[row['event_start'] for row in rows])}


def test_boundary_removal_precedes_ranking_and_both_signs_are_kept(tmp_path):
    rows = [locus_row(i) for i in range(6)]
    rows[0]['point_state'] = 'not_at_boundary'
    data = primary(tmp_path, rows)
    before = data.copy(deep=True)
    kept, excluded = select(data, track(rows, [999, -.1, .3, -.5, .7, -.9]))
    assert kept.region_id.tolist() == [102, 103, 104, 105]
    assert excluded.set_index('region_id').filter_reason.to_dict() == {
        100: 'no_boundary', 101: 'lowest_delta_is'}
    assert kept.filter_delta_is.tolist() == pytest.approx([.3, -.5, .7, -.9])
    pd.testing.assert_frame_equal(data, before)


def test_rank_cutoff_is_data_dependent_not_point_two(tmp_path):
    rows = [locus_row(i) for i in range(5)]
    data = primary(tmp_path, rows)
    kept, excluded = select(data, track(rows, [.01, .02, .03, .04, .05]))
    assert kept.region_id.tolist() == [101, 102, 103, 104]
    assert excluded.region_id.tolist() == [100]


def test_ranking_pools_chromosomes_but_separates_comparisons(tmp_path):
    rows = [locus_row(i, chrom='chr1' if i%2 else 'chr2') for i in range(10)]
    for row in rows[5:]: row['comparison'] = 'C__vs__D'
    data = primary(tmp_path, rows)
    tracks = {chrom: pd.DataFrame({'a': 0., 'b': [i+1 for i in range(10) if rows[i]['chrom']==chrom]},
              index=[rows[i]['event_start'] for i in range(10) if rows[i]['chrom']==chrom])
              for chrom in ['chr1','chr2']}
    kept, excluded = select(data, tracks)
    assert set(excluded.region_id) == {100,105}
    assert kept.groupby('comparison').size().tolist() == [4,4]


def test_ties_remove_exact_count_and_are_input_order_independent(tmp_path):
    rows = [locus_row(i) for i in range(10)]
    data = primary(tmp_path, rows)
    kept, excluded = select(data, track(rows, [1]*10))
    other, removed = select(data.sample(frac=1, random_state=5), track(rows, [1]*10))
    assert len(excluded) == 2 and len(kept) == 8
    assert kept.locus_id.tolist() == other.locus_id.tolist()
    assert excluded.locus_id.tolist() == removed.locus_id.tolist()


@pytest.mark.parametrize(('n','percent','removed'), [(4,20,0),(5,20,1),(100,29,29),(5,0,0),(5,100,5)])
def test_count_rounds_down_without_float_precision_loss(tmp_path,n,percent,removed):
    rows = [locus_row(i) for i in range(n)]
    kept, excluded = select(primary(tmp_path, rows), track(rows, range(n)), percent)
    assert len(excluded)==removed and len(kept)==n-removed


def test_summit_is_used_and_missing_summit_falls_back_to_event_start(tmp_path):
    rows = [locus_row(0), locus_row(1)]
    rows[0]['summit'] += 40000
    rows[1]['summit'] = np.nan
    data = primary(tmp_path, rows)
    starts = [rows[0]['event_start'],rows[0]['summit'],rows[1]['event_start']]
    tracks = {'chr1': pd.DataFrame({'a':[0.,2.,1.],'b':[99.,1.,1.5]},index=starts)}
    kept, excluded = select(data, tracks, 0)
    assert excluded.empty
    assert kept.filter_point_source.tolist() == ['summit','event_start']
    assert kept.filter_delta_is.tolist() == [-1.,.5]


@pytest.mark.parametrize('value', [np.nan,np.inf,-np.inf])
def test_unavailable_is_is_reported_and_excluded_before_ranking(tmp_path,value):
    rows=[locus_row(i) for i in range(6)]
    tracks=track(rows,[1,2,3,4,5,6]);tracks['chr1'].loc[rows[0]['event_start'],'a']=value
    kept,excluded=select(primary(tmp_path,rows),tracks)
    assert len(kept)==4
    assert excluded.set_index('region_id').filter_reason.to_dict()=={100:'missing_is',101:'lowest_delta_is'}


def test_no_nearest_bin_substitution(tmp_path):
    rows=[locus_row(0)]
    tracks={'chr1':pd.DataFrame({'a':[0.],'b':[1.]},index=[rows[0]['event_start']+4000])}
    kept,excluded=select(primary(tmp_path,rows),tracks)
    assert kept.empty and excluded.filter_reason.tolist()==['missing_is']


def test_all_boundary_states_other_than_none_survive_first_filter(tmp_path):
    states=['strengthened_in_B','weakened_in_B','lost_in_B','gained_in_B','shifted_in_B','boundary_in_both']
    rows=[{**locus_row(i),'point_state':s} for i,s in enumerate(states)]
    kept,excluded=select(primary(tmp_path,rows),track(rows,range(6)),0)
    assert set(kept.point_state)==set(states) and excluded.empty
    batches=build_batches(kept,tmp_path/'plots',('png','pdf'),50)
    assert set(batches.locus_id)==set(kept.loc[kept.point_state!='boundary_in_both','locus_id'])
    assert len(batches)==5


def test_empty_or_only_no_boundary_input_needs_no_is_data(tmp_path):
    rows=[{**locus_row(0),'point_state':'not_at_boundary'}]
    kept,excluded=select(primary(tmp_path,rows),{})
    assert kept.empty and excluded.filter_reason.tolist()==['no_boundary']
    kept,excluded=select(primary(tmp_path,[locus_row(0,tier='single_band_preliminary')]),{})
    assert kept.empty and excluded.empty


@pytest.mark.parametrize('bad', [-1,101,True,'20%',np.nan,np.inf])
def test_invalid_percent_is_rejected(bad):
    cfg=base_config();cfg['locus_heatmap']['drop_lowest_delta_is_percent']=bad
    with pytest.raises(ValueError,match='drop_lowest_delta_is_percent'):
        parse_locus_heatmap_settings(cfg,4000)


def test_percent_default_and_nested_cli_override_are_preserved():
    from locus_heatmap_workflow import normalize_heatmap_cli
    cfg=base_config()
    assert parse_locus_heatmap_settings(cfg,4000).drop_lowest_delta_is_percent==20
    result=normalize_heatmap_cli(cfg,{'locus_heatmap':{'drop_lowest_delta_is_percent':'35'}})
    assert parse_locus_heatmap_settings(result,4000).drop_lowest_delta_is_percent==35


def test_cli_uses_effective_track_scale_and_preserves_original_locus_ids(tmp_path):
    source=tmp_path/'source';seed_tracks(source,samples=('A','B'),size=1040000)
    rows=[locus_row(i) for i in range(6)];rows[0]['point_state']='not_at_boundary'
    data=primary(tmp_path,rows); original=(tmp_path/'original.tsv').read_bytes()
    for sample in ('A','B'):
        folder=source/'cworld_insulation'/sample
        (folder/'64k.bg').write_text(''.join(f"chr1\t{row['event_start']}\t{row['event_start']+4000}\t{0 if sample=='A' else i/100}\n" for i,row in enumerate(rows)))
        manifest=folder/f'{sample}__chr1.is_manifest.tsv';manifest.write_text(manifest.read_text()+'64000\t64k.bg\n')
    cfg=base_config();cfg['locus_heatmap']['is_window_bp']=64000
    cfg.update(comparison='A__vs__B',sample_a='A',sample_b='B',
               track_source_paths=track_source_paths(source,'A','B',['chr1'],64000))
    config=tmp_path/'effective.json';config.write_text(json.dumps(cfg))
    out=tmp_path/'out';out.mkdir()
    result=subprocess.run([sys.executable,str(REPO/'scripts/filter_locus_heatmap.py'),
        '--annotated',str(tmp_path/'original.tsv'),'--config',str(config),
        '--retained',str(out/'filtered.tsv'),'--excluded',str(out/'excluded.tsv'),
        '--summary',str(out/'summary.json')],capture_output=True,text=True)
    assert result.returncode==0,result.stdout+result.stderr
    kept=pd.read_csv(out/'filtered.tsv',sep='\t');excluded=pd.read_csv(out/'excluded.tsv',sep='\t')
    assert kept.region_id.tolist()==[102,103,104,105]
    assert kept.locus_id.tolist()==data.loc[data.region_id.isin([102,103,104,105]),'locus_id'].tolist()
    assert excluded.filter_reason.tolist()==['no_boundary','lowest_delta_is']
    assert (tmp_path/'original.tsv').read_bytes()==original
    summary=json.loads((out/'summary.json').read_text())
    assert summary['is_window_bp']==64000 and summary['retained']==4
    check = [sys.executable, str(REPO/'scripts/filter_locus_heatmap.py'),
             '--annotated', str(tmp_path/'original.tsv'), '--config', str(config),
             '--summary', str(out/'summary.json'), '--check-inputs']
    checked = subprocess.run(check, capture_output=True, text=True)
    assert checked.returncode == 0, checked.stderr
    changed = source/'cworld_insulation/B/64k.bg'
    stamp = changed.stat()
    changed.write_text(changed.read_text().replace('\t0.05\n', '\t10.0\n'))
    import os
    os.utime(changed, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
    checked = subprocess.run(check, capture_output=True, text=True)
    assert checked.returncode == 2, checked.stdout + checked.stderr
