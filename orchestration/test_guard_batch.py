"""A watcher scan must not commit one network-filesystem transaction per job."""
from contextlib import closing, contextmanager
import importlib.util
import json
import os
from pathlib import Path
import sys
from unittest.mock import patch

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import guard as candidate


def load_reference():
    path = Path('/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.worktrees/cohort301-parallel-is/orchestration/guard.py')
    spec = importlib.util.spec_from_file_location('_guard_sequential_reference', path)
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


def seed(module, root, n=500):
    module.initialize(root, {'active_limit':1600, 'max_attempts':3,
                             'minimum_run_seconds':20, 'idle_seconds':10})
    script = root/'worker.sh'; script.write_text('# properties = '+json.dumps({'input':[], 'params':{}, 'output':[], 'log':[]})+'\nexit 0\n')
    rows = [(str(i), str(i), f'key-{i}', 'worker', 1, str(script),
             json.dumps({'input':[], 'params':{}, 'output':[], 'log':[]}), str(root),
             'PENDING', 1, 1., 1., 0., '[]', '[]') for i in range(n)]
    with module.transaction(root) as db:
        db.executemany('INSERT INTO jobs(id,current_id,output_key,rule,cpu,script,props,cwd,state,attempt,created,last_activity,cpu_ticks,progress,excluded) VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)', rows)


def detail(identity, state='RUNNING', ticks=10):
    return {'jobId':str(identity), 'state':state, 'startTime':'2000-01-01T00:00:00Z',
            'execNodes':'agent-ARM-08',
            'resGroups':[{'nodeResUsages':[{'userCpuTime':ticks, 'systemCpuTime':0}]}]}


def test_one_scan_batches_hundreds_of_normal_updates(tmp_path):
    module = load_reference() if os.environ.get('GUARD_BATCH_BASELINE')=='1' else candidate
    seed(module, tmp_path)
    original, commits = module.transaction, []
    @contextmanager
    def counted(root):
        commits.append(1)
        with original(root) as db:
            yield db
    def query(arguments):
        return [detail(i, 'SUCCEEDED' if int(i)%10==0 else 'RUNNING') for i in arguments[1:]]
    with patch.object(module, 'transaction', counted), patch.object(module, 'scheduler_rows', side_effect=query):
        module.watch_once(tmp_path)
    assert len(commits)<=2, f'Watcher committed {len(commits)} separate transactions for 500 normal jobs'
    with closing(module.connect(tmp_path)) as db:
        assert db.execute("SELECT count(*) FROM jobs WHERE state='SUCCEEDED'").fetchone()[0]==50
        assert db.execute("SELECT count(*) FROM jobs WHERE state='RUNNING'").fetchone()[0]==450


def run_mixed(module, root):
    seed(module, root, 10)
    with module.transaction(root) as db:
        db.execute("UPDATE jobs SET state='RUNNING' WHERE id='2'")
        db.execute("UPDATE jobs SET state='TERMINATING',termination_requested=1 WHERE id IN ('3','4')")
        db.execute("UPDATE jobs SET cancel_requested=1 WHERE id='4'")
        db.execute("UPDATE jobs SET attempt=3 WHERE id='6'")
    details = {str(i):detail(i) for i in range(10) if i!=9}
    details['0']=detail(0,'SUCCEEDED');details['1']=detail(1,'PENDING',0)
    details['2']=detail(2,'RUNNING',0);details['3']=detail(3,'RUNNING',0)
    details['4']=detail(4,'SUCCEEDED');details['5']=detail(5,'FAILED')
    details['6']=detail(6,'FAILED')
    launched, killed = [], []
    def launch(*args):
        job='9000'; launched.append(job)
        (root/'submission_unresolved.json').write_text('{}')
        return job, ['dsub', job]
    def pin(*args):
        return 1, root/'worker.sh', {'input':[], 'params':{}, 'output':[], 'log':[]}
    def query(arguments):
        return [details[i] for i in arguments[1:] if i in details]
    with patch.object(module, 'scheduler_rows', side_effect=query), patch.object(module, 'launch', side_effect=launch), patch.object(module, 'pin_worker', side_effect=pin), patch.object(module, 'terminate', side_effect=lambda *a,**k:killed.append((a,k))), patch.object(module.time, 'time', return_value=2000000000.):
        module.watch_once(root)
    with closing(module.connect(root)) as db:
        rows=[dict(r) for r in db.execute('SELECT id,current_id,state,attempt,cpu,cancel_requested,reason,excluded FROM jobs ORDER BY id')]
        events=[(r['job_id'],r['event']) for r in db.execute('SELECT * FROM events ORDER BY sequence')]
    return rows, sorted(events), launched, killed


def test_batched_and_sequential_state_machines_match(tmp_path):
    expected=run_mixed(load_reference(), tmp_path/'old')
    actual=run_mixed(candidate, tmp_path/'new')
    assert actual==expected
