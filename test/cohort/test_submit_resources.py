import os
from pathlib import Path
import subprocess
import pytest


@pytest.mark.parametrize('cohort', [False, True])
def test_real_submit_wrapper_reserves_cohort_memory(tmp_path, cohort):
    repo = Path(__file__).resolve().parents[2]
    binary = tmp_path / 'bin'; binary.mkdir()
    dsub = binary / 'dsub'
    dsub.write_text('#!/bin/bash\nprintf "%s\\n" "$@" > "$DSUB_CAPTURE"\nprintf "Submit job <42> successfully.\\n"\n')
    dsub.chmod(0o755)
    work = tmp_path / 'work/.snakemake/temporary'; work.mkdir(parents=True)
    job = work / 'job.sh'; job.write_text('#!/bin/bash\ntrue\n')
    capture = tmp_path / 'arguments'
    env = {**os.environ, 'PATH': str(binary) + ':' + os.environ['PATH'], 'DSUB_CAPTURE': str(capture)}
    env.pop('COHORT_RUN_DIR', None)
    if cohort:
        env['COHORT_RUN_DIR'] = str(tmp_path)
    result = subprocess.run(['bash', str(repo / 'config/dsub_submit.sh'), '4', 'compute_IS_chrom', str(job)],
                            env=env, text=True, capture_output=True, check=True)
    arguments = capture.read_text().splitlines()
    assert arguments[arguments.index('-R') + 1] == ('cpu=4,mem=16000MB' if cohort else 'cpu=4')
    assert result.stdout.strip() == '42'
