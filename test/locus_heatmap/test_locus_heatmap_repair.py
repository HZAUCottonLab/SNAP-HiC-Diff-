"""Exercise the actual shell driver and real Snakemake workers on tiny data."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pandas as pd
import pytest
import yaml

from test_locus_heatmap_isolation import _fixture, _fixture_provenance, _cluster_commands, REPO, COMPARISON


def driver_fixture(tmp_path, two_batches=False):
    root, cfg, loci, heatmaps = _fixture(tmp_path)
    config = yaml.safe_load(cfg.read_text())
    config['locus_heatmap'].update(formats=['png'], loci_per_batch=1)
    cfg.write_text(yaml.safe_dump(config))
    if two_batches:
        frame = pd.read_csv(loci, sep='\t')
        second = frame.iloc[0].copy()
        second['region_id'] = 2
        second['summit'] = second['point_bp'] = 12000
        pd.concat([frame, second.to_frame().T]).to_csv(loci, sep='\t', index=False)
        _fixture_provenance(root, cfg, loci)
    (root / 'Snakefile.locus_heatmap').symlink_to(REPO / 'Snakefile.locus_heatmap')
    cluster = _cluster_commands(root)
    binaries = root / 'driver-bin'
    binaries.mkdir()
    real_snake = shutil.which('snakemake')
    # Transport is local inside the allocated Donau node; production argument
    # construction, workflow, checkpoint and generated worker remain real.
    shim = binaries / 'snakemake'
    shim.write_text('#!' + sys.executable + '\n' + f'''import json, os, sys
from pathlib import Path
root = Path({str(root)!r})
args = sys.argv[1:]
with (root / 'driver_argv.jsonl').open('a') as handle:
    handle.write(json.dumps(args) + '\\n')
cluster = {cluster!r}
for key in ('--cluster-generic-submit-cmd', '--cluster-generic-status-cmd'):
    args[args.index(key) + 1] = cluster[cluster.index(key) + 1]
args[args.index('--latency-wait') + 1] = '2'
# Append optional flags before the target delimiter.
pos = args.index('--')
args[pos:pos] = ['--max-status-checks-per-second', '10', '--seconds-between-status-checks', '1']
os.execv({real_snake!r}, [{real_snake!r}, *args])
''')
    shim.chmod(0o755)
    driver = root / 'run-driver.dsub'
    text = (REPO / 'scripts/cluster/run_locus_heatmaps.dsub').read_text()
    text = text.replace('WORKDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"', f'WORKDIR="{root}"')
    text = text.replace('/share/home/xhhuang24/biosoft/miniconda3/bin', str(binaries))
    driver.write_text(text)
    prefix = next(parent / '.snakemake/conda' for parent in (REPO, *REPO.parents)
                  if (parent / '.snakemake/conda/59271960b794774df1c934b1e7affef8_/bin/python').is_file())
    env = {**os.environ, 'CONDA_PREFIX_DIR': str(prefix), 'CONDA_OFFLINE': 'true'}
    env.pop('DRY_RUN', None)
    def run(name, mode='repair'):
        result = subprocess.run(['bash', str(driver), COMPARISON, str(root / 'source'), str(root / 'output'),
                                 str(cfg), mode], cwd=root, env=env, text=True, capture_output=True, timeout=600)
        (root / f'driver-{name}.log').write_text(result.stdout + result.stderr)
        return result
    return root, cfg, loci, heatmaps, run


def stamps(paths):
    return {str(path): (path.stat().st_mtime_ns, path.read_bytes()) for path in paths}


def test_driver_repairs_only_owner_and_prunes_new_orphan_without_repaint(tmp_path):
    root, cfg, loci, figures, run = driver_fixture(tmp_path, two_batches=True)
    result = run('cold')
    assert result.returncode == 0, result.stdout + result.stderr
    manifests = sorted(figures.glob('batch_*.manifest.tsv'))
    assert len(manifests) == 2
    images = [Path(pd.read_csv(path, sep='\t').iloc[0]['png']) for path in manifests]
    before = stamps([*images, *manifests])
    images[0].unlink()
    # Prove audit exit 2 before handing this state to the driver's set -e path.
    sys.path.insert(0, str(REPO / 'scripts'))
    import audit_locus_heatmaps as auditor
    assert auditor.main(['--batches', str(figures / 'batches.tsv'), '--manifests', *map(str, manifests),
        '--config', str(figures / 'effective_config.json'), '--root', str(figures),
        '--report', str(figures / 'test-audit.json')]) == 2
    result = run('repair')
    assert result.returncode == 0, result.stdout + result.stderr
    assert stamps([images[1], manifests[1]]) == {str(p): before[str(p)] for p in (images[1], manifests[1])}
    assert images[0].stat().st_mtime_ns != before[str(images[0])][0]
    assert manifests[0].stat().st_mtime_ns != before[str(manifests[0])][0]
    assert json.loads((figures / 'audit_report.json').read_text())['complete'] is True
    force = [json.loads(line) for line in (root / 'driver_argv.jsonl').read_text().splitlines()
             if '--force' in json.loads(line)]
    assert any(argv[argv.index('--') + 1:] == [str(manifests[0])] for argv in force)
    assert not any('plot_locus_heatmap_batch' in argv or '--forceall' in argv for argv in force)
    unchanged = stamps([*images, *manifests])
    receipt = figures / 'audit_report.json'
    prior_receipt = receipt.stat().st_mtime_ns
    prior_prune = (figures / 'prune_report.tsv').stat().st_mtime_ns
    orphan = figures / 'new-orphan.png'
    orphan.write_bytes(b'orphan')
    result = run('unchanged')
    assert result.returncode == 0, result.stdout + result.stderr
    assert stamps([*images, *manifests]) == unchanged
    assert not orphan.exists()
    assert receipt.stat().st_mtime_ns != prior_receipt
    assert (figures / 'prune_report.tsv').stat().st_mtime_ns != prior_prune
    assert not list(figures.rglob('*.pdf')) and not (root / 'nan').exists()
    assert not (root / 'UPSTREAM_SENTINEL').exists()
    # A changed scan input must update current batch identity before audit.
    table = pd.read_csv(loci, sep='\t')
    table.loc[0, ['summit', 'point_bp']] = 12000
    table.to_csv(loci, sep='\t', index=False)
    _fixture_provenance(root, cfg, loci)
    result = run('source-update')
    assert result.returncode == 0, result.stdout + result.stderr
    assert pd.read_csv(figures / 'batches.tsv', sep='\t').iloc[0]['point_bp'] == 12000

    # A fatal audit and a script/report error stop before any force or prune.
    baseline = stamps([*images, *manifests, figures / 'prune_report.tsv'])
    prior_argv = len((root / 'driver_argv.jsonl').read_text().splitlines())
    external = root / 'outside.png'
    external.write_bytes(b'external')
    link = figures / 'orphan-link.png'
    link.symlink_to(external)
    result = run('fatal-audit')
    assert result.returncode != 0
    assert json.loads(receipt.read_text())['fatal_errors']
    assert stamps([*images, *manifests, figures / 'prune_report.tsv']) == baseline
    assert external.read_bytes() == b'external'
    link.unlink()
    receipt.unlink()
    receipt.mkdir()  # auditor exit 1: cannot atomically publish over a directory
    result = run('audit-error')
    assert result.returncode == 1, result.stdout + result.stderr
    assert stamps([*images, *manifests, figures / 'prune_report.tsv']) == baseline
    receipt.rmdir()
    attempts = [json.loads(line) for line in (root / 'driver_argv.jsonl').read_text().splitlines()[prior_argv:]]
    assert all('--force' not in argv for argv in attempts)

    # Delete the repaired PNG after its real worker succeeds. Re-audit must
    # fail after one repair, without a second repair or a prune invocation.
    submit = root / 'submit.py'
    submit.write_text(submit.read_text().replace(
        'print("fixture" + str(properties["jobid"]))',
        f'pathlib.Path({str(images[0])!r}).unlink(missing_ok=True)\nprint("fixture" + str(properties["jobid"]))'))
    images[0].unlink()
    prior_argv = len((root / 'driver_argv.jsonl').read_text().splitlines())
    result = run('still-incomplete')
    assert result.returncode == 2, result.stdout + result.stderr
    assert json.loads(receipt.read_text())['complete'] is False
    assert stamps([figures / 'prune_report.tsv']) == {str(figures / 'prune_report.tsv'): baseline[str(figures / 'prune_report.tsv')]}
    attempts = [json.loads(line) for line in (root / 'driver_argv.jsonl').read_text().splitlines()[prior_argv:]]
    forced = [argv for argv in attempts if '--force' in argv]
    assert len(forced) == 1
    assert forced[0][forced[0].index('--') + 1:] == [str(manifests[0])]


def test_failed_batch_has_diagnostic_no_done_and_never_prunes(tmp_path):
    root, cfg, _, figures, run = driver_fixture(tmp_path)
    # A malformed scientific matrix passes the file-existence DAG check but
    # raises inside assembly. The shell must propagate the worker failure.
    import scipy.sparse as sp
    sp.save_npz(root / 'source/oe/H1398/H1398__chr1_oe.npz', sp.csr_matrix((1, 1)))
    figures.mkdir(parents=True)
    orphan = figures / 'preserve-orphan.png'
    orphan.write_bytes(b'keep')
    result = run('failed')
    assert result.returncode != 0
    assert not (figures / 'batch_b0000.done').exists()
    assert not (figures / 'batch_b0000.manifest.tsv').exists()
    diagnostic = figures / 'batch_b0000.failed.tsv'
    assert diagnostic.is_file(), result.stdout + result.stderr
    assert pd.read_csv(diagnostic, sep='\t')['status'].tolist() == ['failed']
    assert orphan.read_bytes() == b'keep'
    assert not (figures / 'prune_report.tsv').exists()
    assert not (figures / 'audit_report.json').exists()


def test_driver_preview_has_no_outputs_or_imperative_calls(tmp_path):
    root, _, _, figures, run = driver_fixture(tmp_path)
    before = stamps(list((root / 'source').rglob('*.*')))
    result = run('preview', 'preview')
    assert result.returncode == 0, result.stdout + result.stderr
    assert not figures.exists()
    assert not (root / 'workers.jsonl').exists()
    assert stamps(list((root / 'source').rglob('*.*'))) == before
    assert len((root / 'driver_argv.jsonl').read_text().splitlines()) == 1
