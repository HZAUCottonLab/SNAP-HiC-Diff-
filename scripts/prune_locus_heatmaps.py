#!/usr/bin/env python3
"""Reconcile regular image files only after a fresh, independent audit."""
import argparse
from pathlib import Path
import stat
import sys

import pandas as pd

from audit_locus_heatmaps import audit
from locus_heatmap_common import STATUSES, plain_output_path, reject_output_symlinks, write_atomic

REPORT_COLUMNS = ('path', 'action', 'reason')
REFUSAL_REASON = ('no manifest declares any figure; refusing to delete (an empty declared '
    'set means the scan found no loci, not that every figure is orphaned)')


def declared_paths(manifests, root):
    declared = set()
    for path in manifests:
        table = pd.read_csv(path, sep='\t', keep_default_na=False)
        if 'status' in table and not table['status'].isin(set(STATUSES) - {'failed'}).all():
            raise ValueError(f'failed or unknown manifest status: {path}')
        for column in ('png', 'pdf'):
            if column not in table:
                continue
            for value in table[column]:
                if str(value).strip():
                    image = plain_output_path(str(value).strip(), root)
                    if image.suffix.lower() != '.' + column:
                        raise ValueError(f'invalid declared output path: {image}')
                    if not image.is_file() or image.stat().st_size == 0:
                        raise ValueError(f'missing or empty declared image: {image}')
                    declared.add(str(image))
    return declared


def candidate_figures(root):
    root = Path(root)
    reject_output_symlinks(root)
    return sorted(path for path in root.rglob('*')
        if path.is_file() and path.suffix.lower() in ('.png', '.pdf'))


def plan(root, manifests, batches=None, effective_config=None):
    """Plan with lexical entry paths; production supplies the expected scan/config."""
    root = Path(root).absolute()
    reject_output_symlinks(root)
    if batches is not None or effective_config is not None:
        if batches is None or effective_config is None:
            raise ValueError('pruning requires both batches and effective configuration')
        receipt = audit(batches, manifests, effective_config, root)
        if not receipt['complete']:
            raise ValueError(f'refusing to prune incomplete heatmaps: {receipt}')
    declared = declared_paths(manifests, root)
    candidates = candidate_figures(root)
    if not declared and candidates:
        return pd.DataFrame([{'path': str(path), 'action': 'refused', 'reason': REFUSAL_REASON}
            for path in candidates], columns=REPORT_COLUMNS)
    return pd.DataFrame([{'path': str(path), 'action': 'keep' if str(path) in declared else 'delete',
        'reason': 'declared' if str(path) in declared else 'orphan'} for path in candidates], columns=REPORT_COLUMNS)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True)
    parser.add_argument('--manifests', nargs='*', default=[])
    parser.add_argument('--batches', required=True)
    parser.add_argument('--config', required=True)
    parser.add_argument('--report', required=True)
    parser.add_argument('--dry-run', action='store_true')
    args = parser.parse_args(argv)
    report = plan(args.root, args.manifests, args.batches, args.config)
    if not args.dry_run:
        for row in report.loc[report['action'] == 'delete'].itertuples(index=False):
            path = plain_output_path(row.path, args.root)
            if not stat.S_ISREG(path.lstat().st_mode):
                raise ValueError(f'refusing to unlink non-regular image: {path}')
            path.unlink()
    write_atomic(report, Path(args.report), REPORT_COLUMNS)
    removed = int((report['action'] == 'delete').sum())
    refused = int((report['action'] == 'refused').sum())
    print(f'prune: kept={len(report) - removed - refused} removed={removed} refused={refused}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
