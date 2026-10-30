#!/usr/bin/env python3
"""Read-only audit of expected heatmap artifacts and their scientific bindings."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import sys

import pandas as pd

from locus_heatmap_common import (BATCH_COLUMNS, MANIFEST_COLUMNS, STATUSES, output_paths,
    plain_output_path, reject_output_symlinks)
from locus_heatmap_config import parse_locus_heatmap_settings
from verify_locus_heatmap_provenance import validate_report, source_paths, sha256
from locus_heatmap_tracks import track_inputs_sha256, track_source_paths
from filter_locus_heatmap import selection_is_current


def _table(path, columns):
    table = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
    missing = set(columns) - set(table.columns)
    if missing:
        raise ValueError(f'{path}: missing columns {sorted(missing)}')
    return table


def audit(batches, manifests, effective_config, root):
    """Return completeness and exact repair batches; never modify images."""
    report = dict(complete=False, repairable=False, fatal_errors=[], missing_batch_ids=[],
        failed_locus_ids=[], missing_paths=[], unexpected_locus_ids=[], invalid_paths=[], status_counts={})
    fatal = report['fatal_errors']
    missing_batches, failed, missing_paths, unexpected, invalid = set(), set(), set(), set(), set()
    counts = Counter()
    root = Path(root).absolute()
    try:
        reject_output_symlinks(root)
        config = json.loads(Path(effective_config).read_text())
        settings = parse_locus_heatmap_settings(config, int(config['resolution']))
        validate_report(config['provenance_report'], config['comparison'], config['sample_a'], config['sample_b'],
            config['boundaries_a'], config['boundaries_b'], effective_config,
            source_paths(config['source_outdir'], config['comparison'], config['resolution']))
        current_tracks = track_source_paths(config['source_outdir'], config['sample_a'], config['sample_b'],
                                           config['chroms'], settings.is_window_bp)
        if current_tracks != config['track_source_paths']:
            raise ValueError('track sources differ from effective configuration; refresh snapshot')
        selection = root / 'locus_filter_summary.json'
        if selection.exists() and not selection_is_current(selection, config,
                source_paths(config['source_outdir'], config['comparison'], config['resolution'])['primary']):
            raise ValueError('selection inputs changed; refresh filter and scan before plotting or pruning')
        hashes = {'config_sha256': sha256(effective_config),
            'track_inputs_sha256': track_inputs_sha256(current_tracks),
            'layout_version': settings.layout_version,
            'boundaries_a_sha256': sha256(config['boundaries_a']),
            'boundaries_b_sha256': sha256(config['boundaries_b']),
            'provenance_sha256': sha256(config['provenance_report'])}
        expected = _table(batches, BATCH_COLUMNS)
        if expected['locus_id'].eq('').any() or expected['locus_id'].duplicated().any():
            raise ValueError('batches contain blank or duplicate locus_id')
        if not expected['comparison'].eq(config['comparison']).all():
            raise ValueError('batches comparison does not match configuration')
        if not expected['batch_id'].str.fullmatch(r'b[0-9]{4,}').all():
            raise ValueError('invalid batch_id in batches')
        destinations = set()
        for locus in expected.to_dict('records'):
            try:
                paths = output_paths(locus, settings.formats, root)
            except ValueError:
                invalid.update(str(locus.get(fmt, '')) for fmt in settings.formats)
                raise
            for fmt in ('png', 'pdf'):
                if fmt not in settings.formats and locus[fmt]:
                    raise ValueError(f'unrequested {fmt} output path in batches')
            for path in paths.values():
                canonical = str(plain_output_path(path, root))
                if canonical in destinations:
                    raise ValueError(f'duplicate output path in batches: {path}')
                destinations.add(canonical)
    except (OSError, ValueError, KeyError, TypeError) as error:
        fatal.append(f'{type(error).__name__}: {error}')
        report['invalid_paths'] = sorted(invalid)
        return report

    expected_ids = set(expected['batch_id'])
    supplied = {}
    for value in manifests:
        path = Path(value)
        match = re.fullmatch(r'batch_(b[0-9]{4,})\.manifest\.tsv', path.name)
        if not match or match[1] not in expected_ids:
            fatal.append(f'unexpected manifest: {path}')
            continue
        batch_id = match[1]
        try:
            canonical = plain_output_path(path, root)
            if canonical != root / f'batch_{batch_id}.manifest.tsv':
                raise ValueError(f'manifest path does not match batch: {path}')
            if batch_id in supplied:
                raise ValueError(f'duplicate manifest: {path}')
            supplied[batch_id] = canonical
        except ValueError as error:
            fatal.append(str(error))
    for batch_id, group in expected.groupby('batch_id', sort=True):
        path = supplied.get(batch_id)
        if path is None or not path.is_file():
            missing_batches.add(batch_id)
            continue
        try:
            actual = _table(path, MANIFEST_COLUMNS)
        except (OSError, ValueError) as error:
            missing_batches.add(batch_id)
            continue
        expected_loci = set(group['locus_id'])
        actual_loci = set(actual['locus_id'])
        unexpected.update(actual_loci - expected_loci)
        if actual_loci != expected_loci or actual['locus_id'].duplicated().any() or not actual['batch_id'].eq(batch_id).all():
            missing_batches.add(batch_id)
        for row in actual.to_dict('records'):
            counts[row['status']] += 1
            if row['status'] not in STATUSES or row['status'] == 'failed':
                failed.add(row['locus_id'])
                missing_batches.add(batch_id)
            try:
                paths = output_paths(row, settings.formats, root)
                for fmt in ('png', 'pdf'):
                    if fmt not in settings.formats and row[fmt]:
                        raise ValueError(f'unrequested {fmt} output path: {row[fmt]}')
            except ValueError as error:
                fatal.append(str(error))
                invalid.update(str(row.get(fmt, '')) for fmt in settings.formats)
                continue
            if row['locus_id'] not in expected_loci:
                continue
            locus = group.loc[group['locus_id'] == row['locus_id']].iloc[0]
            if any(row[key] != locus[key] for key in ('comparison', 'region_id', 'chrom', 'event_start', 'event_end')):
                missing_batches.add(batch_id)
            for fmt, value in paths.items():
                image = plain_output_path(value, root)
                if image != plain_output_path(locus[fmt], root):
                    fatal.append(f'manifest output path differs from batches: {value}')
                    invalid.add(value)
                    continue
                valid = image.is_file() and image.stat().st_size > 0
                if valid:
                    with image.open('rb') as handle:
                        header = handle.read(8)
                    valid = header == b'\x89PNG\r\n\x1a\n' if fmt == 'png' else header.startswith(b'%PDF-')
                if not valid:
                    missing_paths.add(str(image))
                    missing_batches.add(batch_id)
            if any(row[key] != value for key, value in hashes.items()):
                missing_batches.add(batch_id)
    report.update(missing_batch_ids=sorted(missing_batches), failed_locus_ids=sorted(failed),
        missing_paths=sorted(missing_paths), unexpected_locus_ids=sorted(unexpected),
        invalid_paths=sorted(invalid), status_counts=dict(sorted(counts.items())))
    report['complete'] = not fatal and not missing_batches
    report['repairable'] = not fatal and bool(missing_batches)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--batches', required=True)
    parser.add_argument('--manifests', nargs='*', default=[])
    parser.add_argument('--config', required=True)
    parser.add_argument('--root', required=True)
    parser.add_argument('--report', required=True)
    args = parser.parse_args(argv)
    try:
        report = audit(args.batches, args.manifests, args.config, args.root)
        # Every invocation gets a fresh receipt, including an unchanged audit.
        path = Path(args.report)
        temporary = path.with_name('.' + path.name + '.tmp')
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary.write_text(json.dumps(report, sort_keys=True, indent=2) + '\n')
        temporary.replace(path)
        print(json.dumps(report, sort_keys=True))
        return 0 if report['complete'] else 2
    except Exception as error:
        print(f'audit error: {type(error).__name__}: {error}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    sys.exit(main())
