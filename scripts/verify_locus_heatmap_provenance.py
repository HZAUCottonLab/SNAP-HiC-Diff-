#!/usr/bin/env python3
"""Recover unified boundaries and verify compatibility with published annotations.

Recovery establishes a new source baseline, not historical byte identity. Only
small direct tables are rehashed by rendering; mcool hashes are recorded once.

Point-map distance semantics v2 default to signed nearest edge (inside zero,
before point-start, after point-end; the right endpoint is outside at zero).
Explicit legacy_min_endpoint replay reproduces the v1 historical metadata bug
only for comparison. It never changes classification or the immutable source;
a separate corrected map records the current producer's geometry-based values.
"""
import argparse
from collections import Counter
from decimal import Decimal, InvalidOperation
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import pandas as pd

from boundary_strength_state import (BOUNDARY_STATE_COLUMNS, BoundaryStrengthSettings,
                                     classify_state, parse_boundary_strength)
from is_boundary_io import (UNIFIED_BOUNDARY_COLUMNS, BOUNDARY_EVENT_COLUMNS,
                            atomic_write_tsv, read_multires_boundaries,
                            read_unified_boundaries)
from code_provenance import git_state
from is_boundary_point_state import (POINT_STATE_COLUMNS, POINT_BOUNDARY_COLUMNS,
                                     BoundaryIndex, attach_point_state)
from locus_heatmap_workflow import heatmap_context, mcool_manifest_path
from unify_tad_boundaries import (_settings, _mcool_metadata, _sort_for_chromosomes,
                                  _attach_eligibility, _read_bad_regions)
from is_boundary_unification import unify_boundaries

SCHEMA_VERSION = 2
REPO = Path(__file__).resolve().parents[1]
STATE_KEYS = ('comparison', 'region_id', 'event_start', 'event_end', 'discovery_mode')
# The producer's coarse point-map key repeats for distinct preliminary loci.
# Add the identity fields used by plot_is_change_loci.locus_manifest_id.
ANNOTATION_KEYS = (*STATE_KEYS, 'chrom', 'summit', 'is_change_type', 'rank_within_region')
BOOL_COLUMNS = {'inside', 'point_at_boundary_a', 'point_at_boundary_b'}
INT_COLUMNS = {'event_start', 'event_end', 'point_bp', 'point_n_boundaries_a',
               'point_n_boundaries_b', 'point_edge_distance_a', 'point_edge_distance_b',
               'point_shift_partner', 'locus_summit', 'start', 'end', 'center_bp',
               'center_offset_bp', 'edge_distance_bp', 'n_supporting_resolutions', 'summit', 'rank_within_region'}
DIFF_COLUMNS = ('check', 'key', 'column', 'expected', 'actual')
CODE_FILES = ('verify_locus_heatmap_provenance.py', 'unify_tad_boundaries.py',
              'is_boundary_unification.py', 'is_boundary_point_state.py',
              'is_boundary_io.py', 'is_boundary_config.py', 'locus_heatmap_workflow.py',
              'cworld_is_config.py', 'tad_config.py', 'tad_d_config.py',
              'boundary_strength_state.py', 'call_is_change_loci.py')


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def _json_hash(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def code_metadata(snapshot=None):
    """Validate a submission-time snapshot when the offline worker has no Git."""
    hashes = {f'scripts/{name}': sha256(REPO / 'scripts' / name) for name in CODE_FILES}
    if snapshot:
        snapshot = Path(snapshot)
        expected = dict((line.split(maxsplit=1)[1].strip(), line.split(maxsplit=1)[0])
                        for line in (snapshot / 'code_hashes.sha256').read_text().splitlines())
        if hashes != expected:
            raise ValueError('submission code snapshot does not match running source')
        commit = (snapshot / 'code_commit.txt').read_text().strip()
        diff_hash = sha256(snapshot / 'dirty.diff')
    else:
        try:
            commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=REPO, text=True).strip()
            diff_hash = hashlib.sha256(subprocess.check_output(['git', 'diff', 'HEAD'], cwd=REPO)).hexdigest()
        except OSError as error:
            # No git here. Only a state recorded as clean has a known diff: the empty one.
            state = git_state(REPO)
            if state['uncommitted_changes'] is not False:
                raise ValueError('git is not available and SNAP_CODE_PROVENANCE names no clean commit') from error
            commit, diff_hash = state['commit'], hashlib.sha256(b'').hexdigest()
    if len(commit) != 40 or any(character not in '0123456789abcdef' for character in commit):
        raise ValueError('invalid code commit')
    return {'code_commit': commit, 'dirty_diff_sha256': diff_hash, 'code_hashes': hashes}


def _write_report(path, report):
    """Keep each recovery stage inspectable without publishing partial JSON."""
    descriptor, temporary = tempfile.mkstemp(prefix=path.name + '.', dir=path.parent)
    try:
        with open(descriptor, 'w') as handle:
            json.dump(report, handle, indent=2, sort_keys=True)
            handle.write('\n')
        Path(temporary).replace(path)
    finally:
        Path(temporary).unlink(missing_ok=True)


def _table(path, columns, keys=()):
    frame = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
    missing = set(columns) - set(frame.columns)
    if missing:
        raise ValueError(f'{path}: missing columns {sorted(missing)}')
    if keys and (frame[list(keys)].eq('').any(axis=None) or frame.duplicated(list(keys)).any()):
        raise ValueError(f'{path}: blank or duplicate keys {keys}')
    return frame


def _normal(value, column):
    if value is None or pd.isna(value) or str(value).strip() == '':
        return ''
    if column in BOOL_COLUMNS:
        token = str(value).strip().lower()
        if token not in ('true', 'false', '1', '0'):
            raise ValueError(f'invalid boolean {column}={value!r}')
        return 'true' if token in ('true', '1') else 'false'
    if column in INT_COLUMNS:
        try:
            number = Decimal(str(value))
            if not number.is_finite() or number != number.to_integral_value():
                raise ValueError(f'nonintegral {column}={value!r}')
            return str(int(number))
        except InvalidOperation as error:
            raise ValueError(f'invalid integer {column}={value!r}') from error
    return str(value)


def compare_frames(expected, actual, columns, keys, check):
    """Compare all fields using sorted multisets, preserving duplicate maps."""
    def records(frame):
        return [tuple(_normal(row[col], col) for col in columns)
                for row in frame.to_dict('records')]
    e, a = records(expected), records(actual)
    positions = [list(columns).index(key) for key in keys]
    def grouped(rows):
        groups = {}
        for row in rows:
            groups.setdefault(tuple(row[i] for i in positions), []).append(row)
        return {key: sorted(values) for key, values in groups.items()}
    eg, ag = grouped(e), grouped(a)
    diffs = []
    for key in sorted(set(eg) | set(ag)):
        left, right = eg.get(key, []), ag.get(key, [])
        if len(left) != len(right):
            diffs.append((check, repr(key), 'multiplicity', str(len(left)), str(len(right))))
        for index in range(min(len(left), len(right))):
            for column, old, new in zip(columns, left[index], right[index]):
                if old != new:
                    diffs.append((check, repr((*key, index)), column, old, new))
    return diffs


def event_differences(events, boundaries, comparison, samples):
    diffs = []
    indexed = {side: frame.set_index('unified_boundary_id') for side, frame in boundaries.items()}
    for row in events.to_dict('records'):
        key = row['boundary_event_id']
        spans = []
        def difference(column, expected, actual):
            diffs.append(('events', key, column, str(expected), str(actual)))
        if row['comparison'] != comparison:
            difference('comparison', comparison, row['comparison'])
        for side, sample in zip(('a', 'b'), samples):
            if row[f'sample_{side}'] != sample:
                difference(f'sample_{side}', sample, row[f'sample_{side}'])
            ids = row[f'boundary_{side}_id'].split(',') if row[f'boundary_{side}_id'] else []
            table = indexed[side]
            if len(set(ids)) != len(ids):
                difference(f'boundary_{side}_id', 'unique members', ids)
            members = []
            for identifier in ids:
                if identifier not in table.index:
                    difference(f'boundary_{side}_id', 'existing sample-scoped ID', identifier)
                    continue
                member = table.loc[identifier]
                if member['chrom'] != row['chrom']:
                    difference(f'{side}_chrom', row['chrom'], member['chrom'])
                members.append((int(member['start']), int(member['end'])))
            expected = (min(x[0] for x in members), max(x[1] for x in members)) if members else ('', '')
            for column, value in zip((f'{side}_start', f'{side}_end'), expected):
                actual = _normal(row[column], 'start')
                if str(value) != actual:
                    difference(column, value, actual)
            spans.extend(members)
        expected = (min(x[0] for x in spans), max(x[1] for x in spans)) if spans else ('', '')
        for column, value in zip(('event_span_start', 'event_span_end'), expected):
            actual = _normal(row[column], 'start')
            if str(value) != actual:
                difference(column, value, actual)
    return diffs


def resolve_mcool(config, sample, resolution, repo_root=None, manifest_path=None):
    repo_root = Path(repo_root) if repo_root is not None else REPO
    manifest = Path(manifest_path) if manifest_path else mcool_manifest_path(config, repo_root)
    frame = _table(manifest, ('sample_id', 'cool_uri'))
    rows = frame.loc[frame['sample_id'].eq(sample)]
    if len(rows) != 1:
        raise ValueError(f'manifest must contain exactly one row for {sample}')
    parts = rows.iloc[0]['cool_uri'].split('::')
    if len(parts) > 2 or (len(parts) == 2 and parts[1].strip('/') != f'resolutions/{resolution}'):
        raise ValueError(f'inconsistent mcool group for {sample}')
    path = Path(parts[0])
    if not path.is_absolute() and not path.exists():
        path = Path(repo_root) / path
    return {'manifest': str(manifest.resolve()), 'path': str(path.resolve()),
            'group': f'/resolutions/{resolution}', 'resolution': resolution}


def scientific_configuration(config_path, matching_qc, samples, repo_root=None, manifest_path=None):
    config, settings, config_dir = _settings(config_path)
    qc = _table(matching_qc, ('metric', 'value'))
    threshold = qc.loc[qc['metric'].eq('jitter_threshold_bp'), 'value']
    if len(threshold) != 1:
        raise ValueError('matching_qc must contain one jitter_threshold_bp')
    tolerance = int(_normal(threshold.iloc[0], 'start'))
    if tolerance < 0:
        raise ValueError('negative jitter threshold')
    active = bool(config['tad'].get('badregionfilter'))
    bad = config['tad'].get('bad_region_bed') if active else None
    if bad and not Path(bad).is_absolute():
        bad = config_dir / bad
    strength = parse_boundary_strength(config)
    relevant = {'base_bin_bp': settings.base_bin_bp,
                'tad_resolutions': sorted(config['tad']['resolutions']),
                'boundary_strength': {'tau': strength.tau, 'delta_threshold': strength.delta},
                'match_tie_tolerance_bp': settings.match_tie_tolerance_bp,
                'shift_tolerance_bp': tolerance, 'badregionfilter': active,
                'bad_region_path': str(Path(bad).resolve()) if bad else None,
                'bad_region_sha256': sha256(bad) if bad else None,
                'mcool': {sample: resolve_mcool(config, sample, settings.base_bin_bp, repo_root, manifest_path)
                          for sample in samples}}
    return relevant, config, settings, bad


def source_paths(source, comparison, resolution):
    source = Path(source).resolve()
    loci = source / f'multiscale/r{resolution}/{comparison}/is_change'
    event_root = source / 'tad_boundary_events'
    return {'primary': str(loci / f'{comparison}_is_change_loci.boundary_annotated.tsv'),
            'preliminary': str(loci / f'{comparison}_is_change_loci_preliminary.boundary_annotated.tsv'),
            'point_map': str(event_root / f'{comparison}.boundary_point_map.tsv'),
            'events': str(event_root / f'{comparison}.boundary_events.tsv'),
            'matching_qc': str(event_root / f'{comparison}.matching_qc.tsv')}


def _check_boundary_strength(frame, tier, strength):
    """Turn the v2 strength columns into numbers and recompute the state from them."""
    missing = [column for column in (*BOUNDARY_STATE_COLUMNS, 'insulation_direction') if column not in frame.columns]
    if missing:
        raise ValueError(f'{tier}: missing columns {missing}; rerun call_is_change_loci')
    for column in ('bs_a', 'bs_b', 'delta_bs'):
        frame[column] = [float(value) if value != '' else float('nan') for value in frame[column]]
    flags = frame['direction_evaluable'].map({'True': True, 'False': False})
    if flags.isna().any():
        raise ValueError(f'{tier}: direction_evaluable must be True or False')
    frame['direction_evaluable'] = flags.astype(bool)
    if not np.allclose(frame['delta_bs'], frame['bs_b'] - frame['bs_a'], rtol=0, atol=1e-9, equal_nan=True):
        raise ValueError(f'{tier}: delta_bs disagrees with bs_a/bs_b')
    expected = [classify_state(a, b, ok, strength.tau, strength.delta) for a, b, ok in
                zip(frame['bs_a'], frame['bs_b'], frame['direction_evaluable'])]
    if list(frame['boundary_state']) != [state for state, _ in expected]:
        raise ValueError(f'{tier}: boundary_state disagrees with bs_a/bs_b')
    if list(frame['insulation_direction']) != [direction for _, direction in expected]:
        raise ValueError(f'{tier}: insulation_direction disagrees with bs_a/bs_b')
    if (flags & (frame['is_change_type'].eq('broad_shift') | frame['summit'].isna())).any():
        raise ValueError(f'{tier}: broad shifts and loci without a summit cannot have a direction')
    values = frame[['bs_a', 'bs_b', 'delta_bs']].to_numpy()
    if not np.isfinite(values[flags]).all() or not np.isnan(values[~flags]).all():
        raise ValueError(f'{tier}: strengths disagree with direction_evaluable')


def verify_compatibility(paths, boundaries, comparison, samples, base_bin_bp, tolerance,
                         edge_distance_convention='nearest', metadata=None, corrected_map_path=None,
                         strength=BoundaryStrengthSettings()):
    if edge_distance_convention not in ('nearest', 'legacy_min_endpoint'):
        raise ValueError(f'unknown point-map edge-distance convention: {edge_distance_convention}')
    diffs, maps = [], []
    for tier in ('primary', 'preliminary'):
        frame = _table(paths[tier], (*ANNOTATION_KEYS, *POINT_STATE_COLUMNS))
        if frame[list(STATE_KEYS)].eq('').any(axis=None):
            raise ValueError(f'{tier}: blank locus key')
        # Summit blanks are missing, not strings; retain original row order for shifts.
        frame['summit'] = pd.to_numeric(frame['summit'].replace('', float('nan')), errors='raise')
        for column in ('event_start', 'event_end'):
            frame[column] = [int(_normal(v, column)) for v in frame[column]]
        if not frame['comparison'].eq(comparison).all():
            raise ValueError(f'{tier}: comparison mismatch')
        _check_boundary_strength(frame, tier, strength)
        rebuilt, mapping = attach_point_state(frame.reset_index(drop=True), BoundaryIndex(boundaries['a']),
            BoundaryIndex(boundaries['b']), *samples, comparison, base_bin_bp, tolerance)
        diffs.extend(compare_frames(frame, rebuilt, (*ANNOTATION_KEYS, *POINT_STATE_COLUMNS), ANNOTATION_KEYS, tier))
        maps.append(mapping)
    old_map = _table(paths['point_map'], POINT_BOUNDARY_COLUMNS)
    rebuilt_map = pd.concat(maps, ignore_index=True)
    # This map was reconstructed from the point and individual unified interval,
    # never from possibly erroneous coordinates in the historical map.
    before = rebuilt_map['locus_summit'] < rebuilt_map['start']
    details = {'point_map_edge_distance_semantics_version': 2,
               'point_map_edge_distance_convention': edge_distance_convention,
               'legacy_formula_affected_rows': int(before.sum()),
               'known_legacy_error_count': int(before.sum()) if edge_distance_convention == 'legacy_min_endpoint' else 0,
               'corrected_point_map_convention': 'nearest'}
    if corrected_map_path is not None:
        corrected_map_path = Path(corrected_map_path).resolve()
        if corrected_map_path in {Path(path).resolve() for path in paths.values()}:
            raise ValueError('corrected point map must not overwrite source tables')
        atomic_write_tsv(rebuilt_map, corrected_map_path, POINT_BOUNDARY_COLUMNS)
        details.update(corrected_point_map_path=str(corrected_map_path),
                       corrected_point_map_sha256=sha256(corrected_map_path))
    if metadata is not None:
        metadata.update(details)
    if edge_distance_convention == 'legacy_min_endpoint':
        rebuilt_map = rebuilt_map.copy()
        rebuilt_map.loc[before, 'edge_distance_bp'] = (
            rebuilt_map.loc[before, 'locus_summit'] - rebuilt_map.loc[before, 'end'])
    diffs.extend(compare_frames(old_map, rebuilt_map, POINT_BOUNDARY_COLUMNS,
        ('comparison', 'locus_key', 'sample', 'boundary_id'), 'point_map'))
    events = _table(paths['events'], BOUNDARY_EVENT_COLUMNS, ('boundary_event_id',))
    diffs.extend(event_differences(events, boundaries, comparison, samples))
    return diffs


def validate_report(report_path, comparison, sample_a, sample_b, boundaries_a, boundaries_b,
                    config_path, expected_sources=None):
    """Fail before opening matrices when any bound scientific input changed."""
    report = json.loads(Path(report_path).read_text())
    if (report.get('schema_version') != SCHEMA_VERSION or report.get('compatible') is not True
            or any(report.get(key) is not True for key in ('point_state_equal', 'point_map_equal', 'event_members_equal'))):
        raise ValueError('incompatible or invalid provenance report')
    if (report.get('comparison'), report.get('sample_a'), report.get('sample_b')) != (comparison, sample_a, sample_b):
        raise ValueError('provenance comparison/sample mismatch')
    paths = report['source_paths']
    if not {'primary', 'preliminary', 'point_map', 'events', 'matching_qc'} <= set(paths):
        raise ValueError('incomplete provenance source bindings')
    if expected_sources:
        for key, value in expected_sources.items():
            if Path(paths[key]).resolve() != Path(value).resolve():
                raise ValueError(f'provenance source path mismatch: {key}')
    for key, path in paths.items():
        if sha256(path) != report['source_hashes'][key]:
            raise ValueError(f'provenance source hash mismatch: {key}')
    for side, path in zip(('a', 'b'), (boundaries_a, boundaries_b)):
        if Path(path).resolve() != Path(report['unified_paths'][side]).resolve():
            raise ValueError(f'provenance boundary path mismatch: {side}')
        if sha256(path) != report['unified_sha256'][side]:
            raise ValueError(f'provenance boundary hash mismatch: {side}')
    relevant, _, _, _ = scientific_configuration(config_path, paths['matching_qc'], (sample_a, sample_b))
    if _json_hash(relevant) != report['scientific_config_sha256']:
        raise ValueError('provenance scientific configuration mismatch')
    return {side: read_unified_boundaries(path) for side, path in zip(('a', 'b'), (boundaries_a, boundaries_b))}


def reuse_recovery(report, baseline_path, output, samples):
    """Reuse recorded expensive hashes only with identical scientific bindings."""
    baseline_path = Path(baseline_path).resolve()
    baseline = json.loads(baseline_path.read_text())
    for key in ('comparison', 'sample_a', 'sample_b', 'source_paths', 'source_hashes', 'scientific_config_sha256'):
        if baseline.get(key) != report[key]:
            raise ValueError(f'recovery baseline mismatch: {key}')
    hashes = baseline.get('mcool_hashes', {})
    if set(hashes) != set(samples) or any(len(value) != 64 for value in hashes.values()):
        raise ValueError('incomplete recovery baseline mcool hashes')
    boundaries = {}
    for side, sample in zip(('a', 'b'), samples):
        path = output / f'{sample}.multires.unified.boundaries.tsv'
        if str(path) != baseline['unified_paths'][side] or sha256(path) != baseline['unified_sha256'][side]:
            raise ValueError(f'recovery baseline boundary mismatch: {side}')
        boundaries[side] = read_unified_boundaries(path)
    report.update(unified_paths=baseline['unified_paths'], unified_sha256=baseline['unified_sha256'],
                  mcool_hashes=hashes, recovery_baseline_report=str(baseline_path),
                  recovery_baseline_sha256=sha256(baseline_path),
                  recovery_baseline_time=datetime.fromtimestamp(baseline_path.stat().st_mtime, timezone.utc).isoformat(),
                  recovery_code={key: baseline[key] for key in ('code_commit', 'dirty_diff_sha256', 'code_hashes')})
    return boundaries


def recover(args):
    output = Path(args.output_dir).resolve()
    source = Path(args.source_outdir).resolve()
    if output.is_relative_to(source):
        raise ValueError('recovery output must be outside the read-only source tree')
    expected_unified = {
        'a': Path(args.downstream_unified_a).resolve() if args.downstream_unified_a else None,
        'b': Path(args.downstream_unified_b).resolve() if args.downstream_unified_b else None,
    }
    if (expected_unified['a'] is None) != (expected_unified['b'] is None):
        raise ValueError('both downstream unified boundary paths are required together')
    if any(path is not None and not path.is_file() for path in expected_unified.values()):
        raise FileNotFoundError('downstream unified boundary input is missing')
    baseline = getattr(args, 'reuse_recovery_report', None)
    report_path = Path(args.report).resolve()
    if report_path.is_relative_to(source) and (expected_unified['a'] is None or report_path.suffix != '.json'):
        raise ValueError('only a downstream verification JSON report may be published in the source tree')
    if report_path == Path(args.config).resolve():
        raise ValueError('report must not overwrite the effective configuration')
    if expected_unified['a'] is not None:
        if baseline:
            raise ValueError('downstream verification requires fresh reconstruction')
        if any(path.is_relative_to(output) for path in expected_unified.values()):
            raise ValueError('recovery must not overwrite downstream unified boundaries')
        if report_path in expected_unified.values():
            raise ValueError('report must not overwrite downstream unified boundaries')
    if baseline and Path(baseline).resolve() == report_path:
        raise ValueError('preserve recovery baseline by writing a separate compatibility report')
    output.mkdir(parents=True, exist_ok=True)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report = {'schema_version': SCHEMA_VERSION, 'comparison': args.comparison,
              'generated_at': datetime.now(timezone.utc).isoformat(),
              'compatible': False, 'historical_byte_identity': 'unknown',
              'point_state_equal': False, 'point_map_equal': False, 'event_members_equal': False,
              'source_hashes': {}, 'unified_paths': {}, 'unified_sha256': {}}
    diffs = []
    report['stage'] = 'preflight'
    _write_report(report_path, report)
    try:
        # Resolve before any large-file read, and preserve useful failure reports.
        report.update(code_metadata(getattr(args, 'code_provenance', None)))
        import yaml
        config = yaml.safe_load(Path(args.config).read_text())
        context = heatmap_context(config, REPO)
        samples = context['COMPARISON_SAMPLES'][args.comparison]
        if expected_unified['a'] is not None:
            if args.mcool_manifest and Path(args.mcool_manifest).resolve() != mcool_manifest_path(config, REPO).resolve():
                raise ValueError('matrix manifest disagrees with the effective configuration')
            for side, path in expected_unified.items():
                snapshot_path = config.get('boundaries_' + side)
                if snapshot_path and Path(snapshot_path).resolve() != path:
                    raise ValueError(f'downstream boundary differs from the effective configuration: {side}')
        report.update(sample_a=samples[0], sample_b=samples[1])
        boundary_root = Path(args.boundaries_dir).resolve() if args.boundaries_dir else source / 'tad_boundaries'
        paths = source_paths(args.source_outdir, args.comparison, config['resolution'])
        for sample in samples:
            for signal in ('raw', 'balanced'):
                paths[f'{sample}_{signal}'] = str(boundary_root / f'{sample}.multires.{signal}.boundaries.bed')
        initial_hashes = {key: sha256(path) for key, path in paths.items()}
        relevant, config, settings, bad = scientific_configuration(
            args.config, paths['matching_qc'], samples, manifest_path=args.mcool_manifest
        )
        report.update(source_paths=paths, config_sha256=sha256(args.config),
                      scientific_config=relevant, scientific_config_sha256=_json_hash(relevant))
        report['source_hashes'] = initial_hashes
        report['mcool_hashes'] = {}
        if all(path is not None for path in expected_unified.values()):
            report['downstream_unified_paths'] = {
                side: str(path) for side, path in expected_unified.items()
            }
            report['downstream_unified_sha256'] = {
                side: sha256(path) for side, path in expected_unified.items()
            }
        boundaries = reuse_recovery(report, baseline, output, samples) if baseline else {}
        for side, sample in (() if baseline else zip(('a', 'b'), samples)):
            metadata = relevant['mcool'][sample]
            # Expensive full-file digest only here, never per render batch.
            report['stage'] = f'hashing_mcool_{sample}'
            _write_report(report_path, report)
            report['mcool_hashes'][sample] = sha256(metadata['path'])
            report['stage'] = f'recovering_{sample}'
            _write_report(report_path, report)
            order, sizes, bins = _mcool_metadata(metadata['path'], settings.base_bin_bp)
            bad_regions = _read_bad_regions(bad)
            inputs = {}
            for signal in ('raw', 'balanced'):
                path = boundary_root / f'{sample}.multires.{signal}.boundaries.bed'
                key = f'{sample}_{signal}'
                paths[key] = str(path)
                frame = _sort_for_chromosomes(read_multires_boundaries(path, signal), order)
                inputs[signal] = _attach_eligibility(frame, sizes, bins, bad_regions, settings.base_bin_bp).assign(sample=sample)
            unified = unify_boundaries(inputs['raw'], inputs['balanced'], settings.match_tie_tolerance_bp, chrom_order=order)
            path = output / f'{sample}.multires.unified.boundaries.tsv'
            atomic_write_tsv(unified, path, UNIFIED_BOUNDARY_COLUMNS)
            # Both sides use atomic_write_tsv with UNIFIED_BOUNDARY_COLUMNS.
            # Require identical contents, including row order and all fields.
            expected = expected_unified[side]
            if expected is not None:
                if sha256(path) != report['downstream_unified_sha256'][side]:
                    raise ValueError(f'downstream unified boundaries mismatch: {side}')
                report.setdefault('recovered_unified_paths', {})[side] = str(path)
                path = expected
            boundaries[side] = read_unified_boundaries(path)
            report['unified_paths'][side] = str(path)
            report['unified_sha256'][side] = sha256(path)
            _write_report(report_path, report)
        report['stage'] = 'checking_compatibility'
        _write_report(report_path, report)
        report['source_hashes'] = {key: sha256(path) for key, path in paths.items()}
        if report['source_hashes'] != initial_hashes:
            raise ValueError('source tables changed during recovery')
        diffs = verify_compatibility(paths, boundaries, args.comparison, samples, settings.base_bin_bp,
            relevant['shift_tolerance_bp'],
            edge_distance_convention=getattr(args, 'point_map_edge_distance_convention', 'nearest'),
            metadata=report, corrected_map_path=report_path.with_suffix('.corrected-point-map.tsv'),
            strength=parse_boundary_strength(config))
        if {key: sha256(path) for key, path in paths.items()} != initial_hashes:
            raise ValueError('source tables changed during compatibility checking')
        if all(path is not None for path in expected_unified.values()):
            current_expected_hashes = {
                side: sha256(path) for side, path in expected_unified.items()
            }
            if not (current_expected_hashes == report['downstream_unified_sha256'] == report['unified_sha256']):
                raise ValueError('downstream unified boundaries changed during verification')
        checks = Counter(row[0] for row in diffs)
        report.update(point_state_equal=not (checks['primary'] or checks['preliminary']),
                      point_map_equal=not checks['point_map'], event_members_equal=not checks['events'],
                      compatible=not diffs, difference_counts=dict(checks))
        report['stage'] = 'complete'
    except Exception as error:
        report['error'] = f'{type(error).__name__}: {error}'
        report['stage'] = 'failed'
        diffs.append(('input', '', '', '', report['error']))
    diff_path = report_path.with_suffix('.differences.tsv')
    atomic_write_tsv(pd.DataFrame(diffs, columns=DIFF_COLUMNS), diff_path, DIFF_COLUMNS)
    report['differences_path'] = str(diff_path)
    _write_report(report_path, report)
    print(json.dumps({'compatible': report['compatible'], 'difference_counts': report.get('difference_counts'), 'error': report.get('error'), 'report': str(report_path)}))
    return 0 if report['compatible'] else 1


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('config', 'source-outdir', 'comparison', 'output-dir', 'report'):
        parser.add_argument('--' + option, required=True)
    parser.add_argument('--downstream-unified-a')
    parser.add_argument('--downstream-unified-b')
    parser.add_argument('--boundaries-dir')
    parser.add_argument('--mcool-manifest')
    parser.add_argument('--code-provenance', help='submission snapshot directory for workers without Git')
    parser.add_argument('--reuse-recovery-report', help='verify small tables using an explicitly bound existing recovery baseline')
    parser.add_argument('--point-map-edge-distance-convention', choices=('nearest', 'legacy_min_endpoint'),
                        default='nearest', help='explicit historical metadata replay; current nearest-edge semantics are the default')
    return recover(parser.parse_args(argv))


if __name__ == '__main__':
    raise SystemExit(main())
