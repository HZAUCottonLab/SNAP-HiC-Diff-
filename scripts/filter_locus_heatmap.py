#!/usr/bin/env python3
"""Select boundary-associated primary loci by their summit absolute delta IS."""
import argparse
from decimal import Decimal, ROUND_FLOOR
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from convert_cworld_IS_to_meltron_IS import manifest_bedgraph
from is_boundary_point_state import locus_point
from locus_heatmap_common import require_annotated_columns, sort_loci, write_atomic, write_json_if_changed
from locus_heatmap_config import parse_drop_percent, parse_locus_heatmap_settings
from locus_heatmap_tracks import read_is, track_inputs_sha256
from scan_locus_heatmap import load_primary


def filter_loci(primary, is_by_chrom, percent, resolution=4000):
    """Return retained/excluded copies, ranking within each comparison.

    No-boundary and unavailable-IS rows are removed before the denominator is
    counted. Exact summit bin starts are used; absent summits use event_start.
    Ties keep the earliest loci in canonical genomic order. The weakest
    floor(N * percent / 100) evaluable boundary loci are excluded.
    """
    percent = parse_drop_percent(percent)
    require_annotated_columns(primary, 'plot filter')
    frame = primary.copy()
    if 'locus_id' not in frame and frame.empty:
        frame['locus_id'] = pd.Series(dtype='object')
    if frame['locus_id'].duplicated().any():
        raise ValueError('duplicate locus_id in plot filter')
    frame = sort_loci(frame)
    frame['filter_reason'] = 'no_boundary'
    frame['filter_point_source'] = ''
    frame['filter_point_bp'] = pd.Series(pd.NA, index=frame.index, dtype='Int64')
    for column in ('filter_is_a', 'filter_is_b', 'filter_delta_is', 'filter_abs_delta_is'):
        frame[column] = np.nan
    frame['filter_rank'] = pd.Series(pd.NA, index=frame.index, dtype='Int64')
    candidates = frame.index[frame.point_state != 'not_at_boundary']
    for index in candidates:
        row = frame.loc[index]
        point, source = locus_point(row, resolution)
        raw_point = row[source]
        if not np.isfinite(raw_point) or raw_point != point or point < 0 or point % resolution:
            raise ValueError(f'invalid plot filter point for {row.locus_id}: {raw_point}')
        frame.loc[index, ['filter_point_source', 'filter_point_bp']] = [source, point]
        frame.loc[index, 'filter_reason'] = 'missing_is'
        tracks = is_by_chrom.get(str(row.chrom))
        if tracks is None or point not in tracks.index:
            continue
        if tracks.index.has_duplicates:
            raise ValueError(f'duplicate IS coordinates for {row.chrom}')
        a, b = tracks.loc[point, ['a', 'b']].to_numpy(dtype=float)
        with np.errstate(over='ignore', invalid='ignore'):
            delta = b - a
        if not np.isfinite([a, b, delta]).all():
            continue
        frame.loc[index, ['filter_is_a', 'filter_is_b', 'filter_delta_is', 'filter_abs_delta_is']] = [a, b, delta, abs(delta)]
        frame.loc[index, 'filter_reason'] = 'retained'
    valid = frame.loc[frame.filter_reason == 'retained']
    for _, group in valid.groupby('comparison', sort=True):
        ranked = group.sort_values('filter_abs_delta_is', ascending=False, kind='stable')
        frame.loc[ranked.index, 'filter_rank'] = np.arange(1, len(ranked) + 1)
        count = int((Decimal(len(ranked)) * Decimal(str(percent)) / 100).to_integral_value(rounding=ROUND_FLOOR))
        if count:
            frame.loc[ranked.index[-count:], 'filter_reason'] = 'lowest_delta_is'
    retained = frame.filter_reason == 'retained'
    return frame.loc[retained].reset_index(drop=True), frame.loc[~retained].reset_index(drop=True)


def load_is_tracks(primary, config, settings):
    """Read the same manifest-selected IS scale and sources as the plotter."""
    result = {}
    paths = config['track_source_paths']
    for chrom in sorted(set(primary.loc[primary.point_state != 'not_at_boundary', 'chrom'].astype(str))):
        series = {}
        for side in ('a', 'b'):
            sample = config[f'sample_{side}']
            prefix = f'{sample}/is/{settings.is_window_bp}/{chrom}'
            manifest = paths[prefix + '/manifest']
            if manifest_bedgraph(Path(manifest), settings.is_window_bp).resolve() != Path(paths[prefix + '/bedgraph']).resolve():
                raise ValueError('IS manifest target differs from effective track sources')
            series[side] = read_is(manifest, chrom, settings.is_window_bp, settings.resolution)
        result[chrom] = pd.DataFrame(series)
    return result


def selection_inputs_fingerprint(config, annotated):
    """Bind selection to source bytes, including inputs with preserved mtimes."""
    settings = parse_locus_heatmap_settings(config, config['resolution'])
    paths = {key: value for key, value in config['track_source_paths'].items() if '/is/' in key}
    payload = {
        'annotated_sha256': hashlib.sha256(Path(annotated).read_bytes()).hexdigest(),
        'is_sources_sha256': track_inputs_sha256(paths),
        'comparison': config['comparison'], 'sample_a': config['sample_a'], 'sample_b': config['sample_b'],
        'resolution': settings.resolution, 'is_window_bp': settings.is_window_bp,
        'drop_lowest_delta_is_percent': settings.drop_lowest_delta_is_percent,
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True, allow_nan=False).encode()).hexdigest()


def selection_is_current(summary, config, annotated):
    path = Path(summary)
    if not path.is_file():
        return False
    receipt = json.loads(path.read_text(encoding='utf-8'))
    return receipt.get('selection_inputs_sha256') == selection_inputs_fingerprint(config, annotated)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('annotated', 'config', 'summary'):
        parser.add_argument('--' + name, required=True)
    for name in ('retained', 'excluded'):
        parser.add_argument('--' + name)
    parser.add_argument('--check-inputs', action='store_true', help='read-only fingerprint check; exit 2 if stale')
    args = parser.parse_args(argv)
    config = json.loads(Path(args.config).read_text(encoding='utf-8'))
    settings = parse_locus_heatmap_settings(config, config['resolution'])
    if args.check_inputs:
        current = selection_is_current(args.summary, config, args.annotated)
        print('selection inputs current' if current else 'selection inputs changed; filter and scan must be refreshed')
        return 0 if current else 2
    if not args.retained or not args.excluded:
        parser.error('--retained and --excluded are required when filtering')
    primary = load_primary(args.annotated)
    if not primary.empty and not primary.comparison.eq(config['comparison']).all():
        raise ValueError('annotated comparison differs from effective configuration')
    tracks = load_is_tracks(primary, config, settings)
    kept, excluded = filter_loci(primary, tracks, settings.drop_lowest_delta_is_percent, settings.resolution)
    write_atomic(kept, Path(args.retained), kept.columns)
    write_atomic(excluded, Path(args.excluded), excluded.columns)
    counts = excluded.filter_reason.value_counts().to_dict()
    summary = {
        'comparison': config['comparison'], 'input_primary': len(primary),
        'retained': len(kept), 'excluded': len(excluded),
        'excluded_by_reason': {reason: int(counts.get(reason, 0)) for reason in ('no_boundary', 'missing_is', 'lowest_delta_is')},
        'ranked_boundary_loci': len(kept) + int(counts.get('lowest_delta_is', 0)),
        'drop_lowest_delta_is_percent': settings.drop_lowest_delta_is_percent,
        'is_window_bp': settings.is_window_bp, 'resolution': settings.resolution,
        'delta_is': 'IS_B - IS_A at summit, falling back to event_start',
        'ranking': 'absolute delta IS descending, per comparison across chromosomes',
        'rounding': 'floor(N * percent / 100)',
        'ties': 'canonical genomic/locus order; retain earlier loci',
        'annotated_source': str(Path(args.annotated).resolve()),
        'selection_inputs_sha256': selection_inputs_fingerprint(config, args.annotated),
    }
    write_json_if_changed(Path(args.summary), summary)
    print(json.dumps(summary, ensure_ascii=False, allow_nan=False))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
