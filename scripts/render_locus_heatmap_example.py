#!/usr/bin/env python3
"""Render one original primary locus through the production renderer and audit inputs."""
import argparse
from pathlib import Path
import sys

import yaml

from locus_heatmap_common import BATCH_COLUMNS, plain_output_path, write_atomic, write_json_if_changed
from locus_heatmap_config import parse_locus_heatmap_settings
from locus_heatmap_workflow import effective_heatmap_config
from scan_locus_heatmap import load_primary, build_batches
from locus_heatmap_tracks import TrackCache
from verify_locus_heatmap_provenance import sha256
import plot_locus_heatmap as plotter


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('config', 'source-outdir', 'output-outdir', 'comparison', 'chrom', 'region-id'):
        parser.add_argument('--' + name, required=True)
    for name in ('start', 'end', 'rank'):
        parser.add_argument('--' + name, required=True, type=int)
    args = parser.parse_args(argv)
    config = yaml.safe_load(Path(args.config).read_text())
    source = Path(args.source_outdir).resolve()
    output = Path(args.output_outdir).absolute()
    production = Path(config['outdir']).resolve()
    resolved_output = output.resolve()
    if any(resolved_output == root or resolved_output.is_relative_to(root) or root.is_relative_to(resolved_output)
           for root in (source, production)):
        raise ValueError('example output must be separate from source and production roots')
    plain_output_path(output, output)
    config.update(outdir=str(output), locus_heatmap_source_outdir=str(source))
    effective = effective_heatmap_config(config, args.comparison)
    settings = parse_locus_heatmap_settings(effective, effective['resolution'])
    primary_path = source / f'multiscale/r{settings.resolution}/{args.comparison}/is_change/{args.comparison}_is_change_loci.boundary_annotated.tsv'
    primary = load_primary(primary_path)
    selected = primary[(primary.comparison == args.comparison) & (primary.chrom == args.chrom)
                       & (primary.region_id.astype(str) == args.region_id)
                       & (primary.rank_within_region == args.rank)].copy()
    if len(selected) != 1:
        raise ValueError(f'example requires exactly one original primary row; found {len(selected)}')
    # Preserve the scientific event, point, identity, and all original columns.
    batch = build_batches(selected, output, settings.formats, 1, single_example=True)
    batch_path, snapshot = output / 'batches.tsv', output / 'effective_config.json'
    write_atomic(batch, batch_path, BATCH_COLUMNS)
    write_json_if_changed(snapshot, effective)
    write_atomic(selected, output / 'original_primary.tsv', selected.columns)
    manifest = output / 'batch_b0000.manifest.tsv'
    render_args = ['--batches', str(batch_path), '--batch-id', 'b0000', '--manifest', str(manifest),
                   '--config', str(snapshot), '--comparison', args.comparison,
                   '--boundaries-a', effective['boundaries_a'], '--boundaries-b', effective['boundaries_b'],
                   '--provenance-report', effective['provenance_report'],
                   '--viewport', str(args.start), str(args.end)]
    for side, sample in (('a', effective['sample_a']), ('b', effective['sample_b'])):
        for family, folder, suffix in [('raw', 'raw', '.raw.cool'), ('iced', 'balanced', '_iced.cool'),
                                       ('oe', 'oe', '_oe.npz'),
                                       ('gaps', f'window_scales/r{settings.resolution}/{settings.gap_scale}/windows', '_gaps.tsv')]:
            # The complete configured genome is intentional, especially for Raw CPM.
            paths = [str(source / folder / sample / f'{sample}__{chrom}{suffix}') for chrom in effective['chroms']]
            for path in paths:
                if not Path(path).is_file():
                    raise FileNotFoundError(path)
            render_args.extend(['--' + family + '-' + side, *paths])
    status = plotter.main(render_args)
    if status:
        return status
    import pandas as pd
    rendered = pd.read_csv(manifest, sep='\t')
    if rendered['status'].tolist() != ['ok']:
        raise ValueError('example did not produce an ok scientific figure; inspect manifest')
    cache = TrackCache(effective['track_source_paths'], effective['sample_a'], effective['sample_b'],
                       resolution=settings.resolution, window_bp=settings.is_window_bp)
    tracks = cache.for_locus(args.chrom, args.start, args.end)
    for side in ('a', 'b'):
        write_atomic(tracks['audit_' + side], output / f'boundary_audit_{side}.tsv', tracks['audit_' + side].columns)
        write_atomic(tracks['boundaries_' + side], output / f'boundary_centers_{side}.tsv', tracks['boundaries_' + side].columns)
    write_json_if_changed(output / 'source_notes.json', {
        'track_source_paths': effective['track_source_paths'],
        'source_sha256': {key: sha256(path) for key, path in effective['track_source_paths'].items()},
        'boundary_provenance_limit': 'Existing per-resolution BEDs are the display sources. Historical balanced domain-call ancestry is not revalidated here.',
        'batch_rendering_started': False})
    return 0


if __name__ == '__main__':
    sys.exit(main())
