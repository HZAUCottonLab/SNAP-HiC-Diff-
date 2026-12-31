"""Shared, source-traceable boundary and insulation tracks for locus plots."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd

from convert_cworld_IS_to_meltron_IS import manifest_bedgraph, convert_bedgraph_to_meltron
from tad_config import TAD_RESOLUTIONS

BOUNDARY_COLUMNS = ['sample', 'chrom', 'start', 'end', 'resolution', 'signal',
                    'row_key', 'input_path', 'line_number']
CENTER_COLUMNS = ['center_bp', 'resolution', 'source_keys']


def read_boundary_files(paths_by_signal_resolution, sample):
    rows = []
    for (signal, resolution), filename in sorted(paths_by_signal_resolution.items()):
        if signal not in ('raw', 'balanced') or not isinstance(resolution, int) or resolution <= 0:
            raise ValueError('invalid boundary signal or resolution')
        path = Path(filename).resolve()
        with path.open() as handle:
            for number, line in enumerate(handle, 1):
                fields = line.rstrip('\n').split('\t')
                if len(fields) != 6 or not fields[0] or not fields[3]:
                    raise ValueError(f'{path}:{number}: invalid BED schema')
                try:
                    start, end, declared, count = map(int, (fields[1], fields[2], fields[4], fields[5]))
                except ValueError as error:
                    raise ValueError(f'{path}:{number}: invalid integer') from error
                if start < 0 or end <= start or declared != resolution or count < 0:
                    raise ValueError(f'{path}:{number}: invalid BED coordinates or resolution')
                rows.append((sample, fields[0], start, end, resolution, signal,
                             f'{signal}/{resolution}/{number}', str(path), number))
    return pd.DataFrame(rows, columns=BOUNDARY_COLUMNS)


def select_boundary_centers(records):
    if not records.empty and (records['sample'].nunique() != 1 or records['chrom'].nunique() != 1):
        raise ValueError('boundary selection requires one sample and chromosome')
    if records['row_key'].duplicated().any():
        raise ValueError('duplicate boundary row keys')
    ordered = records.sort_values(['start', 'end', 'resolution', 'row_key']).reset_index(drop=True)
    starts = ordered['start'].to_numpy()
    audit_rows, kept = [], []
    for row in ordered.itertuples(index=False):
        left, right = np.searchsorted(starts, [row.start, row.end], side='left')
        candidates = ordered.iloc[left:right]
        finer = candidates[(candidates.end <= row.end) & (candidates.resolution < row.resolution)]
        replaced = sorted(finer.row_key.tolist())
        audit_rows.append((row.row_key, not replaced, 'contains_finer' if replaced else 'retained', replaced))
        if not replaced:
            kept.append(((row.start + row.end) // 2, row.resolution, row.row_key))
    groups = {}
    for center, resolution, key in kept:
        groups.setdefault(center, []).append((resolution, key))
    centers = pd.DataFrame([(center, min(r for r, _ in values), sorted(k for _, k in values))
                            for center, values in sorted(groups.items())], columns=CENTER_COLUMNS)
    audit = ordered.merge(pd.DataFrame(audit_rows, columns=['row_key', 'retained', 'reason', 'replaced_by']),
                          on='row_key', how='left')
    return centers, audit


def read_is(manifest, chrom, window_bp, resolution):
    if not isinstance(resolution, int) or resolution <= 0 or not isinstance(window_bp, int) or window_bp <= 0:
        raise ValueError('invalid IS resolution or window')
    path = manifest_bedgraph(Path(manifest), window_bp)
    frame = convert_bedgraph_to_meltron(path, window_bp, resolution)
    if (frame.empty or not frame['chrom'].eq(chrom).all() or frame['viewpoint'].duplicated().any()
            or (frame['viewpoint'] < 0).any() or (frame['viewpoint'] % resolution != 0).any()):
        raise ValueError(f'invalid IS grid: {path}')
    values = pd.to_numeric(frame.set_index('viewpoint')['IS'], errors='raise').astype(float)
    return values.where(np.isfinite(values)).sort_index()


def align_is(a, b, starts):
    frame = pd.DataFrame({'a': a.reindex(starts), 'b': b.reindex(starts)}, index=starts)
    frame = frame.where(np.isfinite(frame))
    frame['delta'] = frame['b'] - frame['a']
    return frame


def track_source_paths(source, sample_a, sample_b, chroms, window_bp, *, resolve_bedgraphs=True,
                       validate_files=True, canonical_paths=True):
    """Resolve sources; preserve predictable rule paths when canonical_paths=False.

    Runtime snapshots use canonical paths by default. Rules retain the source
    root's relative spelling so Snakemake can match generated BED/manifests;
    already-existing selected bedGraph targets are always canonical.
    """
    source = Path(source)
    paths = {}
    for sample in (sample_a, sample_b):
        for signal in ('raw', 'balanced'):
            for resolution in TAD_RESOLUTIONS:
                path = source / 'tad_boundaries' / f'{sample}.{resolution // 1000}kb.{signal}.boundaries.bed'
                paths[f'{sample}/{signal}/{resolution}/*/boundary'] = str(path.resolve() if canonical_paths else path)
        for chrom in chroms:
            manifest = source / 'cworld_insulation' / sample / f'{sample}__{chrom}.is_manifest.tsv'
            paths[f'{sample}/is/{window_bp}/{chrom}/manifest'] = str(manifest.resolve() if canonical_paths else manifest)
            if resolve_bedgraphs:
                bedgraph = manifest_bedgraph(manifest, window_bp)
                paths[f'{sample}/is/{window_bp}/{chrom}/bedgraph'] = str(bedgraph.resolve())
    if resolve_bedgraphs and validate_files:
        for path in paths.values():
            if not Path(path).is_file():
                raise FileNotFoundError(path)
    return paths


def track_inputs_sha256(paths):
    entries = []
    for key, filename in sorted(paths.items()):
        path = Path(filename).resolve()
        digest = hashlib.sha256()
        with path.open('rb') as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b''):
                digest.update(chunk)
        entries.append((key, str(path), digest.hexdigest()))
    return hashlib.sha256(json.dumps(entries, ensure_ascii=False, separators=(',', ':')).encode()).hexdigest()


class TrackCache:
    """TrackCache(paths, sample_a, sample_b, *, resolution, window_bp).

    for_locus returns visible boundaries_a/b, full-chromosome audit_a/b, and
    a bin-start-indexed is frame with a, b and delta columns.
    """
    def __init__(self, paths, sample_a, sample_b, *, resolution, window_bp):
        for filename in paths.values():
            if not Path(filename).is_file():
                raise FileNotFoundError(filename)
        self.paths, self.samples = paths, (sample_a, sample_b)
        self.resolution, self.window_bp = resolution, window_bp
        self._is_cache = {}
        self._chrom = None
        self._boundaries = {}
        self._records = {}
        for sample in self.samples:
            files = {(signal, res): paths[f'{sample}/{signal}/{res}/*/boundary']
                     for signal in ('raw', 'balanced') for res in TAD_RESOLUTIONS}
            records = read_boundary_files(files, sample)
            self._records[sample] = dict(tuple(records.groupby('chrom', sort=False)))
            self._boundaries[sample] = {}

    def for_locus(self, chrom, start, end):
        if start < 0 or end <= start or start % self.resolution or end % self.resolution:
            raise ValueError('locus must have aligned positive span')
        if chrom != self._chrom:
            self._is_cache.clear()
            self._chrom = chrom
        result = {}
        for side, sample in zip(('a', 'b'), self.samples):
            if chrom not in self._boundaries[sample]:
                records = self._records[sample].get(chrom, pd.DataFrame(columns=BOUNDARY_COLUMNS))
                self._boundaries[sample][chrom] = select_boundary_centers(records)
            centers, audit = self._boundaries[sample][chrom]
            result[f'boundaries_{side}'] = centers[(centers.center_bp >= start) & (centers.center_bp < end)].copy()
            result[f'audit_{side}'] = audit.copy()
            key = (sample, chrom, self.window_bp, self.resolution)
            if key not in self._is_cache:
                manifest = self.paths[f'{sample}/is/{self.window_bp}/{chrom}/manifest']
                selected = manifest_bedgraph(Path(manifest), self.window_bp).resolve()
                if selected != Path(self.paths[f'{sample}/is/{self.window_bp}/{chrom}/bedgraph']).resolve():
                    raise ValueError('IS manifest target differs from effective track sources')
                self._is_cache[key] = read_is(manifest, chrom, self.window_bp, self.resolution)
        result['is'] = align_is(*(self._is_cache[(sample, chrom, self.window_bp, self.resolution)] for sample in self.samples),
                                np.arange(start, end, self.resolution))
        return result
