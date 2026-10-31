"""Consumer-level structural checks for reusable single-material products."""
import csv
from pathlib import Path
import h5py
import numpy as np


def validate_cool(path, chrom, resolution, length=None, balanced=False):
    with h5py.File(path, 'r') as f:
        for key in ('chroms/name', 'chroms/length', 'bins/start', 'bins/end', 'pixels/count', 'indexes/bin1_offset'):
            if key not in f:
                raise ValueError(f'missing cooler dataset {key}')
        names = f['chroms/name'].asstr()[:].tolist()
        if names != [chrom] or int(f.attrs['bin-size']) != resolution:
            raise ValueError('cooler chromosome/resolution mismatch')
        actual_length = int(f['chroms/length'][0])
        if length is not None and actual_length != length:
            raise ValueError('cooler chromosome length mismatch')
        n = (actual_length + resolution - 1) // resolution
        if len(f['bins/start']) != n or len(f['indexes/bin1_offset']) != n + 1:
            raise ValueError('cooler shape mismatch')
        if balanced and ('bins/weight' not in f or len(f['bins/weight']) != n):
            raise ValueError('missing ICE weights')
        return n


def validate_expected(path, n):
    with np.load(path) as f:
        if not {'expected', 'counts'}.issubset(f.files):
            raise ValueError('expected NPZ datasets')
        a, b = f['expected'], f['counts']
        if a.ndim != 1 or a.shape != b.shape or not 0 < len(a) <= min(n, 10000):
            raise ValueError('expected NPZ shape')


def validate_oe(path, n):
    with np.load(path) as f:
        if not {'format', 'shape', 'data', 'indices', 'indptr'}.issubset(f.files):
            raise ValueError('OE sparse NPZ datasets')
        if f['format'].item() != b'csr' or tuple(f['shape']) != (n, n):
            raise ValueError('OE sparse NPZ shape/format')
        if len(f['indptr']) != n + 1 or len(f['data']) != len(f['indices']):
            raise ValueError('OE sparse NPZ arrays')


def validate_windows(path, bins, resolution, chrom_bins, step_fraction=0.2):
    step = int(bins * resolution * step_fraction)
    span = chrom_bins * resolution
    expected = [(start, min(start + bins * resolution, span))
                for start in range(0, span, step)
                if (min(start + bins * resolution, span) - start) // resolution >= bins // 2]
    with h5py.File(path, 'r') as f:
        if set(f) != {f'w{i:06d}' for i in range(len(expected))}:
            raise ValueError('window group coverage/scale mismatch')
        for i, (start, end) in enumerate(expected):
            g = f[f'w{i:06d}']
            if not {'matrix', 'window_start', 'window_end'}.issubset(g):
                raise ValueError('missing window datasets')
            # Current main-branch consumer uses the exclusive slice s:e,
            # where e is the last bin index; preserve that established shape.
            side = (end - start) // resolution - 1
            if int(g['window_start'][()]) != start or int(g['window_end'][()]) != end or g['matrix'].shape != (side, side):
                raise ValueError('window coordinates/matrix shape mismatch')


def validate_coordinates(path, columns, sample=None, chrom=None, length=None):
    with Path(path).open() as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not set(columns).issubset(reader.fieldnames or []):
            raise ValueError('table schema mismatch')
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError('truncated TSV')
            if sample is not None and 'sample' in row and row['sample'] != sample:
                raise ValueError('table sample mismatch')
            if chrom is not None and 'chrom' in row and row['chrom'] != chrom:
                raise ValueError('table chromosome mismatch')
            for start_key, end_key in [('start', 'end'), ('bin_start', 'bin_end'), ('window_start', 'window_end')]:
                if start_key in row and end_key in row:
                    start, end = int(row[start_key]), int(row[end_key])
                    if not 0 <= start < end or (length is not None and end > length):
                        raise ValueError('table coordinate bounds')
