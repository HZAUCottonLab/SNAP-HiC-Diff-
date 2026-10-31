#!/usr/bin/env python3
"""Copy source ICE weights onto raw chromosome counts; never fit new weights."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile

import cooler
import h5py
import numpy as np

METHOD = 'source_mcool_weights'


def identity(path):
    stat = Path(path).stat()
    return dict(size=stat.st_size, mtime_ns=stat.st_mtime_ns, ctime_ns=stat.st_ctime_ns)


def source_weights(uri, chrom):
    source = cooler.Cooler(str(uri))
    lo, hi = source.extent(chrom)
    with source.open('r') as group:
        if 'weight' not in group['bins']:
            raise ValueError(f'source weight column is missing: {uri}')
        dataset = group['bins/weight']
        weights = dataset[lo:hi]
        attributes = dict(dataset.attrs)
    if np.isinf(weights).any() or not np.any(np.isfinite(weights) & (weights > 0)):
        raise ValueError(f'invalid source weights: {uri}: {chrom}')
    if attributes.get('converged', True) is False or attributes.get('converged', True) == np.bool_(False):
        raise ValueError(f'source weights did not converge: {uri}')
    return source, source.bins().fetch(chrom), weights, attributes


def verify_copied_weights(uri, chrom, path):
    source, bins, weights, attributes = source_weights(uri, chrom)
    local = cooler.Cooler(str(path))
    local_bins = local.bins()[:]
    if local.chromnames != [chrom] or local.binsize != source.binsize:
        raise ValueError(f'chromosome/bin resolution mismatch: {path}')
    for column in ['start', 'end']:
        if not np.array_equal(bins[column].to_numpy(), local_bins[column].to_numpy()):
            raise ValueError(f'bin coordinates mismatch: {path}')
    with local.open('r') as h:
        if h.attrs.get('normalization-method') != METHOD:
            raise ValueError(f'wrong normalization method: {path}')
        if not np.array_equal(h['bins/weight'][:], weights, equal_nan=True):
            raise ValueError(f'copied source weights differ: {path}')
        for key, value in attributes.items():
            actual = h['bins/weight'].attrs.get(key)
            if actual is None:
                raise ValueError(f'copied weight attribute missing: {path}: {key}')
            numeric = np.issubdtype(np.asarray(value).dtype, np.number)
            equal = np.array_equal(actual, value, equal_nan=True) if numeric else np.array_equal(actual, value)
            if not equal:
                raise ValueError(f'copied weight attribute differs: {path}: {key}')
    return hashlib.sha256(weights.tobytes()).hexdigest()


def verify_raw_counts(uri, chrom, path, chunk_size=1000000):
    """Reuse a historical raw chromosome only after exact streamed pixel equality."""
    source, bins, _, _ = source_weights(uri, chrom)
    local = cooler.Cooler(str(path))
    local_bins = local.bins()[:]
    if local.chromnames != [chrom] or local.binsize != source.binsize:
        raise ValueError(f'raw chromosome/bin resolution mismatch: {path}')
    for column in ['start', 'end']:
        if not np.array_equal(bins[column].to_numpy(), local_bins[column].to_numpy()):
            raise ValueError(f'raw bin coordinates mismatch: {path}')
    lo, hi = source.extent(chrom)
    offset = 0
    with source.open('r') as src, local.open('r') as dst:
        start, end = int(src['indexes/bin1_offset'][lo]), int(src['indexes/bin1_offset'][hi])
        for position in range(start, end, chunk_size):
            stop = min(position + chunk_size, end)
            b2 = src['pixels/bin2_id'][position:stop]
            keep = (b2 >= lo) & (b2 < hi)
            size = int(keep.sum())
            for column in ['bin1_id', 'bin2_id', 'count']:
                expected = src['pixels/' + column][position:stop][keep]
                if column != 'count':
                    expected = expected - lo
                actual = dst['pixels/' + column][offset:offset + size]
                if not np.array_equal(actual, expected):
                    raise ValueError(f'raw counts/pixel coordinates differ from source: {path}')
            offset += size
        if offset != len(dst['pixels/count']):
            raise ValueError(f'raw pixel count differs from source: {path}')


def copy_source_weights(uri, chrom, raw, destination):
    source, bins, weights, attributes = source_weights(uri, chrom)
    before = identity(source.filename)
    local = cooler.Cooler(str(raw))
    local_bins = local.bins()[:]
    if local.chromnames != [chrom] or local.binsize != source.binsize:
        raise ValueError(f'chromosome/bin resolution mismatch: {raw}')
    for column in ['start', 'end']:
        if not np.array_equal(bins[column].to_numpy(), local_bins[column].to_numpy()):
            raise ValueError(f'bin coordinates mismatch: {raw}')
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix='.' + destination.name, suffix='.cool', dir=destination.parent)
    os.close(fd)
    try:
        shutil.copyfile(raw, temporary)
        with h5py.File(temporary, 'r+') as h:
            if 'weight' in h['bins']:
                del h['bins/weight']
            dataset = h['bins'].create_dataset('weight', data=weights)
            dataset.attrs.update(attributes)
            h.attrs['normalization-method'] = METHOD
            h.attrs['source-mcool-uri'] = str(uri)
            h.attrs['source-chromosome'] = chrom
            h.attrs['source-identity'] = json.dumps(before, sort_keys=True)
        verify_copied_weights(uri, chrom, temporary)
        if identity(source.filename) != before:
            raise ValueError(f'source changed while copying weights: {uri}')
        os.replace(temporary, destination)
    finally:
        Path(temporary).unlink(missing_ok=True)


def finalize(uri, sample, chroms, balanced_dir, manifest):
    source = cooler.Cooler(str(uri))
    current = identity(source.filename)
    hashes = {}
    for chrom in chroms:
        path = Path(balanced_dir) / f'{sample}__{chrom}_iced.cool'
        hashes[chrom] = verify_copied_weights(uri, chrom, path)
        with h5py.File(path) as h:
            if json.loads(h.attrs['source-identity']) != current:
                raise ValueError(f'source identity changed during sample extraction: {sample}')
    record = dict(method=METHOD, source_uri=str(uri), source_file=str(Path(source.filename).resolve()),
                  source_identity=current, sample=sample, resolution=int(source.binsize), chromosome_weights=hashes)
    marker = Path(manifest)
    marker.parent.mkdir(parents=True, exist_ok=True)
    temporary = marker.with_suffix(marker.suffix + '.tmp')
    temporary.write_text(json.dumps(record, indent=2) + '\n')
    os.replace(temporary, marker)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True)
    parser.add_argument('--chrom')
    parser.add_argument('--raw')
    parser.add_argument('--out')
    parser.add_argument('--finalize', action='store_true')
    parser.add_argument('--verify-raw', action='store_true')
    parser.add_argument('--sample')
    parser.add_argument('--chroms', nargs='+')
    parser.add_argument('--balanced-dir')
    parser.add_argument('--manifest')
    args = parser.parse_args()
    if args.verify_raw:
        verify_raw_counts(args.source, args.chrom, args.raw)
    elif args.finalize:
        finalize(args.source, args.sample, args.chroms, args.balanced_dir, args.manifest)
    else:
        copy_source_weights(args.source, args.chrom, args.raw, args.out)


if __name__ == '__main__':
    main()
