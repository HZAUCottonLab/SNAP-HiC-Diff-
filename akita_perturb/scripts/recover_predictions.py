#!/usr/bin/env python3
"""Audit fixed-cohort legacy log2 maps and reconstruct into a NEW destination.

Only the proven 1,048,576 bp / 4096 bp geometry is supported. A missing stored
pixel INSIDE its support (outside the ignored two-diagonal band) is ambiguous:
the old writer discarded both exact zero and nonfinite values. Such samples
require fresh inference and are refused, never imputed. --audit-only creates
only the receipt, and can be used to identify the minimal inference set.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import cooler
import h5py
import numpy as np
import pandas as pd

try:
    from .tile import window_starts, valid_span
    from .write_cool import write_cool
    from .reconstruct_counts import reconstruct_counts, write_counts_cool, MIN_DISTANCE
except ImportError:
    from tile import window_starts, valid_span
    from write_cool import write_cool
    from reconstruct_counts import reconstruct_counts, write_counts_cool, MIN_DISTANCE

METHOD = 'fixed_1048576_4096_two_tile_structural_support_v1'


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def structural_support():
    starts = window_starts(1048576)
    spans = [valid_span(s) for s in starts]
    if starts != [-65536, 65536] or spans != [(0, 917504), (131072, 1048576)]:
        raise ValueError('geometry implementation differs from audited legacy tiling')
    support = np.zeros((256, 256), dtype=bool)
    for lo, hi in spans:
        support[lo // 4096:hi // 4096, lo // 4096:hi // 4096] = True
    return support


def audit_sample(row, source, support):
    stem = f"{row.locus_id}__{row.perturbation}"
    arm = row.arm
    if arm not in ('ctrl', 'pert') or row.sample_id != f'{stem}__{arm}':
        raise ValueError(f'{stem}: provenance sample/arm mismatch')
    if Path(row.cool_uri).resolve() != source.parent / f'{row.sample_id}.cool':
        raise ValueError(f'{stem}: provenance original count path mismatch')
    meta_path, idx_path = source / f'{stem}.json', source / f'{stem}.index.json'
    meta, idx = json.loads(meta_path.read_text()), json.loads(idx_path.read_text())
    for entry in (meta, idx):
        if entry.get('length') != 1048576 or entry.get('bin_size') != 4096:
            raise ValueError(f'{stem}: unsupported geometry in sidecars')
    if (meta.get('value_type') != 'log2_oe' or meta.get('target') != 'HFF'
            or meta.get('pseudo_coord') is not True or meta.get('frame_start') != 0
            or idx.get('genomic_offset') != 0):
        raise ValueError(f'{stem}: provenance coordinate/model mismatch')
    if (idx.get('locus_id') != row.locus_id or
            meta.get('perturbation') != row.perturbation or
            idx.get('perturbation') != row.perturbation or
            meta.get('chrom') != idx.get('chrom') or
            meta.get('start') != meta.get('genomic_start') or
            meta.get('genomic_start') != idx.get('genomic_start') or
            meta.get('edits') != idx.get('edits') or
            idx.get(f'sample_id_{arm}') != row.sample_id or
            not np.isfinite(row.n_frac) or float(idx.get('n_frac', -1)) != row.n_frac):
        raise ValueError(f'{stem}: provenance sidecar/index mismatch')
    path = source / f'{stem}.{arm}.cool'
    if Path(meta.get(f'{arm}_cool', '')).resolve() != path.resolve():
        raise ValueError(f'{stem}: provenance raw source path mismatch')
    cool = cooler.Cooler(str(path))
    bins = cool.bins()[:]
    if (cool.shape != (256, 256) or cool.binsize != 4096 or
            cool.chromnames != [meta['chrom']] or
            not np.array_equal(bins.start.to_numpy(), np.arange(256) * 4096) or
            not np.array_equal(bins.end.to_numpy(), (np.arange(256) + 1) * 4096)):
        raise ValueError(f'{stem}: geometry Cooler grid mismatch')
    with h5py.File(path, 'r') as handle:
        if (handle.attrs.get('value_type') != 'log2_oe' or
                int(handle.attrs.get('genomic_offset', -1)) != 0 or
                'prediction_support' in handle.attrs):
            raise ValueError(f'{stem}: provenance not an expected legacy raw map')
    pixels = cool.pixels()[:]
    ii, jj = pixels.bin1_id.to_numpy(), pixels.bin2_id.to_numpy()
    if (not np.isfinite(pixels['count']).all() or (ii > jj).any() or
            pixels.duplicated(['bin1_id', 'bin2_id']).any() or not support[ii,jj].all()):
        raise ValueError(f'{stem}: provenance unexpected pixel/support values')
    present = np.zeros_like(support)
    present[ii, jj] = True
    present[jj, ii] = True
    distance = np.abs(np.subtract.outer(np.arange(256), np.arange(256)))
    ambiguous = support & ~present & (distance >= MIN_DISTANCE)
    mat = cool.matrix(balance=False)[:]
    mat = np.where(support, mat, np.nan)
    record = dict(sample_id=row.sample_id, source=str(path.resolve()),
                  source_sha256=sha256(path), sidecar_sha256=sha256(meta_path),
                  index_sidecar_sha256=sha256(idx_path),
                  support_sha256=hashlib.sha256(support.tobytes()).hexdigest(),
                  unsupported_pixels=int((~support).sum()),
                  ambiguous_offband_pixels=int(ambiguous.sum()),
                  ignored_band_absent_pixels=int((support & ~present & (distance < MIN_DISTANCE)).sum()))
    return mat, meta, idx, record


def recover_cohort(index_path, source_log2, out_dir, *, loci=None,
                   sinkhorn_iters=30, audit_only=False):
    source, out = Path(source_log2).resolve(), Path(out_dir).resolve()
    if out.exists():
        raise FileExistsError(f'destination must not exist: {out}')
    # Even a missing destination must never be nested inside the old inputs.
    if out == source.parent or source.parent in out.parents:
        raise ValueError('destination must be outside the original source tree')
    index_path = Path(index_path).resolve()
    frame = pd.read_csv(index_path, sep='\t', float_precision='round_trip')
    required = {'locus_id','perturbation','arm','sample_id','cool_uri','n_frac'}
    if required.difference(frame.columns):
        raise ValueError('provenance source index missing required columns')
    if loci:
        missing = set(loci) - set(frame.locus_id)
        if missing:
            raise ValueError(f'provenance unknown requested loci: {sorted(missing)}')
        frame = frame[frame.locus_id.isin(loci)].copy()
    if frame.empty or frame.sample_id.duplicated().any():
        raise ValueError('provenance empty or duplicate sample IDs')
    for _, pair in frame.groupby(['locus_id', 'perturbation']):
        if len(pair) != 2 or set(pair.arm) != {'ctrl', 'pert'}:
            raise ValueError('provenance incomplete ctrl/pert pair')
    support = structural_support()
    records = []
    # Audit the complete selected cohort BEFORE creating any scientific output.
    for row in frame.itertuples(index=False):
        _, _, _, record = audit_sample(row, source, support)
        records.append(record)
    ambiguous = [r['sample_id'] for r in records if r['ambiguous_offband_pixels']]
    receipt = dict(method=METHOD, timestamp=datetime.now(timezone.utc).isoformat(),
                   source_index=str(index_path), source_index_sha256=sha256(index_path),
                   source_log2=str(source), destination=str(out), n_samples=len(frame),
                   n_comparisons=len(frame)//2, selected_loci=sorted(set(frame.locus_id)),
                   window_starts=[-65536,65536], valid_bin_squares=[[0,224],[32,256]],
                   sinkhorn_iters=sinkhorn_iters, ignored_distance_lt=MIN_DISTANCE,
                   samples=records, minimal_fresh_inference_sample_ids=ambiguous,
                   limits='Structural support only. Absent within-support pixels outside the ignored band are ambiguous and refused; ignored-band values cannot be recovered but are excluded by reconstruction and fidelity.',
                   status='refused_ambiguous' if ambiguous else ('audit_pass' if audit_only else 'generating'))
    out.mkdir(parents=True)
    receipt_path = out / 'recovery_receipt.json'
    receipt_path.write_text(json.dumps(receipt, indent=2) + '\n')
    if ambiguous:
        raise ValueError(f'ambiguous legacy within-support pixels; fresh inference required for {ambiguous}; see {receipt_path}')
    if audit_only:
        return receipt
    log2 = out / 'log2'
    log2.mkdir()
    new_rows, generated = [], []
    for row, record in zip(frame.itertuples(index=False), records):
        mat, meta, idx, repeated = audit_sample(row, source, support)
        if repeated != {k:v for k,v in record.items() if k not in ('counts_sha256','reference_sha256','counts','reference')}:
            raise ValueError('provenance source changed after preflight audit')
        raw_out = log2 / f'{row.locus_id}__{row.perturbation}.{row.arm}.cool'
        counts_out = out / f'{row.sample_id}.cool'
        write_cool(mat, meta['chrom'], 0, str(raw_out))
        counts = reconstruct_counts(mat, balance='sinkhorn', sinkhorn_iters=sinkhorn_iters)
        write_counts_cool(counts, str(counts_out), chrom=meta['chrom'])
        record.update(counts=str(counts_out), counts_sha256=sha256(counts_out),
                      reference=str(raw_out), reference_sha256=sha256(raw_out))
        rec = row._asdict()
        rec['cool_uri'] = str(counts_out)
        new_rows.append(rec)
        stem = f'{row.locus_id}__{row.perturbation}'
        meta.update(ctrl_cool=str(log2 / f'{stem}.ctrl.cool'), pert_cool=str(log2 / f'{stem}.pert.cool'),
                    prediction_support_recovery=METHOD, recovery_receipt=str(receipt_path))
        (log2 / f'{stem}.json').write_text(json.dumps(meta, indent=2) + '\n')
        (log2 / f'{stem}.index.json').write_text(json.dumps(idx, indent=2) + '\n')
        generated += [str(raw_out), str(counts_out)]
    pd.DataFrame(new_rows, columns=frame.columns).to_csv(out / 'index.tsv', sep='\t', index=False)
    receipt['generated_files'] = sorted(set(generated + [str(p) for p in log2.glob('*.json')] + [str(out / 'index.tsv')]))
    receipt['generated_index_sha256'] = sha256(out / 'index.tsv')
    receipt['status'] = 'recovered'
    pending_receipt = receipt_path.with_suffix('.json.pending')
    pending_receipt.write_text(json.dumps(receipt, indent=2) + '\n')
    pending_receipt.replace(receipt_path)
    return receipt


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--index', required=True)
    ap.add_argument('--source-log2', required=True)
    ap.add_argument('--out-dir', required=True, help='new, nonexistent destination outside old source tree')
    ap.add_argument('--loci', help='optional comma-separated locus IDs; preserves all their indexed classes/arms')
    ap.add_argument('--sinkhorn-iters', type=int, default=30)
    ap.add_argument('--audit-only', action='store_true')
    args = ap.parse_args(argv)
    if args.sinkhorn_iters <= 0:
        ap.error('--sinkhorn-iters must be positive')
    result = recover_cohort(args.index, args.source_log2, args.out_dir,
                            loci=args.loci.split(',') if args.loci else None,
                            sinkhorn_iters=args.sinkhorn_iters, audit_only=args.audit_only)
    print(json.dumps({'status':result['status'], 'n_samples':result['n_samples'],
                      'receipt':str(Path(args.out_dir) / 'recovery_receipt.json')}))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
