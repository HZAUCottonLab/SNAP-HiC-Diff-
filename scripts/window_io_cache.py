"""Bounded process-local read handles for immutable window inputs.

Matrix slicing and balancing still use the original h5py/Cooler operations.
File identity checks invalidate atomic replacements or edits, and a lock keeps
eviction from closing a handle while a thread is reading from it.
"""
import atexit
from collections import OrderedDict
import os
import threading

import cooler
from cooler.core import CSRReader, DirectRangeQuery2D, FillLowerRangeQuery2D
import h5py
import numpy as np

_entries = OrderedDict()
_lock = threading.RLock()
_pid = os.getpid()
_maximum = 4


def close_all():
    with _lock:
        for entry in _entries.values():
            entry['file'].close()
        _entries.clear()


def _entry(path):
    global _pid
    if _pid != os.getpid():
        close_all()
        _pid = os.getpid()
    path = os.path.abspath(os.fspath(path))
    stat = os.stat(path)
    identity = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns)
    entry = _entries.pop(path, None)
    if entry is not None and (entry['identity'] != identity or not entry['file'].id.valid):
        entry['file'].close()
        entry = None
    if entry is None:
        entry = {'file': h5py.File(path, 'r'), 'identity': identity}
    _entries[path] = entry
    while len(_entries) > _maximum:
        _, oldest = _entries.popitem(last=False)
        oldest['file'].close()
    return entry


def gaussian_window(path, window_id):
    with _lock:
        handle = _entry(path)['file']
        return handle[f'w{window_id:06d}']['matrix'][:]


def ice_window(path, chrom, start, end):
    with _lock:
        entry = _entry(path)
        if 'reader' not in entry:
            # Passing the open group makes Cooler's internal open_hdf5 context
            # reuse this handle instead of opening the file for every fetch.
            entry['cooler'] = cooler.Cooler(entry['file'])
            group = entry['file']
            if 'weight' not in group['bins']:
                raise ValueError("No column 'bins/weight' found. Calculate balancing weights first.")
            # This is the same reader, engine and multiplication used by
            # cooler.api.matrix. Cache the immutable CSR offsets, dataset
            # handles and weights instead of reloading them for every window.
            pixels = {name: group['pixels'][name] for name in group['pixels']}
            entry['reader'] = CSRReader(pixels, group['indexes/bin1_offset'][:])
            entry['weights'] = group['bins/weight'][:]
            entry['engine'] = (FillLowerRangeQuery2D
                               if entry['cooler'].storage_mode == 'symmetric-upper'
                               else DirectRangeQuery2D)
        first, last = entry['cooler'].extent(f'{chrom}:{start}-{end}')
        matrix = entry['engine'](entry['reader'], 'count',
                                 (first, last, first, last), 10000000).to_array()
        bias = entry['weights'][first:last]
        return matrix * np.outer(bias, bias)


atexit.register(close_all)
