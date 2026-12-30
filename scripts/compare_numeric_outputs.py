"""Compare numerical output files by content: tables by text, .npz and .h5 by the arrays they hold.

Container bytes (compression, time stamps) are not compared. Large arrays are read in pieces.
"""
import hashlib
from itertools import zip_longest
import zipfile

import h5py

PIECE = 2 ** 24


def compare_tables(a, b):
    """Differing cells per column; the text has to be equal, not only the numbers."""
    old, new = ([line.split("\t") for line in path.read_text().splitlines()] for path in (a, b))
    if old == new:
        return [] if a.read_bytes() == b.read_bytes() else ["line ends differ"]
    if len(old) != len(new) or old[:1] != new[:1]:
        return [f"shape or header: {len(old)} and {len(new)} lines"]
    counts, first = {}, {}
    for number, (x, y) in enumerate(zip(old, new), 1):
        for column, (left, right) in enumerate(zip_longest(x, y)):
            if left != right:
                name = old[0][column] if column < len(old[0]) else f"column {column + 1}"
                counts[name] = counts.get(name, 0) + 1
                first.setdefault(name, f"line {number}: {left} and {right}")
    return [f"column {name}: {count} cells, first {first[name]}" for name, count in counts.items()]


def compare_npz(a, b):
    """Every member is an .npy file: header (type, shape) and raw values, NaN included."""
    found = []
    with zipfile.ZipFile(a) as old, zipfile.ZipFile(b) as new:
        names = [sorted(z.namelist()) for z in (old, new)]
        if names[0] != names[1]:
            return [f"arrays {names[0]} and {names[1]}"]
        for name in names[0]:
            with old.open(name) as x, new.open(name) as y:
                offset = 0
                while True:
                    left, right = x.read(PIECE), y.read(PIECE)
                    if left != right:
                        found.append(f"array {name}: differs after byte {offset}")
                        break
                    if not left:
                        break
                    offset += len(left)
    return found


def h5_digests(path):
    result = {}

    def visit(name, item):
        attributes = [(key, repr(value)) for key, value in sorted(item.attrs.items())]
        if isinstance(item, h5py.Dataset):
            data = item[()]
            content = data.tobytes() if hasattr(data, "tobytes") and item.dtype.kind != "O" else repr(data).encode()
            result[name] = (item.shape, str(item.dtype), attributes, hashlib.sha256(content).hexdigest())
        else:
            result[name] = attributes
    with h5py.File(path, "r") as handle:
        result["/"] = [(key, repr(value)) for key, value in sorted(handle.attrs.items())]
        handle.visititems(visit)
    return result


def compare_h5(a, b):
    old, new = h5_digests(a), h5_digests(b)
    wrong = sorted(name for name in old.keys() | new.keys() if old.get(name) != new.get(name))
    return [f"{len(wrong)} of {len(old)} objects differ, first {wrong[:3]}"] if wrong else []


COMPARISONS = {".tsv": compare_tables, ".npz": compare_npz, ".h5": compare_h5}


def compare_folders(reference, candidate, folders):
    """(number of files compared, {relative path: differences})"""
    names = {str(path.relative_to(root)) for root in (reference, candidate) for folder in folders
             for path in (root / folder).rglob("*") if path.is_file()}
    differences = {}
    for name in sorted(names):
        a, b = reference / name, candidate / name
        if not (a.is_file() and b.is_file()):
            differences[name] = ["only in the " + ("candidate" if b.is_file() else "reference")]
            continue
        found = COMPARISONS[a.suffix](a, b)
        if found:
            differences[name] = found
    return len(names), differences
