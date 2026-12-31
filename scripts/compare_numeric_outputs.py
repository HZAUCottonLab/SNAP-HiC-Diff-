"""Compare numerical output files by content: tables by text, .npz and .h5 by the arrays they hold.

The caller names every file it expects. Missing, unexpected and empty files are differences, also when both sides
agree. Container bytes (compression, time stamps) are not compared. Large arrays are read in pieces.

A table with only a header counts as empty. The one exception is the gap table (`*_gaps.tsv`) with exactly the header
of compute_gap_qc.py, which writes it when a chromosome has no gap. If the window table (`*_window_qc.tsv`) is beside a
gap table, its n_gaps have to add up to the rows of the gap table on each side.
"""
import hashlib
from itertools import zip_longest
import zipfile

import h5py
import numpy as np

PIECE = 2 ** 24
NO_GAPS = b"sample\tchrom\tbin_start\tbin_end\twindow_id\twindow_start\twindow_end\n"


def empty_sides(is_empty, a, b):
    return [f"empty in the {side}" for side, path in (("reference", a), ("candidate", b)) if is_empty(path)]


def compare_tables(a, b):
    """Differing cells per column; the text has to be equal, not only the numbers."""
    old, new = ([line.split("\t") for line in path.read_text().splitlines()] for path in (a, b))
    empty = empty_sides(table_is_empty, a, b) + [
        f"{problem} in the {side}" for side, path in (("reference", a), ("candidate", b)) for problem in lost_gaps(path)]
    if old == new:
        return empty + ([] if a.read_bytes() == b.read_bytes() else ["line ends differ"])
    if len(old) != len(new) or old[:1] != new[:1]:
        return empty + [f"shape or header: {len(old)} and {len(new)} lines"]
    counts, first = {}, {}
    for number, (x, y) in enumerate(zip(old, new), 1):
        for column, (left, right) in enumerate(zip_longest(x, y)):
            if left != right:
                name = old[0][column] if column < len(old[0]) else f"column {column + 1}"
                counts[name] = counts.get(name, 0) + 1
                first.setdefault(name, f"line {number}: {left} and {right}")
    return [f"column {name}: {count} cells, first {first[name]}" for name, count in counts.items()]


def table_is_empty(path):
    if path.name.endswith("_gaps.tsv") and path.read_bytes() == NO_GAPS:
        return False
    return not any(line.strip() for line in path.read_text().splitlines()[1:])


def lost_gaps(path):
    """One text if the window table beside a gap table counts another number of gaps, otherwise none."""
    windows = path.with_name(path.name.removesuffix("_gaps.tsv") + "_window_qc.tsv")
    if not path.name.endswith("_gaps.tsv") or not windows.is_file():
        return []
    lines = [line.split("\t") for line in windows.read_text().splitlines()]
    if not lines or "n_gaps" not in lines[0]:
        return ["no n_gaps in the window table"]
    column, rows = lines[0].index("n_gaps"), max(0, len(path.read_text().splitlines()) - 1)
    counted = sum(int(line[column]) for line in lines[1:])
    return [] if counted == rows else [f"{rows} rows, but n_gaps in the window table adds up to {counted}"]


def compare_npz(a, b):
    """Every member is an .npy file: header (type, shape) and raw values, NaN included."""
    found = empty_sides(npz_is_empty, a, b)
    with zipfile.ZipFile(a) as old, zipfile.ZipFile(b) as new:
        names = [sorted(z.namelist()) for z in (old, new)]
        if names[0] != names[1]:
            return found + [f"arrays {names[0]} and {names[1]}"]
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


def npz_is_empty(path):
    """No array, or one without values."""
    sizes = []
    with zipfile.ZipFile(path) as archive:
        for name in archive.namelist():
            with archive.open(name) as member:
                version = np.lib.format.read_magic(member)
                read = np.lib.format.read_array_header_1_0 if version == (1, 0) else \
                    np.lib.format.read_array_header_2_0
                sizes.append(np.prod(read(member)[0], dtype=np.int64))
    return not sizes or min(sizes) == 0


# ── HDF5 ─────────────────────────────────────────────────────────────────────

def describe_type(dtype):
    """str() of a type hides what h5py keeps beside it: strings, variable length, enumerations."""
    enum = h5py.check_enum_dtype(dtype)
    vlen = h5py.check_vlen_dtype(dtype)
    fields = [(name, describe_type(dtype[name])) for name in dtype.names or ()]
    return repr((dtype.str, str(dtype), h5py.check_string_dtype(dtype), vlen and str(vlen),
                 enum and sorted(enum.items()), fields))


def add(digest, value):
    """Feed a value into the digest completely; every piece carries its length, so no two values look alike."""
    def piece(kind, content):
        digest.update(f"{kind}:{len(content)}:".encode())
        digest.update(content)
    if isinstance(value, h5py.Empty):
        piece("empty", describe_type(value.dtype).encode())
    elif isinstance(value, (np.ndarray, np.generic)):
        value = np.asarray(value)
        piece("array", f"{describe_type(value.dtype)} {value.shape}".encode())
        if not value.dtype.hasobject:
            piece("values", np.ascontiguousarray(value).tobytes())
        elif value.dtype.names:
            for name in value.dtype.names:
                add(digest, value[name])
        else:
            for element in value.ravel():
                add(digest, element)
    elif isinstance(value, str):
        piece("str", value.encode("utf-8", "surrogateescape"))
    elif isinstance(value, bytes):
        piece("bytes", value)
    else:
        raise TypeError(f"cannot compare an HDF5 value of type {type(value).__name__}")


def describe(item):
    """(kind, number of values or None, digest of attributes, type, shape and values)"""
    digest = hashlib.sha256()
    for key in sorted(item.attrs):
        add(digest, f"{key} {describe_type(item.attrs.get_id(key).dtype)}")
        add(digest, item.attrs[key])
    if isinstance(item, h5py.Dataset):
        add(digest, f"dataset {describe_type(item.dtype)} {item.shape}")
        add(digest, item[()])
    size = (item.size or 0) if isinstance(item, h5py.Dataset) else None
    return type(item).__name__, size, digest.hexdigest()


def h5_objects(path):
    """{name: description} of every group, dataset and link"""
    result = {}

    def walk(name, group):
        result[name or "/"] = describe(group)
        for key in group:
            link, child = group.get(key, getlink=True), f"{name}/{key}"
            if not isinstance(link, h5py.HardLink):
                result[child] = (type(link).__name__, None, getattr(link, "filename", None), link.path)
            elif isinstance(item := group[key], h5py.Group):
                walk(child, item)
            else:
                result[child] = describe(item)
    with h5py.File(path, "r") as handle:
        walk("", handle)
    return result


def no_values(objects):
    """No dataset, or one without values."""
    sizes = [size for _, size, *_ in objects.values() if size is not None]
    return not sizes or min(sizes) == 0


def compare_h5(a, b):
    old, new = h5_objects(a), h5_objects(b)
    wrong = sorted(name for name in old.keys() | new.keys() if old.get(name) != new.get(name))
    found = empty_sides(lambda path: no_values(old if path == a else new), a, b)
    return found + ([f"{len(wrong)} of {len(old)} objects differ, first {wrong[:3]}"] if wrong else [])


COMPARISONS = {".tsv": compare_tables, ".npz": compare_npz, ".h5": compare_h5}


def compare_files(reference, candidate, expected, folders):
    """(number of files compared, {relative path: differences})

    `expected` lists every relative path; `folders` may hold nothing else.
    """
    expected = [str(name) for name in expected]
    if not expected or len(set(expected)) != len(expected):
        raise ValueError("the list of expected files is empty or repeats a file")
    compared, differences = 0, {}
    for name in sorted(expected):
        paths = reference / name, candidate / name
        problems = [f"missing in the {side}" for side, path in zip(("reference", "candidate"), paths)
                    if not path.is_file()]
        if not problems:
            compared += 1
            problems = COMPARISONS[paths[0].suffix](*paths)
        if problems:
            differences[name] = problems
    for side, root in (("reference", reference), ("candidate", candidate)):
        for folder in folders:
            for path in sorted((root / folder).rglob("*")):
                name = str(path.relative_to(root))
                if not path.is_dir() and name not in expected:
                    differences.setdefault(name, []).append(f"unexpected in the {side}")
    return compared, differences
