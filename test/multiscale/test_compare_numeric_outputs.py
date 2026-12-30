"""Content comparison of tables, .npz and .h5: equal despite another container, and every change is seen."""
from pathlib import Path
import sys

import h5py
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from compare_numeric_outputs import compare_files

VALUES = np.array([[1.0, np.nan], [0.0, 3.5]])
FILES = ["x/t.tsv", "x/m.npz", "x/h.h5"]


def compare(tmp_path, files=FILES):
    return compare_files(tmp_path / "a", tmp_path / "b", files, ["x"])


def write(root, table="a\tb\n1\t2\n3\t4\n", values=VALUES, compress=False, group="w0", extra=False):
    (root / "x").mkdir(parents=True)
    (root / "x/t.tsv").write_text(table)
    (np.savez_compressed if compress else np.savez)(root / "x/m.npz", data=values)
    with h5py.File(root / "x/h.h5", "w") as handle:
        handle.create_dataset(f"{group}/matrix", data=values, compression="gzip" if compress else None)
        handle[f"{group}/start"] = 7
    if extra:
        (root / "x/more.tsv").write_text("a\n")


def test_container_does_not_matter(tmp_path):
    write(tmp_path / "a")
    write(tmp_path / "b", compress=True)
    assert (tmp_path / "a/x/m.npz").read_bytes() != (tmp_path / "b/x/m.npz").read_bytes()
    assert compare(tmp_path) == (3, {})


@pytest.mark.parametrize("change, files", [
    (dict(table="a\tb\n1\t2\n3\t5\n"), {"x/t.tsv"}), (dict(table="a\tb\n1\t2\n"), {"x/t.tsv"}),
    (dict(table="a\tb\n1\t2\n3\t4"), {"x/t.tsv"}), (dict(extra=True), {"x/more.tsv"}), (dict(group="w1"), {"x/h.h5"}),
    (dict(values=np.nextafter(VALUES, 9)), {"x/m.npz", "x/h.h5"}),
    (dict(values=VALUES.astype(np.float32)), {"x/m.npz", "x/h.h5"}),
    (dict(values=np.array([[1.0, np.nan], [-0.0, 3.5]])), {"x/m.npz", "x/h.h5"}),
])
def test_every_change_is_reported(tmp_path, change, files):
    write(tmp_path / "a")
    write(tmp_path / "b", **change)
    _, differences = compare(tmp_path)
    assert differences.keys() == files and all(differences.values())


def test_table_differences_name_the_column(tmp_path):
    write(tmp_path / "a")
    write(tmp_path / "b", table="a\tb\n1\t2\n3\t5\n")
    assert compare(tmp_path)[1] == {
        "x/t.tsv": ["column b: 1 cells, first line 3: 4 and 5"]}


def test_missing_and_unexpected_files_are_reported_on_both_sides(tmp_path):
    for root in "ab":
        write(tmp_path / root)
    count, found = compare(tmp_path, [*FILES, "x/absent.tsv", "y/absent.h5"])
    assert count == 3 and found == {name: ["missing in the reference", "missing in the candidate"]
                                    for name in ("x/absent.tsv", "y/absent.h5")}
    assert compare(tmp_path, FILES[1:])[1] == {"x/t.tsv": ["unexpected in the reference", "unexpected in the candidate"]}
    (tmp_path / "a/x/t.tsv").unlink()
    assert compare(tmp_path)[1] == {"x/t.tsv": ["missing in the reference"]}
    for wrong in ([], ["x/t.tsv", "x/t.tsv"]):
        with pytest.raises(ValueError):
            compare(tmp_path, wrong)


@pytest.mark.parametrize("table", ["", "a\tb\n", "a\tb\n\n"])
def test_tables_without_rows_fail(tmp_path, table):
    for root in "ab":
        write(tmp_path / root, table=table)
    assert compare(tmp_path)[1] == {"x/t.tsv": ["empty in the reference", "empty in the candidate"]}


def test_arrays_without_values_fail(tmp_path):
    for root in "ab":
        write(tmp_path / root, values=np.empty((0, 2)))
    assert compare(tmp_path)[1].keys() == {"x/m.npz", "x/h.h5"}
    for root in "ab":
        np.savez(tmp_path / root / "x/m.npz")
        with h5py.File(tmp_path / root / "x/h.h5", "w") as handle:
            handle.create_group("w0")
    assert compare(tmp_path)[1].keys() == {"x/m.npz", "x/h.h5"}


def long_array(middle):
    values = np.arange(5000.0)
    values[2500] = middle
    return values


@pytest.mark.parametrize("old, new", [
    (long_array(1.0), long_array(2.0)), ("x" * 5000 + "a" + "x" * 5000, "x" * 5000 + "b" + "x" * 5000),
    (["a"] * 3000, ["a"] * 1500 + ["b"] + ["a"] * 1499), (np.float64(1), np.float32(1)), (1 / 3, np.nextafter(1 / 3, 1)),
    (["ab", "c"], ["a", "bc"]), (b"a", "a"),
])
@pytest.mark.parametrize("place", ["root", "group", "dataset", "values"])
def test_long_attributes_and_strings_are_compared_in_full(tmp_path, old, new, place):
    def put(root, value):
        with h5py.File(tmp_path / root / "x/h.h5", "a") as handle:
            if place == "values":
                handle["w0/extra"] = value
            else:
                {"root": handle, "group": handle["w0"], "dataset": handle["w0/matrix"]}[place].attrs["note"] = value
    for root in "ab":
        write(tmp_path / root)
    put("a", old)
    put("b", new)
    assert compare(tmp_path)[1].keys() == {"x/h.h5"}
    write(tmp_path / "same/a")
    write(tmp_path / "same/b")
    put("same/a", old)
    put("same/b", old)
    assert compare(tmp_path / "same") == (3, {})


def test_links_are_compared(tmp_path):
    for root, target in (("a", "/w0/matrix"), ("b", "/w0/start")):
        write(tmp_path / root)
        with h5py.File(tmp_path / root / "x/h.h5", "a") as handle:
            handle["link"] = h5py.SoftLink(target)
    assert compare(tmp_path)[1].keys() == {"x/h.h5"}
