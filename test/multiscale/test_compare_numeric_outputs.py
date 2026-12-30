"""Content comparison of tables, .npz and .h5: equal despite another container, and every change is seen."""
from pathlib import Path
import sys

import h5py
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from compare_numeric_outputs import compare_folders

VALUES = np.array([[1.0, np.nan], [0.0, 3.5]])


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
    assert compare_folders(tmp_path / "a", tmp_path / "b", ["x"]) == (3, {})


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
    _, differences = compare_folders(tmp_path / "a", tmp_path / "b", ["x"])
    assert differences.keys() == files and all(differences.values())


def test_table_differences_name_the_column(tmp_path):
    write(tmp_path / "a")
    write(tmp_path / "b", table="a\tb\n1\t2\n3\t5\n")
    assert compare_folders(tmp_path / "a", tmp_path / "b", ["x"])[1] == {
        "x/t.tsv": ["column b: 1 cells, first line 3: 4 and 5"]}
