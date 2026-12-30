import json
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts/compare_is_backends.py"
NAMES = [f"s__c--is{d}1--nt0--ids1--ss1--immean.insulation.bedGraph" for d in range(10)]
MANIFEST, MERGED = "cworld_insulation/s/s__c.is_manifest.tsv", "IS/s/s_IS.tsv"
BED = f"cworld_insulation/s/{NAMES[3]}"


def tree(root):
    folder = root / "cworld_insulation/s"
    folder.mkdir(parents=True)
    (root / "IS/s").mkdir(parents=True)
    for name in NAMES:
        path = str(folder / name).removesuffix(".bedGraph")
        (folder / name).write_text(f"track type=bedGraph name='{path}' description='{path} - insutation score' x=1\n"
                                   "c\t0\t4000\tNA\nc\t4000\t8000\t0.5\nc\t8000\t9000\t-1.25\n")
    (root / MANIFEST).write_text("".join(f"{d}\t{name}\n" for d, name in enumerate(NAMES)))
    (root / MERGED).write_text("chrom\tviewpoint\tIS_distance\tIS\nc\t0\t0\t0.5\n")


def compare(tmp_path):
    done = subprocess.run([sys.executable, "-B", str(SCRIPT), "--reference", str(tmp_path / "a"), "--candidate",
                           str(tmp_path / "b"), "--samples", "s"], capture_output=True, text=True)
    return done.returncode, json.loads(done.stdout)


@pytest.fixture
def trees(tmp_path):
    tree(tmp_path / "a")
    tree(tmp_path / "b")
    return tmp_path


def test_accepts_files_that_differ_only_in_the_track_path(trees):
    code, report = compare(trees)
    assert code == 0 and report["identical"] and report["files_compared"] == 12
    assert report["rows_compared"] == 10 * 3 + 10 + 2


@pytest.mark.parametrize("file, old, new, rows", [
    (BED, "0.5", "0.50", 1), (BED, "c\t0\t", "d\t0\t", 1), (BED, "\t9000", "\t9001", 1), (BED, "c\t4000", "c\t4001", 1),
    (BED, "-1.25\n", "-1.25", 1), (BED, "-1.25\n", "-1.25\nc\t1\t2\t3\n", 1), (BED, "x=1", "x=2", 1),
    (BED, "NA", "", 1), (MANIFEST, "0\ts", "00\ts", 1), (MERGED, "0.5", "0.5000000000000001", 1),
])
def test_reports_every_kind_of_difference(trees, file, old, new, rows):
    path = trees / "b" / file
    path.write_text(path.read_text().replace(old, new, 1))
    code, report = compare(trees)
    assert code == 1 and not report["identical"]
    (found,) = report["differences"]
    assert found["file"] == file and found["rows"] == rows and found["examples"]


def test_swapped_manifest_rows_and_missing_files_are_differences(trees):
    path = trees / "b" / MANIFEST
    lines = path.read_text().splitlines(keepends=True)
    path.write_text("".join([lines[1], lines[0], *lines[2:]]))
    (trees / "b" / MERGED).unlink()
    code, report = compare(trees)
    assert code == 1
    assert {d["file"]: d["rows"] for d in report["differences"]} == {MANIFEST: 2, MERGED: None}


def test_a_name_that_disagrees_with_the_track_line_is_a_difference(trees):
    path = trees / "b" / BED
    path.write_text(path.read_text().replace("--is31--", "--is41--"))
    code, report = compare(trees)
    assert code == 1 and report["differences"][0]["file"] == BED


def test_nothing_to_compare_is_a_failure(tmp_path):
    for root in "ab":
        (tmp_path / root).mkdir()
    code, report = compare(tmp_path)
    assert code == 1 and not report["identical"]
