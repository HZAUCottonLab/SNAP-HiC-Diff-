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


def compare(tmp_path, *extra):
    done = subprocess.run([sys.executable, "-B", str(SCRIPT), "--reference", str(tmp_path / "a"), "--candidate",
                           str(tmp_path / "b"), "--samples", "s", *extra], capture_output=True, text=True)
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


@pytest.mark.parametrize("file", [BED, MANIFEST, MERGED])
@pytest.mark.parametrize("kept_lines", [0, 1])
def test_files_without_data_fail_even_when_both_sides_agree(trees, file, kept_lines):
    if file == MANIFEST and kept_lines:
        pytest.skip("one manifest row is data")
    for root in "ab":
        path = trees / root / file
        path.write_text("".join(path.read_text().splitlines(keepends=True)[:kept_lines]))
    code, report = compare(trees)
    assert code == 1 and report["rows_compared"] >= 0
    assert file == MANIFEST or [d["file"] for d in report["differences"]] == [file]


@pytest.mark.parametrize("sides", ["a", "b", "ab"])
@pytest.mark.parametrize("file", ["cworld_insulation/s/s__d--is1--x.insulation.bedGraph", "cworld_insulation/s/note.txt",
                                  "IS/s/other_IS.tsv", "cworld_insulation/s/s__c--is99.insulation"])
def test_files_outside_the_manifest_are_reported(trees, sides, file):
    for root in sides:
        (trees / root / file).write_text("x\n")
    code, report = compare(trees)
    assert code == 1 and {d["file"] for d in report["differences"]} == {file}


@pytest.mark.parametrize("sides", ["a", "b", "ab"])
@pytest.mark.parametrize("file", [BED, MANIFEST, MERGED])
def test_missing_files_are_reported_on_either_side(trees, sides, file):
    for root in sides:
        (trees / root / file).unlink()
    code, report = compare(trees)
    assert code == 1 and report["differences"]


def test_what_each_backend_writes_beside_its_results_is_expected(trees):
    folder = "cworld_insulation/s"
    for suffix in ("", ".boundaries", ".boundaries.bed"):
        (trees / "a" / folder / NAMES[0].replace(".bedGraph", suffix)).write_text("x")
    (trees / "a" / folder / "s__c.log").write_text("x")
    (trees / "b" / folder / "s__c.backend.json").write_text("{}")
    (trees / "b/IS/s/s_IS.backend.json").write_text("{}")
    assert compare(trees)[0] == 0
    # The banded backend writes none of Perl's other files.
    (trees / "b" / folder / NAMES[0].replace(".bedGraph", "")).write_text("x")
    assert compare(trees)[0] == 1


@pytest.mark.parametrize("change", [
    lambda text, path: text.replace(f"description='{path} - ", "description='PATH - "),
    lambda text, path: text.replace(f"name='{path}'", "name='PATH'"),
    lambda text, path: text.replace(path, "PATH"),
    lambda text, path: text.replace(path, "/elsewhere/" + path.rsplit("/", 1)[1]),
    lambda text, path: text.replace(f"description='{path} - ", f"description='/elsewhere/{path.rsplit('/', 1)[1]} - "),
    lambda text, path: text.replace(" x=1", f" x='{path}'"),
    lambda text, path: text.replace("insutation", "insulation"),
])
def test_only_the_path_of_the_file_itself_may_differ(trees, change):
    path = trees / "b" / BED
    text = path.read_text()
    path.write_text(change(text, str(path).removesuffix(".bedGraph")))
    assert path.read_text() != text
    code, report = compare(trees)
    (found,) = report["differences"]
    assert code == 1 and found["file"] == BED and found["rows"] == 1


def test_moved_reference_files_need_their_first_folder(trees):
    for distance, name in enumerate(NAMES):
        path = trees / "a/cworld_insulation/s" / name
        path.write_text(path.read_text().replace(str(path.parent), f"/work/d{distance}"))
    assert compare(trees)[0] == 1
    assert compare(trees, "--reference-moved-from", "/work/d{distance}")[0] == 0
    assert compare(trees, "--reference-moved-from", "/work/e{distance}")[0] == 1


def test_expected_chromosomes_and_distances(trees):
    distances = [str(d) for d in range(10)]
    assert compare(trees, "--chroms", "c", "--distances", *distances)[0] == 0
    assert compare(trees, "--chroms", "c", "d")[0] == 1
    assert compare(trees, "--distances", *distances[:9])[0] == 1


def test_malformed_manifest_rows_fail_even_when_both_sides_agree(trees):
    for root in "ab":
        with open(trees / root / MANIFEST, "a") as handle:
            handle.write("11\n")
    assert compare(trees)[0] == 1
