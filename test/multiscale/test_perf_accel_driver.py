"""The expected files of the pair job, and the comparison of test outcomes by name."""
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from perf_accel_stage_a import compare_suites, pair_files


def test_every_file_of_the_pair_is_listed_once():
    files, folders = pair_files(dict(pair_id="a_vs_b", sample_a="a", sample_b="b"))
    assert len(files) == len(set(files)) == 86
    kinds = Counter("window_compare" if "/window_compare/" in f else f.split("/")[0] for f in files)
    assert kinds == {"expected": 4, "oe": 2, "window_scales": 60, "window_compare": 20}
    assert {str(Path(f).parent) for f in files} == set(folders)


def test_suites_are_compared_by_name():
    before = {"a": ["passed", ""], "b": ["failed", "x"], "c": ["error", ""], "d": ["skipped", ""]}
    assert compare_suites(before, {**before, "e": ["passed", ""]})["ok"]
    # As many failures as before, but another test.
    swapped = compare_suites(before, {**before, "a": ["failed", "y"], "b": ["passed", ""]})
    assert not swapped["ok"] and swapped["only_after_is_bad"] == ["a"] and swapped["only_before_is_bad"] == ["b"]
    assert swapped["changed_status"] == {"a": ["passed", "failed", "y"], "b": ["failed", "passed", ""]}
    assert compare_suites(before, {k: v for k, v in before.items() if k != "a"})["gone"] == ["a"]
    assert compare_suites(before, {**before, "e": ["error", ""]})["new_tests_bad"] == ["e"]
