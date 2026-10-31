from pathlib import Path
import sys

import h5py
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))


def test_pairs_are_complete_and_unique():
    from cohort_catalog import build_pairs, split_pairs
    pairs = build_pairs([f"S{i:03d}" for i in range(301)])
    assert len(pairs) == len({p["name"] for p in pairs}) == 45150
    assert all(p["sample_a"] < p["sample_b"] for p in pairs)
    assert [len(b) for b in split_pairs(pairs, 100)] == [100] * 451 + [50]
    assert build_pairs(["L134", "H1398"]) == [dict(name="H1398_vs_L134", sample_a="H1398", sample_b="L134")]


def test_duplicates_and_unsafe_ids_fail():
    from cohort_catalog import build_pairs
    for ids in [["A", "A"], ["A_vs_B", "C"], ["../A", "B"]]:
        with pytest.raises(ValueError):
            build_pairs(ids)


def make_mcool(path, length=16000):
    with h5py.File(path, "w") as f:
        for res in (4000, 8000, 20000):
            g = f.create_group(f"resolutions/{res}/chroms")
            g.create_dataset("name", data=[b"HC04_A01"])
            g.create_dataset("length", data=[length])


def test_reference_mismatch_fails(tmp_path):
    from cohort_catalog import discover_samples
    make_mcool(tmp_path / "A.mcool")
    make_mcool(tmp_path / "B.mcool", 20000)
    with pytest.raises(ValueError, match="reference"):
        discover_samples(tmp_path)


def test_discovery_and_stable_write(tmp_path):
    from cohort_catalog import discover_samples, write_stable
    make_mcool(tmp_path / "B.mcool")
    make_mcool(tmp_path / "A.mcool")
    frame = discover_samples(tmp_path)
    assert frame.sample_id.tolist() == ["A", "B"]
    target = tmp_path / "index.txt"
    write_stable(target, "abc\n")
    stamp = target.stat().st_mtime_ns
    write_stable(target, "abc\n")
    assert target.stat().st_mtime_ns == stamp
