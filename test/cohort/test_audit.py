from pathlib import Path
import sys
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))


def test_header_only_is_not_an_is_result(tmp_path):
    from audit_cohort import validate_table
    p = tmp_path / "table.tsv"
    p.write_text("chrom\tIS\n")
    assert validate_table(p, ("chrom", "IS"), allow_empty=True) == 0
    with pytest.raises(ValueError, match="empty"):
        validate_table(p, ("chrom", "IS"), allow_empty=False)
    p.write_text("chrom\twrong\nA\t1\n")
    with pytest.raises(ValueError, match="columns"):
        validate_table(p, ("chrom", "IS"), allow_empty=True)


def test_is_requires_all_chromosomes_and_scales(tmp_path):
    from audit_cohort import check_is
    p = tmp_path / "IS/S/S_IS.tsv"
    p.parent.mkdir(parents=True)
    p.write_text("chrom\tviewpoint\tIS_distance\tIS\nc1\t0\t32000\t1\n")
    assert check_is("S", tmp_path, ["c1"], [32000])
    m = tmp_path / "cworld_insulation/S/S__c1.is_manifest.tsv"
    m.parent.mkdir(parents=True)
    m.write_text("32000\tc1.bg\n")
    (m.parent / "c1.bg").write_text("c1\t0\t4000\t1\n")
    assert check_is("S", tmp_path, ["c1"], [32000]) == []
    assert check_is("S", tmp_path, ["c1", "c2"], [32000])
    assert check_is("S", tmp_path, ["c1"], [32000, 60000])


def test_done_marker_does_not_hide_missing_h5(tmp_path):
    from audit_cohort import check_prepare
    p = tmp_path / "window_scales/r4000/w25/logs/windows/S.done"
    p.parent.mkdir(parents=True)
    p.touch()
    problems = check_prepare("S", tmp_path, dict(chroms=["c1"], resolution=4000, window_analysis=dict(window_bins=[25])))
    assert any("gaussian.h5" in x for x in problems)
