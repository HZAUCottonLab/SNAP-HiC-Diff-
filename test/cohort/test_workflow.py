from pathlib import Path
import sys
import pandas as pd
import yaml
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))


def test_authoritative_manifest_wins_over_legacy(tmp_path, monkeypatch):
    from cohort_catalog import read_catalog
    monkeypatch.chdir(tmp_path)
    (tmp_path / "data").mkdir()
    pd.DataFrame([dict(sample_id="OLD", cool_uri="old")]).to_csv(tmp_path / "data/manifest_mcool.tsv", sep="\t", index=False)
    new = tmp_path / "new.tsv"
    pd.DataFrame([dict(sample_id=s, cool_uri=s + ".mcool") for s in ["A", "B", "C"]]).to_csv(new, sep="\t", index=False)
    pairs = tmp_path / "pairs.yaml"
    pairs.write_text(yaml.safe_dump(dict(comparisons=[dict(name="A_vs_C", sample_a="A", sample_b="C")])))
    samples, _, lookup = read_catalog(dict(mcool_manifest=str(new), window_compare=dict(pairs_file=str(pairs))))
    assert set(samples) == {"A", "B", "C"}
    assert lookup == {"A_vs_C": ("A", "C")}


def test_is_targets_are_shared():
    from cohort_targets import stage_targets
    assert stage_targets("is", ["H1387", "L001"], [], dict(outdir="/results")) == [
        "/results/IS/H1387/H1387_IS.tsv", "/results/IS/L001/L001_IS.tsv"]


def test_prepare_has_no_comparison_outputs():
    from cohort_targets import stage_targets
    config = dict(outdir="/results", resolution=4000, window_analysis=dict(window_bins=[25, 50]))
    targets = stage_targets("prepare", ["A"], ["A_vs_B"], config)
    assert "/results/logs/oe/A.done" in targets
    assert "/results/window_scales/r4000/w25/logs/windows/A.done" in targets
    assert "/results/tad_boundaries/A.multires.unified.boundaries.tsv" in targets
    assert not any("A_vs_B" in item for item in targets)


def test_pair_targets_include_final_classification_and_batch_plots():
    from cohort_targets import stage_targets
    targets = stage_targets("compare", [], ["A_vs_B"], dict(outdir="/r", resolution=4000))
    assert "/r/multiscale/r4000/A_vs_B/is_change/A_vs_B_is_change_loci.boundary_annotated.tsv" in targets
    assert "/r/multiscale/r4000/A_vs_B/is_change/locus_heatmaps/prune_report.tsv" in targets
    assert not any("knn_significant_heatmap" in item for item in targets)
