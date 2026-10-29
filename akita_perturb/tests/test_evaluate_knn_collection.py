"""Regression coverage for real KNN output and optional final union scoring."""
import os
import sys

import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from akita_perturb.scripts import evaluate as ev


KNN_METRICS = ("MSE", "d_SSIM", "d_Spearman", "tw_score", "d_NCC")


def _fixture(tmp_path):
    run = tmp_path / "runs"
    truth = tmp_path / "truth"
    truth.mkdir()
    index = tmp_path / "index.tsv"
    keys = [("L0", "ctcf_insert"), ("L1", "ctcf_insert"),
            ("L0", "ctcf_delete"), ("L0", "random_delete"),
            ("L0", "identity"), ("L0", "random_insert")]
    rows = []
    metrics = pd.DataFrame({
        "chrom": ["chr1", "chr1"], "window_id": [0, 1],
        "window_start": [0, 1000], "window_end": [100, 1100],
        "MSE": [0.5, 0.1], "tw_pvalue": [0.001, 1.0],
    })
    for locus, cls in keys:
        name = f"{locus}__{cls}__ctrl_vs_pert"
        folder = run / "window_scales" / "r4096" / "w25" / "window_compare" / name
        folder.mkdir(parents=True)
        metrics.assign(comparison=name).to_csv(
            folder / f"{name}_window_pair_metrics.tsv", sep="\t", index=False)
        for arm in ("ctrl", "pert"):
            rows.append(dict(locus_id=locus, perturbation=cls, arm=arm,
                             sample_id=f"{locus}__{cls}__{arm}"))
        if cls in ev.SCORED_CLASSES:
            pd.DataFrame([dict(chrom="chr1", start=10, end=90,
                               row_effect_max=0.3)]).to_csv(
                truth / f"{locus}__{cls}.tsv", sep="\t", index=False)
    pd.DataFrame(rows).to_csv(index, sep="\t", index=False)
    return run, truth, index, keys


def test_collection_joins_reordered_knn_windows_to_truth_for_all_five_scores(tmp_path):
    run, truth, index, keys = _fixture(tmp_path)
    knn = run / "window_scales" / "r4096"
    for locus, cls in keys:
        if cls not in ev.SCORED_CLASSES:
            continue
        name = f"{locus}__{cls}__ctrl_vs_pert"
        folder = knn / "w25" / "knn_empirical_pvalue" / name
        folder.mkdir(parents=True)
        # Production schema deliberately has no truth labels or class metadata.
        frame = pd.DataFrame(dict(chrom=["chr1", "chr1"], window_id=[1, 0],
                                  window_start=[1000, 0], window_end=[1100, 100],
                                  comparison=[name, name], resolution_bp=[4096, 4096],
                                  window_bins=[25, 25]))
        for metric in KNN_METRICS:
            frame[f"{metric}_empirical_pvalue"] = [1.0, 0.001]
        frame.to_csv(folder / f"{name}_knn_enriched.tsv", sep="\t", index=False)
    collected = ev.collect(str(run), str(truth), knn_dir=str(knn), pad_bp=0)
    rows = pd.DataFrame(collected["calibration"])
    assert set(rows["metric"]) == set(KNN_METRICS)
    assert set(rows["perturbation"]) == set(ev.SCORED_CLASSES)
    assert set(rows["scale"]) == {"w25"}
    assert rows.loc[rows.window_start.eq(0), "truth_effect"].eq(0.3).all()
    assert rows.loc[rows.window_start.eq(1000), "truth_effect"].isna().all()
    table = ev.table3_calibration(collected["calibration"])
    assert table.n_windows.sum() == 4 * 2 * 5
    assert table.n_hits.sum() == 4 * 5
    assert table.loc[table.bin_lo.eq(0.5), "observed_hit_rate"].eq(0).all()


def _candidate_fixture(tmp_path):
    run, truth, index, keys = _fixture(tmp_path)
    candidate_dir = run / "multiscale" / "r4096"
    for locus, cls in keys:
        if cls == "random_insert":
            continue
        folder = candidate_dir / f"{locus}__{cls}__ctrl_vs_pert"
        folder.mkdir(parents=True)
        records = []
        if cls == "ctcf_insert":
            records = [dict(region_id=1, chrom="chr1", region_start=0, region_end=100)]
        elif cls == "random_delete":
            records = [dict(region_id=1, chrom="chr1", region_start=1000, region_end=1100)]
        pd.DataFrame(records, columns=["region_id", "chrom", "region_start", "region_end"]).to_csv(
            folder / "candidate_union.tsv", sep="\t", index=False)
    return run, truth, index, candidate_dir


def _write_candidates(run, truth, index, candidate_dir, out):
    return ev.write_tables(str(run), str(truth), str(out), index=str(index),
                           candidate_dir=str(candidate_dir), pad_bp=0)


def test_final_candidates_have_separate_class_denominators_and_locus_null_fpr(tmp_path):
    run, truth, index, candidates = _candidate_fixture(tmp_path)
    paths = _write_candidates(run, truth, index, candidates, tmp_path / "scores")
    assert [os.path.basename(p) for p in paths[:4]] == list(ev.TABLES)
    table = pd.read_csv(tmp_path / "scores" / "candidate_union_scores.csv").set_index("perturbation")
    assert set(table.index) == set(ev.SCORED_CLASSES)
    assert table.loc["ctcf_insert", "n_loci_expected"] == 2
    assert table.loc["ctcf_delete", "n_loci_expected"] == 1
    assert set(table.status) == {"complete"}
    assert table.loc["ctcf_insert", "precision"] == 1
    assert table.loc["ctcf_insert", "recall"] == 1
    assert table.loc["ctcf_delete", "n_candidates"] == 0
    assert table.loc["ctcf_delete", "n_regions_missed"] == 1
    assert table.loc["random_delete", "n_candidates_miss"] == 1
    null = pd.read_csv(tmp_path / "scores" / "candidate_union_null_fpr.csv").iloc[0]
    assert null.n_loci == 1 and null.n_loci_flagged == 0 and null.fpr == 0
    # Union detections never change the existing window table.
    window = pd.read_csv(paths[0])
    assert set(window.scale) == {"w25"}
    assert "candidate_union" not in set(window.detector)


@pytest.mark.parametrize("problem", ["missing", "duplicate_rows", "duplicate_comparison", "missing_truth"])
def test_requested_candidate_scoring_refuses_incomplete_or_duplicate_inputs(tmp_path, problem):
    run, truth, index, candidates = _candidate_fixture(tmp_path)
    folder = candidates / "L0__ctcf_insert__ctrl_vs_pert"
    path = folder / "candidate_union.tsv"
    if problem == "missing":
        path.unlink()
    elif problem == "missing_truth":
        (truth / "L0__ctcf_insert.tsv").unlink()
    elif problem == "duplicate_comparison":
        other = candidates / "L0__ctcf_insert__another_pair"
        other.mkdir()
        (other / "candidate_union.tsv").write_text(path.read_text())
    else:
        frame = pd.read_csv(path, sep="\t")
        pd.concat([frame, frame], ignore_index=True).to_csv(path, sep="\t", index=False)
    with pytest.raises((ValueError, FileNotFoundError), match="(?i)missing|duplicate"):
        _write_candidates(run, truth, index, candidates, tmp_path / "scores")


def test_candidate_directory_cli_keeps_existing_outputs_and_adds_union_tables(tmp_path):
    run, truth, index, candidates = _candidate_fixture(tmp_path)
    out = tmp_path / "scores"
    assert ev.main(["--run", str(run), "--truth", str(truth), "--index", str(index),
                    "--candidate-dir", str(candidates), "--out", str(out), "--pad-bp", "0"]) == 0
    assert len(list(out.glob("*.csv"))) == 6
