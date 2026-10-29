"""Acceptance rejects lost Meltron identities and stale/substituted figures."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "akita_perturb/jobs"))
import support_v2_audit as audit

SETTINGS = dict(resolution_bp=4096, window_bins=25, window_size_bp=102400,
                step_bins=5, step_size_bp=20480)
METRICS = audit.KNN_SCORE_COLUMNS


def run_script(name, *args):
    subprocess.run([sys.executable, str(REPO / name), *map(str, args)],
                   check=True, capture_output=True, text=True)


def meltron_fixture(tmp_path, *, empty=False, existing_fdr=False, minimum=1):
    # The unchanged production preparer and merger create all source metadata.
    knn = pd.DataFrame([
        dict(SETTINGS, chrom="chr1", window_id=i + 1,
             window_start=i * 20480, window_end=i * 20480 + 102400,
             **{f"{metric}_empirical_pvalue": 1.0 if empty else p
                for metric in METRICS})
        for i, p in enumerate((.001, .002, .8))])
    # Production must respect already present FDR values, even if raw P is small.
    if existing_fdr:
        knn["MSE_empirical_FDR"] = [.9, .001, .9]
    source = tmp_path / "knn.tsv"
    knn.to_csv(source, sep="\t", index=False)
    prefix = tmp_path / "comparison"
    run_script("scripts/prepare_meltron_intervals.py", "--enriched", source,
               "--out", f"{prefix}_intervals.tsv", "--min-significant", minimum)
    intervals = pd.read_csv(f"{prefix}_intervals.tsv", sep="\t")
    for direction, column in (("decondensation", "melting_score"),
                              ("condensation", "compaction_score")):
        frame = intervals.copy()
        frame["start"] = frame.start // 4096 * 4096
        frame["end"] = frame.end // 4096 * 4096 + 4096
        frame[column] = np.nan  # Complete undefined outcomes are legitimate.
        frame.to_csv(f"{prefix}_{direction}.tsv", sep="\t", index=False)
    run_script("scripts/merge_meltron_scores.py", "--comparison", "comparison",
               "--decondensation", f"{prefix}_decondensation.tsv",
               "--condensation", f"{prefix}_condensation.tsv",
               "--interval-map", f"{prefix}_interval_map.tsv",
               "--out", f"{prefix}_meltron_merged.tsv")
    return knn, prefix


@pytest.mark.parametrize("empty,existing_fdr,minimum,expected", [
    (False, False, 1, 2), (True, False, 1, 0), (False, True, 5, 1)])
def test_complete_meltron_with_na_and_production_eligibility(
        tmp_path, empty, existing_fdr, minimum, expected):
    knn, prefix = meltron_fixture(tmp_path, empty=empty, existing_fdr=existing_fdr,
                                  minimum=minimum)
    totals = audit.meltron_coverage(knn, prefix, SETTINGS, minimum)
    assert totals == dict.fromkeys(("eligible", "interval_map", "intervals",
                                    "decondensation", "condensation", "merged"), expected)


@pytest.mark.parametrize("suffix", ["interval_map", "intervals", "decondensation",
                                    "condensation", "meltron_merged"])
@pytest.mark.parametrize("damage", ["missing", "duplicate", "header_only"])
def test_meltron_rejects_incomplete_or_duplicate_identities(tmp_path, suffix, damage):
    knn, prefix = meltron_fixture(tmp_path)
    path = Path(f"{prefix}_{suffix}.tsv")
    frame = pd.read_csv(path, sep="\t")
    if damage == "missing":
        frame = frame.iloc[1:]
    elif damage == "header_only":
        frame = frame.iloc[:0]
    else:
        frame = pd.concat([frame, frame.iloc[:1]], ignore_index=True)
    frame.to_csv(path, sep="\t", index=False)
    with pytest.raises(AssertionError):
        audit.meltron_coverage(knn, prefix, SETTINGS, 1)


@pytest.mark.parametrize("suffix,column", [
    ("interval_map", "interval_start"), ("interval_map", "window_id"),
    ("interval_map", "window_bins"), ("intervals", "end"),
    ("decondensation", "end"), ("condensation", "start"),
    ("meltron_merged", "window_start"), ("meltron_merged", "end"),
    ("meltron_merged", "n_significant_metrics")])
def test_meltron_rejects_wrong_source_and_vendor_coordinates(tmp_path, suffix, column):
    knn, prefix = meltron_fixture(tmp_path)
    path = Path(f"{prefix}_{suffix}.tsv")
    frame = pd.read_csv(path, sep="\t")
    frame.loc[0, column] += 1
    frame.to_csv(path, sep="\t", index=False)
    with pytest.raises(AssertionError):
        audit.meltron_coverage(knn, prefix, SETTINGS, 1)


@pytest.fixture
def rendered(tmp_path, monkeypatch):
    root = tmp_path / "support_v2"
    scores = root / "scores"
    scores.mkdir(parents=True)
    pd.DataFrame([dict(scale="w25", perturbation="ctcf_insert", detector="MSE",
                       n_loci=300, n_loci_expected=300, status="complete")]).to_csv(
        scores / audit.TABLES[0], index=False)
    pd.DataFrame([dict(scale="w25", perturbation="ctcf_insert", metric="MSE",
                       effect_bin="[0.02,0.10)", auroc=.7)]).to_csv(
        scores / audit.TABLES[1], index=False)
    pd.DataFrame([dict(scale="w25", perturbation="ctcf_insert", metric="MSE",
                       bin_lo=0.0, bin_hi=.01, n_windows=10, n_hits=2,
                       observed_hit_rate=.2, status="scored")]).to_csv(
        scores / audit.TABLES[2], index=False)
    run_script("akita_perturb/scripts/plot_benchmark.py", "--scores", scores)
    monkeypatch.setattr(audit, "ROOT", root)
    return root


def test_fresh_render_has_content_bound_inputs_and_four_figure_hashes(rendered):
    hashes = audit.figure_acceptance()
    assert len(hashes) == 4
    assert set(hashes) == {f"scores/figures/{stem}.{ext}"
                           for stem in ("effect_auroc_MSE", "knn_MSE_enrichment")
                           for ext in ("png", "pdf")}
    assert all(digest == hashlib.sha256((rendered / path).read_bytes()).hexdigest()
               for path, digest in hashes.items())


@pytest.mark.parametrize("name,column,value", [(audit.TABLES[0], "n_loci", 299),
    (audit.TABLES[1], "auroc", .8), (audit.TABLES[2], "observed_hit_rate", .3)])
def test_changed_score_content_with_same_row_count_is_rejected(rendered, name, column, value):
    path = rendered / "scores" / name
    frame = pd.read_csv(path)
    frame.loc[0, column] = value
    frame.to_csv(path, index=False)
    with pytest.raises(AssertionError, match="digest"):
        audit.figure_acceptance()


@pytest.mark.parametrize("stem", ["effect_auroc_MSE", "knn_MSE_enrichment"])
@pytest.mark.parametrize("ext", ["png", "pdf"])
def test_changed_figure_bytes_are_rejected(rendered, stem, ext):
    path = rendered / "scores/figures" / f"{stem}.{ext}"
    path.write_bytes(path.read_bytes() + b"substituted")
    with pytest.raises(AssertionError, match="digest"):
        audit.figure_acceptance()


def test_other_same_root_score_input_is_rejected(rendered):
    path = rendered / "scores/figures/plot_manifest.json"
    manifest = json.loads(path.read_text())
    alternate = rendered / "scores/other_table.csv"
    alternate.write_bytes((rendered / "scores" / audit.TABLES[1]).read_bytes())
    manifest["inputs"][audit.TABLES[1]]["path"] = str(alternate)
    path.write_text(json.dumps(manifest))
    with pytest.raises(AssertionError, match="path"):
        audit.figure_acceptance()


@pytest.mark.parametrize("pending", [True, False])
def test_pending_and_empty_plot_modes_keep_empty_figure_lists(tmp_path, pending):
    columns = ["scale", "perturbation", "metric", "bin_lo", "bin_hi",
               "n_windows", "n_hits", "observed_hit_rate", "status"]
    pd.DataFrame(columns=["scale", "perturbation", "effect_bin", "metric", "auroc"]).to_csv(
        tmp_path / audit.TABLES[1], index=False)
    frame = pd.DataFrame(columns=columns)
    if pending:
        frame.loc[0] = ["w25", "ctcf_insert", "MSE", None, None, None, None,
                        None, "awaiting_knn_stage"]
    frame.to_csv(tmp_path / audit.TABLES[2], index=False)
    run_script("akita_perturb/scripts/plot_benchmark.py", "--scores", tmp_path)
    manifest = json.loads((tmp_path / "figures/plot_manifest.json").read_text())
    assert manifest["effect_auroc"]["status"] == "empty"
    assert manifest["knn_enrichment"]["status"] == ("pending" if pending else "empty")
    for kind in ("effect_auroc", "knn_enrichment"):
        assert manifest[kind]["figures"] == []
        assert manifest[kind]["figure_sha256"] == {}
    assert all("sha256" in item for item in manifest["inputs"].values())
