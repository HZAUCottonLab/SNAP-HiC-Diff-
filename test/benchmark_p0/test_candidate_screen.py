"""The KNN screen: one rule, one configuration block, no silent window loss."""
from copy import deepcopy
import json
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from cworld_is_config import ConfigError, parse_cworld_is_settings
from is_change_candidates import select_final_windows
from is_change_config import parse_is_change_settings
from knn_screen import CandidateScreen, count_tested_windows, parse_candidate_screen, screen_mask
from prepare_meltron_intervals import benjamini_hochberg

P_COLUMNS = [f"{name}_empirical_pvalue"
             for name in ("MSE", "d_SSIM", "d_Spearman", "tw_score", "d_NCC")]
NAN = float("nan")


def repository_config():
    return yaml.safe_load((REPO / "config" / "config.yaml").read_text())


def pvalues(*rows):
    return pd.DataFrame(rows, columns=P_COLUMNS, dtype=float)


def enriched(p):
    """Complete a p-value table to w25 windows of a KNN output."""
    n = len(p)
    start = np.arange(n) * 20000
    return pd.concat([pd.DataFrame({
        "resolution_bp": 4000, "window_bins": 25, "window_size_bp": 100000,
        "step_bins": 5, "step_size_bp": 20000, "chrom": "chr1",
        "window_id": np.arange(n), "window_start": start, "window_end": start + 100000,
    }), p.reset_index(drop=True)], axis=1)


def meltron_table(windows, score=9.0):
    return windows.drop(columns=P_COLUMNS).assign(
        start=windows["window_start"], end=windows["window_end"],
        ID=windows["window_id"].astype(str), meltron_best_score=score)


# ── screen_mask ──────────────────────────────────────────────────────────────

def test_missing_values_never_count_as_a_pass():
    frame = pvalues([NAN] * 5, [NAN, NAN, 0.01, NAN, NAN], [NAN, 0.2, NAN, NAN, 1.0])
    assert screen_mask(frame, 0.05, 1).tolist() == [False, True, False]


def test_the_threshold_is_strict():
    below = np.nextafter(0.05, 0)
    frame = pvalues([0.05] * 5, [below, 1, 1, 1, 1])
    assert screen_mask(frame, 0.05, 1).tolist() == [False, True]


def test_min_metrics_counts_metrics():
    frame = pvalues([0.01, 1, 1, 1, 1], [0.01, 0.02, NAN, 1, 1], [0.01] * 5)
    assert screen_mask(frame, 0.05, 2).tolist() == [False, True, True]
    assert screen_mask(frame, 0.05, 5).tolist() == [False, False, True]


def test_the_mask_keeps_the_index_and_ignores_other_columns():
    frame = pvalues([0.01] * 5, [1] * 5).set_index(pd.Index([7, 3]))
    frame["MSE_window_BH_descriptive"] = 0.0
    mask = screen_mask(frame, 0.05, 1)
    assert mask.dtype == bool and mask.index.tolist() == [7, 3]
    assert mask.tolist() == [True, False]


@pytest.mark.parametrize("columns", [P_COLUMNS[:4], [*P_COLUMNS, "extra_empirical_pvalue"], []])
def test_exactly_five_pvalue_columns_are_required(columns):
    with pytest.raises(ValueError, match="exactly five empirical P-value columns"):
        screen_mask(pd.DataFrame(0.01, index=[0], columns=columns), 0.05, 1)


@pytest.mark.parametrize("bad", [-0.01, 1.01, np.inf, -np.inf])
def test_impossible_pvalues_are_rejected(bad):
    with pytest.raises(ValueError, match="between 0 and 1"):
        screen_mask(pvalues([bad, 1, 1, 1, 1]), 0.05, 1)


def test_tested_windows_have_at_least_one_finite_pvalue():
    frame = pvalues([NAN] * 5, [1] * 5, [NAN, NAN, NAN, NAN, 0.9])
    assert count_tested_windows(frame) == 2


def test_windows_at_the_pvalue_floor_pass_the_screen_but_not_window_level_bh():
    m, k = 91974, 1000
    p = np.ones((m, 5))
    p[:77, 0] = 1 / (k + 1)
    frame = pd.DataFrame(p, columns=P_COLUMNS)
    assert int((benjamini_hochberg(p[:, 0]) < 0.05).sum()) == 0
    assert int(screen_mask(frame, 0.05, 1).sum()) == 77


# ── descriptive BH columns ───────────────────────────────────────────────────

def test_bh_ranks_only_finite_values():
    np.testing.assert_allclose(
        benjamini_hochberg([0.01, NAN, 0.04, 0.03]), [0.03, NAN, 0.04, 0.04])
    assert np.isnan(benjamini_hochberg([NAN, NAN])).all()
    assert benjamini_hochberg([]).size == 0


@pytest.mark.parametrize("bad", [np.inf, -np.inf, -0.1, 1.1])
def test_bh_rejects_impossible_pvalues(bad):
    with pytest.raises(ValueError, match="between 0 and 1"):
        benjamini_hochberg([0.5, bad])


def test_bh_matches_the_textbook_definition_without_missing_values():
    p = np.random.default_rng(3).integers(1, 1002, 400) / 1001
    expected = [min(1, min(len(p) * t / (p <= t).sum() for t in p[p >= value])) for value in p]
    np.testing.assert_allclose(benjamini_hochberg(p), expected, atol=1e-12, rtol=0)


# ── configuration ────────────────────────────────────────────────────────────

def test_the_repository_config_defines_the_screen_once():
    config = repository_config()
    assert config["candidate_screen"] == {"pvalue_threshold": 0.05, "min_metrics": 1}
    assert parse_candidate_screen(config) == CandidateScreen(0.05, 1)
    assert "raw_knn_pvalue_threshold" not in config["is_change"]
    assert "min_significant" not in config["meltron"]


@pytest.mark.parametrize("section, old, new", [
    ("is_change", "raw_knn_pvalue_threshold", "candidate_screen.pvalue_threshold"),
    ("meltron", "min_significant", "candidate_screen.min_metrics")])
def test_replaced_keys_name_their_successor(section, old, new):
    config = repository_config()
    config[section][old] = 1
    pattern = rf"{section}\.{old}.*{re.escape(new)}"
    with pytest.raises(ConfigError, match=pattern):
        parse_candidate_screen(config)
    with pytest.raises(ConfigError, match=pattern):
        parse_is_change_settings(config, parse_cworld_is_settings(config))


@pytest.mark.parametrize("block", [
    None, {}, {"pvalue_threshold": 0.05}, {"min_metrics": 1},
    {"pvalue_threshold": 0.05, "min_metrics": 1, "extra": 1},
    {"pvalue_threshold": 0, "min_metrics": 1}, {"pvalue_threshold": 1.5, "min_metrics": 1},
    {"pvalue_threshold": "0.05", "min_metrics": 1}, {"pvalue_threshold": True, "min_metrics": 1},
    {"pvalue_threshold": 0.05, "min_metrics": 0}, {"pvalue_threshold": 0.05, "min_metrics": 6},
    {"pvalue_threshold": 0.05, "min_metrics": 1.0}, {"pvalue_threshold": 0.05, "min_metrics": True}])
def test_invalid_screens_are_rejected(block):
    config = deepcopy(repository_config())
    config["candidate_screen"] = block
    with pytest.raises(ConfigError, match="candidate_screen"):
        parse_candidate_screen(config)


# ── prepare_meltron_intervals.py ─────────────────────────────────────────────

def prepare(tmp_path, frame, *arguments):
    source = tmp_path / "knn.tsv"
    frame.to_csv(source, sep="\t", index=False, na_rep="NA")
    output = tmp_path / "out" / "A_vs_B_intervals.tsv"
    result = subprocess.run(
        [sys.executable, str(REPO / "scripts" / "prepare_meltron_intervals.py"),
         "--enriched", str(source), "--out", str(output), *arguments],
        text=True, capture_output=True, check=False)
    return result, output


SCREEN = ("--pvalue-threshold", "0.05", "--min-metrics", "1")


def test_prepare_screens_on_raw_pvalues_and_records_the_screen(tmp_path):
    p = pvalues(*[[1] * 5] * 400, [NAN] * 5)
    p.loc[10, P_COLUMNS[0]] = 0.03
    p.loc[11, P_COLUMNS[3]] = 0.05
    p.loc[12, P_COLUMNS[1:]] = [0.049, NAN, NAN, 0.01]
    result, output = prepare(tmp_path, enriched(p), *SCREEN)
    assert result.returncode == 0, result.stderr

    assert pd.read_csv(output, sep="\t")["ID"].tolist() == [
        "r4000_w25_chr1_10", "r4000_w25_chr1_12"]
    assert json.loads((output.parent / "A_vs_B_screen.json").read_text()) == {
        "pvalue_threshold": 0.05, "min_metrics": 1,
        "n_windows": 401, "n_tests": 400, "n_screened": 2}

    mapped = pd.read_csv(output.parent / "A_vs_B_interval_map.tsv", sep="\t")
    descriptive = [c.replace("_empirical_pvalue", "_window_BH_descriptive") for c in P_COLUMNS]
    assert [c for c in mapped if c.endswith("_window_BH_descriptive")] == descriptive
    # No window passes window-level BH; the columns describe, they do not filter.
    assert (mapped[descriptive].min(axis=1) > 0.05).all()
    assert mapped.loc[1, descriptive[2:4]].isna().all()
    assert mapped["n_significant"].tolist() == [1, 2]


@pytest.mark.parametrize("arguments", [(), SCREEN[:2], SCREEN[2:]])
def test_prepare_requires_both_screen_arguments(tmp_path, arguments):
    result, _ = prepare(tmp_path, enriched(pvalues([0.01] * 5)), *arguments)
    assert result.returncode == 2 and "required" in result.stderr


@pytest.mark.parametrize("old", [("--fdr-threshold", "0.05"), ("--min-significant", "1")])
def test_prepare_no_longer_accepts_the_bh_arguments(tmp_path, old):
    result, _ = prepare(tmp_path, enriched(pvalues([0.01] * 5)), *SCREEN, *old)
    assert result.returncode == 2 and old[0] in result.stderr


# ── candidate selection ──────────────────────────────────────────────────────

class Settings:
    meltron_score_threshold = 5.0


def test_selection_uses_the_screen_it_is_given():
    knn = enriched(pvalues([0.01, 0.01, 1, 1, 1], [0.03, 1, 1, 1, 1], [1] * 5))
    for screen, passed in ((CandidateScreen(0.05, 1), [0, 1]), (CandidateScreen(0.05, 2), [0]),
                           (CandidateScreen(0.02, 1), [0])):
        selected = select_final_windows(
            knn, meltron_table(knn.iloc[passed]), Settings, screen)
        assert selected["window_id"].tolist() == passed


@pytest.mark.parametrize("scored", [[0], [0, 1, 2], [0, 2], []])
def test_selection_rejects_a_different_meltron_window_set(scored):
    knn = enriched(pvalues([0.01] * 5, [0.04] * 5, [1] * 5))
    with pytest.raises(ValueError, match="screened KNN windows and Meltron windows differ"):
        select_final_windows(
            knn, meltron_table(knn.iloc[scored]), Settings, CandidateScreen(0.05, 1))


def test_selection_without_screened_windows_is_empty(tmp_path):
    """An empty table read from disk has object columns, unlike the KNN table."""
    knn = enriched(pvalues([1] * 5, [NAN] * 5))
    path = tmp_path / "meltron.tsv"
    meltron_table(knn.iloc[:0]).to_csv(path, sep="\t", index=False)
    selected, audit = select_final_windows(
        knn, pd.read_csv(path, sep="\t"), Settings, CandidateScreen(0.05, 1), return_audit=True)
    assert selected.empty
    assert audit == {"matched_windows": 0, "selected_windows": 0, "meltron_end_delta_bp": {}}


# ── workflow ─────────────────────────────────────────────────────────────────

ROOT = "results/window_scales/r4000/w25/meltron/H1398_vs_L134/H1398_vs_L134"
UNION = "results/multiscale/r4000/H1398_vs_L134/candidate_union.tsv"


def test_no_rule_hard_codes_the_threshold():
    for path in [REPO / "Snakefile", *(REPO / "rules").glob("*.smk")]:
        assert "0.05" not in path.read_text(), path


def test_the_config_value_reaches_both_consumers(plan):
    config = repository_config()
    config["candidate_screen"] = {"pvalue_threshold": 0.0123, "min_metrics": 3}
    code, _, text = plan(config, UNION)
    assert code == 0, text
    assert text.count("--pvalue-threshold 0.0123") == 6  # five scales and the candidate rule
    assert text.count("--min-metrics 3") == 6
    assert f'--screen-json "{ROOT}_screen.json"' in text


def test_the_workflow_rejects_a_replaced_key(plan):
    config = repository_config()
    config["meltron"]["min_significant"] = 1
    code, _, text = plan(config, UNION)
    assert code != 0 and "candidate_screen.min_metrics" in text
