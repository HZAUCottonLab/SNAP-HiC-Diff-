"""KNN missing values, leave-one-out background and dynamic k (sections 1, 4.3, 6.1, 6.2, 6.4)."""
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import compare_iced_windows_tw as tw
import compute_knn_empirical_pvalue as knn
import knn_background as kb
import validate_knn_background as validator

METRICS = ["MSE", "d_SSIM", "d_Spearman", "tw_score", "d_NCC"]
DERIVE = {"d_SSIM": "1 - SSIM", "d_Spearman": "1 - Spearman",
          "tw_score": "tw_statistic", "d_NCC": "1 - NCC"}
VALUE_COLUMNS = ["EC", "IB", "SP", "MSE", "SSIM", "Spearman", "NCC", "tw_statistic", "tw_pvalue"]


def metric_frame(n, seed, sample_a, sample_b):
    rng = np.random.default_rng(seed)
    frame = pd.DataFrame(rng.normal(0.5, 0.1, (n, len(VALUE_COLUMNS))), columns=VALUE_COLUMNS)
    frame["chrom"] = "chr1"
    frame["window_id"] = np.arange(n)
    frame["window_start"] = np.arange(n) * 20000
    frame["window_end"] = frame["window_start"] + 100000
    frame["joint_valid_fraction"] = rng.uniform(0.3, 1.0, n)
    frame["comparison"] = f"{sample_a}_vs_{sample_b}"
    frame["sample_a"], frame["sample_b"] = sample_a, sample_b
    return frame


def scored(frame):
    return knn.derive_scores(frame, DERIVE)


def run_knn(query, background, k, jobs=1):
    return knn.compute_knn_pvalues(scored(query), scored(background), k, jobs, METRICS, None)


# ── scores ───────────────────────────────────────────────────────────────────

def test_tw_score_is_the_statistic():
    frame = pd.DataFrame({"tw_statistic": [3.0, -1.0, np.nan], "tw_pvalue": [0.0, 0.0, 0.5]})
    result = knn.derive_scores(frame, {"tw_score": "tw_statistic"})
    np.testing.assert_array_equal(result["tw_score"], [3.0, -1.0, np.nan])
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())["knn_empirical_pvalue"]
    assert config["derive_scores"]["tw_score"] == "tw_statistic"


@pytest.mark.parametrize("formula", ["tw_statistics", "2 - SSIM", "log(MSE)", "1 - missing"])
def test_an_unknown_formula_is_an_error(formula):
    with pytest.raises(ValueError, match="derive_scores"):
        knn.derive_scores(metric_frame(3, 0, "A", "B"), {"score": formula})


# ── missing values ───────────────────────────────────────────────────────────

@pytest.mark.parametrize("value, expected", [
    (np.nan, np.nan), (np.inf, np.nan), (-np.inf, np.nan), (3.0, 0.5), (4.0, 0.25)])
def test_empirical_p_of_one_query(value, expected):
    background = pd.DataFrame({"EC": [0.0, 1, 2], "IB": [0.0, 1, 2], "SP": [0.0, 1, 2],
                               "MSE": [1.0, 2, 3]})
    query = pd.DataFrame({"EC": [1.0], "IB": [1.0], "SP": [1.0], "MSE": [value]})
    result = knn.compute_knn_pvalues(query, background, 3, 1, ["MSE"], None)
    np.testing.assert_allclose(result["MSE_empirical_pvalue"], [expected])
    assert result["knn_valid_k"].tolist() == [3]


@pytest.mark.parametrize("covariate", ["EC", "IB", "SP"])
@pytest.mark.parametrize("missing", [np.nan, np.inf])
def test_a_missing_covariate_blanks_only_its_own_row(covariate, missing):
    background, query = metric_frame(300, 1, "A", "B"), metric_frame(7, 2, "C", "D")
    query.loc[3, covariate] = missing
    result = run_knn(query, background, 50, jobs=2)
    assert len(result) == 7 and result.loc[3, "knn_valid_k"] == 0
    assert result.drop(columns="knn_valid_k").loc[3].isna().all()
    alone = run_knn(query.drop(index=3).reset_index(drop=True), background, 50)
    pd.testing.assert_frame_equal(result.drop(index=3).reset_index(drop=True), alone)


def test_a_missing_covariate_stays_missing_when_the_background_iqr_is_zero():
    background, query = metric_frame(100, 1, "A", "B"), metric_frame(2, 2, "C", "D")
    background["EC"] = 0.5
    query.loc[0, "EC"] = np.nan
    result = run_knn(query, background, 20)
    assert result.loc[0, "knn_valid_k"] == 0 and np.isnan(result.loc[0, "MSE_empirical_pvalue"])


def test_one_missing_metric_blanks_only_that_metric():
    query = metric_frame(4, 2, "C", "D")
    query.loc[1, "SSIM"] = np.nan
    result = run_knn(query, metric_frame(300, 1, "A", "B"), 50)
    pvalues = result[[f"{m}_empirical_pvalue" for m in METRICS]]
    assert pvalues.isna().to_numpy().sum() == 1 and np.isnan(pvalues.loc[1, "d_SSIM_empirical_pvalue"])


def test_an_all_missing_query_never_reaches_the_tree(monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("BallTree must not be used")
    monkeypatch.setattr(knn, "BallTree", refuse)
    query = metric_frame(5, 2, "C", "D")
    query["SP"] = np.nan
    result = run_knn(query, metric_frame(100, 1, "A", "B"), 20)
    assert len(result) == 5 and (result["knn_valid_k"] == 0).all()
    assert result.drop(columns="knn_valid_k").isna().all(axis=None)


# ── shared background helpers ────────────────────────────────────────────────

@pytest.mark.parametrize("n, k", [(0, 1000), (49_999, 1000), (50_000, 1000), (50_050, 1001),
                                  (99_999, 1999), (500_000, 10_000), (655_555, 10_000)])
def test_dynamic_k(n, k):
    assert kb.dynamic_k(n) == k


def test_dynamic_k_cap_only_limits():
    assert kb.dynamic_k(655_555, cap=3000) == 3000


@pytest.mark.parametrize("n, pairs, tier", [
    (49_999, 35, "FAIL"), (50_000, 35, "CONDITIONAL"), (655_555, 34, "CONDITIONAL"),
    (655_555, 2, "FAIL"), (655_555, 3, "CONDITIONAL")])
def test_background_tier(n, pairs, tier):
    assert kb.background_tier(n, kb.dynamic_k(n), pairs) == tier


UNITS = [("HIC008", "HCT116"), ("HIC009", "HCT116"), ("yw1", "WT"), ("yw2", "WT"),
         ("SF2_del", "SF2"), ("SF2_del2", "SF2"), ("H1hESC_MicroC", "H1hESC"), ("HFF_MicroC", "HFF"),
         ("L13_rep1", "L13"), ("L13_rep2", "L13"), ("L134_rep1", "L134"), ("L134_rep2", "L134"),
         ("H1398_rep1", "H1398"), ("H1398_rep2", "H1398"), ("H1394_rep1", "H1394"), ("H1394_rep2", "H1394")]


def write_units(path, rows=UNITS):
    pd.DataFrame([(s, u, "x", "Hi-C", "1", "NA") for s, u in rows],
                 columns=kb.SAMPLE_UNIT_COLUMNS).to_csv(path, sep="\t", index=False)
    return path


def test_units_come_from_the_table_and_never_from_the_name(tmp_path):
    units = kb.read_sample_units(write_units(tmp_path / "units.tsv"))
    assert kb.units_for(units, ["yw2", "HIC008", "yw1"]) == ["HCT116", "WT"]
    with pytest.raises(ValueError, match="H9999_rep1"):
        kb.units_for(units, ["H1398_rep1", "H9999_rep1"])


def test_a_duplicate_or_blank_sample_is_an_error(tmp_path):
    with pytest.raises(ValueError, match="yw1"):
        kb.read_sample_units(write_units(tmp_path / "a.tsv", [("yw1", "WT"), ("yw1", "SF1")]))
    with pytest.raises(ValueError, match="blank"):
        kb.read_sample_units(write_units(tmp_path / "b.tsv", [("yw1", "")]))


def background_table():
    pairs = [("HIC008", "HIC009"), ("yw1", "yw2"), ("SF2_del", "SF2_del2"),
             ("H1hESC_MicroC", "HFF_MicroC"), ("L13_rep1", "L13_rep2"), ("L134_rep1", "L134_rep2")]
    return pd.concat([metric_frame(10, i, a, b) for i, (a, b) in enumerate(pairs)], ignore_index=True)


@pytest.mark.parametrize("unit, samples", [
    ("HCT116", {"HIC008", "HIC009"}), ("WT", {"yw1", "yw2"}), ("SF2", {"SF2_del", "SF2_del2"}),
    ("H1hESC", {"H1hESC_MicroC", "HFF_MicroC"}), ("L13", {"L13_rep1", "L13_rep2"}),
    ("L134", {"L134_rep1", "L134_rep2"})])
def test_exclusion_removes_exactly_the_mapped_rows(tmp_path, unit, samples):
    units = kb.read_sample_units(write_units(tmp_path / "units.tsv"))
    table = background_table()
    kept, removed = kb.exclude_units(table, units, [unit])
    assert set(table["sample_a"]) | set(table["sample_b"]) == set(kept["sample_a"]) | set(kept["sample_b"]) | samples
    assert removed == {unit: 10} and len(kept) == 50


def test_exclusion_errors_and_absent_units(tmp_path):
    units = kb.read_sample_units(write_units(tmp_path / "units.tsv"))
    kept, removed = kb.exclude_units(background_table(), units, ["H1398"])
    assert removed == {"H1398": 0} and len(kept) == 60
    with pytest.raises(ValueError, match="H1389"):
        kb.exclude_units(background_table(), units, ["H1389"])
    unknown = background_table()
    unknown.loc[0, "sample_b"] = "stranger"
    with pytest.raises(ValueError, match="stranger"):
        kb.exclude_units(unknown, units, ["WT"])


def test_support_domain_reports_each_covariate_and_the_joint_box():
    background = pd.DataFrame({c: np.linspace(0, 1, 1001) for c in ("EC", "IB", "SP")})
    query = pd.DataFrame({c: np.full(100, 0.5) for c in ("EC", "IB", "SP")})
    query.loc[0:3, "EC"], query.loc[4:7, "IB"], query.loc[8:11, "SP"] = 2.0, -1.0, 5.0
    query.loc[99, "EC"] = np.nan   # no support statement is possible, so it is not counted
    support = kb.support_domain(query, background)
    assert support["n_query"] == 99
    for covariate in ("EC", "IB", "SP"):
        assert support["in_box"][covariate] == pytest.approx(95 / 99)
    assert support["joint_in_box"] == pytest.approx(87 / 99)
    assert support["meets_covariates"] is True and support["meets_joint"] is False
    empty = kb.support_domain(query.iloc[:0], background)
    assert empty["joint_in_box"] is None and empty["meets_covariates"] is None


def test_distance_ratios_use_leave_one_out_background_distances():
    features = np.random.default_rng(3).normal(size=(400, 3))
    reference = kb.leave_one_out_medians(features, 20)
    row = np.sort(np.linalg.norm(features - features[0], axis=1))[1:21]
    assert len(reference) == 400 and reference[0] == pytest.approx(np.median(row))
    same = kb.distance_ratios(reference, reference)
    assert same["R"] == pytest.approx(1) and same["R_95"] == pytest.approx(1)
    tail = reference.copy()
    tail[np.argsort(tail)[-40:]] *= 10
    ratios = kb.distance_ratios(tail, reference)
    assert ratios["R"] == pytest.approx(1) and ratios["R_95"] > 5
    assert kb.distance_ratios(np.array([np.nan]), reference)["R_95"] is None


# ── command line ─────────────────────────────────────────────────────────────

@pytest.fixture(scope="module")
def cli(tmp_path_factory):
    """4 background pairs, 68,000 windows; HIC008/HIC009 are the query's own unit."""
    root = tmp_path_factory.mktemp("knn")
    write_units(root / "units.tsv")
    pairs = [("HIC008", "HIC009"), ("yw1", "yw2"), ("L13_rep1", "L13_rep2"), ("L134_rep1", "L134_rep2")]
    background = pd.concat([metric_frame(17_000, 10 + i, a, b) for i, (a, b) in enumerate(pairs)],
                           ignore_index=True)
    background.to_csv(root / "background.tsv", sep="\t", index=False)
    query = metric_frame(200, 99, "HIC008", "HIC009")
    query.to_csv(root / "query.tsv", sep="\t", index=False)
    settings = {"knn_k": 10000, "n_jobs": 2, "score_columns": METRICS, "derive_scores": DERIVE}
    (root / "config.yaml").write_text(yaml.safe_dump({"knn_empirical_pvalue": settings}))
    (root / "global.yaml").write_text(yaml.safe_dump(
        {"knn_empirical_pvalue": {**settings, "background_mode": "global_null"}}))

    def run(name, *extra, exclude="HCT116", query="query.tsv", background="background.tsv",
            config="config.yaml"):
        out, audit = root / f"out_{name}.tsv", root / f"out_{name}.background.json"
        done = subprocess.run(
            [sys.executable, str(REPO / "scripts/compute_knn_empirical_pvalue.py"),
             "--comparison", "HIC008_vs_HIC009", "--input", str(root / query),
             "--background", str(root / background), "--config", str(root / config),
             "--sample-units", str(root / "units.tsv"), "--exclude-accessions", exclude,
             "--background-json", str(audit), "--resolution-bp", "4000", "--window-bins", "25",
             "--step-bins", "5", "--n-jobs", "2", "--out", str(out), "--log", str(root / f"{name}.log"),
             *extra], capture_output=True, text=True)
        table = pd.read_csv(out, sep="\t") if out.exists() else None
        return done, table, json.loads(audit.read_text()) if audit.exists() else None
    run.root, run.query, run.background = root, query, background
    return run


def test_cli_writes_the_table_and_the_background_audit(cli):
    done, table, audit = cli("ok")
    assert done.returncode == 0, done.stderr
    np.testing.assert_allclose(table["joint_valid_fraction"], cli.query["joint_valid_fraction"])
    assert audit["excluded_units"] == {"HCT116": 17_000}
    assert audit["remaining_units"] == ["L13", "L134", "WT"] and audit["remaining_pairs"] == 3
    assert audit["overlap_units"] == [] and audit["n_valid"] == 51_000 and audit["k"] == 1020
    assert audit["tier"] == "CONDITIONAL" and audit["pass_eligible"] is False
    assert audit["dropped_fraction"] == 0 and audit["background_mode"] == "knn"
    assert (table["knn_valid_k"] == 1020).all()
    assert audit["support"]["thresholds"] == {"covariate": 0.95, "joint_in_box": 0.90}
    assert 0.5 < audit["knn_distance"]["R"] < 2 and 0.5 < audit["knn_distance"]["R_95"] < 2
    assert audit["background_sha256"] == kb.sha256(cli.root / "background.tsv")
    assert audit["sample_units_sha256"] == kb.sha256(cli.root / "units.tsv")
    assert set(audit["code_sha256"]) == {"compute_knn_empirical_pvalue.py", "knn_background.py"}
    for metric in METRICS:   # query and background share one distribution
        assert 0.0 <= (table[f"{metric}_empirical_pvalue"] <= 0.05).mean() <= 0.12


def test_excluded_rows_cannot_influence_the_result(cli):
    changed = cli.background.copy()
    own = changed["sample_a"].eq("HIC008")
    changed.loc[own, VALUE_COLUMNS] = 1e6
    changed.to_csv(cli.root / "changed.tsv", sep="\t", index=False)
    first, second = cli("unchanged")[1], cli("changed", background="changed.tsv")[1]
    pd.testing.assert_frame_equal(first, second, check_exact=True)


@pytest.mark.parametrize("exclude, message", [("WT", "HCT116"), ("HCT116,WTT", "WTT"), ("", "HCT116")])
def test_overlap_or_a_misspelled_unit_stops_the_run(cli, exclude, message):
    done, table, _ = cli("overlap" + exclude, exclude=exclude)
    assert done.returncode != 0 and message in done.stderr and table is None


def test_allow_overlap_is_explicit_and_recorded(cli):
    done, _, audit = cli("allowed", "--allow-overlap", exclude="")
    assert done.returncode == 0, done.stderr
    assert audit["overlap_units"] == ["HCT116"] and audit["allow_overlap"] is True


def test_too_small_a_background_fails_without_p_values(cli):
    done, table, audit = cli("small", exclude="HCT116,WT")
    assert done.returncode != 0 and "ERROR[BACKGROUND_FAIL]" in done.stderr
    assert table is None and audit["tier"] == "FAIL" and audit["n_valid"] == 34_000


def test_global_null_uses_every_background_window(cli):
    done, table, audit = cli("global", exclude="HCT116,WT", config="global.yaml")
    assert done.returncode == 0, done.stderr
    assert audit["label"] == "exploratory" and audit["k"] == 34_000 and audit["tier"] == "FAIL"
    kept = cli.background[cli.background["sample_a"].isin(["L13_rep1", "L134_rep1"])]
    expected = (1 + (kept["MSE"].to_numpy() >= cli.query.loc[0, "MSE"]).sum()) / 34_001
    assert table.loc[0, "MSE_empirical_pvalue"] == pytest.approx(expected)


def test_missing_background_rows_are_counted_and_capped(cli):
    table = cli.background.copy()
    kept = np.flatnonzero(~table["sample_a"].eq("HIC008"))
    table.loc[kept[:1000], "tw_statistic"] = np.nan
    table.to_csv(cli.root / "gappy.tsv", sep="\t", index=False)
    done, _, audit = cli("gappy", background="gappy.tsv")
    assert done.returncode == 0, done.stderr
    assert audit["n_dropped"] == 1000 and audit["dropped_fraction"] == pytest.approx(1 / 51)
    table.loc[kept[:10_201], "tw_statistic"] = np.inf
    table.to_csv(cli.root / "gappy.tsv", sep="\t", index=False)
    done, output, _ = cli("too_gappy", background="gappy.tsv", config="global.yaml")
    assert done.returncode != 0 and "ERROR[BACKGROUND_FAIL] 20.0%" in done.stderr and output is None
    done, output, audit = cli("thinned", "--downsampled-background", background="gappy.tsv", config="global.yaml")
    assert done.returncode == 0 and audit["dropped_fraction"] > 0.2 and len(output) == 200


def small_background(cli, name, n_rows, n_dropped):
    """Three pairs of other units with n_dropped incomplete rows. Returns the names of the full and the complete table."""
    pairs = [("yw1", "yw2"), ("L13_rep1", "L13_rep2"), ("L134_rep1", "L134_rep2")]
    sizes = [len(own) for own in np.array_split(np.arange(n_rows), len(pairs))]
    table = pd.concat([metric_frame(n, 50 + i, a, b) for i, (n, (a, b)) in enumerate(zip(sizes, pairs))], ignore_index=True)
    lost = np.random.default_rng(5).choice(n_rows, n_dropped, replace=False)
    table.loc[lost[::2], ["tw_statistic", "tw_pvalue"]] = np.nan
    table.loc[lost[1::2], "SSIM"] = np.nan
    table.to_csv(cli.root / f"{name}.tsv", sep="\t", index=False)
    table.drop(index=lost).to_csv(cli.root / f"{name}.complete.tsv", sep="\t", index=False)
    return f"{name}.tsv", f"{name}.complete.tsv"


@pytest.mark.parametrize("n_rows, n_dropped, percent", [(38_629, 8_358, "21.6%"), (2_814, 1_667, "59.2%")])
def test_a_downsampled_background_scores_on_its_complete_rows(cli, n_rows, n_dropped, percent):
    """The smallest and the largest share of incomplete rows that stopped gate U1 of the benchmark."""
    full, complete = small_background(cli, f"deep{n_rows}", n_rows, n_dropped)
    done, output, audit = cli(f"stopped{n_rows}", background=full, config="global.yaml")
    assert done.returncode != 0 and output is None and f"{percent} of the background rows are incomplete" in done.stderr
    done, output, audit = cli(f"scored{n_rows}", "--downsampled-background", background=full, config="global.yaml")
    assert done.returncode == 0, done.stderr
    assert (audit["n_rows"], audit["n_dropped"]) == (n_rows, n_dropped) and audit["n_valid"] == n_rows - n_dropped >= 1000
    assert audit["dropped_fraction"] == pytest.approx(n_dropped / n_rows) and audit["remaining_pairs"] == 3
    done, expected, _ = cli(f"complete{n_rows}", background=complete, config="global.yaml")
    assert done.returncode == 0, done.stderr
    pd.testing.assert_frame_equal(output, expected, check_exact=True)


@pytest.mark.parametrize("config", ["config.yaml", "global.yaml"])
def test_the_downsampled_option_changes_nothing_below_the_cap(cli, config):
    table = cli.background.copy()
    kept = np.flatnonzero(~table["sample_a"].eq("HIC008"))
    table.loc[kept[:900], "tw_statistic"] = np.nan
    table.to_csv(cli.root / "below_cap.tsv", sep="\t", index=False)
    runs = [f"{config}.{name}" for name in ("plain", "downsampled")]
    audits = [cli(name, *options, background="below_cap.tsv", config=config)[2]
              for name, options in zip(runs, ((), ("--downsampled-background",)))]
    first, second = ((cli.root / f"out_{name}.tsv").read_bytes() for name in runs)
    assert first == second and audits[0] == audits[1] and 0 < audits[0]["dropped_fraction"] <= 0.2


def test_the_downsampled_option_keeps_the_other_limits(cli):
    full, _ = small_background(cli, "floor", 2_814, 1_667)
    done, output, audit = cli("floor", "--downsampled-background", background=full)       # knn mode
    assert done.returncode != 0 and output is None and "is below the minimum" in done.stderr and audit["tier"] == "FAIL"
    table = pd.read_csv(cli.root / full, sep="\t").assign(MSE=np.nan)
    table.to_csv(cli.root / "nothing.tsv", sep="\t", index=False)
    done, output, _ = cli("nothing", "--downsampled-background", background="nothing.tsv", config="global.yaml")
    assert done.returncode != 0 and output is None and "no complete background rows" in done.stderr


def test_shallow_queries_finish_and_do_not_count_as_dropped_background(cli):
    query = cli.query.copy()
    query.loc[:119, ["tw_statistic", "tw_pvalue"]] = np.nan
    query.to_csv(cli.root / "shallow.tsv", sep="\t", index=False)
    done, table, audit = cli("shallow", query="shallow.tsv")
    assert done.returncode == 0, done.stderr
    assert table["tw_score_empirical_pvalue"].isna().sum() == 120 and audit["dropped_fraction"] == 0
    assert table["MSE_empirical_pvalue"].notna().all()


def test_all_missing_and_empty_queries_exit_cleanly(cli):
    query = cli.query.copy()
    query[["EC", "IB", "SP"]] = np.nan
    query.to_csv(cli.root / "missing.tsv", sep="\t", index=False)
    done, table, audit = cli("missing", query="missing.tsv")
    assert done.returncode == 0, done.stderr
    assert len(table) == 200 and table.filter(like="_empirical_pvalue").isna().all(axis=None)
    assert audit["knn_distance"]["R_95"] is None
    query.iloc[:0].to_csv(cli.root / "empty.tsv", sep="\t", index=False)
    done, empty, audit = cli("empty", query="empty.tsv")
    assert done.returncode == 0, done.stderr
    assert empty.empty and empty.columns.tolist() == table.columns.tolist() and audit["n_valid"] == 51_000


def test_joint_valid_fraction_is_required(cli):
    cli.query.drop(columns="joint_valid_fraction").to_csv(cli.root / "old.tsv", sep="\t", index=False)
    done, table, _ = cli("old", query="old.tsv")
    assert done.returncode != 0 and "joint_valid_fraction" in done.stderr and table is None


# ── background validation ────────────────────────────────────────────────────

SCALE = {"resolution_bp": 4000, "window_bins": 25, "window_size_bp": 100000,
         "step_bins": 5, "step_size_bp": 20000}


def test_validator_shares_dynamic_k(tmp_path):
    assert "tw_statistic" in validator.REQUIRED_COLUMNS
    path = tmp_path / "background.tsv"
    metric_frame(50_000, 1, "A", "B").to_csv(path, sep="\t", index=False)
    audit = validator.validate_background(path, SCALE, 10_000)
    assert audit["dynamic_k"] == 1000 and audit["meets_window_minimum"] is True
    metric_frame(1000, 1, "A", "B").to_csv(path, sep="\t", index=False)
    assert validator.validate_background(path, SCALE, 10_000)["meets_window_minimum"] is False
    metric_frame(999, 1, "A", "B").to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match="valid KNN rows 999"):
        validator.validate_background(path, SCALE, 10_000)


def test_validator_requires_and_counts_tw_statistic(tmp_path):
    path = tmp_path / "background.tsv"
    table = metric_frame(1500, 1, "A", "B")
    table.loc[:99, "tw_statistic"] = np.nan
    table.to_csv(path, sep="\t", index=False)
    assert validator.validate_background(path, SCALE, 10_000)["valid_knn_rows"] == 1400
    table.drop(columns="tw_statistic").to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match="tw_statistic"):
        validator.validate_background(path, SCALE, 10_000)


def test_the_floor_of_1000_rows_belongs_to_the_knn_mode(tmp_path):
    path = tmp_path / "background.tsv"
    table = metric_frame(800, 1, "A", "B")
    table.loc[771:, "tw_statistic"] = np.nan
    table.to_csv(path, sep="\t", index=False)
    for mode in ({}, {"background_mode": "knn"}):
        with pytest.raises(ValueError, match="valid KNN rows 771 is smaller than k 1000"):
            validator.validate_background(path, SCALE, 10_000, **mode)
    audit = validator.validate_background(path, SCALE, 10_000, "global_null")
    assert (audit["row_count"], audit["valid_rows"], audit["below_knn_floor"]) == (800, 771, True)
    assert audit["background_mode"] == "global_null" and audit["empirical_p_resolution"] == 1 / 772
    with pytest.raises(ValueError, match="background_mode must be one of"):
        validator.validate_background(path, SCALE, 10_000, "global")
    metric_frame(1000, 1, "A", "B").to_csv(path, sep="\t", index=False)
    assert validator.validate_background(path, SCALE, 10_000, "global_null")["below_knn_floor"] is False


def test_a_global_null_background_without_a_complete_row_fails(tmp_path):
    path = tmp_path / "background.tsv"
    metric_frame(50, 1, "A", "B").assign(tw_statistic=np.nan).to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match="no complete row"):
        validator.validate_background(path, SCALE, 10_000, "global_null")


def test_the_validator_command_takes_the_background_mode(tmp_path):
    path, out = tmp_path / "background.tsv", tmp_path / "audit.json"
    metric_frame(771, 1, "A", "B").to_csv(path, sep="\t", index=False)
    command = [sys.executable, str(REPO / "scripts/validate_knn_background.py"), "--background", str(path), "--resolution-bp", "4000",
               "--window-bins", "25", "--step-bins", "5", "--knn-k-cap", "10000", "--out", str(out)]
    assert subprocess.run(command, capture_output=True).returncode != 0 and not out.exists()
    done = subprocess.run([*command, "--background-mode", "global_null"], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert json.loads(out.read_text())["valid_rows"] == 771


def test_samples_and_comparisons_called_null_or_na_are_names(cli):
    query = metric_frame(20, 3, "null", "NA").assign(comparison="null")
    query.to_csv(cli.root / "named.tsv", sep="\t", index=False)
    done, table, _ = cli("named", query="named.tsv", exclude="HCT116")
    assert done.returncode != 0 and table is None            # both are read as names, and no unit is registered for them
    assert "samples missing from the sample unit table: NA, null" in done.stderr


# ── repository wiring ────────────────────────────────────────────────────────

def test_repository_sample_units_cover_the_cotton_pool():
    units = kb.read_sample_units(REPO / "config/benchmark_sample_units.tsv")
    for accession in ("H1398", "L134", "L211", "L113", "H1436", "L289", "H1406", "H1394"):
        assert kb.units_for(units, [accession, f"{accession}_rep1", f"{accession}_rep2"]) == [accession]


def test_the_rule_passes_the_exclusion_arguments():
    text = (REPO / "rules/knn_empirical_pvalue.smk").read_text()
    for part in ("--sample-units", "--exclude-accessions", "--background-json", ".background.json", "--knn-k-cap"):
        assert part in text


# ── Gate 2 advisory: no silent cropping ──────────────────────────────────────

def test_tw_refuses_windows_of_different_shape(monkeypatch):
    shapes = {"A": (30, 30), "B": (29, 29)}
    monkeypatch.setattr(tw, "fetch_ice_matrix", lambda sample, *args: np.ones(shapes[sample]))
    row = {"window_id": 1, "window_start": 0, "window_end": 120000}
    with pytest.raises(ValueError, match="differ in shape"):
        tw.process_single_window(row, "chr1", "A", "B", 4000, "unused", 10, 0.5, None)
