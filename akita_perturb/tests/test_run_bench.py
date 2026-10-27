"""Tests for the benchmark runner's planning and guard rails.

Nothing here starts Snakemake: the three silent failure modes the runner exists
to prevent are all decidable from its argv and its plan parser, so they are
pinned without a workflow.
"""
import csv
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(os.path.dirname(HERE), "scripts")
if SCRIPTS not in sys.path:
    sys.path.insert(0, SCRIPTS)

import run_bench  # noqa: E402

PAIRS = """\
comparisons:
- name: L00000__ctcf_insert__ctrl_vs_pert
  sample_a: L00000__ctcf_insert__ctrl
  sample_b: L00000__ctcf_insert__pert
- name: L00000__identity__ctrl_vs_pert
  sample_a: L00000__identity__ctrl
  sample_b: L00000__identity__pert
"""

CONFIG = """\
outdir: akita_perturb/runs
resolution: 4096
"""


@pytest.fixture
def artifacts(tmp_path):
    config = tmp_path / "bench.yaml"
    config.write_text(CONFIG)
    pairs = tmp_path / "bench_pairs.yaml"
    pairs.write_text(PAIRS)
    return str(config), str(pairs)


def test_chroms_override_is_always_in_the_argv():
    """The single most dangerous failure mode: without this, exit 0 + cotton."""
    argv = run_bench._snakemake_argv(["T"], "config.yaml", 2)
    assert "--config" in argv
    assert "chroms={}".format(run_bench.CHROMS) in argv
    assert run_bench.CHROMS == "['chr1']"


def test_force_is_never_passed():
    """--force re-runs the whole upstream chain and killed every extract job."""
    argv = run_bench._snakemake_argv(["T"], "config.yaml", 2)
    assert "--force" not in argv
    assert "--rerun-incomplete" in argv


def test_targets_are_passed_as_positional_arguments():
    targets = ["a/x_window_pair_metrics.tsv", "b/y_window_pair_metrics.tsv"]
    argv = run_bench._snakemake_argv(targets, "config.yaml", 2)
    assert argv[-2:] == targets


def test_run_bench_refuses_an_empty_target_list():
    """An empty plan falls through to rule all: 300 loci plus KNN, Meltron, TAD."""
    with pytest.raises(ValueError):
        run_bench.run_bench("config.yaml", [])


def test_jobs_below_two_is_raised():
    """hictk's --threads minimum is 2 and snakemake clamps threads to the cores."""
    seen = {}

    def fake(targets, config, jobs, extra=()):
        seen["jobs"] = jobs
        return 0, ""

    original_run = run_bench._run_snakemake
    original_locks = run_bench._clear_locks
    run_bench._run_snakemake = fake
    # Without this the test rm -rf's the real <repo>/.snakemake/locks of the
    # checkout it runs in -- the test would mutate live run state.
    run_bench._clear_locks = lambda: None
    try:
        run_bench.run_bench("config.yaml", ["T"], jobs=1)
    finally:
        run_bench._run_snakemake = original_run
        run_bench._clear_locks = original_locks
    assert seen["jobs"] == 2


def test_cotton_chromosome_in_the_plan_aborts_the_run():
    plan = "rule x:\n  output: results/balanced/Wild__HC04_A01_iced.cool\n"
    with pytest.raises(RuntimeError, match="cotton"):
        run_bench.assert_clean_plan(plan, "dry-run plan")


def test_clean_plan_passes():
    run_bench.assert_clean_plan(
        "rule x:\n  output: akita_perturb/runs/balanced/L00000__identity__ctrl/"
        "L00000__identity__ctrl__chr1_iced.cool\n", "dry-run plan")


def test_plan_targets_covers_every_scale_and_comparison(artifacts):
    config, pairs = artifacts
    targets = run_bench.plan_targets(pairs, config, ["w25", "w50"])
    assert len(targets) == 4
    assert all(t.endswith(run_bench.MERGE_SUFFIX) for t in targets)
    assert all("/r4096/" in t for t in targets)
    assert {t.split("window_scales/r4096/")[1].split("/")[0]
            for t in targets} == {"w25", "w50"}
    # The exact shape, down to the doubled comparison directory: a wrong
    # nesting still contains the comparison name, so an `in` check passes
    # while the path the DAG writes is different. Checked on EVERY target,
    # because the comparison order comes from the pairs file.
    for t in targets:
        comparison = t.rstrip("/").split("/")[-2]
        assert t.endswith(f"/window_compare/{comparison}/"
                          f"{comparison}_window_pair_metrics.tsv"), t


def test_plan_targets_never_asks_for_knn_or_meltron(artifacts):
    """Task 6 owns the KNN background pool; requesting it now fails on input."""
    config, pairs = artifacts
    targets = run_bench.plan_targets(pairs, config, ["w25"])
    joined = " ".join(targets)
    assert "knn" not in joined
    assert "meltron" not in joined
    assert "is_change" not in joined


def test_plan_targets_reads_the_outdir_from_the_config(tmp_path, artifacts):
    _, pairs = artifacts
    config = tmp_path / "elsewhere.yaml"
    config.write_text("outdir: /scratch/bench\nresolution: 8192\n")
    targets = run_bench.plan_targets(pairs, str(config), ["w25"])
    assert targets[0].startswith("/scratch/bench/window_scales/r8192/w25/")


def test_seconds_accepts_both_benchmark_formats():
    assert run_bench._seconds("12.5") == 12.5
    assert run_bench._seconds("0:01:02") == 62.0
    assert run_bench._seconds("1:00:00") == 3600.0
    assert run_bench._seconds("") is None


def test_rule_of_separates_rules_sharing_one_directory():
    """`expected/` holds two rules and `window_compare/` four.

    Keying on the directory blended their jobs into one row whose `s_per_job`
    was a mean over unlike work -- which then fed the 300-locus estimate.
    """
    base = "runs/benchmark/expected/"
    assert run_bench._rule_of(base + "L00000__identity__ctrl_cooltools.tsv") \
        == "extract_expected_tsv"
    assert run_bench._rule_of(base + "L00000__identity__ctrl_to_npz.tsv") \
        == "extract_expected_npz"

    wc = "runs/window_scales/r4096/w25/benchmark/window_compare/c/"
    assert run_bench._rule_of(wc + "compute_covariates.tsv") \
        == "compute_window_pair_covariates"
    assert run_bench._rule_of(wc + "compare_gaussian.tsv") \
        == "compare_gaussian_smoothed_windows"
    assert run_bench._rule_of(wc + "compare_tw.tsv") \
        == "compare_iced_windows_tw"
    assert run_bench._rule_of(wc + "merge_metrics.tsv") \
        == "merge_window_pair_metrics"


def test_rule_of_uses_the_directory_for_single_rule_dirs():
    assert run_bench._rule_of(
        "runs/window_scales/r4096/w25/benchmark/windows/L00000.tsv") \
        == "sliding_window"
    assert run_bench._rule_of(
        "runs/window_scales/r4096/w25/benchmark/gap_qc/L00000.tsv") \
        == "compute_gap_qc"
    assert run_bench._rule_of("runs/benchmark/oe/L00000_oe.tsv") \
        == "compute_oe_matrix"
    assert run_bench._rule_of("runs/benchmark/extract_balance/L00000.tsv") \
        == "extract_and_balance_sample"


def test_rule_of_returns_none_for_an_unknown_layout():
    """A new rule must show up as a MISSING row, never as a blended one."""
    assert run_bench._rule_of("runs/elsewhere/x.tsv") is None
    assert run_bench._rule_of(
        "runs/benchmark/expected/x_unknown_suffix.tsv") is None


def _write_bench(path, values):
    path.mkdir(parents=True, exist_ok=True)
    for i, value in enumerate(values):
        with open(path / f"job{i}.tsv", "w", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["s", "h:m:s", "max_rss"])
            w.writerow([value, "0:00:10", "100"])


def test_harvest_throughput_sums_and_averages(tmp_path):
    root = tmp_path / "benchmark"
    _write_bench(root / "windows", ["10.0", "20.0"])
    _write_bench(root / "gap_qc", ["5.0"])
    out = tmp_path / "throughput.tsv"
    run_bench.harvest_throughput(str(root), str(out))

    rows = {r["rule"]: r for r in csv.DictReader(open(out), delimiter="\t")}
    assert set(rows) == {"sliding_window", "compute_gap_qc"}
    assert float(rows["sliding_window"]["wall_s"]) == 30.0
    assert float(rows["sliding_window"]["s_per_job"]) == 15.0
    assert int(rows["sliding_window"]["n_jobs"]) == 2
    assert float(rows["compute_gap_qc"]["s_per_job"]) == 5.0


def test_harvest_keeps_same_directory_rules_in_separate_rows(tmp_path):
    """The regression this whole rewrite exists for."""
    root = tmp_path / "benchmark"
    expected = root / "expected"
    expected.mkdir(parents=True)
    for name in ("a_cooltools.tsv", "b_cooltools.tsv"):
        with open(expected / name, "w", newline="") as f:
            csv.writer(f, delimiter="\t").writerows([["s"], ["10.0"]])
    with open(expected / "a_to_npz.tsv", "w", newline="") as f:
        csv.writer(f, delimiter="\t").writerows([["s"], ["2.0"]])

    out = tmp_path / "t.tsv"
    run_bench.harvest_throughput(str(root), str(out))
    rows = {r["rule"]: r for r in csv.DictReader(open(out), delimiter="\t")}
    assert set(rows) == {"extract_expected_tsv", "extract_expected_npz"}
    assert float(rows["extract_expected_tsv"]["s_per_job"]) == 10.0
    assert float(rows["extract_expected_npz"]["s_per_job"]) == 2.0


def test_harvest_skips_nan_jobs(tmp_path):
    """A job killed mid-write leaves NaN; counting it as 0 deflates the estimate."""
    d = tmp_path / "benchmark" / "windows"
    _write_bench(d, ["8.0", "nan"])
    out = tmp_path / "t.tsv"
    run_bench.harvest_throughput(str(tmp_path / "benchmark"), str(out))
    row = next(csv.DictReader(open(out), delimiter="\t"))
    assert int(row["n_jobs"]) == 1
    assert float(row["wall_s"]) == 8.0


def test_harvest_limits_the_walk_to_the_named_scales(tmp_path):
    """A later run at another scale must not leak into this table."""
    root = tmp_path / "benchmark"
    base = root / "window_scales" / "r4096"
    _write_bench(base / "w25" / "benchmark" / "windows", ["1.0"])
    _write_bench(base / "w50" / "benchmark" / "windows", ["100.0"])

    out = tmp_path / "t.tsv"
    run_bench.harvest_throughput(str(root), str(out), scales=["w25"])
    row = next(csv.DictReader(open(out), delimiter="\t"))
    assert float(row["wall_s"]) == 1.0, "w50 leaked into a w25-only harvest"


def test_scale_parsing_rejects_an_unknown_scale():
    with pytest.raises(SystemExit):
        run_bench._parse_scales("w25,w30")
    assert run_bench._parse_scales("w25,w125") == ["w25", "w125"]


def test_path_prefix_can_be_overridden(monkeypatch):
    """The default is one machine's env; a host without it must be able to opt out."""
    monkeypatch.delenv("AKITA_BENCH_PATH_PREFIX", raising=False)
    assert run_bench.path_prefix() == run_bench.DEFAULT_PATH_PREFIX

    monkeypatch.setenv("AKITA_BENCH_PATH_PREFIX", "/opt/envs/a/bin:/opt/envs/b/bin")
    assert run_bench.path_prefix() == ("/opt/envs/a/bin", "/opt/envs/b/bin")

    monkeypatch.setenv("AKITA_BENCH_PATH_PREFIX", "")
    assert run_bench.path_prefix() == (), "empty must disable the prefix"
