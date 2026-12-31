"""Every adapter through its command line and the real tool, on one synthetic 4 Mb chromosome.

B lost the borders at 1.6 and 2.9 Mb. The runs share no output and use one thread each.
"""
from concurrent.futures import ThreadPoolExecutor
import json
import subprocess
import sys

import numpy as np
import pytest

from benchmark import schema
from benchmark.adapters.base import snapshot
from benchmark.contract import REPO
from benchmark.runner import tool_environment
from synthetic_maps import LOST

SCRIPTS = REPO / "scripts" / "benchmark"
WORKERS = 4
CHESS_WINDOW = ["--chess-window", "1000000", "--chess-step", "20000"]
COOLTOOLS = ("cooltools_delta_IS", "cooltools_delta_IS_4kb", "cooltools_delta_BS")
TOOLS = ("SNAP-HiC-Diff", "SNAP-HiC-Diff_1D", "DiffDomain", "hicDifferentialTAD", "TADCompare", "CHESS", *COOLTOOLS)
NATIVE = {"SNAP-HiC-Diff", "SNAP-HiC-Diff_1D", "cooltools_delta_IS", "cooltools_delta_BS"}
LOCALISING = [tool for tool in TOOLS if tool not in ("CHESS", "DiffDomain")]


def start(arguments):
    return subprocess.run([sys.executable, *map(str, arguments)], text=True, capture_output=True,
                          env=tool_environment(), check=False)


@pytest.fixture(scope="module")
def runs(raw_pair, request, tmp_path_factory):
    """All command lines at once; the pilot needs only raw data, so it starts while the other inputs are made."""
    out = tmp_path_factory.mktemp("cli")
    with ThreadPoolExecutor(WORKERS) as pool:
        # The orchestrator on one good tool, one without its input and one with an impossible window.
        jobs = {"pilot": pool.submit(start, [
            SCRIPTS / "run_pilot.py", "--cool-a", raw_pair[0], "--cool-b", raw_pair[1], "--comparison", "a_vs_b",
            "--split", "null", "--chrom", "chr1", "--out-dir", out / "pilot", "--chess-window", "8000000",
            "--tools", "TADCompare", "SNAP-HiC-Diff", "CHESS"])}
        prepared = request.getfixturevalue("prepared")
        before = snapshot([prepared / "A.mcool"])
        null = request.getfixturevalue("null_prepared")
        reference = out / "CHESS_null" / "CHESS.reference.n1_vs_n2.null.tsv"
        made = start([SCRIPTS / "adapters" / "chess_adapter.py", "--mcool-a", null / "A.mcool", "--mcool-b",
                      null / "B.mcool", "--comparison", "n1_vs_n2", "--split", "null", "--out-dir", reference.parent,
                      "--reference-only", *CHESS_WINDOW])
        assert made.returncode == 0, made.stderr
        commands = {"hicDifferentialTAD": ["hicdifferentialtad_adapter.py"], "DiffDomain": ["diffdomain_adapter.py"],
                    "TADCompare": ["tadcompare_adapter.py"], "CHESS": ["chess_adapter.py", *CHESS_WINDOW,
                                                                    "--chess-reference", reference]}

        def submit(tool, script, *extra):
            jobs[tool] = pool.submit(start, [
                SCRIPTS / "adapters" / script, "--mcool-a", prepared / "A.mcool", "--mcool-b", prepared / "B.mcool",
                "--comparison", "a_vs_b", "--split", "null", "--out-dir", out / tool, *extra])

        for tool, command in commands.items():
            submit(tool, *command)
        snap = [part for name, path in request.getfixturevalue("snap_result").items()
                for part in (f"--{name.replace('_', '-')}", path)]
        submit("cooltools", "cooltools_baselines.py", *snap[2:])
        submit("SNAP-HiC-Diff", "snap_adapter.py", *snap)
        v3 = [part for name, path in request.getfixturevalue("snap_result_v3").items()
              for part in (f"--{name.replace('_', '-')}", path)]
        submit("SNAP_v3", "snap_adapter.py", *v3)
        results = {tool: job.result() for tool, job in jobs.items()}
    return {"out": out, "results": results, "before": before, "after": snapshot([prepared / "A.mcool"])}


def folder_of(runs, tool):
    """SNAP-HiC-Diff has the v2 table; the ablation exists only beside the main track of v3."""
    return runs["out"] / ("cooltools" if tool in COOLTOOLS else "SNAP_v3" if tool == "SNAP-HiC-Diff_1D" else tool)


def table(runs, tool, track="unified_20kb", kind="boundary"):
    name = schema.file_name(tool, "a_vs_b", "null", track, f"{kind}.tsv")
    return schema.read_table(folder_of(runs, tool) / name, kind)


@pytest.mark.parametrize("tool", TOOLS)
def test_cli_writes_valid_unified_tables(runs, tool):
    folder = folder_of(runs, tool)
    result = runs["results"][folder.name]
    assert result.returncode == 0, result.stdout + result.stderr
    for track in ("unified_20kb", "native_4kb") if tool in NATIVE else ("unified_20kb",):
        calls = table(runs, tool, track)  # reading validates the schema
        assert len(calls) and calls["tool"].eq(tool).all()
        units = schema.read_bed(folder / schema.file_name(tool, "a_vs_b", "null", track, "evaluable.bed"))
        assert set(calls["start"]) <= set(units["start"])
        assert (folder / schema.file_name(tool, "a_vs_b", "null", track, "common_direction.tsv")).exists()
    outcome = schema.read_table(folder / "outcomes.tsv").query("tool == @tool")
    assert outcome["outcome"].eq("success").all()
    if not tool.startswith("SNAP-HiC-Diff"):  # its calls come from the workflow, so the adapter starts no program
        assert (outcome["wall_seconds"] > 0).all() and (outcome["peak_rss_gb"] > 0.01).all()
    assert outcome["tool_version"].ne("NA").all()
    assert not list(folder.glob("scratch.*"))


@pytest.mark.parametrize("tool", LOCALISING)
def test_the_best_calls_are_the_lost_borders(runs, tool):
    calls = table(runs, tool).sort_values("rank")
    best = calls.head(6 if tool == "hicDifferentialTAD" else 4)
    for border in LOST:
        near = best[(best["point_bp"] - border).abs() <= 30000]
        assert len(near), f"{tool} missed the border at {border}"
        assert near["direction"].eq(schema.WEAKENED).all()
        assert near["change_class"].isin(["lost_in_B", "weakened_in_B"]).all()


def test_v3_writes_the_main_track_and_its_ablation_on_the_same_loci(runs):
    folder = runs["out"] / "SNAP_v3"
    read = lambda name, track: schema.read_table(folder / f"{name}.a_vs_b.null.{track}.boundary.tsv", "boundary")
    main, ablation = (read(name, "native_4kb").set_index("start") for name in ("SNAP-HiC-Diff", "SNAP-HiC-Diff_1D"))
    assert len(main) and main.index.tolist() == ablation.index.tolist()
    ratio = main["score"] / ablation["score"]
    inside = (main.index >= 1_400_000) & (main.index < 1_800_000)     # the only Meltron window
    assert np.allclose(ratio[inside], 1, atol=1e-3) and inside.any()
    assert (ratio[~inside] < 0.3).all() and (~inside).any()
    assert main["tool_version"].str.startswith("v3_ebmg_gls").all()
    assert np.allclose(main["delta_bs"], ablation["delta_bs"])
    recorded = json.loads((folder / "SNAP-HiC-Diff_1D.a_vs_b.null.parameters.json").read_text())["parameters"]
    assert (recorded["caller_mode"], recorded["ranking_score"]) == ("v3_ebmg_gls", "z_1d")
    assert recorded["ebmg_gls"]["tuning_check"] == "pass" and recorded["drop_lowest_delta_is_percent"] == 0


def test_the_ablation_is_an_error_on_a_v2_table(snap_result, prepared, tmp_path):
    from benchmark.adapters import base, snap_adapter
    context = base.Context(prepared / "A.mcool", prepared / "B.mcool", "a_vs_b", "null", tmp_path / "out",
                           parameters=snap_result)
    assert base.run_cell(snap_adapter.ABLATION, context) == "error"
    outcomes = schema.read_table(tmp_path / "out" / "outcomes.tsv")
    assert len(outcomes) == 2 and outcomes["reason"].str.contains("no 1D score").all()
    assert not list((tmp_path / "out").glob("*.boundary.tsv"))


def test_diffdomain_ranks_the_merged_domains_first(runs):
    """The tool also calls an unchanged domain here; how often it does so is measured by E1, not hidden."""
    best = table(runs, "DiffDomain", kind="domain").sort_values("rank").head(2)
    assert set(best["domain_id"]) == {"chr1:1200000-2100000", "chr1:2500000-3300000"}
    assert best["domain_source"].eq("B").all() and best["called_default"].all()


def test_chess_windows_have_no_boundary_direction(runs):
    calls = table(runs, "CHESS")
    assert calls["native_unit"].eq("window").all() and calls["direction"].eq(schema.UNRESOLVED).all()
    assert calls["score"].between(0, 2).all() and calls["called_default"].any()


def test_chess_workers_are_spawned_not_forked(runs):
    """Forked workers deadlock now and then; see chess_spawn.py."""
    command = schema.read_table(runs["out"] / "CHESS" / "outcomes.tsv")["command"].iloc[0]
    assert "chess_spawn.py sim" in command and "bin/chess sim" not in command


def test_chess_thresholds_come_from_the_external_null_pair(runs):
    recorded = json.loads((runs["out"] / "CHESS" / "CHESS.a_vs_b.null.parameters.json").read_text())["parameters"]
    assert [name.rsplit("/", 1)[1] for name in recorded["threshold_source"]] == ["CHESS.reference.n1_vs_n2.null.tsv"]
    assert not list((runs["out"] / "CHESS_null").glob("*boundary.tsv"))


def test_no_tool_touched_the_source_directory(runs):
    """DiffDomain would write A_20k_weight.cool here if it saw the real path."""
    assert runs["before"] == runs["after"]
    assert not any("_20k_" in name for name in runs["after"])


def test_resolution_is_labelled(runs):
    expected = {"SNAP-HiC-Diff": 4000, "SNAP-HiC-Diff_1D": 4000, "cooltools_delta_BS": 4000, "cooltools_delta_IS_4kb": 4000,
                "cooltools_delta_IS": 20000, "TADCompare": 20000}
    for tool, resolution in expected.items():
        assert table(runs, tool)["information_resolution"].eq(resolution).all()


def test_delta_bs_ablation_uses_the_formula_and_tracks_of_the_pipeline(runs):
    """At a shared 4 kb bin, the ablation and SNAP-HiC-Diff must agree exactly."""
    snap = table(runs, "SNAP-HiC-Diff", "native_4kb").set_index("start")
    ablation = table(runs, "cooltools_delta_BS", "native_4kb").set_index("start")
    shared = snap.index.intersection(ablation.index)
    assert len(shared)
    for column in ("bs_a", "bs_b", "delta_bs", "score"):
        assert np.allclose(snap.loc[shared, column], ablation.loc[shared, column], atol=1e-9)
    assert (snap.loc[shared, "change_class"] == ablation.loc[shared, "change_class"]).all()


def test_point_tools_get_derived_domains_only_from_the_neutral_union(runs):
    folder = runs["out"] / "pilot" / "calls"
    domains = schema.read_table(folder / "TADCompare.a_vs_b.null.unified_20kb.domain.tsv", "domain")
    assert domains["derived"].all() and set(domains["domain_id"]) <= set(
        schema.read_table(folder / "shared" / "union_domains.tsv")["domain_id"])


def test_pilot_fills_every_cell_and_keeps_provenance(runs):
    result, folder = runs["results"]["pilot"], runs["out"] / "pilot"
    assert result.returncode == 1, result.stderr  # two cells failed, and the run says so
    outcomes = schema.read_table(folder / "calls" / "outcomes.tsv").set_index(["tool", "track"])
    assert outcomes["outcome"].to_dict() == {
        ("TADCompare", "unified_20kb"): "success", ("SNAP-HiC-Diff", "unified_20kb"): "error",
        ("SNAP-HiC-Diff", "native_4kb"): "error", ("CHESS", "unified_20kb"): "error"}
    assert outcomes.loc[("CHESS", "unified_20kb"), "reason"].startswith("the 8000000 bp window")
    assert not list((folder / "calls").glob("CHESS*boundary.tsv"))  # a failure is not zero calls
    manifest = json.loads((folder / "manifest.json").read_text())
    assert manifest["provenance"]["contract_version"] == "1.2.4" and len(manifest["provenance"]["commit"]) == 40
    assert manifest["matched_depth"]["depth_unit"] == "cis contacts"
    assert manifest["matched_depth"]["matched_ratio_on_chroms"] <= 1.10
    assert manifest["started"] < manifest["finished"]


# ── plan only ────────────────────────────────────────────────────────────────

def pilot_arguments(raw_pair, out, *extra):
    return ["--cool-a", raw_pair[0], "--cool-b", raw_pair[1], "--comparison", "a_vs_b", "--split", "null",
            "--chrom", "chr1", "--out-dir", str(out), *extra]


def test_dry_run_prints_the_plan_and_writes_nothing(raw_pair, tmp_path, capsys):
    from benchmark.run_pilot import main
    assert main(pilot_arguments(raw_pair, tmp_path / "x", "--dry-run", "--target-depth", "1000")) == 0
    plan = json.loads(capsys.readouterr().out)
    assert {cell[0] for cell in plan["expected_cells"]} == set(TOOLS)
    assert plan["depth"]["target_cis_contacts"] == 1000
    assert [text.split()[0] for text in plan["will_be_recorded_as_error"]] == ["CHESS:", "SNAP-HiC-Diff", "SNAP-HiC-Diff_1D"]
    assert plan["depth"]["balance_max_iters"] is None
    assert main(pilot_arguments(raw_pair, tmp_path / "x", "--dry-run", "--balance-max-iters", "5000")) == 0
    assert json.loads(capsys.readouterr().out)["depth"]["balance_max_iters"] == 5000
    assert plan["depth"]["depth_match_scope"] == "genome_wide"  # the synthetic genome has one chromosome
    assert not list(tmp_path.iterdir())


def test_one_chromosome_of_a_genome_is_matched_on_itself(tmp_path, capsys):
    from synthetic_maps import write_cool
    from benchmark.run_pilot import main
    pair = [write_cool(tmp_path / f"{name}.cool", {"chr1": 400_000, "chr2": 400_000}, {"chr1": [], "chr2": []},
                       seed=seed) for name, seed in (("a", 1), ("b", 2))]
    seen = {}
    for name, extra in (("one", []), ("all", ["--chrom", "chr2"]), ("forced", ["--depth-match-scope", "genome_wide"])):
        assert main(pilot_arguments(pair, tmp_path / "x", "--dry-run", *extra)) == 0
        depth = json.loads(capsys.readouterr().out)["depth"]
        seen[name] = depth["depth_match_scope"], depth["max_ratio"]
    assert seen == {"one": ("per_chrom", 1.05), "all": ("genome_wide", 1.10), "forced": ("genome_wide", 1.10)}
    with pytest.raises(ValueError, match="exactly one chromosome"):
        main(pilot_arguments(pair, tmp_path / "x", "--chrom", "chr2", "--depth-match-scope", "per_chrom"))


def test_unsafe_plans_are_refused(raw_pair, tmp_path):
    from benchmark.run_pilot import main
    with pytest.raises(ValueError, match="read-only"):
        main(pilot_arguments(raw_pair, "/x/data/benchmark_external/run"))
    with pytest.raises(ValueError, match="unknown chromosomes"):
        main(pilot_arguments(raw_pair, tmp_path / "x", "--chrom", "chrX"))
    (tmp_path / "old").mkdir()
    (tmp_path / "old" / "file").touch()
    with pytest.raises(ValueError, match="not empty"):
        main(pilot_arguments(raw_pair, tmp_path / "old"))


def test_failed_preparation_fills_every_cell(raw_pair, tmp_path):
    """A depth target far above one sample cannot be matched; no tool may run and no cell may vanish."""
    from synthetic_maps import SIZES, write_cool
    from benchmark.run_pilot import main
    shallow = write_cool(tmp_path / "shallow.cool", SIZES, {"chr1": [2_000_000]}, seed=3, depth=6)
    arguments = pilot_arguments((raw_pair[0], shallow), tmp_path / "x", "--target-depth", "700000")
    assert main(arguments) == 1
    outcomes = schema.read_table(tmp_path / "x" / "calls" / "outcomes.tsv")
    assert len(outcomes) == 13 and outcomes["outcome"].eq("error").all()
    assert outcomes["reason"].str.contains("cis depth ratio stays above").all()
