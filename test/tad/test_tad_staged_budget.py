"""Genome-agnostic CPU budget contract for the staged workflow.

The budget is a runtime quantity: `TAD_TOTAL_CPU_BUDGET`/`TAD_CONTROLLER_CPUS`
(environment) or the experiment config feed it. Nothing here may hardcode a
chromosome count, a batch count, or the 19-core pilot ceiling.
"""
import json
from pathlib import Path
import sys

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import run_3dnetmod_staged
import tad_staged_cluster as cluster


@pytest.mark.parametrize("total, controller", [(20, 1), (37, 1), (24, 4), (64, 4), (4, 1)])
def test_worker_budget_follows_configured_total_minus_controller(monkeypatch, total, controller):
    monkeypatch.setattr(cluster, "TOTAL_CPU_BUDGET", total)
    monkeypatch.setattr(cluster, "CONTROLLER_CPUS", controller)
    assert cluster.worker_budget("cluster") == total - controller


def test_pilot_defaults_keep_the_nineteen_worker_budget(monkeypatch):
    # Backward compatibility: the existing 20 Mb pilot must not change shape.
    monkeypatch.setattr(cluster, "TOTAL_CPU_BUDGET", 20)
    monkeypatch.setattr(cluster, "CONTROLLER_CPUS", 1)
    assert cluster.worker_budget("cluster") == 19


def test_worker_cpu_cap_is_budget_not_literal_19(monkeypatch):
    monkeypatch.setattr(cluster, "TOTAL_CPU_BUDGET", 37)
    monkeypatch.setattr(cluster, "CONTROLLER_CPUS", 1)
    assert cluster.worker_budget("cluster") == 36
    assert cluster.accepts_worker_cpus(1) is True
    assert cluster.accepts_worker_cpus(36) is True
    assert cluster.accepts_worker_cpus(37) is False
    assert cluster.accepts_worker_cpus(0) is False


def test_whole_genome_config_is_genome_agnostic():
    cfg = yaml.safe_load((REPO / "config/tad-whole-genome-l128.yaml").read_text())
    # The chromosome set comes from the input mcool at runtime, never the config.
    assert "regions" not in cfg or not cfg["regions"]
    assert "max_superregions_per_chromosome" not in cfg
    assert "expected_bins" not in cfg
    # batch_size degrades to one batch per chromosome for any genome size.
    assert cfg["signal"] == "raw"
    assert cfg["resolution"] == 4000
    assert cfg["batch_size"] >= 10**6
    # batch_cpus must fit inside the worker budget implied by the same config.
    assert cfg["total_cpus"] - cfg["controller_cpus"] >= cfg["batch_cpus"]


def test_candidate_argv_uses_a_non_default_budget(monkeypatch, tmp_path):
    # The pilot test pins the default, which is exactly what hid the propagation
    # bug; this asserts the derived argv for a whole-genome budget.
    monkeypatch.setattr(cluster, "TOTAL_CPU_BUDGET", 37)
    monkeypatch.setattr(cluster, "CONTROLLER_CPUS", 1)
    manifest = tmp_path / "input.json"
    output = tmp_path / "N1"
    manifest.write_text(json.dumps({"run_root": str(output), "workflow_python": "/owned/workflow/python",
                                    "science_python": "/owned/science/python"}))
    command = cluster.candidate_argv(manifest, output, "cluster")
    assert command[command.index("--cores") + 1] == "36"
    assert command[command.index("--resources") + 1] == "tad_cpu=36"
    assert command[command.index("--jobs") + 1] == "36"
    assert command[command.index("--local-cores") + 1] == "1"


def test_generated_script_carries_the_budget_into_children(monkeypatch):
    # Cluster scripts are executed by a fresh interpreter that re-imports this
    # module; without these exports every worker silently reverts to 20/1.
    monkeypatch.setattr(cluster, "TOTAL_CPU_BUDGET", 37)
    monkeypatch.setattr(cluster, "CONTROLLER_CPUS", 1)
    script = cluster.shell_script(["true"], {})
    assert "export TAD_TOTAL_CPU_BUDGET=37" in script
    assert "export TAD_CONTROLLER_CPUS=1" in script


def test_generated_script_exports_budget_even_from_a_bare_env(monkeypatch):
    # A caller that passes no environment at all must still propagate the budget.
    monkeypatch.setattr(cluster, "TOTAL_CPU_BUDGET", 64)
    monkeypatch.setattr(cluster, "CONTROLLER_CPUS", 4)
    script = cluster.shell_script(["true"], {"PATH": "/usr/bin"})
    assert "export TAD_TOTAL_CPU_BUDGET=64" in script
    assert "export TAD_CONTROLLER_CPUS=4" in script


# ---------------------------------------------------------------------------
# Task 2: batch planning and the submit-time chromosome-split rejection.
# `plan_batches` is the single implementation; these tests pin its contract
# without any experiment-specific chromosome or superregion constants.
# ---------------------------------------------------------------------------
def test_plan_batches_returns_one_batch_per_chromosome_for_any_input():
    for n_chrom, per in ((1, 5), (2, [10, 5]), (26, [200] * 26), (200, [3] * 200)):
        sizes = [per] * n_chrom if isinstance(per, int) else per
        chroms = {f"chr{i}": [f"c{i}.{j}" for j in range(sizes[i])] for i in range(n_chrom)}
        batches = run_3dnetmod_staged.plan_batches(chroms, batch_cpus=36, batch_size=10**6)
        assert len(batches) == n_chrom
        assert [b["chrom"] for b in batches] == list(chroms)


def test_plan_batches_matches_the_legacy_inline_loop():
    # Behaviour-preserving refactor: reproduce the old inline construction here
    # and require byte-identical output (ids, cpus, grouping).
    chrom_superregions = {"chrA": ["a1", "a2", "a3"], "chrB": ["b1"], "chrC": ["c%d" % i for i in range(5)]}
    batch_cpus, batch_size = 36, 2
    legacy = []
    for chrom, names in chrom_superregions.items():
        for index in range(0, len(names), batch_size):
            chunk = names[index:index + batch_size]
            legacy.append({"id": "%s-%04d" % (chrom, index // batch_size), "chrom": chrom,
                           "superregions": chunk, "cpus": min(batch_cpus, len(chunk))})
    expected = [
        {"id": "chrA-0000", "chrom": "chrA", "superregions": ["a1", "a2"], "cpus": 2},
        {"id": "chrA-0001", "chrom": "chrA", "superregions": ["a3"], "cpus": 1},
        {"id": "chrB-0000", "chrom": "chrB", "superregions": ["b1"], "cpus": 1},
        {"id": "chrC-0000", "chrom": "chrC", "superregions": ["c0", "c1"], "cpus": 2},
        {"id": "chrC-0001", "chrom": "chrC", "superregions": ["c2", "c3"], "cpus": 2},
        {"id": "chrC-0002", "chrom": "chrC", "superregions": ["c4"], "cpus": 1},
    ]
    # The hand-written replay is checked against the literals too, so neither
    # side can drift silently.
    assert legacy == expected
    assert run_3dnetmod_staged.plan_batches(chrom_superregions, batch_cpus, batch_size) == expected


def test_plan_validation_rejects_chromosome_split_into_two_batches():
    run = {"superregions": [{"id": "a", "chrom": "HC04_A06"}, {"id": "b", "chrom": "HC04_A06"}],
           "batches": [{"id": "A-0000", "chrom": "HC04_A06", "superregions": ["a"], "cpus": 36},
                       {"id": "A-0001", "chrom": "HC04_A06", "superregions": ["b"], "cpus": 36}],
           "chrom_order": ["HC04_A06"]}
    with pytest.raises(ValueError, match="HC04_A06") as error:
        run_3dnetmod_staged.validate_plan(run)
    message = str(error.value)
    assert "2 batches" in message
    assert "exactly one batch" in message
    # The minimum batch_size that would keep the chromosome whole: 1 + 1 regions.
    assert "batch_size >= 2" in message


def test_plan_validation_accepts_single_batch_per_chromosome():
    run = {"superregions": [{"id": "a", "chrom": "HC04_A06"}, {"id": "b", "chrom": "HC04_A06"}],
           "batches": [{"id": "A-0000", "chrom": "HC04_A06", "superregions": ["a", "b"], "cpus": 36}],
           "chrom_order": ["HC04_A06"]}
    run_3dnetmod_staged.validate_plan(run)  # must not raise
