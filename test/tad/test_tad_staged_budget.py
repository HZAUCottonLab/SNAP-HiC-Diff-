"""Genome-agnostic CPU budget contract for the staged workflow.

The budget is a runtime quantity: `TAD_TOTAL_CPU_BUDGET`/`TAD_CONTROLLER_CPUS`
(environment) or the experiment config feed it. Nothing here may hardcode a
chromosome count, a batch count, or the 19-core pilot ceiling.
"""
from pathlib import Path
import sys

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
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
    yaml = pytest.importorskip("yaml")
    cfg = yaml.safe_load((REPO / "config/tad-whole-genome-l128.yaml").read_text())
    # The chromosome set comes from the input mcool at runtime, never the config.
    assert "regions" not in cfg or not cfg["regions"]
    assert "max_superregions_per_chromosome" not in cfg
    assert "expected_bins" not in cfg
    # batch_size degrades to one batch per chromosome for any genome size.
    assert cfg["batch_size"] >= 10**6
    # batch_cpus must fit inside the worker budget implied by the same config.
    assert cfg["total_cpus"] - cfg["controller_cpus"] >= cfg["batch_cpus"]
