import os
import subprocess
from pathlib import Path


REPO = Path(__file__).resolve().parents[2]

COMPARISON = "TESTA_vs_TESTB"


def _isolated_workdir(path):
    """A scratch tree of symlinks to the repository's own entries.

    ``.snakemake``, ``results`` and ``tmp`` are deliberately left out: the dry
    run needs somewhere disposable for its metadata store and a results tree
    that holds only the checkpoint table this test seeds.
    """
    path.mkdir(parents=True, exist_ok=True)
    skip = {".snakemake", ".git", "tmp", ".worktrees", "results", "__pycache__"}
    for entry in REPO.iterdir():
        if entry.name in skip:
            continue
        link = path / entry.name
        if not link.exists():
            link.symlink_to(entry, target_is_directory=entry.is_dir())
    return path


def _seed_scan_checkpoint(workdir, batch_ids):
    """Write the batches table the scan checkpoint would have produced."""
    locus_root = (
        workdir
        / "results"
        / "multiscale"
        / "r4000"
        / COMPARISON
        / "is_change"
        / "locus_heatmaps"
    )
    locus_root.mkdir(parents=True, exist_ok=True)
    rows = ["batch_id\tlocus_id"]
    rows += ["{}\t{}:1".format(batch_id, COMPARISON) for batch_id in batch_ids]
    (locus_root / "batches.tsv").write_text("\n".join(rows) + "\n")
    for batch_id in batch_ids:
        (locus_root / "batch_{}.manifest.tsv".format(batch_id)).write_text("locus_id\n")
        (locus_root / "batch_{}.done".format(batch_id)).write_text("")
    return locus_root


def _prune_dry_run(tmp_path, batch_ids, cohort=False):
    """Build the DAG for prune_report.tsv without touching real data."""
    import json
    import sys
    import yaml

    sys.path.insert(0, str(REPO / "scripts"))
    from locus_heatmap_workflow import effective_heatmap_config

    workdir = _isolated_workdir(tmp_path / "workdir")
    # Prune now consumes the canonical configuration as well as the scan.
    # Bind the synthetic comparison faithfully instead of relying on the
    # production pairs file, which contains no TESTA_vs_TESTB entry.
    pairs = tmp_path / "pairs.yaml"
    pairs.write_text("comparisons:\n- {name: TESTA_vs_TESTB, sample_a: TESTA, sample_b: TESTB}\n")
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    config["locus_heatmap_pairs_file"] = str(pairs)
    locus_root = _seed_scan_checkpoint(workdir, batch_ids)
    (locus_root / "effective_config.json").write_text(
        json.dumps(effective_heatmap_config(config, COMPARISON, resolve_tracks=False)) + "\n")
    target = (
        "results/multiscale/r4000/{}/is_change/locus_heatmaps/prune_report.tsv".format(
            COMPARISON
        )
    )
    completed = subprocess.run(
        [
            "snakemake",
            "-n",
            "-s",
            str(REPO / "Snakefile"),
            "--config",
            "locus_heatmap_pairs_file=" + str(pairs),
            *(["cohort_sample_baselines=" + str(tmp_path / "baselines"),
               "cohort_code_provenance=" + str(tmp_path / "code"),
               "effective_config_path=" + str(REPO / "config/config.yaml")] if cohort else []),
            "--rerun-triggers",
            "mtime",
            "--allowed-rules",
            "prune_locus_heatmaps",
            "--",
            target,
        ],
        cwd=workdir,
        text=True,
        capture_output=True,
        env={
            **os.environ,
            "PYTHONDONTWRITEBYTECODE": "1",
            "XDG_CACHE_HOME": str(tmp_path / "cache"),
        },
        timeout=300,
    )
    return completed, completed.stdout + completed.stderr


def test_rules_file_declares_the_four_stages():
    rules = (REPO / "rules" / "locus_heatmap.smk").read_text()
    assert "rule filter_locus_heatmap:" in rules
    assert "checkpoint scan_locus_heatmap:" in rules
    assert "rule plot_locus_heatmap_batch:" in rules
    assert "rule prune_locus_heatmaps:" in rules
    assert rules.count("batch_{batch_id}") >= 3


def test_batch_rule_is_one_job_per_batch_with_serial_loci():
    rules = (REPO / "rules" / "locus_heatmap.smk").read_text()
    block = rules.split("rule plot_locus_heatmap_batch:", 1)[1].split("rule prune", 1)[0]
    assert "threads: 1" in block
    assert "loci_per_batch" not in block
    assert "--batch-id" in block


def test_scan_rule_consumes_the_filtered_table():
    rules = (REPO / "rules" / "locus_heatmap.smk").read_text()
    block = rules.split("\ncheckpoint scan_locus_heatmap:", 1)[1].split(
        "\nrule plot_locus_heatmap_batch:", 1
    )[0]
    assert 'annotated=rules.filter_locus_heatmap.output.retained' in block
    assert "--annotated" in block
    assert '--config "{input.config}"' in block


def test_prune_runs_locally_so_the_checkpoint_is_never_re_expanded():
    """Prune must be declared local.

    Its input function reads the scan checkpoint. A cluster job is re-expanded
    on the worker by an inner Snakemake that does not inherit
    ``--allowed-rules``, so the worker re-resolves the checkpoint and schedules
    its upstream (`compute_gap_qc` asks for 80 threads) inside a one-core job,
    which is killed at the memory limit before prune's shell runs. Local
    execution keeps that expansion in the driver, whose DAG is already resolved.

    Inline ``localrule <name>:`` blocks do not parse in this snakemake version
    when the rule declares a ``report=`` output, so the ``localrules:``
    directive is the form that works.
    """
    rules = (REPO / "rules" / "locus_heatmap.smk").read_text()
    assert "localrules: prune_locus_heatmaps" in rules
    assert "\nlocalrule prune_locus_heatmaps:" not in rules
    assert "\nrule prune_locus_heatmaps:" in rules


def test_prune_rule_depends_on_every_batch_manifest():
    rules = (REPO / "rules" / "locus_heatmap.smk").read_text()
    assert "def locus_batch_manifests(wildcards):" in rules
    assert "checkpoints.scan_locus_heatmap.get(comparison=wildcards.comparison)" in rules
    block = rules.split("rule prune_locus_heatmaps:", 1)[1]
    assert "manifests=locus_batch_manifests" in block


def test_snakefile_parses_settings_and_guards_the_dependency():
    snakefile = (REPO / "Snakefile").read_text()
    assert "from locus_heatmap_config import parse_locus_heatmap_settings" in snakefile
    assert "LOCUS_HEATMAP = parse_locus_heatmap_settings(" in snakefile
    assert "locus_heatmap.enabled requires" in snakefile
    assert 'include: "rules/locus_heatmap.smk"' in snakefile
    assert snakefile.index('include: "rules/is_boundary_annotation.smk"') < snakefile.index(
        'include: "rules/locus_heatmap.smk"'
    )


def test_rule_all_includes_the_prune_report():
    snakefile = (REPO / "Snakefile").read_text()
    assert "LOCUS_HEATMAP_ALL_OUTPUTS" in snakefile
    assert "prune_report.tsv" in snakefile
    all_block = snakefile.split("rule all:", 1)[1]
    assert "LOCUS_HEATMAP_ALL_OUTPUTS" in all_block


def test_config_block_is_present_and_enabled():
    import yaml

    config = yaml.safe_load((REPO / "config" / "config.yaml").read_text())
    block = config["locus_heatmap"]
    assert block["enabled"] is True
    assert block["loci_per_batch"] == 50
    assert block["context_bp"] == 300000
    assert block["resolution"] == config["resolution"]
    assert block["formats"] == ["png", "pdf"]


def test_scan_uses_the_point_state_table_path():
    rules = (REPO / "rules" / "locus_heatmap.smk").read_text()
    assert 'annotated_locus_path(w.comparison, "primary")' in rules


def test_config_requires_point_state_panels_only():
    import yaml

    cfg = yaml.safe_load((REPO / "config" / "config.yaml").read_text())
    assert "point_state" not in cfg["locus_heatmap"]  # derived, not configured
    assert cfg["locus_heatmap"]["enabled"] is True


def test_prune_dag_builds_with_one_manifest_per_batch(tmp_path):
    """The prune input function must substitute the comparison before expanding.

    ``locus_batch_manifests`` used to expand ``LOCUS_HEATMAP_ROOT`` while it
    still carried a literal ``{comparison}`` placeholder, so snakemake raised
    ``WildcardError: No values given for wildcard 'comparison'`` at DAG build.
    """
    completed, plan = _prune_dry_run(tmp_path, ["b0000", "b0001"])

    assert completed.returncode == 0, plan
    assert "WildcardError" not in plan
    assert "prune_locus_heatmaps" in plan
    assert COMPARISON in plan


def test_prune_dag_still_builds_when_the_scan_declares_no_batches(tmp_path):
    completed, plan = _prune_dry_run(tmp_path, [])

    assert completed.returncode == 0, plan
    assert "WildcardError" not in plan
    assert "prune_locus_heatmaps" in plan


def test_empty_cohort_prune_requires_provenance_even_without_plot_batches(tmp_path):
    completed, plan = _prune_dry_run(tmp_path, [], cohort=True)
    # With only prune allowed, the absent report must prevent completion.
    assert completed.returncode != 0, plan
    assert 'TESTA_vs_TESTB.locus_heatmap_provenance.json' in plan
    assert 'MissingInputException' in plan
