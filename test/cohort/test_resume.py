from pathlib import Path
import sys
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))


def test_resume_skips_only_audited_ready_pairs():
    from cohort_runner import pending_comparisons
    pairs = [dict(name="A_vs_B"), dict(name="A_vs_C")]
    assert pending_comparisons(pairs, {"A_vs_B"}) == ["A_vs_C"]


def test_snapshot_cannot_change_in_place(tmp_path):
    from cohort_runner import immutable_config
    p = tmp_path / "a.yaml"
    immutable_config(p, dict(resolution=4000))
    immutable_config(p, dict(resolution=4000))
    with pytest.raises(ValueError, match="immutable"):
        immutable_config(p, dict(resolution=8000))


def test_insufficient_cpu_or_storage_blocks_submission():
    from cohort_runner import resource_jobs
    assert resource_jobs(640, 8) == 8
    assert resource_jobs(160, 32) == 2
    with pytest.raises(ValueError):
        resource_jobs(79, 8)


def test_snapshot_preserves_numeric_resolution_keys(tmp_path):
    import yaml
    from cohort_runner import Controller
    (tmp_path / "config").mkdir()
    config = dict(outdir="/r", window_compare={}, meltron=dict(cworld_is={}),
                  tad=dict(d=dict(resolution_overrides={4000: dict(size_threshold_bins=10)})))
    (tmp_path / "config/base.yaml").write_text(yaml.safe_dump(config))
    (tmp_path / "manifest.tsv").write_text("sample_id\tcool_uri\nA\ta.mcool\n")
    _, snapshot = Controller(tmp_path).snapshot("test", tmp_path / "pairs.yaml")
    assert list(snapshot["tad"]["d"]["resolution_overrides"]) == [4000]


def test_running_controller_reads_capacity_confirmation_before_comparisons(tmp_path):
    import yaml, json
    from cohort_runner import Controller
    (tmp_path / 'config').mkdir()
    (tmp_path / 'config/base.yaml').write_text(yaml.safe_dump(dict(outdir='/r')))
    (tmp_path / 'manifest.tsv').write_text('sample_id\tcool_uri\nA\ta\n')
    controller = Controller(tmp_path)
    assert controller.jobs == 8
    (tmp_path / 'resource_policy.json').write_text(json.dumps(dict(cpu_budget=160, storage_budget_bytes=123)))
    controller.reload_policy()
    assert controller.jobs == 2
    assert controller.policy['storage_budget_bytes'] == 123
