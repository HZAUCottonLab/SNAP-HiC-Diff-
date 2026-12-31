"""Configuration snapshots preserve merged settings and scientific meaning."""
import copy
import json
from pathlib import Path
import sys

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import locus_heatmap_workflow as workflow
import locus_heatmap_common as common


@pytest.mark.parametrize("sigma", [0.0, 2.5])
def test_effective_configuration_preserves_science_and_explicit_sample_mapping(tmp_path, monkeypatch, sigma):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "config").mkdir()
    pairs = tmp_path / "pairs.yaml"
    pairs.write_text("comparisons:\n- {name: unrelated_label, sample_a: H1398, sample_b: L134}\n")
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    config.update(outdir="figures", locus_heatmap_source_outdir="source", chroms=["chr1"],
                  locus_heatmap_pairs_file=str(pairs), locus_heatmap_boundaries_dir="restored",
                  locus_heatmap_provenance_report="evidence/compatible.json")
    config["locus_heatmap"].update(dpi=72, context_bp=16000, formats=["png"])
    config["smoothing"]["sigma"] = sigma
    config["tad"].update(badregionfilter=True, bad_region_bed="mask.bed")
    (tmp_path / "config/mask.bed").write_text("chr1\t0\t4000\n")
    before = copy.deepcopy(config)
    from track_fixture import seed_tracks
    seed_tracks(tmp_path / 'source')
    result = workflow.effective_heatmap_config(config, "unrelated_label")
    assert config == before
    assert result["sample_a"] == "H1398" and result["sample_b"] == "L134"
    assert result["comparison"] == "unrelated_label"
    assert result["source_outdir"] == "source" and result["output_outdir"] == "figures"
    assert result["chroms"] == ["chr1"]
    assert result["boundaries_a"] == "restored/H1398.multires.unified.boundaries.tsv"
    assert result["provenance_report"] == "evidence/compatible.json"
    assert result["locus_heatmap"]["formats"] == ["png"]
    assert result["locus_heatmap"]["dpi"] == 72
    assert result["locus_heatmap"]["context_bp"] == 16000
    assert result["smoothing"]["sigma"] == sigma
    assert result["meltron"]["cworld_is"] == config["meltron"]["cworld_is"]
    assert result["is_boundary_annotation"] == config["is_boundary_annotation"]
    assert result["tad"]["bad_region_bed"] == str(tmp_path / "config/mask.bed")
    # Relocating the merged scientific config must preserve its fingerprint.
    from verify_locus_heatmap_provenance import scientific_configuration
    original = tmp_path / "config/config.yaml"
    original.write_text(yaml.safe_dump(config))
    snapshot = tmp_path / "figures/nested/effective_config.json"
    common.write_json_if_changed(snapshot, result)
    qc = tmp_path / "matching_qc.tsv"
    qc.write_text("metric\tvalue\njitter_threshold_bp\t12000\n")
    left = scientific_configuration(original, qc, ("H1398", "L134"))[0]
    right = scientific_configuration(snapshot, qc, ("H1398", "L134"))[0]
    assert left == right


def test_snapshot_writer_does_not_rewrite_identical_payload_and_tracks_reversion(tmp_path):
    path = tmp_path / "nested/effective_config.json"
    a, b = {"sigma": 1, "formats": ["png"]}, {"sigma": 2, "formats": ["png"]}
    assert common.write_json_if_changed(path, a) is True
    stamp = path.stat().st_mtime_ns
    assert common.write_json_if_changed(path, dict(reversed(list(a.items())))) is False
    assert path.stat().st_mtime_ns == stamp
    assert common.write_json_if_changed(path, b) is True
    assert json.loads(path.read_text()) == b
    assert common.write_json_if_changed(path, a) is True
    assert json.loads(path.read_text()) == a


def test_cli_normalization_is_scoped_idempotent_and_does_not_mutate_inputs():
    from snakemake.cli import parse_config
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    cli = parse_config(['locus_heatmap={dpi: 72, context_bp: 16000, formats: [png], enabled: true}',
                        'smoothing={sigma: 2.5}'])
    from snakemake.utils import update_config
    update_config(config, cli)
    before, cli_before = copy.deepcopy(config), copy.deepcopy(cli)
    result = workflow.normalize_heatmap_cli(config, cli)
    assert config == before and cli == cli_before
    assert result["locus_heatmap"]["dpi"] == 72
    assert result["locus_heatmap"]["enabled"] is True
    assert result["smoothing"]["sigma"] == 2.5
    assert result == workflow.normalize_heatmap_cli(result, cli)


@pytest.mark.parametrize("field,value", [("dpi", "oops"), ("context_bp", "1.5"), ("enabled", "yes_please")])
def test_invalid_cli_tokens_stay_invalid(field, value):
    from locus_heatmap_config import parse_locus_heatmap_settings
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    normalized = workflow.normalize_heatmap_cli(config, {"locus_heatmap": {field: value}})
    with pytest.raises(ValueError, match=field):
        parse_locus_heatmap_settings(normalized, 4000)


def test_yaml_type_validation_is_not_relaxed_by_cli_normalization():
    from locus_heatmap_config import parse_locus_heatmap_settings
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    config["locus_heatmap"]["dpi"] = "72"
    with pytest.raises(ValueError, match="dpi"):
        parse_locus_heatmap_settings(workflow.normalize_heatmap_cli(config, {}), 4000)


def test_matrix_and_mask_override_paths_follow_the_effective_configuration(tmp_path):
    default = tmp_path / "data/manifest_mcool.tsv"
    default.parent.mkdir()
    default.touch()
    assert workflow.mcool_manifest_path({}, tmp_path) == default
    custom = tmp_path / "custom.tsv"
    config = {"manifest": str(custom)}
    assert workflow.mcool_manifest_path(config, tmp_path) == custom
    # An explicit, missing file must not silently fall back to a stock manifest.
    override = tmp_path / "missing.tsv"
    config["mcool_manifest"] = str(override)
    assert workflow.mcool_manifest_path(config, tmp_path) == override
    config["tad"] = dict(badregionfilter=True, bad_region_bed="mask.bed")
    overlay = tmp_path / "overlay.yaml"
    overlay.write_text(yaml.safe_dump(config))
    assert workflow.heatmap_bad_region_path(config, [overlay]) == str(tmp_path / "mask.bed")
