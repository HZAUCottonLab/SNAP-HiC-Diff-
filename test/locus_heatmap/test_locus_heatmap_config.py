from pathlib import Path
import sys

import pytest
import yaml


REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from locus_heatmap_config import parse_locus_heatmap_settings


def base_config():
    return {
        "resolution": 4000,
        "locus_heatmap": {
            "enabled": True,
            "loci_per_batch": 50,
            "context_bp": 300000,
            "resolution": 4000,
            "panels": ["raw", "iced", "ln_oe", "gap_filled", "zscore", "gaussian", "delta"],
            "colour_percentiles": [2, 98],
            "delta_percentiles": [1, 99],
            "dpi": 300,
            "formats": ["png", "pdf"],
            "gap_scale": "w100",
            "max_bins": 2000,
        },
    }


def test_valid_config_round_trips():
    settings = parse_locus_heatmap_settings(base_config(), 4000)
    assert settings.enabled is True
    assert settings.loci_per_batch == 50
    assert settings.context_bp == 300000
    assert settings.colour_percentiles == (2.0, 98.0)
    assert settings.delta_percentiles == (1.0, 99.0)
    assert settings.formats == ("png", "pdf")
    assert settings.gap_scale == "w100"
    assert settings.max_fill_gap_bins == 3
    assert settings.is_window_bp == 32000
    assert settings.layout_version == 'tracks_v2'


@pytest.mark.parametrize(('field', 'value'), [
    ('max_fill_gap_bins', True), ('max_fill_gap_bins', -1),
    ('is_window_bp', True), ('is_window_bp', 32001),
    ('layout_version', 'legacy'),
])
def test_redesign_settings_reject_invalid_values(field, value):
    config = base_config()
    config['locus_heatmap'][field] = value
    with pytest.raises(ValueError, match='LOCUS_HEATMAP_CONFIG_INVALID'):
        parse_locus_heatmap_settings(config, 4000)


def test_repo_config_parses_with_the_real_resolution():
    config = yaml.safe_load((REPO / "config" / "config.yaml").read_text())
    settings = parse_locus_heatmap_settings(config, config["resolution"])
    assert settings.enabled is True


def test_missing_block_is_named():
    with pytest.raises(ValueError, match="LOCUS_HEATMAP_CONFIG_INVALID"):
        parse_locus_heatmap_settings({"resolution": 4000}, 4000)


def test_resolution_must_match_pipeline():
    config = base_config()
    config["locus_heatmap"]["resolution"] = 8000
    with pytest.raises(ValueError, match="resolution must equal the pipeline resolution"):
        parse_locus_heatmap_settings(config, 4000)


def test_context_must_align_to_grid():
    config = base_config()
    config["locus_heatmap"]["context_bp"] = 300001
    with pytest.raises(ValueError, match="context_bp must align"):
        parse_locus_heatmap_settings(config, 4000)


def test_unknown_panel_rejected():
    config = base_config()
    config["locus_heatmap"]["panels"] = [
        "raw", "iced", "ln_oe", "gap_filled", "zscore", "gaussian", "delta", "phase",
    ]
    with pytest.raises(ValueError, match="unknown entries"):
        parse_locus_heatmap_settings(config, 4000)


def test_missing_required_panel_rejected():
    config = base_config()
    config["locus_heatmap"]["panels"] = ["raw", "iced", "delta"]
    with pytest.raises(ValueError, match="must list every required panel"):
        parse_locus_heatmap_settings(config, 4000)


def test_unknown_format_rejected():
    config = base_config()
    config["locus_heatmap"]["formats"] = ["png", "jpeg"]
    with pytest.raises(ValueError, match="unknown entries"):
        parse_locus_heatmap_settings(config, 4000)


def test_percentiles_must_ascend():
    config = base_config()
    config["locus_heatmap"]["colour_percentiles"] = [98, 2]
    with pytest.raises(ValueError, match="0 <= low < high <= 100"):
        parse_locus_heatmap_settings(config, 4000)


def test_enabled_must_be_boolean():
    config = base_config()
    config["locus_heatmap"]["enabled"] = "yes"
    with pytest.raises(ValueError, match="enabled must be a boolean"):
        parse_locus_heatmap_settings(config, 4000)


def test_positive_integer_fields_are_checked():
    config = base_config()
    config["locus_heatmap"]["loci_per_batch"] = 0
    with pytest.raises(ValueError, match="loci_per_batch must be a positive integer"):
        parse_locus_heatmap_settings(config, 4000)
