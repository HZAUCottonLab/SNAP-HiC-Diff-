from pathlib import Path
import sys

import pytest
import yaml


REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from cworld_is_config import parse_cworld_is_settings
from is_change_config import ConfigError, parse_is_change_settings


@pytest.fixture
def valid_config():
    return {
        "meltron": {
            "cworld_is": {
                "source_resolution_bp": 4000,
                "is_distances_bp": [
                    32000, 60000, 92000, 120000, 152000,
                    180000, 212000, 240000, 272000, 300000,
                ],
                "ids_divisor": 2,
                "chrom_job_threads": 4,
                "merge_job_threads": 4,
            }
        },
        "is_change": {
            "meltron_score_threshold": 5.0,
            "merge_gap_bp": 0,
            "context_bp": 300000,
            "local_radius_bins": 1,
            "min_local_valid_fraction": 2 / 3,
            "flank_fraction_of_scale": 0.25,
            "min_flank_bins": 2,
            "min_flank_valid_fraction": 0.80,
            "max_missing_run_bins": 1,
            "high_percentile": 0.95,
            "broad_percentile": 0.90,
            "spatial_cluster_tolerance_bp": 12000,
            "min_primary_scale_bands": 2,
            "scale_bands": {
                "small": [32000, 60000, 92000],
                "medium": [120000, 152000, 180000],
                "large": [212000, 240000, 272000, 300000],
            },
            "diagnostic_plot_top_n": 50,
        },
    }


def test_parses_scales_and_bands(valid_config):
    cworld = parse_cworld_is_settings(valid_config)
    settings = parse_is_change_settings(valid_config, cworld)
    assert settings.resolution_bp == 4000
    assert settings.merge_gap_bp == 0
    assert settings.min_primary_scale_bands == 2
    assert settings.scale_bands["small"] == (32000, 60000, 92000)


def test_omitted_diagnostic_plot_limit_defaults_to_fifty(valid_config):
    del valid_config["is_change"]["diagnostic_plot_top_n"]
    assert parse_is_change_settings(valid_config, parse_cworld_is_settings(valid_config)).diagnostic_plot_top_n == 50


def test_zero_diagnostic_plot_limit_means_plot_all_regions(valid_config):
    valid_config["is_change"]["diagnostic_plot_top_n"] = 0

    settings = parse_is_change_settings(valid_config, parse_cworld_is_settings(valid_config))

    assert settings.diagnostic_plot_top_n == 0


@pytest.mark.parametrize("value", [-1, 1.0, True, "0"])
def test_diagnostic_plot_limit_rejects_negative_noninteger_or_boolean(valid_config, value):
    valid_config["is_change"]["diagnostic_plot_top_n"] = value

    with pytest.raises(ConfigError, match="diagnostic_plot_top_n"):
        parse_is_change_settings(valid_config, parse_cworld_is_settings(valid_config))


def test_repository_config_uses_exact_two_of_three_local_fraction():
    with (REPO / "config" / "config.yaml").open() as handle:
        config = yaml.safe_load(handle)

    assert config["is_change"]["min_local_valid_fraction"] == 2 / 3


@pytest.mark.parametrize(
    ("mutate", "message"),
    [
        (
            lambda c: c["is_change"].update(raw_knn_pvalue_threshold=0.05),
            "candidate_screen.pvalue_threshold",
        ),
        (
            lambda c: c["meltron"].update(min_significant=1),
            "candidate_screen.min_metrics",
        ),
        (lambda c: c["is_change"].update(merge_gap_bp=1), "merge_gap_bp"),
        (lambda c: c["is_change"].update(high_percentile=1.0), "high_percentile"),
        (
            lambda c: c["is_change"].update(min_flank_valid_fraction=0.79),
            "min_flank_valid_fraction",
        ),
        (lambda c: c["is_change"].update(scale_bands={"small": [32000]}), "partition"),
        (lambda c: c["is_change"].update(min_primary_scale_bands=1), "exactly two"),
        (lambda c: c["is_change"].update(min_primary_scale_bands=3), "exactly two"),
    ],
)
def test_rejects_invalid_values(valid_config, mutate, message):
    mutate(valid_config)
    with pytest.raises(ConfigError, match=message):
        parse_is_change_settings(valid_config, parse_cworld_is_settings(valid_config))
