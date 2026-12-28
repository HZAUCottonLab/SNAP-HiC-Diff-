"""Benchmark mode without 3DNetMod, and TAD calls at 4 and 20 kb only (section 5.3b)."""
from copy import deepcopy
import os
from pathlib import Path
import re
import subprocess
import sys

import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from cworld_is_config import parse_cworld_is_settings
from is_boundary_config import parse_is_boundary_settings
from locus_heatmap_tracks import track_source_paths
from tad_config import TAD_RESOLUTIONS, TadConfigError, parse_tad_settings

NETMOD_RULES = {"prepare_tad", "call_tad", "extract_tad_boundaries", "merge_tad_boundaries"}
ANNOTATION_RULES = {"unify_tad_boundaries", "call_tad_boundary_events",
                    "annotate_is_change_boundaries", "permute_is_boundary_association"}


def repository_config():
    return yaml.safe_load((REPO / "config" / "config.yaml").read_text())


def benchmark_config():
    config = repository_config()
    config["tad"]["enabled"] = False
    config["is_boundary_annotation"]["enabled"] = False
    config["is_boundary_annotation"]["permutation"]["enabled"] = False
    config["locus_heatmap"]["enabled"] = False
    return config


# ── settings ─────────────────────────────────────────────────────────────────

def test_the_repository_calls_tads_at_4_and_20_kb():
    config = repository_config()
    settings = parse_tad_settings(config)
    assert settings.enabled is True
    assert settings.resolutions == TAD_RESOLUTIONS == (4000, 20000)
    parse_is_boundary_settings(config, parse_cworld_is_settings(config), settings)


def test_enabled_defaults_to_true():
    config = repository_config()
    config["tad"].pop("enabled", None)
    assert parse_tad_settings(config).enabled is True


@pytest.mark.parametrize("resolutions", [
    [4000, 8000, 20000], [4000], [20000], [4000, 4000, 20000], [4000, 10000]])
def test_other_resolution_sets_are_rejected_when_enabled(resolutions):
    config = repository_config()
    config["tad"]["resolutions"] = resolutions
    with pytest.raises(TadConfigError, match=r"ERROR\[TAD_CONFIG_INVALID\].*4000,20000"):
        parse_tad_settings(config)


def test_an_mcool_without_8kb_is_enough():
    config = repository_config()
    config["convert"]["resolutions"] = [2000, 4000, 10000, 20000, 40000, 100000]
    assert parse_tad_settings(config).resolutions == (4000, 20000)


def test_enabled_requires_the_layers_and_disabled_does_not():
    config = benchmark_config()
    config["convert"]["resolutions"] = [4000]
    assert parse_tad_settings(config).enabled is False
    config["tad"]["enabled"] = True
    with pytest.raises(TadConfigError, match="convert.resolutions"):
        parse_tad_settings(config)


@pytest.mark.parametrize("value", ["false", 0, 1, None])
def test_enabled_must_be_boolean(value):
    config = repository_config()
    config["tad"]["enabled"] = value
    with pytest.raises(TadConfigError, match="tad.enabled"):
        parse_tad_settings(config)


def test_disabled_settings_still_satisfy_the_boundary_parser():
    config = benchmark_config()
    settings = parse_is_boundary_settings(
        config, parse_cworld_is_settings(config), parse_tad_settings(config))
    assert settings.enabled is False


@pytest.mark.parametrize("resolutions", [[4000, 8000, 20000], [10000], [2000, 40000], []])
def test_disabled_tad_resolutions_do_not_reach_the_boundary_parser(resolutions):
    config = benchmark_config()
    config["tad"]["resolutions"] = resolutions
    settings = parse_is_boundary_settings(
        config, parse_cworld_is_settings(config), parse_tad_settings(config))
    assert settings.base_bin_bp == 4000 and settings.jitter_fallback_bp == 20000


def test_the_boundary_grid_is_still_checked_when_tads_are_disabled():
    config = benchmark_config()
    config["is_boundary_annotation"]["base_bin_bp"] = 2000
    with pytest.raises(ValueError, match="base_bin_bp"):
        parse_is_boundary_settings(
            config, parse_cworld_is_settings(config), parse_tad_settings(config))


@pytest.mark.parametrize("key, value", [("base_bin_bp", 20000), ("jitter_fallback_bp", 40000)])
def test_the_boundary_parser_still_checks_enabled_tad_resolutions(key, value):
    config = repository_config()
    config["is_boundary_annotation"][key] = value
    with pytest.raises(ValueError, match=key):
        parse_is_boundary_settings(
            config, parse_cworld_is_settings(config), parse_tad_settings(config))


def test_conversion_builds_no_8kb_layer():
    assert repository_config()["convert"]["resolutions"] == [4000, 10000, 20000, 100000]


def test_track_sources_need_no_8kb_boundary_files(tmp_path):
    paths = track_source_paths(tmp_path, "A", "B", ["chr1"], 32000, resolve_bedgraphs=False)
    boundaries = [Path(value).name for key, value in paths.items() if key.endswith("/boundary")]
    assert len(boundaries) == 8 and not any(".8kb." in name for name in boundaries)


# ── workflow plans ───────────────────────────────────────────────────────────

@pytest.fixture
def plan(tmp_path):
    """Dry-run the real Snakefile on empty placeholder inputs."""
    work = tmp_path / "work"
    (work / "data").mkdir(parents=True)
    (work / "config").mkdir()
    for name in ("scripts", "rules", "env"):
        (work / name).symlink_to(REPO / name, target_is_directory=True)
    rows = []
    for sample in ("H1398", "L134"):
        mcool = work / "data" / f"{sample}.mcool"
        mcool.touch()
        rows.append((sample, mcool, "cotton"))
    manifest = pd.DataFrame(rows, columns=["sample_id", "cool_uri", "assembly"])
    for name in ("manifest.tsv", "manifest_mcool.tsv"):
        manifest.to_csv(work / "data" / name, sep="\t", index=False)
    (work / "data" / "window_compare_pairs.yaml").write_text(
        (REPO / "data" / "window_compare_pairs.yaml").read_text())
    (work / "config" / "chroms.yaml").write_text("chroms: [HC04_A01]\n")

    def run(config, *targets):
        config = deepcopy(config)
        for number, preset in enumerate(config["knn_empirical_pvalue"]["background_presets"]):
            preset["file"] = str(work / f"background_{number}.tsv")
            Path(preset["file"]).touch()
        (work / "config" / "config.yaml").write_text(yaml.safe_dump(config))
        done = subprocess.run(
            ["snakemake", "-n", "-p", "-s", str(REPO / "Snakefile"),
             "--configfile", "config/config.yaml", "--", *targets],
            cwd=work, capture_output=True, text=True,
            env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "XDG_CACHE_HOME": str(tmp_path / "cache")})
        text = done.stdout + done.stderr
        return done.returncode, set(re.findall(r"^(?:local)?(?:rule|checkpoint) (\w+):", text, re.M)), text
    return run


def test_benchmark_mode_plans_calls_without_3dnetmod(plan):
    code, rules, text = plan(benchmark_config(), "all")
    assert code == 0, text
    assert {"compute_is", "call_is_change_loci"} & rules, text
    assert "call_is_change_loci" in rules
    assert not rules & (NETMOD_RULES | ANNOTATION_RULES)
    # Both samples' units leave the background without being written anywhere by hand.
    assert '--exclude-accessions "H1398,L134"' in text
    assert "config/benchmark_sample_units.tsv" in text and "H1398_vs_L134.background.json" in text
    assert "--knn-k-cap 10000" in text


def test_default_mode_plans_3dnetmod_at_4_and_20_kb_only(plan):
    config = repository_config()
    config["locus_heatmap"]["enabled"] = False
    code, rules, text = plan(config, "all")
    assert code == 0, text
    assert NETMOD_RULES <= rules
    assert {"unify_tad_boundaries", "annotate_is_change_boundaries"} <= rules
    assert "H1398.4kb.raw.3dnetmod.bed" in text and "H1398.20kb.raw.3dnetmod.bed" in text
    assert ".8kb." not in text


def test_annotation_cannot_run_without_3dnetmod(plan):
    config = benchmark_config()
    config["is_boundary_annotation"]["enabled"] = True
    code, _, text = plan(config, "all")
    assert code != 0
    assert "ERROR[TAD_CONFIG_INVALID]" in text and "is_boundary_annotation.enabled" in text


@pytest.mark.parametrize("method", ["legacy", "staged"])
def test_disabled_empty_resolutions_skip_tad_rules_and_targets(plan, method):
    config = benchmark_config()
    config["tad"].update(method=method, resolutions=[])
    code, rules, text = plan(config, "tads_all", "all")
    assert code == 0, text
    assert "call_is_change_loci" in rules
    assert not rules & (NETMOD_RULES | ANNOTATION_RULES)
    assert "tad_boundaries/" not in text
