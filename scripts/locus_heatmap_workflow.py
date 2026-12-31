"""Read-only path and sample context shared by both heatmap workflow entries."""
from pathlib import Path
from types import SimpleNamespace
from copy import deepcopy
from dataclasses import asdict
import json
from math import isfinite

import yaml


def normalize_heatmap_cli(config, cli_overrides):
    """Restore scalar types lost by Snakemake's nested CLI BaseLoader.

    Only explicitly supplied, declared numeric/boolean fields are converted;
    configfile values retain the strict validation of the normal parser.
    Copies keep raw Snakemake config/params identical on driver and workers.
    """
    result = deepcopy(config)
    heatmap = cli_overrides.get("locus_heatmap", {})
    if isinstance(heatmap, dict):
        for field in ("enabled", "loci_per_batch", "context_bp", "resolution", "dpi", "max_bins", "max_fill_gap_bins", "is_window_bp",
                      "aggregate_half_width_bp",
                      "colour_percentiles", "delta_percentiles", "drop_lowest_delta_is_percent"):
            if field not in heatmap:
                continue
            value = heatmap[field]
            if isinstance(value, list):
                value = [yaml.safe_load(item) if isinstance(item, str) else item for item in value]
            elif isinstance(value, str):
                value = yaml.safe_load(value)
            result["locus_heatmap"][field] = value
    smoothing = cli_overrides.get("smoothing", {})
    if isinstance(smoothing, dict) and "sigma" in smoothing:
        sigma = smoothing["sigma"]
        result["smoothing"]["sigma"] = yaml.safe_load(sigma) if isinstance(sigma, str) else sigma
    return result


def prebuilt_heatmap_environment(repo_root, conda_prefix):
    """Require the exact completed environment before Snakemake can deploy it.

    Use the installed engine's hash routine without constructing a workflow or
    invoking conda. This workflow's specification has no pin/deploy sidecars;
    reject such additions until their environment is explicitly validated.
    """
    from snakemake.deployment.conda import Env

    specification = Path(repo_root) / "env/SNAP-HiC-Diff.yaml"
    if specification.with_suffix(".post-deploy.sh").exists() or list(specification.parent.glob(specification.stem + ".*.pin.txt")):
        raise ValueError(f"cannot verify prebuilt environment with auxiliary files: {specification}")
    inputs = SimpleNamespace(name=None, dir=None, _envs_dir=str(conda_prefix),
                             _container_img=None, content=specification.read_bytes(),
                             content_deploy=None, content_pin=None)
    digest = Env._get_hash(inputs, include_location=True, include_container_img=True)
    environment = Path(conda_prefix) / (digest + "_")
    marker = Path(str(environment) + ".env_setup_done")
    if not (environment / "bin/python").is_file() or not marker.is_file():
        raise FileNotFoundError(
            f"required completed prebuilt environment is missing: {environment}; specification={specification}"
        )
    return str(environment)


def heatmap_context(config, repo_root):
    """Resolve output paths separately from existing upstream analysis inputs.

    Relative paths retain Snakemake's working-directory semantics. A pairs file
    that is not present there is resolved against the checkout, as with the
    default pipeline data files. Importing this module or building the context
    never creates directories or configuration snapshots.
    """
    outdir = str(config["outdir"]).rstrip("/")
    source = str(config.get("locus_heatmap_source_outdir", outdir)).rstrip("/")
    resolution = config["resolution"]
    pairs_path = Path(config.get("locus_heatmap_pairs_file") or
                      config.get("window_compare", {}).get("pairs_file", "data/window_compare_pairs.yaml"))
    if not pairs_path.is_absolute() and not pairs_path.exists():
        pairs_path = Path(repo_root) / pairs_path
    pairs = {}
    definitions = {}
    if pairs_path.exists():
        with pairs_path.open() as handle:
            rows = (yaml.safe_load(handle) or {}).get("comparisons") or []
        for row in rows:
            name = row["name"]
            if name in pairs:
                raise ValueError(f"duplicate comparison {name} in {pairs_path}")
            pairs[name] = (row["sample_a"], row["sample_b"])
            definitions[name] = row
    manifest = Path(config.get("manifest") or "data/manifest.tsv")
    if not manifest.is_absolute() and not manifest.exists():
        manifest = Path(repo_root) / manifest
    return {
        "OUTDIR": outdir,
        "SOURCE_OUTDIR": source,
        "MULTISCALE_ROOT": f"{outdir}/multiscale/r{resolution}",
        "SOURCE_MULTISCALE_ROOT": f"{source}/multiscale/r{resolution}",
        "SCALE_ROOT": f"{source}/window_scales/r{resolution}",
        "CHROMS": list(config.get("chroms", [])),
        "COMPARISON_SAMPLES": pairs,
        "PAIR_DEFINITIONS": definitions,
        "PAIRS_PATH": str(pairs_path),
        "LABEL_MANIFEST": str(manifest),
        "LABEL_SOURCES": [str(p) for p in (pairs_path, manifest) if p.is_file()],
    }


def aggregate_sources(source, samples, chroms, resolution, gap_scale):
    """Use the same path spelling for the cold DAG and the runtime reader."""
    root = Path(source)
    gaps = root / "window_scales" / f"r{resolution}" / gap_scale / "windows"
    return {
        (sample, chrom): (
            str(root / "balanced" / sample / f"{sample}__{chrom}_iced.cool"),
            str(root / "oe" / sample / f"{sample}__{chrom}_oe.npz"),
            str(gaps / sample / f"{sample}__{chrom}_gaps.tsv"),
        )
        for sample in samples for chrom in chroms
    }


def mcool_manifest_path(config, repo_root):
    """Respect explicit matrix lists and the standard conversion output."""
    override = config.get("mcool_manifest") or config.get("manifest_mcool")
    manifest = Path(config.get("manifest") or "data/manifest.tsv")
    if override:
        manifest = Path(override)
    elif manifest == Path("data/manifest.tsv"):
        converted = Path(repo_root) / "data/manifest_mcool.tsv"
        if converted.is_file():
            return converted
    return manifest if manifest.is_absolute() or manifest.exists() else Path(repo_root) / manifest


def provenance_report_path(config, source, comparison):
    pattern = str(config.get("locus_heatmap_provenance_report",
                             f"{source}/tad_boundary_events/{{comparison}}.locus_heatmap_provenance.json"))
    return pattern.replace("{comparison}", comparison)


def heatmap_bad_region_path(config, overlays=()):
    """Keep the mask relative to the file defining it, even after relocating the snapshot."""
    tad = config.get("tad", {})
    bad = tad.get("bad_region_bed")
    if not tad.get("badregionfilter") or not bad:
        return None
    if Path(bad).is_absolute():
        return str(bad)
    for filename in reversed(overlays):
        path = Path(filename)
        if (yaml.safe_load(path.read_text()) or {}).get("tad", {}).get("bad_region_bed") == bad:
            return str((path.parent / bad).resolve())
    return str((Path("config") / bad).resolve())


def effective_heatmap_config(config, comparison, *, resolve_tracks=True):
    """Return the complete merged config with explicit normalized render inputs.

    Science parsers consume the same snapshot as rendering. In particular,
    relocating it must preserve the existing config/config.yaml-relative bad
    region path used by the upstream boundary workflow.
    """
    from locus_heatmap_config import parse_locus_heatmap_settings, display_labels
    from locus_heatmap_tracks import track_source_paths

    context = heatmap_context(config, Path(__file__).resolve().parents[1])
    settings = parse_locus_heatmap_settings(config, config["resolution"])
    sample_a, sample_b = context["COMPARISON_SAMPLES"][comparison]
    sigma = config["smoothing"]["sigma"]
    if isinstance(sigma, bool) or not isinstance(sigma, (int, float)) or not isfinite(sigma) or sigma < 0:
        raise ValueError("smoothing.sigma must be finite and nonnegative")
    result = deepcopy(config)
    result["locus_heatmap"] = asdict(settings)
    result["display_labels"] = display_labels(
        config, comparison, sample_a, sample_b,
        pair=context["PAIR_DEFINITIONS"][comparison], manifest=context["LABEL_MANIFEST"],
    )
    result["smoothing"]["sigma"] = float(sigma)
    result['track_source_paths'] = track_source_paths(
        context['SOURCE_OUTDIR'], sample_a, sample_b, context['CHROMS'], settings.is_window_bp,
        resolve_bedgraphs=resolve_tracks)
    result.update(gap_run_scope='chromosome', fill_source_policy='finite_observed',
                  boundary_selection='full_containment_finest_center')
    boundary_root = str(config.get("locus_heatmap_boundaries_dir", context["SOURCE_OUTDIR"] + "/tad_boundaries"))
    result.update(comparison=comparison, sample_a=sample_a, sample_b=sample_b,
                  source_outdir=context["SOURCE_OUTDIR"], output_outdir=context["OUTDIR"],
                  chroms=context["CHROMS"],
                  boundaries_a=f"{boundary_root}/{sample_a}.multires.unified.boundaries.tsv",
                  boundaries_b=f"{boundary_root}/{sample_b}.multires.unified.boundaries.tsv",
                  provenance_report=provenance_report_path(config, context["SOURCE_OUTDIR"], comparison))
    bad = heatmap_bad_region_path(result)
    if bad:
        result["tad"]["bad_region_bed"] = bad
    # JSON types make both producers and workers compare exactly the same params.
    return json.loads(json.dumps(result, ensure_ascii=False, allow_nan=False))
