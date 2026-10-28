"""Read-only path and sample context shared by both heatmap workflow entries."""
from pathlib import Path

import yaml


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
    pairs_path = Path(config.get("window_compare", {}).get("pairs_file", "data/window_compare_pairs.yaml"))
    if not pairs_path.is_absolute() and not pairs_path.exists():
        pairs_path = Path(repo_root) / pairs_path
    pairs = {}
    if pairs_path.exists():
        with pairs_path.open() as handle:
            rows = (yaml.safe_load(handle) or {}).get("comparisons") or []
        pairs = {row["name"]: (row["sample_a"], row["sample_b"]) for row in rows}
    return {
        "OUTDIR": outdir,
        "SOURCE_OUTDIR": source,
        "MULTISCALE_ROOT": f"{outdir}/multiscale/r{resolution}",
        "SOURCE_MULTISCALE_ROOT": f"{source}/multiscale/r{resolution}",
        "SCALE_ROOT": f"{source}/window_scales/r{resolution}",
        "CHROMS": list(config.get("chroms", [])),
        "COMPARISON_SAMPLES": pairs,
    }
