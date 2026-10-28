"""Read-only path and sample context shared by both heatmap workflow entries."""
from pathlib import Path
from types import SimpleNamespace

import yaml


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
