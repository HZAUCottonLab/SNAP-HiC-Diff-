"""Sample-scoped large-file hashes and compatibility reports for fresh pairs."""
import json
from pathlib import Path
import pandas as pd

from cohort_catalog import write_stable
from verify_locus_heatmap_provenance import (
    sha256, code_metadata, source_paths, scientific_configuration, _json_hash,
    verify_compatibility, read_unified_boundaries, SCHEMA_VERSION,
)


def ensure_sample_baseline(sample, mcool, boundaries, baseline):
    mcool, baseline = Path(mcool), Path(baseline)
    stat = mcool.stat()
    bindings = dict(sample=sample, mcool=str(mcool.resolve()), size=stat.st_size,
                    mtime_ns=stat.st_mtime_ns, ctime_ns=stat.st_ctime_ns,
                    boundaries={str(Path(p).resolve()): sha256(p) for p in boundaries})
    if baseline.is_file():
        old = json.loads(baseline.read_text())
        if any(old.get(k) != v for k, v in bindings.items()):
            raise ValueError(f"sample baseline changed: {sample}")
        return old
    record = {**bindings, "mcool_sha256": sha256(mcool)}
    after = mcool.stat()
    if (stat.st_size, stat.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise ValueError(f"source changed while hashing: {sample}")
    write_stable(baseline, json.dumps(record, indent=2, sort_keys=True) + "\n")
    return record


def freeze_samples(run, config):
    run = Path(run)
    manifest = pd.read_csv(config["mcool_manifest"], sep="\t", dtype=str)
    root = Path(config["outdir"])
    for row in manifest.itertuples():
        sample = row.sample_id
        paths = [root / f"tad_boundaries/{sample}.{suffix}" for suffix in [
            "multires.unified.boundaries.tsv", "multires.raw.boundaries.bed", "multires.balanced.boundaries.bed"]]
        ensure_sample_baseline(sample, row.cool_uri.split("::")[0], paths, run / f"provenance/samples/{sample}.json")


def verify_pair(args):
    config_path = Path(args.config)
    import yaml
    config = yaml.safe_load(config_path.read_text())
    c = args.comparison
    a, b = c.split("_vs_", 1)
    samples = (a, b)
    source = Path(args.source_outdir).resolve()
    paths = source_paths(source, c, config["resolution"])
    relevant, _, settings, _ = scientific_configuration(config_path, paths["matching_qc"], samples)
    boundaries, unified_paths, unified_hashes, mcool_hashes = {}, {}, {}, {}
    for side, sample in zip(("a", "b"), samples):
        path = source / f"tad_boundaries/{sample}.multires.unified.boundaries.tsv"
        bindings = [path, source / f"tad_boundaries/{sample}.multires.raw.boundaries.bed",
                    source / f"tad_boundaries/{sample}.multires.balanced.boundaries.bed"]
        baseline = Path(args.sample_baselines) / f"{sample}.json"
        if not baseline.is_file():
            raise ValueError(f"missing precomputed sample baseline: {sample}")
        record = ensure_sample_baseline(sample, relevant["mcool"][sample]["path"], bindings, baseline)
        boundaries[side] = read_unified_boundaries(path)
        unified_paths[side] = str(path)
        unified_hashes[side] = record["boundaries"][str(path)]
        mcool_hashes[sample] = record["mcool_sha256"]
    initial = {k: sha256(p) for k, p in paths.items()}
    report = dict(schema_version=SCHEMA_VERSION, comparison=c, sample_a=a, sample_b=b,
                  source_paths=paths, source_hashes=initial, scientific_config=relevant,
                  scientific_config_sha256=_json_hash(relevant), config_sha256=sha256(config_path),
                  unified_paths=unified_paths, unified_sha256=unified_hashes, mcool_hashes=mcool_hashes,
                  **code_metadata(getattr(args, "code_provenance", None)))
    differences = verify_compatibility(paths, boundaries, c, samples, settings.base_bin_bp,
                                       relevant["shift_tolerance_bp"], metadata=report)
    if differences or initial != {k: sha256(p) for k, p in paths.items()}:
        raise ValueError(f"pair provenance incompatible: {c}: {differences[:3]}")
    report.update(compatible=True, point_state_equal=True, point_map_equal=True, event_members_equal=True, stage="complete")
    write_stable(Path(args.report), json.dumps(report, indent=2, sort_keys=True) + "\n")
    return 0
