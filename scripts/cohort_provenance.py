"""Sample-scoped large-file hashes and compatibility reports for fresh pairs."""
import json
from pathlib import Path
import pandas as pd

from cohort_catalog import write_stable
from verify_locus_heatmap_provenance import (
    sha256, code_metadata, source_paths, scientific_configuration, _json_hash,
    verify_compatibility, read_unified_boundaries, SCHEMA_VERSION,
)


def ensure_sample_baseline(sample, mcool, boundaries, baseline, extra=None):
    mcool, baseline = Path(mcool), Path(baseline)
    stat = mcool.stat()
    bindings = dict(sample=sample, mcool=str(mcool.resolve()), size=stat.st_size,
                    mtime_ns=stat.st_mtime_ns, ctime_ns=stat.st_ctime_ns,
                    boundaries={str(Path(p).resolve()): sha256(p) for p in boundaries})
    if extra is not None:
        bindings["products_and_science"] = extra
    if baseline.is_file():
        old = json.loads(baseline.read_text())
        if any(old.get(k) != v for k, v in bindings.items()):
            raise ValueError(f"sample baseline changed: {sample}")
        return old
    record = {**bindings, "mcool_sha256": sha256(mcool)}
    after = mcool.stat()
    if (stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns) != (after.st_size, after.st_mtime_ns, after.st_ctime_ns):
        raise ValueError(f"source changed while hashing: {sample}")
    write_stable(baseline, json.dumps(record, indent=2, sort_keys=True) + "\n")
    return record


def file_identity(path):
    p = Path(path)
    stat = p.stat()
    return dict(path=str(p.resolve()), size=stat.st_size, mtime_ns=stat.st_mtime_ns, ctime_ns=stat.st_ctime_ns)


def science_binding(config):
    from copy import deepcopy
    science = deepcopy({k: v for k, v in config.items() if k not in {
        'cohort_run_dir', 'cohort_sample_baselines', 'cohort_code_provenance', 'effective_config_path',
        'manifest', 'mcool_manifest', 'outdir', 'tmpdir'}})
    def clean(value):
        if isinstance(value, dict):
            return {str(k): clean(v) for k, v in value.items() if 'threads' not in str(k) and str(k) not in {'pairs_file', 'n_jobs', 'cores'}}
        if isinstance(value, list):
            return [clean(v) for v in value]
        return value
    repo = Path(__file__).resolve().parents[1]
    code = {str(p.relative_to(repo)): sha256(p) for folder in ['scripts', 'rules']
            for p in sorted((repo / folder).glob('*')) if p.suffix in {'.py', '.smk', '.R'}}
    return _json_hash(dict(config=clean(science), code=code))


def bind_sources(run, config):
    """Stage-entry gate catches restored-mtime edits without rehashing all mcools."""
    run = Path(run)
    manifest = pd.read_csv(config['mcool_manifest'], sep='\t', dtype=str)
    sources = {row.sample_id: file_identity(row.cool_uri.split('::')[0]) for row in manifest.itertuples()}
    backgrounds = {str(p['file']): file_identity(p['file']) for p in config.get('knn_empirical_pvalue', {}).get('background_presets', [])}
    record = dict(science= science_binding(config), sources=sources, backgrounds=backgrounds,
                  manifest_sha256=sha256(config['mcool_manifest']))
    path = run / 'provenance/source_inventory.json'
    if path.exists() and json.loads(path.read_text()) != record:
        raise ValueError('source/scientific execution baseline changed')
    write_stable(path, json.dumps(record, indent=2, sort_keys=True) + '\n')
    return record


def sample_product_bindings(sample, config, fingerprint):
    root = Path(config['outdir'])
    paths = []
    for folder in ['raw', 'balanced', 'expected', 'oe', 'IS', 'cworld_insulation']:
        # CWorld matrix/log side effects are large and unneeded here; only
        # the manifests and their actual bedGraph inputs bind accepted IS.
        directory = root / folder / sample
        if folder == 'cworld_insulation':
            manifests = sorted(directory.glob('*.is_manifest.tsv'))
            paths += manifests
            for manifest in manifests:
                for line in manifest.read_text().splitlines():
                    value = Path(line.split('\t')[1])
                    paths.append(value if value.is_absolute() else manifest.parent / value)
        else:
            paths += [p for p in directory.glob('*') if p.is_file() and p.suffix in {'.cool', '.npz', '.tsv'}]
    for bins in config['window_analysis']['window_bins']:
        paths += list((root / f"window_scales/r{config['resolution']}/w{bins}/windows/{sample}").glob('*'))
    paths += list((root / 'tad_boundaries').glob(sample + '.*'))
    return dict(science=fingerprint, files={str(p): file_identity(p) for p in sorted(set(paths)) if p.is_file()})


def freeze_samples(run, config, require_existing=False, samples=None):
    run = Path(run)
    manifest = pd.read_csv(config['mcool_manifest'], sep='\t', dtype=str)
    root = Path(config['outdir'])
    fingerprint = science_binding(config)
    for row in manifest.itertuples():
        sample = row.sample_id
        if samples is not None and sample not in samples:
            continue
        paths = [root / f'tad_boundaries/{sample}.{suffix}' for suffix in [
            'multires.unified.boundaries.tsv', 'multires.raw.boundaries.bed', 'multires.balanced.boundaries.bed']]
        target = run / f'provenance/samples/{sample}.json'
        if require_existing and not target.is_file():
            raise ValueError(f'missing accepted sample baseline: {sample}')
        extra = sample_product_bindings(sample, config, fingerprint)
        ensure_sample_baseline(sample, row.cool_uri.split('::')[0], paths, target, extra)


def validate_sample_baselines(run, config):
    freeze_samples(run, config, require_existing=True)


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
        record = ensure_sample_baseline(sample, relevant["mcool"][sample]["path"], bindings, baseline,
            sample_product_bindings(sample, config, science_binding(config)))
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
