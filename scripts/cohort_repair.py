"""Map audited side-effect damage back to precise Snakemake producers."""
from pathlib import Path
from audit_cohort import check_is, check_prepare, normalization_problems


def is_repairs(sample, config):
    root = Path(config['outdir'])
    merged = root / f'IS/{sample}/{sample}_IS.tsv'
    force = set()
    distances = config['meltron']['cworld_is']['is_distances_bp']
    if normalization_problems(sample, root, config):
        marker = root / f'logs/extract_balance/{sample}.done'
        if marker.exists():
            force.add(str(marker))
        if merged.exists():
            force.add(str(merged))
        for chrom in config['chroms']:
            manifest = root / f'cworld_insulation/{sample}/{sample}__{chrom}.is_manifest.tsv'
            if manifest.exists():
                force.add(str(manifest))
    for chrom in config['chroms']:
        manifest = root / f'cworld_insulation/{sample}/{sample}__{chrom}.is_manifest.tsv'
        problems = check_is(sample, root, [chrom], distances)
        if manifest.exists() and any(str(merged) not in p for p in problems):
            force.add(str(manifest)); force.add(str(merged))
    if merged.exists() and check_is(sample, root, config['chroms'], distances, True):
        force.add(str(merged))
    return sorted(force)


def prepare_repairs(sample, config):
    root = Path(config['outdir'])
    force = set()
    for problem in check_prepare(sample, root, config, deep=True):
        path = problem.split(': ', 1)[0]
        if '/raw/' in path or '/balanced/' in path or '/logs/extract_balance/' in path:
            marker = root / f'logs/extract_balance/{sample}.done'
        elif '/expected/' in path:
            suffix = 'cooltools' if path.endswith('.tsv') else 'to_npz'
            marker = root / f'logs/expected/{sample}_{suffix}.done'
        elif '/oe/' in path:
            marker = root / f'logs/oe/{sample}.done'
        elif '/windows/' in path:
            scale = Path(path).parents[2]
            kind = 'windows' if path.endswith('.h5') else 'gap_qc'
            marker = scale / f'logs/{kind}/{sample}.done'
        else:
            marker = root / f'tad_boundaries/{sample}.multires.unified.boundaries.tsv'
        if marker.exists():
            force.add(str(marker))
    return sorted(force)
