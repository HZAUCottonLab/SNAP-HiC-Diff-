"""Main-workflow provenance recovery for locus heatmaps.

This rule is intentionally separate from ``rules/locus_heatmap.smk``.  The
dedicated ``Snakefile.locus_heatmap`` is a downstream-only entry point and
must not acquire upstream manifest or boundary producers by importing this
file.
"""

from pathlib import Path


PROVENANCE_REPORT_PATTERN = str(config.get(
    "locus_heatmap_provenance_report",
    HEATMAP_SOURCE_OUTDIR + "/tad_boundary_events/{comparison}.locus_heatmap_provenance.json",
))
if "{comparison}" not in PROVENANCE_REPORT_PATTERN:
    raise ValueError("locus_heatmap_provenance_report must contain {comparison}")
PROVENANCE_DIFFERENCES_PATTERN = str(
    Path(PROVENANCE_REPORT_PATTERN).with_suffix(".differences.tsv")
)
PROVENANCE_RECOVERY_ROOT = str(config.get(
    "locus_heatmap_provenance_recovery_dir",
    str(Path(HEATMAP_SOURCE_OUTDIR).parent / "locus_heatmap_provenance_recovery"),
))


def provenance_boundary_path(comparison, side, signal):
    sample = heatmap_pair_samples(comparison)[side]
    root = config.get("locus_heatmap_boundaries_dir", HEATMAP_SOURCE_OUTDIR + "/tad_boundaries")
    return str(Path(root) /
               f"{sample}.multires.{signal}.boundaries.bed")


def provenance_mcool_path(comparison, side):
    return get_sample_mcool(heatmap_pair_samples(comparison)[side])


def provenance_bad_region_path(wildcards=None):
    tad = config.get("tad", {})
    if not tad.get("badregionfilter") or not tad.get("bad_region_bed"):
        return []
    path = Path(tad["bad_region_bed"])
    if not path.is_absolute():
        path = Path(workflow.configfiles[0]).resolve().parent / path
    return str(path)


PROVENANCE_BOUNDARIES_ROOT = str(config.get(
    "locus_heatmap_boundaries_dir", HEATMAP_SOURCE_OUTDIR + "/tad_boundaries"
))
def provenance_pairs_path():
    path = Path(config.get(
        "locus_heatmap_pairs_file",
        config.get("window_compare", {}).get("pairs_file", "data/window_compare_pairs.yaml"),
    ))
    if not path.is_absolute() and not path.exists():
        path = Path(SCRIPT_DIR) / path
    return str(path)


PROVENANCE_PAIRS_PATH = provenance_pairs_path()


rule verify_locus_heatmap_provenance:
    """Verify source annotations and bind recovery to downstream boundaries."""
    input:
        primary=lambda w: heatmap_annotated_locus_path(w.comparison, "primary"),
        preliminary=lambda w: heatmap_annotated_locus_path(w.comparison, "preliminary"),
        events=lambda w: heatmap_boundary_event_path(w.comparison),
        point_map=lambda w: HEATMAP_SOURCE_OUTDIR + "/tad_boundary_events/{}.boundary_point_map.tsv".format(w.comparison),
        matching_qc=lambda w: HEATMAP_SOURCE_OUTDIR + "/tad_boundary_events/{}.matching_qc.tsv".format(w.comparison),
        raw_a=lambda w: provenance_boundary_path(w.comparison, 0, "raw"),
        balanced_a=lambda w: provenance_boundary_path(w.comparison, 0, "balanced"),
        raw_b=lambda w: provenance_boundary_path(w.comparison, 1, "raw"),
        balanced_b=lambda w: provenance_boundary_path(w.comparison, 1, "balanced"),
        downstream_unified_a=lambda w: heatmap_unified_boundary_path(w.comparison, 0),
        downstream_unified_b=lambda w: heatmap_unified_boundary_path(w.comparison, 1),
        mcool_a=lambda w: provenance_mcool_path(w.comparison, 0),
        mcool_b=lambda w: provenance_mcool_path(w.comparison, 1),
        manifest=get_mcool_manifest_path(),
        pairs=PROVENANCE_PAIRS_PATH,
        bad_regions=provenance_bad_region_path,
        config=workflow.configfiles[0],
        script=SCRIPT_DIR + "/scripts/verify_locus_heatmap_provenance.py",
        helpers=[
            SCRIPT_DIR + "/scripts/verify_locus_heatmap_provenance.py",
            SCRIPT_DIR + "/scripts/unify_tad_boundaries.py",
            SCRIPT_DIR + "/scripts/is_boundary_config.py",
            SCRIPT_DIR + "/scripts/is_boundary_io.py",
            SCRIPT_DIR + "/scripts/is_boundary_unification.py",
            SCRIPT_DIR + "/scripts/is_boundary_point_state.py",
            SCRIPT_DIR + "/scripts/locus_heatmap_workflow.py",
            SCRIPT_DIR + "/scripts/cworld_is_config.py",
            SCRIPT_DIR + "/scripts/tad_config.py",
        ],
    output:
        report=PROVENANCE_REPORT_PATTERN,
        differences=PROVENANCE_DIFFERENCES_PATTERN,
        recovery=directory(PROVENANCE_RECOVERY_ROOT + "/{comparison}"),
    log:
        HEATMAP_MULTISCALE_ROOT + "/{comparison}/logs/locus_heatmap/provenance.log",
    params:
        source_outdir=HEATMAP_SOURCE_OUTDIR,
        boundaries_dir=PROVENANCE_BOUNDARIES_ROOT,
    threads: 1
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {output.report:q})" "$(dirname {log:q})" "{output.recovery:q}"
        python {input.script:q} \
            --config {input.config:q} \
            --source-outdir {params.source_outdir:q} \
            --comparison {wildcards.comparison:q} \
            --output-dir {output.recovery:q} \
            --report {output.report:q} \
            --boundaries-dir {params.boundaries_dir:q} \
            --mcool-manifest {input.manifest:q} \
            --downstream-unified-a {input.downstream_unified_a:q} \
            --downstream-unified-b {input.downstream_unified_b:q} \
            > {log:q} 2>&1
        test -s {output.report:q}
        test -s {output.differences:q}
        test -s {input.downstream_unified_a:q}
        test -s {input.downstream_unified_b:q}
        """
