"""Upstream recovery and verification, included only by the main Snakefile."""

from pathlib import Path


PROVENANCE_REPORT = heatmap_provenance_path("{comparison}")
PROVENANCE_KEY = "{comparison}"
if "{comparison}" not in PROVENANCE_REPORT:
    if len(LOCUS_HEATMAP_CONTEXT["COMPARISON_SAMPLES"]) != 1:
        raise ValueError("Multiple comparisons require {comparison} in locus_heatmap_provenance_report")
    PROVENANCE_KEY = next(iter(LOCUS_HEATMAP_CONTEXT["COMPARISON_SAMPLES"]))

PROVENANCE_SOURCE = HEATMAP_SOURCE_OUTDIR + "/tad_boundaries"
PROVENANCE_RECOVERY = str(Path(config.get(
    "locus_heatmap_provenance_recovery_dir",
    HEATMAP_SOURCE_OUTDIR + ".locus_heatmap_provenance_recovery",
)) / PROVENANCE_KEY)
if Path(PROVENANCE_RECOVERY).resolve().is_relative_to(Path(HEATMAP_SOURCE_OUTDIR).resolve()):
    raise ValueError("recovery output must be outside the read-only source tree")


def provenance_comparison(wildcards):
    return getattr(wildcards, "comparison", PROVENANCE_KEY)


def provenance_boundary_path(wildcards, side, signal):
    sample = heatmap_pair_samples(provenance_comparison(wildcards))[side]
    return f"{PROVENANCE_SOURCE}/{sample}.multires.{signal}.boundaries.bed"


def provenance_mcool_path(wildcards, side):
    sample = heatmap_pair_samples(provenance_comparison(wildcards))[side]
    return get_sample_mcool(sample).split("::", 1)[0]


rule verify_locus_heatmap_provenance:
    """Verify reconstructed boundaries against the exact files used for rendering."""
    input:
        primary=heatmap_annotated_locus_path(PROVENANCE_KEY, "primary"),
        preliminary=heatmap_annotated_locus_path(PROVENANCE_KEY, "preliminary"),
        events=heatmap_boundary_event_path(PROVENANCE_KEY),
        point_map=f"{HEATMAP_SOURCE_OUTDIR}/tad_boundary_events/{PROVENANCE_KEY}.boundary_point_map.tsv",
        matching_qc=f"{HEATMAP_SOURCE_OUTDIR}/tad_boundary_events/{PROVENANCE_KEY}.matching_qc.tsv",
        raw_a=lambda w: provenance_boundary_path(w, 0, "raw"),
        balanced_a=lambda w: provenance_boundary_path(w, 0, "balanced"),
        raw_b=lambda w: provenance_boundary_path(w, 1, "raw"),
        balanced_b=lambda w: provenance_boundary_path(w, 1, "balanced"),
        downstream_unified_a=lambda w: heatmap_unified_boundary_path(provenance_comparison(w), 0),
        downstream_unified_b=lambda w: heatmap_unified_boundary_path(provenance_comparison(w), 1),
        mcool_a=lambda w: provenance_mcool_path(w, 0),
        mcool_b=lambda w: provenance_mcool_path(w, 1),
        manifest=get_mcool_manifest_path(),
        pairs=LOCUS_HEATMAP_CONTEXT["PAIRS_PATH"],
        bad_regions=HEATMAP_BAD_REGION or [],
        config=str(rules.effective_locus_heatmap_config.output.snapshot).replace("{comparison}", PROVENANCE_KEY),
        script=SCRIPT_DIR + "/scripts/verify_locus_heatmap_provenance.py",
        helpers=[SCRIPT_DIR + "/scripts/" + name for name in (
            "boundary_strength_state.py", "call_is_change_loci.py",
            "unify_tad_boundaries.py", "is_boundary_config.py", "is_boundary_errors.py",
            "is_boundary_io.py", "is_boundary_unification.py", "is_boundary_point_state.py",
            "locus_heatmap_workflow.py", "cworld_is_config.py", "tad_config.py", "tad_d_config.py",
        )] + ([SCRIPT_DIR + "/scripts/staged_backend/__init__.py"] if TAD.method == "staged" else []),
    output:
        report=PROVENANCE_REPORT,
        differences=str(Path(PROVENANCE_REPORT).with_suffix(".differences.tsv")),
        corrected=str(Path(PROVENANCE_REPORT).with_suffix(".corrected-point-map.tsv")),
        recovery=directory(PROVENANCE_RECOVERY),
    log:
        HEATMAP_MULTISCALE_ROOT + "/" + PROVENANCE_KEY + "/logs/locus_heatmap/provenance.log",
    params:
        comparison=provenance_comparison,
        source_outdir=HEATMAP_SOURCE_OUTDIR,
        boundaries_dir=PROVENANCE_SOURCE,
    threads: 1
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {log:q})"
        python {input.script:q} \
            --config {input.config:q} \
            --source-outdir {params.source_outdir:q} \
            --comparison {params.comparison:q} \
            --output-dir {output.recovery:q} \
            --report {output.report:q} \
            --boundaries-dir {params.boundaries_dir:q} \
            --mcool-manifest {input.manifest:q} \
            --downstream-unified-a {input.downstream_unified_a:q} \
            --downstream-unified-b {input.downstream_unified_b:q} \
            > {log:q} 2>&1
        test -s {output.report:q}
        test -s {output.differences:q}
        test -s {output.corrected:q}
        """
