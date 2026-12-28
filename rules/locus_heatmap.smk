# Render one comparable Hi-C figure per boundary-annotated rearrangement locus.
#
# Architecture: filter -> checkpoint -> one job per batch -> audit/prune.
#
# Step 1 — filter_locus_heatmap:
#   Removes no-boundary and missing-IS loci, then the weakest configured
#   percentage ranked by absolute summit delta IS, per comparison.
#
# Step 2 — checkpoint scan_locus_heatmap:
#   Reads filtered_loci.tsv and writes batches.tsv, which
#   assigns a deterministic batch id to every locus.
#
# Step 3 — rule plot_locus_heatmap_batch (per batch):
#   One compute-node job per batch of `loci_per_batch` loci, serially inside.
#   Job count is ceil(N / loci_per_batch) with no command-line flags.
#   Figure files are side effects whose names depend on the data.
#
# Step 4 — rule prune_locus_heatmaps (per comparison):
#   Depends on every batch manifest and deletes figures no current manifest
#   declares, so the directory always matches the current locus set.

import json
from pathlib import Path
from locus_heatmap_workflow import effective_heatmap_config, aggregate_sources
from locus_heatmap_common import write_json_if_changed
from locus_heatmap_tracks import track_source_paths

HEATMAP_MULTISCALE_ROOT = LOCUS_HEATMAP_CONTEXT["MULTISCALE_ROOT"]
HEATMAP_SOURCE_OUTDIR = LOCUS_HEATMAP_CONTEXT["SOURCE_OUTDIR"]
HEATMAP_SCALE_ROOT = LOCUS_HEATMAP_CONTEXT["SCALE_ROOT"]
HEATMAP_CHROMS = LOCUS_HEATMAP_CONTEXT["CHROMS"]
LOCUS_HEATMAP_ROOT = HEATMAP_MULTISCALE_ROOT + "/{comparison}/is_change/locus_heatmaps"
HEATMAP_HELPERS = [SCRIPT_DIR + "/scripts/" + name for name in (
    "locus_heatmap_workflow.py", "locus_heatmap_config.py", "locus_heatmap_common.py",
                   "plot_is_change_loci.py", "locus_heatmap_tracks.py", "convert_cworld_IS_to_meltron_IS.py",
                   "is_boundary_point_state.py", "filter_locus_heatmap.py")]


def heatmap_track_inputs(comparison, selected=True):
    samples = heatmap_pair_samples(comparison)
    paths = track_source_paths(HEATMAP_SOURCE_OUTDIR, *samples, HEATMAP_CHROMS,
                               LOCUS_HEATMAP.is_window_bp, resolve_bedgraphs=False, canonical_paths=False)
    # Cold full-workflow DAGs retain predictable generated inputs without
    # trying to open manifests before their existing producer has run.
    if selected and all(Path(path).is_file() for key, path in paths.items() if key.endswith('/manifest')):
        paths = track_source_paths(HEATMAP_SOURCE_OUTDIR, *samples, HEATMAP_CHROMS,
                                   LOCUS_HEATMAP.is_window_bp, validate_files=False, canonical_paths=False)
    return list(paths.values())


def heatmap_pair_samples(comparison):
    return LOCUS_HEATMAP_CONTEXT["COMPARISON_SAMPLES"][comparison]


def heatmap_annotated_locus_path(comparison, tier):
    suffix = "_preliminary" if tier == "preliminary" else ""
    return LOCUS_HEATMAP_CONTEXT["SOURCE_MULTISCALE_ROOT"] + "/{}/is_change/{}_is_change_loci{}.boundary_annotated.tsv".format(
        comparison, comparison, suffix
    )


def heatmap_boundary_event_path(comparison):
    return HEATMAP_SOURCE_OUTDIR + "/tad_boundary_events/{}.boundary_events.tsv".format(comparison)


def heatmap_unified_boundary_path(comparison, side):
    root = config.get("locus_heatmap_boundaries_dir", HEATMAP_SOURCE_OUTDIR + "/tad_boundaries")
    return str(root) + "/{}.multires.unified.boundaries.tsv".format(heatmap_pair_samples(comparison)[side])


def heatmap_provenance_path(comparison):
    return str(config.get("locus_heatmap_provenance_report", HEATMAP_SOURCE_OUTDIR +
                         "/tad_boundary_events/{}.locus_heatmap_provenance.json".format(comparison)))


rule verify_locus_heatmap_provenance:
    """Rebuild and verify the source binding required by every heatmap job.

    The verifier writes recovery artifacts outside ``HEATMAP_SOURCE_OUTDIR``.
    Its non-zero exit status is intentionally propagated, so a missing or
    incompatible source report cannot be replaced by an always-green stub.
    """
    input:
        primary=lambda w: heatmap_annotated_locus_path(w.comparison, "primary"),
        preliminary=lambda w: heatmap_annotated_locus_path(w.comparison, "preliminary"),
        events=lambda w: heatmap_boundary_event_path(w.comparison),
        point_map=lambda w: HEATMAP_SOURCE_OUTDIR + "/tad_boundary_events/{}.boundary_point_map.tsv".format(w.comparison),
        matching_qc=lambda w: HEATMAP_SOURCE_OUTDIR + "/tad_boundary_events/{}.matching_qc.tsv".format(w.comparison),
        boundaries_a=lambda w: heatmap_unified_boundary_path(w.comparison, 0),
        boundaries_b=lambda w: heatmap_unified_boundary_path(w.comparison, 1),
        mcool_a=lambda w: get_sample_mcool(heatmap_pair_samples(w.comparison)[0]),
        mcool_b=lambda w: get_sample_mcool(heatmap_pair_samples(w.comparison)[1]),
        manifest="data/manifest_mcool.tsv",
        config="config/config.yaml",
        script=SCRIPT_DIR + "/scripts/verify_locus_heatmap_provenance.py",
        helpers=HEATMAP_HELPERS + [
            SCRIPT_DIR + "/scripts/verify_locus_heatmap_provenance.py",
            SCRIPT_DIR + "/scripts/unify_tad_boundaries.py",
            SCRIPT_DIR + "/scripts/is_boundary_config.py",
            SCRIPT_DIR + "/scripts/is_boundary_io.py",
        ],
    output:
        report=HEATMAP_SOURCE_OUTDIR + "/tad_boundary_events/{comparison}.locus_heatmap_provenance.json",
        differences=HEATMAP_SOURCE_OUTDIR + "/tad_boundary_events/{comparison}.locus_heatmap_provenance.differences.tsv",
    log:
        HEATMAP_MULTISCALE_ROOT + "/{comparison}/logs/locus_heatmap/provenance.log",
    params:
        source_outdir=HEATMAP_SOURCE_OUTDIR,
    threads: 1
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        scratch=$(mktemp -d)
        trap 'rm -rf "$scratch"' EXIT
        mkdir -p "$(dirname {output.report:q})" "$(dirname {log:q})"
        python {input.script:q} \
            --config {input.config:q} \
            --source-outdir {params.source_outdir:q} \
            --comparison {wildcards.comparison:q} \
            --output-dir "$scratch/recovery" \
            --report "$scratch/report.json" \
            > {log:q} 2>&1
        test -s "$scratch/report.json"
        test -s "$scratch/report.differences.tsv"
        cp "$scratch/report.json" {output.report:q}
        cp "$scratch/report.differences.tsv" {output.differences:q}
        """


def locus_batch_manifests(wildcards):
    """Expand the batch manifests declared by the scan checkpoint."""
    result = checkpoints.scan_locus_heatmap.get(comparison=wildcards.comparison).output.batches
    table = pd.read_csv(result, sep="\t")
    if table.empty:
        return []
    batch_ids = sorted(set(table["batch_id"].astype(str)))
    # LOCUS_HEATMAP_ROOT still carries the {comparison} placeholder; expand()
    # would treat it as an unresolved wildcard. Substitute it first so the
    # paths match what plot_locus_heatmap_batch writes.
    root = LOCUS_HEATMAP_ROOT.format(comparison=wildcards.comparison)
    return expand(root + "/batch_{batch_id}.manifest.tsv", batch_id=batch_ids)


rule effective_locus_heatmap_config:
    input:
        helpers=HEATMAP_HELPERS,
        label_sources=LOCUS_HEATMAP_CONTEXT["LABEL_SOURCES"],
        tracks=lambda w: heatmap_track_inputs(w.comparison),
    output:
        snapshot=LOCUS_HEATMAP_ROOT + "/effective_config.json",
    params:
        payload=lambda w: json.dumps({'config': config, 'comparison': w.comparison}, sort_keys=True, ensure_ascii=False),
    run:
        payload = json.loads(params.payload)
        write_json_if_changed(Path(output.snapshot), effective_heatmap_config(payload['config'], payload['comparison']))


rule filter_locus_heatmap:
    input:
        annotated=lambda w: heatmap_annotated_locus_path(w.comparison, "primary"),
        tracks=lambda w: heatmap_track_inputs(w.comparison),
        script=SCRIPT_DIR + "/scripts/filter_locus_heatmap.py",
        loader=SCRIPT_DIR + "/scripts/scan_locus_heatmap.py",
        config=rules.effective_locus_heatmap_config.output.snapshot,
        helpers=HEATMAP_HELPERS,
    output:
        retained=LOCUS_HEATMAP_ROOT + "/filtered_loci.tsv",
        excluded=LOCUS_HEATMAP_ROOT + "/excluded_loci.tsv",
        summary=LOCUS_HEATMAP_ROOT + "/locus_filter_summary.json",
    log:
        HEATMAP_MULTISCALE_ROOT + "/{comparison}/logs/locus_heatmap/filter.log",
    benchmark:
        HEATMAP_MULTISCALE_ROOT + "/{comparison}/benchmark/locus_heatmap/filter.tsv",
    threads: 1
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{log}")"
        python "{input.script}" \
            --annotated "{input.annotated}" \
            --config "{input.config}" \
            --retained "{output.retained}" \
            --excluded "{output.excluded}" \
            --summary "{output.summary}" \
            > "{log}" 2>&1
        """


checkpoint scan_locus_heatmap:
    input:
        annotated=rules.filter_locus_heatmap.output.retained,
        script=SCRIPT_DIR + "/scripts/scan_locus_heatmap.py",
        config=rules.effective_locus_heatmap_config.output.snapshot,
        helpers=HEATMAP_HELPERS,
    output:
        batches=LOCUS_HEATMAP_ROOT + "/batches.tsv",
    log:
        HEATMAP_MULTISCALE_ROOT + "/{comparison}/logs/locus_heatmap/scan.log",
    benchmark:
        HEATMAP_MULTISCALE_ROOT + "/{comparison}/benchmark/locus_heatmap/scan.tsv",
    threads: 1
    params:
        script=SCRIPT_DIR + "/scripts/scan_locus_heatmap.py",
        outdir=HEATMAP_MULTISCALE_ROOT + "/{comparison}/is_change/locus_heatmaps",
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.batches}")" "$(dirname "{log}")"
        python {params.script} \
            --annotated "{input.annotated}" \
            --outdir "{params.outdir}" \
            --batches "{output.batches}" \
            --config "{input.config}" \
            > "{log}" 2>&1
        """


rule plot_locus_heatmap_batch:
    input:
        tracks=lambda w: heatmap_track_inputs(w.comparison),
        batches=rules.scan_locus_heatmap.output.batches,
        config=rules.effective_locus_heatmap_config.output.snapshot,
        helpers=HEATMAP_HELPERS + [SCRIPT_DIR + "/scripts/sliding_window.py"],
        raw_a=lambda w: expand(
            HEATMAP_SOURCE_OUTDIR + "/raw/{sample}/{sample}__{chrom}.raw.cool",
            sample=heatmap_pair_samples(w.comparison)[0], chrom=HEATMAP_CHROMS,
        ),
        raw_b=lambda w: expand(
            HEATMAP_SOURCE_OUTDIR + "/raw/{sample}/{sample}__{chrom}.raw.cool",
            sample=heatmap_pair_samples(w.comparison)[1], chrom=HEATMAP_CHROMS,
        ),
        iced_a=lambda w: expand(
            HEATMAP_SOURCE_OUTDIR + "/balanced/{sample}/{sample}__{chrom}_iced.cool",
            sample=heatmap_pair_samples(w.comparison)[0], chrom=HEATMAP_CHROMS,
        ),
        iced_b=lambda w: expand(
            HEATMAP_SOURCE_OUTDIR + "/balanced/{sample}/{sample}__{chrom}_iced.cool",
            sample=heatmap_pair_samples(w.comparison)[1], chrom=HEATMAP_CHROMS,
        ),
        oe_a=lambda w: expand(
            HEATMAP_SOURCE_OUTDIR + "/oe/{sample}/{sample}__{chrom}_oe.npz",
            sample=heatmap_pair_samples(w.comparison)[0], chrom=HEATMAP_CHROMS,
        ),
        oe_b=lambda w: expand(
            HEATMAP_SOURCE_OUTDIR + "/oe/{sample}/{sample}__{chrom}_oe.npz",
            sample=heatmap_pair_samples(w.comparison)[1], chrom=HEATMAP_CHROMS,
        ),
        gaps_a=lambda w: expand(
            HEATMAP_SCALE_ROOT + "/" + LOCUS_HEATMAP.gap_scale + "/windows/{sample}/{sample}__{chrom}_gaps.tsv",
            sample=heatmap_pair_samples(w.comparison)[0], chrom=HEATMAP_CHROMS,
        ),
        gaps_b=lambda w: expand(
            HEATMAP_SCALE_ROOT + "/" + LOCUS_HEATMAP.gap_scale + "/windows/{sample}/{sample}__{chrom}_gaps.tsv",
            sample=heatmap_pair_samples(w.comparison)[1], chrom=HEATMAP_CHROMS,
        ),
        events=lambda w: heatmap_boundary_event_path(w.comparison),
        boundaries_a=lambda w: heatmap_unified_boundary_path(w.comparison, 0),
        boundaries_b=lambda w: heatmap_unified_boundary_path(w.comparison, 1),
        provenance=lambda w: heatmap_provenance_path(w.comparison),
        primary=lambda w: heatmap_annotated_locus_path(w.comparison, "primary"),
        preliminary=lambda w: heatmap_annotated_locus_path(w.comparison, "preliminary"),
        point_map=lambda w: HEATMAP_SOURCE_OUTDIR + "/tad_boundary_events/{}.boundary_point_map.tsv".format(w.comparison),
        matching_qc=lambda w: HEATMAP_SOURCE_OUTDIR + "/tad_boundary_events/{}.matching_qc.tsv".format(w.comparison),
        provenance_script=SCRIPT_DIR + "/scripts/verify_locus_heatmap_provenance.py",
        script=SCRIPT_DIR + "/scripts/plot_locus_heatmap.py",
    output:
        manifest=LOCUS_HEATMAP_ROOT + "/batch_{batch_id}.manifest.tsv",
        done=LOCUS_HEATMAP_ROOT + "/batch_{batch_id}.done",
    log:
        HEATMAP_MULTISCALE_ROOT + "/{comparison}/logs/locus_heatmap/batch_{batch_id}.log",
    benchmark:
        HEATMAP_MULTISCALE_ROOT + "/{comparison}/benchmark/locus_heatmap/batch_{batch_id}.tsv",
    threads: 1
    params:
        script=SCRIPT_DIR + "/scripts/plot_locus_heatmap.py",
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.manifest}")" "$(dirname "{log}")"
        python {params.script} \
            --batches "{input.batches}" \
            --batch-id "{wildcards.batch_id}" \
            --manifest "{output.manifest}" \
            --config "{input.config}" \
            --comparison "{wildcards.comparison}" \
            --raw-a {input.raw_a} \
            --raw-b {input.raw_b} \
            --iced-a {input.iced_a} \
            --iced-b {input.iced_b} \
            --oe-a {input.oe_a} \
            --oe-b {input.oe_b} \
            --gaps-a {input.gaps_a} \
            --gaps-b {input.gaps_b} \
            --boundary-events "{input.events}" \
            --boundaries-a "{input.boundaries_a}" \
            --boundaries-b "{input.boundaries_b}" \
            --provenance-report "{input.provenance}" \
            > "{log}" 2>&1
        touch "{output.done}"
        """


# Prune runs locally, not as a cluster job. Its input function reads the scan
# checkpoint, and a cluster job is re-expanded on the worker by an inner
# Snakemake that does not inherit `--allowed-rules`; the worker therefore
# re-resolves the checkpoint and schedules its whole upstream locally
# (`compute_gap_qc` alone asks for 80 threads) against a job sized for one core,
# which dies at the memory limit before this rule's shell ever runs. Local
# execution keeps that expansion in the driver's own process, where the DAG is
# already resolved. The prune itself is bookkeeping — 3144 rows in about 7 s and
# 122 MB — and the driver is itself started on a compute node.
localrules: prune_locus_heatmaps, effective_locus_heatmap_config


# Keep summary PDFs outside the tree managed by the image pruning rule.
LOCUS_SUMMARY_ROOT = HEATMAP_MULTISCALE_ROOT + "/{comparison}/is_change/locus_summary"


rule summarize_locus_states:
    input:
        annotated=lambda w: heatmap_annotated_locus_path(w.comparison, "primary"),
        config=rules.effective_locus_heatmap_config.output.snapshot,
        script=SCRIPT_DIR + "/scripts/summarize_locus_states.py",
        loader=SCRIPT_DIR + "/scripts/scan_locus_heatmap.py",
        helpers=HEATMAP_HELPERS,
    output:
        counts=LOCUS_SUMMARY_ROOT + "/point_state_counts.tsv",
        chart=LOCUS_SUMMARY_ROOT + "/point_state_donuts.pdf",
    threads: 1
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        python {input.script:q} --annotated {input.annotated:q} --config {input.config:q} \
            --counts {output.counts:q} --chart {output.chart:q}
        """


def aggregate_inputs(w):
    paths = aggregate_sources(HEATMAP_SOURCE_OUTDIR, heatmap_pair_samples(w.comparison),
                              HEATMAP_CHROMS, LOCUS_HEATMAP.resolution, LOCUS_HEATMAP.gap_scale)
    return [path for files in paths.values() for path in files]


rule aggregate_loci:
    input:
        retained=rules.filter_locus_heatmap.output.retained,
        annotated=lambda w: heatmap_annotated_locus_path(w.comparison, "primary"),
        config=rules.effective_locus_heatmap_config.output.snapshot,
        matrices=aggregate_inputs,
        tracks=lambda w: heatmap_track_inputs(w.comparison),
        provenance=lambda w: heatmap_provenance_path(w.comparison),
        boundaries_a=lambda w: heatmap_unified_boundary_path(w.comparison, 0),
        boundaries_b=lambda w: heatmap_unified_boundary_path(w.comparison, 1),
        events=lambda w: heatmap_boundary_event_path(w.comparison),
        preliminary=lambda w: heatmap_annotated_locus_path(w.comparison, "preliminary"),
        point_map=lambda w: HEATMAP_SOURCE_OUTDIR + "/tad_boundary_events/{}.boundary_point_map.tsv".format(w.comparison),
        matching_qc=lambda w: HEATMAP_SOURCE_OUTDIR + "/tad_boundary_events/{}.matching_qc.tsv".format(w.comparison),
        helpers=HEATMAP_HELPERS + [SCRIPT_DIR + "/scripts/" + name for name in (
            "scan_locus_heatmap.py", "plot_locus_heatmap.py", "sliding_window.py",
            "verify_locus_heatmap_provenance.py")],
        script=SCRIPT_DIR + "/scripts/plot_aggregate_loci.py",
    output:
        chart=LOCUS_SUMMARY_ROOT + "/split_fusion_aggregate.pdf",
        stats=LOCUS_SUMMARY_ROOT + "/split_fusion_aggregate_stats.tsv",
    log:
        HEATMAP_MULTISCALE_ROOT + "/{comparison}/logs/locus_heatmap/aggregate.log",
    threads: 1
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        mkdir -p "$(dirname {log:q})"
        python {input.script:q} --config {input.config:q} --filtered {input.retained:q} \
            --annotated {input.annotated:q} --chart {output.chart:q} --stats {output.stats:q} \
            > {log:q} 2>&1
        """


rule prune_locus_heatmaps:
    input:
        summary=rules.summarize_locus_states.output,
        aggregate=rules.aggregate_loci.output,
        manifests=locus_batch_manifests,
        batches=rules.scan_locus_heatmap.output.batches,
        config=rules.effective_locus_heatmap_config.output.snapshot,
        helpers=HEATMAP_HELPERS + [SCRIPT_DIR + "/scripts/audit_locus_heatmaps.py",
                                  SCRIPT_DIR + "/scripts/verify_locus_heatmap_provenance.py"],
        script=SCRIPT_DIR + "/scripts/prune_locus_heatmaps.py",
    output:
        report=LOCUS_HEATMAP_ROOT + "/prune_report.tsv",
    log:
        HEATMAP_MULTISCALE_ROOT + "/{comparison}/logs/locus_heatmap/prune.log",
    benchmark:
        HEATMAP_MULTISCALE_ROOT + "/{comparison}/benchmark/locus_heatmap/prune.tsv",
    threads: 1
    params:
        script=SCRIPT_DIR + "/scripts/prune_locus_heatmaps.py",
        root=HEATMAP_MULTISCALE_ROOT + "/{comparison}/is_change/locus_heatmaps",
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.report}")" "$(dirname "{log}")"
        python {params.script} \
            --root "{params.root}" \
            --manifests {input.manifests} \
            --batches "{input.batches}" \
            --config "{input.config}" \
            --report "{output.report}" \
            > "{log}" 2>&1
        """
