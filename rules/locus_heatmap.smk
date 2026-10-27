# Render one comparable Hi-C figure per boundary-annotated rearrangement locus.
#
# Architecture: checkpoint + one job per batch.
#
# Step 1 — checkpoint scan_locus_heatmap:
#   Reads the boundary-annotated primary loci and writes batches.tsv, which
#   assigns a deterministic batch id to every locus.
#
# Step 2 — rule plot_locus_heatmap_batch (per batch):
#   One compute-node job per batch of `loci_per_batch` loci, serially inside.
#   Job count is ceil(N / loci_per_batch) with no command-line flags.
#   Figure files are side effects whose names depend on the data.
#
# Step 3 — rule prune_locus_heatmaps (per comparison):
#   Depends on every batch manifest and deletes figures no current manifest
#   declares, so the directory always matches the current locus set.

LOCUS_HEATMAP_ROOT = MULTISCALE_ROOT + "/{comparison}/is_change/locus_heatmaps"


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


checkpoint scan_locus_heatmap:
    input:
        annotated=lambda w: annotated_locus_path(w.comparison, "primary"),
        script=SCRIPT_DIR + "/scripts/scan_locus_heatmap.py",
    output:
        batches=LOCUS_HEATMAP_ROOT + "/batches.tsv",
    log:
        MULTISCALE_ROOT + "/{comparison}/logs/locus_heatmap/scan.log",
    benchmark:
        MULTISCALE_ROOT + "/{comparison}/benchmark/locus_heatmap/scan.tsv",
    threads: 1
    params:
        script=SCRIPT_DIR + "/scripts/scan_locus_heatmap.py",
        outdir=MULTISCALE_ROOT + "/{comparison}/is_change/locus_heatmaps",
        loci_per_batch=LOCUS_HEATMAP.loci_per_batch,
        formats=",".join(LOCUS_HEATMAP.formats),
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
            --loci-per-batch {params.loci_per_batch} \
            --formats "{params.formats}" \
            > "{log}" 2>&1
        """


rule plot_locus_heatmap_batch:
    input:
        batches=rules.scan_locus_heatmap.output.batches,
        raw_a=lambda w: expand(
            OUTDIR + "/raw/{sample}/{sample}__{chrom}.raw.cool",
            sample=get_pair_samples(w.comparison)[0], chrom=CHROMS,
        ),
        raw_b=lambda w: expand(
            OUTDIR + "/raw/{sample}/{sample}__{chrom}.raw.cool",
            sample=get_pair_samples(w.comparison)[1], chrom=CHROMS,
        ),
        iced_a=lambda w: expand(
            OUTDIR + "/balanced/{sample}/{sample}__{chrom}_iced.cool",
            sample=get_pair_samples(w.comparison)[0], chrom=CHROMS,
        ),
        iced_b=lambda w: expand(
            OUTDIR + "/balanced/{sample}/{sample}__{chrom}_iced.cool",
            sample=get_pair_samples(w.comparison)[1], chrom=CHROMS,
        ),
        oe_a=lambda w: expand(
            OUTDIR + "/oe/{sample}/{sample}__{chrom}_oe.npz",
            sample=get_pair_samples(w.comparison)[0], chrom=CHROMS,
        ),
        oe_b=lambda w: expand(
            OUTDIR + "/oe/{sample}/{sample}__{chrom}_oe.npz",
            sample=get_pair_samples(w.comparison)[1], chrom=CHROMS,
        ),
        gaps_a=lambda w: expand(
            SCALE_ROOT + "/" + LOCUS_HEATMAP.gap_scale + "/windows/{sample}/{sample}__{chrom}_gaps.tsv",
            sample=get_pair_samples(w.comparison)[0], chrom=CHROMS,
        ),
        gaps_b=lambda w: expand(
            SCALE_ROOT + "/" + LOCUS_HEATMAP.gap_scale + "/windows/{sample}/{sample}__{chrom}_gaps.tsv",
            sample=get_pair_samples(w.comparison)[1], chrom=CHROMS,
        ),
        events=lambda w: boundary_event_path(w.comparison),
        script=SCRIPT_DIR + "/scripts/plot_locus_heatmap.py",
    output:
        manifest=LOCUS_HEATMAP_ROOT + "/batch_{batch_id}.manifest.tsv",
        done=LOCUS_HEATMAP_ROOT + "/batch_{batch_id}.done",
    log:
        MULTISCALE_ROOT + "/{comparison}/logs/locus_heatmap/batch_{batch_id}.log",
    benchmark:
        MULTISCALE_ROOT + "/{comparison}/benchmark/locus_heatmap/batch_{batch_id}.tsv",
    threads: 1
    params:
        script=SCRIPT_DIR + "/scripts/plot_locus_heatmap.py",
        sigma=config["smoothing"]["sigma"],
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
            --config config/config.yaml \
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
            --sigma {params.sigma} \
            > "{log}" 2>&1
        touch "{output.done}"
        """


rule prune_locus_heatmaps:
    input:
        manifests=locus_batch_manifests,
        script=SCRIPT_DIR + "/scripts/prune_locus_heatmaps.py",
    output:
        report=LOCUS_HEATMAP_ROOT + "/prune_report.tsv",
    log:
        MULTISCALE_ROOT + "/{comparison}/logs/locus_heatmap/prune.log",
    benchmark:
        MULTISCALE_ROOT + "/{comparison}/benchmark/locus_heatmap/prune.tsv",
    threads: 1
    params:
        script=SCRIPT_DIR + "/scripts/prune_locus_heatmaps.py",
        root=MULTISCALE_ROOT + "/{comparison}/is_change/locus_heatmaps",
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.report}")" "$(dirname "{log}")"
        python {params.script} \
            --root "{params.root}" \
            --manifests {input.manifests} \
            --report "{output.report}" \
            > "{log}" 2>&1
        """
