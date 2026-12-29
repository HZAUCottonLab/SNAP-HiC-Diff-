# Aggregate all scale evidence once before calling and plotting IS-change loci.

rule build_is_change_candidates:
    input:
        knn_enriched=lambda w: expand(
            SCALE_ROOT + "/{scale}/knn_empirical_pvalue/{comparison}/{comparison}_knn_enriched.tsv",
            scale=SCALE_LABELS,
            comparison=w.comparison,
        ),
        meltron_merged=lambda w: expand(
            SCALE_ROOT + "/{scale}/meltron/{comparison}/{comparison}_meltron_merged.tsv",
            scale=SCALE_LABELS,
            comparison=w.comparison,
        ),
    output:
        candidates=MULTISCALE_ROOT + "/{comparison}/all_scale_candidates.tsv",
        union_tsv=MULTISCALE_ROOT + "/{comparison}/candidate_union.tsv",
        union_bed=MULTISCALE_ROOT + "/{comparison}/candidate_union.bed",
    log:
        MULTISCALE_ROOT + "/{comparison}/logs/is_change/candidates.log",
    params:
        script=SCRIPT_DIR + "/scripts/build_is_change_candidates.py",
        pvalue_threshold=CANDIDATE_SCREEN.pvalue_threshold,
        min_metrics=CANDIDATE_SCREEN.min_metrics,
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.candidates}")" "$(dirname "{log}")"
        python "{params.script}" \
            --knn-enriched {input.knn_enriched} \
            --meltron-merged {input.meltron_merged} \
            --config config/config.yaml \
            --pvalue-threshold {params.pvalue_threshold} \
            --min-metrics {params.min_metrics} \
            --out-candidates "{output.candidates}" \
            --out-union-tsv "{output.union_tsv}" \
            --out-union-bed "{output.union_bed}" \
            --log "{log}" \
            >> "{log}" 2>&1
        """


# Caller v3 needs more inputs and writes a run record. With caller v2 all of this is empty, so the
# rule keeps its command and parameters, and finished v2 results are not run again.
IS_CHANGE_V3_INPUTS, IS_CHANGE_V3_OUTPUTS, IS_CHANGE_V3_PARAMS, IS_CHANGE_OPTIONS = {}, {}, {}, []
if IS_CHANGE_V3:
    IS_CHANGE_V3_INPUTS = dict(
        meltron_tables=expand(
            SCALE_ROOT + "/{scale}/meltron/{{comparison}}/{{comparison}}_meltron_merged.tsv", scale=SCALE_LABELS
        ),
        null_params=IS_CHANGE_CALLER.null_params_json,
        sample_units=os.path.join(SCRIPT_DIR, config["knn_empirical_pvalue"]["sample_units"]),
    )
    IS_CHANGE_V3_OUTPUTS = dict(
        ebmg_json=MULTISCALE_ROOT + "/{comparison}/is_change/{comparison}_is_change_loci.ebmg.json",
    )
    IS_CHANGE_V3_PARAMS = dict(samples=lambda w: get_pair_samples(w.comparison))
    IS_CHANGE_OPTIONS += [
        "--caller-mode " + IS_CHANGE_CALLER.mode,
        "--gate-mode " + IS_CHANGE_CALLER.gate_mode,
        "--null-params-json {input.null_params:q}",
        "--meltron-tables {input.meltron_tables:q}",
        "--samples {params.samples:q}",
        "--sample-units {input.sample_units:q}",
    ]
    if IS_CHANGE_CALLER.write_20kb:
        IS_CHANGE_V3_OUTPUTS.update(
            calls_20kb=MULTISCALE_ROOT + "/{comparison}/is_change/{comparison}_is_change_20kb.tsv",
            record_20kb=MULTISCALE_ROOT + "/{comparison}/is_change/{comparison}_is_change_20kb.ebmg.json",
            evaluable_20kb=MULTISCALE_ROOT + "/{comparison}/is_change/{comparison}_is_change_20kb.evaluable.bed",
        )
        IS_CHANGE_OPTIONS += [
            "--out-20kb {output.calls_20kb:q}",
            "--out-evaluable-20kb {output.evaluable_20kb:q}",
        ]
# For either caller: the two samples may record different chromosome ends.
if config["is_change"].get("allow_terminal_end_mismatch", False):
    IS_CHANGE_OPTIONS.append("--allow-terminal-end-mismatch")


rule call_is_change_loci:
    input:
        **IS_CHANGE_V3_INPUTS,
        regions=MULTISCALE_ROOT + "/{comparison}/candidate_union.tsv",
        is_a=lambda w: get_comparison_is_file(w.comparison, 0),
        is_b=lambda w: get_comparison_is_file(w.comparison, 1),
        cool_a=lambda w: expand(
            OUTDIR + "/balanced/{sample}/{sample}__{chrom}_iced.cool",
            sample=get_pair_samples(w.comparison)[0],
            chrom=CHROMS,
        ),
        cool_b=lambda w: expand(
            OUTDIR + "/balanced/{sample}/{sample}__{chrom}_iced.cool",
            sample=get_pair_samples(w.comparison)[1],
            chrom=CHROMS,
        ),
    output:
        primary=MULTISCALE_ROOT + "/{comparison}/is_change/{comparison}_is_change_loci.tsv",
        preliminary=MULTISCALE_ROOT + "/{comparison}/is_change/{comparison}_is_change_loci_preliminary.tsv",
        masked=MULTISCALE_ROOT + "/{comparison}/is_change/{comparison}_is_change_masked.bed",
        **IS_CHANGE_V3_OUTPUTS,
    log:
        MULTISCALE_ROOT + "/{comparison}/logs/is_change/caller.log",
    params:
        script=SCRIPT_DIR + "/scripts/call_is_change_loci.py",
        **IS_CHANGE_V3_PARAMS,
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.primary}")" "$(dirname "{log}")"
        python "{params.script}" \
            --candidate-regions "{input.regions}" \
            --is-a "{input.is_a}" \
            --is-b "{input.is_b}" \
            --cool-a {input.cool_a} \
            --cool-b {input.cool_b} \
            --config config/config.yaml \
            --out-primary "{output.primary}" \
            --out-preliminary "{output.preliminary}" \
            --out-masked "{output.masked}" \
            """ + "".join(option + " \\\n            " for option in IS_CHANGE_OPTIONS) + r"""--log "{log}" \
            >> "{log}" 2>&1
        """


rule plot_is_change_loci:
    input:
        primary=lambda w: (
            MULTISCALE_ROOT + "/{}/is_change/{}_is_change_loci.boundary_annotated.tsv".format(
                w.comparison, w.comparison
            )
            if IS_BOUNDARY.enabled
            else MULTISCALE_ROOT + "/{}/is_change/{}_is_change_loci.tsv".format(
                w.comparison, w.comparison
            )
        ),
        regions=MULTISCALE_ROOT + "/{comparison}/candidate_union.tsv",
        boundary_events=lambda w: (
            boundary_event_path(w.comparison) if IS_BOUNDARY.enabled else []
        ),
        is_a=lambda w: get_comparison_is_file(w.comparison, 0),
        is_b=lambda w: get_comparison_is_file(w.comparison, 1),
        cool_a=lambda w: expand(
            OUTDIR + "/balanced/{sample}/{sample}__{chrom}_iced.cool",
            sample=get_pair_samples(w.comparison)[0],
            chrom=CHROMS,
        ),
        cool_b=lambda w: expand(
            OUTDIR + "/balanced/{sample}/{sample}__{chrom}_iced.cool",
            sample=get_pair_samples(w.comparison)[1],
            chrom=CHROMS,
        ),
    output:
        manifest=MULTISCALE_ROOT + "/{comparison}/is_change/figures/manifest.tsv",
    log:
        MULTISCALE_ROOT + "/{comparison}/logs/is_change/plot.log",
    params:
        script=SCRIPT_DIR + "/scripts/plot_is_change_loci.py",
        sample_a=lambda w: get_pair_samples(w.comparison)[0],
        sample_b=lambda w: get_pair_samples(w.comparison)[1],
        boundary_events=lambda w: (
            "--boundary-events \"{}\"".format(boundary_event_path(w.comparison))
            if IS_BOUNDARY.enabled
            else ""
        ),
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.manifest}")" "$(dirname "{log}")"
        python "{params.script}" \
            --primary "{input.primary}" \
            --sample-a {params.sample_a:q} \
            --sample-b {params.sample_b:q} \
            --candidate-regions "{input.regions}" \
            --is-a "{input.is_a}" \
            --is-b "{input.is_b}" \
            --config config/config.yaml \
            --outdir "$(dirname "{output.manifest}")" \
            --cool-a {input.cool_a} \
            --cool-b {input.cool_b} \
            --manifest "{output.manifest}" \
            {params.boundary_events} \
            >> "{log}" 2>&1
        """
