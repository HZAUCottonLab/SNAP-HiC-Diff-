# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-04（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 组织BH预筛选、Meltron双方向评分及窗口评分汇总。

# Meltron validation runs independently for every window scale.

rule meltron_per_comparison:
    input:
        is_a=lambda w: get_comparison_is_file(w.comparison, 0),
        is_b=lambda w: get_comparison_is_file(w.comparison, 1),
        knn_enriched=SCALE_ROOT + "/{scale}/knn_empirical_pvalue/{comparison}/{comparison}_knn_enriched.tsv",
        script_prepare=SCRIPT_DIR + "/scripts/prepare_meltron_intervals.py",
        knn_screen=SCRIPT_DIR + "/scripts/knn_screen.py",
        script_run=SCRIPT_DIR + "/scripts/run_meltron.py",
        meltron_r=SCRIPT_DIR + "/scripts/vendor/meltron/Meltron.R",
        script_merge=SCRIPT_DIR + "/scripts/merge_meltron_scores.py",
    output:
        manifest=SCALE_ROOT + "/{scale}/logs/meltron/{comparison}.done",
        intervals=SCALE_ROOT + "/{scale}/meltron/{comparison}/{comparison}_intervals.tsv",
        interval_map=SCALE_ROOT + "/{scale}/meltron/{comparison}/{comparison}_interval_map.tsv",
        screen=SCALE_ROOT + "/{scale}/meltron/{comparison}/{comparison}_screen.json",
        decond=SCALE_ROOT + "/{scale}/meltron/{comparison}/{comparison}_decondensation.tsv",
        condens=SCALE_ROOT + "/{scale}/meltron/{comparison}/{comparison}_condensation.tsv",
        merged=SCALE_ROOT + "/{scale}/meltron/{comparison}/{comparison}_meltron_merged.tsv",
    log:
        SCALE_ROOT + "/{scale}/logs/meltron/{comparison}.log",
    benchmark:
        SCALE_ROOT + "/{scale}/benchmark/meltron/{comparison}.tsv",
    threads:
        config["meltron"]["cores"]
    params:
        scale_outdir=get_scale_outdir,
        cutoff_na=config["meltron"]["cutoff_na"],
        score_threshold=config["meltron"]["score_threshold"],
        pvalue_threshold=CANDIDATE_SCREEN.pvalue_threshold,
        min_metrics=CANDIDATE_SCREEN.min_metrics,
    conda:
        "../env/meltron.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.intervals}")" "$(dirname "{log}")"

        python {input.script_prepare} \
            --enriched "{input.knn_enriched}" \
            --out "{output.intervals}" \
            --pvalue-threshold {params.pvalue_threshold} \
            --min-metrics {params.min_metrics} \
            --log-file "{log}" \
            >> "{log}" 2>&1

        python {input.script_run} \
            --is-a "{input.is_a}" \
            --is-b "{input.is_b}" \
            --genomic-intervals "{output.intervals}" \
            --outfile "{output.decond}" \
            --comparison-direction decondensation \
            --cutoff-na {params.cutoff_na} \
            --cores {threads} \
            --screen-json "{output.screen}" \
            --log-file "{log}" \
            >> "{log}" 2>&1

        python {input.script_run} \
            --is-a "{input.is_a}" \
            --is-b "{input.is_b}" \
            --genomic-intervals "{output.intervals}" \
            --outfile "{output.condens}" \
            --comparison-direction condensation \
            --cutoff-na {params.cutoff_na} \
            --cores {threads} \
            --screen-json "{output.screen}" \
            --log-file "{log}" \
            >> "{log}" 2>&1

        python {input.script_merge} \
            --comparison "{wildcards.comparison}" \
            --decondensation "{output.decond}" \
            --condensation "{output.condens}" \
            --interval-map "{output.interval_map}" \
            --out "{output.merged}" \
            --score-threshold {params.score_threshold} \
            --log-file "{log}" \
            >> "{log}" 2>&1

        touch "{output.manifest}"
        """
