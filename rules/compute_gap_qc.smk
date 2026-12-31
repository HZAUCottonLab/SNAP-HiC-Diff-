# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-02（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 按窗口尺度组织缺口识别、窗口质量计算和筛选任务。

# Compute gap detection and per-window QC for one sample at one window scale.
# With gap_qc.backend: fast one job makes the tables of all scales of a sample (docs/perf-accel/contract_gap_window_v2.md).

from window_backend import check_output_root as check_window_root, parse_backend as parse_window_backend

GAP_QC_BACKEND = parse_window_backend(config, "gap_qc")
# Jobs of a fast run read the workflow again while others publish; the program itself checks its sample.
if GAP_QC_BACKEND == "reference" or workflow.is_main_process:
    check_window_root(SCALE_ROOT, "gap_qc", GAP_QC_BACKEND)

checkpoint compute_gap_qc:
    input:
        ice_done=lambda w: checkpoints.extract_and_balance_sample.get(
            sample=w.sample
        ).output.manifest,
        script=SCRIPT_DIR + "/scripts/compute_gap_qc.py",
    output:
        touch=SCALE_ROOT + "/{scale}/logs/gap_qc/{sample}.done",
        gaps=expand(
            SCALE_ROOT + "/{{scale}}/windows/{{sample}}/{{sample}}__{chrom}_gaps.tsv",
            chrom=CHROMS,
        ),
        qc=expand(
            SCALE_ROOT + "/{{scale}}/windows/{{sample}}/{{sample}}__{chrom}_window_qc.tsv",
            chrom=CHROMS,
        ),
    log:
        SCALE_ROOT + "/{scale}/logs/gap_qc/{sample}.log",
    benchmark:
        SCALE_ROOT + "/{scale}/benchmark/gap_qc/{sample}.tsv",
    threads:
        config["parallel"]["threads_per_job"]
    params:
        chroms=CHROMS,
        resolution=lambda w: get_scale_value(w, "resolution_bp"),
        window_size=lambda w: get_scale_value(w, "window_size_bp"),
        step_size=lambda w: get_scale_value(w, "step_size_bp"),
        scale_outdir=get_scale_outdir,
        gradient_threshold=config["gap"]["gradient_threshold"],
        min_low_ratio=config["gap"]["min_low_ratio"],
        dynamic_raw_sum_cpm_pct=config["qc"]["dynamic_raw_sum_cpm_pct"],
        max_bad_bin_frac=config["qc"]["max_bad_bin_frac"],
        nan_abnormal_threshold=config["nan_density_breakpoint"]["abnormal_threshold"],
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail

        SAMPLE="{wildcards.sample}"
        mkdir -p "{params.scale_outdir}/windows/${{SAMPLE}}" "{params.scale_outdir}/logs/gap_qc"

        BALANCED=""
        for chrom in {params.chroms}; do
            BASE="${{SAMPLE}}__${{chrom}}"
            BALANCED="$BALANCED {OUTDIR}/balanced/${{SAMPLE}}/${{BASE}}_iced.cool"
        done

        python {input.script} \
            --chroms {params.chroms} \
            --sample "$SAMPLE" \
            --balanced-cool-files $BALANCED \
            --outdir "{params.scale_outdir}/windows/${{SAMPLE}}" \
            --resolution {params.resolution} \
            --window-size {params.window_size} \
            --step-size {params.step_size} \
            --gradient-threshold {params.gradient_threshold} \
            --min-low-ratio {params.min_low_ratio} \
            --dynamic-raw-sum-cpm-pct {params.dynamic_raw_sum_cpm_pct} \
            --max-bad-bin-frac {params.max_bad_bin_frac} \
            --nan-abnormal-threshold {params.nan_abnormal_threshold} \
            --log-file "{log}" \
            --n-jobs {threads} \
            > "{log}" 2>&1

        touch "{output.touch}"
        """


if GAP_QC_BACKEND == "fast":
    ruleorder: compute_gap_qc_fast > compute_gap_qc

    # The program makes the .done files itself, while it holds its lock.
    rule compute_gap_qc_fast:
        input:
            ice_done=lambda w: checkpoints.extract_and_balance_sample.get(
                sample=w.sample
            ).output.manifest,
            script=SCRIPT_DIR + "/scripts/compute_gap_qc_fast.py",
            helpers=[SCRIPT_DIR + "/scripts/" + name for name in ("compute_gap_qc.py", "window_backend.py")],
        output:
            touch=expand(SCALE_ROOT + "/{scale}/logs/gap_qc/{{sample}}.done", scale=SCALE_LABELS),
            tables=expand(
                SCALE_ROOT + "/{scale}/windows/{{sample}}/{{sample}}__{chrom}_{table}.tsv",
                scale=SCALE_LABELS,
                chrom=CHROMS,
                table=["gaps", "window_qc"],
            ),
        log:
            OUTDIR + "/logs/compute_gap_qc_fast/{sample}.log",
        benchmark:
            OUTDIR + "/benchmark/compute_gap_qc_fast/{sample}.tsv",
        threads: 1
        params:
            chroms=CHROMS,
            cools=lambda w: [
                "{}/balanced/{}/{}__{}_iced.cool".format(OUTDIR, w.sample, w.sample, chrom)
                for chrom in CHROMS
            ],
            scale_root=SCALE_ROOT,
            scales=[
                "{}:{}:{}".format(label, scale["window_size_bp"], scale["step_size_bp"])
                for label, scale in WINDOW_SCALES.items()
            ],
            resolution=config["resolution"],
            gradient_threshold=config["gap"]["gradient_threshold"],
            min_low_ratio=config["gap"]["min_low_ratio"],
            dynamic_raw_sum_cpm_pct=config["qc"]["dynamic_raw_sum_cpm_pct"],
            max_bad_bin_frac=config["qc"]["max_bad_bin_frac"],
            nan_abnormal_threshold=config["nan_density_breakpoint"]["abnormal_threshold"],
        conda:
            "../env/SNAP-HiC-Diff.yaml"
        shell:
            r"""
            set -euo pipefail

            python {input.script} \
                --sample "{wildcards.sample}" \
                --chroms {params.chroms} \
                --balanced-cool-files {params.cools} \
                --scale-root "{params.scale_root}" \
                --scales {params.scales} \
                --resolution {params.resolution} \
                --gradient-threshold {params.gradient_threshold} \
                --min-low-ratio {params.min_low_ratio} \
                --dynamic-raw-sum-cpm-pct {params.dynamic_raw_sum_cpm_pct} \
                --max-bad-bin-frac {params.max_bad_bin_frac} \
                --nan-abnormal-threshold {params.nan_abnormal_threshold} \
                > "{log}" 2>&1
            """
