# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-02（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 组织输入文件校验并提供下游有效样本清单。

# Validate input mcool files and extract chromosome list

rule validate_inputs:
    input:
        manifest = "data/manifest_mcool.tsv",
        script = SCRIPT_DIR + "/scripts/validate_inputs.py",
    output:
        validated = OUTDIR + "/validated/manifest.validated.tsv"
    log:
        OUTDIR + "/logs/validate_inputs.log"
    benchmark:
        "{}/benchmark/validate_inputs/validate_inputs.tsv".format(OUTDIR)
    threads:
        config["parallel"]["threads_per_job"]
    params:
        outdir = OUTDIR
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail

        mkdir -p "{params.outdir}/validated" "{params.outdir}/logs"

        INPUT="{input.manifest}"
        OUTPUT="{output.validated}"
        LOG="{log}"

        python {input.script} \
            --input "$INPUT" \
            --output "$OUTPUT" \
            --log "$LOG" \
            > "$LOG" 2>&1
        """
