# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-02（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 保留基因组窗口坐标生成规则；当前主入口未加载此规则文件。

# Build genomic windows for analysis

rule build_windows:
    input:
        validated = OUTDIR + "/validated/manifest.validated.tsv",
        script = SCRIPT_DIR + "/scripts/build_windows.py"
    output:
        windows = "{}/windows/windows_{}.parquet".format(OUTDIR, RESOLUTION)
    log:
        OUTDIR + "/logs/build_windows.log"
    benchmark:
        "{}/benchmark/build_windows/build_windows.tsv".format(OUTDIR)
    threads:
        config["parallel"]["threads_per_job"]
    params:
        resolution = RESOLUTION,
        window_size = config["window_size"],
        step_size = config["step_size"],
        outdir = OUTDIR
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail

        mkdir -p "{params.outdir}/windows" "{params.outdir}/logs"

        python {input.script} \
            --input "{input.validated}" \
            --output "{output.windows}" \
            --log "{log}" \
            --resolution {params.resolution} \
            --window-size {params.window_size} \
            --step-size {params.step_size} \
            > "{log}" 2>&1
        """
