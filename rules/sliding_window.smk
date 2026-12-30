# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-02（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 组织各尺度窗口矩阵处理，提供四类HDF5文件依赖。

# Sliding-window processing for one sample at one scale.

from window_backend import check_output_root as check_window_root, parse_backend as parse_window_backend

SLIDING_WINDOW_BACKEND = parse_window_backend(config, "sliding_window")
# Jobs of a fast run read the workflow again while others publish; the program itself checks its sample.
if SLIDING_WINDOW_BACKEND == "reference" or workflow.is_main_process:
    check_window_root(SCALE_ROOT, "sliding_window", SLIDING_WINDOW_BACKEND)
# {backend: (program, its other inputs, threads, last command)}; the fast program makes .done while it holds its lock.
SLIDING_WINDOW_PROGRAM, SLIDING_WINDOW_HELPERS, SLIDING_WINDOW_THREADS, SLIDING_WINDOW_END = {
    "reference": ("sliding_window.py", (), config["parallel"]["threads_per_job"], 'touch "{output.manifest}"'),
    "fast": ("sliding_window_fast.py", ("sliding_window.py", "window_backend.py"), 1, 'test -e "{output.manifest}"'),
}[SLIDING_WINDOW_BACKEND]

checkpoint sliding_window:
    input:
        gaps=expand(
            SCALE_ROOT + "/{{scale}}/windows/{{sample}}/{{sample}}__{chrom}_gaps.tsv",
            chrom=CHROMS,
        ),
        oe_files=lambda w: [
            "{}/oe/{}/{}__{}_oe.npz".format(OUTDIR, w.sample, w.sample, chrom)
            for chrom in CHROMS
        ],
        script=SCRIPT_DIR + "/scripts/" + SLIDING_WINDOW_PROGRAM,
        helpers=[SCRIPT_DIR + "/scripts/" + name for name in SLIDING_WINDOW_HELPERS],
    output:
        manifest=SCALE_ROOT + "/{scale}/logs/windows/{sample}.done",
    log:
        SCALE_ROOT + "/{scale}/logs/windows/{sample}.log",
    benchmark:
        SCALE_ROOT + "/{scale}/benchmark/windows/{sample}.tsv",
    threads:
        SLIDING_WINDOW_THREADS
    params:
        chroms=CHROMS,
        resolution=lambda w: get_scale_value(w, "resolution_bp"),
        window_size=lambda w: get_scale_value(w, "window_size_bp"),
        step_size=lambda w: get_scale_value(w, "step_size_bp"),
        scale_outdir=get_scale_outdir,
        sigma=config["smoothing"]["sigma"],
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail

        SAMPLE="{wildcards.sample}"
        mkdir -p "{params.scale_outdir}/windows/${{SAMPLE}}" "{params.scale_outdir}/logs/windows"

        GAPS=""
        OE=""
        for chrom in {params.chroms}; do
            BASE="${{SAMPLE}}__${{chrom}}"
            GAPS="$GAPS {params.scale_outdir}/windows/${{SAMPLE}}/${{BASE}}_gaps.tsv"
            OE="$OE {OUTDIR}/oe/${{SAMPLE}}/${{BASE}}_oe.npz"
        done

        python {input.script} \
            --chroms {params.chroms} \
            --sample "$SAMPLE" \
            --gap-tsv-files $GAPS \
            --ln-oe-files $OE \
            --outdir "{params.scale_outdir}/windows/${{SAMPLE}}" \
            --resolution {params.resolution} \
            --window-size {params.window_size} \
            --step-size {params.step_size} \
            --sigma {params.sigma} \
            --log-file "{log}" \
            --n-jobs {threads} \
            > "{log}" 2>&1

        """ + SLIDING_WINDOW_END + """
        """


rule sliding_window_h5:
    """Declare scale-qualified H5 files from the sliding-window checkpoint."""
    input:
        lambda w: checkpoints.sliding_window.get(
            scale=w.scale, sample=w.sample
        ).output.manifest
    output:
        h5_files=expand(
            SCALE_ROOT + "/{{scale}}/windows/{{sample}}/{{sample}}__{{chrom}}_{{stage}}.h5",
            chrom=CHROMS,
            stage=["ln_oe", "gap_filled", "zscore", "gaussian"],
        )
    shell:
        "true"
