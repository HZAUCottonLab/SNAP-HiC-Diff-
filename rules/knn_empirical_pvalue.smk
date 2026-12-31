# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-02（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 校验尺度对应背景并组织条件近邻经验检验。

# KNN empirical p-values use the exact validated background for each scale.

sys.path.insert(0, SCRIPT_DIR + "/scripts")
from knn_background import read_sample_units, units_for

# A relative path is resolved against the repository, like the scripts.
SAMPLE_UNITS_FILE = os.path.join(SCRIPT_DIR, config["knn_empirical_pvalue"]["sample_units"])

# A supplied table may include background samples outside this workflow's manifest.
# Otherwise all query and background samples must be part of the thinning run.
KNN_SETTINGS = config["knn_empirical_pvalue"]
MATCHING = config.get("depth_matching", {})
DEPTH_TABLE = KNN_SETTINGS.get("depth_table") or MATCHING.get("depth_table")
if MATCHING.get("enabled") and not DEPTH_TABLE:
    DEPTH_TABLE = OUTDIR + "/depth_table.tsv"

    rule collect_depth_table:
        input:
            script=SCRIPT_DIR + "/scripts/thin_cool.py",
            records=expand(OUTDIR + "/depth/{sample}.depth.json", sample=SAMPLES),
        output:
            DEPTH_TABLE,
        conda:
            "../env/SNAP-HiC-Diff.yaml"
        shell:
            "python {input.script:q} table --depth-json {input.records:q} --out {output:q}"


def knn_depth_flags():
    role = KNN_SETTINGS.get("analysis_role", "exploratory")
    target = KNN_SETTINGS.get("target_cis")
    if target is None:
        target = MATCHING.get("target_cis_contacts")
    if role not in ("exploratory", "confirmatory"):
        raise ValueError("invalid knn_empirical_pvalue.analysis_role")
    if role == "confirmatory" and (not DEPTH_TABLE or target is None):
        raise ValueError("confirmatory KNN requires a depth table and target_cis")
    diagnostics = KNN_SETTINGS.get("calibration_diagnostics", False)
    if type(diagnostics) is not bool or (diagnostics and role != "exploratory"):
        raise ValueError("calibration_diagnostics must be a boolean and needs the exploratory role")
    flags = ["--calibration-diagnostics"] if diagnostics else []
    if not DEPTH_TABLE:
        return flags
    flags += ["--depth-table", DEPTH_TABLE, "--analysis-role", role]
    if target is not None:
        if type(target) is not int or target <= 0:
            raise ValueError("target_cis must be a positive integer")
        if MATCHING.get("enabled") and target != MATCHING["target_cis_contacts"]:
            raise ValueError("target_cis disagrees with depth_matching.target_cis_contacts")
        flags.extend(["--target-cis", str(target)])
    return flags


def exclusion_units(comparison):
    """Both samples' units, removed from the background of this comparison."""
    return ",".join(units_for(read_sample_units(SAMPLE_UNITS_FILE), get_pair_samples(comparison)))


rule validate_knn_background:
    input:
        script=SCRIPT_DIR + "/scripts/validate_knn_background.py",
        helper=SCRIPT_DIR + "/scripts/knn_background.py",
        background=lambda w: get_scale_value(w, "background_file"),
    output:
        audit=SCALE_ROOT + "/{scale}/audits/knn_background.json",
    log:
        SCALE_ROOT + "/{scale}/logs/knn_empirical_pvalue/background_validation.log",
    params:
        resolution=lambda w: get_scale_value(w, "resolution_bp"),
        window_bins=lambda w: get_scale_value(w, "window_bins"),
        step_bins=lambda w: get_scale_value(w, "step_bins"),
        knn_k_cap=config["knn_empirical_pvalue"]["knn_k"],
    threads:
        4
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.audit}")" "$(dirname "{log}")"
        python "{input.script}" --background "{input.background}" \
          --resolution-bp {params.resolution} \
          --window-bins {params.window_bins} \
          --step-bins {params.step_bins} \
          --knn-k-cap {params.knn_k_cap} --out "{output.audit}" > "{log}" 2>&1
        """


rule knn_empirical_pvalue:
    """Compute empirical p-values for one comparison and scale."""
    input:
        script=SCRIPT_DIR + "/scripts/compute_knn_empirical_pvalue.py",
        helper=SCRIPT_DIR + "/scripts/knn_background.py",
        units=SAMPLE_UNITS_FILE,
        depth=DEPTH_TABLE or [],
        audit=rules.validate_knn_background.output.audit,
        background=lambda w: get_scale_value(w, "background_file"),
        merged=SCALE_ROOT + "/{scale}/window_compare/{comparison}/{comparison}_window_pair_metrics.tsv",
    output:
        enriched=SCALE_ROOT + "/{scale}/knn_empirical_pvalue/{comparison}/{comparison}_knn_enriched.tsv",
        background=SCALE_ROOT + "/{scale}/knn_empirical_pvalue/{comparison}/{comparison}.background.json",
    log:
        SCALE_ROOT + "/{scale}/logs/knn_empirical_pvalue/{comparison}/knn_empirical_pvalue.log",
    benchmark:
        SCALE_ROOT + "/{scale}/benchmark/knn_empirical_pvalue/{comparison}/knn_empirical_pvalue.tsv",
    threads:
        config["parallel"]["threads_per_job"]
    params:
        resolution=lambda w: get_scale_value(w, "resolution_bp"),
        window_bins=lambda w: get_scale_value(w, "window_bins"),
        step_bins=lambda w: get_scale_value(w, "step_bins"),
        exclude=lambda w: exclusion_units(w.comparison),
        depth_flags=knn_depth_flags(),
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.enriched}")" "$(dirname "{log}")"
        python {input.script} \
            --comparison "{wildcards.comparison}" \
            --input "{input.merged}" \
            --background "{input.background}" \
            --sample-units "{input.units}" \
            --exclude-accessions "{params.exclude}" \
            --background-json "{output.background}" \
            {params.depth_flags:q} \
            --config config/config.yaml \
            --resolution-bp {params.resolution} \
            --window-bins {params.window_bins} \
            --step-bins {params.step_bins} \
            --n-jobs {threads} \
            --out "{output.enriched}" \
            --log "{log}" \
            > "{log}" 2>&1
        """
