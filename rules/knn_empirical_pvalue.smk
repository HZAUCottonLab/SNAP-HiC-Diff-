# KNN empirical p-values use the exact validated background for each scale.

sys.path.insert(0, SCRIPT_DIR + "/scripts")
from knn_background import read_sample_units, units_for

# A relative path is resolved against the repository, like the scripts.
SAMPLE_UNITS_FILE = os.path.join(SCRIPT_DIR, config["knn_empirical_pvalue"]["sample_units"])


def exclusion_units(comparison):
    """Both samples' units, removed from the background of this comparison."""
    return ",".join(units_for(read_sample_units(SAMPLE_UNITS_FILE), get_pair_samples(comparison)))


def downsampled_background():
    """Is the background made of downsampled maps? It is when the matrices of this run are.

    Thinned maps leave many windows incomplete, the more the larger the window. The script then records their share
    instead of stopping above 20%. knn_empirical_pvalue.downsampled_background: true or false overrides this,
    for a background whose depth differs from that of the run. A key without a value (YAML null) is an error.
    """
    knn_cfg = config["knn_empirical_pvalue"]
    if "downsampled_background" in knn_cfg:
        value = knn_cfg["downsampled_background"]
    else:
        value = config.get("depth_matching", {}).get("enabled", False)
    if type(value) is not bool:
        raise ValueError(f"knn_empirical_pvalue.downsampled_background must be true or false, not {value!r}")
    return value


# Empty in a standard run, so its command stays the same and finished results are not run again.
KNN_BACKGROUND_OPTIONS = "--downsampled-background \\\n            " if downsampled_background() else ""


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
        background_mode=config["knn_empirical_pvalue"].get("background_mode", "knn"),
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
          --knn-k-cap {params.knn_k_cap} \
          --background-mode {params.background_mode} --out "{output.audit}" > "{log}" 2>&1
        """


rule knn_empirical_pvalue:
    """Compute empirical p-values for one comparison and scale."""
    input:
        script=SCRIPT_DIR + "/scripts/compute_knn_empirical_pvalue.py",
        helper=SCRIPT_DIR + "/scripts/knn_background.py",
        units=SAMPLE_UNITS_FILE,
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
            --config config/config.yaml \
            --resolution-bp {params.resolution} \
            --window-bins {params.window_bins} \
            --step-bins {params.step_bins} \
            --n-jobs {threads} \
            """ + KNN_BACKGROUND_OPTIONS + r"""--out "{output.enriched}" \
            --log "{log}" \
            > "{log}" 2>&1
        """
