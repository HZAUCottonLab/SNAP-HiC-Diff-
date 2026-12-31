# Replaces rules/extract_chrom.smk when depth_matching.enabled is true: the same outputs,
# thinned to one genome-wide cis depth and balanced again. One job per sample.

DEPTH_TARGET = config["depth_matching"].get("target_cis_contacts")
if type(DEPTH_TARGET) is not int or DEPTH_TARGET <= 0:
    raise ValueError("depth_matching.target_cis_contacts must be a positive integer")


def thinning_input(sample):
    path = get_sample_mcool(sample)
    return path if str(path).endswith(".cool") else "{}::/resolutions/{}".format(path, RESOLUTION)


checkpoint extract_and_balance_sample:
    input:
        mcool = lambda w: get_sample_mcool(w.sample),
        manifest_check = "data/manifest_mcool.tsv",
        script = SCRIPT_DIR + "/scripts/thin_cool.py",
        kernel = SCRIPT_DIR + "/scripts/benchmark/cis_depth.py",
        units = os.path.join(SCRIPT_DIR, config["knn_empirical_pvalue"]["sample_units"]),
    output:
        manifest = OUTDIR + "/logs/extract_balance/{sample}.done",
        depth = OUTDIR + "/depth/{sample}.depth.json",
        cool_files = expand(OUTDIR + "/balanced/{{sample}}/{{sample}}__{chrom}_iced.cool", chrom=CHROMS),
        raw_files = expand(OUTDIR + "/raw/{{sample}}/{{sample}}__{chrom}.raw.cool", chrom=CHROMS),
    log:
        OUTDIR + "/logs/extract_balance/{sample}.log"
    benchmark:
        OUTDIR + "/benchmark/extract_balance/{sample}.tsv"
    threads:
        config["hictk"]["threads"]
    params:
        uri = lambda w: thinning_input(w.sample),
        chroms = ",".join(CHROMS),
        target = DEPTH_TARGET,
        seed = config["depth_matching"]["seed"],
        outdir = OUTDIR,
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        python "{input.script}" thin --sample-id "{wildcards.sample}" --input "{params.uri}" \
            --expected-chroms "{params.chroms}" --sample-units "{input.units}" \
            --target-cis {params.target} --seed {params.seed} \
            --out-dir "{params.outdir}" --threads {threads} > "{log}" 2>&1
        touch "{output.manifest}"
        """
