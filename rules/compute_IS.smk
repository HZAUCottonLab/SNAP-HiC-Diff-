# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-04（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 按样本和染色体计算十种CWorld绝缘距离，合并为Meltron输入。

# Compute insulation scores with cworld-dekker and convert them to Meltron IS.
# CWorld runs once per sample and chromosome; the per-sample merge consumes
# exactly one manifest from each chromosome. Matrices remain under tmp/cworld_matrix/<sample>.

CWORLD_IS_DISTANCES = tuple(str(distance) for distance in CWORLD_IS.is_distances_bp)
CWORLD_IS_DISTANCES_CSV = ",".join(CWORLD_IS_DISTANCES)

from cworld_is_backend import bedgraph_name, check_output_root, parse_backend

CWORLD_IS_BACKEND = parse_backend(config)
check_output_root(OUTDIR, CWORLD_IS_BACKEND)


rule compute_IS_chrom:
    input:
        upstream=lambda w: checkpoints.extract_and_balance_sample.get(
            sample=w.sample
        ).output.manifest,
        cool=OUTDIR + "/balanced/{sample}/{sample}__{chrom}_iced.cool"
    output:
        manifest=OUTDIR + "/cworld_insulation/{sample}/{sample}__{chrom}.is_manifest.tsv"
    log:
        "{}/logs/compute_IS/{{sample}}__{{chrom}}_compute_IS.log".format(OUTDIR)
    benchmark:
        "{}/benchmark/compute_IS/{{sample}}__{{chrom}}_compute_IS.tsv".format(OUTDIR)
    threads:
        CWORLD_IS.chrom_job_threads
    params:
        outdir=OUTDIR,
        tmpdir=TMP,
        source_resolution_bp=CWORLD_IS.source_resolution_bp,
        distances=" ".join(CWORLD_IS_DISTANCES),
        ids_divisor=CWORLD_IS.ids_divisor,
        script_convert=SCRIPT_DIR + "/scripts/convert_cool_to_cworld.py",
        script_merge=SCRIPT_DIR + "/scripts/convert_cworld_IS_to_meltron_IS.py",
        cworld_dir=SCRIPT_DIR + "/env/cworld-dekker",
    conda:
        "../env/cworld.yaml"
    shell:
        r"""
        set -euo pipefail

        SAMPLE="{wildcards.sample}"
        CHR="{wildcards.chrom}"
        OUTDIR="{params.outdir}"
        TMP="{params.tmpdir}"
        CWORLD_SAMPLE_DIR="$OUTDIR/cworld_insulation/$SAMPLE"
        MATRIX_DIR="$TMP/cworld_matrix/$SAMPLE"
        MATRIX="$MATRIX_DIR/$SAMPLE"__"$CHR.matrix.gz"
        PREFIX="$CWORLD_SAMPLE_DIR/$SAMPLE"__"$CHR"
        MANIFEST="$PREFIX.is_manifest.tsv"
        MANIFEST_TMP="$MANIFEST.tmp.$$"
        MARKER=""
        mkdir -p "$CWORLD_SAMPLE_DIR" "$MATRIX_DIR" "$OUTDIR/logs/compute_IS" "$OUTDIR/benchmark/compute_IS"
        trap 'rm -f "$MANIFEST_TMP"; if [ -n "$MARKER" ]; then rm -f "$MARKER"; fi' EXIT
        : > "$MANIFEST_TMP"

        python "{params.script_convert}" --cool "{input.cool}" --chrom "$CHR" --out "$MATRIX" \
          "--expected-bin-size" "{params.source_resolution_bp}" --log "{log}"

        for DIST in {params.distances}; do
            MARKER="$(mktemp "$CWORLD_SAMPLE_DIR/$SAMPLE"__"$CHR.is"$DIST".XXXXXX")"
            if ! PERL5LIB="{params.cworld_dir}/lib" perl -I "{params.cworld_dir}/lib" \
                "{params.cworld_dir}/scripts/perl/matrix2insulation.pl" \
                --is "$DIST" --ids "$((DIST / {params.ids_divisor}))" \
                -i "$MATRIX" -o "$PREFIX" >> "{log}" 2>&1; then
                rm -f "$MARKER"
                MARKER=""
                exit 1
            fi
            FILENAME_PREFIX="$SAMPLE"__"$CHR"
            mapfile -t BEDGRAPHS < <(
                find "$CWORLD_SAMPLE_DIR" -maxdepth 1 -type f \
                    -name "$FILENAME_PREFIX--is*--*.insulation.bedGraph" \
                    -newer "$MARKER" -print
            )
            if [ "${{#BEDGRAPHS[@]}}" -ne 1 ]; then
                echo "[ERROR] Expected one new CWorld bedGraph for $SAMPLE $CHR distance $DIST, found ${{#BEDGRAPHS[@]}}" >> "{log}"
                exit 1
            fi
            BEDGRAPH="${{BEDGRAPHS[0]}}"
            printf '%s\t%s\n' "$DIST" "${{BEDGRAPH##*/}}" >> "$MANIFEST_TMP"
            rm -f "$MARKER"
            MARKER=""
        done

        test "$(wc -l < "$MANIFEST_TMP")" -eq 10
        mv "$MANIFEST_TMP" "$MANIFEST"
        """


# Optional backend, chosen with meltron.cworld_is.backend: banded. Same files for the merge step, no Perl.
# Contract: docs/perf-accel/contract_is_v1.md
if CWORLD_IS_BACKEND == "banded":

    ruleorder: compute_IS_chrom_banded > compute_IS_chrom
    ruleorder: merge_IS_banded > merge_IS

    rule compute_IS_chrom_banded:
        input:
            upstream=lambda w: checkpoints.extract_and_balance_sample.get(
                sample=w.sample
            ).output.manifest,
            cool=OUTDIR + "/balanced/{sample}/{sample}__{chrom}_iced.cool"
        output:
            manifest=OUTDIR + "/cworld_insulation/{sample}/{sample}__{chrom}.is_manifest.tsv",
            # Snakemake removes old outputs in this order before a rerun. The manifest has to go first and the record
            # last, so that a run killed in between leaves no file without a record.
            bedgraphs=[
                OUTDIR + "/cworld_insulation/{sample}/" + bedgraph_name(
                    "{sample}__{chrom}", distance, CWORLD_IS.ids_divisor, CWORLD_IS.source_resolution_bp
                )
                for distance in CWORLD_IS.is_distances_bp
            ],
            record=OUTDIR + "/cworld_insulation/{sample}/{sample}__{chrom}.backend.json"
        log:
            "{}/logs/compute_IS/{{sample}}__{{chrom}}_compute_IS.log".format(OUTDIR)
        benchmark:
            "{}/benchmark/compute_IS/{{sample}}__{{chrom}}_compute_IS.tsv".format(OUTDIR)
        threads: 1
        params:
            source_resolution_bp=CWORLD_IS.source_resolution_bp,
            distances=" ".join(CWORLD_IS_DISTANCES),
            ids_divisor=CWORLD_IS.ids_divisor,
            script=SCRIPT_DIR + "/scripts/compute_is_banded.py",
            prefix=lambda w: "{0}/cworld_insulation/{1}/{1}__{2}".format(OUTDIR, w.sample, w.chrom),
        conda:
            "../env/cworld.yaml"
        shell:
            r"""
            set -euo pipefail
            python "{params.script}" --cool "{input.cool}" --chrom "{wildcards.chrom}" \
                --distances {params.distances} --ids-divisor {params.ids_divisor} \
                --expected-bin-size {params.source_resolution_bp} --prefix "{params.prefix}" --log "{log}"
            """

    # The unchanged merge program, run only when the record of every chromosome is valid.
    rule merge_IS_banded:
        input:
            manifests=expand(
                OUTDIR + "/cworld_insulation/{{sample}}/{{sample}}__{chrom}.is_manifest.tsv",
                chrom=CHROMS,
            ),
            records=expand(
                OUTDIR + "/cworld_insulation/{{sample}}/{{sample}}__{chrom}.backend.json",
                chrom=CHROMS,
            )
        output:
            is_file=OUTDIR + "/IS/{sample}/{sample}_IS.tsv",
            record=OUTDIR + "/IS/{sample}/{sample}_IS.backend.json"
        log:
            "{}/logs/compute_IS/{{sample}}_merge_IS.log".format(OUTDIR)
        benchmark:
            "{}/benchmark/compute_IS/{{sample}}_merge_IS.tsv".format(OUTDIR)
        threads:
            CWORLD_IS.merge_job_threads
        params:
            outdir=OUTDIR,
            chroms=" ".join(CHROMS),
            distances_csv=CWORLD_IS_DISTANCES_CSV,
            expected_bin_size=CWORLD_IS.source_resolution_bp,
            script=SCRIPT_DIR + "/scripts/merge_is_banded.py",
        conda:
            "../env/cworld.yaml"
        shell:
            r"""
            set -euo pipefail
            python "{params.script}" --sample "{wildcards.sample}" --chroms {params.chroms} \
                --outdir "{params.outdir}" --is-distances "{params.distances_csv}" \
                --expected-bin-size "{params.expected_bin_size}" --log "{log}" >> "{log}" 2>&1
            """


rule merge_IS:
    input:
        manifests=expand(
            OUTDIR + "/cworld_insulation/{{sample}}/{{sample}}__{chrom}.is_manifest.tsv",
            chrom=CHROMS,
        )
    output:
        is_file=OUTDIR + "/IS/{sample}/{sample}_IS.tsv"
    log:
        "{}/logs/compute_IS/{{sample}}_merge_IS.log".format(OUTDIR)
    benchmark:
        "{}/benchmark/compute_IS/{{sample}}_merge_IS.tsv".format(OUTDIR)
    threads:
        CWORLD_IS.merge_job_threads
    params:
        outdir=OUTDIR,
        chroms=" ".join(CHROMS),
        distances_csv=CWORLD_IS_DISTANCES_CSV,
        expected_bin_size=CWORLD_IS.source_resolution_bp,
        script_merge=SCRIPT_DIR + "/scripts/convert_cworld_IS_to_meltron_IS.py",
    conda:
        "../env/cworld.yaml"
    shell:
        r"""
        set -euo pipefail

        SAMPLE="{wildcards.sample}"
        OUTDIR="{params.outdir}"
        mkdir -p "$OUTDIR/IS/$SAMPLE" "$OUTDIR/logs/compute_IS" "$OUTDIR/benchmark/compute_IS"

        python "{params.script_merge}" \
            --sample "$SAMPLE" \
            --chroms {params.chroms} \
            --manifests {input.manifests} \
            --outdir "$OUTDIR" \
            --is-distances "{params.distances_csv}" \
            --expected-bin-size "{params.expected_bin_size}" \
            --log "{log}" \
            >> "{log}" 2>&1

        test -s "{output.is_file}"
        """
