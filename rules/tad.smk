# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 组织多分辨率raw和balanced结构域调用、边界提取及边界合并。

wildcard_constraints:
    resolution_label="|".join(TAD_RESOLUTION_BY_LABEL),
    signal="|".join(TAD_SIGNALS)


if TAD.method == "staged":
    raise ValueError(
        "tad.method: staged is temporarily unavailable in this integration branch. "
        "The production staged backend still requires isolated 3DNetMod interfaces; "
        "the default legacy backend remains unchanged."
    )


if TAD.method == "legacy":
    rule prepare_tad:
        input:
            manifest="data/manifest_mcool.tsv",
            mcool=lambda wc: get_sample_mcool(wc.sample),
        output:
            ready=OUTDIR + "/tad_prepare/{sample}.{resolution_label}.{signal}.ready",
        log:
            OUTDIR + "/logs/tad_prepare/{sample}.{resolution_label}.{signal}.log"
        benchmark:
            OUTDIR + "/benchmark/tad_prepare/{sample}.{resolution_label}.{signal}.tsv"
        threads:
            TAD.threads
        resources:
            tad_cpu=lambda wildcards, threads: threads
        params:
            resolution_map=TAD_RESOLUTION_MAP,
            run_root=TAD.run_root,
            d_config_json=TAD_D_CONFIG_JSON,
            excluded_chromosomes=",".join(TAD.excluded_chromosomes),
            bad_region_bed=TAD.bad_region_bed or "None",
            badregionfilter=str(TAD.badregionfilter).lower(),
        conda:
            "../env/tad.yaml"
        shell:
            r"""
            set -euo pipefail

            SAMPLE="{wildcards.sample}"
            RESOLUTION_LABEL="{wildcards.resolution_label}"
            SIGNAL="{wildcards.signal}"
            MCOOL={input.mcool:q}
            READY_FLAG={output.ready:q}
            LOG_FILE={log:q}
            D_CONFIG_JSON={params.d_config_json:q}
            EXCLUDED_CHROMOSOMES={params.excluded_chromosomes:q}
            BAD_REGION_BED={params.bad_region_bed:q}
            BADREGIONFILTER={params.badregionfilter:q}
            TAD_RESOLUTION_MAP={params.resolution_map:q}
            RUN_ROOT={params.run_root:q}
            THREADS="{threads}"
            RESOLUTION="$(printf '%s\n' "$TAD_RESOLUTION_MAP" | tr ',' '\n' | grep -F "$RESOLUTION_LABEL=" | cut -d= -f2 || true)"
            if [ -z "$RESOLUTION" ]; then
                printf 'ERROR: unknown TAD resolution label %s\n' "$RESOLUTION_LABEL" >&2
                exit 1
            fi
            RUN_DIR="$RUN_ROOT/$SAMPLE/$SIGNAL/$RESOLUTION_LABEL/D"
            READY_DIR="$(dirname "$READY_FLAG")"
            LOG_DIR="$(dirname "$LOG_FILE")"
            mkdir -p "$READY_DIR" "$LOG_DIR" "$READY_DIR/../benchmark/tad_prepare"
            python scripts/tad_from_mcool.py \
                --mcool "$MCOOL" \
                --sample "$SAMPLE" \
                --signal "$SIGNAL" \
                --resolution "$RESOLUTION" \
                --run-dir "$RUN_DIR" \
                --ready-flag "$READY_FLAG" \
                --processors "$THREADS" \
                --badregionfilter "$BADREGIONFILTER" \
                --bad-region-bed "$BAD_REGION_BED" \
                --excluded-chromosomes "$EXCLUDED_CHROMOSOMES" \
                --d-config-json "$D_CONFIG_JSON" > "$LOG_FILE" 2>&1
            """


    rule call_tad:
        input:
            ready=lambda wc: tad_ready_path(
                wc.sample, TAD_RESOLUTION_BY_LABEL[wc.resolution_label], wc.signal
            ),
            mcool=lambda wc: get_sample_mcool(wc.sample),
        output:
            bed=OUTDIR + "/tads/{sample}.{resolution_label}.{signal}.3dnetmod.bed",
            bedpe=OUTDIR + "/tads/{sample}.{resolution_label}.{signal}.3dnetmod.bedpe",
        log:
            OUTDIR + "/logs/tad_call/{sample}.{resolution_label}.{signal}.log"
        benchmark:
            OUTDIR + "/benchmark/tad_call/{sample}.{resolution_label}.{signal}.tsv"
        threads:
            TAD.threads
        resources:
            tad_cpu=lambda wildcards, threads: threads
        params:
            resolution_map=TAD_RESOLUTION_MAP,
            run_root=TAD.run_root,
            code_dir=TAD.code_dir,
        conda:
            "../env/tad.yaml"
        shell:
            r"""
            set -euo pipefail

            SAMPLE="{wildcards.sample}"
            RESOLUTION_LABEL="{wildcards.resolution_label}"
            SIGNAL="{wildcards.signal}"
            CODE_DIR={params.code_dir:q}
            MCOOL={input.mcool:q}
            BED_OUTPUT={output.bed:q}
            BEDPE_OUTPUT={output.bedpe:q}
            LOG_FILE={log:q}
            TAD_RESOLUTION_MAP={params.resolution_map:q}
            RUN_ROOT={params.run_root:q}
            THREADS="{threads}"
            RESOLUTION="$(printf '%s\n' "$TAD_RESOLUTION_MAP" | tr ',' '\n' | grep -F "$RESOLUTION_LABEL=" | cut -d= -f2 || true)"
            if [ -z "$RESOLUTION" ]; then
                printf 'ERROR: unknown TAD resolution label %s\n' "$RESOLUTION_LABEL" >&2
                exit 1
            fi
            RUN_DIR="$RUN_ROOT/$SAMPLE/$SIGNAL/$RESOLUTION_LABEL/D"
            SETTINGS="$RUN_DIR/settings_${{SAMPLE}}.${{SIGNAL}}.txt"
            OUTPUT_DIR="$(dirname "$BED_OUTPUT")"
            LOG_DIR="$(dirname "$LOG_FILE")"
            mkdir -p "$OUTPUT_DIR" "$LOG_DIR" "$OUTPUT_DIR/../benchmark/tad_call"
            python scripts/run_3dnetmod.py \
                --settings "$SETTINGS" \
                --code-dir "$CODE_DIR" \
                --mcool "$MCOOL" \
                --sample "$SAMPLE" \
                --signal "$SIGNAL" \
                --resolution "$RESOLUTION" \
                --bed-output "$BED_OUTPUT" \
                --bedpe-output "$BEDPE_OUTPUT" > "$LOG_FILE" 2>&1
            """



if TAD.method == "staged":
    from pathlib import Path
    from run_3dnetmod_staged import prepare_dependencies
    from tad_staged_cluster import worker_budget
    from tad_staged_config import (check_controller, check_resume, force_targets_applied,
        manifest_binding, owned_root, run_key, source_key, check_legacy_reuse, check_worker_budget, STAGE_DIRS)

    TAD_STAGED = config.get("tad_staged", {})
    TAD_STAGED_PHASE = TAD_STAGED.get("phase", "science")
    if TAD_STAGED_PHASE not in ("preparation", "science"):
        raise ValueError("tad_staged.phase must be preparation or science")
    TAD_STAGED_ROOT = owned_root(TAD_STAGED.get("root", TAD.run_root + "/staged"), SCRIPT_DIR)
    TAD_STAGED_PATTERN = str(TAD_STAGED_ROOT / "{sample}/{signal}/{resolution_label}")
    TAD_STAGED_PYTHON = TAD_STAGED.get("science_python", str(Path(SCRIPT_DIR) / ".snakemake/tad-staged-validation-20261012/bin/python"))
    TAD_STAGED_RUNNER = str(Path(SCRIPT_DIR) / "scripts/run_3dnetmod_staged.py")
    TAD_STAGED_PRODUCER = str(Path(SCRIPT_DIR) / "scripts/prepare_tad_staged.py")
    TAD_STAGED_HELPER = str(Path(SCRIPT_DIR) / "scripts/tad_staged_config.py")
    TAD_STAGED_GAMMA_CPUS = int(TAD_STAGED.get("gamma_cpus", 5))
    # Declare the ceiling via config keys, else the cluster environment budget.
    TAD_STAGED_WORKER_BUDGET = int(TAD_STAGED.get("worker_budget", worker_budget("cluster")))
    if not 1 <= TAD_STAGED_GAMMA_CPUS <= TAD_STAGED_WORKER_BUDGET:
        raise ValueError(f"gamma_cpus must be within the shared {TAD_STAGED_WORKER_BUDGET}-CPU worker budget")
    TAD_STAGED_SELECTED = TAD_STAGED.get("run_keys")
    if TAD_STAGED_SELECTED is not None:
        allowed = {run_key(sample, signal, TAD_LABELS[resolution])
                   for sample in SAMPLES for signal in TAD_SIGNALS for resolution in TAD_RESOLUTIONS}
        if (not isinstance(TAD_STAGED_SELECTED, list) or not TAD_STAGED_SELECTED
                or len(TAD_STAGED_SELECTED) != len(set(TAD_STAGED_SELECTED))
                or not set(TAD_STAGED_SELECTED).issubset(allowed)):
            raise ValueError("run_keys must be an explicit nonempty subset of configured TAD runs")
    TAD_STAGED_REQUIRED = {}
    TAD_STAGED_HOOKS_DISABLED = "--no-hooks" in sys.argv or getattr(getattr(workflow, "execution_settings", None), "no_hooks", False)
    TAD_STAGED_SPAWNED = workflow.remote_exec or workflow.subprocess_exec

    def tad_staged_run_wildcards(wc):
        run_key(wc.sample, wc.signal, wc.resolution_label)
        if wc.sample not in SAMPLES or wc.signal not in TAD_SIGNALS or wc.resolution_label not in TAD_RESOLUTION_BY_LABEL:
            raise ValueError("unknown production TAD run")
        if TAD_STAGED_SELECTED is not None and run_key(wc.sample, wc.signal, wc.resolution_label) not in TAD_STAGED_SELECTED:
            raise ValueError("TAD run is outside this explicitly selected launch")
        return {name: getattr(wc, name) for name in ("sample", "signal", "resolution_label")}

    def tad_staged_run_dir(wc):
        return TAD_STAGED_ROOT / run_key(**tad_staged_run_wildcards(wc))

    def tad_staged_bind(value, wc):
        key = run_key(**tad_staged_run_wildcards(wc))
        if (run_key(value["sample"], value["signal"], str(int(value["resolution"]) // 1000) + "kb") != key
                or Path(value["run_root"]).resolve() != tad_staged_run_dir(wc)
                or value.get("purpose") != "production"):
            raise ValueError("prepared production run identity mismatch")

    def tad_staged_manifest(wc):
        root = tad_staged_run_dir(wc)
        source = root / "input/manifest.json"
        key = run_key(**tad_staged_run_wildcards(wc))
        receipt = TAD_STAGED.get("resume", {}).get(key)
        TAD_STAGED_REQUIRED[key] = (source, root, receipt)
        if receipt:
            manifest_binding(source, root, key)
            checked = check_resume(receipt["plan"], receipt["nonce"], source, root)
            # Input expansion precedes Snakemake's no-work return and covers --no-hooks.
            if workflow.execution_settings is not None and not workflow.dryrun and not TAD_STAGED_SPAWNED:
                force_targets_applied(checked, sys.argv)
        elif any((root / name).exists() for name in STAGE_DIRS) or TAD_STAGED_HOOKS_DISABLED:
            raise ValueError("compute-node resume preflight is required for " + key)
        return str(source)

    def tad_staged_dependencies(wc):
        source = tad_staged_manifest(wc)
        value = manifest_binding(source, tad_staged_run_dir(wc), run_key(**tad_staged_run_wildcards(wc)))
        tad_staged_bind(value, wc)
        return prepare_dependencies(value) + [TAD_STAGED_HELPER, str(Path(SCRIPT_DIR) / "rules/tad_staged_core.smk")]

    def tad_staged_public_inputs(wc):
        root = tad_staged_run_dir(wc)
        bed = Path(tad_bed_path(wc.sample, TAD_RESOLUTION_BY_LABEL[wc.resolution_label], wc.signal))
        bedpe = Path(tad_bedpe_path(wc.sample, TAD_RESOLUTION_BY_LABEL[wc.resolution_label], wc.signal))
        key = run_key(**tad_staged_run_wildcards(wc))
        reuse = TAD_STAGED.get("legacy_reuse", {}).get(key)
        if reuse:
            if any((root / name).exists() for name in STAGE_DIRS):
                raise ValueError("legacy reuse cannot hide staged history")
            check_legacy_reuse(reuse, TAD_STAGED.get("launch_nonce"), key,
                [str(bed), str(bedpe)], config["tad"], get_sample_mcool(wc.sample).split("::", 1)[0])
            return []
        tad_staged_manifest(wc)
        return [str(root / "collect" / leaf) for leaf in ("manifest.json", "tads.bed", "tads.bedpe")] + [TAD_STAGED_HELPER]

    def tad_staged_check_execution():
        check_controller(TAD_STAGED, SCRIPT_DIR)
        if not TAD_STAGED_SPAWNED:
            check_worker_budget(sys.argv)
        if TAD_STAGED_PHASE == "science":
            for key, (source, root, receipt) in TAD_STAGED_REQUIRED.items():
                if not receipt:
                    raise ValueError("compute-node resume preflight is required before execution for " + key)
                checked = check_resume(receipt["plan"], receipt["nonce"], source, root)
                if not TAD_STAGED_SPAWNED:
                    force_targets_applied(checked, sys.argv)

    def tad_staged_execution_guard(wc):
        # Snakemake expands params for concrete jobs, including --no-hooks workers.
        # Return a constant: lease/resume nonces must not invalidate scientific params.
        if TAD_STAGED_HOOKS_DISABLED:
            tad_staged_check_execution()
        return True

    def tad_staged_science_execution_guard(wc):
        if TAD_STAGED_HOOKS_DISABLED:
            tad_staged_manifest(wc)
        return tad_staged_execution_guard(wc)

    onstart:
        active = [job for job in workflow.dag.needrun_jobs() if job.rule in TAD_STAGED_NATIVE_RULES]
        if active:
            for job in active:
                if job.rule in TAD_STAGED_SCIENCE_RULES:
                    tad_staged_manifest(job.wildcards)
            tad_staged_check_execution()

    if TAD_STAGED_PHASE == "preparation":
        resource_scopes:
            tad_cpu="global"

        if TAD_STAGED_SELECTED is None:
            raise ValueError("production preparation requires explicit tad_staged.run_keys")
        TAD_STAGED_CONFIG = str(Path(TAD_STAGED["production_config"]).resolve())
        if yaml.safe_load(Path(TAD_STAGED_CONFIG).read_text())["tad"] != config["tad"]:
            raise ValueError("production_config must contain the effective main tad configuration")
        TAD_STAGED_SOURCES = {}
        TAD_STAGED_SAMPLE_SOURCE = {}
        for sample in sorted({key.split("/")[0] for key in TAD_STAGED_SELECTED}):
            source = str(Path(get_sample_mcool(sample).split("::", 1)[0]).resolve())
            key = source_key(source)
            TAD_STAGED_SOURCES[key] = source
            TAD_STAGED_SAMPLE_SOURCE[sample] = key
        TAD_STAGED_SCALE_PATTERN = str(TAD_STAGED_ROOT / "scales/{source}/{resolution_label}/scale.json")

        def tad_staged_scale_path(wc):
            return TAD_STAGED_SCALE_PATTERN.format(source=TAD_STAGED_SAMPLE_SOURCE[wc.sample], resolution_label=wc.resolution_label)

        def tad_staged_producer_inputs(wc):
            if hasattr(wc, "sample"):
                tad_staged_run_wildcards(wc)
            paths = [TAD_STAGED_PRODUCER, TAD_STAGED_RUNNER, TAD_STAGED_HELPER]
            paths += [str(Path(SCRIPT_DIR) / "scripts" / name) for name in
                      ("tad_from_mcool.py", "tad_config.py", "tad_d_config.py", "tad_errors.py", "tad_window_inputs.py")]
            paths += [str(path) for path in Path(TAD.code_dir).iterdir() if path.is_file() and path.suffix in (".py", ".txt")]
            if TAD.bad_region_bed and str(TAD.bad_region_bed) != "None":
                bad = Path(TAD.bad_region_bed)
                paths.append(str(bad if bad.is_absolute() or bad.is_file() else Path(TAD.code_dir) / bad))
            return sorted(set(paths))

        rule tad_staged_inputs_all:
            input:
                [str(TAD_STAGED_ROOT / key / "input/manifest.json") for key in TAD_STAGED_SELECTED]

        rule tad_staged_global_scale:
            input:
                mcool=lambda wc: TAD_STAGED_SOURCES[wc.source],
                science=tad_staged_producer_inputs
            output:
                scale=TAD_STAGED_SCALE_PATTERN,
                receipt=TAD_STAGED_SCALE_PATTERN + ".receipt.json"
            log:
                str(TAD_STAGED_ROOT / "scales/{source}/{resolution_label}/scale.log")
            threads: 1
            resources: tad_cpu=1
            params:
                python=TAD_STAGED_PYTHON, producer=TAD_STAGED_PRODUCER,
                sample=lambda wc: next(sample for sample, key in TAD_STAGED_SAMPLE_SOURCE.items() if key == wc.source),
                resolution_map=TAD_RESOLUTION_MAP
            shell:
                r"""
                set -euo pipefail
                TAD_STAGED_LABEL={wildcards.resolution_label:q}
                TAD_RESOLUTION_MAP={params.resolution_map:q}
                RESOLUTION="$(printf '%s\n' "$TAD_RESOLUTION_MAP" | tr ',' '\n' | grep -F "$TAD_STAGED_LABEL=" | cut -d= -f2 || true)"
                if [ -z "$RESOLUTION" ]; then
                    printf 'ERROR: unknown TAD resolution label %s\n' "$TAD_STAGED_LABEL" >&2
                    exit 1
                fi
                {params.python:q} -B {params.producer:q} scale --mcool {input.mcool:q} --sample {params.sample:q} \
                    --resolution "$RESOLUTION" --output {output.scale:q} > {log:q} 2>&1
                """

        rule tad_staged_production_manifest:
            input:
                config=TAD_STAGED_CONFIG,
                mcool=lambda wc: TAD_STAGED_SOURCES[TAD_STAGED_SAMPLE_SOURCE[wc.sample]],
                science=tad_staged_producer_inputs,
                scale=lambda wc: [tad_staged_scale_path(wc), tad_staged_scale_path(wc) + ".receipt.json"] if wc.signal == "balanced" else []
            output:
                manifest=TAD_STAGED_PATTERN + "/input/manifest.json",
                receipt=TAD_STAGED_PATTERN + "/input/manifest.json.receipt.json",
                settings=TAD_STAGED_PATTERN + "/input/settings.txt"
            log:
                TAD_STAGED_PATTERN + "/logs/production-manifest.log"
            threads: 1
            resources: tad_cpu=1
            params:
                python=TAD_STAGED_PYTHON, producer=TAD_STAGED_PRODUCER,
                resolution_map=TAD_RESOLUTION_MAP,
                root=tad_staged_run_dir,
                scale=lambda wc: "--scale-artifact " + __import__("shlex").quote(tad_staged_scale_path(wc)) if wc.signal == "balanced" else ""
            shell:
                r"""
                set -euo pipefail
                TAD_STAGED_LABEL={wildcards.resolution_label:q}
                TAD_RESOLUTION_MAP={params.resolution_map:q}
                RESOLUTION="$(printf '%s\n' "$TAD_RESOLUTION_MAP" | tr ',' '\n' | grep -F "$TAD_STAGED_LABEL=" | cut -d= -f2 || true)"
                if [ -z "$RESOLUTION" ]; then
                    printf 'ERROR: unknown TAD resolution label %s\n' "$TAD_STAGED_LABEL" >&2
                    exit 1
                fi
                {params.python:q} -B {params.producer:q} manifest --config {input.config:q} --mcool {input.mcool:q} \
                    --sample {wildcards.sample:q} --signal {wildcards.signal:q} --resolution "$RESOLUTION" \
                    --run-root {params.root:q} --output {output.manifest:q} --settings-output {output.settings:q} \
                    {params.scale} > {log:q} 2>&1
                """

    else:
        include: "tad_staged_core.smk"

        rule publish_staged_tad:
            input:
                collect=tad_staged_public_inputs
            output:
                bed=OUTDIR + "/tads/{sample}.{resolution_label}.{signal}.3dnetmod.bed",
                bedpe=OUTDIR + "/tads/{sample}.{resolution_label}.{signal}.3dnetmod.bedpe"
            log:
                OUTDIR + "/logs/tad_call/{sample}.{resolution_label}.{signal}.log"
            benchmark:
                OUTDIR + "/benchmark/tad_call/{sample}.{resolution_label}.{signal}.tsv"
            threads: 1
            resources: tad_cpu=1
            params:
                python=TAD_STAGED_PYTHON, helper=TAD_STAGED_HELPER, root=tad_staged_run_dir
            shell:
                "{params.python:q} -B {params.helper:q} publish --root {params.root:q} "
                "--bed {output.bed:q} --bedpe {output.bedpe:q} > {log:q} 2>&1"


if TAD.method == "legacy" or TAD_STAGED_PHASE == "science":
    rule extract_tad_boundaries:
        input:
            tad=OUTDIR + "/tads/{sample}.{resolution_label}.{signal}.3dnetmod.bed",
            mcool=lambda wc: get_sample_mcool(wc.sample),
        output:
            bed=OUTDIR + "/tad_boundaries/{sample}.{resolution_label}.{signal}.boundaries.bed",
        log:
            OUTDIR + "/logs/tad_boundaries/{sample}.{resolution_label}.{signal}.log"
        benchmark:
            OUTDIR + "/benchmark/tad_boundaries/{sample}.{resolution_label}.{signal}.tsv"
        threads: 1
        resources: tad_cpu=1
        params:
            python="python" if TAD.method == "legacy" else TAD_STAGED_PYTHON,
            receipt=lambda wc: str(tad_staged_run_dir(wc) / "public/boundaries.json") if TAD.method == "staged" else "",
            resolution_map=TAD_RESOLUTION_MAP,
        conda:
            "../env/tad.yaml"
        shell:
            r"""
            set -euo pipefail

            SAMPLE="{wildcards.sample}"
            RESOLUTION_LABEL="{wildcards.resolution_label}"
            SIGNAL="{wildcards.signal}"
            TAD_INPUT={input.tad:q}
            MCOOL={input.mcool:q}
            BED_OUTPUT={output.bed:q}
            LOG_FILE={log:q}
            TAD_RESOLUTION_MAP={params.resolution_map:q}
            RESOLUTION="$(printf '%s\n' "$TAD_RESOLUTION_MAP" | tr ',' '\n' | grep -F "$RESOLUTION_LABEL=" | cut -d= -f2 || true)"
            if [ -z "$RESOLUTION" ]; then
                printf 'ERROR: unknown TAD resolution label %s\n' "$RESOLUTION_LABEL" >&2
                exit 1
            fi
            OUTPUT_DIR="$(dirname "$BED_OUTPUT")"
            LOG_DIR="$(dirname "$LOG_FILE")"
            mkdir -p "$OUTPUT_DIR" "$LOG_DIR" "$OUTPUT_DIR/../benchmark/tad_boundaries"
            {params.python:q} scripts/tad_boundaries.py extract \
                --tad "$TAD_INPUT" --mcool "$MCOOL" \
                --resolution "$RESOLUTION" \
                --sample "$SAMPLE" --signal "$SIGNAL" \
                --output "$BED_OUTPUT" > "$LOG_FILE" 2>&1
            RECEIPT={params.receipt:q}
            if [ -n "$RECEIPT" ]; then
                {params.python:q} -B scripts/tad_staged_config.py record --receipt "$RECEIPT" \
                    --outputs {output.bed:q} --inputs {input.tad:q}
            fi
            """


    rule merge_tad_boundaries:
        input:
            boundaries=lambda wc: [
                tad_boundary_path(wc.sample, resolution, wc.signal)
                for resolution in TAD_RESOLUTIONS
            ],
            mcool=lambda wc: get_sample_mcool(wc.sample),
        output:
            bed=OUTDIR + "/tad_boundaries/{sample}.multires.{signal}.boundaries.bed",
        log:
            OUTDIR + "/logs/tad_boundaries/{sample}.multires.{signal}.log"
        benchmark:
            OUTDIR + "/benchmark/tad_boundaries/{sample}.multires.{signal}.tsv"
        threads: 1
        resources: tad_cpu=1
        params:
            python="python" if TAD.method == "legacy" else TAD_STAGED_PYTHON,
            receipt=lambda wc: str(TAD_STAGED_ROOT / wc.sample / wc.signal / "public/multires.json") if TAD.method == "staged" else "",
            chrom_resolution=min(TAD_RESOLUTIONS),
        conda:
            "../env/tad.yaml"
        shell:
            r"""
            set -euo pipefail

            SAMPLE="{wildcards.sample}"
            SIGNAL="{wildcards.signal}"
            BOUNDARIES=({input.boundaries:q})
            MCOOL={input.mcool:q}
            BED_OUTPUT={output.bed:q}
            LOG_FILE={log:q}
            CHROM_RESOLUTION="{params.chrom_resolution}"
            OUTPUT_DIR="$(dirname "$BED_OUTPUT")"
            LOG_DIR="$(dirname "$LOG_FILE")"
            mkdir -p "$OUTPUT_DIR" "$LOG_DIR" "$OUTPUT_DIR/../benchmark/tad_boundaries"
            {params.python:q} scripts/tad_boundaries.py merge \
                --inputs "${{BOUNDARIES[@]}}" --mcool "$MCOOL" \
                --chrom-resolution "$CHROM_RESOLUTION" \
                --sample "$SAMPLE" --signal "$SIGNAL" \
                --output "$BED_OUTPUT" > "$LOG_FILE" 2>&1
            RECEIPT={params.receipt:q}
            if [ -n "$RECEIPT" ]; then
                {params.python:q} -B scripts/tad_staged_config.py record --receipt "$RECEIPT" \
                    --outputs {output.bed:q} --inputs {input.boundaries:q}
            fi
            """


if TAD.method == "staged":
    # Bind the guard to actual registered rule objects, never target/argv substrings.
    science_names = () if TAD_STAGED_PHASE == "preparation" else (
        "tad_staged_prepare", "tad_build_windows", "tad_qc", "tad_max_gamma",
        "tad_gps_mmcp", "tad_hsvm_order", "tad_hsvm", "tad_collect")
    finishing_names = ("tad_staged_global_scale", "tad_staged_production_manifest") if TAD_STAGED_PHASE == "preparation" else (
        "publish_staged_tad", "extract_tad_boundaries", "merge_tad_boundaries")
    TAD_STAGED_SCIENCE_RULES = {workflow.get_rule(name) for name in science_names}
    TAD_STAGED_NATIVE_RULES = TAD_STAGED_SCIENCE_RULES | {workflow.get_rule(name) for name in finishing_names}
    for native_rule in TAD_STAGED_NATIVE_RULES:
        guard = tad_staged_science_execution_guard if native_rule in TAD_STAGED_SCIENCE_RULES else tad_staged_execution_guard
        native_rule.set_params(tad_launch_guard=guard)
