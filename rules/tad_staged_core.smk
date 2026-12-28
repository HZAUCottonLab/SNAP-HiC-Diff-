"""Shared native stage DAG. All run identity/path/launch policy comes from its adapter.

No all target, manifest singleton, scientific imports, or nested workflow launcher.
"""

resource_scopes:
    tad_cpu="global"

wildcard_constraints:
    chrom="[A-Za-z0-9_-]+",
    batch="[A-Za-z0-9_-]+"


def prepared(wc):
    output = checkpoints.tad_staged_prepare.get(**tad_staged_run_wildcards(wc)).output.run
    value = json.loads(Path(output).read_text())
    tad_staged_bind(value, wc)
    return value


def batch_info(wc):
    for item in prepared(wc)["batches"]:
        if item["id"] == wc.batch:
            return item
    raise ValueError("unknown batch for run: " + wc.batch)


def builds(wc):
    return [str(tad_staged_run_dir(wc) / "build" / item["id"] / "manifest.json")
            for item in prepared(wc)["batches"] if item["chrom"] == wc.chrom]


def computations(wc):
    return [str(tad_staged_run_dir(wc) / "gps-mmcp" / item["id"] / "manifest.json")
            for item in prepared(wc)["batches"]]


def chromosome_results(wc):
    return [str(tad_staged_run_dir(wc) / "hsvm" / chrom / "manifest.json")
            for chrom in prepared(wc)["chrom_order"]]


checkpoint tad_staged_prepare:
    input:
        manifest=tad_staged_manifest,
        science=tad_staged_dependencies
    output:
        manifest=TAD_STAGED_PATTERN + "/prepare/manifest.json",
        run=TAD_STAGED_PATTERN + "/prepare/run.json"
    log:
        TAD_STAGED_PATTERN + "/logs/prepare.log"
    benchmark:
        TAD_STAGED_PATTERN + "/benchmarks/prepare.tsv"
    threads: 1
    resources:
        tad_cpu=lambda wildcards, threads: threads
    params:
        python=TAD_STAGED_PYTHON, runner=TAD_STAGED_RUNNER, out=lambda wildcards: str(tad_staged_run_dir(wildcards) / "prepare")
    shell:
        "{params.python:q} -B {params.runner:q} --stage prepare --manifest {input.manifest:q} "
        "--output-dir {params.out:q} --threads {threads} > {log:q} 2>&1"


rule tad_build_windows:
    input:
        manifest=TAD_STAGED_PATTERN + "/prepare/run.json",
        prepare=TAD_STAGED_PATTERN + "/prepare/manifest.json"
    output:
        manifest=TAD_STAGED_PATTERN + "/build/{batch}/manifest.json"
    log:
        TAD_STAGED_PATTERN + "/logs/build.{batch}.log"
    benchmark:
        TAD_STAGED_PATTERN + "/benchmarks/build.{batch}.tsv"
    threads: lambda wildcards: int(batch_info(wildcards)["cpus"])
    resources:
        tad_cpu=lambda wildcards, threads: threads
    params:
        python=TAD_STAGED_PYTHON, runner=TAD_STAGED_RUNNER,
        out=lambda wildcards: str(tad_staged_run_dir(wildcards) / "build" / wildcards.batch)
    shell:
        "{params.python:q} -B {params.runner:q} --stage build-windows --manifest {input.manifest:q} "
        "--output-dir {params.out:q} --threads {threads} --batch-id {wildcards.batch:q} > {log:q} 2>&1"


rule tad_qc:
    input:
        manifest=TAD_STAGED_PATTERN + "/prepare/run.json",
        prepare=TAD_STAGED_PATTERN + "/prepare/manifest.json",
        builds=builds
    output:
        manifest=TAD_STAGED_PATTERN + "/qc/{chrom}/manifest.json"
    log:
        TAD_STAGED_PATTERN + "/logs/qc.{chrom}.log"
    benchmark:
        TAD_STAGED_PATTERN + "/benchmarks/qc.{chrom}.tsv"
    threads: 1
    resources: tad_cpu=1
    params:
        python=TAD_STAGED_PYTHON, runner=TAD_STAGED_RUNNER,
        out=lambda wildcards: str(tad_staged_run_dir(wildcards) / "qc" / wildcards.chrom)
    shell:
        "{params.python:q} -B {params.runner:q} --stage qc --manifest {input.manifest:q} "
        "--output-dir {params.out:q} --threads {threads} --chrom {wildcards.chrom:q} > {log:q} 2>&1"


rule tad_max_gamma:
    input:
        manifest=TAD_STAGED_PATTERN + "/prepare/run.json",
        prepare=TAD_STAGED_PATTERN + "/prepare/manifest.json",
        qc=TAD_STAGED_PATTERN + "/qc/{chrom}/manifest.json"
    output:
        manifest=TAD_STAGED_PATTERN + "/max-gamma/{chrom}/manifest.json"
    log:
        TAD_STAGED_PATTERN + "/logs/max-gamma.{chrom}.log"
    benchmark:
        TAD_STAGED_PATTERN + "/benchmarks/max-gamma.{chrom}.tsv"
    threads: TAD_STAGED_GAMMA_CPUS
    resources:
        tad_cpu=lambda wildcards, threads: threads
    params:
        python=TAD_STAGED_PYTHON, runner=TAD_STAGED_RUNNER,
        out=lambda wildcards: str(tad_staged_run_dir(wildcards) / "max-gamma" / wildcards.chrom)
    shell:
        "{params.python:q} -B {params.runner:q} --stage max-gamma --manifest {input.manifest:q} "
        "--output-dir {params.out:q} --threads {threads} --chrom {wildcards.chrom:q} > {log:q} 2>&1"


rule tad_gps_mmcp:
    input:
        manifest=TAD_STAGED_PATTERN + "/prepare/run.json",
        prepare=TAD_STAGED_PATTERN + "/prepare/manifest.json",
        build=TAD_STAGED_PATTERN + "/build/{batch}/manifest.json",
        gamma=lambda wildcards: str(tad_staged_run_dir(wildcards) / "max-gamma" / batch_info(wildcards)["chrom"] / "manifest.json")
    output:
        manifest=TAD_STAGED_PATTERN + "/gps-mmcp/{batch}/manifest.json"
    log:
        TAD_STAGED_PATTERN + "/logs/gps-mmcp.{batch}.log"
    benchmark:
        TAD_STAGED_PATTERN + "/benchmarks/gps-mmcp.{batch}.tsv"
    threads: lambda wildcards: int(batch_info(wildcards)["cpus"])
    resources:
        tad_cpu=lambda wildcards, threads: threads
    params:
        python=TAD_STAGED_PYTHON, runner=TAD_STAGED_RUNNER,
        out=lambda wildcards: str(tad_staged_run_dir(wildcards) / "gps-mmcp" / wildcards.batch)
    shell:
        "{params.python:q} -B {params.runner:q} --stage gps-mmcp --manifest {input.manifest:q} "
        "--output-dir {params.out:q} --threads {threads} --batch-id {wildcards.batch:q} > {log:q} 2>&1"


rule tad_hsvm_order:
    input:
        manifest=TAD_STAGED_PATTERN + "/prepare/run.json",
        prepare=TAD_STAGED_PATTERN + "/prepare/manifest.json",
        computations=computations
    output:
        manifest=TAD_STAGED_PATTERN + "/hsvm-order/manifest.json"
    log:
        TAD_STAGED_PATTERN + "/logs/hsvm-order.log"
    benchmark:
        TAD_STAGED_PATTERN + "/benchmarks/hsvm-order.tsv"
    threads: 1
    resources: tad_cpu=1
    params:
        python=TAD_STAGED_PYTHON, runner=TAD_STAGED_RUNNER, out=lambda wildcards: str(tad_staged_run_dir(wildcards) / "hsvm-order")
    shell:
        "{params.python:q} -B {params.runner:q} --stage hsvm-order --manifest {input.manifest:q} "
        "--output-dir {params.out:q} --threads {threads} > {log:q} 2>&1"


rule tad_hsvm:
    input:
        manifest=TAD_STAGED_PATTERN + "/prepare/run.json",
        prepare=TAD_STAGED_PATTERN + "/prepare/manifest.json",
        order=TAD_STAGED_PATTERN + "/hsvm-order/manifest.json",
        qc=TAD_STAGED_PATTERN + "/qc/{chrom}/manifest.json"
    output:
        manifest=TAD_STAGED_PATTERN + "/hsvm/{chrom}/manifest.json"
    log:
        TAD_STAGED_PATTERN + "/logs/hsvm.{chrom}.log"
    benchmark:
        TAD_STAGED_PATTERN + "/benchmarks/hsvm.{chrom}.tsv"
    threads: 1
    resources: tad_cpu=1
    params:
        python=TAD_STAGED_PYTHON, runner=TAD_STAGED_RUNNER,
        out=lambda wildcards: str(tad_staged_run_dir(wildcards) / "hsvm" / wildcards.chrom)
    shell:
        "{params.python:q} -B {params.runner:q} --stage hsvm --manifest {input.manifest:q} "
        "--output-dir {params.out:q} --threads {threads} --chrom {wildcards.chrom:q} > {log:q} 2>&1"


rule tad_collect:
    input:
        manifest=TAD_STAGED_PATTERN + "/prepare/run.json",
        prepare=TAD_STAGED_PATTERN + "/prepare/manifest.json",
        chromosomes=chromosome_results
    output:
        manifest=TAD_STAGED_PATTERN + "/collect/manifest.json",
        bed=TAD_STAGED_PATTERN + "/collect/tads.bed",
        bedpe=TAD_STAGED_PATTERN + "/collect/tads.bedpe",
        boundaries=TAD_STAGED_PATTERN + "/collect/boundaries.bed"
    log:
        TAD_STAGED_PATTERN + "/logs/collect.log"
    benchmark:
        TAD_STAGED_PATTERN + "/benchmarks/collect.tsv"
    threads: 1
    resources: tad_cpu=1
    params:
        python=TAD_STAGED_PYTHON, runner=TAD_STAGED_RUNNER, out=lambda wildcards: str(tad_staged_run_dir(wildcards) / "collect")
    shell:
        "{params.python:q} -B {params.runner:q} --stage collect --manifest {input.manifest:q} "
        "--output-dir {params.out:q} --threads {threads} > {log:q} 2>&1"
