#!/usr/bin/env python3
"""Reentrant orchestration of unchanged 3DNetMod scientific stages.

The public controller imports only the standard library. Scientific imports happen
in isolated batch/worker processes, after their directory and environment are established.
"""
from argparse import ArgumentParser
from contextlib import redirect_stderr, redirect_stdout
import hashlib
import importlib
import json
import multiprocessing
import os

# Snakemake rule shells reset these values to their CPU quota. Clamp at import
# entry so direct producer imports also precede numeric library initialization.
for _numeric_thread_key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_numeric_thread_key] = "1"

from pathlib import Path
import platform
import shutil
import subprocess
import sys
import uuid
import time

STAGES = ("prepare", "build-windows", "qc", "max-gamma", "gps-mmcp", "hsvm-order", "hsvm", "collect")
SCRIPT = Path(__file__).resolve()


def require_compute_node():
    if platform.node().lower().startswith(("cli-", "login")):
        raise RuntimeError("staged scientific execution requires a compute node; use a reviewed compute allocation")


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def checked_hash(path, checks=None):
    if checks is None:
        return sha256(path)
    key = str(Path(path).resolve())
    if key not in checks["hashes"]:
        checks["hashes"][key] = sha256(path)
    return checks["hashes"][key]


def artifact(path, checks=None):
    path = Path(path).resolve()
    if not path.is_file():
        raise ValueError("required artifact is missing: " + str(path))
    return {"path": str(path), "sha256": checked_hash(path, checks), "bytes": path.stat().st_size}


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp-" + uuid.uuid4().hex)
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)
    return path


def publish_manifest(path, payload):
    records = payload.get("artifacts", [])
    if not records:
        raise ValueError("required stage artifacts are missing")
    for record in records:
        if not Path(record["path"]).is_file() or sha256(record["path"]) != record["sha256"]:
            raise ValueError("required stage artifact missing or hash changed: " + record["path"])
    for upstream in payload.get("upstream", []):
        verify_manifest(upstream["path"])
        if sha256(upstream["path"]) != upstream["sha256"]:
            raise ValueError("upstream manifest hash changed")
    return write_json(path, payload)


def verify_manifest(path, _seen=None, _checks=None):
    path = Path(path).resolve()
    if _checks is not None and str(path) in _checks["manifests"]:
        return _checks["manifests"][str(path)]
    seen = set() if _seen is None else _seen
    if path in seen:
        raise ValueError("cyclic upstream manifests")
    seen.add(path)
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        if not data.get("artifacts"):
            raise ValueError("manifest has no concrete artifacts: " + str(path))
        for record in data["artifacts"] + data.get("upstream", []):
            if not Path(record["path"]).is_file() or checked_hash(record["path"], _checks) != record["sha256"]:
                raise ValueError("artifact hash missing/changed: " + record["path"])
        for record in data.get("upstream", []):
            verify_manifest(record["path"], seen, _checks)
        run = data.get("run", {})
        if all(key in run for key in ("source_hashes", "settings_inputs", "input_identity")):
            verify_run_sources(run, _checks)
        if _checks is not None:
            _checks["manifests"][str(path)] = data
        return data
    finally:
        seen.remove(path)


def scientific_fingerprint(value):
    """CPU quotas change scheduling, never scientific task identity."""
    def clean(item):
        if isinstance(item, dict):
            return {key: clean(val) for key, val in item.items()
                    if key not in ("processors", "threads", "cpus", "total_cpus", "controller_cpus", "environment")}
        if isinstance(item, list):
            return [clean(val) for val in item]
        return item
    return hashlib.sha256(json.dumps(clean(value), sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def plan_batches(chrom_superregions, batch_cpus, batch_size):
    """Split each chromosome's ordered superregions into bounded batches.

    Purely data driven: the chromosome set and every chromosome's length come
    from the supplied mapping, so this holds for any genome.
    """
    cpus = int(batch_cpus)
    size = int(batch_size)
    if size < 1:
        raise ValueError("batch_size must be positive")
    if cpus < 1:
        raise ValueError("batch_cpus must be positive")
    batches = []
    for chrom, names in chrom_superregions.items():
        for index in range(0, len(names), size):
            chunk = names[index:index + size]
            batches.append({"id": "%s-%04d" % (chrom, index // size), "chrom": chrom,
                            "superregions": chunk, "cpus": min(cpus, len(chunk))})
    return batches


def validate_plan(run):
    chroms = run["chrom_order"]
    if len(chroms) != len(set(chroms)):
        raise ValueError("duplicate chromosomes")
    regions = run["superregions"]
    by_id = {item["id"]: item for item in regions}
    if len(by_id) != len(regions) or any(item["chrom"] not in chroms for item in regions):
        raise ValueError("invalid superregion identity/chromosome")
    assigned = []
    batch_ids = []
    for batch in run["batches"]:
        batch_ids.append(batch["id"])
        if batch["chrom"] not in chroms or int(batch["cpus"]) < 1:
            raise ValueError("invalid batch chromosome/CPU")
        for name in batch["superregions"]:
            if name not in by_id or by_id[name]["chrom"] != batch["chrom"]:
                raise ValueError("batch crosses chromosomes or references unknown superregion")
            assigned.append(name)
    if len(batch_ids) != len(set(batch_ids)):
        raise ValueError("duplicate batch IDs")
    if sorted(assigned) != sorted(by_id):
        raise ValueError("superregions must be assigned exactly once")
    # A too-small batch_size truncates a chromosome's superregion list, which is
    # only visible by grouping the batches: one chromosome must be one batch.
    grouped = {}
    for batch in run["batches"]:
        grouped.setdefault(batch["chrom"], []).append(batch)
    for chrom, batches in grouped.items():
        if len(batches) > 1:
            # The exactly-once check above already proved these batches partition
            # this chromosome, so their combined length is the batch_size needed.
            needed = sum(len(batch["superregions"]) for batch in batches)
            raise ValueError("chromosome %s was split into %d batches (%s); each chromosome must form "
                             "exactly one batch, which requires batch_size >= %d"
                             % (chrom, len(batches), ", ".join(batch["id"] for batch in batches), needed))
    for name in chroms + list(by_id) + batch_ids:
        if not name or Path(name).name != name or name in (".", ".."):
            raise ValueError("unsafe task identifier: " + str(name))


def validate_build_items(items, run, records):
    known = {item["id"]: item for item in run["superregions"]}
    paths = {record["path"] for record in records}
    for item in items:
        if item["id"] not in known or item["chrom"] != known[item["id"]]["chrom"]:
            raise ValueError("unknown built window group")
        if item["status"] == "empty":
            if known[item["id"]]["windows"]:
                raise ValueError("nonempty planned window group marked empty")
            continue
        if item["status"] != "built":
            raise ValueError("unknown window build status")
        prefix = item["id"] + "_" + run["sample"] + "_" + run["tags"][0]
        for field, suffix in (("bed", "final.bed"), ("counts", "finalpvalues.counts")):
            path = item.get(field)
            if not path or path not in paths or Path(path).name != prefix + suffix:
                raise ValueError("missing required paired window artifact")
            artifact(path)


def stage_directory(run, stage, chrom=None, batch_id=None):
    root = Path(run["run_root"]).resolve()
    suffix = {"prepare": "prepare", "build-windows": "build", "qc": "qc", "max-gamma": "max-gamma",
              "gps-mmcp": "gps-mmcp", "hsvm-order": "hsvm-order", "hsvm": "hsvm", "collect": "collect"}[stage]
    path = root / suffix
    if stage in ("build-windows", "gps-mmcp"):
        path /= batch_id
    elif stage in ("qc", "max-gamma", "hsvm"):
        path /= chrom
    return path


def source_records(code_dir, checks=None, production=False):
    code = Path(code_dir).resolve()
    files = sorted(path for path in code.iterdir() if path.is_file() and path.suffix in (".py", ".txt"))
    if not files:
        raise ValueError("scientific source directory is empty")
    records = [artifact(path, checks) for path in files]
    wrappers = [SCRIPT, SCRIPT.parent / "tad_window_inputs.py", SCRIPT.parent / "run_3dnetmod.py", SCRIPT.parent / "tad_boundaries.py"]
    if production:
        wrappers += [SCRIPT.parent / name for name in ("prepare_tad_staged.py", "staged_backend/tad_from_mcool.py", "staged_backend/__init__.py",
                         "tad_config.py", "tad_d_config.py", "tad_errors.py")]
    else:
        wrappers.append(SCRIPT.parent / "benchmark_3dnetmod_staged.py")
    for path in wrappers:
        records.append(artifact(path, checks))
    return records


def verify_run_sources(run, checks=None):
    for record in run["source_hashes"] + run.get("reference_source_hashes", []) + run["settings_inputs"]:
        if not Path(record["path"]).is_file() or checked_hash(record["path"], checks) != record["sha256"]:
            raise ValueError("source/settings changed; rerun prepare: " + record["path"])
    path = Path(run["input_identity"]["path"])
    if run.get("purpose") == "production":
        from prepare_tad_staged import validate_production
        validate_production(run, checks, full_content=False)
        return
    stat = path.stat()
    if [stat.st_size, stat.st_mtime_ns] != run["input_identity"]["stat"]:
        raise ValueError("input changed; rerun prepare")


def upstream_paths(run, stage, chrom, batch):
    def path(name, chromosome=None, bid=None):
        return stage_directory(run, name, chromosome, bid) / "manifest.json"
    prep = path("prepare")
    builds = [path("build-windows", bid=item["id"]) for item in run["batches"]
              if chrom is None or item["chrom"] == chrom]
    if stage == "build-windows":
        return [prep]
    if stage == "qc":
        return [prep] + builds
    if stage == "max-gamma":
        return [prep, path("qc", chrom)] + builds
    if stage == "gps-mmcp":
        return [prep, path("build-windows", bid=batch), path("qc", chrom), path("max-gamma", chrom)]
    if stage == "hsvm-order":
        return [prep] + [path("gps-mmcp", bid=item["id"]) for item in run["batches"]]
    if stage == "hsvm":
        return [prep, path("hsvm-order"), path("qc", chrom), path("max-gamma", chrom)] + builds
    if stage == "collect":
        return [prep] + [path("hsvm", item) for item in run["chrom_order"]]
    return []


def worker_env(run, work):
    env = os.environ.copy()
    env.update(PY3_OUTDIR=str(work), PY3_RUNDIR=str(work), PY3_CODEDIR=str(Path(run["code_dir"]).resolve()),
               PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               NUMEXPR_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", MPLCONFIGDIR=str(work / ".matplotlib"), XDG_CACHE_HOME=str(work / ".cache"))
    env["PYTHONPATH"] = str(Path(run["code_dir"]).resolve()) + os.pathsep + str(SCRIPT.parent)
    return env


def launch_worker(spec, directory):
    directory = Path(directory).resolve()
    directory.mkdir(parents=True, exist_ok=False)
    spec_path = write_json(directory / "worker.json", spec)
    with (directory / "worker.log").open("w", encoding="utf-8") as log:
        subprocess.run([sys.executable, str(SCRIPT), "--worker-spec", str(spec_path)], cwd=directory,
                       env=worker_env(spec["run"], directory), stdout=log, stderr=subprocess.STDOUT, check=True)
    result_path = directory / "result.json"
    result = json.loads(result_path.read_text())
    return result


def map_workers(specs, work, threads):
    if not specs:
        return []
    if int(threads) < 1 or any(int(spec.get("threads", 1)) != 1 for spec in specs):
        raise ValueError("batch tasks require one scientific thread and a positive worker quota")
    tasks = [{"index": index, "spec": spec,
              "directory": str(Path(work).resolve() / ("task-%05d" % index))}
             for index, spec in enumerate(specs)]
    result = launch_worker({"kind": "task-batch", "run": specs[0]["run"],
                            "workers": min(int(threads), len(specs)), "tasks": tasks},
                           Path(work) / "batch-worker")
    ordered = sorted(result["results"], key=lambda item: item["index"])
    if [item["index"] for item in ordered] != list(range(len(specs))):
        raise ValueError("missing/duplicate batch task result")
    return [item["result"] for item in ordered]


def execute_task_chunk(tasks):
    """Execute complete original groups sequentially with process-local imports/cache."""
    results = []
    for task in tasks:
        spec, work = task["spec"], Path(task["directory"]).resolve()
        if int(spec.get("threads", 1)) != 1:
            raise ValueError("nested scientific parallelism is not permitted")
        verify_run_sources(spec["run"])
        work.mkdir(parents=True, exist_ok=False)
        write_json(work / "worker.json", spec)
        previous_cwd, previous_env = Path.cwd(), os.environ.copy()
        previous_path, previous_profile = list(sys.path), sys.getprofile()
        code = Path(spec["run"]["code_dir"]).resolve()
        bindings = []
        try:
            os.environ.update(worker_env(spec["run"], work))
            os.chdir(work)
            # `from outdir_helper import OUTDIR` copies the string into each
            # imported module. Rebind those copies before the next group.
            for module in list(sys.modules.values()):
                filename = getattr(module, "__file__", None)
                if filename and Path(filename).resolve().parent == code and hasattr(module, "OUTDIR"):
                    bindings.append((module, module.OUTDIR))
                    module.OUTDIR = str(work)
            with (work / "worker.log").open("w", encoding="utf-8") as log:
                with redirect_stdout(log), redirect_stderr(log):
                    result = scientific_worker(spec, work)
            write_json(work / "result.json", result)
            results.append({"index": task["index"], "result": result})
        finally:
            sys.setprofile(previous_profile)
            rebound = {id(module) for module, _ in bindings}
            for module in list(sys.modules.values()):
                filename = getattr(module, "__file__", None)
                if (id(module) not in rebound and filename and Path(filename).resolve().parent == code
                        and hasattr(module, "OUTDIR")):
                    module.OUTDIR = previous_env.get("PY3_OUTDIR", "output")
            for module, value in bindings:
                module.OUTDIR = value
            sys.path[:] = previous_path
            os.chdir(previous_cwd)
            os.environ.clear()
            os.environ.update(previous_env)
    return results


def batch_worker(spec):
    """One fork layer; preload immutable windows before workers write anything."""
    tasks = spec["tasks"]
    if not tasks:
        return {"results": []}
    workers = min(int(spec["workers"]), len(tasks))
    if workers < 1:
        raise ValueError("batch worker quota must be positive")
    run = spec["run"]
    if any(task["spec"]["run"] != run or task["spec"]["kind"] != tasks[0]["spec"]["kind"]
           or int(task["spec"].get("threads", 1)) != 1 for task in tasks):
        raise ValueError("a worker batch requires matching run/stage and serial tasks")
    verify_run_sources(run)
    sys.path.insert(0, str(Path(run["code_dir"]).resolve()))
    if tasks[0]["spec"]["kind"] == "build-windows":
        chroms = {item["chrom"] for task in tasks for item in task["spec"]["items"]}
        if len(chroms) != 1:
            raise ValueError("window batch must contain one chromosome")
        from tad_window_inputs import _chromosome_input, _window_module
        _chromosome_input(run["input_uri"], next(iter(chroms)), run["signal"],
                          run.get("scale"), json.dumps(run["settings"], sort_keys=True))
        _window_module(str(Path(run["code_dir"]).resolve()))
    # Contiguous assignment preserves original order within each worker. The
    # chromosome cursors were computed from the entire original plan, not from
    # these scheduling chunks. Fork shares the input without pickling/copying.
    chunks = [tasks[index * len(tasks) // workers:(index + 1) * len(tasks) // workers]
              for index in range(workers)]
    with multiprocessing.get_context("fork").Pool(processes=workers) as pool:
        results = pool.map(execute_task_chunk, chunks)
    return {"results": [item for chunk in results for item in chunk]}


def copy_artifacts(records, work, prefixes):
    """Copy writable legacy inputs; never writable symlinks to upstream files."""
    copied = []
    for record in records:
        path = Path(record["path"])
        for prefix in prefixes:
            parts = path.parts
            prefix_parts = Path(prefix).parts
            matches = [index for index in range(len(parts)) if tuple(parts[index:index + len(prefix_parts)]) == prefix_parts]
            if not matches:
                continue
            relative = Path(*parts[matches[-1]:])
            target = Path(work) / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.exists() and sha256(target) != record["sha256"]:
                raise ValueError("conflicting upstream filenames: " + str(relative))
            shutil.copyfile(path, target)
            copied.append(target)
            break
    return copied


def task_inputs(records, run, superregion):
    """Only the selected group's paired inputs, plus chromosome QC products."""
    prefix = superregion + "_" + run["sample"] + "_" + run["tags"][0]
    return [record for record in records if "input" not in Path(record["path"]).parts or
            Path(record["path"]).name in (prefix + "final.bed", prefix + "finalpvalues.counts")]


def products(work):
    result = []
    for prefix in ("input", "GPS", "MMCP", "HSVM", "FINAL_DOMAIN_CALLS"):
        directory = Path(work) / prefix
        if directory.exists():
            result.extend(artifact(path) for path in sorted(directory.rglob("*")) if path.is_file())
    return result


def prepare_run(raw, work):
    run = dict(raw)
    production = run.get("purpose") == "production"
    required = ["input_uri", "sample", "signal", "resolution", "settings", "settings_path", "tags", "code_dir", "run_root"]
    if not production:
        required.append("reference_code_dir")
    for key in required:
        if key not in run:
            raise ValueError("missing input manifest field: " + key)
    if len(run["tags"]) != 4 or run["signal"] not in ("raw", "balanced") or int(run["resolution"]) < 1:
        raise ValueError("invalid tags/signal/resolution")
    if any(not name or Path(name).name != name for name in [run["sample"], *run["tags"]]):
        raise ValueError("unsafe sample/tag filename component")
    input_path = Path(run["input_uri"].split("::", 1)[0]).resolve()
    stat = input_path.stat()
    run["input_identity"] = {"path": str(input_path), "stat": [stat.st_size, stat.st_mtime_ns]}
    if production:
        from prepare_tad_staged import validate_production
        identity = validate_production(run)
        run["input_identity"] = identity
        run["input_hashes"] = [dict(path=identity["path"], sha256=identity["sha256"], bytes=stat.st_size)]
    else:
        run["input_hashes"] = [artifact(input_path)]
    if run.get("source_hashes"):
        run["source_provenance"] = run["source_hashes"]
    run["source_hashes"] = source_records(run["code_dir"], production=production)
    if not production:
        run["reference_source_hashes"] = source_records(run["reference_code_dir"])
    run["settings_inputs"] = [artifact(run["settings_path"])] + (run.get("settings_inputs", []) if production else [])
    if production:
        run["settings_inputs"] += run["producer_inputs"]
        if run["signal"] == "balanced":
            run["settings_inputs"] += [run["scale_artifact"], run["scale_receipt"]]
    settings = run["settings"]
    from read_settings import read_settings
    from create_tags import create_tags
    if read_settings(run["settings_path"]) != settings or list(create_tags(run["settings_path"]))[:4] != run["tags"]:
        raise ValueError("settings/tags differ from supplied settings snapshot")
    samples = sorted(value for key, value in settings.items() if key.startswith("sample_"))
    if samples != [run["sample"]]:
        raise ValueError("one manifest must represent exactly one sample")
    seed = Path(settings.get("seed_file", "gen_louvain_100_seeds.txt"))
    if not seed.is_absolute():
        seed = Path(run["code_dir"]) / seed
    seed_record = artifact(seed)
    run["seed_file_hash"] = seed_record["sha256"]
    if seed_record["path"] not in [item["path"] for item in run["source_hashes"]]:
        run["settings_inputs"].append(seed_record)
    for key in ("badregionfile",):
        value = settings.get(key)
        if value and value != "None":
            if production:
                from prepare_tad_staged import bound_bad_region
                run["settings_inputs"].append(bound_bad_region(run))
            else:
                path = Path(value)
                if not path.is_absolute():
                    path = Path(run["code_dir"]) / path
                run["settings_inputs"].append(artifact(path))
    import cooler
    clr = cooler.Cooler(run["input_uri"])
    lengths = {str(name): int(value) for name, value in clr.chromsizes.items()}
    if production:
        from prepare_tad_staged import chromosome_selection
        exclusions = settings.get("excluded_chromosomes", "").split(",")
        chroms = chromosome_selection(lengths, exclusions, run.get("regions"))
        if run.get("chrom_order") is not None and run["chrom_order"] != chroms:
            raise ValueError("production chromosome order differs from source order minus exclusions")
        run["chrom_order"] = chroms
    else:
        run["chrom_order"] = run.get("chrom_order") or list(lengths)
    if any(chrom not in lengths for chrom in run["chrom_order"]):
        raise ValueError("requested chromosome absent from input")
    run["chrom_sizes"] = {chrom: lengths[chrom] for chrom in run["chrom_order"]}
    run.setdefault("regions", [[chrom, 0, lengths[chrom]] for chrom in run["chrom_order"]])
    from tad_window_inputs import plan_windows
    actual = [item for chrom in run["chrom_order"] for item in plan_windows(chrom, int(clr.extent(chrom)[1] - clr.extent(chrom)[0]), settings)]
    if run.get("superregions") and run["superregions"] != actual:
        raise ValueError("supplied window plan differs from original plan")
    run["superregions"] = actual
    if not run.get("batches"):
        cpus = int(run.get("batch_cpus", 4))
        size = int(run.get("batch_size", cpus))
        run["batches"] = plan_batches(
            {chrom: [item["id"] for item in actual if item["chrom"] == chrom] for chrom in run["chrom_order"]},
            cpus, size)
    validate_plan(run)
    from importlib.metadata import PackageNotFoundError, version
    packages = {}
    for name in ("numpy", "scipy", "cooler", "snakemake"):
        try:
            packages[name] = version(name)
        except PackageNotFoundError:
            packages[name] = "not-installed"
    run["environment"] = {"python": sys.version, "executable": sys.executable, "packages": packages,
                          "architecture": platform.machine(), "platform": platform.platform(),
                          "numeric_threads": {key: os.environ.get(key) for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")}}
    run["schema_version"] = 1
    return run


def install_validation_trace(work, run, task):
    """Use the same read-only profiler for reference and staged validation."""
    if run.get("validation_trace", run.get("validation", False)):
        from benchmark_3dnetmod_staged import install_scientific_trace
        install_scientific_trace(Path(work) / "science-trace")


def scientific_worker(spec, work):
    run = spec["run"]
    kind = spec["kind"]
    settings = dict(spec.get("settings", run["settings"]))
    settings["processors"] = str(spec.get("threads", 1))
    if kind in ("qc", "max-gamma", "gamma-candidate", "gps-mmcp"):
        # The original GPS/MMCP driver normalizes scale after creating tags.
        settings["scale"] = settings["scale"].strip("'").strip('"')
    tags = run["tags"]
    if run.get("purpose") == "production":
        from prepare_tad_staged import bound_bad_region
        record = bound_bad_region(run)
        if record is not None:
            if settings.get("badregionfile") not in (run["settings"]["badregionfile"], record["path"]):
                raise ValueError("effective bad-region setting differs from the declared binding")
            settings["badregionfile"] = record["path"]
    sample = run["sample"]
    chrom = spec.get("chrom")
    sys.path.insert(0, str(Path(run["code_dir"]).resolve()))
    install_validation_trace(work, run, spec)
    if kind == "prepare":
        prepared = prepare_run(run, work)
        path = write_json(work / "run.json", prepared)
        return {"run": prepared, "artifacts": [artifact(path)]}
    if kind == "build-windows":
        from tad_window_inputs import build_superregion
        items = []
        for item in spec["items"]:
            items.append(build_superregion(item, run, work))
        return {"items": items, "artifacts": products(work)}
    if kind == "qc":
        copy_artifacts(spec["inputs"], work, ["input"])
        from find_bad_regions import find_bad_regions
        ids = spec["region_ids"]
        before = dict(settings)
        bad = find_bad_regions(settings, [sample], tags[0], tags[1], ids, chrom) if ids else []
        if not ids:
            target = work / "GPS/bad_region_removal"
            target.mkdir(parents=True, exist_ok=True)
            for prefix in ("good_regions_", "bad_regions_", "bad_region_genomic_coords_", "good_region_genomic_coords_"):
                (target / (prefix + sample + "_" + tags[1] + "_" + chrom + ".txt")).write_text("")
        for prefix in ("good_regions_", "bad_regions_", "bad_region_genomic_coords_", "good_region_genomic_coords_"):
            artifact(work / "GPS/bad_region_removal" / (prefix + sample + "_" + tags[1] + "_" + chrom + ".txt"))
        settings_record = write_json(work / "effective-settings.json", {"before": before, "after": settings})
        return {"settings": settings, "bad_regions": bad, "region_ids": ids,
                "artifacts": products(work) + [artifact(settings_record)]}
    if kind == "gamma-candidate":
        copy_artifacts(spec["inputs"], work, ["input", "GPS/bad_region_removal", "GPS/chaos_regions"])
        (work / "GPS/gamma_dynamic_range").mkdir(parents=True, exist_ok=True)
        from determine_max_gamma_per_region import determine_max_gamma_per_region
        element = list(spec["element"])
        element[0] = settings
        result = determine_max_gamma_per_region(tuple(element))
        return {"gamma": result, "artifacts": products(work)}
    if kind == "max-gamma":
        copy_artifacts(spec["inputs"], work, ["input", "GPS/bad_region_removal", "GPS/chaos_regions"])
        from find_max_gamma import find_max_gamma
        def candidates(elements):
            tasks = [{"kind": "gamma-candidate", "run": run, "settings": settings, "threads": 1,
                      "chrom": chrom, "element": element,
                      "inputs": task_inputs(spec["inputs"], run, element[1])} for element in elements]
            results = map_workers(tasks, work / "candidates", min(int(spec["threads"]), 5))
            for result in results:
                copy_artifacts(result["artifacts"], work, ["GPS/gamma_dynamic_range", "GPS/random_networks"])
            return [item["gamma"] for item in results]
        result = find_max_gamma(settings, tags[1], tags[0], [sample], chrom, candidate_mapper=candidates)
        gamma = None if result is None else {key: [float(x) for x in value] for key, value in result.items()}
        return {"max_gamma": gamma, "status": "no-good-regions" if gamma is None else "computed",
                "artifacts": products(work)}
    if kind == "gps-mmcp":
        copy_artifacts(spec["inputs"], work, ["input", "GPS/bad_region_removal", "GPS/chaos_regions"])
        # Drivers used to precreate these directories before calling collective.
        for directory in ("GPS/gamma_dynamic_range", "GPS/random_networks", "GPS/scatterplots",
                          "MMCP/communities_across_numpart", "MMCP/variance_barplots", "MMCP/unique_communities/results_files",
                          "MMCP/consensus_filtered_files", "MMCP/communities_pre_filters"):
            (work / directory).mkdir(parents=True, exist_ok=True)
        if spec.get("skip"):
            return {"item": spec["item"], "status": spec["skip"], "artifacts": products(work), "communities": []}
        import modularity_maximization_consensus_partition as mmcp
        original_trash = mmcp.trash_community_removal
        observed = {}
        def observe_trash(*args, **kwargs):
            value = original_trash(*args, **kwargs)
            observed["continuation"] = value
            return value
        mmcp.trash_community_removal = observe_trash
        try:
            from ThreeDNetMod_GPS_MMCP_per_chr import collective
            collective((spec["item"]["id"], settings, sample, tags[1], tags[2], tags[0], spec["max_gamma"], chrom))
        finally:
            mmcp.trash_community_removal = original_trash
        expected = work / "MMCP/unique_communities/results_files" / ("Communities_" + spec["item"]["id"] + sample + "_" + tags[2] + ".txt")
        if not expected.is_file():
            # MMCP intentionally emits no community file when every region is bad.
            from counts_to_array import counts_to_array
            from load_bad_regions import load_bad_regions
            name = spec["item"]["id"] + "_" + sample + "_" + tags[0]
            arrays, _ = counts_to_array(str(work / "input" / (name + "finalpvalues.counts")), str(work / "input" / (name + "final.bed")))
            bad = load_bad_regions(settings, tags[1], chrom)
            remaining = [region for region in arrays if (region, spec["item"]["id"]) not in [tuple(value) for value in bad]]
            if remaining and observed.get("continuation") != -1 and not (
                    "single_region" in settings and settings["single_region"] not in remaining):
                raise ValueError("collective omitted expected community artifact for nonempty good regions")
            reason = "no-variances" if observed.get("continuation") == -1 else "all-regions-bad"
            return {"item": spec["item"], "status": reason, "communities": [], "artifacts": products(work)}
        return {"item": spec["item"], "status": "computed", "communities": [str(expected)], "artifacts": products(work)}
    if kind == "hsvm-order":
        driver = importlib.import_module("3DNetMod_HSVM")
        files = [item["path"] for item in spec["communities"]]
        # Sort by legacy basename: isolated parent directories are incidental.
        ordered_names = driver.ordered_community_files([Path(path).name for path in files],
                            lambda name: len(driver.np.genfromtxt(next(path for path in files if Path(path).name == name))))
        lookup = {Path(item["path"]).name: item for item in spec["communities"]}
        if len(lookup) != len(files):
            raise ValueError("duplicate scientific community filename")
        ordered = [lookup[name] for name in ordered_names]
        path = write_json(work / "community-order.json", {"files": ordered})
        return {"community_order": ordered, "artifacts": [artifact(path)]}
    if kind == "hsvm":
        copy_artifacts(spec["inputs"], work, ["input", "GPS/chaos_regions"])
        from load_community_dict import load_community_dict
        from hierarchical_spatial_variance_minimization import HSVM
        master = {}
        for record in spec["communities"]:
            item = load_community_dict(record["path"])
            if item:
                master[record["superregion"]] = item
        # The original driver creates the chromosome entry before loading
        # each file. Present header-only files therefore still run HSVM({}).
        has_files = bool(spec["communities"])
        if has_files:
            HSVM(settings, master, sample, tags[3], tags[0], chrom)
            merged = work / "HSVM/variance_thresholded_communities/merged" / ("Merged_Communities_" + chrom + sample + "_" + tags[3] + ".txt")
            artifact(merged)
            if settings["chaosfilter"] == "True":
                from remove_chaos_communities import remove_chaos_communities
                chaos = [str(path) for path in sorted((work / "GPS/chaos_regions").glob("*.txt"))]
                remove_chaos_communities(settings, tags[1], tags[3], community_files=[str(merged)], chaos_inputs=chaos)
            if settings.get("final_consistent_domains") == "True":
                from write_consistent_communities import write_consistent_communities
                write_consistent_communities(settings, tags[0], tags[3])
        # Legacy empty candidate chromosomes produce no calls. An explicit empty
        # master artifact lets collect distinguish that case from a failed job.
        finals = list((work / "FINAL_DOMAIN_CALLS").glob("*_master_consistent_domains.txt"))
        if not finals:
            if has_files and settings.get("final_consistent_domains") == "True":
                raise ValueError("HSVM failed to produce required master domain file")
            final = work / "FINAL_DOMAIN_CALLS" / (sample + "_" + chrom + "_empty_master_consistent_domains.txt")
            final.parent.mkdir(parents=True, exist_ok=True)
            final.write_text("")
            finals = [final]
        return {"status": "computed" if has_files else "no-candidates", "master_files": [str(path) for path in finals], "artifacts": products(work)}
    if kind == "collect":
        # Chromosome jobs each retain the legacy genomewide master basename.
        # Rename only the collected copies to avoid overwriting other chromosomes.
        target = work / "FINAL_DOMAIN_CALLS"
        target.mkdir(parents=True, exist_ok=True)
        for index, record in enumerate(spec["masters"]):
            shutil.copyfile(record["path"], target / ("%05d_master_consistent_domains.txt" % index))
        from run_3dnetmod import collect_final_calls
        bed, bedpe = work / "tads.bed", work / "tads.bedpe"
        collect_final_calls(work, bed, bedpe, run["chrom_sizes"], sample=sample, signal=run["signal"], resolution=int(run["resolution"]))
        from tad_boundaries import read_tads, boundaries_from_tads, merge_intervals, write_resolution_boundaries
        rows = read_tads(bed, sample=sample, signal=run["signal"], resolution=int(run["resolution"]))
        boundaries = boundaries_from_tads(rows, run["chrom_sizes"], int(run["resolution"]), sample=sample, signal=run["signal"])
        boundary_path = work / "boundaries.bed"
        order = {name: index for index, name in enumerate(run["chrom_order"])}
        write_resolution_boundaries(boundary_path, merge_intervals(boundaries, order), int(run["resolution"]))
        return {"bed": str(bed), "bedpe": str(bedpe), "boundaries": str(boundary_path),
                "artifacts": products(work) + [artifact(path) for path in (bed, bedpe, boundary_path)]}
    raise ValueError("unknown worker stage: " + kind)


def prepare_dependencies(run):
    """Small declared settings/seed/source inputs; no scientific input reads."""
    paths = [Path(run["settings_path"])]
    settings = run["settings"]
    for key, default in (("seed_file", "gen_louvain_100_seeds.txt"), ("badregionfile", None)):
        value = settings.get(key, default)
        if value and value != "None":
            if key == "badregionfile" and run.get("purpose") == "production":
                from prepare_tad_staged import bound_bad_region
                paths.append(Path(bound_bad_region(run)["path"]))
            else:
                path = Path(value)
                paths.append(path if path.is_absolute() else Path(run["code_dir"]) / path)
    directories = [run["code_dir"]]
    if run.get("purpose") != "production":
        directories.append(run["reference_code_dir"])
    for directory in directories:
        paths.extend(path for path in Path(directory).iterdir() if path.is_file() and path.suffix in (".py", ".txt"))
    paths.extend([SCRIPT, SCRIPT.parent / "tad_window_inputs.py", SCRIPT.parent / "run_3dnetmod.py", SCRIPT.parent / "tad_boundaries.py"])
    if run.get("purpose") != "production":
        paths.append(SCRIPT.parent / "benchmark_3dnetmod_staged.py")
    if run.get("purpose") == "production":
        paths.extend(Path(item["path"]) for item in run["producer_inputs"] + run["settings_inputs"])
        if run["signal"] == "balanced":
            paths.extend(Path(run[key]["path"]) for key in ("scale_artifact", "scale_receipt"))
    return sorted({str(path.resolve()) for path in paths})


def stage_fingerprint(run, stage, chrom, batch_id, data, checks=None):
    value = {"stage": stage, "chrom": chrom, "batch": batch_id, "run": run,
             "upstream": [{"fingerprint": item["fingerprint"], "artifacts": item["artifacts"]} for item in data]}
    if stage == "prepare":
        stat = Path(run["input_uri"].split("::", 1)[0]).stat()
        value["input_stat"] = [stat.st_size, stat.st_mtime_ns]
        production = run.get("purpose") == "production"
        value["sources"] = source_records(run["code_dir"], checks, production=production)
        if production:
            from prepare_tad_staged import validate_production
            value["input_content"] = validate_production(run, checks)
        else:
            value["reference_sources"] = source_records(run["reference_code_dir"], checks)
        value["settings_file"] = artifact(run["settings_path"], checks)
        value["settings_dependencies"] = [artifact(path, checks) for path in prepare_dependencies(run)]
    return scientific_fingerprint(value)


def plan_resume(manifest: Path, run_root: Path) -> dict:
    """Compute-only, read-only recovery check; force concrete producers once."""
    require_compute_node()
    started = time.monotonic()
    manifest, root = Path(manifest).resolve(), Path(run_root).resolve()
    raw = json.loads(manifest.read_text(encoding="utf-8"))
    if Path(raw["run_root"]).resolve() != root:
        raise ValueError("manifest.run_root must match recovery root")
    raw["run_root"] = str(root)
    if "legacy" in root.parts:
        raise ValueError("recovery root must not be a legacy path")
    checks = {"hashes": {}, "manifests": {}}
    if raw.get("purpose") == "production":
        from prepare_tad_staged import validate_production
        validate_production(raw, checks)
    dependencies = prepare_dependencies(raw)
    identity_paths = [str(manifest), *dependencies, raw["input_uri"].split("::", 1)[0]]
    identity = []
    for name in dict.fromkeys(identity_paths):
        path = Path(name).resolve()
        stat = path.stat()
        item = {"path": str(path), "stat": [stat.st_size, stat.st_mtime_ns]}
        if raw.get("purpose") == "production" or str(path) != str(Path(raw["input_uri"].split("::", 1)[0]).resolve()):
            item["sha256"] = checked_hash(path, checks)
        identity.append(item)
    targets, reasons, invalid = [], [], set()
    prep = root / "prepare/manifest.json"
    run = None
    try:
        data = verify_manifest(prep, _checks=checks)
        if data["fingerprint"] != stage_fingerprint(raw, "prepare", None, None, [], checks):
            raise ValueError("prepare scientific input/parameter/source identity changed")
        run = data["run"]
        validate_plan(run)
    except (OSError, ValueError, KeyError, TypeError) as error:
        run = None
        targets.append(str(prep))
        reasons.append({"target": str(prep), "stage": "prepare", "reason": str(error)})
    if run is not None:
        tasks = [("build-windows", item["chrom"], item["id"]) for item in run["batches"]]
        tasks += [(stage, chrom, None) for stage in ("qc", "max-gamma") for chrom in run["chrom_order"]]
        tasks += [("gps-mmcp", item["chrom"], item["id"]) for item in run["batches"]]
        tasks += [("hsvm-order", None, None)] + [("hsvm", chrom, None) for chrom in run["chrom_order"]] + [("collect", None, None)]
        for stage, chrom, batch in tasks:
            path = stage_directory(run, stage, chrom, batch) / "manifest.json"
            upstream = upstream_paths(run, stage, chrom, batch)
            if any(str(parent) in invalid for parent in upstream):
                invalid.add(str(path))
                continue  # DAG propagation handles descendants of bad producers.
            try:
                data = verify_manifest(path, _checks=checks)
                expected = stage_fingerprint(run, stage, chrom, batch,
                    [verify_manifest(parent, _checks=checks) for parent in upstream], checks)
                if data.get("fingerprint") != expected:
                    raise ValueError("scientific task identity changed")
                if stage == "collect":
                    for field, leaf in (("bed", "tads.bed"), ("bedpe", "tads.bedpe"), ("boundaries", "boundaries.bed")):
                        if Path(data["result"][field]).resolve() != root / "collect" / leaf:
                            raise ValueError("stable final artifact absent from prior manifest")
            except (OSError, ValueError, KeyError, TypeError) as error:
                invalid.add(str(path))
                targets.append(str(path))
                reasons.append({"target": str(path), "stage": stage, "reason": str(error)})
    return {"schema_version": 1, "manifest": str(manifest), "run_root": str(root),
            "force_targets": targets, "reasons": reasons, "identity": identity,
            "nonce": uuid.uuid4().hex, "preflight_seconds": time.monotonic() - started}


def run_stage(stage, manifest, output_dir, threads, chrom=None, batch_id=None):
    if stage not in STAGES or int(threads) < 1:
        raise ValueError("unknown stage or nonpositive threads")
    require_compute_node()
    manifest = Path(manifest).resolve()
    run = json.loads(manifest.read_text(encoding="utf-8"))
    if "run" in run:
        run = run["run"]
    run["run_root"] = str(Path(run["run_root"]).resolve())
    batch = None
    if stage != "prepare":
        validate_plan(run)
        if chrom is not None and chrom not in run["chrom_order"]:
            raise ValueError("unknown chromosome")
        if stage in ("build-windows", "gps-mmcp"):
            batch = next((item for item in run["batches"] if item["id"] == batch_id), None)
            if batch is None or (chrom is not None and batch["chrom"] != chrom):
                raise ValueError("unknown batch or inconsistent chromosome")
            chrom = batch["chrom"]
        if stage in ("qc", "max-gamma", "hsvm") and chrom is None:
            raise ValueError("chromosome is required")
    output_dir = Path(output_dir).resolve()
    expected = stage_directory(run, stage, chrom, batch_id)
    if output_dir != expected:
        raise ValueError("output directory differs from canonical task path: " + str(expected))
    # Containment is established by the canonical task path above and by
    # `safe_output`; the account-migration prefix guard rejected every legal
    # path once this checkout moved under that same prefix.
    for path in (output_dir, Path(run["run_root"])):
        if "legacy" in path.parts:
            raise ValueError("output must not be a legacy path")
    output_dir.mkdir(parents=True, exist_ok=True)
    success = output_dir / "manifest.json"
    try:
        if stage != "prepare":
            verify_run_sources(run)
        upstream = upstream_paths(run, stage, chrom, batch_id) if stage != "prepare" else []
        data = [verify_manifest(path) for path in upstream]
        upstream_records = [artifact(path) for path in upstream]
        fingerprint = stage_fingerprint(run, stage, chrom, batch_id, data)
    except Exception:
        # Only this validated canonical task marker is invalidated. Immutable
        # attempts and upstream evidence remain available for diagnosis.
        success.unlink(missing_ok=True)
        raise
    if success.exists():
        try:
            previous = verify_manifest(success)
            if stage == "prepare":
                validate_plan(previous["run"])
            if previous.get("fingerprint") == fingerprint:
                if stage == "collect" and run.get("purpose") != "production" and os.environ.get("TAD_BENCHMARK_TIMING") != "1":
                    from benchmark_3dnetmod_staged import publish_scientific_inventory
                    publish_scientific_inventory(Path(run["run_root"]), run)
                return success
        except (ValueError, FileNotFoundError, json.JSONDecodeError, KeyError, TypeError):
            pass
        # A stale success must not survive a subsequent failed attempt.
        success.unlink()
    work = output_dir / "attempts" / (fingerprint[:16] + "-" + uuid.uuid4().hex[:12])
    spec = {"kind": stage, "run": run, "chrom": chrom, "threads": int(threads)}
    all_records = [record for item in data for record in item["artifacts"]]
    lookup = {item["stage"]: item for item in data if item["stage"] != "build-windows"}
    if stage in ("qc", "max-gamma", "hsvm"):
        build_items = [item for item in data if item["stage"] == "build-windows"]
        region_data = [region for item in build_items for region in item["result"]["items"]]
        validate_build_items(region_data, run, all_records)
        expected_ids = {item["id"] for item in run["superregions"] if item["chrom"] == chrom}
        if {item["id"] for item in region_data} != expected_ids or len(region_data) != len(expected_ids):
            raise ValueError("missing/duplicate chromosome window group")
        spec["region_ids"] = sorted(item["id"] for item in region_data if item["status"] != "empty")
    spec["inputs"] = all_records
    if stage in ("max-gamma", "gps-mmcp"):
        spec["settings"] = lookup["qc"]["result"]["settings"]
    if stage == "build-windows":
        items = [item for item in run["superregions"] if item["id"] in batch["superregions"]]
        work.mkdir(parents=True)
        tasks = [dict(spec, items=[item], threads=1) for item in items]
        results = map_workers(tasks, work, threads)
        result = {"items": [item for result in results for item in result["items"]],
                  "artifacts": [record for result in results for record in result["artifacts"]]}
        validate_build_items(result["items"], run, result["artifacts"])
    elif stage == "gps-mmcp":
        gamma_result = lookup["max-gamma"]["result"]["max_gamma"]
        built = {item["id"]: item for item in lookup["build-windows"]["result"]["items"]} if "build-windows" in lookup else {
            item["id"]: item for stage_data in data if stage_data["stage"] == "build-windows" for item in stage_data["result"]["items"]}
        validate_build_items(list(built.values()), run, all_records)
        tasks = []
        for item in run["superregions"]:
            if item["id"] not in batch["superregions"]:
                continue
            if item["id"] not in built:
                raise ValueError("missing upstream batch group")
            task = dict(spec, item=item, threads=1, inputs=task_inputs(all_records, run, item["id"]))
            if built[item["id"]]["status"] == "empty":
                task["skip"] = "empty-window-group"
            elif gamma_result is None:
                task["skip"] = "no-good-regions"
            else:
                settings = spec["settings"]
                task["max_gamma"] = float(settings["max_gamma"]) if "max_gamma" in settings else (
                    float(settings["single_gamma"]) if "single_gamma" in settings else max(gamma_result[run["sample"]]))
            tasks.append(task)
        work.mkdir(parents=True)
        results = map_workers(tasks, work, threads)
        result = {"items": results, "artifacts": [record for item in results for record in item["artifacts"]]}
    elif stage == "hsvm-order":
        communities = []
        for item in data:
            if item["stage"] != "gps-mmcp":
                continue
            for region in item["result"]["items"]:
                for path in region["communities"]:
                    communities.append(dict(artifact(path), chrom=region["item"]["chrom"], superregion=region["item"]["id"]))
        spec["communities"] = communities
        result = launch_worker(spec, work)
    elif stage == "hsvm":
        spec["communities"] = [item for item in lookup["hsvm-order"]["result"]["community_order"] if item["chrom"] == chrom]
        result = launch_worker(spec, work)
    elif stage == "collect":
        spec["masters"] = [artifact(path) for item in data if item["stage"] == "hsvm" for path in item["result"]["master_files"]]
        if len([item for item in data if item["stage"] == "hsvm"]) != len(run["chrom_order"]):
            raise ValueError("missing chromosome final manifest")
        result = launch_worker(spec, work)
    else:
        result = launch_worker(spec, work)
    if stage == "prepare":
        run = result["run"]
        # The stable checkpoint path contains the actual enriched manifest.
        stable_run = write_json(output_dir / "run.json", run)
        result["artifacts"].append(artifact(stable_run))
    if stage == "collect":
        # Publish each stable final file atomically; the completion marker is last.
        for field, leaf in (("bed", "tads.bed"), ("bedpe", "tads.bedpe"), ("boundaries", "boundaries.bed")):
            stable = output_dir / leaf
            temporary = stable.with_name(stable.name + ".tmp-" + uuid.uuid4().hex)
            shutil.copyfile(result[field], temporary)
            temporary.replace(stable)
            result[field] = str(stable)
            result["artifacts"].append(artifact(stable))
    state = write_json(work / "stage-result.json", result)
    records = result.get("artifacts", []) + [artifact(state)]
    # Trace artifacts are persisted even for legitimately empty calculations.
    records += [artifact(path) for path in sorted(work.rglob("*"))
                if path.is_file() and path.parent.name == "science-trace"]
    payload = {"schema_version": 1, "stage": stage, "chrom": chrom, "batch_id": batch_id,
               "fingerprint": fingerprint, "upstream": upstream_records, "artifacts": records,
               "result": result, "run": run, "threads": int(threads), "work_dir": str(work)}
    publish_manifest(success, payload)
    if stage == "collect" and run.get("purpose") != "production" and os.environ.get("TAD_BENCHMARK_TIMING") != "1":
        try:
            from benchmark_3dnetmod_staged import publish_scientific_inventory
            publish_scientific_inventory(Path(run["run_root"]), run)
        except Exception:
            success.unlink()
            raise
    return success


def cli(argv=None):
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--worker-spec", help="Internal isolated worker entry")
    parser.add_argument("--stage", choices=STAGES + ("resume-check",))
    parser.add_argument("--manifest")
    parser.add_argument("--output-dir")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--chrom")
    parser.add_argument("--batch-id")
    args = parser.parse_args(argv)
    if args.stage == "resume-check":
        if not args.manifest or not args.output_dir:
            parser.error("--stage resume-check requires --manifest and --output-dir")
        print(json.dumps(plan_resume(Path(args.manifest), Path(args.output_dir))))
        return 0
    if args.worker_spec:
        require_compute_node()
        spec_path = Path(args.worker_spec).resolve()
        spec = json.loads(spec_path.read_text())
        result = batch_worker(spec) if spec["kind"] == "task-batch" else scientific_worker(spec, spec_path.parent)
        write_json(spec_path.parent / "result.json", result)
        return 0
    if not args.stage or not args.manifest or not args.output_dir:
        parser.error("--stage, --manifest and --output-dir are required")
    path = run_stage(args.stage, Path(args.manifest), Path(args.output_dir), args.threads, args.chrom, args.batch_id)
    print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(cli())
