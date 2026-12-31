"""Compute-only production preflight, readonly legacy qualification and repair plan.

Current hashes establish current identity, never historic source identity or R/N
scientific acceptance. Missing/corrupt detached publication receipts are repaired
by the real publisher, not minted around existing unqualified public files.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import tad_staged_cluster as cluster
from tad_errors import TadError
from tad_staged_production import immutable, select_keys, require_lease


def merge_config(base, extra):
    for key, value in extra.items():
        if isinstance(value, dict) and isinstance(base.get(key), dict):
            merge_config(base[key], value)
        else:
            base[key] = value
    return base


def source_for(config):
    with Path(config["manifest"]).open() as handle:
        samples = [row["sample_id"] for row in csv.DictReader(handle, delimiter="\t")]
    if samples.count("H1394") != 1:
        raise ValueError("H1394 absent/duplicated in effective main sample manifest")
    manifest = cluster.REPO / "data/manifest_mcool.tsv"
    if not manifest.exists():
        manifest = Path(config["manifest"])
    with manifest.open() as handle:
        matches = [row for row in csv.DictReader(handle, delimiter="\t") if row["sample_id"] == "H1394"]
    if len(matches) != 1 or "::" in matches[0]["cool_uri"]:
        raise ValueError("H1394 must resolve uniquely to its original complete mcool")
    source = Path(matches[0]["cool_uri"]).resolve()
    if not source.is_file():
        raise ValueError("original full mcool unavailable")
    return source


def memory_estimate(columns, nnz, nbins):
    if not {"bin1_id", "bin2_id", "count"} <= set(columns) or any(value < 1 for value in columns.values()):
        raise ValueError("missing/unsupported numeric pixel columns")
    size = sum(columns.values())
    return int(1.2 * max(2 * size + 8, size + 49) * nnz + 2 * 1024**3 + nbins * 256)


def metadata(source, keys):
    """Only names, shapes, dtypes, attributes and bounded chromosome vectors.

    No bins/pixels/weights arrays are read; scientific full reduction is unchanged.
    """
    from run_3dnetmod_staged import require_compute_node
    require_compute_node()
    import h5py
    from prepare_tad_staged import source_stat
    before, records, chromosomes = source_stat(source), {}, None
    balanced = {int(key.split("/")[2][:-2]) * 1000 for key in keys if "/balanced/" in key}
    with h5py.File(source, "r") as handle:
        for resolution in sorted({int(key.split("/")[2][:-2]) * 1000 for key in keys}):
            group = handle[f"resolutions/{resolution}"]
            names = group["chroms/name"]
            if len(names) > 1024 or names.dtype.kind not in "OSU":
                raise ValueError("unsupported chromosome metadata layout")
            chroms = [value.decode() if isinstance(value, bytes) else str(value) for value in names[:]]
            if chromosomes is not None and chroms != chromosomes:
                raise ValueError("chromosome order differs across resolutions")
            chromosomes = chroms
            if resolution not in balanced:
                continue
            pixels, columns = group["pixels"], {}
            nnz = int(group.attrs["nnz"])
            for name in pixels:
                column = pixels[name]
                if not isinstance(column, h5py.Dataset) or column.shape != (nnz,) or column.dtype.kind not in "iufb":
                    raise ValueError("unsupported full-table pixel dataset: " + name)
                columns[name] = int(column.dtype.itemsize)
            if group["bins/weight"].shape != group["bins/start"].shape:
                raise ValueError("missing/misaligned original weights")
            estimated = memory_estimate(columns, nnz, len(group["bins/start"]))
            if estimated > 95 * 1024**3:
                raise ValueError("source-derived scale reservation exceeds ARM 19-core / 95 GiB quota")
            records[str(resolution)] = dict(columns=columns, nnz=nnz, nbins=len(group["bins/start"]),
                estimated_bytes=estimated, memory_limit_bytes=95 * 1024**3,
                model="1.2*max(2*S+8,S+49)*N + 2GiB + 256*nbins; not measured RSS")
    if source_stat(source) != before or not {"HC04_A06", "HC04_A07"} <= set(chromosomes):
        raise ValueError("source changed or complete A06/A07 unavailable")
    return chromosomes, records


def paths(config, root, key):
    sample, signal, label = key.split("/")
    out = cluster.owned_output(config["outdir"])
    prefix = f"{sample}.{label}.{signal}"
    return dict(bed=out / "tads" / (prefix + ".3dnetmod.bed"),
                bedpe=out / "tads" / (prefix + ".3dnetmod.bedpe"),
                boundary=out / "tad_boundaries" / (prefix + ".boundaries.bed"),
                ready=out / "tad_prepare" / (prefix + ".ready"), leaf=Path(root) / key)


def receipt_valid(path, outputs, inputs):
    from run_3dnetmod_staged import artifact, require_compute_node
    require_compute_node()
    try:
        value = cluster.read_json(path)
        return value == {"schema_version": 1, "outputs": [artifact(item) for item in outputs],
                         "inputs": [artifact(item) for item in inputs]}
    except (OSError, ValueError, KeyError, TypeError):
        return False


def qualification(config, config_path, source, identity, key, leaf, outputs, ready, nonce, directory):
    """Read the actual original settings; never invoke legacy preparation."""
    from run_3dnetmod_staged import require_compute_node
    require_compute_node()
    from prepare_tad_staged import settings_module, source_identity
    from tad_config import parse_tad_settings
    from tad_from_mcool import render_settings
    from tad_staged_config import STAGE_DIRS
    from tad_boundaries import read_tads, load_chrom_sizes, boundaries_from_tads
    if any((leaf / name).exists() for name in STAGE_DIRS):
        raise ValueError("staged history disqualifies legacy reuse")
    if any(not cluster.owned_output(path).is_file() for path in outputs) or not ready.is_file():
        raise ValueError("complete owned public outputs and original ready are required")
    pairs = [line.split("=", 1) for line in ready.read_text().splitlines() if line]
    if any(len(row) != 2 for row in pairs) or len({row[0] for row in pairs}) != len(pairs):
        raise ValueError("malformed original ready text")
    actual = dict(pairs)
    sample, signal, label = key.split("/")
    resolution = int(label[:-2]) * 1000
    if any(actual.get(k) != v for k, v in dict(sample=sample, signal=signal, mcool=str(source), resolution=str(resolution)).items()):
        raise ValueError("legacy ready identity does not match selected source/run")
    if int(actual["n_bins"]) <= 0 or int(actual["n_interactions"]) <= 0:
        raise ValueError("legacy preparation was empty")
    cfg = parse_tad_settings(config)
    settings = Path(actual["settings"]).resolve()
    expected_run = (Path(cfg.run_root) / sample / signal / label / "D").resolve()
    if Path(actual["run_dir"]).resolve() != expected_run or settings.parent != expected_run:
        raise ValueError("unknown legacy run/settings location")
    # Qualification reads the original legacy settings and their source paths.
    code = Path(config["tad"]["code_dir"]).resolve()
    read_settings = settings_module(code, "read_settings")
    expected_path = directory / "legacy-expected" / key / "settings.txt"
    render_settings(expected_path, sample=sample, resolution=resolution, d_config=cfg.d,
                    bad_region_bed=cfg.bad_region_bed, badregionfilter=cfg.badregionfilter,
                    excluded_chromosomes=cfg.excluded_chromosomes, processors=cfg.threads)
    actual_settings, expected_settings = read_settings(str(settings)), read_settings(str(expected_path))
    if actual_settings != expected_settings:
        raise ValueError("legacy settings differ from effective current settings")
    rows = read_tads(outputs[0], sample=sample, signal=signal, resolution=resolution)
    sizes = load_chrom_sizes(source, resolution)
    boundaries_from_tads(rows, sizes, resolution, sample=sample, signal=signal)
    if any(row[0] not in {"HC04_A06", "HC04_A07"} for row in rows):
        raise ValueError("legacy public output includes unselected chromosomes")
    # Original collector writes sorted BED and exact duplicated-coordinate BEDPE.
    order = {chrom: index for index, chrom in enumerate(sizes)}
    if rows != sorted(rows, key=lambda row: (order[row[0]], row[1], row[2])):
        raise ValueError("legacy domain order differs from collector")
    expected_bed = "".join(f"{chrom}\t{start}\t{end}\n" for chrom, start, end in rows)
    expected_bedpe = "".join(f"{chrom}\t{start}\t{end}\t{chrom}\t{start}\t{end}\n" for chrom, start, end in rows)
    if outputs[0].read_text() != expected_bed or outputs[1].read_text() != expected_bedpe:
        raise ValueError("legacy BED/BEDPE structure/correspondence mismatch")
    if int(actual["n_bins"]) != sum((length + resolution - 1) // resolution for length in sizes.values()):
        raise ValueError("legacy ready does not cover original whole-source bins")
    from run_3dnetmod import collect_final_calls
    final_files = sorted((expected_run / "FINAL_DOMAIN_CALLS").glob("*_master_consistent_domains.txt"))
    if not final_files:
        raise ValueError("legacy final domain evidence is absent; empty outputs alone cannot qualify")
    check_bed, check_bedpe = expected_path.parent / "collected.bed", expected_path.parent / "collected.bedpe"
    collect_final_calls(expected_run, check_bed, check_bedpe, sizes, sample=sample, signal=signal, resolution=resolution)
    if check_bed.read_bytes() != outputs[0].read_bytes() or check_bedpe.read_bytes() != outputs[1].read_bytes():
        raise ValueError("legacy public files differ from retained final domain evidence")
    dependencies = [*outputs, *final_files, ready, settings, config_path, code / actual_settings.get("seed_file", "gen_louvain_100_seeds.txt")]
    if cfg.bad_region_bed and str(cfg.bad_region_bed) != "None":
        bad = Path(cfg.bad_region_bed)
        dependencies.append(bad if bad.is_absolute() or bad.is_file() else code / bad)
    return dict(kind="legacy-reuse", nonce=nonce, run_key=key, effective_tad=json.loads(json.dumps(config["tad"])),
                mcool=str(source), outputs=list(map(str, outputs)), ready_flag=str(ready),
                identity=[identity, *[source_identity(path) for path in dependencies]],
                limitation="Current hashes cannot prove historic source/seed/code identity or staged R/N scientific equivalence; no scientific acceptance is claimed.")


def context(config, config_path, source_identity):
    from run_3dnetmod_staged import artifact
    return dict(effective_tad=json.loads(json.dumps(config["tad"])), config=artifact(config_path), source=source_identity,
                implementation=[artifact(cluster.REPO / name) for name in ("scripts/tad_staged_config.py", "scripts/tad_boundaries.py", "rules/tad.smk", "rules/tad_staged_main.smk")])


def boundary_matches(source, key, bed, boundary, work):
    from tad_boundaries import (load_chrom_sizes, read_tads, boundaries_from_tads, merge_intervals, write_resolution_boundaries)
    sample, signal, label = key.split("/")
    resolution = int(label[:-2]) * 1000
    sizes = load_chrom_sizes(source, resolution)
    intervals = boundaries_from_tads(read_tads(bed, sample=sample, signal=signal, resolution=resolution), sizes, resolution, sample=sample, signal=signal)
    expected = work / "boundary-check" / key / "expected.bed"
    write_resolution_boundaries(expected, merge_intervals(intervals, {name: i for i, name in enumerate(sizes)}), resolution)
    return boundary.is_file() and boundary.read_bytes() == expected.read_bytes()


def publication_plan(launch, config, prepared, current_context, *, verify=False):
    from tad_boundaries import load_chrom_sizes, read_resolution_boundaries, merge_intervals, write_multires_boundaries
    root, directory, source = Path(launch["root"]), Path(launch["directory"]), Path(prepared["source"])
    targets, force = [], []
    for key in launch["section"]["run_keys"]:
        p = paths(config, root, key)
        targets += [str(p[k]) for k in ("bed", "bedpe", "boundary")]
        reuse = key in prepared["reuse"]
        ctx_path = p["leaf"] / "public/controller-context.json"
        try:
            matched_context = cluster.read_json(ctx_path) == current_context
        except (OSError, ValueError):
            matched_context = False
        if not reuse and (not matched_context or not receipt_valid(p["leaf"] / "public/manifest.json", [p["bed"], p["bedpe"]], [p["leaf"] / "collect/manifest.json"])):
            force += [str(p["bed"]), str(p["bedpe"])]
        valid_boundary = receipt_valid(p["leaf"] / "public/boundaries.json", [p["boundary"]], [p["bed"]])
        # Legacy validation uses actual boundary semantics; it creates no staged receipt.
        if reuse:
            valid_boundary = boundary_matches(source, key, p["bed"], p["boundary"], directory)
        elif not matched_context:
            valid_boundary = False
        if not valid_boundary:
            force.append(str(p["boundary"]))
    resolutions = {str(value // 1000) + "kb" for value in config["tad"]["resolutions"]}
    for signal in ("raw", "balanced"):
        keys = [key for key in launch["section"]["run_keys"] if key.split("/")[1] == signal]
        if {key.split("/")[2] for key in keys} != resolutions:
            continue
        merged = cluster.owned_output(config["outdir"]) / "tad_boundaries" / f"H1394.multires.{signal}.boundaries.bed"
        inputs = [paths(config, root, f"H1394/{signal}/{value // 1000}kb")["boundary"] for value in sorted(config["tad"]["resolutions"])]
        targets.append(str(merged))
        valid = receipt_valid(root / "H1394" / signal / "public/multires.json", [merged], inputs)
        # Invalid inputs are repaired first; never parse them to decide whether
        # their derivative also needs repair.
        repair_input = any(str(path) in force for path in inputs)
        if not repair_input and all(key in prepared["reuse"] for key in keys) and all(path.is_file() for path in inputs):
            intervals = [item for path in inputs for item in read_resolution_boundaries(path, sample="H1394", signal=signal)]
            sizes = load_chrom_sizes(source, min(config["tad"]["resolutions"]))
            expected = directory / "multires-check" / signal / "expected.bed"
            write_multires_boundaries(expected, merge_intervals(intervals, {name: i for i, name in enumerate(sizes)}))
            valid = merged.is_file() and merged.read_bytes() == expected.read_bytes()
        if not valid or repair_input:
            force.append(str(merged))
    if verify and force:
        raise ValueError("public publication/boundary verification failed: " + ", ".join(force))
    return targets, sorted(set(force))


def archive_repair(directory, targets):
    import shutil
    from run_3dnetmod_staged import artifact
    for target in sorted(set(map(str, targets))):
        source = cluster.owned_output(target)
        if not source.is_file():
            continue
        identity = artifact(source)
        destination = directory / "previous-derived" / hashlib.sha256(str(source).encode()).hexdigest() / source.name
        destination.parent.mkdir(parents=True, exist_ok=True)
        if not destination.exists():
            shutil.copyfile(source, destination)
        if artifact(destination)["sha256"] != identity["sha256"]:
            raise ValueError("previous derived-output archive conflict")
        immutable(destination.with_name(destination.name + ".identity.json"), identity)


def preparation(launch):
    from run_3dnetmod_staged import require_compute_node
    require_compute_node()
    import yaml
    from tad_config import parse_tad_settings
    from tad_staged_config import source_key
    from prepare_tad_staged import source_identity, read_scale, read_published, validate_production
    directory, root = Path(launch["directory"]), Path(launch["root"])
    config = {}
    for path in (cluster.REPO / "config/config.yaml", cluster.REPO / "config/chroms.yaml", Path(launch["config"])):
        merge_config(config, yaml.safe_load(path.read_text()))
    keys = select_keys(launch["section"]["run_keys"])
    source = source_for(config)
    chromosomes, memory = metadata(source, keys)
    config["tad"]["method"] = "staged"
    config["tad"]["excluded_chromosomes"] = [name for name in chromosomes if name not in {"HC04_A06", "HC04_A07"}]
    config.pop("tad_staged", None)
    cfg = parse_tad_settings(config)
    cluster.owned_output(cfg.run_root)
    cluster.owned_output(config["outdir"])
    # Preserve YAML key types: main default config has integer resolution keys.
    # JSON would stringify them, and Snakemake deep-merge would retain both keys.
    from submit_tad_job import atomic_marker
    science_text = yaml.safe_dump(config, sort_keys=True)
    config_path = cluster.owned_output(root / "science-config" / (hashlib.sha256(science_text.encode()).hexdigest() + ".yaml"))
    config_path.parent.mkdir(parents=True, exist_ok=True)
    if config_path.exists():
        if config_path.is_symlink() or config_path.read_text() != science_text:
            raise ValueError("immutable scientific snapshot conflict")
    else:
        atomic_marker(config_path, science_text)
        config_path.chmod(0o440)
    identity = source_identity(source)
    result = dict(keys=[], reuse={}, force_targets=[], science_config=str(config_path), source=str(source), source_identity=identity)
    immutable(directory / "metadata.json", memory)
    checked_scales = set()
    for key in keys:
        p = paths(config, root, key)
        # Only already-owned complete public results can be qualified.
        if p["bed"].is_file() and p["bedpe"].is_file():
            try:
                reuse = qualification(config, config_path, source, identity, key, p["leaf"], [p["bed"], p["bedpe"]], p["ready"], launch["section"]["launch_nonce"], directory)
                path = immutable(directory / "reuse" / (key + ".json"), reuse)
                result["reuse"][key] = str(path)
                continue
            except (OSError, ValueError, KeyError, TadError) as error:
                immutable(directory / "reuse-refused" / (key + ".json"), {
                    "reason": str(error), "type": type(error).__name__,
                    "source": str(source), "outputs": [str(p["bed"]), str(p["bedpe"])],
                    "ready_flag": str(p["ready"])})
        result["keys"].append(key)
        sample, signal, label = key.split("/")
        resolution = int(label[:-2]) * 1000
        if signal == "balanced" and resolution not in checked_scales:
            scale = root / "scales" / source_key(source) / label / "scale.json"
            try:
                read_scale(scale, identity, str(source) + "::/resolutions/" + str(resolution), resolution)
            except (OSError, ValueError, KeyError, TypeError):
                result["force_targets"].append(str(scale))
            checked_scales.add(resolution)
        manifest = p["leaf"] / "input/manifest.json"
        try:
            value = read_published(manifest)
            validate_production(value)
            if value["run_root"] != str(p["leaf"]) or value["settings_inputs"][1]["path"] != str(config_path):
                raise ValueError("production science config/root changed")
        except (OSError, ValueError, KeyError, TypeError):
            result["force_targets"].append(str(manifest))
    previous = list(result["force_targets"])
    for target in result["force_targets"]:
        previous.append(target + ".receipt.json")
        if target.endswith("/input/manifest.json"):
            previous.append(str(Path(target).parent / "settings.txt"))
    archive_repair(directory, previous)
    immutable(directory / "preparation.json", result)


def science(launch, verify=False):
    from run_3dnetmod_staged import plan_resume, require_compute_node
    require_compute_node()
    from prepare_tad_staged import source_identity
    from submit_tad_job import atomic_marker
    directory = Path(launch["directory"])
    prepared = cluster.read_json(directory / "preparation.json")
    import yaml
    config = yaml.safe_load(Path(prepared["science_config"]).read_text())
    current_identity = source_identity(prepared["source"])
    if current_identity != prepared["source_identity"]:
        raise ValueError("source changed during production launch")
    ctx = context(config, prepared["science_config"], current_identity)
    if verify:
        # After actual native publication, validate native receipts before updating
        # context. Context never substitutes for the publisher's content receipt.
        for key in prepared["keys"]:
            p = paths(config, launch["root"], key)
            if not receipt_valid(p["leaf"] / "public/manifest.json", [p["bed"], p["bedpe"]], [p["leaf"] / "collect/manifest.json"]):
                raise ValueError("native publisher receipt is absent/corrupt")
            atomic_marker(p["leaf"] / "public/controller-context.json", json.dumps(ctx) + "\n")
        publication_plan(launch, config, prepared, ctx, verify=True)
        immutable(directory / "completed.json", {"status": "PRODUCTION_OUTPUTS_VERIFIED", "scientific_acceptance": "NOT_ESTABLISHED", "source_identity": current_identity})
        return
    resume, force = {}, []
    for key in prepared["keys"]:
        leaf = Path(launch["root"]) / key
        # Store the original returned dictionary without replacing any hash/nonce.
        plan = plan_resume(leaf / "input/manifest.json", leaf)
        path = immutable(directory / "resume" / (key + ".json"), plan)
        resume[key] = dict(plan=str(path), nonce=plan["nonce"])
        force += plan["force_targets"]
    targets, public_force = publication_plan(launch, config, prepared, ctx)
    previous = list(public_force)
    for key in launch["section"]["run_keys"]:
        p = paths(config, launch["root"], key)
        if any(str(p[name]) in public_force for name in ("bed", "bedpe", "boundary")):
            previous += [str(p["leaf"] / "public" / name) for name in ("manifest.json", "boundaries.json", "controller-context.json")]
    for signal in ("raw", "balanced"):
        previous.append(str(Path(launch["root"]) / "H1394" / signal / "public/multires.json"))
    archive_repair(directory, previous)
    immutable(directory / "science-plan.json", dict(resume=resume, targets=targets, force_targets=sorted(set(force + public_force))))


def cli():
    from run_3dnetmod_staged import require_compute_node
    require_compute_node()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--launch", required=True, type=Path)
    parser.add_argument("--stage", choices=("preparation", "science", "verify"), required=True)
    args = parser.parse_args()
    launch = cluster.read_json(args.launch)
    require_lease(launch)
    if args.stage == "preparation":
        preparation(launch)
    else:
        science(launch, verify=args.stage == "verify")


if __name__ == "__main__":
    cli()
