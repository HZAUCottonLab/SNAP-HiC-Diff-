#!/usr/bin/env python3
"""Compute-only production inputs; reuse the original preparation algorithms."""
from argparse import ArgumentParser
import fcntl
import importlib.util
import json
import math
import os
from pathlib import Path
import shutil
import uuid

import tad_staged_cluster as cluster
from tad_config import TAD_RESOLUTIONS
from run_3dnetmod_staged import artifact, require_compute_node, sha256, write_json

SCRIPT = Path(__file__).resolve()
RAW_COUNT_BLOCK = 65536
KEEP_RULE = "finite positive count; finite positive endpoint weights; finite positive weighted product"


def writable(path):
    path = Path(path).expanduser().absolute()
    resolved = path.resolve()
    project = SCRIPT.parents[1]
    roots = [project / name for name in ("tmp", "results", "logs")] + [Path("/tmp")]
    if "legacy" in path.parts or not any(root == resolved or root in resolved.parents for root in roots):
        raise ValueError("production writes require project tmp/results/logs roots")
    return resolved


def source_identity(path, checks=None):
    from run_3dnetmod_staged import checked_hash
    path = Path(path).resolve()
    before = source_stat(path)
    digest = checked_hash(path, checks)
    if source_stat(path) != before:
        raise ValueError("source changed during content verification")
    return dict(path=str(path), sha256=digest, stat=before[1:])


def source_stat(path):
    """Full same-process guard; persisted identities omit only host-local st_dev."""
    stat = Path(path).stat()
    return [stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns]


def producer_inputs():
    return [artifact(SCRIPT.parent / name) for name in
            ("prepare_tad_staged.py", "staged_backend/tad_from_mcool.py", "staged_backend/__init__.py",
             "tad_config.py", "tad_d_config.py", "tad_errors.py")]


def verify_records(records):
    for record in records:
        if artifact(record["path"]) != record:
            raise ValueError("production dependency changed: " + record["path"])


def receipt_path(path):
    return Path(str(path) + ".receipt.json")


def read_published(path):
    path = Path(path).resolve()
    receipt = json.loads(receipt_path(path).read_text())
    if receipt != artifact(path):
        raise ValueError("publication receipt mismatch: " + str(path))
    return json.loads(path.read_text())


def publish(path, value):
    """Retain all attempts; publish the detached success receipt last."""
    path = writable(path)
    try:
        if read_published(path) == value:
            return path
    except (OSError, ValueError, KeyError, TypeError):
        pass
    attempt = path.parent / (path.name + ".attempts") / uuid.uuid4().hex
    attempt.mkdir(parents=True)
    for old in (path, receipt_path(path)):
        if old.exists():
            shutil.copyfile(old, attempt / ("previous-" + old.name))
    candidate = write_json(attempt / "payload.json", value)
    temporary = path.with_name(path.name + ".tmp-" + uuid.uuid4().hex)
    shutil.copyfile(candidate, temporary)
    temporary.replace(path)
    write_json(receipt_path(path), artifact(path))
    return path


def read_scale(path, identity, uri, resolution):
    if len(identity["stat"]) != 4:
        raise ValueError("scale requires portable [inode, size, mtime_ns, ctime_ns] source identity")
    value = read_published(path)
    if value["producer_inputs"] != producer_inputs() or value["source_code_sha256"] != sha256(SCRIPT.parent / "staged_backend/tad_from_mcool.py"):
        raise ValueError("scale producer/source code identity changed")
    verify_records(value["producer_inputs"])
    expected = {"signal": "balanced", "status": "ready", "input_uri": uri,
                "resolution": resolution, "weight_path": "bins/weight",
                "source_identity": identity, "keep_rule": KEEP_RULE,
                "source": {"path": identity["path"], "size_bytes": identity["stat"][1], "mtime_ns": identity["stat"][2]},
                "reduction": "count[keep].sum()/value[keep].sum() in full source pixel order, float64",
                "scope": "all stored pixels including trans; no chromosome exclusions or local rebalancing"}
    if any(value.get(key) != item for key, item in expected.items()):
        raise ValueError("missing/wrong/stale production scale identity")
    factor = value["scale"]
    if isinstance(factor, bool) or not isinstance(factor, (int, float)) or not math.isfinite(factor) or factor <= 0:
        raise ValueError("unsupported nonfinite/nonpositive production scale")
    if float(factor).hex() != value["scale_hex"]:
        raise ValueError("scale float/hex mismatch")
    for key in ("raw_sum", "weighted_sum"):
        if float(value[key]).hex() != value[key + "_hex"]:
            raise ValueError("scale reduction float/hex mismatch")
    if value["raw_sum"] / value["weighted_sum"] != factor:
        raise ValueError("scale differs from original reduction quotient")
    return value


def scale(mcool, sample, resolution, output):
    require_compute_node()
    output = writable(output)
    protected = {Path(mcool).resolve(), receipt_path(Path(mcool).resolve())}
    protected.update(Path(item["path"]) for item in producer_inputs())
    if output in protected or receipt_path(output) in protected:
        raise ValueError("scale output cannot overwrite its source")
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.with_name(output.name + ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        return _scale(mcool, sample, resolution, output)


def _scale(mcool, sample, resolution, output):
    require_compute_node()
    import cooler
    from staged_backend.tad_from_mcool import global_scale_artifact, validate_mcool_resolution
    from tad_errors import TadError
    path = Path(mcool).resolve()
    before = source_stat(path)
    identity = source_identity(path)
    uri = str(path) + "::/resolutions/" + str(resolution)
    validate_mcool_resolution(path, resolution, sample, "balanced")
    output = writable(output)
    try:
        read_scale(output, identity, uri, resolution)
        return output
    except (OSError, ValueError, KeyError, TypeError):
        pass
    attempt = output.parent / (output.name + ".attempts") / uuid.uuid4().hex
    attempt.mkdir(parents=True)
    clr = cooler.Cooler(uri)
    if clr.binsize != resolution:
        raise ValueError("source binsize differs from requested resolution")
    value = global_scale_artifact(clr)
    value.update(source_identity=identity, weight_path="bins/weight", producer_inputs=producer_inputs())
    write_json(attempt / "computed-scale.json", value)
    if source_stat(path) != before:
        raise ValueError("source changed during scale computation")
    if value["status"] == "empty-keep":
        raise TadError("TAD_EMPTY_INTERACTIONS", sample=sample, signal="balanced", resolution=resolution, path=path)
    if value["status"] != "ready":
        raise ValueError("unsupported original scale domain: " + value["status"])
    return publish(output, value)


def settings_module(code, name):
    spec = importlib.util.spec_from_file_location("production_" + name, Path(code) / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return getattr(module, name)


def chromosome_selection(lengths, exclusions, regions=None):
    available = [name for name in lengths if name not in exclusions]
    if regions is None:
        return available
    if any(len(item) != 3 or item[0] not in available or item[1:] != [0, lengths[item[0]]] for item in regions):
        raise ValueError("production supports full chromosomes only; no partial coordinates or excluded chromosomes")
    requested = [item[0] for item in regions]
    if len(requested) != len(set(requested)) or not requested:
        raise ValueError("whole-chromosome selection must be nonempty and unique")
    return [name for name in available if name in requested]


def bound_bad_region(run):
    """Bind the actual file separately from the original literal setting/tag."""
    literal = run["settings"].get("badregionfile")
    record = run.get("bad_region_input")
    if not literal or literal == "None":
        if record is not None:
            raise ValueError("unexpected bad-region binding without a literal setting")
        return None
    if record is None or record not in run["settings_inputs"]:
        raise ValueError("missing declared bad-region input binding")
    verify_records([record])
    return record


def validate_production(run, checks=None, *, full_content=True):
    """Prepare/resume content-verifies once; workers use the saved ctime guard."""
    if run.get("purpose") != "production":
        raise ValueError("explicit purpose=production is required")
    if run.get("validation") or run.get("validation_trace"):
        raise ValueError("production cannot silently disable requested verification")
    path = Path(run["input_uri"].split("::", 1)[0]).resolve()
    uri = str(path) + "::/resolutions/" + str(run["resolution"])
    if run["input_uri"] != uri:
        raise ValueError("input URI resolution differs from production request")
    identity = source_identity(path, checks) if full_content else dict(path=str(path), sha256=run["source_identity"]["sha256"], stat=source_stat(path)[1:])
    if identity != run["source_identity"]:
        raise ValueError("source content/file identity changed; regenerate production inputs")
    from run_3dnetmod_staged import source_records
    if run["producer_inputs"] != producer_inputs() or run["source_hashes"] != source_records(run["code_dir"], checks, production=True):
        raise ValueError("production scientific/producer identity changed")
    bound_bad_region(run)
    verify_records(run["producer_inputs"] + run["source_hashes"] + run["settings_inputs"])
    if run["signal"] == "balanced":
        records = run["scale_artifact"]
        verify_records([records, run["scale_receipt"]])
        value = read_scale(records["path"], identity, uri, run["resolution"])
        if value["scale"] != run["scale"]:
            raise ValueError("manifest factor differs from verified scale artifact")
    elif run["signal"] != "raw" or any(key in run for key in ("scale", "scale_artifact", "scale_receipt")):
        raise ValueError("raw production must not carry a balancing factor")
    return identity


def raw_has_interactions(clr):
    """Existence only: the original float64 raw keep predicate, count-only blocks."""
    import numpy as np
    with clr.open("r") as group:
        counts = group["pixels/count"]
        for first in range(0, len(counts), RAW_COUNT_BLOCK):
            count = np.asarray(counts[first:first + RAW_COUNT_BLOCK], dtype=np.float64)
            if np.any(np.isfinite(count) & (count > 0)):
                return True
    return False


def manifest(config, mcool, sample, signal, resolution, run_root, output, settings_output, scale_artifact=None):
    require_compute_node()
    import cooler
    import yaml
    from tad_config import parse_tad_settings
    from staged_backend.tad_from_mcool import render_settings, validate_mcool_resolution
    from tad_errors import TadError
    config = Path(config).resolve()
    cfg = parse_tad_settings(yaml.safe_load(config.read_text()))
    if cfg.threads > 20:
        raise ValueError("production tad.threads must stay within the approved 20-CPU cap")
    if resolution not in cfg.resolutions or signal not in cfg.signals:
        raise ValueError("signal/resolution absent from production configuration")
    if not sample or Path(sample).name != sample or sample in (".", ".."):
        raise ValueError("sample must be a safe filename component")
    root, output, settings_output = map(writable, (run_root, output, settings_output))
    if len({output, receipt_path(output), settings_output}) != 3 or output == receipt_path(settings_output):
        raise ValueError("settings and manifest destinations must differ")
    # This producer also accepts a stock configuration without a method key.
    from staged_backend import staged_code_dir
    code = Path(staged_code_dir(cfg.code_dir)).resolve()
    path = Path(mcool).resolve()
    before = source_stat(path)
    identity = source_identity(path)
    uri = str(path) + "::/resolutions/" + str(resolution)
    validate_mcool_resolution(path, resolution, sample, signal)
    clr = cooler.Cooler(uri)
    if clr.binsize != resolution:
        raise ValueError("source binsize differs from requested resolution")
    balanced = None
    if signal == "balanced":
        if scale_artifact is None:
            raise ValueError("balanced production requires --scale-artifact")
        balanced = read_scale(scale_artifact, identity, uri, resolution)
    else:
        if scale_artifact is not None:
            raise ValueError("raw production does not accept --scale-artifact")
        if not raw_has_interactions(clr):
            raise TadError("TAD_EMPTY_INTERACTIONS", sample=sample, signal=signal, resolution=resolution, path=path)
    lengths = {str(name): int(length) for name, length in clr.chromsizes.items()}
    chroms = chromosome_selection(lengths, cfg.excluded_chromosomes)
    if not chroms:
        raise ValueError("all source chromosomes are excluded")
    bad = cfg.bad_region_bed
    bad_record = None
    if bad is not None and str(bad) != "None":
        bad_path = Path(bad)
        # Match the unchanged loader: invocation cwd first, then PY3_CODEDIR.
        if not bad_path.is_absolute() and not bad_path.is_file():
            bad_path = code / bad_path
        bad_record = artifact(bad_path)
    protected = {path, config, code / "gen_louvain_100_seeds.txt"}
    protected.update(file.resolve() for file in code.iterdir() if file.is_file() and file.suffix in (".py", ".txt"))
    protected.update(Path(item["path"]) for item in producer_inputs())
    if bad_record:
        protected.add(Path(bad_record["path"]))
    if scale_artifact:
        protected.update((Path(scale_artifact).resolve(), receipt_path(Path(scale_artifact).resolve())))
    if any(target in protected for target in (output, settings_output, receipt_path(output))):
        raise ValueError("production outputs cannot overwrite scientific inputs")
    attempt = output.parent / (output.name + ".attempts") / uuid.uuid4().hex
    attempt.mkdir(parents=True)
    settings_file = attempt / "settings.txt"
    render_settings(settings_file, sample=sample, resolution=resolution, d_config=cfg.d,
                    bad_region_bed=bad, badregionfilter=cfg.badregionfilter,
                    excluded_chromosomes=cfg.excluded_chromosomes, processors=cfg.threads)
    settings = settings_module(code, "read_settings")(str(settings_file))
    tags = list(settings_module(code, "create_tags")(str(settings_file)))[:4]
    if any(not tag or Path(tag).name != tag for tag in tags):
        raise ValueError("original tags contain unsafe path components; no tag normalization is permitted")
    if source_stat(path) != before:
        raise ValueError("source changed during production preparation")
    settings_output.parent.mkdir(parents=True, exist_ok=True)
    text = settings_file.read_bytes()
    if not settings_output.exists() or settings_output.read_bytes() != text:
        if settings_output.exists():
            shutil.copyfile(settings_output, attempt / "previous-settings.txt")
        temporary = settings_output.with_name(settings_output.name + ".tmp-" + uuid.uuid4().hex)
        temporary.write_bytes(text)
        temporary.replace(settings_output)
    from run_3dnetmod_staged import source_records
    value = dict(schema_version=1, purpose="production", sample=sample, signal=signal,
                 resolution=resolution, input_uri=uri, source_identity=identity,
                 run_root=str(root), code_dir=str(code), settings_path=str(settings_output),
                 settings=settings, tags=tags, chrom_order=chroms,
                 regions=[[name, 0, lengths[name]] for name in chroms],
                 total_cpus=cluster.TOTAL_CPU_BUDGET, controller_cpus=cluster.CONTROLLER_CPUS,
                 batch_cpus=cluster.worker_budget("cluster"), batch_size=10**6,
                 producer_inputs=producer_inputs(), source_hashes=source_records(code, production=True),
                 settings_inputs=[artifact(settings_output), artifact(config),
                                  artifact(code / settings.get("seed_file", "gen_louvain_100_seeds.txt"))])
    if bad_record:
        value["bad_region_input"] = bad_record
        value["settings_inputs"].append(bad_record)
    if balanced is not None:
        value.update(scale=balanced["scale"], scale_artifact=artifact(scale_artifact),
                     scale_receipt=artifact(receipt_path(scale_artifact)))
    validate_production(value, full_content=False)
    return publish(output, value)


def cli(argv=None):
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("scale", "manifest"):
        command = commands.add_parser(name)
        for key in ("mcool", "sample", "output"):
            command.add_argument("--" + key, required=True)
        command.add_argument("--resolution", required=True, type=int, choices=TAD_RESOLUTIONS)
    command.add_argument("--config", required=True)
    command.add_argument("--signal", required=True, choices=("raw", "balanced"))
    command.add_argument("--scale-artifact")
    command.add_argument("--run-root", required=True)
    command.add_argument("--settings-output", required=True)
    args = vars(parser.parse_args(argv))
    name = args.pop("command")
    print(globals()[name](**args))


if __name__ == "__main__":
    cli()
