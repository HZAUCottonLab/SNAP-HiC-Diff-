#!/usr/bin/env python3
"""Compute-node-only R/N experiment tools; imports of science packages are lazy.

Scientific inventories are JSON objects with a ``records`` list. Each record has
a unique ``task`` (string or ordered list), ``kind`` (exact/diagnostic/community),
and either ``path`` plus ``format`` (bytes/text/npy/json), or an inline ``value``.
Only explicitly declared diagnostic records use the registered float tolerance.
File inventories are compared as complete sets, never their intersection alone.
"""
from argparse import ArgumentParser, REMAINDER
import ast
import math
from collections import Counter
from functools import lru_cache
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import runpy
import shutil
import statistics
import subprocess
import sys
import tempfile
import time

import tad_staged_cluster as cluster

REPO = Path(__file__).resolve().parents[1]
REFERENCE_COMMIT = "7c4dd8a5f785b75bd7844c12c0eeaa2f2b146dcc"
CODE_SUBDIR = Path("scripts/python3_3dnetmod")
ATOL = RTOL = 1e-12
PASS = {"EXACT_PASS", "NUMERIC_TOLERANCE_PASS"}
STAGES = ("3DNetMod_preprocess.py", "3DNetMod_GPS_MMCP.py", "3DNetMod_HSVM.py")


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path, payload):
    """Stream the document to disk; never materialise one giant string.

    A whole-genome arm holds ~28 M records. ``json.dumps`` would build the
    entire compact text (tens of GB) and then ``write_text`` would encode a
    second copy, so the write alone could exceed a 37-CPU allocation.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False)
        handle.write("\n")
    temporary.replace(path)


def read_json(path):
    """Stream the document in; ``read_text`` would hold a second full copy."""
    with Path(path).open(encoding="utf-8") as handle:
        return json.load(handle)


def safe_output(path):
    """Reject writes through legacy links or to another account's tree."""
    path = Path(path).resolve()
    allowed = (REPO / "results", REPO / "tmp", REPO / "logs", Path("/tmp"))
    if not any(path == root or root in path.parents for root in allowed):
        raise ValueError(f"output must be in this account's results/tmp/logs: {path}")
    return path


def require_compute_node():
    if platform.node().lower().startswith(("cli-", "login")):
        raise RuntimeError("scientific experiment commands must run on a compute node")


def compare_diagnostic(reference, candidate, *, atol=ATOL, rtol=RTOL):
    import numpy as np
    a, b = np.asarray(reference), np.asarray(candidate)
    if a.shape != b.shape or a.dtype != b.dtype:
        return "FAIL"
    if not np.issubdtype(a.dtype, np.floating):
        return "EXACT_PASS" if a.tobytes() == b.tobytes() else "FAIL"
    if not np.array_equal(np.isnan(a), np.isnan(b)):
        return "FAIL"
    valid = ~np.isnan(a)
    if a[valid].tobytes() == b[valid].tobytes():
        return "EXACT_PASS"
    if not np.array_equal(np.isposinf(a), np.isposinf(b)):
        return "FAIL"
    if not np.array_equal(np.isneginf(a), np.isneginf(b)):
        return "FAIL"
    finite = np.isfinite(a) & np.isfinite(b)
    close = np.all(np.abs(a[finite] - b[finite]) <= atol + rtol * np.abs(a[finite]))
    return "NUMERIC_TOLERANCE_PASS" if close else "FAIL"


def canonical_communities(value):
    """Normalize labels by first appearance; retain shape and node ordering."""
    import numpy as np
    array = np.asarray(value)
    if not np.issubdtype(array.dtype, np.integer) and not (
            np.issubdtype(array.dtype, np.floating) and np.isfinite(array).all()
            and np.array_equal(array, np.floor(array))):
        raise ValueError("community labels must be finite integer-valued numbers")
    rows = array.reshape((-1, array.shape[-1])) if array.ndim > 1 else array.reshape((1, -1))
    result = []
    for row in rows:
        labels = {}
        for label in row:
            key = int(label)
            if key not in labels:
                labels[key] = len(labels)
            result.append(labels[key])
    return np.asarray(result, dtype=np.int64).reshape(array.shape)


def _exact(a, b):
    import numpy as np
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        a, b = np.asarray(a), np.asarray(b)
        if a.shape != b.shape or a.dtype != b.dtype:
            return False
        if np.issubdtype(a.dtype, np.floating):
            if not np.array_equal(np.isnan(a), np.isnan(b)):
                return False
            mask = ~np.isnan(a)
            return a[mask].tobytes() == b[mask].tobytes()
        return a.tobytes() == b.tobytes()
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(_exact(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(_exact(x, y) for x, y in zip(a, b))
    if isinstance(a, float):
        return _exact(np.asarray(a), np.asarray(b))
    return a == b


def _inventory(path):
    path = Path(path)
    if path.is_file():
        return path.parent, read_json(path)["records"]
    manifest = path / "scientific.json"
    if manifest.is_file():
        return path, read_json(manifest)["records"]
    # Strict fallback for a directory containing only scientific artifacts.
    records = [{"task": str(item.relative_to(path)), "kind": "exact",
                "path": str(item.relative_to(path)), "format": "bytes"}
               for item in sorted(path.rglob("*")) if item.is_file()]
    return path, records


def _record_value(base, record):
    if "value" in record and "path" in record:
        raise ValueError("scientific record cannot mix inline value and file path")
    if "value" in record:
        return record["value"]
    path = Path(record["path"])
    path = path if path.is_absolute() else base / path
    if not path.is_file():
        raise ValueError(f"missing scientific artifact: {path}")
    if "sha256" in record and sha256(path) != record["sha256"]:
        raise ValueError(f"scientific artifact hash changed: {path}")
    fmt = record.get("format", "bytes")
    if fmt == "npy":
        import numpy as np
        return np.load(path, allow_pickle=False)
    if fmt == "json":
        return read_json(path)
    if fmt == "text":
        return path.read_text(encoding="utf-8")
    if fmt == "bytes":
        return path.read_bytes()
    raise ValueError(f"unknown artifact format: {fmt}")


def compare_runs(reference: Path, candidate: Path, records=None) -> dict:
    """Complete-task science comparison. Never auto-waive stochastic differences.

    ``records`` carries ``(base, records)`` pairs already in memory. The verify
    tail loads both arms once and reuses them here and in ``compare_sharded``;
    reloading would keep a second copy of every arm resident at the same time.
    """
    import numpy as np
    bases_records = list(records) if records is not None else [_inventory(reference), _inventory(candidate)]
    keyed, duplicate = [], []
    for base, records in bases_records:
        keys = [json.dumps(row["task"], separators=(",", ":")) for row in records]
        duplicate.append([key for key, count in Counter(keys).items() if count > 1])
        keyed.append(dict(zip(keys, records)))
    a, b = keyed
    missing, extra = sorted(a.keys() - b.keys()), sorted(b.keys() - a.keys())
    report = {"status": "EXACT_PASS", "numeric_atol": ATOL, "numeric_rtol": RTOL,
              "reference_tasks": len(a), "candidate_tasks": len(b),
              "missing_tasks": missing, "extra_tasks": extra,
              "duplicate_tasks": duplicate, "first_divergence": None,
              "comparisons": [], "numeric_errors": []}
    if not a or not b or missing or extra or any(duplicate):
        report["status"] = "FAIL"
        report["first_divergence"] = {"reason": "incomplete or duplicate task inventory",
                                      "task": (missing or extra or [None])[0]}
    for key in a:  # reference scientific order determines the earliest divergence
        if key not in b:
            continue
        ra, rb = a[key], b[key]
        kind = ra.get("kind", "exact")
        result, reason = "FAIL", None
        try:
            if kind != rb.get("kind", "exact"):
                raise ValueError("scientific record kind changed")
            va = _record_value(bases_records[0][0], ra)
            vb = _record_value(bases_records[1][0], rb)
            if kind == "diagnostic":
                result = compare_diagnostic(va, vb)
                aa, bb = np.asarray(va), np.asarray(vb)
                if aa.shape == bb.shape and aa.dtype == bb.dtype and np.issubdtype(aa.dtype, np.floating):
                    finite = np.isfinite(aa) & np.isfinite(bb)
                    delta = np.abs(aa[finite] - bb[finite])
                    report["numeric_errors"].append({"task": ra["task"],
                        "finite_values": int(delta.size),
                        "max_absolute": float(delta.max()) if delta.size else 0.0,
                        "median_absolute": float(np.median(delta)) if delta.size else 0.0,
                        "exact": result == "EXACT_PASS"})
            elif kind == "community":
                aa, bb = np.asarray(va), np.asarray(vb)
                result = "EXACT_PASS" if aa.dtype == bb.dtype and _exact(
                    canonical_communities(aa), canonical_communities(bb)) else "FAIL"
            elif kind == "exact":
                result = "EXACT_PASS" if _exact(va, vb) else "FAIL"
            else:
                raise ValueError(f"unknown scientific record kind: {kind}")
        except (OSError, ValueError, KeyError, TypeError) as error:
            reason = str(error)
        report["comparisons"].append({"task": ra["task"], "kind": kind,
                                      "status": result, "reason": reason})
        if result == "FAIL":
            report["status"] = "FAIL"
            if report["first_divergence"] is None:
                report["first_divergence"] = {"task": ra["task"], "reason": reason or "scientific values differ"}
        elif result == "NUMERIC_TOLERANCE_PASS" and report["status"] != "FAIL":
            report["status"] = result
    return report


# A per-chromosome shard is only trustworthy if every record lands in exactly
# one shard. The shard key therefore cannot be task[0]: that is the record kind
# ("trace"/"product"/"preprocess"), not a chromosome. Measured on the pilot
# inventory the four final products carry no chromosome at all, so they get a
# dedicated shard that is never dropped.
SHARD_GLOBAL = "global"
SHARD_SUMMARY_FILE = "comparison-summary.json"
GLOBAL_TASKS = frozenset({"tads.bed", "tads.bedpe", "boundaries.bed", "coverage"})
_CHROMOSOME_DELIMITERS = frozenset("._-")


def _chromosome_boundary(name, index, length):
    """True when name[index:index+length] is a whole token, not a substring.

    Real product filenames glue the chromosome to neighbouring fields with no
    delimiter (``Merged_Communities_HC04_A06H1394_...``) or zero-pad the
    superregion number directly after it (``HiCHC04_A0600028``), so an upper
    case letter or a five-digit region number also ends the token. Requiring
    both boundaries is what keeps ``A06`` from matching inside ``A060``.
    """
    before = name[index - 1] if index else ""
    after = name[index + length:]
    if before and before not in _CHROMOSOME_DELIMITERS and not (
            before.isalpha() and before.isupper()):
        return False
    if not after or after[0] in _CHROMOSOME_DELIMITERS or (
            after[0].isalpha() and after[0].isupper()):
        return True
    return (len(after) >= 5 and after[:5].isdigit() and
            not (len(after) > 5 and after[5].isdigit()))


def _chromosome_from_name(name, chromosomes):
    """Resolve the single chromosome a product/preprocess filename names."""
    by_first = {}
    for chrom in chromosomes:
        by_first.setdefault(chrom[0], []).append(chrom)
    ordered = {first: sorted(group, key=lambda chrom: (-len(chrom), chrom))
               for first, group in by_first.items()}
    found = set()
    for index, char in enumerate(name):
        for chrom in ordered.get(char, ()):
            if name.startswith(chrom, index) and _chromosome_boundary(name, index, len(chrom)):
                found.add(chrom)
                break
    # A name that extends another is the more specific match: with both
    # "HC04_A06" and "HC04_A06B" in the genome, "..._HC04_A06B_..." is B.
    found = {chrom for chrom in found
             if not any(other != chrom and chrom in other for other in found)}
    if len(found) == 1:
        return found.pop()
    if not found:
        raise ValueError(f"record filename names no known chromosome: {name}")
    raise ValueError(f"record filename names several chromosomes {sorted(found)}: {name}")


def record_shard(row, chromosomes):
    """Return the shard key for one scientific record, or raise.

    Silently falling back to ``global`` would let a chromosome's records
    disappear while the summary still reported success, so anything this
    extractor does not recognise is an error rather than a default.
    """
    task = row.get("task")
    if isinstance(task, str):
        if task in GLOBAL_TASKS:
            return SHARD_GLOBAL
        raise ValueError(f"unattributable scientific task name: {task!r}")
    if not isinstance(task, list) or not task:
        raise ValueError(f"unattributable scientific task: {task!r}")
    kind = task[0]
    if kind == "trace":
        # Every trace sub-kind keeps the chromosome at index 2; the
        # chromosome-scoped ones (find_max_gamma, find_bad_regions, HSVM)
        # simply have an empty region at index 3.
        if len(task) < 3 or not isinstance(task[2], str) or not task[2]:
            raise ValueError(f"trace record names no chromosome: {task!r}")
        if task[2] not in chromosomes:
            raise ValueError(f"trace record names unrequested chromosome {task[2]!r}: {task!r}")
        return task[2]
    if kind in ("product", "preprocess"):
        name = task[-1]
        if not isinstance(name, str) or not name:
            raise ValueError(f"{kind} record has no filename: {task!r}")
        return _chromosome_from_name(name, chromosomes)
    if kind in ("t", "b", "c"):
        # A bare kind carries no product name; a named one must be a known
        # whole-genome product. Membership on a non-string would be a TypeError,
        # so test the type first and keep every rejection a ValueError.
        if len(task) > 1 and not (isinstance(task[1], str) and task[1] in GLOBAL_TASKS):
            raise ValueError(f"unknown whole-genome product: {task!r}")
        return SHARD_GLOBAL
    raise ValueError(f"unknown scientific record kind: {task!r}")


def _shard_records(base, records):
    """Hold a shard's records while keeping its artifact paths resolvable."""
    held = []
    for row in records:
        row = dict(row)
        if "path" in row:
            path = Path(row["path"])
            row["path"] = str(path if path.is_absolute() else (base / path).resolve())
        held.append(row)
    return held


def compare_sharded(reference: Path, candidate: Path, shard_dir: Path,
                    shards: list[str] | None = None, records=None) -> dict:
    """Compare two complete arms one chromosome at a time.

    Each shard reuses ``compare_runs`` on a temporary inventory, so there is one
    diff algorithm rather than two. ``shards``, when given, is the planned
    chromosome set; a planned chromosome that neither arm produced still gets a
    shard, marked ``MISSING``, instead of being skipped.
    """
    reference, candidate = Path(reference), Path(candidate)
    shard_dir = safe_output(shard_dir)
    arms = list(records) if records is not None else [_inventory(reference), _inventory(candidate)]
    known = set(shards or ())
    for _, records in arms:
        known.update(row["task"][2] for row in records
                     if isinstance(row.get("task"), list) and len(row["task"]) > 2
                     and row["task"][0] == "trace" and isinstance(row["task"][2], str)
                     and row["task"][2])
    if not known:
        raise ValueError("cannot shard a comparison with no named chromosome")
    for chrom in known:
        if Path(chrom).name != chrom:
            raise ValueError(f"chromosome name is not a safe shard name: {chrom!r}")
    if SHARD_GLOBAL in known:
        raise ValueError(f"{SHARD_GLOBAL!r} is reserved for whole-genome records, not a chromosome")
    grouped, covered = [], {}
    for (base, records), arm in zip(arms, ("reference", "candidate")):
        buckets = {}
        for row in records:
            buckets.setdefault(record_shard(row, known), []).append(row)
        covered[arm] = len(records)
        grouped.append(buckets)
    # The global shard carries the final products and is never dropped, so it is
    # always compared even when no chromosome was planned.
    order = sorted(known) + [SHARD_GLOBAL]
    shard_dir.mkdir(parents=True, exist_ok=True)
    # Drop a previous run's shard files so a dropped chromosome cannot linger.
    # ``comparison-summary.json`` also matches the wildcard, so exclude it: it is
    # the last thing written, and deleting it here would lose the previous
    # summary without replacing it if this run fails part way through.
    for stale in shard_dir.glob("comparison-*.json"):
        if stale.name != SHARD_SUMMARY_FILE:
            stale.unlink()
    statuses, index, seen = {}, {}, {"reference": 0, "candidate": 0}
    with tempfile.TemporaryDirectory(prefix=".shard-", dir=shard_dir) as scratch:
        for chrom in order:
            staged, raw = [], []
            for side, ((base, _), buckets) in enumerate(zip(arms, grouped)):
                raw.append(buckets.get(chrom, []))
                seen[("reference", "candidate")[side]] += len(raw[-1])
                directory = Path(scratch) / f"{side}-{chrom}"
                write_json(directory / "scientific.json", {"schema_version": 2,
                           "records": _shard_records(base, raw[-1])})
                staged.append(directory)
            if chrom == SHARD_GLOBAL and not any(raw):
                # Nothing on either side means nothing is dropped; the coverage
                # assertion below still proves that.
                continue
            report = compare_runs(*staged)
            absent = [arm for arm, held in zip(("reference", "candidate"), raw) if not held]
            if absent:
                report["status"] = "MISSING"
                report["missing_from"] = absent
                report["first_divergence"] = {
                    "reason": f"shard {chrom} absent from " + "/".join(absent)}
            destination = shard_dir / f"comparison-{chrom}.json"
            write_json(destination, report)
            statuses[chrom] = report["status"]
            index[chrom] = {"path": str(destination),
                            "reference_tasks": report["reference_tasks"],
                            "candidate_tasks": report["candidate_tasks"],
                            "status": report["status"]}
    # Review Focus 5: a shard scheme that silently omits a chromosome reports a
    # false green. Every input record must be claimed by exactly one shard,
    # including the global one, on both arms.
    if seen != covered:
        raise AssertionError(f"shards covered {seen} but inputs hold {covered}")
    total_reference = sum(item["reference_tasks"] for item in index.values())
    total_candidate = sum(item["candidate_tasks"] for item in index.values())
    if all(status == "EXACT_PASS" for status in statuses.values()):
        status = "EXACT_PASS"
    elif all(status in PASS for status in statuses.values()):
        status = "NUMERIC_TOLERANCE_PASS"
    else:
        status = "FAIL"
    summary = {"status": status, "numeric_atol": ATOL, "numeric_rtol": RTOL,
               "shards": index, "total_reference_tasks": total_reference,
               "total_candidate_tasks": total_candidate,
               "shard_dir": str(shard_dir)}
    write_json(shard_dir / SHARD_SUMMARY_FILE, summary)
    return summary


def export_sources(destination, *, current_root=None, repo=REPO):
    """Freeze only Python sources and seed text; never materialize historic data."""
    destination = safe_output(destination)
    destination.mkdir(parents=True, exist_ok=False)
    current_root = Path(current_root or repo)
    paths = subprocess.check_output(["git", "ls-tree", "-r", "--name-only",
        REFERENCE_COMMIT, "--", str(CODE_SUBDIR)], cwd=repo, text=True).splitlines()
    paths = [path for path in paths if path.endswith(".py") or Path(path).name == "gen_louvain_100_seeds.txt"]
    manifests = {}
    for arm in ("reference", "current"):
        target = destination / arm
        target.mkdir()
        hashes = {}
        arm_paths = paths if arm == "reference" else sorted(
            str(item.relative_to(current_root)) for item in (current_root / CODE_SUBDIR).iterdir()
            if item.suffix == ".py" or item.name == "gen_louvain_100_seeds.txt")
        for path in arm_paths:
            data = subprocess.check_output(["git", "show", f"{REFERENCE_COMMIT}:{path}"], cwd=repo) if arm == "reference" else (current_root / path).read_bytes()
            name = Path(path).name
            (target / name).write_bytes(data)
            hashes[name] = hashlib.sha256(data).hexdigest()
        if "gen_louvain_100_seeds.txt" not in hashes:
            raise ValueError(f"seed table missing from {arm}")
        manifests[arm] = {"path": str(target), "sha256": hashes, "compatibility_patches": []}
    write_json(destination / "sources.json", manifests)
    return manifests


def crop_mcool(source_uri, output, regions, resolution=4000):
    """Preserve all selected bins and explicitly stored cis/trans integer counts."""
    import cooler
    import numpy as np
    import pandas as pd
    output = safe_output(output)
    if output.exists():
        raise FileExistsError(f"refusing to overwrite crop: {output}")
    clr = cooler.Cooler(source_uri)
    if clr.binsize != resolution or clr.storage_mode != "symmetric-upper":
        raise ValueError("crop requires the requested resolution and symmetric-upper storage")
    if len({region[0] for region in regions}) != len(regions):
        raise ValueError("only one selected interval per chromosome is supported")
    ordered = sorted(regions, key=lambda region: list(clr.chromnames).index(region[0]))
    selected, original_ids, selections = [], [], []
    for chrom, start, end in ordered:
        if start < 0 or end <= start or int(clr.chromsizes[chrom]) < end:
            raise ValueError(f"invalid or short source region: {(chrom, start, end)}")
        lo, hi = clr.extent((chrom, start, end))
        bins = clr.bins()[lo:hi]
        if len(bins) != (end - start) // resolution or int(bins.iloc[0]["start"]) != start or int(bins.iloc[-1]["end"]) != end:
            raise ValueError("crop intervals must align to full source bins")
        selected.append(bins.reset_index(drop=True))
        original_ids.extend(range(lo, hi))
        selections.append((chrom, start, end))
    bins = pd.concat(selected, ignore_index=True)
    mapping = {old: new for new, old in enumerate(original_ids)}
    selector = clr.matrix(balance=False, as_pixels=True, join=False)
    blocks, provenance = [], []
    for i, left in enumerate(selections):
        for right in selections[i:]:
            pixels = selector.fetch(left, right)[["bin1_id", "bin2_id", "count"]].copy()
            # Some selectors reconstruct both halves of a cis rectangle.
            pixels = pixels[(pixels.bin1_id <= pixels.bin2_id) & pixels.bin1_id.isin(mapping) & pixels.bin2_id.isin(mapping)]
            if pixels.duplicated(["bin1_id", "bin2_id"]).any():
                raise ValueError("duplicate source pixel")
            if not np.issubdtype(pixels["count"].dtype, np.integer):
                raise ValueError("raw source counts must be integers")
            provenance.append({"left": list(left), "right": list(right), "pixels": len(pixels),
                "sha256": hashlib.sha256(pixels.to_numpy().tobytes()).hexdigest(),
                "count_sum": int(pixels["count"].sum())})
            pixels["bin1_id"] = pixels.bin1_id.map(mapping).astype("int64")
            pixels["bin2_id"] = pixels.bin2_id.map(mapping).astype("int64")
            blocks.append(pixels)
    pixels = pd.concat(blocks, ignore_index=True).sort_values(["bin1_id", "bin2_id"], kind="stable").reset_index(drop=True)
    if pixels.duplicated(["bin1_id", "bin2_id"]).any():
        raise ValueError("duplicate mapped pixel")
    output.parent.mkdir(parents=True, exist_ok=True)
    target_uri = f"{output}::/resolutions/{resolution}"
    cooler.create_cooler(target_uri, bins, pixels, ordered=True, dtypes={"count": pixels["count"].dtype},
                         metadata={"source_uri": source_uri, "regions": regions, "raw_only": True})
    cropped = cooler.Cooler(target_uri)
    copied_bins, copied_pixels = cropped.bins()[:], cropped.pixels()[:]
    pd.testing.assert_frame_equal(copied_bins, bins, check_dtype=False, check_categorical=False)
    pd.testing.assert_frame_equal(copied_pixels, pixels, check_dtype=True)
    result = {"source_uri": source_uri, "input_uri": target_uri, "resolution": resolution,
        "regions": [list(region) for region in ordered], "n_bins": len(bins), "n_pixels": len(pixels),
        "bin_mapping": [{"old": int(old), "new": int(new)} for old, new in mapping.items()],
        "blocks": provenance, "sha256": sha256(output), "size_bytes": output.stat().st_size,
        "count_dtype": str(pixels["count"].dtype), "balanced": False}
    write_json(output.with_suffix(".provenance.json"), result)
    return result


def runtime_info(interpreter, *, science=False):
    """Probe the interpreter actually used, rather than the controller process."""
    executable = Path(interpreter).expanduser().absolute()
    if not executable.is_file():
        raise ValueError("runtime interpreter does not exist: " + str(executable))
    # Keep the venv symlink path when launching: resolving it would select the
    # base interpreter's packages and silently bypass the requested environment.
    probe = """import json, sys, platform, importlib.metadata as md
packages = {}
for name in ('numpy', 'scipy', 'cooler', 'pandas', 'PyYAML', 'matplotlib', 'scikit-learn', 'h5py', 'joblib', 'threadpoolctl', 'snakemake', 'snakemake-executor-plugin-cluster-generic'):
    try:
        distribution = md.distribution(name)
        files = distribution.files or []
        import hashlib
        digest = hashlib.sha256()
        for item in sorted(files, key=str):
            path = distribution.locate_file(item)
            if path.is_file() and (path.suffix in ('.py', '.so', '.pyd') or '.so.' in path.name):
                digest.update(str(item).encode())
                digest.update(path.read_bytes())
        packages[name] = {'version': distribution.version, 'files_sha256': digest.hexdigest()}
    except md.PackageNotFoundError:
        packages[name] = None
print(json.dumps({'python': sys.version, 'executable': sys.executable, 'architecture': platform.machine(), 'packages': packages}))
"""
    info = json.loads(subprocess.check_output([str(executable), "-c", probe], text=True))
    info["binary_sha256"] = sha256(executable)
    if science and any(info["packages"][name] is None for name in ("numpy", "scipy", "cooler", "pandas", "PyYAML", "scikit-learn", "h5py")):
        raise ValueError("scientific interpreter lacks required packages")
    return info


def environment_info():
    return runtime_info(sys.executable, science=True)


def original_window_plan(code_dir, chrom, n_bins, settings):
    """Execute the original process4 planner with an inert MatrixMake recorder.

    Only the frozen original function is compiled. No source imports, counts,
    random draws or numeric kernels execute while deriving required coverage.
    """
    source = Path(code_dir) / "slice_genomic_coordinates_genomewide_majregv.py"
    tree = ast.parse(source.read_text())
    function = next(item for item in tree.body if isinstance(item, ast.FunctionDef) and item.name == "process4")
    groups = {}
    class RecordedMatrix:
        def __init__(self, *args):
            names = ("start", "stop", "first", "last", "number", "region", "logged", "stride", "overlap", "qnorm")
            self.window = dict(zip(names, args[2:12]))
            self.window["final_start"] = args[13]
            self.current_char_counts = 0
        def save(self, name, *_):
            identifier = name.split("_", 1)[0] if "_" not in chrom else name[:name.index("_", len(chrom))]
            group = groups.setdefault(identifier, {"id": identifier, "chrom": chrom, "windows": []})
            group["windows"].append(self.window)
    class Floor:
        floor = staticmethod(math.floor)
    namespace = {"np": Floor, "MatrixMake": RecordedMatrix, "print": lambda *_: None}
    exec(compile(ast.Module(body=[function], type_ignores=[]), str(source), "exec"), namespace)
    overlap = int(settings["overlap"])
    stride = int(settings["region_size"]) - overlap if "region_size" in settings else int(settings["stride"])
    if stride <= 0:
        raise ValueError("invalid original window stride")
    _, terminal = namespace["process4"]((chrom, "bed", "counts", "sample", overlap, stride,
        settings["logged"], n_bins, settings.get("qnorm", "False"), "tag"))
    for index in range(1, terminal + 1):
        identifier = chrom + "." + str(index)
        groups.setdefault(identifier, {"id": identifier, "chrom": chrom, "windows": []})
    return sorted(groups.values(), key=lambda row: int(row["id"].rsplit(".", 1)[1]))


def source_mcool_path(uri):
    """The on-disk file behind a cooler URI; never the resolution group itself."""
    return Path(str(uri).split("::", 1)[0])


def mcool_identity(uri):
    """Cheap source identity: stat plus the chromosome table, never a content read.

    The input mcool is tens of gigabytes. Only its file metadata and the small
    ``chroms``/``length`` arrays are touched, so this stays usable on the login
    node and cannot be mistaken for a content hash.
    """
    import cooler
    path = source_mcool_path(uri).resolve()
    stat = path.stat()
    lengths = {str(name): int(length) for name, length in cooler.Cooler(str(uri)).chromsizes.items()}
    normalized = "".join(f"{name}\t{length}\n" for name, length in lengths.items())
    identity = {"path": str(path), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns,
                "n_chroms": len(lengths),
                "chrom_sizes_sha256": hashlib.sha256(normalized.encode()).hexdigest()}
    return identity, list(lengths)


def crop_path(root, cfg):
    """Cropped-input location for a region-limited experiment; sample derived."""
    return Path(root) / "inputs" / f"{cfg['sample']}.{cfg['resolution']}.crop.mcool"


def prepare_manifest_only(config, experiment=None):
    """Build the experiment manifest from configuration alone.

    No file is written, no mcool is cropped, no source is exported and no
    compute node is required. Side effects belong to ``prepare``; this function
    exists so the manifest contract for any genome can be tested on a login node.
    """
    import yaml
    from tad_from_mcool import effective_d_config
    config = Path(config).resolve()
    cfg = yaml.safe_load(config.read_text())
    base_cfg = yaml.safe_load((REPO / cfg["base_config"]).read_text())
    tad = base_cfg["tad"]
    if (cfg["signal"] != "raw"
            or cfg["total_cpus"] != cluster.TOTAL_CPU_BUDGET or cfg["controller_cpus"] != cluster.CONTROLLER_CPUS):
        raise ValueError(f"experiment config total_cpus/controller_cpus must match the {cluster.TOTAL_CPU_BUDGET}-CPU budget")
    worker_cpus = cluster.worker_budget("cluster")
    if isinstance(cfg["batch_cpus"], bool) or not isinstance(cfg["batch_cpus"], int):
        raise ValueError(f"batch_cpus={cfg['batch_cpus']!r} must be an integer within the "
                         f"{worker_cpus}-CPU worker budget, not {type(cfg['batch_cpus']).__name__}")
    if not 1 <= cfg["batch_cpus"] <= worker_cpus:
        raise ValueError(
            f"batch_cpus={cfg['batch_cpus']} must be within the {worker_cpus}-CPU worker budget "
            f"(total_cpus={cluster.TOTAL_CPU_BUDGET} minus controller_cpus={cluster.CONTROLLER_CPUS}); "
            "the settings file and the R arm both take their processor count from batch_cpus")
    if effective_d_config(tad["d"], int(cfg["resolution"]))["num_part"] != 20:
        raise ValueError("this experiment requires num_part=20 at its resolution")
    whole_genome = bool(cfg.get("whole_genome"))
    manifest = {"schema_version": 1, "sample": cfg["sample"], "signal": cfg["signal"],
        "resolution": cfg["resolution"], "reference_commit": REFERENCE_COMMIT,
        "total_cpus": cluster.TOTAL_CPU_BUDGET, "controller_cpus": cluster.CONTROLLER_CPUS,
        "numeric_atol": ATOL, "numeric_rtol": RTOL, "d_config": tad["d"],
        "batch_cpus": cfg["batch_cpus"], "batch_size": cfg["batch_size"],
        "config_path": str(config), "config_sha256": sha256(config),
        "science_python": cfg.get("science_python", cfg.get("python", sys.executable)),
        "workflow_python": cfg.get("workflow_python", sys.executable)}
    if whole_genome:
        # Consume the source mcool as-is. Downstream derives chromosome order,
        # lengths and superregions from it, so no region list is written here.
        manifest["whole_genome"] = True
        manifest["input_uri"] = cfg["source_uri"]
        if source_mcool_path(cfg["source_uri"]).is_file():
            identity, chrom_order = mcool_identity(cfg["source_uri"])
            manifest["input_identity"] = identity
            manifest["chrom_order"] = chrom_order
    else:
        manifest["regions"] = cfg["regions"]
        manifest["chrom_order"] = [region[0] for region in cfg["regions"]]
        if experiment is not None:
            manifest["input_uri"] = f"{crop_path(Path(experiment).parent, cfg)}::/resolutions/{cfg['resolution']}"
    if experiment is not None:
        manifest["experiment_path"] = str(experiment)
        manifest["run_root"] = str(Path(experiment).parent / "N/stages")
        manifest["settings_path"] = str(Path(experiment).parent / f"settings_{cfg['sample']}.{cfg['signal']}.txt")
        manifest["code_dir"] = str(Path(experiment).parent / "sources/current")
        manifest["development_base_dir"] = str(Path(experiment).parent / "sources/current")
    for key in ("candidate_command", "cluster_command", "reference_cluster_command", "scheduling_only_args"):
        if key in cfg:
            manifest[key] = cfg[key]
    return manifest


def prepare(config, experiment):
    """Materialize the manifest and its frozen inputs; the only side-effect path."""
    require_compute_node()
    import yaml
    from tad_from_mcool import render_settings
    experiment = safe_output(experiment)
    root = experiment.parent
    if experiment.exists() or root.exists() and any(root.iterdir()):
        raise FileExistsError(f"experiment directory is not empty: {root}")
    manifest = prepare_manifest_only(config, experiment)
    cfg = yaml.safe_load(Path(manifest["config_path"]).read_text())
    # Reject an unreadable source before any directory exists, so a failed
    # attempt cannot trip the "experiment directory is not empty" guard next time.
    if manifest.get("whole_genome") and "input_identity" not in manifest:
        raise ValueError(f"whole-genome source is not readable: {cfg['source_uri']}")
    tad = yaml.safe_load((REPO / cfg["base_config"]).read_text())["tad"]
    root.mkdir(parents=True, exist_ok=True)
    snapshots = export_sources(root / "sources", current_root=REPO / cfg.get("current_snapshot", "."))
    if manifest.get("whole_genome"):
        # The source is the input: identity is the manifest's stat record, never a content hash.
        input_hashes = {"mcool": None}
        provenance = None
    else:
        started = time.monotonic()
        cropped = crop_mcool(cfg["source_uri"], crop_path(root, cfg), cfg["regions"], cfg["resolution"])
        cropped["preparation_wall_seconds"] = time.monotonic() - started
        if "expected_bins" in cfg and cropped["n_bins"] != int(cfg["expected_bins"]):
            raise ValueError(f"cropped input must contain exactly {cfg['expected_bins']} bins")
        manifest["input_uri"] = cropped["input_uri"]
        manifest["chrom_order"] = [region[0] for region in cropped["regions"]]
        input_hashes = {"mcool": cropped["sha256"]}
        provenance = cropped
    settings_path = root / f"settings_{cfg['sample']}.{cfg['signal']}.txt"
    render_settings(settings_path, sample=cfg["sample"], resolution=cfg["resolution"], d_config=tad["d"],
        bad_region_bed="None", badregionfilter=tad["badregionfilter"], excluded_chromosomes=tad["excluded_chromosomes"],
        processors=manifest["batch_cpus"], bed_file=f"{cfg['sample']}.bed",
        counts_file=f"{cfg['sample']}.{cfg['signal']}.interactions")
    settings = dict(line.split("\t", 1) for line in settings_path.read_text().splitlines())
    # This tiny source module has no science imports. Execute from frozen R.
    namespace = {"__name__": "frozen_create_tags"}
    exec(compile((Path(snapshots["reference"]["path"]) / "create_tags.py").read_text(), "create_tags.py", "exec"), namespace)
    tags = list(namespace["create_tags"](str(settings_path)))[:4]
    manifest.update({"settings": settings, "settings_path": str(settings_path),
        "settings_sha256": sha256(settings_path), "tags": tags,
        "input_hashes": input_hashes, "input_provenance": provenance,
        "reference_code_dir": snapshots["reference"]["path"],
        "development_base_dir": snapshots["current"]["path"], "source_hashes": snapshots,
        "environment": environment_info(),
        "seed_file_hash": snapshots["reference"]["sha256"]["gen_louvain_100_seeds.txt"],
        "wrapper_hashes": {name: sha256(REPO / "scripts" / name) for name in
            ("benchmark_3dnetmod_staged.py", "tad_from_mcool.py", "run_3dnetmod.py", "tad_boundaries.py")},
        "created_utc": datetime.now(timezone.utc).isoformat()})
    # Candidate uses the optimized implementation including the new stage entries.
    # Preserve the pre-change snapshot separately; freeze the actual N for execution.
    candidate = root / "sources/candidate"
    candidate.mkdir()
    for item in (REPO / "scripts/staged_backend/python3_3dnetmod").iterdir():
        if item.suffix == ".py" or item.name == "gen_louvain_100_seeds.txt":
            shutil.copyfile(item, candidate / item.name)
    manifest["code_dir"] = str(candidate)
    manifest["source_hashes"]["candidate"] = {"path": str(candidate), "sha256": {
        item.name: sha256(item) for item in sorted(candidate.iterdir())}, "compatibility_patches": []}
    manifest["execution_hashes"] = {str(path.relative_to(REPO)): sha256(path) for path in (
        REPO / "scripts/run_3dnetmod_staged.py", REPO / "scripts/tad_window_inputs.py", REPO / "rules/tad_staged.smk",
        REPO / "scripts/run_tad_staged_benchmark.sh", REPO / "scripts/tad_staged_cluster.py",
        REPO / "scripts/observe_tad_resources.py", REPO / "scripts/report_tad_resources.py",
        REPO / "config/dsub_submit_tad.sh", REPO / "scripts/submit_tad_job.py", REPO / "config/dsub_status.sh",
        REPO / "Snakefile", REPO / "rules/tad.smk", REPO / "rules/tad_staged_main.smk", REPO / "rules/tad_staged_core.smk",
        REPO / "scripts/prepare_tad_staged.py", REPO / "scripts/tad_staged_production.py",
        REPO / "scripts/tad_staged_public.py", REPO / "scripts/tad_config.py",
        REPO / "scripts/tad_staged_config.py") if path.is_file()}
    import cooler
    crop = cooler.Cooler(manifest["input_uri"])
    manifest["superregions"] = [item for chrom in manifest["chrom_order"] for item in
        original_window_plan(manifest["reference_code_dir"], chrom,
            int(crop.extent(chrom)[1] - crop.extent(chrom)[0]), settings)]
    if not any(item["windows"] for item in manifest["superregions"]):
        raise ValueError("original plan contains no scientific windows")
    manifest["runtimes"] = {"science": runtime_info(manifest["science_python"], science=True),
                             "workflow": runtime_info(manifest["workflow_python"])}
    write_json(experiment, manifest)
    return manifest


def execution_env(code_dir, output_dir):
    output_dir = safe_output(output_dir)
    env = os.environ.copy()
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[name] = "1"
    env.update(PYTHONDONTWRITEBYTECODE="1", PY3_CODEDIR=str(code_dir),
               PY3_OUTDIR=str(output_dir), PY3_RUNDIR=str(output_dir), PYTHONPATH=str(code_dir))
    for key, leaf in (("XDG_CACHE_HOME", "cache"), ("MPLCONFIGDIR", "matplotlib"), ("TMPDIR", "tmp")):
        path = output_dir / ".runtime" / leaf
        path.mkdir(parents=True, exist_ok=True)
        env[key] = str(path)
    return env


@lru_cache(maxsize=4)
def trace_runtime_info(interpreter):
    return runtime_info(interpreter, science=True)


def install_scientific_trace(trace_dir):
    """Read-only profiling of original function calls; does not consume randomness.

    Install before launching a driver. Unix fork workers inherit the profiler.
    Paths, process IDs and completion ordering are absent from scientific keys.
    The same helper must be used in R and N, and only in validation runs.
    """
    import numpy as np
    trace_dir = Path(trace_dir).resolve()
    trace_dir.mkdir(parents=True, exist_ok=True)
    counters, pending = {}, {}
    actual_runtime = trace_runtime_info(sys.executable)
    assignment = "assign_sorted_communities_gen_louvain"
    observed = {assignment, "calculate_modularity", "consensus_partition", "find_bad_regions", "find_max_gamma", "HSVM",
                "GPS", "MMCP", "determine_max_gamma_per_region", "modularity_maximization", "__init__", "genlouvain"}
    code_dir = Path(os.environ["PY3_CODEDIR"]).resolve()

    def context(frame):
        current = frame
        phase, chrom, region = "", "", ""
        while current:
            name, local = current.f_code.co_name, current.f_locals
            if name == "determine_max_gamma_per_region" and local.get("elements"):
                chrom = str(local["elements"][1])
                region = str(local["elements"][2])
            if name == "__init__" and "number" in local:
                chrom = str(local["region"])[3:]
                region = str(local["region"]) + str(local["number"]).zfill(5)
                phase = "preprocess"
                break
            if not region:
                for key in ("region", "inst"):
                    if isinstance(local.get(key), str):
                        region = local[key]
                        break
            if not chrom:
                for key in ("chr", "chrom"):
                    if isinstance(local.get(key), str):
                        chrom = local[key]
                        break
            if name in {"GPS", "MMCP", "determine_max_gamma_per_region", "find_bad_regions", "find_max_gamma", "HSVM"}:
                phase = name
                if not region and name in {"GPS", "MMCP"}:
                    region = str(local["chr"])
                break
            current = current.f_back
        return phase, chrom.split(".", 1)[0], region

    def encode(value):
        if isinstance(value, np.ndarray):
            return {"dtype": str(value.dtype), "shape": list(value.shape), "values": value.tolist()}
        if isinstance(value, np.generic):
            return value.item()
        if isinstance(value, dict):
            return {str(key): encode(item) for key, item in value.items()}
        if isinstance(value, (tuple, list)):
            return [encode(item) for item in value]
        return value

    def profiler(frame, event, result):
        if event not in {"call", "return"}:
            return
        name = frame.f_code.co_name
        if name not in observed:
            return
        if name == "__init__" and type(frame.f_locals.get("self")).__name__ != "MatrixMake":
            return
        if Path(frame.f_code.co_filename).resolve().parent != code_dir:
            return
        if event == "call":
            local = frame.f_locals
            phase, chrom, region = context(frame)
            identity = (phase, chrom, region, name)
            index = counters.get(identity, 0)
            counters[identity] = index + 1
            task = ["trace", *identity, index]
            record = {"task": task, "kind": "exact", "value": {}}
            if name in {assignment, "calculate_modularity"}:
                data = record["value"]
                for key in ("A", "P"):
                    array = np.asarray(local[key])
                    data[key] = {"dtype": str(array.dtype), "shape": list(array.shape),
                                 "sha256": hashlib.sha256(array.tobytes()).hexdigest()}
                data["gamma"] = float(local["resolution"])
                if name == assignment:
                    data.update(num_part=int(local["num_part"]), seeds=[int(seed) for seed in local["seeds"]],
                                seed_start=int(local["seed_count"]))
                else:
                    data["seed"] = int(local["seed"])
            if name == "HSVM":
                record["value"]["community_input"] = encode(local["community_dict"])
            elif name == "consensus_partition":
                record["value"]["level_blocks"] = {str(gamma): {"dtype": str(np.asarray(array).dtype),
                    "shape": list(np.asarray(array).shape), "sha256": hashlib.sha256(np.asarray(array).tobytes()).hexdigest()}
                    for gamma, array in local["level_blocks"].items()}
            if name == "genlouvain":
                current = frame.f_back
                while current and id(current) not in pending:
                    current = current.f_back
                parent = pending.get(id(current), {}) if current else {}
                record["value"].update(seed=int(local["seed"]), parent_task=parent.get("task"))
            if name in {"GPS", "MMCP"}:
                record["value"]["superregion"] = str(local["chr"])
            elif name == "modularity_maximization":
                record["value"]["seed_start"] = int(local["seed_count"])
            elif name == "__init__":
                record["value"]["window"] = {key: encode(local[key]) for key in
                    ("start", "stop", "first", "last", "number", "region", "logged", "stride", "overlap", "qnorm", "final_start")}
            pending[id(frame)] = record
        elif event == "return":
            record = pending.pop(id(frame), None)
            if record is None:
                return
            task = record["task"]
            key = hashlib.sha256(json.dumps(task).encode()).hexdigest()
            index_file = trace_dir / (key + ".json")
            if index_file.exists():
                raise RuntimeError(f"duplicate scientific trace task: {task}")
            records = [record]
            if name in {assignment, "calculate_modularity", "genlouvain"} and result is not None:
                if name == assignment:
                    ci, q, seed_end = result
                    record["value"]["seed_end"] = int(seed_end)
                elif name == "genlouvain":
                    ci, q = result
                else:
                    q, ci = result
                for field, array, kind in (("Ci", ci, "exact"), ("Q", q, "diagnostic")):
                    path = trace_dir / f"{key}.{field}.npy"
                    np.save(path, array, allow_pickle=False)
                    records.append({"task": task + [field], "kind": kind,
                                    "path": str(path), "format": "npy", "sha256": sha256(path)})
            else:
                local = frame.f_locals
                if name == "__init__":
                    path = trace_dir / f"{key}.matrix.npy"
                    np.save(path, local["self"].Heatmap, allow_pickle=False)
                    records.append({"task": task + ["matrix"], "kind": "exact",
                                    "path": str(path), "format": "npy", "sha256": sha256(path)})
                elif name in {"GPS", "MMCP"}:
                    record["value"].update(active_windows=list(local.get("counts_as_arrays", {})),
                        gammas=encode(local.get("gammas_finer", {}) if name == "GPS" else
                            {region: list(gammas) for region, gammas in local.get("communities_dict", {}).items()}),
                        consensus_windows=list(local.get("consensus_dict", {})),
                        plateau_gammas=encode(local.get("plateau_gammas", {})),
                        continuation=encode(local.get("continuation")), max_gamma=encode(local.get("max_gamma")))
                elif name == "determine_max_gamma_per_region":
                    record["value"].update(gamma_count=len(local.get("counterlist", [])),
                        num_rand=int(local["settings"].get("num_rand", 1)))
                elif name == "modularity_maximization":
                    record["value"].update(gammas=encode(local.get("gammas", [])),
                        seed_end=int(local["seed_count"]), num_part=int(local["settings"].get("num_part", 20)))
                elif name == "find_bad_regions":
                    record["value"].update(good_windows=encode(local.get("unique_good_regions", [])),
                        bad_windows=encode(local.get("unique_bad_regions", [])),
                        all_windows=encode(local.get("unique_regions", [])))
                elif name == "find_max_gamma":
                    record["value"]["candidates"] = encode(local.get("dist_regions_of_interest", []))
                elif name == "HSVM":
                    record["value"].update(superregions=list(local.get("community_dict", {})),
                        sizes=encode(local.get("sizes", [])), variance_settings=encode(local.get("variance_settings", [])),
                        final_communities=encode(local.get("final_communities", {})),
                        variance_distributions=encode(local.get("variance_distributions", {})),
                        var_thresholds=encode(local.get("var_thresholds", {})),
                        thresholded_communities=encode(local.get("thresholded_communities", {})),
                        total_merged_communities=encode(local.get("total_merged_communities", [])))
                if name not in {"__init__", "modularity_maximization"}:
                    record["value"]["result"] = encode(result)
                settings = frame.f_locals.get("settings", {})
                record["value"]["settings"] = {key: encode(value) for key, value in settings.items() if key != "processors"}
            write_json(index_file, {"records": records, "science_runtime": actual_runtime})
    sys.setprofile(profiler)
    return profiler


def _product_text(row, manifest):
    value = _record_value(Path(manifest.get("run_root", REPO)), row)
    return value.decode("utf-8") if isinstance(value, bytes) else value


def frozen_community_data(row, manifest):
    """Apply only the frozen original text loader, with an inert file handle."""
    from io import StringIO
    source = Path(manifest["reference_code_dir"]) / "load_community_dict.py"
    tree = ast.parse(source.read_text())
    function = next(item for item in tree.body if isinstance(item, ast.FunctionDef) and item.name == "load_community_dict")
    text = _product_text(row, manifest)
    if not isinstance(text, str):
        raise ValueError("community product must contain original text rows")
    namespace = {"open": lambda *_: StringIO(text)}
    exec(compile(ast.Module(body=[function], type_ignores=[]), str(source), "exec"), namespace)
    return namespace["load_community_dict"]("frozen-community-product")


def scientific_coverage(records, manifest):
    """Require every original planned window and independently emitted outcome.

    Controller records establish applicable gamma/window/seed work; leaf records
    alone cannot establish completeness. The original contract is frozen by
    verify and later paired/cluster inventories must cover its persistent set.
    """
    errors, skips = [], []
    settings = manifest.get("settings", {})
    if not settings:
        errors.append("missing scientific settings for coverage contract")
    plan = manifest.get("superregions", [])
    traces = [row for row in records if isinstance(row["task"], list) and
              len(row["task"]) == 6 and row["task"][0] == "trace"]
    trace_by_name, seed_children, selected = {}, {}, {}
    for row in traces:
        trace_by_name.setdefault(row["task"][4], []).append(row)
        if row["task"][4] == "genlouvain":
            key = json.dumps(row["value"].get("parent_task"), separators=(",", ":"))
            seed_children.setdefault(key, []).append(row)
    def select(name, *, chrom=None, region=None, phase=None):
        identity = (name, chrom, region, phase)
        if identity not in selected:
            selected[identity] = [row for row in trace_by_name.get(name, []) if
                (chrom is None or row["task"][2] == chrom) and
                (region is None or row["task"][3] == region) and
                (phase is None or row["task"][1] == phase)]
        return selected[identity]
    def one(name, **where):
        rows = select(name, **where)
        if len(rows) != 1:
            errors.append(f"expected one {name} {where}, observed {len(rows)}")
            return {}
        return rows[0].get("value", {})
    def windows(values):
        result = []
        for item in values:
            if isinstance(item, dict):
                result.extend(key for key in item if str(key).startswith("HiC"))
            elif isinstance(item, (list, tuple)) and item:
                if isinstance(item[0], dict):
                    result.extend(item[0])
                elif str(item[0]).startswith("HiC"):
                    result.append(item[0])
        return result
    if not plan or not any(group["windows"] for group in plan):
        errors.append("missing/nonempty original window plan")
    expected_windows = {}
    record_map = {json.dumps(row["task"], separators=(",", ":")): row for row in records}
    keys = set(record_map)
    array_cache = {}
    def array_for(task):
        import numpy as np
        key = json.dumps(task, separators=(",", ":"))
        if key not in array_cache:
            array_cache[key] = np.asarray(_record_value(Path(manifest.get("run_root", REPO)), record_map[key]))
        return array_cache[key]
    planned_shapes = {}
    for group in plan:
        if not group["windows"]:
            skips.append({"stage": "preprocess", "superregion": group["id"], "reason": "original-empty-window-group"})
            continue
        for suffix in ("final.bed", "finalpvalues.counts"):
            name = group["id"] + "_" + manifest["sample"] + "_" + manifest["tags"][0] + suffix
            if json.dumps(["preprocess", name], separators=(",", ":")) not in keys:
                errors.append("missing original preprocess product: " + name)
        for window in group["windows"]:
            region = window["region"] + str(window["number"]).zfill(5)
            expected_windows[region] = group
            planned_shapes[region] = int(window["stop"]) - int(window["start"]) + 1
            value = one("__init__", chrom=group["chrom"], region=region, phase="preprocess")
            if value.get("window") != window:
                errors.append("original constructor differs/missing: " + region)
    actual_matrix_windows = [row["task"][3] for row in select("__init__", phase="preprocess")]
    if sorted(actual_matrix_windows) != sorted(expected_windows):
        errors.append("preprocess constructor window set differs from original plan")
    all_community_products = [row for row in records if isinstance(row["task"], list) and
        row["task"][:4] == ["product", "MMCP", "unique_communities", "results_files"]]
    community_order = sorted(row["task"][-1] for row in all_community_products)
    lengths = {}
    for row in all_community_products:
        try:
            count = sum(bool(line) and not line.startswith("#") for line in _product_text(row, manifest).splitlines())
            lengths[row["task"][-1]] = 8 if count == 1 else count
        except (OSError, ValueError, KeyError, TypeError, AttributeError) as error:
            errors.append("invalid MMCP community product: " + str(error))
            lengths[row["task"][-1]] = 0
    last_length, prevent_inf_loop = 0, 0
    while community_order and last_length < 3:
        last_length = lengths[community_order[-1]]
        community_order.insert(0, community_order.pop())
        if prevent_inf_loop > len(community_order):
            break
        prevent_inf_loop += 1
    scopes = {"preprocess": set(expected_windows), "GPS": set(), "MMCP": set(), "determine_max_gamma_per_region": set()}
    for chrom in manifest["chrom_order"]:
        planned = [name for name, group in expected_windows.items() if group["chrom"] == chrom]
        qc = one("find_bad_regions", chrom=chrom)
        good = windows(qc.get("good_windows", []))
        bad = windows(qc.get("bad_windows", []))
        if sorted(good + bad) != sorted(planned) or set(good) & set(bad):
            errors.append("QC does not partition every original window: " + chrom)
        gamma = one("find_max_gamma", chrom=chrom)
        gamma_good = [region for region in good if region[-3:] != "001"]
        if not gamma_good:
            if gamma.get("result", "missing") is not None:
                errors.append("no-good-regions skip lacks original None outcome: " + chrom)
            skips.append({"stage": "gps-mmcp", "chrom": chrom, "reason": "original-no-good-regions"})
            continue
        if gamma.get("result") is None:
            errors.append("good chromosome omitted max-gamma result: " + chrom)
        # Original find_max_gamma selects all good windows or five evenly spaced.
        chosen = gamma_good if len(gamma_good) <= 5 else [gamma_good[int(math.floor(index * len(gamma_good) / 5))] for index in range(5)]
        if windows(gamma.get("candidates", [])) != chosen:
            errors.append("max-gamma candidate selection incomplete: " + chrom)
        scopes["determine_max_gamma_per_region"].update(chosen)
        for region in chosen:
            value = one("determine_max_gamma_per_region", chrom=chrom, region=region)
            leaves = select("calculate_modularity", chrom=chrom, region=region, phase="determine_max_gamma_per_region")
            count = value.get("gamma_count", 0)
            repeats = 1 + value.get("num_rand", 1)
            expected_gammas, current = [], 0.0
            for index in range(count):
                expected_gammas.extend([current] * repeats)
                current += 0.1
            actual_gammas = [row["value"].get("gamma") for row in sorted(leaves, key=lambda row: row["task"][5])]
            if count <= 0 or repeats <= 0 or actual_gammas != expected_gammas:
                errors.append("max-gamma gamma/random-repeat coverage incomplete: " + region)
        for group in [item for item in plan if item["chrom"] == chrom and item["windows"]]:
            gps_rows = [row for row in select("GPS", chrom=chrom) if row["value"].get("superregion") == group["id"]]
            mmcp_rows = [row for row in select("MMCP", chrom=chrom) if row["value"].get("superregion") == group["id"]]
            if len(gps_rows) != 1 or len(mmcp_rows) != 1:
                errors.append("missing GPS/MMCP superregion controllers: " + group["id"])
                continue
            gps, mmcp = gps_rows[0]["value"], mmcp_rows[0]["value"]
            active = [name for name, owner in expected_windows.items() if owner["id"] == group["id"] and name in good]
            scopes["GPS"].update(active)
            scopes["MMCP"].update(active)
            if sorted(gps.get("active_windows", [])) != sorted(active) and "single_gamma" not in settings:
                errors.append("GPS active-window population differs from original QC: " + group["id"])
            if sorted(mmcp.get("active_windows", [])) != sorted(active):
                errors.append("MMCP active-window population differs from original QC: " + group["id"])
            if "single_region" in settings:
                active = [name for name in active if name == settings["single_region"]]
            if sorted(mmcp.get("consensus_windows", [])) != sorted(active):
                errors.append("MMCP omitted applicable consensus window: " + group["id"])
            for region in active:
                if "single_gamma" not in settings:
                    samples = gps.get("gammas", {}).get(region)
                    expected = []
                    current, step = 0.0, float(settings.get("gamma_step", .01))
                    maximum = gps.get("max_gamma")
                    if maximum is None or step <= 0:
                        errors.append("missing/invalid GPS maximum or step: " + region)
                    else:
                        while current <= maximum:
                            expected.append(current)
                            current += step
                    leaves = select("assign_sorted_communities_gen_louvain", chrom=chrom, region=region, phase="GPS")
                    if not expected or samples != expected or [row["value"].get("gamma") for row in sorted(leaves, key=lambda row: row["task"][5])] != expected:
                        errors.append("GPS gamma sweep incomplete: " + region)
                value = one("modularity_maximization", chrom=chrom, region=region, phase="MMCP")
                gammas = [float(settings["single_gamma"])] if "single_gamma" in settings else gps.get("plateau_gammas", {}).get(region)
                leaves = sorted(select("assign_sorted_communities_gen_louvain", chrom=chrom, region=region, phase="MMCP"), key=lambda row: row["task"][5])
                if gammas is None or value.get("gammas") != gammas or [row["value"].get("gamma") for row in leaves] != gammas:
                    errors.append("MMCP emitted gamma partition coverage incomplete: " + region)
                consensus = one("consensus_partition", chrom=chrom, region=region, phase="MMCP")
                levels = [str(gamma) for gamma in (gammas or [])]
                result = consensus.get("result", [])
                if len(result) != 2 or result[1] != region or set(result[0]) != set(levels) or set(consensus.get("level_blocks", {})) != set(levels):
                    errors.append("consensus omitted/changed original gamma levels: " + region)
                assignments_by_gamma = {str(row["value"]["gamma"]): row for row in leaves}
                for level, block in consensus.get("level_blocks", {}).items():
                    assignment = assignments_by_gamma.get(level)
                    if assignment is None:
                        errors.append("consensus block lacks original partition: " + region)
                        continue
                    array_row = next((row for row in records if row["task"] == assignment["task"] + ["Ci"]), None)
                    if array_row is None:
                        errors.append("consensus block lacks partition array: " + region)
                        continue
                    try:
                        import numpy as np
                        array = np.asarray(_record_value(Path(manifest.get("run_root", REPO)), array_row))
                        expected_block = {"dtype": str(array.dtype), "shape": list(array.shape), "sha256": hashlib.sha256(array.tobytes()).hexdigest()}
                        if block != expected_block:
                            errors.append("consensus did not consume complete original partition block: " + region)
                    except (OSError, ValueError, KeyError, TypeError) as error:
                        errors.append("invalid consensus partition block: " + str(error))
                if not gammas:
                    skips.append({"stage": "partition", "window": region, "reason": "original-empty-plateau-gammas"})
            if not active:
                skips.append({"stage": "partition", "superregion": group["id"], "reason": "original-all-windows-bad-or-unselected"})
        communities = [row for row in records if isinstance(row["task"], list) and
            row["task"][:4] == ["product", "MMCP", "unique_communities", "results_files"] and
            str(row["task"][-1]).startswith("Communities_" + chrom + ".")]
        expected_products = {}
        for group in [item for item in plan if item["chrom"] == chrom and item["windows"]]:
            group_rows = [row for row in select("MMCP", chrom=chrom) if row["value"].get("superregion") == group["id"]]
            if len(group_rows) != 1:
                continue
            value = group_rows[0]["value"]
            if value.get("consensus_windows") and value.get("continuation") != -1:
                basename = "Communities_" + group["id"] + manifest["sample"] + "_" + manifest["tags"][2] + ".txt"
                expected_products[basename] = group
        if {row["task"][-1] for row in communities} != set(expected_products):
            errors.append("missing/unplanned exact MMCP group products: " + chrom)
        if communities:
            value = one("HSVM", chrom=chrom)
            expected_input = {}
            for row in sorted(communities, key=lambda row: community_order.index(row["task"][-1])):
                if row["task"][-1] not in expected_products:
                    continue
                try:
                    loaded = frozen_community_data(row, manifest)
                    if loaded:
                        group = expected_products[row["task"][-1]]
                        expected_input[group["id"]] = loaded
                except (OSError, ValueError, KeyError, TypeError, IndexError) as error:
                    errors.append("cannot load original MMCP group population: " + str(error))
            if not _exact(value.get("community_input"), expected_input) or value.get("superregions") != list(expected_input):
                errors.append("HSVM omitted/changed original full community population: " + chrom)
            sizes = sorted(int(item) for key, item in settings.items() if key.startswith("size_s"))
            strata = {str(size) for size in sizes}
            if not sizes or value.get("sizes") != sizes or any(set(value.get(key, {})) != strata for key in
                    ("final_communities", "variance_distributions", "var_thresholds", "thresholded_communities")):
                errors.append("HSVM missing original size-stratum outcomes: " + chrom)
            products = {json.dumps(row["task"], separators=(",", ":")): row for row in records}
            stem = chrom + manifest["sample"] + "_" + manifest["tags"][3] + ".txt"
            required = (["product", "HSVM", "variance_thresholds", "Variance_thresholds_" + stem],
                        ["product", "HSVM", "variance_thresholded_communities", "unmerged", "Communities_" + stem],
                        ["product", "HSVM", "variance_thresholded_communities", "merged", "Merged_Communities_" + stem])
            found = [products.get(json.dumps(task, separators=(",", ":"))) for task in required]
            if not all(found):
                errors.append("missing original HSVM threshold/unmerged/merged products: " + chrom)
            else:
                try:
                    table = [line.split("\t") for line in _product_text(found[0], manifest).splitlines() if line and not line.startswith("#")]
                    intervals = [(0 if index == 0 else sizes[index - 1], size) for index, size in enumerate(sizes)]
                    if [(int(row[0]), int(row[1])) for row in table] != intervals or any(len(row) != 4 for row in table):
                        errors.append("HSVM threshold file omitted original size strata: " + chrom)
                    elif any(not _exact(float(row[3]), float(value.get("var_thresholds", {})[str(row[1])])) for row in table):
                        errors.append("HSVM threshold file differs from observed thresholds: " + chrom)
                    expected_unmerged = {}
                    for size in sizes:
                        for community in value.get("thresholded_communities", {}).get(str(size), []):
                            expected_unmerged.setdefault(community["region"], []).append(community)
                    if not _exact(frozen_community_data(found[1], manifest), expected_unmerged):
                        errors.append("HSVM unmerged population differs from original stratum outcomes: " + chrom)
                    expected_merged = [[str(item[key]) for key in ("chr", "start1", "start2", "stop1", "stop2")]
                                       for item in value.get("total_merged_communities", [])]
                    actual_merged = [line.split("\t") for line in _product_text(found[2], manifest).splitlines() if line and not line.startswith("#")]
                    if actual_merged != expected_merged:
                        errors.append("HSVM merged population differs from original outcome: " + chrom)
                except (OSError, ValueError, KeyError, TypeError, IndexError) as error:
                    errors.append("invalid original HSVM diagnostic products: " + str(error))
        else:
            if any(row["value"].get("continuation") != -1 and row["value"].get("consensus_windows")
                   for row in select("MMCP", chrom=chrom)):
                errors.append("HSVM skip missing independently observed no-variances outcome: " + chrom)
            skips.append({"stage": "hsvm", "chrom": chrom, "reason": "original-no-community-files"})
    phases = {"__init__": {"preprocess"}, "GPS": {"GPS"}, "MMCP": {"MMCP"},
              "find_bad_regions": {"find_bad_regions"}, "find_max_gamma": {"find_max_gamma"},
              "HSVM": {"HSVM"}, "determine_max_gamma_per_region": {"determine_max_gamma_per_region"},
              "modularity_maximization": {"MMCP"}, "consensus_partition": {"MMCP"},
              "calculate_modularity": {"determine_max_gamma_per_region"},
              "assign_sorted_communities_gen_louvain": {"GPS", "MMCP"},
              "genlouvain": {"GPS", "MMCP", "determine_max_gamma_per_region"}}
    groups = {item["id"]: item["chrom"] for item in plan if item["windows"]}
    valid_partition_parents = {json.dumps(row["task"], separators=(",", ":")) for row in traces
                               if row["task"][4] in {"calculate_modularity", "assign_sorted_communities_gen_louvain"}}
    for row in traces:
        _, phase, chrom, region, name, index = row["task"]
        if chrom not in manifest["chrom_order"] or phase not in phases.get(name, set()):
            errors.append("unknown scientific trace stage/chromosome: " + str(row["task"]))
        elif name in {"GPS", "MMCP"} and groups.get(region) != chrom:
            errors.append("unplanned scientific superregion controller: " + str(row["task"]))
        elif name not in {"GPS", "MMCP", "find_bad_regions", "find_max_gamma", "HSVM"} and (
                region not in scopes.get(phase, set()) or expected_windows.get(region, {}).get("chrom") != chrom):
            errors.append("unplanned scientific window/controller: " + str(row["task"]))
        if name == "genlouvain" and json.dumps(row["value"].get("parent_task"), separators=(",", ":")) not in valid_partition_parents:
            errors.append("detached partition seed execution: " + str(row["task"]))
    assignments = select("assign_sorted_communities_gen_louvain")
    if not assignments or not select("consensus_partition") or not select("HSVM"):
        errors.append("empty scientific workload cannot authorize timing")
    for row in traces:
        if row["task"][4] not in {"assign_sorted_communities_gen_louvain", "calculate_modularity", "__init__", "genlouvain"}:
            continue
        fields = ("matrix",) if row["task"][4] == "__init__" else ("Ci", "Q")
        for field in fields:
            task = row["task"] + [field]
            if json.dumps(task, separators=(",", ":")) not in keys:
                errors.append("missing traced scientific array: " + str(task))
        try:
            size = planned_shapes[row["task"][3]]
            if row["task"][4] == "__init__":
                if array_for(row["task"] + ["matrix"]).shape != (size, size):
                    errors.append("original MatrixMake matrix dimensions incomplete: " + str(row["task"]))
            else:
                count = row["value"].get("num_part") if row["task"][4] == "assign_sorted_communities_gen_louvain" else None
                ci_shape = (count, size) if count is not None else (size,)
                q_shape = (count,) if count is not None else ()
                if array_for(row["task"] + ["Ci"]).shape != ci_shape or array_for(row["task"] + ["Q"]).shape != q_shape:
                    errors.append("incomplete original partition/Q dimensions: " + str(row["task"]))
                if row["task"][4] != "genlouvain" and any(row["value"].get(field, {}).get("shape") != [size, size] for field in ("A", "P")):
                    errors.append("partition input dimensions differ from original window: " + str(row["task"]))
        except (OSError, ValueError, KeyError, TypeError) as error:
            errors.append("invalid traced scientific array: " + str(error))
        if row["task"][4] == "assign_sorted_communities_gen_louvain":
            value = row["value"]
            seeds, count, start = value.get("seeds", []), value.get("num_part", 0), value.get("seed_start", -1)
            expected_count = int(settings.get("gamma_part", 1) if row["task"][1] == "GPS" else settings.get("num_part", 20))
            if not seeds or count != expected_count or not 0 <= start < len(seeds) or value.get("seed_end") != (start + count) % len(seeds):
                errors.append("incomplete partition repeat/seed mapping: " + str(row["task"]))
            children = sorted(seed_children.get(json.dumps(row["task"], separators=(",", ":")), []), key=lambda child: child["task"][5])
            expected_seeds = [seeds[(start + index) % len(seeds)] for index in range(count)] if seeds and start >= 0 else []
            if [child["value"].get("seed") for child in children] != expected_seeds:
                errors.append("missing or reordered individual partition seeds: " + str(row["task"]))
        elif row["task"][4] == "calculate_modularity":
            children = seed_children.get(json.dumps(row["task"], separators=(",", ":")), [])
            if len(children) != 1 or children[0]["value"].get("seed") != row["value"].get("seed"):
                errors.append("missing modularity seed execution: " + str(row["task"]))
    for name in ("tads.bed", "tads.bedpe", "boundaries.bed"):
        if json.dumps(name) not in keys:
            errors.append("missing final target: " + name)
    return {"schema_version": 2, "complete": not errors, "errors": errors,
            "original_plan": plan, "legitimate_skips": skips,
            "required_tasks": [row["task"] for row in records]}


def publish_scientific_inventory(run_root, manifest, *, stage_manifests=None, final_paths=None):
    """Collect complete persistent scientific outputs with stable logical names."""
    run_root = Path(run_root).resolve()
    records = []
    runtime_observations = []
    categories = {"GPS", "MMCP", "HSVM"}
    paths, seen_manifests = set(), set()

    def success_files(path):
        path = Path(path).resolve()
        if path in seen_manifests:
            return
        seen_manifests.add(path)
        data = read_json(path)
        for record in data["artifacts"]:
            artifact = Path(record["path"])
            if not artifact.is_file() or sha256(artifact) != record["sha256"]:
                raise ValueError(f"success manifest artifact changed: {artifact}")
            paths.add(artifact)
        for record in data.get("upstream", []):
            success_files(record["path"])

    if stage_manifests is not None:
        for path in stage_manifests:
            success_files(path)
    elif (run_root / "collect/manifest.json").is_file():
        success_files(run_root / "collect/manifest.json")
    else:
        paths = {path for path in run_root.rglob("*") if path.is_file()}
    unique = {}

    def append_product(task, path):
        key = json.dumps(task)
        digest = sha256(path)
        if key in unique:
            if unique[key]["sha256"] != digest:
                raise ValueError(f"conflicting scientific product copies: {task}")
            return
        record = {"task": task, "kind": "exact", "path": str(path), "format": "bytes", "sha256": digest}
        unique[key] = record
        records.append(record)

    for path in sorted(paths):
        if not path.is_file() or any(part.startswith(".") for part in path.relative_to(run_root).parts):
            continue
        relative = path.relative_to(run_root)
        category = next((part for part in relative.parts[:-1] if part in categories), None)
        if category and path.suffix not in {".png", ".pdf", ".svg"}:
            # This shared original file is overwritten per chromosome; the trace
            # of find_max_gamma captures candidate selection for every chromosome.
            if path.name.startswith("regions_for_determining_max_gamma_"):
                continue
            subparts = relative.parts[relative.parts.index(category): -1]
            append_product(["product", *subparts, path.name], path)
        elif path.name.endswith(("final.bed", "finalpvalues.counts")) and any(
                path.name.startswith(chrom + ".") for chrom in manifest["chrom_order"]):
            # Match the explicit original chromosome.superregion ID even when
            # chromosome names contain underscores.
            append_product(["preprocess", path.name], path)
    for path in sorted(paths):
        if path.parent.name == "science-trace" and path.suffix == ".json":
            trace = read_json(path)
            observed_runtime = trace.get("science_runtime")
            if manifest.get("runtimes") and observed_runtime != manifest["runtimes"]["science"]:
                raise ValueError("trace science runtime differs from the approved actual interpreter")
            if observed_runtime is not None and observed_runtime not in runtime_observations:
                runtime_observations.append(observed_runtime)
            for row in trace["records"]:
                if "path" in row:
                    artifact = Path(row["path"]).resolve()
                    if artifact.parent != path.parent.resolve() or row.get("format") != "npy":
                        raise ValueError("trace arrays must be local NumPy artifacts")
                    _record_value(path.parent, row)
            records.extend(trace["records"])
    final = run_root / "final"
    if final_paths is None and (run_root / "collect/manifest.json").is_file():
        result = read_json(run_root / "collect/manifest.json")["result"]
        final_paths = {"tads.bed": result["bed"], "tads.bedpe": result["bedpe"], "boundaries.bed": result["boundaries"]}
    for name in ("tads.bed", "tads.bedpe", "boundaries.bed"):
        path = Path(final_paths[name]) if final_paths else final / name
        if not path.is_file():
            raise ValueError(f"missing final scientific output: {path}")
        records.append({"task": name, "kind": "exact", "path": str(path), "format": "bytes", "sha256": sha256(path)})
    records.append({"task": "coverage", "kind": "exact", "value": {
        "chrom_order": manifest["chrom_order"], "regions": manifest.get("regions"),
        "resolution": manifest["resolution"], "signal": manifest["signal"]}})
    coverage = scientific_coverage(records, manifest) if manifest.get("validation_trace", False) else None
    write_json(run_root / "scientific.json", {"schema_version": 2, "records": records,
                                             "coverage_contract": coverage,
                                             "science_runtimes": runtime_observations})
    return run_root / "scientific.json"


def reference_stage_commands(manifest, settings, output_dir=None, instrumentation=False):
    """The R arm's stage commands, always built from the frozen original sources.

    Pure: no cooler, no filesystem access and no compute node, so the command
    contract is testable on a login node. Paths come from
    ``manifest["reference_code_dir"]`` and never from ``manifest["code_dir"]``,
    and the order is ``STAGES`` order.
    """
    code = Path(manifest["reference_code_dir"])
    commands = []
    for stage in STAGES:
        if instrumentation:
            command = [manifest["science_python"], str(Path(__file__)), "trace-driver",
                       "--experiment", manifest["experiment_path"], "--driver", stage,
                       "--output-dir", str(output_dir)]
        else:
            command = [manifest["science_python"], str(code / stage), str(settings)]
        commands.append(command)
    if len(commands) != len(STAGES):
        raise ValueError(f"stage commands ({len(commands)}) must match STAGES ({len(STAGES)})")
    return commands


def _run_command(command, cwd, env, log):
    with Path(log).open("xb") as handle:
        subprocess.run([str(arg) for arg in command], cwd=cwd, env=env,
                       stdout=handle, stderr=subprocess.STDOUT, check=True)


def run_reference(manifest, output_dir, instrumentation=False):
    """Run the frozen original drivers and common final-output wrappers."""
    require_compute_node()
    import cooler
    from tad_from_mcool import write_bed_from_bins, write_interactions, iter_pixels_as_triples
    from run_3dnetmod import collect_final_calls
    from tad_boundaries import read_tads, boundaries_from_tads, merge_intervals, write_resolution_boundaries
    manifest = read_json(manifest) if not isinstance(manifest, dict) else manifest
    output_dir = safe_output(output_dir)
    output_dir.mkdir(parents=True, exist_ok=False)
    code = Path(manifest["reference_code_dir"])
    env = execution_env(code, output_dir)
    clr = cooler.Cooler(manifest["input_uri"])
    input_dir = output_dir / "input"
    input_dir.mkdir()
    settings = output_dir / "settings.txt"
    settings.write_text(Path(manifest["settings_path"]).read_text())
    write_bed_from_bins(input_dir / manifest["settings"]["bed_file"], clr)
    write_interactions(input_dir / manifest["settings"]["counts_file_1"],
        iter_pixels_as_triples(clr, manifest["signal"]), sample=manifest["sample"],
        signal=manifest["signal"], resolution=manifest["resolution"])
    # strict=True: a helper that ever returns a different count must fail loudly,
    # not silently run a truncated prefix of the stages.
    for stage, command in zip(STAGES, reference_stage_commands(manifest, settings, output_dir, instrumentation), strict=True):
        _run_command(command, output_dir, env, output_dir / f"{stage}.log")
    final = output_dir / "final"
    final.mkdir()
    context = {key: manifest[key] for key in ("sample", "signal", "resolution")}
    chrom_sizes = {str(chrom): int(length) for chrom, length in clr.chromsizes.items()}
    collect_final_calls(output_dir, final / "tads.bed", final / "tads.bedpe", chrom_sizes, **context)
    boundaries = boundaries_from_tads(read_tads(final / "tads.bed", **context), chrom_sizes, **context)
    chrom_order = {chrom: index for index, chrom in enumerate(manifest["chrom_order"])}
    write_resolution_boundaries(final / "boundaries.bed", merge_intervals(boundaries, chrom_order), manifest["resolution"])
    if os.environ.get("TAD_BENCHMARK_TIMING") != "1":
        publish_scientific_inventory(output_dir, manifest)
    return output_dir


def allocated_core_hours(jobs, *, field="allocated_cpus"):
    return sum(job[field] * (job["end"] - job["start"]) for job in jobs) / 3600.0


def elapsed_seconds(run):
    return run["all_targets_finished"] - run["first_submission"]


def measured_run(command, cwd, env, log, cpus=20):
    """Measure a whole process tree with GNU time; R/N use the same collector."""
    metrics = Path(log).with_suffix(".resource.tsv")
    start = time.time()
    _run_command(["/usr/bin/time", "-f", "%e\t%U\t%S\t%M\t%I\t%O", "-o", metrics, *command], cwd, env, log)
    end = time.time()
    wall, user, system, rss, inputs, outputs = map(float, metrics.read_text().strip().split("\t"))
    return {"node": platform.node(), "start": start, "end": end,
        "wall_seconds": end - start, "gnu_time_wall_seconds": wall,
        "cpu_seconds": user + system, "peak_rss_kb": rss,
        "rss_semantics": "GNU time process-tree maximum resident set (not sum of simultaneous worker RSS)",
        "filesystem_inputs": inputs, "filesystem_outputs": outputs,
        "requested_cpus": cpus, "allocated_cpus": cpus,
        "allocated_core_hours": cpus * (end - start) / 3600.0, "command": list(map(str, command))}


def report_experiment(experiment, output=None):
    """Read-only consolidation unless an explicit, new safe report is requested."""
    experiment = safe_output(experiment)
    manifest = read_json(experiment)
    root = experiment.parent
    verification = read_json(root / "comparison.json") if (root / "comparison.json").is_file() else None
    report = {"schema_version": 2, "experiment": str(experiment), "comparison": verification,
              "runs": [], "cluster_runs": [], "paired_comparisons": [], "cluster_comparisons": [],
              "failures": [read_json(path) for path in sorted(root.glob("failure-*.json"))]}
    for item in sorted((root / "timings").glob("*.json")):
        report["runs"].append(read_json(item))
    for item in sorted((root / "cluster").glob("*/resources.json")):
        record = read_json(item)
        jobs = record["jobs"]
        record["allocated_core_hours"] = allocated_core_hours(jobs)
        record["requested_core_hours"] = allocated_core_hours(jobs, field="requested_cpus")
        record["elapsed_seconds"] = elapsed_seconds(record)
        report["cluster_runs"].append(record)
    for field, paths in (("paired_comparisons", root.glob("paired-comparison-*.json")),
                         ("cluster_comparisons", (root / "cluster").glob("comparison-*.json"))):
        report[field] = [dict(read_json(path), evidence_path=str(path)) for path in sorted(paths)]
    approved = bool(verification and verification.get("status") in PASS and
                    verification.get("instrumentation_complete") and
                    verification.get("experiment_sha256") == sha256(experiment))
    def valid(mode, rows, comparisons):
        identifiers = [(row.get("arm"), row.get("repeat")) for row in rows]
        expected = [(arm, index) for arm in ("R", "N") for index in (1, 2, 3)]
        if not approved or sorted(identifiers, key=str) != sorted(expected):
            return False
        if sorted(row.get("repeat", 0) for row in comparisons) != [1, 2, 3]:
            return False
        if any(row.get("status") not in PASS or not row.get("persistent_coverage_complete") or
               row.get("execution_identity") != verification.get("execution_identity") for row in comparisons):
            return False
        return not any(row.get("command") in {mode, "verify"} for row in report["failures"])
    report["paired_valid"] = valid("paired", report["runs"], report["paired_comparisons"])
    report["cluster_valid"] = valid("cluster", report["cluster_runs"], report["cluster_comparisons"])
    paired = {}
    for arm in ("R", "N"):
        rows = [row for row in report["runs"] if row["arm"] == arm]
        if rows:
            paired[arm] = {"count": len(rows), "wall_seconds": [row["wall_seconds"] for row in rows],
                "median_wall_seconds": statistics.median(row["wall_seconds"] for row in rows),
                "allocated_core_hours": [row["allocated_core_hours"] for row in rows]}
    report["paired"] = paired
    report["performance_status"] = "VALID" if report["paired_valid"] or report["cluster_valid"] else "INVALID_OR_INCOMPLETE"
    if report["paired_valid"]:
        report["median_wall_speedup_R_over_N"] = paired["R"]["median_wall_seconds"] / paired["N"]["median_wall_seconds"]
    if report["cluster_valid"]:
        medians = {arm: statistics.median(row["elapsed_seconds"] for row in report["cluster_runs"] if row["arm"] == arm) for arm in ("R", "N")}
        report["median_cluster_speedup_R_over_N"] = medians["R"] / medians["N"]
    if output is not None:
        destination = safe_output(output)
        if destination.exists():
            raise FileExistsError(f"refusing to replace report evidence: {destination}")
        write_json(destination, report)
    return report


def verify_frozen_sources(manifest):
    for snapshot in manifest["source_hashes"].values():
        for name, digest in snapshot["sha256"].items():
            if sha256(Path(snapshot["path"]) / name) != digest:
                raise ValueError(f"frozen scientific source changed: {name}")
    for name, digest in manifest["wrapper_hashes"].items():
        if sha256(REPO / "scripts" / name) != digest:
            raise ValueError(f"common experiment wrapper changed after prepare: {name}")
    for name, digest in manifest.get("execution_hashes", {}).items():
        if sha256(REPO / name) != digest:
            raise ValueError(f"candidate execution source changed after prepare: {name}")
    if sha256(manifest["settings_path"]) != manifest["settings_sha256"]:
        raise ValueError("frozen scientific settings changed")
    digest = manifest["input_hashes"]["mcool"]
    if digest is None:
        # Whole-genome input is identified by stat, not a full content hash.
        identity = manifest["input_identity"]
        stat = Path(identity["path"]).stat()
        if [stat.st_size, stat.st_mtime_ns] != [identity["size"], identity["mtime_ns"]]:
            raise ValueError("frozen common input changed")
    elif sha256(Path(manifest["input_uri"].split("::", 1)[0])) != digest:
        raise ValueError("frozen common input changed")
    if sha256(manifest["config_path"]) != manifest["config_sha256"]:
        raise ValueError("reviewed experiment configuration changed")
    if manifest["source_hashes"]["reference"]["sha256"]["gen_louvain_100_seeds.txt"] != manifest["source_hashes"]["candidate"]["sha256"]["gen_louvain_100_seeds.txt"]:
        raise ValueError("candidate seed table differs from the original")


def command_template(manifest, override=None):
    return override or manifest.get("candidate_command") or [manifest["workflow_python"], "-m", "snakemake",
        "--snakefile", str(REPO / "rules/tad_staged.smk"), "--scheduler", "greedy", "--config",
        "manifest={manifest}", "output_dir={output}", "science_python={science_python}", "--cores", "{threads}",
        "--resources", f"tad_cpu={cluster.worker_budget('cluster')}"]


def candidate_command(template, *, manifest, output, mode):
    settings = read_json(manifest)
    return [str(item).format(manifest=manifest, output=output, threads=cluster.worker_budget("cluster"),
            mode=mode, science_python=settings["science_python"],
            workflow_python=settings["workflow_python"], project=REPO)
            for item in command_template(settings, template)]


def reference_command_template(manifest):
    canonical = ["{science_python}", "{project}/scripts/benchmark_3dnetmod_staged.py", "reference",
                 "--experiment", "{manifest}", "--output-dir", "{output}"]
    template = manifest.get("reference_cluster_command") or canonical
    values = dict(science_python=manifest["science_python"], workflow_python=manifest["workflow_python"],
                  project=REPO, manifest="MANIFEST", output="OUTPUT", mode="cluster", threads=cluster.worker_budget("cluster"))
    if [str(arg).format(**values) for arg in template] != [arg.format(**values) for arg in canonical]:
        raise ValueError("reference cluster launcher must use the verified canonical original science interpreter/wrapper")
    return list(template)


def execution_identity(manifest, template):
    """Bind approval to argv and current executable/package/environment provenance."""
    scientific_template = list(map(str, template))
    allowed = {"--executor", "--jobs", "--latency-wait", "--cluster-generic-submit-cmd",
               "--cluster-generic-status-cmd", "--cluster-generic-cancel-cmd"}
    for item in manifest.get("scheduling_only_args", []):
        if len(item) != 2 or item[0] not in allowed:
            raise ValueError("invalid reviewed scheduling-only argv declaration")
        found = [index for index in range(len(scientific_template) - 1) if scientific_template[index:index + 2] == item]
        if len(found) > 1:
            raise ValueError("ambiguous scheduling-only argv declaration")
        if found:
            del scientific_template[found[0]:found[0] + 2]
    runtimes = {"science": runtime_info(manifest["science_python"], science=True),
                "workflow": runtime_info(manifest["workflow_python"])}
    if runtimes != manifest["runtimes"]:
        raise ValueError("actual science/workflow runtime changed since preparation; prepare again")
    reference_template = reference_command_template(manifest)
    reference_executable = Path(manifest["science_python"]).expanduser().absolute()
    reference_files = {str(reference_executable): sha256(reference_executable),
                       str(Path(__file__).resolve()): sha256(Path(__file__).resolve())}
    launcher_files = {}
    expanded = [str(arg).format(science_python=manifest["science_python"], workflow_python=manifest["workflow_python"],
                project=REPO, manifest="MANIFEST", output="OUTPUT", mode="MODE", threads=cluster.worker_budget("cluster")) for arg in template]
    first = Path(expanded[0]).expanduser()
    if not first.is_file():
        found = shutil.which(expanded[0])
        if not found:
            raise ValueError("candidate launcher executable unavailable: " + expanded[0])
        first = Path(found)
    first = first.absolute()
    launcher_files[str(first)] = sha256(first)
    launcher_runtime = None
    if first.name.lower().startswith("python"):
        configured = {str(Path(manifest[key]).expanduser().absolute()) for key in ("science_python", "workflow_python")}
        if str(first) not in configured:
            raise ValueError("candidate Python launcher is not an approved science/workflow interpreter")
        launcher_runtime = runtime_info(first)
    for arg in expanded[1:]:
        path = Path(arg)
        if path.is_file():
            launcher_files[str(path.absolute())] = sha256(path)
    return {"schema_version": 1, "launcher_executable": str(first), "launcher_runtime": launcher_runtime,
        "reference_scientific_template": reference_template, "reference_launcher_files": reference_files,
        "scientific_template": scientific_template,
        "launcher_files": launcher_files, "runtimes": runtimes,
        "environment": {key: os.environ.get(key) for key in ("LD_LIBRARY_PATH", "LD_PRELOAD", "PYTHONHOME", "PYTHONNOUSERSITE", "LOADEDMODULES", "LANG", "LC_ALL")},
        "thread_limits": {key: "1" for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")},
        "sources": manifest["source_hashes"], "execution_hashes": manifest["execution_hashes"],
        "wrapper_hashes": manifest["wrapper_hashes"], "settings_sha256": manifest["settings_sha256"],
        "input_hashes": manifest["input_hashes"], "config_sha256": manifest["config_sha256"]}


DIVERGENCE_SAMPLE_LIMIT = 100


def _contract_requires_work(contract):
    """A coverage contract proves work even after its task list is compacted."""
    if contract.get("required_tasks"):
        return True
    count = contract.get("required_task_count")
    return not isinstance(count, bool) and isinstance(count, int) and count > 0


def _science_validation_complete(comparison):
    contracts = comparison.get("coverage_contracts", [])
    return len(contracts) == 2 and all(contract and contract.get("complete") and
        _contract_requires_work(contract) and contract.get("original_plan")
        for contract in contracts) and comparison["status"] in PASS


def compact_coverage_contract(contract):
    """Keep the coverage verdict, drop the per-task list the shards already hold.

    At whole-genome scale the two required-task lists alone are several GB, and
    the aggregate comparison is read whole by the paired and cluster gates.
    """
    compact = {key: value for key, value in contract.items() if key != "required_tasks"}
    required = contract.get("required_tasks") or []
    canonical = sorted(json.dumps(task, separators=(",", ":"), sort_keys=True) for task in required)
    compact["required_task_count"] = len(required)
    compact["required_tasks_sha256"] = hashlib.sha256(
        json.dumps(canonical, separators=(",", ":")).encode("utf-8")).hexdigest()
    return compact


def summarize_comparison(comparison, sharded):
    """Roll per-task detail up to counts; the per-chromosome shards keep it.

    Spec 5A requires the aggregate to hold pass/fail statistics only: the pilot
    produced 346,258 task records in 231 MB, and whole genome is 114.9x that.
    """
    def sample(values):
        values = list(values or [])
        return values[:DIVERGENCE_SAMPLE_LIMIT]

    summary = {key: value for key, value in comparison.items()
               if key not in {"comparisons", "numeric_errors"}}
    for field in ("missing_tasks", "extra_tasks"):
        values = list(comparison.get(field) or [])
        summary[field] = sample(values)
        summary[field + "_total"] = len(values)
    duplicates = list(comparison.get("duplicate_tasks") or [])
    summary["duplicate_tasks"] = [sample(row) for row in duplicates]
    summary["duplicate_tasks_total"] = sum(len(row) for row in duplicates)
    summary["comparison_count"] = len(comparison.get("comparisons") or [])
    summary["numeric_error_count"] = len(comparison.get("numeric_errors") or [])
    summary["numeric_error_sample"] = sample(comparison.get("numeric_errors") or [])
    summary["detail_location"] = sharded["shard_dir"]
    summary["detail_semantics"] = ("per-task comparison records and numeric errors are only in the "
                                   "shard files named by shard_summary and detail_location")
    return summary


def require_scientific_inventory(output, *, approved=None):
    """Require a real complete arm, including all referenced persistent files."""
    output = Path(output).resolve()
    payload = read_json(output / "scientific.json")
    records = payload["records"]
    keys = [json.dumps(row["task"], separators=(",", ":")) for row in records]
    if not records or len(keys) != len(set(keys)):
        raise ValueError("empty or duplicate scientific inventory")
    for row in records:
        if "path" in row:
            path = Path(row["path"])
            path = (path if path.is_absolute() else output / path).resolve()
            if output not in path.parents:
                raise ValueError("scientific inventory references another arm/input tree")
        _record_value(output, row)
    if any(json.dumps(name) not in keys for name in ("tads.bed", "tads.bedpe", "boundaries.bed", "coverage")):
        raise ValueError("arm omitted final outputs or coverage inventory")
    if approved is not None:
        required = approved["persistent_tasks"]
        if set(keys) != {json.dumps(task, separators=(",", ":")) for task in required}:
            raise ValueError("arm persistent scientific coverage differs from verified original contract")
    for name in ("tads.bed", "tads.bedpe", "boundaries.bed"):
        row = next(row for row in records if row["task"] == name)
        if "path" not in row or row.get("format") != "bytes" or not row.get("sha256"):
            raise ValueError("final targets must be real hashed files: " + name)
    return payload


def run_experiment(args):
    if args.command not in {"verify", "paired"}:
        raise ValueError("cluster must use the login-node orchestrator through the public CLI")
    manifest = read_json(args.experiment)
    root = safe_output(args.experiment.parent)
    verify_frozen_sources(manifest)
    template = command_template(manifest, args.candidate_command)
    identity = execution_identity(manifest, template)
    approved = None
    if args.command != "verify":
        approved = read_json(root / "comparison.json")
        if not _science_validation_complete(approved) or not approved.get("instrumentation_complete"):
            raise ValueError("timing requires complete passing instrumented R/N coverage")
        if approved.get("experiment_sha256") != sha256(args.experiment):
            raise ValueError("experiment manifest changed since scientific verification")
        if approved.get("execution_identity") != identity:
            raise ValueError("scientific command/runtime identity changed; verify this launcher first")
    timing = args.command == "paired"
    trial_root = root / (args.command if timing else "verify")
    trial_root.mkdir(exist_ok=False)
    sequence = (("R", 1), ("N", 1), ("N", 2), ("R", 2), ("R", 3), ("N", 3)) if timing else (("R", 1), ("N", 1))
    for arm, index in sequence:
        # Recheck outside the measured interval; a long experiment must stop if
        # any launcher, source, interpreter, package, settings or input changes.
        verify_frozen_sources(manifest)
        if execution_identity(manifest, template) != identity:
            raise ValueError("scientific command/runtime changed during experiment")
        output = trial_root / f"{arm}{index}"
        clone = dict(manifest, run_root=str(output), validation_trace=not timing)
        clone_path = root / f"{args.command}-{arm}{index}.json"
        clone["experiment_path"] = str(clone_path)
        write_json(clone_path, clone)
        if arm == "R":
            command = [manifest["science_python"], str(Path(__file__).resolve()), "reference", "--experiment",
                       str(clone_path), "--output-dir", str(output)]
            if not timing:
                command.append("--instrumentation")
        else:
            command = candidate_command(template, manifest=clone_path, output=output, mode=args.command)
        env = execution_env(manifest["code_dir" if arm == "N" else "reference_code_dir"], root / ".runtime" / f"{args.command}-{arm}{index}")
        if timing:
            env["TAD_BENCHMARK_TIMING"] = "1"
        if arm == "N":
            env["TAD_TOTAL_CPU_BUDGET"] = str(cluster.TOTAL_CPU_BUDGET)
            env["TAD_CONTROLLER_CPUS"] = str(cluster.CONTROLLER_CPUS)
        if args.command == "paired":
            arm_cpus = cluster.reference_cpus() if arm == "R" else cluster.worker_budget("cluster")
            measurements = measured_run(command, REPO, env, trial_root / f"{arm}{index}.log", cpus=arm_cpus)
            measurements.update(arm=arm, repeat=index, instrumentation=False)
            write_json(root / "timings" / f"{arm}{index}.json", measurements)
        else:
            _run_command(command, REPO, env, trial_root / f"{arm}{index}.log")
        if not (output / "scientific.json").is_file():
            publish_scientific_inventory(output, clone)
        require_scientific_inventory(output, approved=approved)
        reference, candidate = trial_root / f"R{index}", trial_root / f"N{index}"
        if not reference.is_dir() or not candidate.is_dir():
            continue
        # One load, reused by the comparison and the shard pass.
        # `require_scientific_inventory` already returns the payload that holds
        # `records`; re-reading the same file through `_inventory` kept a second
        # copy of both whole-genome arms resident at once (about 14 M records
        # per arm at 8 kb) and overflowed the allocation.
        inventories = [require_scientific_inventory(path, approved=approved) for path in (reference, candidate)]
        # Same base `_inventory` would have derived: the arm directory.
        loaded = [(Path(path).resolve(), payload["records"])
                  for path, payload in zip((reference, candidate), inventories)]
        comparison = compare_runs(reference, candidate, records=loaded)
        comparison.update(experiment_sha256=sha256(args.experiment), execution_identity=identity,
                          repeat=index, effective_candidate_template=list(template))
        if timing:
            comparison["persistent_coverage_complete"] = True
            destination = root / f"paired-comparison-{index}.json"
        else:
            # Recalculate instead of trusting either arm's claimed boolean.
            contracts = [compact_coverage_contract(scientific_coverage(item["records"], manifest))
                         for item in inventories]
            comparison["coverage_contracts"] = contracts
            actual_runtimes = [item.get("science_runtimes") for item in inventories]
            comparison["science_runtimes"] = actual_runtimes
            comparison["instrumentation_complete"] = (_science_validation_complete(comparison) and
                all(item == [manifest["runtimes"]["science"]] for item in actual_runtimes))
            comparison["persistent_tasks"] = [row["task"] for row in inventories[0]["records"] if not (
                isinstance(row["task"], list) and row["task"] and row["task"][0] == "trace")]
            destination = root / "comparison.json"
        if not timing:
            # comparison.json keeps the verdict and counts every gate reads
            # (report_experiment, the paired/cluster approval gates and
            # tad_staged_cluster all compare those fields for equality). Per-task
            # detail goes to the per-chromosome shards: at whole-genome scale it
            # is ~26 GB, past what the paired gate can load and the 1 GiB report
            # limit the cluster path enforces. Spec 5A asks for statistics only.
            sharded = compare_sharded(reference, candidate, root / "shards",
                                      shards=manifest.get("chrom_order"), records=loaded)
            comparison["shard_summary"] = {
                "status": sharded["status"],
                "path": str(root / "shards" / SHARD_SUMMARY_FILE),
                "total_reference_tasks": sharded["total_reference_tasks"],
                "total_candidate_tasks": sharded["total_candidate_tasks"]}
            if sharded["status"] not in PASS:
                # Mark the aggregate before it reaches disk. report_experiment
                # gates on ``status`` alone and never inspects shard_summary, so
                # a green aggregate beside a failed shard would persist an
                # approved result that no shard agrees with. The write still
                # happens: a failing run must leave evidence saying it failed.
                comparison["status"] = "FAIL"
                if comparison.get("first_divergence") is None:
                    comparison["first_divergence"] = {
                        "reason": "a per-chromosome shard failed",
                        "task": next((chrom for chrom, item in sharded["shards"].items()
                                      if item["status"] not in PASS), None)}
        if not timing:
            comparison = summarize_comparison(comparison, sharded)
        write_json(destination, comparison)
        if not timing and sharded["status"] not in PASS:
            raise ValueError(f"sharded comparison failed; see {root / 'shards'}")
        if comparison["status"] not in PASS or not timing and not comparison["instrumentation_complete"]:
            raise ValueError(f"scientific validation failed; see {destination}")
    return report_experiment(args.experiment)


def build_parser():
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("prepare", "verify", "paired", "cluster", "report", "reference", "trace-driver"):
        sub = commands.add_parser(name)
        sub.add_argument("--experiment", required=True, type=Path)
        if name == "report":
            sub.add_argument("--output", type=Path, help="optional new safe report file; never replaces evidence")
        if name == "cluster":
            sub.add_argument("--controlled-report", required=True, type=Path)
        if name == "prepare":
            sub.add_argument("--config", required=True, type=Path)
        if name == "reference":
            sub.add_argument("--output-dir", required=True, type=Path)
            sub.add_argument("--instrumentation", action="store_true")
        if name == "trace-driver":
            sub.add_argument("--driver", required=True, choices=STAGES)
            sub.add_argument("--output-dir", required=True, type=Path)
        if name in ("verify", "paired", "cluster"):
            sub.add_argument("--candidate-command", nargs=REMAINDER, help="last option: argv template with {manifest}, {output}, {threads}, {mode}; no shell")
    return parser


def cli(argv=None):
    args = build_parser().parse_args(argv)
    if args.command == "prepare":
        prepare(args.config, args.experiment)
    elif args.command == "reference":
        run_reference(args.experiment, args.output_dir, args.instrumentation)
    elif args.command == "trace-driver":
        require_compute_node()
        manifest = read_json(args.experiment)
        code = Path(manifest["reference_code_dir"])
        sys.path.insert(0, str(code))
        install_scientific_trace(args.output_dir / "science-trace")
        sys.argv = [str(code / args.driver), str(args.output_dir / "settings.txt")]
        runpy.run_path(str(code / args.driver), run_name="__main__")
    elif args.command == "report":
        print(json.dumps(report_experiment(args.experiment, args.output), indent=2))
    elif args.command == "cluster":
        if args.candidate_command is not None:
            raise ValueError("cluster command overrides are forbidden; use the verified manifest launcher")
        # This module imports the standard library only. It rejects allocated
        # compute hosts and moves all numerical checks into separate jobs.
        from tad_staged_cluster import cli as cluster_cli
        return cluster_cli(["run", "--experiment", str(args.experiment),
                            "--controlled-report", str(args.controlled_report)])
    else:
        require_compute_node()
        try:
            run_experiment(args)
        except Exception as error:
            root = safe_output(args.experiment.parent)
            write_json(root / f"failure-{args.command}-{time.time_ns()}.json", {
                "command": args.command, "error_type": type(error).__name__, "error": str(error),
                "recorded_utc": datetime.now(timezone.utc).isoformat()})
            raise
    return 0


if __name__ == "__main__":
    raise SystemExit(cli())
