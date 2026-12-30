"""Choice of the insulation-score backend, and protection against mixing the results of two backends.

`meltron.cworld_is.backend` is `reference` (CWorld's Perl, the default) or `banded`
(scripts/compute_is_banded.py). Contract: docs/perf-accel/contract_is_v1.md.

The banded backend describes its files in records: `{sample}__{chrom}.backend.json` for the ten bedGraphs and the
manifest of a chromosome, `{sample}_IS.backend.json` for the merged IS.tsv. A record counts only when its content
is valid and agrees with the files it names.

A chromosome is finished when its manifest exists. A record without a manifest marks files that are being written or
removed: it vouches for those of its files that exist, so that an interrupted run can be repeated, and it is never
enough for the merge.

Known limit: only the merge compares SHA-256; while the workflow is parsed only sizes are, since hashing the files of
301 samples is too much for the login node. A bedGraph replaced by one of the same size after IS.tsv was made is
therefore not noticed.
"""
import hashlib
import json
import math
from pathlib import Path
import time

from cworld_is_config import ConfigError

BACKENDS = ("reference", "banded")
CONTRACT = "cworld-is-v1"
RECORD_SUFFIX = ".backend.json"
MANIFEST_SUFFIX = ".is_manifest.tsv"
SECOND_LOOK_S = 2


class MixedBackendError(ConfigError):
    pass


class InvalidRecord(ValueError):
    pass


def parse_backend(config):
    """A missing key means `reference`; every other unknown value is an error."""
    value = config["meltron"]["cworld_is"].get("backend", "reference")
    if not isinstance(value, str) or value not in BACKENDS:
        raise ConfigError(f"meltron.cworld_is.backend must be one of {', '.join(BACKENDS)}; got {value!r}")
    return value


# ── names, also used by the workflow ─────────────────────────────────────────

def box_bins(distance, resolution):
    return max(2, math.ceil((distance - 1) / resolution))


def delta_bins(distance, divisor, resolution):
    bins = math.ceil((distance // divisor) / resolution)
    return bins + bins % 2


def bedgraph_name(name, distance, divisor, resolution):
    w, k = box_bins(distance, resolution), delta_bins(distance, divisor, resolution)
    return (f"{name}--is{w * resolution + 1}--nt0--ids{k * resolution + 1}--ss1--immean"
            ".insulation.bedGraph")


def manifest_text(entries):
    """`entries` are the per-distance entries of a record."""
    return "".join(f"{entry['distance']}\t{entry['file']}\n" for entry in entries)


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while piece := handle.read(2 ** 20):
            digest.update(piece)
    return digest.hexdigest()


# ── records ──────────────────────────────────────────────────────────────────

def require(condition, message):
    if not condition:
        raise InvalidRecord(message)


def check_file(path, entry, contents):
    require(path.is_file(), f"{path.name} is missing")
    require(path.stat().st_size == entry["bytes"], f"{path.name} does not have the recorded size")
    if contents:
        require(sha256(path) == entry["sha256"], f"{path.name} does not have the recorded content")


def load_record(path, sample):
    record = json.loads(path.read_text())
    require(isinstance(record, dict), "not a JSON object")
    for key, expected in (("backend", "banded"), ("contract", CONTRACT), ("sample", sample)):
        require(record.get(key) == expected, f"{key} is {record.get(key)!r}, expected {expected!r}")
    return record


def chromosome_files(path, contents):
    sample = path.parent.name
    record, name = load_record(path, sample), path.name[:-len(RECORD_SUFFIX)]
    chrom, entries = record["chrom"], record["distances"]
    require(name == f"{sample}__{chrom}", f"chrom is {chrom!r}")
    require(isinstance(entries, list) and entries, "no distances")
    require(len({entry["distance"] for entry in entries}) == len(entries), "a distance is repeated")
    manifest = path.with_name(name + MANIFEST_SUFFIX)
    finished = contents or manifest.exists()
    for entry in entries:
        expected = bedgraph_name(name, entry["distance"], record["ids_divisor"], record["resolution"])
        require(entry["file"] == expected, f"file of distance {entry['distance']} is {entry['file']!r}")
        if finished or (path.parent / expected).exists():
            check_file(path.parent / expected, entry, contents)
    if finished:
        require(manifest.read_text() == manifest_text(entries), "the manifest does not list the recorded files")
    return {path, manifest, *(path.parent / entry["file"] for entry in entries)}


def merged_files(path, contents):
    sample = path.parent.name
    record, merged = load_record(path, sample), path.with_name(f"{sample}_IS.tsv")
    require(path.name == f"{sample}_IS{RECORD_SUFFIX}", "unexpected name")
    chroms = record["chroms"]
    require(isinstance(chroms, dict) and chroms, "no chromosomes")
    require(record["file"] == merged.name, f"file is {record['file']!r}")
    # The record is written before the table.
    if contents or merged.exists():
        check_file(merged, record, contents)
    return {path, merged}


def covered_files(path, contents=False):
    """The files a valid record vouches for, itself included; InvalidRecord otherwise.

    Names and sizes are always compared. With `contents` the files also have to be finished and match in SHA-256.
    """
    check = merged_files if path.parent.parent.name == "IS" else chromosome_files
    try:
        return check(path, contents)
    except InvalidRecord as error:
        raise InvalidRecord(f"{path}: {error}") from None
    except (OSError, ValueError, KeyError, TypeError, AttributeError, ZeroDivisionError) as error:
        raise InvalidRecord(f"{path}: {type(error).__name__}: {error}") from None


# ── output folders ───────────────────────────────────────────────────────────

def output_files(root, sample="*"):
    """Everything in the insulation folders of the samples, except hidden (temporary) entries."""
    return {path for step in ("cworld_insulation", "IS") for path in root.glob(f"{step}/{sample}/*")
            if not path.name.startswith(".")}


def unrecorded(root, sample="*"):
    """{file that no valid banded record covers: reason}"""
    files, reasons, covered = output_files(root, sample), {}, set()
    for path in files:
        if path.name.endswith(RECORD_SUFFIX):
            try:
                covered |= covered_files(path)
            except InvalidRecord as error:
                reasons[path] = str(error)
    return {path: reasons.get(path, "no valid banded record") for path in files - covered}


def check_output_root(outdir, backend, sample="*"):
    """Refuse an output folder with insulation results of the other backend.

    Snakemake with `--rerun-triggers mtime` would keep those files without a word. For `banded` every file needs a
    valid record. The reference backend writes no records, so for `reference` any record is foreign.
    """
    root = Path(outdir)
    if backend == "reference":
        found = {path: "banded record" for path in output_files(root, sample) if path.name.endswith(RECORD_SUFFIX)}
    else:
        found = unrecorded(root, sample)
        if found:
            # A job of the same run may just be renaming its files. That takes far less than a second.
            time.sleep(SECOND_LOOK_S)
            again = unrecorded(root, sample)
            found = {path: again[path] for path in found if path in again}
    if found:
        what = "results of the banded backend" if backend == "reference" else \
            "results without a valid banded record, as the reference backend leaves them"
        # An invalid record says more than the files it fails to cover.
        first = min(found, key=lambda path: (not path.name.endswith(RECORD_SUFFIX), path))
        raise MixedBackendError(
            f"meltron.cworld_is.backend is {backend}, but {root} already holds {what} "
            f"({len(found)} files, first {first}: {found[first]}). Use a new output folder.")
