"""Choice of the backend of gap QC and of the sliding windows, and protection against mixing their results.

`gap_qc.backend` and `sliding_window.backend` are `reference` (compute_gap_qc.py, sliding_window.py; the default) or
`fast` (compute_gap_qc_fast.py, sliding_window_fast.py). Contract: docs/perf-accel/contract_gap_window_v1.md.

The fast programs describe their files in one record for each step, scale and sample, `logs/*/{sample}.backend.json`
in the folder of the scale. A record is published before the files it names, so at every moment each visible result
of a fast program is named by a record. While `.done` is absent, files may be missing: a run was interrupted.

`writing` gives one process the target from the check of the folder to `.done`; a second one is refused.

While the workflow is parsed only sizes are compared, not SHA-256.
"""
from contextlib import contextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import socket
import time

from cworld_is_backend import InvalidRecord, MixedBackendError, check_file, require
from cworld_is_config import ConfigError

BACKENDS = ("reference", "fast")
CONTRACT = "gap-window-v1"
RECORD_SUFFIX = ".backend.json"
SECOND_LOOK_S = 2
LOCKS = ".window_locks"         # below the root of the scales; the files stay, only the locks on them end
# step: (its folder below logs, endings of the files it leaves in windows/SAMPLE for each chromosome)
STEPS = {"gap_qc": ("gap_qc", ("_gaps.tsv", "_window_qc.tsv")),
         "sliding_window": ("windows", ("_ln_oe.h5", "_gap_filled.h5", "_zscore.h5", "_gaussian.h5"))}


class TargetInUse(ValueError):
    """Another process is writing the same results."""


def parse_backend(config, step):
    """A missing section or key means `reference`; every other unknown key or value is an error."""
    section = config.get(step)
    section = {} if section is None else section
    if not isinstance(section, dict) or section.keys() - {"backend"}:
        raise ConfigError(f"{step} may hold only the key backend; got {section!r}")
    value = section.get("backend", "reference")
    if not isinstance(value, str) or value not in BACKENDS:
        raise ConfigError(f"{step}.backend must be one of {', '.join(BACKENDS)}; got {value!r}")
    return value


# ── records ──────────────────────────────────────────────────────────────────

def record_path(scale_dir, step, sample):
    return Path(scale_dir) / "logs" / STEPS[step][0] / f"{sample}{RECORD_SUFFIX}"


def done_path(scale_dir, step, sample):
    return Path(scale_dir) / "logs" / STEPS[step][0] / f"{sample}.done"


def load_record(scale_dir, step, sample):
    record = json.loads(record_path(scale_dir, step, sample).read_text())
    require(isinstance(record, dict), "not a JSON object")
    for key, expected in (("backend", "fast"), ("contract", CONTRACT), ("step", step), ("sample", sample),
                          ("scale", Path(scale_dir).name)):
        require(record.get(key) == expected, f"{key} is {record.get(key)!r}, expected {expected!r}")
    require(isinstance(record.get("chroms"), dict) and record["chroms"], "no chroms")
    return record


def covered_files(scale_dir, step, sample, contents=False, finished=False):
    """The results a valid record vouches for, itself included; InvalidRecord otherwise.

    Names and sizes are always compared. Every file has to exist if there is a `.done` or the caller says `finished`;
    with `contents` it also has to match in SHA-256.
    """
    scale_dir = Path(scale_dir)
    path, done = record_path(scale_dir, step, sample), done_path(scale_dir, step, sample)
    covered = {path, done}
    try:
        finished = finished or contents or done.exists()
        for chrom, entry in load_record(scale_dir, step, sample)["chroms"].items():
            names = [file["file"] for file in entry["files"]]
            require(names in ([], [f"{sample}__{chrom}{ending}" for ending in STEPS[step][1]]),
                    f"unexpected files of {chrom}: {names}")
            for file in entry["files"]:
                result = scale_dir / "windows" / sample / file["file"]
                if finished or result.exists():
                    check_file(result, file, contents)
                covered.add(result)
    except InvalidRecord as error:
        raise InvalidRecord(f"{path}: {error}") from None
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as error:
        raise InvalidRecord(f"{path}: {type(error).__name__}: {error}") from None
    return covered


def publish(scale_dir, step, sample, chrom, contents, details):
    """Put the results of one chromosome in place: `contents` maps the endings of STEPS to bytes, {} for no windows.

    Everything is written under hidden names first. Then the old files go, the record comes, the files come.
    The caller holds the target with `writing`.
    """
    scale_dir, endings = Path(scale_dir), STEPS[step][1]
    if contents and tuple(contents) != endings:
        raise ValueError(f"expected files {endings}, got {tuple(contents)}")
    record_file = record_path(scale_dir, step, sample)
    record = load_record(scale_dir, step, sample) if record_file.exists() else {
        "backend": "fast", "contract": CONTRACT, "step": step, "scale": scale_dir.name, "sample": sample, "chroms": {}}
    targets = {ending: scale_dir / "windows" / sample / f"{sample}__{chrom}{ending}" for ending in endings}
    record["chroms"][chrom] = {**details, "files": [
        {"file": targets[ending].name, "bytes": len(content), "sha256": hashlib.sha256(content).hexdigest()}
        for ending, content in contents.items()]}
    temporary = {}
    try:
        for path, content in [(record_file, (json.dumps(record, indent=1) + "\n").encode()),
                              *((targets[ending], content) for ending, content in contents.items())]:
            path.parent.mkdir(parents=True, exist_ok=True)
            temporary[path] = path.with_name(f".{path.name}.tmp.{os.getpid()}")
            with open(temporary[path], "wb") as handle:
                handle.write(content)
                handle.flush()
                os.fsync(handle.fileno())
        for path in targets.values():
            path.unlink(missing_ok=True)
        for path, hidden in temporary.items():              # the record is the first of them
            os.replace(hidden, path)
    finally:
        for hidden in temporary.values():
            hidden.unlink(missing_ok=True)


@contextmanager
def writing(scale_root, step, sample, scales):
    """Hold the target while the body publishes: check the folder, remove `.done`, body, check the files, make `.done`.

    The target is a sample for the gap QC and a sample at one scale for the sliding windows. It is held by flock on a
    file that is never removed. The lock ends with the process, also after SIGKILL, so a dead job blocks nobody.
    Tested between two nodes of the shared file system of this cluster (dpc). The mere file tells `reference` that a
    fast program has started here.
    """
    scale_root = Path(scale_root)
    path = scale_root / LOCKS / "__".join([step, sample, *(scales if step == "sliding_window" else ())])
    path = path.with_name(path.name + ".lock")
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            lock.seek(0)
            raise TargetInUse(
                f"another process is writing {step} of {sample} ({', '.join(scales)}) in {scale_root}: "
                f"{lock.read().strip() or 'it has not written its name yet'}. Check that job with djob, or that process "
                f"on its host. Let it finish or stop it, then start this one again. The lock {path} ends with its "
                "process, also when that is killed; do not delete the file. If the process is gone and this message "
                "stays, the node may be lost: use a new output folder.") from None
        lock.truncate(0)
        job = os.environ.get("CCS_JOB_ID", "unknown")
        lock.write(f"host {socket.gethostname()}, process {os.getpid()}, job {job}, "
                   f"since {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
        lock.flush()
        check_output_root(scale_root, step, "fast", sample)
        done = [done_path(scale_root / scale, step, sample) for scale in scales]
        for file in done:
            file.unlink(missing_ok=True)
        yield
        for scale in scales:
            covered_files(scale_root / scale, step, sample, finished=True)
        for file in done:
            file.touch()


# ── output folders ───────────────────────────────────────────────────────────

def unrecorded(scale_root, step, sample=None):
    """{result of the step that no valid record covers: reason}, for one sample or for all"""
    found, (folder, endings) = {}, STEPS[step]
    for scale_dir in scale_root.glob("*"):
        results = {}
        for path in scale_dir.glob(f"windows/{sample or '*'}/*"):
            if path.name.endswith(endings) and not path.name.startswith("."):
                results.setdefault(path.parent.name, set()).add(path)
        # Only a job of the reference has its log beside the gap tables; it is there before the first table.
        for ending in (".done", RECORD_SUFFIX, *([".log"] if step == "gap_qc" else [])):
            for path in scale_dir.glob(f"logs/{folder}/{sample or '*'}{ending}"):
                if not path.name.startswith("."):
                    results.setdefault(path.name.removesuffix(ending), set()).add(path)
        for name, files in results.items():
            reason, covered = "no valid record", set()
            if record_path(scale_dir, step, name) in files:
                try:
                    covered = covered_files(scale_dir, step, name)
                except InvalidRecord as error:
                    reason = str(error)
            found.update({path: reason for path in files - covered})
    return found


def check_output_root(scale_root, step, backend, sample=None):
    """Refuse a folder of window scales with results of the other backend.

    Snakemake with `--rerun-triggers mtime` would keep them without a word. The reference programs write no records,
    so for `reference` any record or lock file of the step is foreign; for `fast` every result needs a valid record.
    """
    scale_root = Path(scale_root)
    if backend == "reference":
        found = {path: "record of the fast backend"
                 for path in scale_root.glob(f"*/logs/{STEPS[step][0]}/{sample or '*'}{RECORD_SUFFIX}")
                 if not path.name.startswith(".")}
        found.update({path: "a fast program has started here" for path in
                      (scale_root / LOCKS).glob(f"{step}__*.lock")})
    else:
        found = unrecorded(scale_root, step, sample)
        if found:
            # A job of another run may just be publishing its files, which takes far less than a second.
            time.sleep(SECOND_LOOK_S)
            again = unrecorded(scale_root, step, sample)
            found = {path: again[path] for path in found if path in again}
    if found:
        what = "traces of the fast backend" if backend == "reference" else \
            "results without a valid record, as the reference backend leaves them"
        first = min(found, key=lambda path: (not path.name.endswith(RECORD_SUFFIX), path))
        raise MixedBackendError(f"{step}.backend is {backend}, but {scale_root} already holds {what} "
                                f"({len(found)} files, first {first}: {found[first]}). Use a new output folder.")


# ── shared by the two programs ───────────────────────────────────────────────

def dense_diagonal(matrix, spans, densify, stretch=1000):
    """(k, dense square of spans[k]) for every half-open bin range, in order of position.

    `matrix` is a CSR matrix. Only the squares that start within one stretch of the diagonal are dense at a time.
    The squares are views: copy what has to outlive the iteration.
    """
    order = sorted(range(len(spans)), key=spans.__getitem__)
    while order:
        first = spans[order[0]][0]
        count = sum(spans[k][0] < first + stretch for k in order)
        now, order = order[:count], order[count:]
        last = max(spans[k][1] for k in now)
        dense = densify(matrix[first:last, first:last])
        for k in now:
            start, end = spans[k]
            yield k, dense[start - first:end - first, start - first:end - first]
