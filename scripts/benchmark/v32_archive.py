"""The development run of contract v1.3.0, whose masks, arms M1-M3 and CHESS cells later runs read instead of repeating them.

config/v3_2_dev_v1_3_0.sha256 pins every file of that run except logs and IS tables. It was made from the finished run and agreed
with all 200 hashes that its run records hold. IS tables are pinned through their sidecars, and the driver checks each against its
sidecar and against the balanced matrices. Any difference stops the run with ERROR[ARCHIVE]; nothing here writes.
"""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

from benchmark import v31_human as v31
from pair_masked_is import sha256

NAME = "v3_2_dev_v1_3_0"
COMMIT = "fbc937de48d15bb05f692aab7fe636fe50839c84"
PINS = v31.REPO / f"config/{NAME}.sha256"
ARMS = ("M1", "M2", "M3")
# Code that made or judged the reused numbers and that the new arms still run: reused and new rows are comparable only if it is the same.
SHARED_CODE = ("ebmg_v31_caller.py", "ebmg_gls_caller.py", "pair_masked_is.py", "boundary_strength_state.py", "benchmark/gap_evaluator.py",
               "benchmark/metrics_evaluator.py", "benchmark/v31_human.py", "benchmark/v31_u2_mouse.py", "benchmark/resampling.py",
               "benchmark/r5_exact.py", "benchmark/ata_evaluator.py", "benchmark/schema.py", "benchmark/adapters/chess_adapter.py")
_verified = set()          # gate folders that passed in this process


def refuse(text):
    raise ValueError(f"ERROR[ARCHIVE] {text}")


def read_pins(path=None):
    """{file of the run: SHA-256}, as sha256sum wrote it."""
    return {name: digest for digest, name in (line.split("  ", 1) for line in Path(path or PINS).read_text().splitlines())}


def is_verified(folder):
    return Path(folder).resolve() in _verified


def _free(name):
    """Files that carry no pin: logs, and IS tables, which their pinned sidecars describe."""
    return name.endswith(("_IS.tsv", ".log")) or "/logs/" in name


def check_files(run, gate):
    """Provenance, and that exactly the pinned files of the gate are there. Opens one small file; returns {file: hash}."""
    run, record = Path(run), {}
    if (run / "code_provenance.json").is_file():
        record = json.loads((run / "code_provenance.json").read_text())
    if record != {"commit": COMMIT, "uncommitted_changes": False}:
        refuse(f"{run} is of commit {record.get('commit')}, clean {COMMIT} needed")
    pins = {name: digest for name, digest in read_pins().items() if name.startswith((f"gate_{gate}/", "code"))}
    present = {str(path.relative_to(run)) for path in (run / f"gate_{gate}").rglob("*") if path.is_file() and not path.is_symlink()}
    present = {name for name in present if not _free(name)} | {name for name in pins if name.startswith("code") and (run / name).is_file()}
    if present != set(pins):
        refuse(f"{run}: missing {sorted(set(pins) - present)[:3]}, not pinned {sorted(present - set(pins))[:3]}")
    return pins


def check_record(run, path):
    """Code, parameters, inputs and outputs that one run record of a caller states, against the files."""
    record = json.loads(path.read_text())
    if record.get("status", "success") != "success":
        return                                    # a blocked query read and wrote nothing
    stated = {Path(run) / "code/scripts" / name: digest for name, digest in record["code_sha256"].items()}
    stated[Path(record["null_params_json"])] = record["null_params_sha256"]
    # IS tables are left to check_call, which compares them with the sidecars
    stated.update({Path(name): digest for part in ("inputs", "outputs") for name, digest in record[part].items() if not name.endswith("_IS.tsv")})
    for name, digest in stated.items():
        if not name.is_file() or sha256(name) != digest:
            refuse(f"{path} states another {name}")


def verify(run, gate, workers=8):
    """Every check but the one of the IS tables. Afterwards is_verified(gate folder) holds in this process."""
    run = Path(run)
    pins = check_files(run, gate)
    for name in SHARED_CODE:
        if sha256(v31.REPO / "scripts" / name) != pins.get(f"code/scripts/{name}"):
            refuse(f"scripts/{name} is not the one that made the reused results")
    with ThreadPoolExecutor(workers) as pool:          # hashing releases the GIL
        found = dict(zip(pins, pool.map(lambda name: sha256(run / name), pins)))
        changed = [name for name in pins if found[name] != pins[name]]
        if changed:
            refuse(f"{run}: {len(changed)} files were changed, first {changed[0]}")
        records = sorted(path for arm in ARMS for path in (run / f"gate_{gate}" / arm).glob("calls/*/*/is_change_loci.ebmg.json"))
        list(pool.map(lambda path: check_record(run, path), records))
    _verified.add((run / f"gate_{gate}").resolve())
