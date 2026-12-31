"""Finish gate U1 in a new folder from the 25 upstream jobs of contract v1.2.3 (contract ratification_v1_2_4).

Steps of v31_human.py, run by v31_human.sh u1-resume-*:

  u1-resume-tail   login node: check both upstream folders and the frozen code, link the finished files, write CODE_PROVENANCE.json
  u1-resume-seal   U1_meltron, compute node: hash every reused file into UPSTREAM_REUSE_SHA256.tsv, which must not exist yet
  u1-resume-verify U1_gate, compute node: hash them again and compare with that table; writes nothing
  u1-resume-plan   compute node: the Snakemake dry run has to list exactly the jobs of PLAN

The upstream folders are only read. Results of gates R and U2 are hashed as bytes; nothing here parses or prints them.
"""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re

from benchmark import v31_human as v31

COMMIT = "902690c2f1497e3e949ad3d5e40e49d95ee1f850"          # contract v1.2.3; both upstream folders were frozen from it
RECORD, TABLE = "CODE_PROVENANCE.json", "UPSTREAM_REUSE_SHA256.tsv"
SCHEMA = "v31-u1-resume/1"
# The only code that may differ from the upstream copy. None of it is an input of an upstream rule.
MAY_DIFFER = (".gitignore", "rules/knn_empirical_pvalue.smk", "scripts/benchmark/contract.py", "scripts/benchmark/v31_human.py",
              "scripts/benchmark/v31_human.sh", "scripts/benchmark/v31_resume.py", "docs/", "test/")
PLAN = {"validate_knn_background": 5, "knn_empirical_pvalue": 25, "meltron_per_comparison": 25, "build_is_change_candidates": 2}
JOBS = {"U1": 25, "R": 1, "U2": 25}                          # finished upstream jobs of each gate
LINKED = ("gate_b_human/run/main/data", "gate_b_human/run/main/results", "gate_b_human/background")
SUCCESS = b"Job execution succeeded"                          # written by Donau into the logs of a job
COLUMNS = ("role", "path", "bytes", "mtime_ns", "sha256")


def stop(text):
    raise ValueError(f"ERROR[U1_RESUME] {text}")


def files(folder):
    """Relative paths of all files; the bookkeeping of Snakemake is left out."""
    found = []
    for path, folders, names in os.walk(folder):
        folders[:] = [name for name in folders if name != ".snakemake"]
        found += [os.path.relpath(os.path.join(path, name), folder) for name in names]
    if not found:
        stop(f"{folder} is missing or empty")
    return sorted(found)


def reused(upstream, u2):
    """(role, file) of everything that is taken over or bound by its hash."""
    deep = u2 / "primary_deep"
    folders = [("U1_upstream", upstream / name) for name in LINKED]
    folders += [("U1_driver", upstream / "driver"), ("gate_R", upstream / "gate_R"), ("gate_U2", deep / "gate_U2"),
                ("U2_upstream", deep / "gate_b_human"), ("U2_driver", deep / "driver")]
    single = [("record", upstream / name) for name in
              (v31.U1_PREFLIGHT, "code_provenance.json", "driver.sha256", "chain.tsv", "gate_R.job.tsv")]
    single += [("record", folder / name) for folder, names in
               ((u2, ("code_provenance.json", "driver.sha256", "chain.tsv", "u2_preflight.json")), (deep, ("code_provenance.json",)))
               for name in names]
    return [(role, folder / name) for role, folder in folders for name in files(folder)] + single


# ── checks of the upstream folders ───────────────────────────────────────────

def check_provenance(folder):
    state = json.loads((folder / "code_provenance.json").read_text())
    if state != {"commit": COMMIT, "uncommitted_changes": False}:
        stop(f"{folder} was not frozen from the clean commit {COMMIT}")


def check_jobs(folder, table, count, unfinished=()):
    """The ids of the ``count`` finished jobs of a chain, which ends with the ``unfinished`` ones. The logs are searched, never shown."""
    jobs = [line.split("\t") for line in (folder / table).read_text().splitlines()]
    done = jobs[:len(jobs) - len(unfinished)]
    if not done or [name for name, _ in jobs[len(done):]] != list(unfinished):
        stop(f"{folder / table} is not the expected chain")
    if len(done) != count:
        stop(f"{folder / table} has {len(done)} finished jobs instead of {count}")
    if any(len(set(column)) != len(jobs) for column in zip(*jobs)):
        stop(f"{folder / table} names a job or an id twice")
    for name, number in done:
        logs = [folder / "logs" / f"{name}_{number}.{end}" for end in ("out", "err")]
        if not any(SUCCESS in path.read_bytes() for path in logs if path.is_file()):
            stop(f"job {name} {number} of {folder} has no record of success")
    return [number for _, number in done]


def check_drivers(root, upstream):
    """The new drivers equal the upstream ones but for the folder name in env.sh, and those are unchanged since their freeze."""
    from knn_background import sha256
    for line in (upstream / "driver.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        if sha256(upstream / name) != digest:
            stop(f"{upstream / name} changed after its freeze")
    names = files(upstream / "driver")
    if names != files(root / "driver"):
        stop("the drivers are not the same files as upstream")
    for name in names:
        if (root / "driver" / name).read_text().replace(str(root), str(upstream)) != (upstream / "driver" / name).read_text():
            stop(f"driver/{name} differs from upstream")


def changed_code(root, upstream):
    """(changed files, unchanged files) of the frozen code; a change outside MAY_DIFFER would call for an upstream rerun."""
    new, old = (set(files(folder / "code")) for folder in (root, upstream))
    same = {name for name in new & old if (root / "code" / name).read_bytes() == (upstream / "code" / name).read_bytes()}
    changed = sorted((new | old) - same)
    foreign = [name for name in changed if not any(name == own or own.endswith("/") and name.startswith(own) for own in MAY_DIFFER)]
    if foreign:
        stop(f"code of the upstream jobs changed: {', '.join(foreign[:5])}")
    return changed, sorted(same)


# ── steps ────────────────────────────────────────────────────────────────────

def tail(gate, upstream, u2, dry_run=False):
    """Prepare the new folder. The record is written last, so a stopped preparation cannot be submitted."""
    root, upstream, u2 = gate.root, Path(upstream).resolve(), Path(u2).resolve()
    if any(folder == root or folder in root.parents or root in folder.parents for folder in (upstream, u2)):
        stop("the output folder and the upstream folders must not contain each other")
    commit = v31.clean_commit()
    if json.loads((root / "code_provenance.json").read_text()) != {"commit": commit, "uncommitted_changes": False}:
        stop("the running code is not the frozen copy of this folder")
    for folder in (upstream, u2, u2 / "primary_deep"):
        check_provenance(folder)
    ids = {"U1": check_jobs(upstream, "chain.tsv", JOBS["U1"], ("U1_meltron", "U1_gate")),
           "R": check_jobs(upstream, "gate_R.job.tsv", JOBS["R"]), "U2": check_jobs(u2, "chain.tsv", JOBS["U2"])}
    if len(set().union(*ids.values())) != sum(JOBS.values()):
        stop("two gates name the same job id")
    for path in (upstream / "gate_R/evaluation/verdict.tsv", u2 / "primary_deep/gate_U2/verdict.tsv"):
        if not path.is_file():
            stop(f"{path} is missing, so its gate is not finished")
    if (upstream / "gate_U1").exists():
        stop("gate U1 has already run upstream; it is not computed twice")
    check_drivers(root, upstream)
    changed, same = changed_code(root, upstream)
    v31.read_preflight(upstream)

    rows = [(role, path, path.stat()) for role, path in reused(upstream, u2)]
    linked = [(path, state) for role, path, state in rows if role == "U1_upstream"]
    # The stopped run began from hard links to these files, so none may have been written after that.
    started = (upstream / "gate_b_human/run/tune/t_final.txt").stat().st_mtime_ns
    late = [str(path) for path, state in linked if state.st_mtime_ns > started or path.is_symlink()]
    if late:
        stop(f"{len(late)} upstream files are links or newer than the stopped run, first: {late[0]}")
    taken = [name for name in (*LINKED, "gate_b_human/run/tune/results", "gate_U1", v31.U1_PREFLIGHT, RECORD, TABLE, "chain.tsv")
             if os.path.lexists(root / name)]
    if taken:
        stop(f"{root} already has {', '.join(taken)}")
    size = sum(state.st_size for _, _, state in rows)
    print(f"upstream jobs with success: {JOBS}; reused files: {len(rows)}, {size} bytes, {len(linked)} of them linked\n"
          f"changed code: {', '.join(changed)}", flush=True)
    if dry_run:
        print("dry run: nothing was written")
        return

    # Snakemake compares times: a script exported by today's commit would be newer than every upstream result.
    for name in same:
        state = (upstream / "code" / name).stat()
        os.utime(root / "code" / name, ns=(state.st_atime_ns, state.st_mtime_ns))
    # Links to files in real folders: jobs add their files here, and no inode of the upstream folder gets a second name.
    for name in LINKED:
        for path, _, _ in os.walk(upstream / name):
            (root / os.path.relpath(path, upstream)).mkdir(parents=True, exist_ok=True)
    for path, state in linked:
        link = root / path.relative_to(upstream)
        link.symlink_to(path)
        os.utime(link, ns=(state.st_atime_ns, state.st_mtime_ns), follow_symlinks=False)
    for name in LINKED:                 # after the links, which change the time of their folder
        for path, _, _ in os.walk(upstream / name):
            state = os.stat(path)
            os.utime(root / os.path.relpath(path, upstream), ns=(state.st_atime_ns, state.st_mtime_ns))
    (root / v31.U1_PREFLIGHT).write_bytes((upstream / v31.U1_PREFLIGHT).read_bytes())
    from knn_background import sha256
    v31.write_json(root / RECORD, {
        "schema": SCHEMA, "commit": commit, "uncommitted_changes": False, "upstream_commit": COMMIT, "upstream_root": str(upstream),
        "u2_upstream_root": str(u2), "changed_code": changed, "jobs_with_success": JOBS, "files": len(rows), "bytes": size,
        "preflight_sha256": sha256(root / v31.U1_PREFLIGHT), "hashes": TABLE})
    print(f"gate U1 takes {len(gate.chroms)} chromosomes; {root / RECORD}")


def read_record(root):
    """The record of a resumed folder, or None. It has to fit the frozen commit and the copied preflight."""
    from knn_background import sha256
    path = Path(root) / RECORD
    if not path.exists():
        return None
    record = json.loads(path.read_text())
    wanted = {"schema": SCHEMA, "upstream_commit": COMMIT, "preflight_sha256": sha256(Path(root) / v31.U1_PREFLIGHT),
              "commit": json.loads((Path(root) / "code_provenance.json").read_text())["commit"]}
    wrong = [key for key, value in wanted.items() if record.get(key) != value]
    if wrong:
        stop(f"{path} does not fit this folder: {', '.join(wrong)}")
    return record


def manifest(gate, workers):
    """The hash table of all reused files as they are now. Writes nothing."""
    from knn_background import sha256
    root, record = gate.root, read_record(gate.root)
    if record is None:
        stop(f"{root} has no {RECORD}")
    upstream, u2 = Path(record["upstream_root"]), Path(record["u2_upstream_root"])
    found = reused(upstream, u2)
    for role, path in found:
        if role == "U1_upstream":
            link = root / path.relative_to(upstream)
            if not link.is_symlink() or os.readlink(link) != str(path):
                stop(f"{link} is no longer the link to its upstream file")
    states = [path.stat() for _, path in found]
    if (len(found), sum(state.st_size for state in states)) != (record["files"], record["bytes"]):
        stop("the upstream files are not those of the record")
    with ThreadPoolExecutor(workers) as pool:
        digests = list(pool.map(sha256, [path for _, path in found]))
    own = {path: digest for (_, path), digest in zip(found, digests)}
    with open(upstream / "gate_b_human/background/summary.tsv", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if own[upstream / f"gate_b_human/background/{row['scale']}.tsv"] != row["sha256"]:
                stop(f"background {row['scale']}.tsv differs from its summary")
    text = io.StringIO()
    writer = csv.writer(text, delimiter="\t", lineterminator="\n")
    writer.writerow(COLUMNS)
    writer.writerows((role, path, state.st_size, state.st_mtime_ns, digest) for (role, path), state, digest in zip(found, states, digests))
    print(f"{len(found)} reused files, {record['bytes']} bytes", flush=True)
    return text.getvalue().encode()


def seal(gate, workers):
    """Write the hash table before U1_meltron computes anything. It is written once: a second one would hide a change."""
    table = gate.root / TABLE
    if os.path.lexists(table):
        stop(f"{table} exists already and is never written again")
    text = manifest(gate, workers)
    partial = table.with_name(f".{TABLE}.partial")
    partial.write_bytes(text)
    os.link(partial, table)             # unlike a rename, it fails when the table has appeared meanwhile
    partial.unlink()
    print(f"sha256 of {TABLE}: {hashlib.sha256(text).hexdigest()}", flush=True)


def verify(gate, workers):
    """Before U1_gate reads anything: the reused files still have the hashes of the table. Writes nothing."""
    absent = [name for name in (RECORD, TABLE) if not (gate.root / name).is_file()]
    if absent:
        stop(f"{gate.root} has no {' and no '.join(absent)}, so the reused files cannot be checked")
    text = manifest(gate, workers)
    if (gate.root / TABLE).read_bytes() != text:
        stop(f"a reused file changed after {gate.root / TABLE} was written")
    print(f"all equal {TABLE}, sha256 {hashlib.sha256(text).hexdigest()}", flush=True)


def check_plan(gate):
    """Refuse a plan with any other job than the unfinished ones: nothing upstream may run again."""
    text = (gate.root / "gate_b_human/run/tune/dryrun.t_u1.txt").read_text()
    block = re.search(r"^Job stats:\njob +count\n[- ]+\n(.*?)^total +\d+$", text, re.M | re.S)
    jobs = {name: int(count) for name, count in (line.split() for line in block[1].splitlines())} if block else {}
    if jobs != PLAN:
        stop(f"Snakemake plans {jobs} instead of {PLAN}")
    print(f"Snakemake plans the {sum(PLAN.values())} unfinished jobs only: {jobs}", flush=True)
