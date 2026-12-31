"""Only --check and --import-smoke may run on the login node."""
import argparse
import fcntl
import subprocess
import sys
from p1_common import (ROOT, OUT, CFG, POOL, PACK_KEYS, PAIRS, require, check, node, stamp, digest, artifact,
                       save, os, json, Path, G1_ARCHIVE, G1_IMPORTS, G1_PREVIOUS, previous_g1)
from p1_common import STEP2_FOLD_SEALED_CODE_ID, STEP2_MANIFEST_SHA
from make_provenance import identity, inputs


def run(env, program, *args):
    subprocess.run([CFG[env], str(ROOT/program), *args], check=True, cwd=ROOT,
                   env=dict(os.environ, CUDA_VISIBLE_DEVICES="", TORCH_DEVICE_BACKEND_AUTOLOAD="0"))


def inventory(d):
    if d == OUT/"step2":
        return {p.name: artifact(p) for p in sorted(d.iterdir())
                if p.name not in ("manifest.json", ".done", "scratch")}
    return {p.name: artifact(p) for p in sorted(d.iterdir())
            if p.is_file() and p.name not in ("manifest.json", ".done") and
            not p.name.endswith((".partial", ".part")) and
            (d == OUT/"step1" or not p.name.endswith(".receipt"))}


def require_outputs(d,i):
    names = {"start.json","metrics.json"}
    if i==1:
        names.update(("anchors.h5","events.json","sv_verified.json","genes.json","counts.json","kmer.npz",
                      "tests_pt.json","tests_sn.json"))
        names.update(s+ext for s in CFG["yy"] for ext in (".mcool",".json"))
        names.update(s+".h5" for s in PACK_KEYS+["J668","YY1"])
        names |= {n+".receipt" for n in names if n.endswith(".mcool") or
                  (n.endswith(".h5") and n != "anchors.h5")}
    elif i==2:
        names.add("sentinel.json")
        names.update(f"{m}_{k}.h5" for m in ("M0","M1","M2") for k in range(1,14))
        names.update(f"{m}_{k}.h5" for m in ("-PcG","-extr","-compaction","-wall","-res") for k in (1,4,7,10,12))
    else:
        names.update(("snap.json","shapley.json","attribution.tsv","enrichment.json",
                      "inverse.json","folds.json","jumps.h5"))
        names.update(f"decode_{k}.h5" for k in range(14))
        for method in ("pan","v3","v3_1d"):
            names.add(method+"_null.json")
            names.update(f"{method}_{a}_{b}.tsv" for a,b in PAIRS+[("J668","YY1")])
    for name in sorted(names):
        p = d/name
        require(p.is_file() and not p.is_symlink() and p.stat().st_size>0,f"missing {name}")


# Job 43880520. Bind the exception to the exact reviewed manifest.
SEALED_G1_CODE = "54f35b30d36d5f23ba8959e74b9df277dad86bb90f06cdae0323b844dd22784c"
SEALED_G1_SHA = "66feca900f4f6086784ef33a3a1a4c4fdb6bf4dc9073ced46bd30b690aa25ef8"


BACKUPS = {"manifest.json":"manifest_43891206.json", "metrics.json":"metrics_raw_43891206.json",
           "G2.json":"G2_raw_43891206.json"}
PREFLIGHT = "preflight_recal_pt.json"


def check_folds(d, expected):
    folds = {n for n in expected if n.endswith(".h5")}
    require(len(folds)==64 and folds=={p.name for p in d.glob("*.h5")}, "fold set mismatch")
    for name in sorted(folds):
        require(artifact(d/name)==expected[name], f"sealed fold changed: {name}")
        receipt = json.loads((d/(name+".receipt")).read_text())
        require(receipt==dict(code_id=STEP2_FOLD_SEALED_CODE_ID, **expected[name]), name)


def sealed_step2(d, published=False):
    if not published:
        node()
    require_outputs(d,2)
    require(not any(p.is_symlink() for p in d.rglob("*")), "unsafe step2 path")
    require((d/"scratch").is_dir() and not any(p.is_file() for p in (d/"scratch").rglob("*")),
            "unexpected scratch files")
    archive = d/BACKUPS["manifest.json"]
    original = archive if archive.exists() else d/"manifest.json"
    require(digest(original)==STEP2_MANIFEST_SHA, "wrong 43891206 manifest")
    record = json.loads(original.read_text())
    require(record["code_id"]==STEP2_FOLD_SEALED_CODE_ID and record["step"]==2 and
            record["parent"]==SEALED_G1_SHA, "wrong sealed lineage")
    expected = record["artifacts"]
    names = set(expected) | {"manifest.json"} | {n+".receipt" for n in expected if n.endswith(".h5")}
    extra = set(BACKUPS.values()) | {PREFLIGHT}
    actual = {p.name for p in d.iterdir() if p.name!="scratch"}
    if published:
        require(actual==names | extra | {".done"}, "published step2 drift")
    else:
        require(names <= actual <= names | extra, "unexpected step2 inventory")
    check_folds(d,expected)
    for name,info in expected.items():
        if name.endswith(".h5"):
            continue
        path = d/BACKUPS[name] if name in BACKUPS and (d/BACKUPS[name]).exists() else d/name
        require(artifact(path)==info, f"wrong original {name}")
    if not published:
        for name,copy in BACKUPS.items():
            if not (d/copy).exists():
                with (d/copy).open("xb") as out:
                    out.write((d/name).read_bytes())
            require(digest(d/copy)==(STEP2_MANIFEST_SHA if name=="manifest.json"
                                     else expected[name]["sha256"]), copy)
    return expected


def recalibrate(d):
    expected = sealed_step2(d)
    run("pt", "test_phase1.py", "pt", "--preflight", "--out", str(d/PREFLIGHT))
    run("pt", "p1_train_eval.py", "--recal")
    metrics = json.loads((d/"metrics.json").read_text())
    lineage = dict(step=2, parent=SEALED_G1_SHA, code_id=stamp(), fold_code_id=STEP2_FOLD_SEALED_CODE_ID)
    status = dict(**lineage, metrics=metrics, verdict="G2_PASS" if metrics["pass"] else "G2_FAIL")
    status.update({k:v for k,v in metrics.items() if k.startswith("normalized_error") or k=="indirect_warning"})
    save(d/"G2.json",status)
    files = inventory(d)
    require(all(files[n]==v for n,v in expected.items() if n.endswith(".h5")), "fold drift")
    save(d/"manifest.json", dict(**lineage, artifacts=files))
    require(metrics["pass"] is True, "G2_FAIL; see G2.json")
    (d/".done").write_text(digest(d/"manifest.json")+"\n")


def verify(i, *, metadata_only=False):
    d = OUT/f"step{i}"
    require_outputs(d,i)
    m = d/"manifest.json"
    done = d/".done"
    require(m.is_file() and done.is_file() and not m.is_symlink() and not done.is_symlink(),
            "unsafe seal")
    checksum = digest(m)
    require(done.read_text().strip() == checksum, f"step{i} incomplete")
    record = json.loads(m.read_text())
    sealed = i == 1 and record["code_id"] == SEALED_G1_CODE and checksum == SEALED_G1_SHA
    require((sealed or record["code_id"] == stamp()) and record["step"] == i and
            record["parent"] == (digest(OUT/f"step{i-1}/manifest.json") if i > 1 else None),
            "artifact lineage mismatch")
    if i==2:
        require(not metadata_only,"metadata audit limited to G1")
        sealed_step2(d, published=True)
        require(record.get("fold_code_id")==STEP2_FOLD_SEALED_CODE_ID, "wrong fold lineage")
    if metadata_only:
        # Login-node audit only. execute() always hashes every artifact.
        require(sealed, "metadata audit requires the reviewed G1 seal")
        for name, expected in record["artifacts"].items():
            path = d/name
            require(path.is_file() and not path.is_symlink() and
                    path.stat().st_size == expected["size"], name)
            if path.suffix not in (".h5", ".mcool", ".npz"):
                require(digest(path) == expected["sha256"], name)
    else:
        require(record["artifacts"] == inventory(d), "artifact inventory mismatch")
    verdict = json.loads((d/f"G{i}.json").read_text())
    if i==2:
        require(verdict.get("fold_code_id")==STEP2_FOLD_SEALED_CODE_ID and
                verdict["metrics"]==json.loads((d/"metrics.json").read_text()) and
                verdict["metrics"]["pass"] is True, "G2 inconsistent")
    require(verdict["verdict"] == f"G{i}_PASS" and verdict["code_id"] == record["code_id"], verdict)


def resume_start(d, lineage, resume):
    start = d/"start.json"
    require(not start.is_symlink(), "unsafe start")
    old = json.loads(start.read_text())
    if old == lineage:
        return
    require(resume and d == G1_ARCHIVE.parent and lineage["step"] == 1 and
            old == dict(code_id=G1_PREVIOUS, parent=None, step=1), "stale resume")
    record = previous_g1(d/"manifest.json")
    require(artifact(start) == record["artifacts"]["start.json"], "G1-c start mismatch")
    prior = d/"import_43878563.json"
    require(artifact(prior) == record["artifacts"][prior.name], "G1-c prior archive mismatch")
    sealed = {p.name for p in d.iterdir() if p.suffix in (".h5", ".mcool")}
    require(sealed == G1_IMPORTS | {"anchors.h5"} and not any(d.glob("*.partial")) and
            {p.name for p in d.glob("*.receipt")} == {n+".receipt" for n in G1_IMPORTS},
            "unexpected G1-c products")
    # Archive first. An interruption before the atomic start replacement is retryable.
    if not G1_ARCHIVE.exists():
        save(G1_ARCHIVE, record)
    previous_g1(G1_ARCHIVE)
    save(start, lineage)


def can_enter_step(i, d=None, read_only=False):
    """Return whether an unsealed step directory may be entered in place."""
    d = OUT/f"step{i}" if d is None else Path(d)
    if i == 1:
        return not d.exists() and not (d/".done").exists()
    if i != 3:
        return False
    if (d/".done").exists():
        return False
    if d.exists():
        try:
            entries = d.rglob("*")
            if any(p.is_symlink() for p in entries):
                return False
        except OSError:
            return False
        gate = d/f"G{i}.json"
        if gate.is_file():
            try:
                if json.loads(gate.read_text()).get("verdict") == f"G{i}_PASS":
                    return False
            except (OSError, ValueError, TypeError):
                pass
    return True


def execute(i, resume, recal=False):
    node()
    require(int(os.environ["P1_CORES"]) == (16,16,32)[i-1], "core allocation")
    require(identity(inputs()) == stamp(), "source mismatch")
    OUT.mkdir(parents=True,exist_ok=True)
    require(OUT.resolve() == OUT, "unsafe results directory")
    lock = (OUT/".lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    for k in range(1, i):
        verify(k)
    d = OUT/f"step{i}"
    require(d.resolve() == d, "unsafe step directory")
    require(recal == (i==2), "step2 requires --recal, training disabled")
    if i==2:
        if (d/".done").exists():
            return verify(2)
        return recalibrate(d)
    retry_failed = bool(i == 3 and d.exists() and not (d/".done").exists() and not resume)
    if d.exists() and not resume:
        require(can_enter_step(i, d, read_only=True), f"sealed or unsafe step{i}")
    if retry_failed:
        # Failed runs may leave state JSON, partial products, or scratch caches.
        # They are intentionally ignored and safely overwritten below.
        require(can_enter_step(i, d, read_only=True), f"unsafe failed step{i}")
    if (d/".done").exists():
        verify(i)
        return
    d.mkdir(exist_ok=True)
    lineage = dict(code_id=stamp(), step=i,
                   parent=digest(OUT/f"step{i-1}/manifest.json") if i > 1 else None)
    if (d/"start.json").exists() and not retry_failed:
        resume_start(d, lineage, resume)
    elif retry_failed:
        save(d/"start.json", lineage)
    else:
        require(not any(d.iterdir()), "unknown files")
        save(d/"start.json", lineage)
    os.environ["P1_RESUME"] = str(int(resume))
    tmp = d/"scratch"
    tmp.mkdir(exist_ok=True)
    os.environ.update(TMPDIR=str(tmp), TORCH_HOME=str(tmp), XDG_CACHE_HOME=str(tmp),
                      NUMBA_CACHE_DIR=str(tmp), MPLCONFIGDIR=str(tmp))
    status = dict(**lineage, verdict=f"G{i}_FAIL")
    gate = d/f"G{i}.json"
    save(gate, status)
    try:
        if i == 1:
            for env in ("pt", "sn"):
                run(env, "test_phase1.py", env)
            run("sn", "p1_mcool_yy1.py")
            run("sn", "p1_tensor_pack.py")
        else:
            run("sn", "p1_counterfactual_snap.py")
            run("pt", "p1_inverse_ppi.py", "decode")
            run("sn", "p1_inverse_ppi.py", "evaluate")
        metrics = json.loads((d/"metrics.json").read_text())
        status["metrics"] = metrics
        if metrics["pass"] is True:
            require_outputs(d,i)
            status["verdict"] = f"G{i}_PASS"
    except Exception as exc:
        status["error"] = str(exc)
        raise
    finally:
        save(gate, status)
        if i == 3:
            save(d/"phase1_verdict.json", status)
            report = ["# Pan-SNAP Phase 1", stamp()]
            for k in range(1, 4):
                report.extend([f"## G{k}", "~~~json", (OUT/f"step{k}/G{k}.json").read_text(), "~~~"])
            (d/"phase1_summary_report.md").write_text("\n\n".join(report))
        save(d/"manifest.json", dict(**lineage, artifacts=inventory(d)))
    require(status["verdict"] == f"G{i}_PASS", status)
    (d/".done").write_text(digest(d/"manifest.json")+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("config")
    parser.add_argument("step", choices=("step1","step2","step3"))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--import-smoke", choices=("pt","sn"))
    mode.add_argument("--resume", action="store_true")
    mode.add_argument("--recal", action="store_true")
    a = parser.parse_args()
    require(Path(a.config).resolve() == ROOT/"config_phase1.json", "unfrozen config")
    if a.import_smoke:
        run(a.import_smoke, "p1_smoke.py", a.import_smoke)
        sys.exit(0)
    check()
    if not a.check:
        execute(int(a.step[-1]), a.resume, a.recal)
