"""Only --check and --import-smoke may run on the login node."""
import argparse
import fcntl
import subprocess
import sys
from p1_common import (ROOT, OUT, CFG, POOL, PACK_KEYS, PAIRS, require, check, node, stamp, digest, artifact,
                       save, os, json, Path, G1_ARCHIVE, G1_IMPORTS, G1_PREVIOUS, previous_g1)
from p1_common import STEP2_FOLD_SEALED_CODE_ID, STEP2_MANIFEST_SHA
from p1_common import (STEP2_RECAL_SEALED_CODE_ID, STEP2_RECAL_MANIFEST_SHA,
                       STEP2_RECAL_G2_SHA, STEP2_PARTIAL)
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
            not p.name.endswith((".partial", ".part"))}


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


def check_folds(d, expected, metadata_only=False):
    folds = {n for n in expected if n.endswith(".h5")}
    require(len(folds)==64 and folds=={p.name for p in d.glob("*.h5")}, "fold set mismatch")
    for name in sorted(folds):
        path = d/name
        require(path.is_file() and not path.is_symlink() and
                path.stat().st_size == expected[name]["size"] and
                (metadata_only or digest(path)==expected[name]["sha256"]), f"sealed fold changed: {name}")
        receipt = json.loads((d/(name+".receipt")).read_text())
        require(receipt==dict(code_id=STEP2_FOLD_SEALED_CODE_ID, **expected[name]), name)


def sealed_step2(d, published=False):
    require(published, "Step 2 sealed for read-only verification")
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
    require(actual==names | extra | {".done"}, "published step2 drift")
    check_folds(d,expected)
    for name,info in expected.items():
        if name.endswith(".h5"):
            continue
        path = d/BACKUPS[name] if name in BACKUPS and (d/BACKUPS[name]).exists() else d/name
        require(artifact(path)==info, f"wrong original {name}")
    return expected


def partial_parent(d, metadata_only):
    require(not d.is_symlink() and not any(p.is_symlink() for p in d.rglob("*")), "unsafe Step 2")
    manifest,gate = d/"manifest.json",d/"G2.json"
    require(digest(manifest)==STEP2_RECAL_MANIFEST_SHA and digest(gate)==STEP2_RECAL_G2_SHA,
            "unrecognized 43893207 snapshot")
    record,g2 = (json.loads(p.read_text()) for p in (manifest,gate))
    require(digest(OUT/"step1/manifest.json")==SEALED_G1_SHA and
            all(r["code_id"]==STEP2_RECAL_SEALED_CODE_ID and r["step"]==2 and
                r["parent"]==SEALED_G1_SHA and r["fold_code_id"]==STEP2_FOLD_SEALED_CODE_ID
                for r in (record,g2)), "unrecognized parent or fold lineage")
    files = record["artifacts"]
    require({p.name for p in d.iterdir()}==set(files)|{"manifest.json","scratch"} and
            (d/"scratch").is_dir() and all(p.is_dir() for p in (d/"scratch").rglob("*")),
            "Step 2 inventory drift")
    check_folds(d,files,metadata_only)
    for name,expected in files.items():
        if not name.endswith(".h5"):
            require(artifact(d/name)==expected, f"changed Step 2 artifact {name}")
    metrics = json.loads((d/"metrics.json").read_text())
    require(g2["verdict"]=="G2_FAIL" and metrics==g2["metrics"] and metrics["pass"] is False
            and metrics["criteria"]==[True,False,True,True,True] and metrics["strata"][0]=="all"
            and metrics["models"][:3]==["M0","M1","M2"] and metrics["targets"]==["IS","C","BS"],
            "partial gate inconsistent")
    mse = metrics["mse_denoised"]
    ratios = {t:mse[2][0][j]/mse[0][0][j] for j,t in enumerate(metrics["targets"])}
    require(ratios["IS"]<=.90 and ratios["BS"]<=.90, "IS/BS gate failed")
    summary = {k:g2[k]["M2"] for k in ("normalized_error_raw","normalized_error_denoised",
                                       "normalized_error_xrep_clean5")}
    summary.update(verdict=g2["verdict"],model="M2",denoised_by_target=ratios,
                   indirect_warning=g2["indirect_warning"],criteria=metrics["criteria"])
    return dict(step2_gate_status=STEP2_PARTIAL,step2_manifest_sha256=STEP2_RECAL_MANIFEST_SHA,
                step2_g2_sha256=STEP2_RECAL_G2_SHA,step2_summary=summary)


def verify(i, *, metadata_only=False):
    d = OUT/f"step{i}"
    require_outputs(d,i)
    m = d/"manifest.json"
    done = d/".done"
    if i==2 and not done.exists() and not done.is_symlink():
        return partial_parent(d,metadata_only)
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

    if i==2:
        return dict(step2_gate_status="G2_PASS",step2_manifest_sha256=checksum,
                    step2_g2_sha256=digest(d/"G2.json"),step2_summary={"verdict":"G2_PASS"})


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
    parents = {k:verify(k) for k in range(1,i)}
    d = OUT/f"step{i}"
    require(d.resolve() == d, "unsafe step directory")
    require(recal == (i==2), "step2 requires --recal, training disabled")
    if i==2:
        return verify(2)
    if (d/".done").exists():
        return verify(i)
    if i==3:
        require(can_enter_step(i,d) and (not d.exists() or
                all(p.is_dir() or p.stat().st_nlink==1 for p in d.rglob("*"))), "unsafe Step 3 restart")
        resume = resume or (d/"start.json").exists()
    d.mkdir(exist_ok=True)
    lineage = dict(code_id=stamp(), step=i,
                   parent=digest(OUT/f"step{i-1}/manifest.json") if i > 1 else None)
    if i==3:
        lineage.update(parents[2])
    if (d/"start.json").exists():
        resume_start(d, lineage, resume)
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
            run("pt", "test_phase1.py", "pt", "--preflight", "--out", str(d/"preflight_pt.json"))
            run("sn", "p1_counterfactual_snap.py")
            run("pt", "p1_inverse_ppi.py", "decode")
            run("sn", "p1_inverse_ppi.py", "evaluate")
        metrics = json.loads((d/"metrics.json").read_text())
        status["metrics"] = metrics
        require_outputs(d,i)
        if metrics["pass"] is True:
            status["verdict"] = f"G{i}_PASS"
    except Exception as exc:
        status["error"] = str(exc)
        raise
    finally:
        publish(d,lineage,status)
    finish(d,status)


def publish(d,lineage,status):
    i = lineage["step"]
    save(d/f"G{i}.json",status)
    if i==3:
        save(d/"phase1_verdict.json",status)
        report = ["# Pan-SNAP Phase 1", stamp()]
        for k in range(1,4):
            report.extend([f"## G{k}", "~~~json", (OUT/f"step{k}/G{k}.json").read_text(), "~~~"])
        (d/"phase1_summary_report.md").write_text("\n\n".join(report))
        for path in d.iterdir():
            if path.is_file():
                with path.open("rb") as stream:
                    os.fsync(stream.fileno())
    save(d/"manifest.json",dict(**lineage,artifacts=inventory(d)))
    fd = os.open(d,os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def finish(d,status):
    i = status["step"]
    require(status["verdict"]==f"G{i}_PASS", f"G{i}_FAIL; see G{i}.json")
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
    if a.step=="step3":
        from p1_common import check_tpm
        check_tpm()
    if not a.check:
        execute(int(a.step[-1]), a.resume, a.recal)
