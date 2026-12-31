#!/usr/bin/env python3
"""Write PROVENANCE.json and SHA256SUMS for this directory (login-node safe: stat + hashing of small source files).

Inputs are recorded by size and mtime only (never opened). Run from anywhere:
    python make_provenance.py
"""
import datetime
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rs_common as C  # noqa: E402

SKIP = {"SHA256SUMS", "PROVENANCE.json"}


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def stat_tag(p):
    p = Path(p)
    if not p.exists():
        return {"path": str(p), "exists": False}
    st = p.stat()
    return {"path": str(p), "exists": True, "is_dir": p.is_dir(), "size": st.st_size,
            "mtime": datetime.datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds")}


def git(*a):
    try:
        return subprocess.run(["git", "-C", str(HERE), *a], capture_output=True, text=True, timeout=10).stdout.strip()
    except Exception as e:  # pragma: no cover
        return f"error: {e}"


def tool_version(cmd):
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=10)
        return (r.stdout or r.stderr).strip().splitlines()[0]
    except Exception as e:
        return f"error: {e}"


def main():
    files = sorted(p.name for p in HERE.iterdir()
                   if p.is_file() and p.name not in SKIP and p.suffix in {".py", ".sh", ".md"})
    sums = {f: sha256(HERE / f) for f in files}
    inputs = {k: stat_tag(getattr(C, k)) for k in
              ["CWORLD", "FEAT_TAD", "S1_CHAIN", "PAF_CACHE_RO", "LEGACY_JSON", "CHK", "META", "STAGE0",
               "CLUSTERS", "REARR_LD", "INV_BED", "TRA_BED", "PAV_VCF", "TE_DIR", "TE_LIB", "L128_FAI"]}
    inputs["SNP_VCF"] = {c: stat_tag(C.SNP_VCF.format(chrom=c)) for c in C.CHROMS}
    prov = {
        "created": datetime.datetime.now().isoformat(timespec="seconds"),
        "branch": git("rev-parse", "--abbrev-ref", "HEAD"),
        "base_commit": git("rev-parse", "HEAD"),
        "python": sys.executable, "python_version": sys.version.split()[0],
        "minimap2": {"path": C.MINIMAP2, "version": tool_version([C.MINIMAP2, "--version"])},
        "zstd": {"path": C.ZSTD, "version": tool_version([C.ZSTD, "--version"])},
        "out_root": str(C.OUT_ROOT),
        "inputs": inputs,
        "sha256": sums,
    }
    (HERE / "PROVENANCE.json").write_text(json.dumps(prov, indent=1) + "\n")
    sums["PROVENANCE.json"] = sha256(HERE / "PROVENANCE.json")
    (HERE / "SHA256SUMS").write_text("".join(f"{h}  {f}\n" for f, h in sorted(sums.items())))
    missing = [k for k, v in inputs.items() if k != "SNP_VCF" and not v["exists"]]
    missing += [c for c, v in inputs["SNP_VCF"].items() if not v["exists"]]
    print(f"files={len(sums)} missing_inputs={missing}")


if __name__ == "__main__":
    main()
