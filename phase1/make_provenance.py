"""Freeze local sources and the read-only v3 import closure without invoking git."""
from p1_common import ROOT, V3, V3_REFS, MODULES, digest, hashlib, save


def inputs():
    paths = [p.name for p in ROOT.iterdir() if p.suffix in (".py", ".sh")]
    paths += [str(p.relative_to(ROOT)) for p in V3_REFS] + ["config_phase1.json", "README.md"]
    paths += [str(V3.relative_to(ROOT)/(m+".py")) for m in MODULES]
    return {p: digest(ROOT/p) for p in sorted(paths)}


def identity(entries):
    return hashlib.sha256(lines(entries).encode()).hexdigest()


def lines(entries):
    return "".join(f"{h}  {p}\n" for p, h in sorted(entries.items()))


if __name__ == "__main__":
    data = inputs()
    save(ROOT/"PROVENANCE.json", dict(code_id=identity(data), algorithm="sha256", sources=data))
    data["PROVENANCE.json"] = digest(ROOT/"PROVENANCE.json")
    (ROOT/"SHA256SUMS").write_text(lines(data))
