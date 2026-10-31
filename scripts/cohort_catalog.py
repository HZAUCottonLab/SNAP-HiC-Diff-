"""Deterministic, read-only catalog of shared cohort inputs."""
from itertools import combinations
from pathlib import Path
import os
import re
import tempfile

import h5py
import pandas as pd
import yaml


def checked_ids(ids):
    values = list(ids)
    if len(values) != len(set(values)):
        raise ValueError("duplicate sample IDs")
    if any(not isinstance(s, str) or not re.fullmatch(r"[A-Za-z0-9_-]+", s) or "_vs_" in s for s in values):
        raise ValueError("unsafe sample ID")
    return sorted(values)


def build_pairs(sample_ids):
    return [dict(name=f"{a}_vs_{b}", sample_a=a, sample_b=b)
            for a, b in combinations(checked_ids(sample_ids), 2)]


def split_pairs(pairs, batch_size=100):
    if type(batch_size) is not int or batch_size < 1:
        raise ValueError("batch_size must be positive")
    return [pairs[i:i + batch_size] for i in range(0, len(pairs), batch_size)]


def discover_samples(source_dir):
    files = sorted(Path(source_dir).resolve().glob("*.mcool"))
    if not files:
        raise ValueError("no mcool inputs")
    checked_ids([p.stem for p in files])
    signature = None
    rows = []
    for path in files:
        with h5py.File(path, "r") as handle:
            if not {"4000", "8000", "20000"}.issubset(handle["resolutions"]):
                raise ValueError(f"required resolution missing: {path}")
            current = tuple((tuple(handle[f"resolutions/{r}/chroms/name"].asstr()[:]),
                             tuple(map(int, handle[f"resolutions/{r}/chroms/length"][:])))
                            for r in (4000, 8000, 20000))
            if any(item != current[0] for item in current) or (signature is not None and current != signature):
                raise ValueError(f"reference mismatch: {path}")
            signature = current
        rows.append(dict(sample_id=path.stem, cool_uri=str(path), assembly="cotton"))
    return pd.DataFrame(rows)


def write_stable(path, content):
    path = Path(path)
    if path.is_file() and path.read_text() == content:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temp = tempfile.mkstemp(prefix="." + path.name, dir=path.parent)
    try:
        with os.fdopen(fd, "w") as handle:
            handle.write(content)
        os.replace(temp, path)
    finally:
        Path(temp).unlink(missing_ok=True)


def read_catalog(config):
    """Explicit authoritative indexes take precedence over legacy checkout data."""
    manifest = Path(config.get("mcool_manifest", "data/manifest_mcool.tsv"))
    if not manifest.exists():
        if "mcool_manifest" in config:
            raise ValueError(f"missing authoritative manifest: {manifest}")
        manifest = Path(config["manifest"])
    frame = pd.read_csv(manifest, sep="\t", dtype=str)
    checked_ids(frame.sample_id.tolist())
    samples = dict(zip(frame.sample_id, frame.cool_uri))
    pairs_path = Path(config.get("window_compare", {}).get("pairs_file", "data/window_compare_pairs.yaml"))
    pairs = (yaml.safe_load(pairs_path.read_text()) or {}).get("comparisons", []) if pairs_path.exists() else []
    indexed = {}
    for row in pairs:
        a, b, name = row["sample_a"], row["sample_b"], row["name"]
        if a not in samples or b not in samples or a == b or name in indexed or a >= b or name != f"{a}_vs_{b}":
            raise ValueError(f"invalid comparison: {row}")
        indexed[name] = (a, b)
    return samples, pairs, indexed


def validate_cohort(run):
    """Prove exact canonical all-pairs coverage and disjoint batch coverage."""
    run = Path(run)
    ids = pd.read_csv(run / 'manifest.tsv', sep='\t', dtype=str).sample_id.tolist()
    expected = build_pairs(ids)
    manifest = run / 'manifest_mcool.tsv'
    if manifest.exists() and not pd.read_csv(run / 'manifest.tsv', sep='\t', dtype=str).equals(pd.read_csv(manifest, sep='\t', dtype=str)):
        raise ValueError('authoritative sample coverage mismatch')
    receipt = run / 'run_receipt.json'
    if receipt.exists():
        import json
        recorded = json.loads(receipt.read_text())
        if recorded['sample_count'] != len(ids) or recorded['pair_count'] != len(expected):
            raise ValueError('frozen cohort coverage mismatch')
    def rows(path):
        return (yaml.safe_load(path.read_text()) or {}).get('comparisons', [])
    actual = rows(run / 'pairs/all.yaml')
    if actual != expected:
        raise ValueError('canonical all-pairs coverage mismatch')
    union = [p for path in sorted((run / 'pairs/batches').glob('b*.yaml')) for p in rows(path)]
    if union != expected:
        raise ValueError('canonical batch coverage mismatch')
    allowed = {p['name']: p for p in expected}
    pilot = rows(run / 'pairs/pilot.yaml') if (run / 'pairs/pilot.yaml').exists() else []
    if len({p['name'] for p in pilot}) != len(pilot) or any(allowed.get(p['name']) != p for p in pilot):
        raise ValueError('canonical pilot coverage mismatch')
    return len(expected)
