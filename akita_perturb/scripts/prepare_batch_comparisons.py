"""Derive immutable compare-only configs from the accepted support_v2 cohort.

Run from any directory; relative source/config paths mean the repository root.
The full config, manifest, index and pair records are never rewritten.
"""
import argparse
from collections import Counter
from copy import deepcopy
import csv
from pathlib import Path

import yaml


REPO = Path(__file__).resolve().parents[2]
PAIR_COUNTS = {"identity": 300, "random_insert": 300, "ctcf_insert": 300,
               "random_delete": 300, "ctcf_delete": 26}


def _resolve(path):
    path = Path(path)
    return path if path.is_absolute() else REPO / path


def _config_path(path):
    path = path.resolve()
    return str(path.relative_to(REPO)) if path.is_relative_to(REPO) else str(path)


def _validated_pairs(index_path, pairs):
    with index_path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    required = {"locus_id", "perturbation", "arm", "sample_id"}
    if not rows or not required <= rows[0].keys():
        raise ValueError("index requires locus_id, perturbation, arm and sample_id")
    by_key, samples = {}, set()
    for row in rows:
        key = (row["locus_id"], row["perturbation"], row["arm"])
        if row["arm"] not in {"ctrl", "pert"} or not row["sample_id"]:
            raise ValueError(f"invalid index arm or sample_id: {key}")
        if key in by_key or row["sample_id"] in samples:
            raise ValueError(f"duplicate index sample or locus/class/arm: {key}")
        by_key[key] = row["sample_id"]
        samples.add(row["sample_id"])
    if len(rows) != 2452 or {r["locus_id"] for r in rows} != {
            f"L{i:05d}" for i in range(300)}:
        raise ValueError("expected unchanged 300-locus/2452-sample index cohort")
    expected, counts = {}, Counter()
    for locus, perturbation in sorted({key[:2] for key in by_key}):
        try:
            sample_a = by_key[locus, perturbation, "ctrl"]
            sample_b = by_key[locus, perturbation, "pert"]
        except KeyError as exc:
            raise ValueError(f"missing index arm for {locus}/{perturbation}") from exc
        expected[f"{locus}__{perturbation}__ctrl_vs_pert"] = (sample_a, sample_b, locus)
        counts[perturbation] += 1
    if counts != PAIR_COUNTS:
        raise ValueError(f"unexpected index comparison coverage: {dict(counts)}")
    if not isinstance(pairs, list):
        raise ValueError("pairs comparisons must be a list")
    seen = set()
    for pair in pairs:
        if not isinstance(pair, dict) or not {"name", "sample_a", "sample_b"} <= pair.keys():
            raise ValueError("pair requires name, sample_a and sample_b")
        name = pair["name"]
        if name in seen:
            raise ValueError(f"duplicate comparison: {name}")
        seen.add(name)
        if name not in expected:
            raise ValueError(f"unexpected comparison: {name}")
        if (pair["sample_a"], pair["sample_b"]) != expected[name][:2]:
            raise ValueError(f"comparison sample identities differ from index: {name}")
    if seen != expected.keys():
        raise ValueError(f"missing comparisons: {sorted(expected.keys() - seen)}")
    return expected


def prepare_batch_comparisons(root, start=0, end=15, output_dir=None):
    """Write requested 20-locus batches; reject conflicts before writing any file."""
    if not 0 <= start < end <= 15:
        raise ValueError("batch range must be within 0..15, with exclusive END")
    root = _resolve(root)
    output_dir = _resolve(output_dir) if output_dir is not None else root / "config/batches"
    config = yaml.safe_load((root / "config/bench.yaml").read_text(encoding="utf-8"))
    pairs_doc = yaml.safe_load(_resolve(config["window_compare"]["pairs_file"]).read_text(encoding="utf-8"))
    pairs = pairs_doc["comparisons"]
    expected = _validated_pairs(root / "index.tsv", pairs)
    planned, summary = {}, []
    for batch in range(start, end):
        tag = f"b{batch:02d}"
        loci = {f"L{i:05d}" for i in range(batch * 20, (batch + 1) * 20)}
        selected = [pair for pair in pairs if expected[pair["name"]][2] in loci]
        batch_pairs = output_dir / f"{tag}_pairs.yaml"
        batch_config = output_dir / f"{tag}.yaml"
        selected_doc = deepcopy(pairs_doc)
        selected_doc["comparisons"] = selected
        derived = deepcopy(config)
        derived["window_compare"]["pairs_file"] = _config_path(batch_pairs)
        for path, document in ((batch_pairs, selected_doc), (batch_config, derived)):
            planned[path] = yaml.safe_dump(document, sort_keys=False, allow_unicode=True).encode("utf-8")
        summary.append({"batch": tag, "loci": len(loci), "comparisons": len(selected),
                        "config": str(batch_config), "pairs": str(batch_pairs)})
    # Check the entire request first, so a stale file does not yield partial output.
    for path, content in planned.items():
        if path.exists() and path.read_bytes() != content:
            raise FileExistsError(f"refusing to replace differing generated file: {path}")
    output_dir.mkdir(parents=True, exist_ok=True)
    for path, content in planned.items():
        try:
            with path.open("xb") as handle:
                handle.write(content)
        except FileExistsError:
            if path.read_bytes() != content:
                raise FileExistsError(f"refusing to replace differing generated file: {path}")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", help="accepted support_v2 data root")
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--end", type=int, default=15, help="exclusive batch END")
    parser.add_argument("--output-dir", help="optional independent probe output directory")
    args = parser.parse_args()
    for batch in prepare_batch_comparisons(args.root, args.start, args.end, args.output_dir):
        print(f"{batch['batch']}: {batch['loci']} loci, {batch['comparisons']} comparisons; {batch['config']}")


if __name__ == "__main__":
    main()
