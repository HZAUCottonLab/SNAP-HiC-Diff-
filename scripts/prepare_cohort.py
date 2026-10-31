#!/usr/bin/env python3
"""Prepare metadata only; never launch work or hash large mcool contents here."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import yaml

from cohort_catalog import build_pairs, discover_samples, split_pairs, write_stable


def prepare(source_dir, run_dir, batch_size=100, outdir=None, tmpdir=None):
    repo = Path(__file__).resolve().parents[1]
    run = Path(run_dir).resolve()
    frame = discover_samples(source_dir)
    pairs = build_pairs(frame.sample_id.tolist())
    config = yaml.safe_load((repo / "config/config.yaml").read_text())
    config.update(yaml.safe_load((repo / "config/chroms.yaml").read_text()))
    root = Path("/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff")
    config.update(manifest=str(run / "manifest.tsv"), mcool_manifest=str(run / "manifest_mcool.tsv"),
                  outdir=str(Path(outdir).resolve() if outdir else root / "results"),
                  tmpdir=str(Path(tmpdir).resolve() if tmpdir else root / "tmp"),
                  cohort_run_dir=str(run), cohort_reuse_tads=True)
    config["tad"]["run_root"] = str(root / "results/tad_runs")
    config["knn_significant_heatmap"]["enabled"] = False
    config["locus_heatmap"].update(enabled=True, loci_per_batch=50)
    if outdir is not None:
        # A new normalization/output tree needs its own deterministic baseline.
        config['cohort_reference_mode'] = 'bootstrap_current'
    text = frame.to_csv(sep="\t", index=False)
    write_stable(run / "manifest.tsv", text)
    write_stable(run / "manifest_mcool.tsv", text)
    write_stable(run / "pairs/all.yaml", yaml.safe_dump(dict(comparisons=pairs), sort_keys=False))
    write_stable(run / "pairs/none.yaml", "comparisons: []\n")
    for i, batch in enumerate(split_pairs(pairs, batch_size), 1):
        write_stable(run / f"pairs/batches/b{i:04d}.yaml", yaml.safe_dump(dict(comparisons=batch), sort_keys=False))
    pilot = [p for p in pairs if p["name"] in {"H1398_vs_L134", "H1387_vs_H1398", "H1387_vs_L134"}]
    write_stable(run / "pairs/pilot.yaml", yaml.safe_dump(dict(comparisons=pilot), sort_keys=False))
    write_stable(run / "config/base.yaml", yaml.safe_dump(config, sort_keys=False))
    backgrounds = []
    for preset in config["knn_empirical_pvalue"]["background_presets"]:
        path = Path(preset["file"])
        if not path.is_file():
            raise ValueError(f"missing background: {path}")
        backgrounds.append(dict(path=str(path), size=path.stat().st_size, mtime_ns=path.stat().st_mtime_ns))
    receipt = dict(repo=str(repo), code_commit=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo,text=True).strip(),
                   source=str(Path(source_dir).resolve()), outdir=config["outdir"], sample_count=len(frame),
                   pair_count=len(pairs), batch_size=batch_size, batch_count=len(split_pairs(pairs, batch_size)),
                   config_sha256=hashlib.sha256(yaml.safe_dump(config).encode()).hexdigest(), backgrounds=backgrounds)
    write_stable(run / "run_receipt.json", json.dumps(receipt, indent=2) + "\n")
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--batch-size", type=int, default=100)
    parser.add_argument("--outdir", type=Path)
    parser.add_argument("--tmpdir", type=Path)
    args = parser.parse_args()
    print(json.dumps(prepare(args.source_dir, args.run_dir, args.batch_size, args.outdir, args.tmpdir), indent=2))
