#!/usr/bin/env python3
"""Build an SNAP-HiC-Diff manifest from a directory of Akita simulations.

Each simulation writes ``<prefix>.ctrl.cool``, ``<prefix>.pert.cool`` and
``<prefix>.json``. Both arms enter the manifest as separate samples so that
the pipeline's existing pairwise comparison treats them as a control/treatment
pair. The ``value_type=log2_oe`` column switches off ICE and O/E re-derivation.
"""
import argparse
import glob
import json
import os

import pandas as pd


def parse_prefix(path):
    base = os.path.basename(path)
    for suffix in (".ctrl.cool", ".pert.cool"):
        if base.endswith(suffix):
            return base[: -len(suffix)], suffix[1:-5]
    return None, None


def main(sim_dir, out_tsv, assembly="hg38"):
    rows = []
    for cool in sorted(glob.glob(os.path.join(sim_dir, "*.cool"))):
        prefix, arm = parse_prefix(cool)
        if prefix is None:
            continue
        meta_path = os.path.join(sim_dir, prefix + ".json")
        if not os.path.exists(meta_path):
            raise SystemExit(f"missing sidecar for {cool}: {meta_path}")
        meta = json.load(open(meta_path))
        sample = f"{prefix}_{arm}"
        rows.append({
            "sample_id": sample,
            "cool_uri": os.path.abspath(cool),
            "assembly": assembly,
            "value_type": "log2_oe",
            "pair_key": prefix,
            "arm": arm,
            "perturbation": meta["perturbation"],
            "chrom": meta["chrom"],
            "region_start": meta["start"],
            "region_end": meta["start"] + meta["length"],
        })
    if not rows:
        raise SystemExit(f"no .cool files under {sim_dir}")
    df = pd.DataFrame(rows)
    df.to_csv(out_tsv, sep="\t", index=False)
    print(f"wrote {len(df)} samples -> {out_tsv}")
    print(df[["sample_id", "arm", "perturbation"]].to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--assembly", default="hg38")
    a = ap.parse_args()
    main(a.sim_dir, a.out, a.assembly)
