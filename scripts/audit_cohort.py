#!/usr/bin/env python3
"""Audit real cohort products; markers alone never imply completion."""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import yaml

from cohort_catalog import write_stable


def validate_table(path, required_columns, allow_empty=True):
    with Path(path).open() as handle:
        rows = csv.reader(handle, delimiter="\t")
        header = next(rows, [])
        if not set(required_columns).issubset(header):
            raise ValueError(f"invalid columns: {path}")
        count = 0
        for row in rows:
            if len(row) != len(header):
                raise ValueError(f"truncated row: {path}")
            count += 1
    if not count and not allow_empty:
        raise ValueError(f"empty result: {path}")
    return count


def nonempty(path):
    return path.is_file() and path.stat().st_size > 0


def check_is(sample, outdir, chroms, distances, deep=False):
    root = Path(outdir)
    problems = []
    merged = root / f"IS/{sample}/{sample}_IS.tsv"
    if not nonempty(merged):
        problems.append(str(merged))
    else:
        with merged.open() as handle:
            if handle.readline().rstrip("\r\n").split("\t") != ["chrom", "viewpoint", "IS_distance", "IS"] or not handle.readline():
                problems.append(f"invalid IS schema/empty: {merged}")
        if deep and not problems:
            seen = set()
            for chunk in pd.read_csv(merged, sep="\t", usecols=["chrom", "IS_distance"], chunksize=500000):
                seen.update(zip(chunk.chrom, chunk.IS_distance))
            if seen != {(c, d) for c in chroms for d in distances}:
                problems.append(f"IS chromosome/scale coverage: {merged}")
    for chrom in chroms:
        manifest = root / f"cworld_insulation/{sample}/{sample}__{chrom}.is_manifest.tsv"
        if not nonempty(manifest):
            problems.append(str(manifest)); continue
        try:
            rows = [line.split("\t") for line in manifest.read_text().splitlines()]
            if len(rows) != len(distances) or {int(row[0]) for row in rows} != set(distances):
                raise ValueError("scale coverage")
            for row in rows:
                path = Path(row[1])
                if not path.is_absolute():
                    path = manifest.parent / path
                if not nonempty(path):
                    problems.append(str(path))
        except (ValueError, IndexError) as error:
            problems.append(f"{manifest}: {error}")
    return problems


def check_prepare(sample, outdir, config, deep=False):
    root = Path(outdir)
    problems = []
    required = []
    for chrom in config["chroms"]:
        base = f"{sample}__{chrom}"
        required += [root / f"raw/{sample}/{base}.raw.cool", root / f"balanced/{sample}/{base}_iced.cool",
                     root / f"expected/{sample}/{base}_cooltools.tsv", root / f"expected/{sample}/{base}_expected.npz",
                     root / f"oe/{sample}/{base}_oe.npz"]
        for bins in config["window_analysis"]["window_bins"]:
            directory = root / f"window_scales/r{config['resolution']}/w{bins}/windows/{sample}"
            required += [directory / f"{base}_{suffix}" for suffix in ["gaps.tsv", "window_qc.tsv", "ln_oe.h5", "gap_filled.h5", "zscore.h5", "gaussian.h5"]]
    required += [root / f"tad_boundaries/{sample}.{suffix}" for suffix in ["multires.unified.boundaries.tsv", "boundary_jitter_offsets.tsv", "annotation_views.tsv", "tad_unevaluable.tsv"]]
    for path in required:
        if not nonempty(path):
            problems.append(str(path)); continue
        if deep:
            try:
                if path.suffix in {".h5", ".cool"}:
                    with h5py.File(path, "r") as handle:
                        if not list(handle):
                            raise ValueError("empty HDF5")
                elif path.suffix == ".npz":
                    with np.load(path) as handle:
                        if not handle.files:
                            raise ValueError("empty NPZ")
            except (OSError, ValueError) as error:
                problems.append(f"{path}: {error}")
    return problems


def audit_samples(manifest, outdir, stage, config, deep=False):
    samples = pd.read_csv(manifest, sep="\t", dtype=str).sample_id
    rows = []
    distances = config["meltron"]["cworld_is"]["is_distances_bp"]
    for sample in samples:
        stages = ["is", "prepare"] if stage == "inventory" else [stage]
        for item in stages:
            problems = check_is(sample, outdir, config["chroms"], distances, deep) if item == "is" else check_prepare(sample, outdir, config, deep)
            rows.append(dict(sample_id=sample, stage=item, status="missing" if problems else "ready",
                             reason="; ".join(problems[:6]), problem_count=len(problems)))
    return pd.DataFrame(rows)


def audit_comparisons(pairs_file, outdir, config):
    root = Path(outdir)
    pairs = (yaml.safe_load(Path(pairs_file).read_text()) or {}).get("comparisons", [])
    rows = []
    for pair in pairs:
        c = pair["name"]
        directory = root / f"multiscale/r{config['resolution']}/{c}/is_change"
        row = dict(comparison=c, sample_a=pair["sample_a"], sample_b=pair["sample_b"], status="ready", reason="", n_primary=0, n_preliminary=0, figures_status="missing")
        try:
            for tier, suffix in [("primary", ""), ("preliminary", "_preliminary")]:
                row[f"n_{tier}"] = validate_table(directory / f"{c}_is_change_loci{suffix}.boundary_annotated.tsv", ("chrom", "point_state", "position_state", "strength_state"))
            validate_table(root / f"tad_boundary_events/{c}.boundary_events.tsv", ("comparison", "position_state"))
            validate_table(root / f"tad_boundary_events/{c}.boundary_point_map.tsv", ("comparison",))
            report = directory / "locus_heatmaps/prune_report.tsv"
            if nonempty(report) and nonempty(directory / "figures/manifest.tsv"):
                from audit_locus_heatmaps import audit
                plots = directory / "locus_heatmaps"
                result = audit(plots / "batches.tsv", sorted(plots.glob("batch_*.manifest.tsv")), plots / "effective_config.json", plots)
                row["figures_status"] = "ready" if result["complete"] else "invalid"
        except (ValueError, OSError, KeyError) as error:
            row.update(status="invalid", reason=str(error))
        rows.append(row)
    return pd.DataFrame(rows)


def class_counts(frame, comparison, tier):
    rows = []
    for field in ("position_state", "strength_state", "is_consistency_state", "point_state"):
        if field in frame:
            for state, count in frame[field].fillna("unevaluable").value_counts().items():
                rows.append(dict(comparison=comparison, tier=tier, field=field, state=state, count=int(count)))
    return pd.DataFrame(rows, columns=["comparison", "tier", "field", "state", "count"])


def publish_summary(run, config, comparisons):
    root = Path(config["outdir"])
    run = Path(run)
    output = run / "summary"
    output.mkdir(exist_ok=True)
    write_stable(output / "comparison_summary.tsv", comparisons.to_csv(sep="\t", index=False))
    # Stream one comparison at a time: never concatenate every window or locus table.
    import os, tempfile
    fd, temp = tempfile.mkstemp(dir=output, prefix=".class-counts-")
    with os.fdopen(fd, "w") as handle:
        header = True
        for row in comparisons.itertuples():
            for tier, suffix in [("primary", ""), ("preliminary", "_preliminary")]:
                path = root / f"multiscale/r{config['resolution']}/{row.comparison}/is_change/{row.comparison}_is_change_loci{suffix}.boundary_annotated.tsv"
                frame = pd.read_csv(path, sep="\t")
                counts = class_counts(frame, row.comparison, tier)
                counts.to_csv(handle, sep="\t", index=False, header=header)
                header = False
    os.replace(temp, output / "boundary_class_counts.tsv")
    index = comparisons[["comparison", "sample_a", "sample_b", "figures_status"]].copy()
    index["batches"] = [str(root / f"multiscale/r{config['resolution']}/{c}/is_change/locus_heatmaps/batches.tsv") for c in index.comparison]
    write_stable(output / "figures_index.tsv", index.to_csv(sep="\t", index=False))
    write_stable(output / "final_report.md", f"# Cohort completion\n\nComparisons audited: {len(comparisons)}\n\nDirection: sample A to sample B. Primary and preliminary counts are separate.\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--stage", choices=["inventory", "is", "prepare", "compare", "final"], required=True)
    parser.add_argument("--deep", action="store_true")
    args = parser.parse_args()
    run = args.run_dir.resolve()
    config = yaml.safe_load((run / "config/base.yaml").read_text())
    if args.stage in {"inventory", "is", "prepare", "final"}:
        frame = audit_samples(run / "manifest.tsv", Path(config["outdir"]), "inventory" if args.stage == "final" else args.stage, config, args.deep)
        write_stable(run / f"status/samples-{args.stage}.tsv", frame.to_csv(sep="\t", index=False))
        print(frame.groupby(["stage", "status"]).size().to_string(), flush=True)
        if args.stage != "inventory" and not frame.status.eq("ready").all():
            return 1
    if args.stage in {"compare", "final"}:
        frame = audit_comparisons(run / "pairs/all.yaml", Path(config["outdir"]), config)
        write_stable(run / "status/comparisons.tsv", frame.to_csv(sep="\t", index=False))
        if not frame.status.eq("ready").all() or not frame.figures_status.eq("ready").all():
            return 1
        if args.stage == "final":
            publish_summary(run, config, frame)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
