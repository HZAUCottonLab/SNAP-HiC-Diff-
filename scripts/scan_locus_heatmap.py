#!/usr/bin/env python3
"""Turn boundary-annotated loci into a deterministic list of plot batches."""

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

from locus_heatmap_common import (
    BATCH_COLUMNS, require_known_states,
    assign_batches,
    figure_paths,
    frame_locus_ids,
    require_annotated_columns,
    sort_loci,
    write_atomic,
)
from locus_heatmap_config import parse_locus_heatmap_settings


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--annotated", required=True, help="boundary-annotated primary loci TSV")
    parser.add_argument("--outdir", required=True, help="locus_heatmaps directory")
    parser.add_argument("--batches", required=True, help="output batches TSV")
    parser.add_argument("--config", required=True, help="merged effective configuration JSON")
    return parser.parse_args(argv)


def load_primary(path):
    frame = pd.read_csv(path, sep="\t")
    require_annotated_columns(frame, path)
    tiers = frame["confidence_tier"].astype("string").str.strip()
    primary = frame.loc[tiers == "primary"].copy()
    if primary.empty:
        return primary.reset_index(drop=True)
    primary["comparison"] = primary["comparison"].astype(str)
    primary["locus_id"] = frame_locus_ids(primary)
    if primary["locus_id"].duplicated().any():
        duplicated = sorted(primary.loc[primary["locus_id"].duplicated(), "locus_id"])
        raise ValueError("locus_id is not unique: " + ", ".join(duplicated))
    return primary.reset_index(drop=True)


def build_batches(primary, outdir, formats, loci_per_batch, *, single_example=False):
    """Group workflow plots by state. Explicit examples keep their original batch path."""
    if single_example and len(primary) != 1:
        raise ValueError("a single example requires exactly one primary locus")
    if not primary.empty:
        require_known_states(primary)
        if not single_example:
            # These states are counted in summaries but have no directional plot class.
            primary = primary.loc[~primary.point_state.isin(("not_at_boundary", "boundary_in_both"))]
    if primary.empty:
        return pd.DataFrame(columns=BATCH_COLUMNS)
    ordered = assign_batches(sort_loci(primary), loci_per_batch)
    outdir = Path(outdir)
    paths = [
        figure_paths(
            outdir / row.batch_id if single_example else outdir / row.point_state / row.batch_id,
            row.comparison,
            row.region_id,
            row.rank_within_region,
            formats,
        )
        for row in ordered.itertuples(index=False)
    ]
    ordered["png"] = [item.get("png", "") for item in paths]
    ordered["pdf"] = [item.get("pdf", "") for item in paths]
    return ordered.loc[:, list(BATCH_COLUMNS)]


def main(argv=None):
    args = parse_args(argv)
    config = json.loads(Path(args.config).read_text(encoding="utf-8"))
    settings = parse_locus_heatmap_settings(config, config["resolution"])
    primary = load_primary(args.annotated)
    batches = build_batches(primary, args.outdir, settings.formats, settings.loci_per_batch)
    write_atomic(batches, Path(args.batches), BATCH_COLUMNS)
    n_batches = batches["batch_id"].nunique() if not batches.empty else 0
    print(
        "batches={} loci={} per_batch={}".format(
            n_batches, len(batches), settings.loci_per_batch
        ),
        file=sys.stdout,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
