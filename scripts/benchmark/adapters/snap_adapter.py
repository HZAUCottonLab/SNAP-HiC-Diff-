#!/usr/bin/env python3
"""SNAP-HiC-Diff v2 calls from {comparison}_is_change_loci.tsv.

The call set is the locked filter: primary tier, a summit (broad_shift has none), a direction
that can be evaluated, and a boundary (BS >= tau) in A or in B. Every such locus is kept and
ranked by |delta_bs| (drop_lowest_delta_is_percent = 0); the heatmap filter of the pipeline,
which drops the weakest loci, is not applied.
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd

import boundary_strength_state as strength
from benchmark import schema
from benchmark.adapters import base, is_tracks
from benchmark.adapters.cooltools_baselines import direction_settings
from benchmark.contract import REPO, load_contract
from benchmark.runner import ToolFailure

TOOL = "SNAP-HiC-Diff"
TRACKS = ("unified_20kb", "native_4kb")
REQUIRED = ["comparison", "region_id", "chrom", "summit", "is_change_type", "confidence_tier",
            *strength.BOUNDARY_STATE_COLUMNS]


def select(loci, tau, delta):
    """Benchmark calls and the number of loci each filter step removes."""
    missing = set(REQUIRED) - set(loci.columns)
    if missing:
        raise ValueError(f"not a v2 is_change_loci table, missing {sorted(missing)}")
    if loci["comparison"].nunique() > 1:
        raise ValueError("the table mixes comparisons")
    evaluable = loci["direction_evaluable"].astype(str).str.lower().map({"true": True, "false": False})
    if evaluable.isna().any():
        raise ValueError("direction_evaluable is not boolean")
    primary = loci["confidence_tier"].eq("primary")
    summit = loci["is_change_type"].ne("broad_shift")
    evaluable = evaluable.astype(bool)
    boundary = (loci["bs_a"] >= tau) | (loci["bs_b"] >= tau)
    calls = loci[primary & summit & evaluable & boundary].copy()
    counts = {"loci": len(loci), "not_primary": int((~primary).sum()), "broad_shift": int((primary & ~summit).sum()),
              "not_evaluable": int((primary & summit & ~evaluable).sum()),
              "not_at_boundary": int((primary & summit & evaluable & ~boundary).sum()), "calls": len(calls)}
    states = [strength.classify_state(a, b, True, tau, delta) for a, b in zip(calls["bs_a"], calls["bs_b"])]
    if [state for state, _ in states] != calls["boundary_state"].tolist():
        raise ValueError("boundary_state disagrees with bs_a and bs_b; the table is not from classifier v2")
    names = {"stronger_in_B": schema.STRENGTHENED, "weaker_in_B": schema.WEAKENED, "": schema.UNRESOLVED}
    bins = calls["summit"].astype("int64") // is_tracks.RESOLUTION * is_tracks.RESOLUTION
    return calls.assign(
        point_bp=bins + is_tracks.RESOLUTION // 2, score=calls["delta_bs"].astype(float).abs(),
        direction=[names[direction] for _, direction in states], change_class=calls["boundary_state"],
        called_default=True, native_unit="boundary_point", information_resolution=is_tracks.RESOLUTION,
    ), counts


def run(context):
    if load_contract()["operating_points"]["drop_lowest_delta_is_percent"] != 0:
        raise ValueError("the adapter implements drop_lowest_delta_is_percent = 0")
    paths = [context.parameters.get(name) for name in ("snap_loci", "snap_is_a", "snap_is_b")]
    if not all(paths):
        raise ToolFailure("error", 1, "no SNAP-HiC-Diff result was given (loci table and both insulation tables)")
    loci = pd.read_csv(paths[0], sep="\t", dtype={"chrom": str})
    outside = set(loci["chrom"]) - set(context.chroms)
    calls, counts = select(loci[loci["chrom"].isin(context.chroms)], *direction_settings())
    tracks = [is_tracks.from_pipeline(path, context.chrom_sizes) for path in paths[1:]]
    for call in calls.itertuples():
        own = [strength.boundary_strength(track[call.chrom], call.point_bp // is_tracks.RESOLUTION) for track in tracks]
        if not np.allclose(own, [call.bs_a, call.bs_b], atol=1e-6):
            raise ValueError(f"the insulation tables do not reproduce BS at {call.chrom}:{call.point_bp}; A and B may be swapped")
    units = is_tracks.evaluable_units(*tracks)
    commit = context.parameters.get("snap_commit") or "commit not given"
    parameters = {"loci_table": str(paths[0]), "filter_counts": counts, "other_chromosomes": sorted(outside),
                  "drop_lowest_delta_is_percent": 0, "tau": direction_settings()[0], "commit": commit,
                  "repository": str(REPO)}
    return base.Result(f"v2 ({commit})", dict.fromkeys(TRACKS, calls), dict.fromkeys(TRACKS, units), None, parameters)


def add_arguments(parser):
    parser.add_argument("--snap-loci", help="{comparison}_is_change_loci.tsv")
    parser.add_argument("--snap-is-a", help="insulation table of A used for that run")
    parser.add_argument("--snap-is-b")
    parser.add_argument("--snap-commit", help="commit that produced the loci table")


def main():
    parser = base.parser(__doc__)
    add_arguments(parser)
    args = parser.parse_args()
    base.finish(base.context_from(
        args, snap_loci=args.snap_loci, snap_is_a=args.snap_is_a, snap_is_b=args.snap_is_b,
        snap_commit=args.snap_commit), sys.modules[__name__])


if __name__ == "__main__":
    main()
