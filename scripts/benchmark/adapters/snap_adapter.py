#!/usr/bin/env python3
"""SNAP-HiC-Diff calls from {comparison}_is_change_loci.tsv of caller v2 or caller v3 (EBMG-GLS).

The call set is the locked filter: primary tier, a summit (broad_shift has none), a direction
that can be evaluated, and a boundary (BS >= tau) in A or in B. Every such locus is kept
(drop_lowest_delta_is_percent = 0); the heatmap filter of the pipeline, which drops the weakest
loci, is not applied.

    table     SNAP-HiC-Diff                 SNAP-HiC-Diff_1D (ablation, psi = 1)
    v2        ranked by |delta_bs|          recorded as an error, v2 has no 1D score
    v3        ranked by locus_score         ranked by z_1d

Peaks are called before the 2D gate, so both v3 tracks hold the same loci and only the order differs.
delta_bs stays in the unified table for the sensitivity ranking.
"""
import json
from pathlib import Path
import sys
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd

import boundary_strength_state as strength
from ebmg_gls_caller import CALLER_V2, CALLER_V3, V3_COLUMNS
from knn_background import sha256
from benchmark import schema
from benchmark.adapters import base, is_tracks
from benchmark.adapters.cooltools_baselines import direction_settings
from benchmark.contract import REPO, load_contract
from benchmark.runner import ToolFailure

TOOL, ABLATION_TOOL = "SNAP-HiC-Diff", "SNAP-HiC-Diff_1D"
TRACKS = ("unified_20kb", "native_4kb")
REQUIRED = ["comparison", "region_id", "chrom", "summit", "is_change_type", "confidence_tier",
            *strength.BOUNDARY_STATE_COLUMNS]


def caller_of(loci):
    """The caller that wrote the table; only v3 has the score columns."""
    present = [name for name in V3_COLUMNS if name in loci.columns]
    if present and len(present) < len(V3_COLUMNS):
        raise ValueError(f"the table has only some columns of caller v3: {present}")
    return CALLER_V3 if present else CALLER_V2


def ranking_score(calls, column=None):
    """|delta_bs| of v2, locus_score of v3, or ``column``; v3 scores must obey locus_score = psi_m * z_1d."""
    if caller_of(calls) == CALLER_V2:
        if column:
            raise ValueError(f"a table of caller v2 has no 1D score ({column})")
        return calls["delta_bs"].astype(float).abs()
    score, z_1d, psi = (calls[name].astype(float) for name in ("locus_score", "z_1d", "psi_m"))
    if not (np.isfinite(z_1d) & (z_1d > 0)).all():
        raise ValueError("z_1d of a v3 call must be positive")
    if not ((psi > 0) & (psi <= 1)).all() or not np.allclose(score, psi * z_1d, rtol=1e-6, atol=1e-9):
        raise ValueError("locus_score must be psi_m * z_1d with 0 < psi_m <= 1")
    return calls[column or "locus_score"].astype(float)


def read_run_record(loci_path):
    """The .ebmg.json beside a v3 table: which null, which gate, and that the null is not the query."""
    path = Path(loci_path).with_suffix(".ebmg.json")
    if not path.is_file():
        raise ToolFailure("error", 1, f"caller v3 needs its run record {path.name} beside the loci table")
    record = json.loads(path.read_text())
    if record.get("caller_mode") != CALLER_V3:
        raise ToolFailure("error", 1, f"{path.name} is not a record of caller v3")
    if sha256(loci_path) not in record.get("outputs", {}).values():
        raise ToolFailure("error", 1, f"{path.name} describes another table")
    if record.get("tuning_check") != "pass":
        raise ToolFailure("error", 1, "the null was not checked against the query; run the caller with --samples")
    if "masked_bp" not in record:
        raise ToolFailure("error", 1, f"{path.name} does not list the masked bins; run the caller again")
    return record


def apply_mask(track, masked_bp):
    """Repeat the ICE mask of caller v3 on an insulation track, so that BS can be recomputed exactly."""
    track = {chrom: values.copy() for chrom, values in track.items()}
    for chrom, intervals in masked_bp.items():
        for start, end in intervals if chrom in track else ():
            track[chrom][start // is_tracks.RESOLUTION:end // is_tracks.RESOLUTION] = np.nan
    return track


def select(loci, tau, delta, score_column=None):
    """Benchmark calls and the number of loci each filter step removes.

    ``score_column`` replaces the ranking score and nothing else.
    """
    missing = set(REQUIRED) - set(loci.columns)
    if missing:
        raise ValueError(f"not an is_change_loci table of classifier v2, missing {sorted(missing)}")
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
        point_bp=bins + is_tracks.RESOLUTION // 2, score=ranking_score(calls, score_column),
        direction=[names[direction] for _, direction in states], change_class=calls["boundary_state"],
        called_default=True, native_unit="boundary_point", information_resolution=is_tracks.RESOLUTION,
    ), counts


def run(context, tool=TOOL):
    if load_contract()["operating_points"]["drop_lowest_delta_is_percent"] != 0:
        raise ValueError("the adapter implements drop_lowest_delta_is_percent = 0")
    paths = [context.parameters.get(name) for name in ("snap_loci", "snap_is_a", "snap_is_b")]
    if not all(paths):
        raise ToolFailure("error", 1, "no SNAP-HiC-Diff result was given (loci table and both insulation tables)")
    loci = pd.read_csv(paths[0], sep="\t", dtype={"chrom": str})
    outside = set(loci["chrom"]) - set(context.chroms)
    caller = caller_of(loci)
    if tool == ABLATION_TOOL and caller == CALLER_V2:
        raise ToolFailure("error", 1, "a table of caller v2 has no 1D score; the ablation needs caller v3")
    record = read_run_record(paths[0]) if caller == CALLER_V3 else {}
    if tool == TOOL and record and record["gate_mode"] != "ebmg":
        raise ToolFailure("error", 1, "the main track needs a table made with gate_mode ebmg")
    calls, counts = select(loci[loci["chrom"].isin(context.chroms)], *direction_settings(),
                           "z_1d" if tool == ABLATION_TOOL else None)
    tracks = [apply_mask(is_tracks.from_pipeline(path, context.chrom_sizes), record.get("masked_bp", {})) for path in paths[1:]]
    for call in calls.itertuples():
        own = [strength.boundary_strength(track[call.chrom], call.point_bp // is_tracks.RESOLUTION) for track in tracks]
        if not np.allclose(own, [call.bs_a, call.bs_b], atol=1e-6):
            raise ValueError(f"the insulation tables do not reproduce BS at {call.chrom}:{call.point_bp}; A and B may be swapped")
    units = is_tracks.evaluable_units(*tracks)
    ranking = "z_1d" if tool == ABLATION_TOOL else "abs(delta_bs)" if caller == CALLER_V2 else "locus_score"
    commit = context.parameters.get("snap_commit") or "commit not given"
    parameters = {"loci_table": str(paths[0]), "filter_counts": counts, "other_chromosomes": sorted(outside),
                  "drop_lowest_delta_is_percent": 0, "tau": direction_settings()[0], "commit": commit,
                  "repository": str(REPO), "caller_mode": caller,
                  "ranking_score": ranking}
    if record:
        psi = calls["psi_m"].astype(float)
        parameters["ebmg_gls"] = {
            **{name: record.get(name) for name in ("gate_mode", "null_params_sha256", "null_exclusion_units",
                                                   "null_warnings", "tuning_check", "warnings")},
            "psi_m_range": [float(psi.min()), float(psi.max())] if len(psi) else None}
    version = "v2" if caller == CALLER_V2 else caller
    return base.Result(f"{version} ({commit})", dict.fromkeys(TRACKS, calls), dict.fromkeys(TRACKS, units), None, parameters)


ABLATION = SimpleNamespace(TOOL=ABLATION_TOOL, TRACKS=TRACKS, run=lambda context: run(context, ABLATION_TOOL))


def add_arguments(parser):
    parser.add_argument("--snap-loci", help="{comparison}_is_change_loci.tsv")
    parser.add_argument("--snap-is-a", help="insulation table of A used for that run")
    parser.add_argument("--snap-is-b")
    parser.add_argument("--snap-commit", help="commit that produced the loci table")


def main():
    parser = base.parser(__doc__)
    add_arguments(parser)
    args = parser.parse_args()
    adapters = [sys.modules[__name__]]
    if args.snap_loci and Path(args.snap_loci).is_file():
        if set(V3_COLUMNS) & set(pd.read_csv(args.snap_loci, sep="\t", nrows=0).columns):
            adapters.append(ABLATION)               # mandatory beside every v3 result
    base.finish(base.context_from(
        args, snap_loci=args.snap_loci, snap_is_a=args.snap_is_a, snap_is_b=args.snap_is_b,
        snap_commit=args.snap_commit), *adapters)


if __name__ == "__main__":
    main()
