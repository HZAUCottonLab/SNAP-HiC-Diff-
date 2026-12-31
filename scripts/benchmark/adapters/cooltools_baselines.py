#!/usr/bin/env python3
"""cooltools baselines: delta IS (native 20 kb and 4 kb) and the 10-scale delta BS ablation.

- cooltools_delta_IS          native 20 kb calls (unified) and native 4 kb calls (native_4kb)
- cooltools_delta_IS_4kb      the 4 kb calls projected to the unified grid. It has its own name,
                              because two resolutions of one tool would share one unique_key.
- cooltools_delta_BS          candidates of cooltools at 4 kb, scored by |delta_bs| with the
                              formula of scripts/boundary_strength_state.py

``cooltools insulation`` runs with its default threshold of 0, so every local minimum is a
boundary. These tools have no significance threshold: every ranked call is a default call.
"""
from pathlib import Path
import sys
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd

import boundary_strength_state as strength
from benchmark import schema
from benchmark.adapters import base, is_tracks
from benchmark.contract import load_contract

DIRECTION = {"stronger_in_B": schema.STRENGTHENED, "weaker_in_B": schema.WEAKENED, "": schema.UNRESOLVED}


def direction_settings():
    rule = load_contract()["direction_rule"]
    return rule["tau"]["value"], rule["delta_threshold"]["value"]


def candidates(context, resolution):
    """Union of A and B boundaries with the insulation change at each bin."""
    window = load_contract()["tools"]["cooltools_delta_IS"]["window_bp"]
    score, flag = f"log2_insulation_score_{window}", f"is_boundary_{window}"
    a, b = (base.insulation(context, label, resolution, [window]) for label in base.SAMPLES)
    table = pd.DataFrame({"chrom": a["chrom"], "start": a["start"], "delta_is": b[score] - a[score],
                          "in_a": a[flag].astype(bool), "in_b": b[flag].astype(bool)})
    units = table.loc[np.isfinite(table["delta_is"]), ["chrom", "start"]]
    return table[table["in_a"] | table["in_b"]].reset_index(drop=True), units


def delta_is_calls(context, resolution):
    table, units = candidates(context, resolution)
    table = table[np.isfinite(table["delta_is"])]
    direction = base.sign_direction(table["delta_is"])
    calls = table.assign(point_bp=table["start"] + resolution // 2, score=table["delta_is"].abs(),
                         direction=direction, change_class=base.change_class(direction, table["in_a"], table["in_b"]),
                         called_default=True, native_unit="boundary_point", information_resolution=resolution)
    return calls.drop(columns="start"), units


def delta_bs_calls(table, track_a, track_b, tau, delta):
    """The locked call filter: evaluable, and a boundary (BS >= tau) in at least one sample."""
    rows = []
    for row in table.itertuples():
        state = strength.summit_state(track_a[row.chrom], track_b[row.chrom], row.start // is_tracks.RESOLUTION, tau, delta)
        if state["direction_evaluable"] and state["boundary_state"] != strength.NONE:
            rows.append({"chrom": row.chrom, "point_bp": row.start + is_tracks.RESOLUTION // 2,
                         "score": abs(state["delta_bs"]), "direction": DIRECTION[state["insulation_direction"]],
                         "change_class": state["boundary_state"], "bs_a": state["bs_a"], "bs_b": state["bs_b"],
                         "delta_bs": state["delta_bs"]})
    columns = ["chrom", "point_bp", "score", "direction", "change_class", "bs_a", "bs_b", "delta_bs"]
    return pd.DataFrame(rows, columns=columns).assign(called_default=True, native_unit="boundary_point",
                                                      information_resolution=is_tracks.RESOLUTION)


def run_delta_is(context):
    unified, native = delta_is_calls(context, 20000), delta_is_calls(context, 4000)
    return base.Result(base.package_version("cooltools"), {"unified_20kb": unified[0], "native_4kb": native[0]},
                       {"unified_20kb": unified[1], "native_4kb": native[1]}, None,
                       {"window_bp": 100000, "threshold": 0, "resolutions": {"unified_20kb": 20000, "native_4kb": 4000}})


def run_delta_is_4kb(context):
    calls, units = delta_is_calls(context, 4000)
    return base.Result(base.package_version("cooltools"), {"unified_20kb": calls}, {"unified_20kb": units}, None,
                       {"window_bp": 100000, "threshold": 0, "resolutions": {"unified_20kb": 4000}})


def run_delta_bs(context):
    paths = [context.parameters.get(name) for name in ("snap_is_a", "snap_is_b")]
    if any(paths) and not all(paths):
        raise ValueError("delta BS needs the insulation table of both samples or of none")
    if all(paths):
        tracks = [is_tracks.from_pipeline(path, context.chrom_sizes) for path in paths]
        source = "SNAP-HiC-Diff insulation tables (primary definition)"
    else:
        tracks = [is_tracks.from_cooltools(context, label) for label in base.SAMPLES]
        source = "cooltools insulation at the same ten distances (sensitivity definition)"
    tau, delta = direction_settings()
    calls = delta_bs_calls(candidates(context, 4000)[0], *tracks, tau, delta)
    units = is_tracks.evaluable_units(*tracks)
    return base.Result(base.package_version("cooltools"), dict.fromkeys(schema.TRACK_BP, calls),
                       dict.fromkeys(schema.TRACK_BP, units), None,
                       {"window_bp": 100000, "threshold": 0, "tau": tau, "delta_threshold": delta,
                        "distances_bp": is_tracks.distances(), "is_track_source": source})


BOTH_TRACKS = tuple(schema.TRACK_BP)
DELTA_IS = SimpleNamespace(TOOL="cooltools_delta_IS", TRACKS=BOTH_TRACKS, run=run_delta_is)
DELTA_IS_4KB = SimpleNamespace(TOOL="cooltools_delta_IS_4kb", TRACKS=("unified_20kb",), run=run_delta_is_4kb)
DELTA_BS = SimpleNamespace(TOOL="cooltools_delta_BS", TRACKS=BOTH_TRACKS, run=run_delta_bs)
ADAPTERS = {adapter.TOOL: adapter for adapter in (DELTA_IS, DELTA_IS_4KB, DELTA_BS)}


def main():
    parser = base.parser(__doc__)
    parser.add_argument("--baseline", nargs="+", default=list(ADAPTERS), choices=list(ADAPTERS))
    parser.add_argument("--snap-is-a", help="SNAP-HiC-Diff insulation table of A, for delta BS")
    parser.add_argument("--snap-is-b")
    args = parser.parse_args()
    base.finish(base.context_from(args, snap_is_a=args.snap_is_a, snap_is_b=args.snap_is_b),
                *(ADAPTERS[name] for name in args.baseline))


if __name__ == "__main__":
    main()
