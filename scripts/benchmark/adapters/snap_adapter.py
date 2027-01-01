#!/usr/bin/env python3
"""SNAP-HiC-Diff calls from {comparison}_is_change_loci.tsv of caller v2, v3 (EBMG-GLS), v3.1 or v3.2.

The call set is the locked filter: primary tier, a summit (broad_shift has none), a direction
that can be evaluated, and a boundary (BS >= tau) in A or in B. Every such locus is kept
(drop_lowest_delta_is_percent = 0); the heatmap filter of the pipeline, which drops the weakest
loci, is not applied.

    table     SNAP-HiC-Diff                 SNAP-HiC-Diff_1D (ablation, psi = 1)
    v2        ranked by |delta_bs|          recorded as an error, v2 has no 1D score
    v3        ranked by locus_score         ranked by z_1d
    v3.1      ranked by locus_score = z_1d  recorded as an error, v3.1 has no psi to remove
    v3.2      as v3.1, in noise units of the query; a pair that the caller blocked is recorded as qc_blocked

v3.1 and v3.2 are the only ones whose called_default is not true for every row: their table keeps all candidates for
the rankings, and called_default marks those above the calibrated threshold. Their units are the 4 kb bins
that pass the gap mask; the wider domain of v3 is reported beside them.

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
from ebmg_gls_caller import CALLER_V2, CALLER_V3, V3_COLUMNS, ChromInput
import ebmg_v31_caller as v31
import ebmg_v32_caller as v32
import valid_fraction
from knn_background import sha256
from benchmark import schema
from benchmark.adapters import base, is_tracks
from benchmark.adapters.cooltools_baselines import direction_settings
from benchmark.contract import REPO, load_contract
from benchmark.runner import ToolFailure

TOOL, ABLATION_TOOL = "SNAP-HiC-Diff", "SNAP-HiC-Diff_1D"
TRACKS = ("unified_20kb", "native_4kb")
NAMES = {CALLER_V3: "v3", v31.CALLER_V31: "v3.1", v32.CALLER_V32: "v3.2"}
THRESHOLD_CALLERS = (v31.CALLER_V31, v32.CALLER_V32)       # gap mask, no psi, called_default by threshold
REQUIRED = ["comparison", "region_id", "chrom", "summit", "is_change_type", "confidence_tier",
            *strength.BOUNDARY_STATE_COLUMNS]


def caller_of(loci):
    """The caller that wrote the table; v2 has no score columns, v3.1 marks its default calls, v3.2 adds its tau."""
    own = set(v31.V31_COLUMNS) - set(V3_COLUMNS)
    if own & set(loci.columns):
        missing, foreign = set(v31.V31_COLUMNS) - set(loci.columns), (set(V3_COLUMNS) - set(v31.V31_COLUMNS)) & set(loci.columns)
        if missing or foreign:
            raise ValueError(f"not a table of caller v3.1: missing {sorted(missing)}, unexpected {sorted(foreign)}")
        return _with_tau(loci)
    present = [name for name in V3_COLUMNS if name in loci.columns]
    if present and len(present) < len(V3_COLUMNS):
        raise ValueError(f"the table has only some columns of caller v3: {present}")
    return CALLER_V3 if present else CALLER_V2


def _with_tau(loci):
    """v3.1 or v3.2 for a table with the columns of v3.1; the four factors of v3.2 are one value per table."""
    present = [name for name in v32.TAU_COLUMNS if name in loci.columns]
    if not present:
        return v31.CALLER_V31
    if len(present) < len(v32.TAU_COLUMNS):
        raise ValueError(f"the table has only some columns of caller v3.2: {present}")
    tau = loci[present].astype(float)
    if len(tau) and (tau.nunique(dropna=False).ne(1).any() or not tau.iloc[0].between(1, v32.MAX_TAU).all()):
        raise ValueError(f"every tau of caller v3.2 is one value from 1 to {v32.MAX_TAU} for the whole table")
    return v32.CALLER_V32


def ranking_score(calls, column=None):
    """|delta_bs| of v2, locus_score of v3, or ``column``; v3 scores must obey locus_score = psi_m * z_1d."""
    if caller_of(calls) == CALLER_V2:
        if column:
            raise ValueError(f"a table of caller v2 has no 1D score ({column})")
        return calls["delta_bs"].astype(float).abs()
    if caller_of(calls) in THRESHOLD_CALLERS:
        if column:
            raise ValueError(f"caller {NAMES[caller_of(calls)]} has no psi, so there is no second 1D score")
        score, z_1d = (calls[name].astype(float) for name in ("locus_score", "z_1d"))
        if not (np.isfinite(z_1d) & (z_1d > 0)).all() or not score.eq(z_1d).all():
            raise ValueError(f"locus_score of caller {NAMES[caller_of(calls)]} must equal a positive z_1d")
        return score
    score, z_1d, psi = (calls[name].astype(float) for name in ("locus_score", "z_1d", "psi_m"))
    if not (np.isfinite(z_1d) & (z_1d > 0)).all():
        raise ValueError("z_1d of a v3 call must be positive")
    if not ((psi > 0) & (psi <= 1)).all() or not np.allclose(score, psi * z_1d, rtol=1e-6, atol=1e-9):
        raise ValueError("locus_score must be psi_m * z_1d with 0 < psi_m <= 1")
    return calls[column or "locus_score"].astype(float)


def default_calls(calls):
    """Every call of v2 and v3; for v3.1 and v3.2 the calls above the calibrated threshold."""
    if caller_of(calls) not in THRESHOLD_CALLERS:
        return pd.Series(True, index=calls.index)
    flag = calls["called_default"].astype(str).str.lower().map({"true": True, "false": False})
    if flag.isna().any():
        raise ValueError("called_default is not boolean")
    flag = flag.astype(bool)
    if calls["call_threshold"].nunique(dropna=False) > 1 or not flag.eq(calls["z_1d"] > calls["call_threshold"]).all():
        raise ValueError("called_default must be z_1d > call_threshold, with one threshold for the table")
    return flag


def low_share_model(record):
    """The model of a v3.2 record that masked diamonds of low valid share; otherwise one that masks nothing."""
    own = record.get("valid_fraction")
    if not own:
        return v32.Model()
    if own.get("min_fraction") != valid_fraction.MIN_FRACTION:
        raise ToolFailure("error", 1, f"the record masks diamonds below {own.get('min_fraction')}, this code below {valid_fraction.MIN_FRACTION}")
    return v32.Model(shares=own["shares"])


def masked_chromosomes(tracks, masked_bp):
    """The two insulation tracks with the ICE mask of the run, as the caller held them."""
    chroms = {}
    for chrom, is_a in tracks[0].items():
        coverage = np.zeros(len(is_a))
        for start, end in masked_bp.get(chrom, ()):
            coverage[start // is_tracks.RESOLUTION:end // is_tracks.RESOLUTION] = np.nan
        chroms[chrom] = ChromInput(is_a, tracks[1][chrom], coverage)
    return chroms


def guarded_units(chroms, model):
    """4 kb bins that the guard of the caller keeps, recomputed from the masked insulation, and the counts of both domains."""
    guards = {name: v32.guard_of(chrom, model) for name, chrom in chroms.items()}
    table = v31.domain_table(guards)
    return table.loc[table["eligible"].eq(1), ["chrom", "start"]].reset_index(drop=True), v31.unit_counts(guards)


def read_run_record(loci_path, caller=CALLER_V3):
    """The .ebmg.json beside a table of v3, v3.1 or v3.2: which null, which gate, and that the null is not the query."""
    path = Path(loci_path).with_suffix(".ebmg.json")
    if not path.is_file():
        raise ToolFailure("error", 1, f"caller {NAMES[caller]} needs its run record {path.name} beside the loci table")
    record = json.loads(path.read_text())
    if record.get("caller_mode") != caller:
        raise ToolFailure("error", 1, f"{path.name} is not a record of caller {NAMES[caller]}")
    if sha256(loci_path) not in record.get("outputs", {}).values():
        raise ToolFailure("error", 1, f"{path.name} describes another table")
    if record.get("tuning_check") != "pass":
        raise ToolFailure("error", 1, "the null was not checked against the query; run the caller with --samples")
    if "masked_bp" not in record:
        raise ToolFailure("error", 1, f"{path.name} does not list the masked bins; run the caller again")
    return record


def refuse_blocked(loci_path):
    """A pair that caller v3.2 blocked has a run record and no table. It is a failed cell, never zero calls."""
    path = Path(loci_path).with_suffix(".ebmg.json")
    record = json.loads(path.read_text()) if path.is_file() else {}
    if record.get("status") == v32.BLOCKED:
        raise ToolFailure(v32.BLOCKED, v32.BLOCKED_EXIT, "; ".join(record.get("reasons") or ["no reason recorded"]))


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
        called_default=default_calls(calls), native_unit="boundary_point", information_resolution=is_tracks.RESOLUTION,
    ), counts


def run(context, tool=TOOL):
    if load_contract()["operating_points"]["drop_lowest_delta_is_percent"] != 0:
        raise ValueError("the adapter implements drop_lowest_delta_is_percent = 0")
    paths = [context.parameters.get(name) for name in ("snap_loci", "snap_is_a", "snap_is_b")]
    if not all(paths):
        raise ToolFailure("error", 1, "no SNAP-HiC-Diff result was given (loci table and both insulation tables)")
    refuse_blocked(paths[0])
    loci = pd.read_csv(paths[0], sep="\t", dtype={"chrom": str})
    outside = set(loci["chrom"]) - set(context.chroms)
    caller = caller_of(loci)
    if tool == ABLATION_TOOL and caller == CALLER_V2:
        raise ToolFailure("error", 1, "a table of caller v2 has no 1D score; the ablation needs caller v3")
    if tool == ABLATION_TOOL and caller in THRESHOLD_CALLERS:
        raise ToolFailure("error", 1, f"caller {NAMES[caller]} has no psi; the ablation needs caller v3")
    record = {} if caller == CALLER_V2 else read_run_record(paths[0], caller)
    if tool == TOOL and caller == CALLER_V3 and record["gate_mode"] != "ebmg":
        raise ToolFailure("error", 1, "the main track needs a table made with gate_mode ebmg")
    calls, counts = select(loci[loci["chrom"].isin(context.chroms)], *direction_settings(),
                           "z_1d" if tool == ABLATION_TOOL else None)
    tracks = [apply_mask(is_tracks.from_pipeline(path, context.chrom_sizes), record.get("masked_bp", {})) for path in paths[1:]]
    chroms, model = (masked_chromosomes(tracks, record["masked_bp"]), low_share_model(record)) if caller in THRESHOLD_CALLERS else (None, None)
    if chroms:
        sides = {name: v32.sides(chrom, model) for name, chrom in chroms.items()}
        tracks = [{name: own[number] for name, own in sides.items()} for number in (0, 1)]
    for call in calls.itertuples():
        own = [strength.boundary_strength(track[call.chrom], call.point_bp // is_tracks.RESOLUTION) for track in tracks]
        if not np.allclose(own, [call.bs_a, call.bs_b], atol=1e-6):
            raise ValueError(f"the insulation tables do not reproduce BS at {call.chrom}:{call.point_bp}; A and B may be swapped")
    units, domains = is_tracks.evaluable_units(*tracks), None
    if caller in THRESHOLD_CALLERS:
        units, domains = guarded_units(chroms, model)
        at = pd.MultiIndex.from_arrays([calls["chrom"], calls["point_bp"] // is_tracks.RESOLUTION * is_tracks.RESOLUTION])
        if not at.isin(pd.MultiIndex.from_frame(units)).all():
            raise ValueError(f"a call of caller {NAMES[caller]} lies in a bin that fails the gap mask")
    ranking = "z_1d" if tool == ABLATION_TOOL else "abs(delta_bs)" if caller == CALLER_V2 else "locus_score"
    commit = context.parameters.get("snap_commit") or "commit not given"
    parameters = {"loci_table": str(paths[0]), "filter_counts": counts, "other_chromosomes": sorted(outside),
                  "drop_lowest_delta_is_percent": 0, "tau": direction_settings()[0], "commit": commit,
                  "repository": str(REPO), "caller_mode": caller,
                  "ranking_score": ranking}
    if domains:
        parameters[caller] = {
            **{name: record.get(name) for name in ("caller_version", "null_params_sha256", "null_exclusion_units", "null_warnings",
                                                   "tuning_check", "guard", "alpha", "call_threshold", "location_source", "match",
                                                   "cross_protocol_waiver", "tuning_protocols", "target_protocol")},
            **({name: record.get(name) for name in ("variant", "calibration", "is_mask", "valid_fraction")} if caller == v32.CALLER_V32 else {}),
            "units": domains, "candidates": len(calls), "default_calls": int(calls["called_default"].sum())}
    elif record:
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
        if "psi_m" in pd.read_csv(args.snap_loci, sep="\t", nrows=0).columns:
            adapters.append(ABLATION)               # mandatory beside every v3 result
    base.finish(base.context_from(
        args, snap_loci=args.snap_loci, snap_is_a=args.snap_is_a, snap_is_b=args.snap_is_b,
        snap_commit=args.snap_commit), *adapters)


if __name__ == "__main__":
    main()
