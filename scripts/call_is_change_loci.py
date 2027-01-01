#!/usr/bin/env python3
"""Call multiscale IS-change loci.

is_change.caller_mode selects the caller:
  v2_region_percentile  (default) percentiles within each candidate region
  v3_ebmg_gls           whole-chromosome peaks in units of an external null, see ebmg_gls_caller.py
  v3_1_1d               v3 without psi, with a gap mask and a calibrated default call, see ebmg_v31_caller.py;
                        available through --caller-mode only
  v3_2_adaptive         v3.1 in noise units of the pair itself, on IS with one bin mask for both samples, see
                        ebmg_v32_caller.py and pair_masked_is.py; exit code 4 = qc_blocked, no table written
"""

import argparse
import json
import os
from pathlib import Path
import sys
import tempfile

import cooler
import numpy as np
import pandas as pd
import yaml

from boundary_strength_state import (
    BOUNDARY_STATE_COLUMNS,
    BoundaryStrengthSettings,
    blank_state,
    parse_boundary_strength,
    summit_state,
)
from cworld_is_config import parse_cworld_is_settings
import ebmg_gls_caller as ebmg
import ebmg_v31_caller as v31
import ebmg_v32_caller as v32
import valid_fraction
from is_change_config import parse_is_change_settings
from is_change_detection import (
    build_consensus_track,
    classify_scale_events,
    cluster_multiscale_events,
    local_consensus_extrema,
    refine_point_clusters,
    recover_residual_events,
    residual_extrema,
    score_scale,
)
import pair_masked_is as masked_is


THRESHOLD_CALLERS = (v31.CALLER_V31, v32.CALLER_V32)       # gap mask, no psi, default call by a calibrated threshold


REFINEMENT_COLUMNS = [
    "discovery_mode", "original_summit", "refinement_status",
    "refinement_direction", "refinement_support_scale_bands",
    "insulation_direction",
]
PRIMARY_COLUMNS = [
    "comparison", "region_id", "chrom", "event_start", "event_end", "summit",
    "is_change_type", "confidence_tier", "support_scale_bands", "support_scales",
    "max_amplitude_percentile", "max_transition_percentile", "max_pulse_percentile",
    "broad_shift_length_bp", "mask_status", "coverage_state_summary", "rank_within_region",
] + REFINEMENT_COLUMNS + list(BOUNDARY_STATE_COLUMNS)
MASK_COLUMNS = ["chrom", "start", "end", "reason", "scale_bp"]
TRACK_VALUE_COLUMNS = ["start", "IS"]


def index_is_track(track):
    return {
        (chrom, int(scale)): group[TRACK_VALUE_COLUMNS].copy().reset_index(drop=True)
        for (chrom, scale), group in track.groupby(
            ["chrom", "IS_distance"], sort=False, observed=True
        )
    }


def track_values(track_index, chrom, scale):
    return track_index.get(
        (chrom, scale), pd.DataFrame(columns=TRACK_VALUE_COLUMNS)
    )


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate-regions", required=True)
    parser.add_argument("--is-a", required=True)
    parser.add_argument("--is-b", required=True)
    parser.add_argument("--cool-a", required=True, nargs="+")
    parser.add_argument("--cool-b", required=True, nargs="+")
    parser.add_argument("--config", required=True)
    parser.add_argument("--out-primary", required=True)
    parser.add_argument("--out-preliminary", required=True)
    parser.add_argument("--out-masked", required=True)
    parser.add_argument("--log", required=True)
    parser.add_argument(
        "--allow-terminal-end-mismatch",
        action="store_true",
        help=(
            "Use the production terminal-end exception for candidate grids. "
            "The strict chromosome-length check is the default."
        ),
    )
    v3 = parser.add_argument_group(f"options of {ebmg.CALLER_V3}, {v31.CALLER_V31} and {v32.CALLER_V32}")
    v3.add_argument("--caller-mode", choices=(*ebmg.CALLER_MODES, *THRESHOLD_CALLERS), help="default: is_change.caller_mode, else v2")
    v3.add_argument("--null-params-json", help="output of fit-null of the same caller")
    v3.add_argument("--meltron-tables", nargs="+", help="*_meltron_merged.tsv of all window scales")
    v3.add_argument("--gate-mode", choices=ebmg.GATE_MODES, help="1d_only sets psi = 1 (ablation)")
    v3.add_argument("--samples", nargs="+", help="sample ids of the query, to check them against the null pairs")
    v3.add_argument("--sample-units", help="exclusion map, needed with --samples")
    v3.add_argument("--out-20kb", help="calls per 20 kb bin and direction, input of locus_fdr.py")
    v3.add_argument("--out-evaluable-20kb", help="evaluable 20 kb bins, input of locus_fdr.py")
    v3.add_argument("--is-pair", help=f"pair name in the .mask.json of both insulation tables, {v32.CALLER_V32} only (needed there)")
    v3.add_argument("--target-cis", type=int, help=f"D* of both samples, {' and '.join(THRESHOLD_CALLERS)} only")
    return parser.parse_args()


def log(message, path):
    print(message)
    log_path = Path(path)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a") as handle:
        handle.write(f"{message}\n")


def _integer_column(frame, column, label):
    values = pd.to_numeric(frame[column], errors="raise")
    if not np.isfinite(values).all() or not np.equal(values, np.floor(values)).all():
        raise ValueError(f"{label} {column} must contain finite integers")
    return values.astype(int)


def read_chrom_sizes(paths):
    """Read chromosome lengths from metadata, without reading contact matrices."""
    sizes = {}
    for path in paths:
        for chrom, length in cooler.Cooler(str(path)).chromsizes.items():
            if chrom in sizes and sizes[chrom] != int(length):
                raise ValueError(f"cooler chromosome lengths disagree: {chrom}")
            sizes[chrom] = int(length)
    return sizes


def read_chrom_ends(paths):
    """Return the shortest observed chromosome end for explicit legacy mode."""
    ends = {}
    for path in paths:
        for chrom, length in cooler.Cooler(str(path)).chromsizes.items():
            length = int(length)
            ends[chrom] = min(ends[chrom], length) if chrom in ends else length
    return ends


def read_regions(path, resolution_bp, chrom_sizes=None, terminal_ends=None):
    regions = pd.read_csv(path, sep="\t")
    required = {"region_id", "chrom", "region_start", "region_end"}
    missing = required.difference(regions.columns)
    if missing:
        raise ValueError(f"candidate regions missing columns: {', '.join(sorted(missing))}")
    regions = regions[["region_id", "chrom", "region_start", "region_end"]].copy()
    regions["region_start"] = _integer_column(regions, "region_start", "candidate regions")
    regions["region_end"] = _integer_column(regions, "region_end", "candidate regions")
    if regions["region_id"].duplicated().any():
        raise ValueError("candidate region_id values must be unique")
    if (regions["region_start"] < 0).any() or (regions["region_end"] <= regions["region_start"]).any():
        raise ValueError("candidate regions must have non-negative, non-empty intervals")
    terminal = pd.Series(False, index=regions.index)
    if chrom_sizes is not None:
        lengths = regions["chrom"].map(chrom_sizes)
        if lengths.isna().any() or (regions["region_end"] > lengths).any():
            raise ValueError("candidate regions must lie within known chromosome lengths")
        terminal = regions["region_end"].eq(lengths)
    elif terminal_ends is not None:
        lengths = regions["chrom"].map(terminal_ends)
        if lengths.isna().any() or (regions["region_end"] > lengths).any():
            raise ValueError("candidate regions must lie within the shortest chromosome lengths")
        terminal = regions["region_end"].eq(lengths)
    if ((regions["region_start"] % resolution_bp != 0)
            | ((regions["region_end"] % resolution_bp != 0) & ~terminal)).any():
        raise ValueError(f"candidate regions must align to bin size {resolution_bp}")
    return regions.sort_values(["chrom", "region_start", "region_end"], kind="stable")


def read_is_track(path, settings):
    track = pd.read_csv(path, sep="\t")
    required = {"chrom", "viewpoint", "IS_distance", "IS"}
    missing = required.difference(track.columns)
    if missing:
        raise ValueError(f"IS track {path} missing columns: {', '.join(sorted(missing))}")
    track = track[["chrom", "viewpoint", "IS_distance", "IS"]].copy()
    track["start"] = _integer_column(track, "viewpoint", f"IS track {path}")
    track["IS_distance"] = _integer_column(track, "IS_distance", f"IS track {path}")
    if (track["start"] < 0).any() or (track["start"] % settings.resolution_bp != 0).any():
        raise ValueError(f"IS track {path} viewpoints must align to bin size {settings.resolution_bp}")
    unknown = set(track["IS_distance"]).difference(settings.scales_bp)
    if unknown:
        raise ValueError(f"IS track {path} has unconfigured scales: {', '.join(map(str, sorted(unknown)))}")
    missing_scales = set(settings.scales_bp).difference(track["IS_distance"])
    if missing_scales:
        raise ValueError(f"IS track {path} missing configured scales: {', '.join(map(str, sorted(missing_scales)))}")
    if track.duplicated(["chrom", "start", "IS_distance"]).any():
        raise ValueError(f"IS track {path} has duplicate chrom/viewpoint/scale rows")
    track["IS"] = pd.to_numeric(track["IS"], errors="coerce")
    return track[["chrom", "start", "IS_distance", "IS"]]


def read_balanced_bins(paths, resolution_bp):
    combined = []
    for path in paths:
        bins = cooler.Cooler(str(path)).bins()[:]
        required = {"chrom", "start", "end", "weight"}
        missing = required.difference(bins.columns)
        if missing:
            raise ValueError(f"cooler {path} missing bins columns: {', '.join(sorted(missing))}")
        bins = bins[["chrom", "start", "end", "weight"]].copy()
        bins["start"] = _integer_column(bins, "start", f"cooler {path}")
        bins["end"] = _integer_column(bins, "end", f"cooler {path}")
        widths = bins["end"] - bins["start"]
        terminal_ends = bins.groupby("chrom", observed=True)["end"].transform("max")
        terminal_partial = (widths > 0) & (widths < resolution_bp) & (bins["end"] == terminal_ends)
        valid_widths = (widths == resolution_bp) | terminal_partial
        if not valid_widths.all() or (bins["start"] % resolution_bp != 0).any():
            raise ValueError(f"cooler {path} bins must be {resolution_bp} bp or terminal partial bins")
        if bins.duplicated(["chrom", "start"]).any():
            raise ValueError(f"cooler {path} has duplicate bins")
        combined.append(bins[["chrom", "start"]].assign(available=np.isfinite(bins["weight"])))
    if not combined:
        raise ValueError("at least one cooler is required")
    combined = pd.concat(combined, ignore_index=True)
    if combined.duplicated(["chrom", "start"]).any():
        raise ValueError("cooler inputs have duplicate chrom/start bins")
    return combined.sort_values(["chrom", "start"], kind="stable").reset_index(drop=True)


def context_frame(chrom, core_start, core_end, settings, track_a, track_b, bins_a, bins_b):
    start = max(0, ((core_start - settings.context_bp) // settings.resolution_bp) * settings.resolution_bp)
    end = ((core_end + settings.context_bp + settings.resolution_bp - 1) // settings.resolution_bp) * settings.resolution_bp
    grid = pd.DataFrame({"chrom": chrom, "start": np.arange(start, end, settings.resolution_bp)})
    base = grid.merge(bins_a.rename(columns={"available": "balanced_a"}), on=["chrom", "start"], how="left")
    base = base.merge(bins_b.rename(columns={"available": "balanced_b"}), on=["chrom", "start"], how="left")
    base[["balanced_a", "balanced_b"]] = base[["balanced_a", "balanced_b"]].fillna(False).astype(bool)
    return base


def _event_rows_for_region(region, settings, track_a, track_b, bins_a, bins_b):
    chrom, core_start, core_end = region[["chrom", "region_start", "region_end"]]
    base = context_frame(chrom, core_start, core_end, settings, track_a, track_b, bins_a, bins_b)
    events, masks, core_score_tracks = [], [], {}
    for scale in settings.scales_bp:
        frame = base.copy()
        for track_index, column in ((track_a, "is_a"), (track_b, "is_b")):
            values = track_values(track_index, chrom, scale)
            frame = frame.merge(
                values.rename(columns={"IS": column}), on="start", how="left"
            )
        frame["is_a"] = frame["is_a"].astype(float)
        frame["is_b"] = frame["is_b"].astype(float)
        scored = score_scale(chrom, frame["start"], frame["is_a"], frame["is_b"], frame["balanced_a"], frame["balanced_b"], scale, settings)
        core = frame[frame["start"].between(core_start, core_end, inclusive="left")].reset_index(drop=True)
        core_scores = scored[scored["coordinate"].between(core_start, core_end, inclusive="left")].reset_index(drop=True)
        core_score_tracks[scale] = core_scores
        for index, row in core.iterrows():
            reasons = []
            if not row["balanced_a"] and not row["balanced_b"]:
                reasons.append("BOTH_EMPTY")
            elif not row["balanced_a"]:
                reasons.append("A_EMPTY")
            elif not row["balanced_b"]:
                reasons.append("B_EMPTY")
            if not np.isfinite(row["is_a"]):
                reasons.append("IS_NA_A")
            if not np.isfinite(row["is_b"]):
                reasons.append("IS_NA_B")
            score = core_scores.iloc[index]
            if not reasons and (not score["transition_evaluable"] or not score["pulse_evaluable"]):
                reasons.append("FLANK_COVERAGE")
            masks.extend(
                (chrom, int(row["start"]), min(int(row["start"] + settings.resolution_bp), int(core_end)), reason, int(scale))
                for reason in reasons
            )
        scale_events = classify_scale_events(scored, settings)
        points = scale_events[scale_events["event_type"] != "broad_shift"]
        points = points[points["summit"].between(core_start, core_end, inclusive="left")]
        broad = scale_events[scale_events["event_type"] == "broad_shift"].copy()
        broad = broad[(broad["event_end"] > core_start) & (broad["event_start"] < core_end)]
        broad["event_start"] = broad["event_start"].clip(lower=core_start)
        broad["event_end"] = broad["event_end"].clip(upper=core_end)
        events.append(pd.concat((points, broad), ignore_index=True))
    events = pd.concat(events, ignore_index=True) if events else pd.DataFrame()
    clusters = cluster_multiscale_events(events, settings)
    return clusters, masks, core_score_tracks


def _coverage_summary(region, mask_rows):
    reasons = sorted({row[3] for row in mask_rows})
    return "clean" if not reasons else ",".join(reasons)


def chromosome_is(track_index, chrom, settings, n_bins):
    """Whole-chromosome (n_bins, n_scales) IS array; absent and non-finite values are NaN."""
    values = np.full((n_bins, len(settings.scales_bp)), np.nan)
    for column, scale in enumerate(settings.scales_bp):
        track = track_values(track_index, chrom, scale)
        index = track["start"].to_numpy(dtype=int) // settings.resolution_bp
        if (index >= n_bins).any():
            raise ValueError(f"IS track of {chrom} extends past the chromosome")
        score = track["IS"].to_numpy(dtype=float)
        values[index, column] = np.where(np.isfinite(score), score, np.nan)
    return values


def output_rows(
    regions,
    settings,
    track_a,
    track_b,
    bins_a,
    bins_b,
    comparison,
    allow_terminal_end_mismatch=False,
    boundary=BoundaryStrengthSettings(),
):
    primary, preliminary, masks, analyses = [], [], [], []
    for _, region in regions.iterrows():
        clusters, region_masks, core_score_tracks = _event_rows_for_region(
            region, settings, track_a, track_b, bins_a, bins_b
        )
        masks.extend(region_masks)
        analyses.append((region, clusters, region_masks, core_score_tracks))

    residuals_by_region, score_tracks_by_region, refined_analyses = {}, {}, []
    for region, clusters, region_masks, core_score_tracks in analyses:
        region_id = region["region_id"]
        initial_summits = set(
            clusters.loc[
                clusters["event_type"].ne("broad_shift"), "summit"
            ].dropna().astype(int)
        )
        if core_score_tracks:
            consensus = build_consensus_track(core_score_tracks, settings)
            extrema = local_consensus_extrema(consensus, settings)
            clusters = refine_point_clusters(
                clusters, consensus, extrema, core_score_tracks, settings
            )
            final_summits = set(
                clusters.loc[
                    clusters["event_type"].ne("broad_shift"), "summit"
                ].dropna().astype(int)
            )
            residuals_by_region[region_id] = residual_extrema(
                consensus, initial_summits | final_summits, settings
            )
            score_tracks_by_region[region_id] = core_score_tracks
        else:
            clusters = clusters.copy()
            broad = clusters["event_type"].eq("broad_shift")
            clusters["discovery_mode"] = "original"
            clusters["original_summit"] = clusters["summit"].where(~broad, np.nan)
            clusters["refinement_status"] = "unchanged"
            clusters["refinement_direction"] = np.nan
            clusters["refinement_support_scale_bands"] = ""
            residuals_by_region[region_id] = pd.DataFrame()
        refined_analyses.append((region, clusters, region_masks))

    whole_chromosomes = {}

    def boundary_columns(cluster):
        """Flanks come from the whole chromosome, never from the clipped candidate region."""
        if cluster["event_type"] == "broad_shift" or pd.isna(cluster["summit"]):
            return blank_state()
        chrom = cluster["chrom"]
        if chrom not in whole_chromosomes:
            n_bins = 1 + max(
                int(bins.loc[bins["chrom"].eq(chrom), "start"].max()) for bins in (bins_a, bins_b)
            ) // settings.resolution_bp
            whole_chromosomes[chrom] = [
                chromosome_is(track, chrom, settings, n_bins) for track in (track_a, track_b)
            ]
        return summit_state(*whole_chromosomes[chrom], int(cluster["summit"]) // settings.resolution_bp,
                            boundary.tau, boundary.delta)

    recovered_by_region = recover_residual_events(
        residuals_by_region, score_tracks_by_region, settings
    )
    for region, clusters, region_masks in refined_analyses:
        recovered = recovered_by_region[region["region_id"]]
        if not recovered.empty:
            clusters = pd.concat((clusters, recovered), ignore_index=True)
        summary = _coverage_summary(region, region_masks)
        for _, cluster in clusters.iterrows():
            event_end = int(cluster["event_end"])
            if not allow_terminal_end_mismatch:
                event_end = min(event_end, int(region["region_end"]))
            row = {
                "comparison": comparison, "region_id": region["region_id"], "chrom": cluster["chrom"],
                "event_start": int(cluster["event_start"]), "event_end": event_end,
                "summit": cluster["summit"], "is_change_type": cluster["event_type"],
                "confidence_tier": cluster["confidence_tier"], "support_scale_bands": cluster["support_scale_bands"],
                "support_scales": cluster["support_scales"],
                "max_amplitude_percentile": cluster["max_amplitude_percentile"],
                "max_transition_percentile": cluster["max_transition_percentile"],
                "max_pulse_percentile": cluster["max_pulse_percentile"],
                "broad_shift_length_bp": int(event_end - cluster["event_start"]) if cluster["event_type"] == "broad_shift" else 0,
                "mask_status": "clean", "coverage_state_summary": summary, "rank_within_region": 0,
                "discovery_mode": cluster["discovery_mode"], "original_summit": cluster["original_summit"],
                "refinement_status": cluster["refinement_status"],
                "refinement_direction": cluster["refinement_direction"],
                "refinement_support_scale_bands": cluster["refinement_support_scale_bands"],
                **boundary_columns(cluster),
            }
            (primary if row["confidence_tier"] == "primary" else preliminary).append(row)
    def finish(rows):
        frame = pd.DataFrame(rows, columns=PRIMARY_COLUMNS)
        frame["_support_band_count"] = frame["support_scale_bands"].fillna("").map(
            lambda bands: len(set(filter(None, str(bands).split(","))))
        )
        frame = frame.sort_values(
            [
                "region_id", "_support_band_count", "max_transition_percentile",
                "max_pulse_percentile", "max_amplitude_percentile", "chrom",
                "event_start", "event_end", "is_change_type",
            ],
            ascending=[True, False, False, False, False, True, True, True, True],
            kind="stable",
            na_position="last",
        ).reset_index(drop=True)
        if not frame.empty:
            frame["rank_within_region"] = frame.groupby("region_id", sort=False).cumcount() + 1
        return frame.drop(columns="_support_band_count")
    masked = pd.DataFrame(sorted(set(masks)), columns=MASK_COLUMNS)
    return finish(primary), finish(preliminary), masked


# ── caller v3 ────────────────────────────────────────────────────────────────

def caller_settings(args, config):
    """Mode, null parameters and gate; the command line may complete the configuration, not contradict it."""
    from knn_background import sha256
    configured = ebmg.parse_caller_settings(config, Path(args.config).resolve().parent)
    section = config["is_change"]
    mode = args.caller_mode or configured.mode
    if "caller_mode" in section and mode != configured.mode:
        raise ValueError("--caller-mode contradicts is_change.caller_mode")
    options = {name: getattr(args, name) for name in (
        "null_params_json", "meltron_tables", "gate_mode", "samples", "sample_units", "out_20kb", "out_evaluable_20kb",
        "target_cis")}
    if mode in THRESHOLD_CALLERS:
        return v31_settings(args, mode)
    if args.target_cis is not None:
        raise ValueError(f"--target-cis needs caller_mode {' or '.join(THRESHOLD_CALLERS)}")
    if mode != ebmg.CALLER_V3:
        given = [f"--{name.replace('_', '-')}" for name, value in options.items() if value]
        if given:
            raise ValueError(f"{', '.join(given)} need caller_mode {ebmg.CALLER_V3}")
        return ebmg.CallerSettings(mode)
    path = args.null_params_json or configured.null_params_json
    if not path:
        raise ValueError(f"{ebmg.CALLER_V3} needs --null-params-json or is_change.ebmg_gls.null_params_json")
    if configured.null_params_json and sha256(path) != sha256(configured.null_params_json):
        raise ValueError("--null-params-json is not the file of is_change.ebmg_gls.null_params_json")
    if args.gate_mode and "gate_mode" in (section.get("ebmg_gls") or {}) and args.gate_mode != configured.gate_mode:
        raise ValueError("--gate-mode contradicts is_change.ebmg_gls.gate_mode")
    if bool(args.samples) != bool(args.sample_units):
        raise ValueError("--samples and --sample-units belong together")
    return ebmg.CallerSettings(mode, str(path), args.gate_mode or configured.gate_mode)


def v31_settings(args, mode):
    """Everything that decides whether the default threshold applies must be stated."""
    if args.gate_mode:
        raise ValueError(f"{mode} has no gate, so --gate-mode does not apply")
    needed = ("null_params_json", "meltron_tables", "samples", "sample_units", "target_cis")
    missing = [f"--{name.replace('_', '-')}" for name in needed if not getattr(args, name)]
    if missing:
        raise ValueError(f"{mode} needs {', '.join(missing)}")
    return ebmg.CallerSettings(mode, str(args.null_params_json), v31.GATE_MODE)


def v3_chromosomes(args, settings, track_a, track_b, sizes):
    """Whole chromosomes of the pair with coverage and Meltron tracks."""
    if settings.resolution_bp != ebmg.RESOLUTION or settings.scales_bp != ebmg.SCALES:
        raise ValueError(f"{ebmg.CALLER_V3} is defined for 4 kb bins and its ten locked scales only")
    present = {chrom for track in (track_a, track_b) for chrom, _ in track}
    unknown = sorted(present - set(sizes))
    if unknown:
        raise ValueError(f"IS chromosomes without a cooler: {', '.join(unknown)}")
    sizes = {chrom: size for chrom, size in sizes.items() if chrom in present}
    coverage = ebmg.pair_coverage(args.cool_a, args.cool_b, sizes)
    meltron = ebmg.project_meltron(args.meltron_tables, sizes) if args.meltron_tables else dict.fromkeys(sizes)
    return {chrom: ebmg.ChromInput(
        *(chromosome_is(track, chrom, settings, ebmg.n_bins(size)) for track in (track_a, track_b)),
        coverage[chrom], meltron[chrom]) for chrom, size in sizes.items()}, sizes


def output_rows_v3(regions, settings, track_a, track_b, bins_a, bins_b, comparison, chroms, sizes, params,
                   gate_mode="ebmg", allow_terminal_end_mismatch=False, boundary=BoundaryStrengthSettings(), call_peaks=None,
                   sides=lambda chrom: (chrom.is_a, chrom.is_b)):
    """Peaks of whole chromosomes, plus the broad shifts and masks of the candidate regions.

    ``call_peaks(chroms, params)`` replaces the peak caller of v3, for a v3.2 variant that corrects the tracks, and
    ``sides(chrom)`` gives the insulation of A and B that the state of a summit is read from.

    A peak is primary when the direction rule can judge it and agrees with the direction it was
    called in. Otherwise it goes to the preliminary table, under the only other tier name that the
    annotation steps know. A broad shift has no direction and no score, and it is
    listed beside the peaks, so it cannot replace one. A peak outside every candidate region gets
    region 0, because the regions are a Meltron filter that psi has replaced.
    """
    numeric = pd.api.types.is_numeric_dtype(regions["region_id"]) or regions.empty
    outside = 0 if numeric else "outside"
    if regions["region_id"].eq(outside).any():
        raise ValueError(f"region_id {outside} is reserved for peaks outside the candidate regions")
    peaks, report = call_peaks(chroms, params) if call_peaks else ebmg.call_ebmg_gls_peaks(chroms, params, gate_mode)
    rows, masks, summaries = [], [], {}
    for _, region in regions.iterrows():
        clusters, region_masks, _ = _event_rows_for_region(region, settings, track_a, track_b, bins_a, bins_b)
        masks.extend(region_masks)
        summaries[region["region_id"]] = _coverage_summary(region, region_masks)
        for _, cluster in clusters[clusters["event_type"].eq("broad_shift")].iterrows():
            end = int(cluster["event_end"])
            if not allow_terminal_end_mismatch:
                end = min(end, int(region["region_end"]))
            rows.append({
                "region_id": region["region_id"], "chrom": cluster["chrom"], "event_start": int(cluster["event_start"]),
                "event_end": end, "summit": np.nan, "is_change_type": "broad_shift",
                "confidence_tier": cluster["confidence_tier"], "support_scale_bands": cluster["support_scale_bands"],
                "support_scales": cluster["support_scales"],
                "max_amplitude_percentile": cluster["max_amplitude_percentile"],
                "max_transition_percentile": cluster["max_transition_percentile"],
                "max_pulse_percentile": cluster["max_pulse_percentile"],
                "broad_shift_length_bp": end - int(cluster["event_start"]), "discovery_mode": "original",
                "original_summit": np.nan, "refinement_direction": np.nan, "refinement_support_scale_bands": "",
                **blank_state()})
    for peak in peaks.itertuples():
        start = peak.bin * settings.resolution_bp
        inside = regions[regions["chrom"].eq(peak.chrom) & regions["region_start"].le(start)
                         & regions["region_end"].gt(start)]
        state = summit_state(*sides(chroms[peak.chrom]), peak.bin, boundary.tau, boundary.delta)
        agrees = state["direction_evaluable"] and np.sign(state["delta_bs"]) == peak.caller_direction
        rows.append({
            "region_id": inside["region_id"].iloc[0] if len(inside) else outside, "chrom": peak.chrom,
            "event_start": start, "event_end": min(start + settings.resolution_bp, sizes[peak.chrom]), "summit": start,
            "is_change_type": "ebmg_peak", "confidence_tier": "primary" if agrees else "single_band_preliminary",
            "support_scale_bands": peak.support_scale_bands, "support_scales": peak.support_scales,
            "max_amplitude_percentile": np.nan, "max_transition_percentile": np.nan, "max_pulse_percentile": np.nan,
            "broad_shift_length_bp": 0, "discovery_mode": "ebmg_gls", "original_summit": start,
            # As in v2 this names the shape of the IS change: a stronger boundary is a valley.
            "refinement_direction": "valley" if peak.caller_direction > 0 else "peak",
            "refinement_support_scale_bands": peak.support_scale_bands, **state,
            **{name: getattr(peak, name) for name in ebmg.V3_COLUMNS}})
    columns = PRIMARY_COLUMNS + list(ebmg.V3_COLUMNS)
    frame = pd.DataFrame(rows, columns=columns).assign(
        comparison=comparison, mask_status="clean", refinement_status="unchanged", rank_within_region=0)
    frame["coverage_state_summary"] = frame["region_id"].map(summaries).fillna("outside_candidate_regions")
    frame["summit_subbin_bp"] = frame["summit_subbin_bp"].astype("Int64")

    def finish(part):
        part = part.sort_values(["region_id", "locus_score", "chrom", "event_start"], kind="stable",
                                ascending=[True, False, True, True], na_position="last").reset_index(drop=True)
        part["rank_within_region"] = part.groupby("region_id", sort=False).cumcount() + 1
        return part
    primary = frame["confidence_tier"].eq("primary")
    masked = pd.DataFrame(sorted(set(masks)), columns=MASK_COLUMNS)
    return finish(frame[primary]), finish(frame[~primary]), masked, report


def apply_v31(args, primary, preliminary, report, chroms, params, null_record, version=v31, guard_of=v31.guard_of):
    """Gap mask and default call on the finished tables of v3 1d_only, and the two files that document them."""
    guards = {name: guard_of(chrom) for name, chrom in chroms.items()}
    default = null_record["default_call"]
    (primary, out_a), (preliminary, out_b) = (
        v31.guard_table(table, guards, default["call_threshold"]) for table in (primary, preliminary))
    excluded = pd.concat([table for table in (out_a, out_b) if len(table)] or [out_a], ignore_index=True)
    base = Path(args.out_primary)
    extras = [(excluded, f"{base}.excluded_peaks.tsv", True), (v31.domain_table(guards), f"{base}.domains.tsv.gz", True)]
    report.update(
        evaluable={name: guard.eligible for name, guard in guards.items()},
        caller_version=version.CALLER_VERSION, location_source=null_record["match"]["location_source"],
        guard={"core_radius_bins": v31.CORE_RADIUS, "near_width_bins": v31.NEAR_WIDTH, "min_near_valid": v31.MIN_NEAR_VALID,
               **({"low_valid_fraction_bins": int(sum((guard.reason == v32.LOW_FRACTION).sum() for guard in guards.values()))}
                  if version is v32 else {})},
        alpha=default["alpha"], call_threshold=default["call_threshold"], match=null_record["match"],
        **{name: null_record.get(name) for name in ("cross_protocol_waiver", "tuning_protocols", "target_protocol")},
        units=v31.unit_counts(guards), excluded_peaks=excluded["exclusion_reason"].value_counts().to_dict(),
        default_calls=int(primary["called_default"].sum()), **{"lambda": v31.noise_scale(chroms, params, guards)})
    return primary, preliminary, extras


def write_v3_extras(args, caller, null_record, primary, preliminary, report, sizes, masked_bp, extras=()):
    """20 kb inputs of locus_fdr.py, then the run record; without a record the run is unfinished.

    The record ties the tables to null, gate and mask. The 20 kb table gets its own copy, because
    locus_fdr.py reads it from there.
    """
    from compute_knn_empirical_pvalue import atomic_json
    from knn_background import sha256
    evaluable = report.pop("evaluable")
    called = primary[primary["is_change_type"].ne("broad_shift") & primary["boundary_state"].ne("not_at_boundary")]
    _write_together([table for table in (
        (ebmg.project_to_20kb(called, sizes), args.out_20kb, True),
        (ebmg.evaluable_20kb(evaluable, sizes), args.out_evaluable_20kb, False), *extras) if table[1]])
    meltron = args.meltron_tables or []
    outputs = [path for path in (args.out_primary, args.out_preliminary, args.out_20kb, args.out_evaluable_20kb,
                                *(path for _, path, _ in extras)) if path]
    record = {
        "caller_mode": caller.mode, "gate_mode": caller.gate_mode,
        "null_params_json": str(Path(caller.null_params_json).resolve()),
        "null_params_sha256": sha256(caller.null_params_json), "null_exclusion_units": null_record["exclusion_units"],
        "null_warnings": null_record["warnings"], "tuning_check": "pass" if args.samples else "not checked",
        "code_sha256": {name: sha256(Path(__file__).with_name(name))
                        for name in ("ebmg_gls_caller.py", "call_is_change_loci.py",
                                     *(("ebmg_v31_caller.py",) if caller.mode in THRESHOLD_CALLERS else ()),
                                     *(("ebmg_v32_caller.py", "pair_masked_is.py", "valid_fraction.py") if caller.mode == v32.CALLER_V32 else ()))},
        "inputs": {str(Path(path).resolve()): sha256(path) for path in (args.is_a, args.is_b, *meltron)},
        "outputs": {str(Path(path).resolve()): sha256(path) for path in outputs},
        "masked_bp": masked_bp,
        "counts": {"primary_peaks": int(primary["locus_score"].notna().sum()),
                   "preliminary_peaks": int(preliminary["locus_score"].notna().sum()),
                   "broad_shifts": int(sum(t["is_change_type"].eq("broad_shift").sum() for t in (primary, preliminary)))},
        **report}
    for table in filter(None, (args.out_20kb, args.out_primary)):
        atomic_json(record, ebmg.run_record_path(table))


def calibrate_v32(args, caller, chroms, params, null_record):
    """(params in noise units of this pair, calibration, mask record), or None for a pair without a usable tau.

    A blocked pair gets a run record and no table: no call set exists, so nothing can be read as zero calls.
    """
    from compute_knn_empirical_pvalue import atomic_json
    from knn_background import sha256
    mask = masked_is.require_joint(args.is_a, args.is_b, args.cool_a, args.cool_b, pair=args.is_pair, samples=args.samples, chroms=chroms)
    model = v32.model_of(null_record)
    found = v32.calibrate(chroms, params, null_record["reference"], model)
    if found.status != v32.BLOCKED:
        return v32.scaled(params, found.tau), found, mask
    record = ebmg.run_record_path(args.out_primary)
    tables = [path for path in (args.out_primary, args.out_preliminary, args.out_20kb, args.out_evaluable_20kb) if path and Path(path).exists()]
    if tables:
        raise ValueError(f"this pair is {v32.BLOCKED}, but tables of an earlier run exist: {', '.join(tables)}")
    record.parent.mkdir(parents=True, exist_ok=True)
    atomic_json({"caller_mode": caller.mode, "caller_version": v32.CALLER_VERSION, "variant": model.variant, "status": v32.BLOCKED,
                 "reasons": list(found.reasons), "calibration": found.record(v32.smoothness_of(null_record)), "is_mask": mask, "samples": args.samples,
                 "null_params_sha256": sha256(caller.null_params_json), "outputs": {}}, record)
    return None


def atomic_write(primary, preliminary, masked, paths):
    _write_together(((primary, paths[0], True), (preliminary, paths[1], True), (masked, paths[2], False)))


def _write_together(tables):
    """Write every (table, path, header), then move all of them into place."""
    temporary = []
    try:
        for table, target, header in tables:
            target = Path(target)
            target.parent.mkdir(parents=True, exist_ok=True)
            descriptor, name = tempfile.mkstemp(dir=target.parent, prefix=f".{target.name}.", suffix=".tmp")
            os.close(descriptor)
            temporary.append((name, target))
            packed = {"method": "gzip", "mtime": 1} if target.suffix == ".gz" else None    # the temporary name hides it
            table.to_csv(name, sep="\t", index=False, header=header, compression=packed)
        for name, target in temporary:
            os.replace(name, target)
    except BaseException:
        for name, _ in temporary:
            Path(name).unlink(missing_ok=True)
        raise


def main():
    args = parse_args()
    with open(args.config) as handle:
        config = yaml.safe_load(handle)
    settings = parse_is_change_settings(config, parse_cworld_is_settings(config))
    caller = caller_settings(args, config)
    if args.is_pair and caller.mode != v32.CALLER_V32:
        raise ValueError(f"--is-pair belongs to {v32.CALLER_V32}; caller {caller.mode} does not check the mask of its insulation")
    if args.allow_terminal_end_mismatch:
        terminal_ends = read_chrom_ends([*args.cool_a, *args.cool_b])
        regions = read_regions(
            args.candidate_regions,
            settings.resolution_bp,
            terminal_ends=terminal_ends,
        )
    else:
        chrom_sizes = read_chrom_sizes(args.cool_a)
        if chrom_sizes != read_chrom_sizes(args.cool_b):
            raise ValueError("sample chromosome lengths disagree")
        regions = read_regions(args.candidate_regions, settings.resolution_bp, chrom_sizes)
    track_a = index_is_track(read_is_track(args.is_a, settings))
    track_b = index_is_track(read_is_track(args.is_b, settings))
    bins_a = read_balanced_bins(args.cool_a, settings.resolution_bp)
    bins_b = read_balanced_bins(args.cool_b, settings.resolution_bp)
    comparison = f"{Path(args.is_a).stem}__vs__{Path(args.is_b).stem}"
    boundary = parse_boundary_strength(config)
    columns = PRIMARY_COLUMNS
    version = {v31.CALLER_V31: v31, v32.CALLER_V32: v32}.get(caller.mode, ebmg)
    if caller.mode != ebmg.CALLER_V2:
        columns = PRIMARY_COLUMNS + list({ebmg: ebmg.V3_COLUMNS, v31: v31.V31_COLUMNS, v32: v32.V32_COLUMNS}[version])
        params, null_record = version.load_null_params(caller.null_params_json)
        if version is not ebmg:
            v31.refuse_mismatch(null_record, v31.match_key(
                **v31.sample_kind(args.sample_units, args.samples), target_cis=args.target_cis,
                source="meltron_silent", boundary=boundary))
        if args.samples:
            from knn_background import read_sample_units, units_for
            units = units_for(read_sample_units(args.sample_units), args.samples)
            ebmg.refuse_overlap(null_record, units, "query accessions")
        sizes = {}                       # the longer one where --allow-terminal-end-mismatch lets them differ
        for path in (*args.cool_a, *args.cool_b):
            for chrom, length in cooler.Cooler(str(path)).chromsizes.items():
                sizes[chrom] = max(sizes.get(chrom, 0), int(length))
        chroms, sizes = v3_chromosomes(args, settings, track_a, track_b, sizes)
        if version is v32:
            calibrated = calibrate_v32(args, caller, chroms, params, null_record)
            if calibrated is None:
                log(f"[{v32.BLOCKED}] no call table was written, see {ebmg.run_record_path(args.out_primary)}", args.log)
                return v32.BLOCKED_EXIT
            params, calibration, mask = calibrated
        model = v32.model_of(null_record) if version is v32 else None
        primary, preliminary, masked, report = output_rows_v3(
            regions, settings, track_a, track_b, bins_a, bins_b, comparison, chroms, sizes, params,
            gate_mode=caller.gate_mode, allow_terminal_end_mismatch=args.allow_terminal_end_mismatch, boundary=boundary,
            **({"call_peaks": lambda chroms, params: v32.call_peaks(chroms, params, model),
                "sides": lambda chrom: v32.sides(chrom, model)} if model else {}),
        )
        extras = ()
        if version is not ebmg:
            primary, preliminary, extras = apply_v31(args, primary, preliminary, report, chroms, params, null_record, version,
                                                     **({"guard_of": lambda chrom: v32.guard_of(chrom, model)} if model else {}))
        if version is v32:
            primary, preliminary = (v32.with_tau(table, calibration.tau) for table in (primary, preliminary))
            report.update(status="success", variant=model.variant, calibration=calibration.record(v32.smoothness_of(null_record)), is_mask=mask,
                          valid_fraction=valid_fraction.record(chroms, model.shares) if model.shares else None)
    else:
        primary, preliminary, masked = output_rows(
            regions,
            settings,
            track_a,
            track_b,
            bins_a,
            bins_b,
            comparison,
            allow_terminal_end_mismatch=args.allow_terminal_end_mismatch,
            boundary=boundary,
        )
    if list(primary.columns) != columns or list(preliminary.columns) != columns:
        raise AssertionError("invalid IS-change output schema")
    if list(masked.columns) != MASK_COLUMNS:
        raise AssertionError("invalid mask output schema")
    atomic_write(primary, preliminary, masked, (args.out_primary, args.out_preliminary, args.out_masked))
    if caller.mode != ebmg.CALLER_V2:
        write_v3_extras(args, caller, null_record, primary, preliminary, report, sizes, ebmg.masked_intervals(chroms), extras)
        for warning in (*null_record["warnings"], *report["warnings"]):
            log(f"[WARN] {warning}", args.log)
    log(f"Wrote {len(primary)} primary, {len(preliminary)} preliminary, and {len(masked)} masked rows", args.log)


if __name__ == "__main__":
    sys.exit(main())
