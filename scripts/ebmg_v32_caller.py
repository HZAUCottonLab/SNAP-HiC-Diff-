#!/usr/bin/env python3
"""Caller v3.2 (v3_2_adaptive): caller v3.1 on jointly masked insulation, in noise units of the query itself.

    insulation   bilateral_valid_mask of pair_masked_is.py, for tuning pairs and query alike
    tau          one factor per channel (BS and three IS bands): how much noisier the query is than the reference pairs,
                 measured by lag-1 differences in quiet zones far from any boundary, on tracks that do not reach back to one
    score        caller v3.1 with every sigma of a channel multiplied by its tau; everything after that is unchanged
    qc_blocked   a pair whose tau is above 3 or cannot be estimated gets no call table at all

Order: z = centred / (sigma * tau), support gate (0.5), band fusion, gap weight, smoothing, peak search, gap mask, t*.
Equal tau in all four channels is NOT a mere rescaling: the support gate and the peak floor are absolute, so calls and
ranks may change. Quiet zones are chosen without the Meltron score, and never from the size of a change.

Rules and constants: docs/benchmark/v3_2_adaptive_spec.md, contract v1.3.0.
"""
import argparse
from dataclasses import asdict, dataclass, replace
import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

import boundary_strength_state as strength
import ebmg_gls_caller as eg
import ebmg_v31_caller as v31
import pair_masked_is as masked_is

CALLER_V32, CALLER_VERSION = "v3_2_adaptive", "3.2"
CHANNELS = ("bs", "short", "medium", "long")          # long is the band "large" of caller v3
TAU_COLUMNS = tuple(f"tau_{name}" for name in CHANNELS)
V32_COLUMNS = (*v31.V31_COLUMNS, *TAU_COLUMNS)
SCHEMA, SCHEMA_VERSION = "ebmg_v32_null_params", 1
BLOCKED, BLOCKED_EXIT = "qc_blocked", 4

# Locked constants, see tools.SNAP-HiC-Diff.v3_2_adaptive of the contract.
PEAK_BS = 0.1                         # a candidate boundary of one sample: local maximum of BS with at least this height
PEAK_GUARD = 25                       # bins that a quiet bin stays away from one; the reach of the flank
MASK_GUARD = 5                        # bins that a quiet bin stays away from a masked bin
MIN_RUN = 5                           # contiguous quiet bins, 20 kb
BLOCK_BP = 5_000_000
JACKKNIFE_GROUPS = 20
MIN_BLOCKS, MIN_DIFFERENCES = 20, 2_000
MIN_OMEGA = log(1.10)                 # three reference pairs cannot show that pairs differ by less than this
MAX_TAU = 3.0


# ── quiet zones ──────────────────────────────────────────────────────────────

def channel_tracks(chrom, params):
    """Signed tracks in units of sigma for BS and the three bands, (bins, 4), from which the noise is measured.

    The bands take -delta IS of the bin itself, without the flank boxes of the detrending. Those reach 2h = 76 bins at 300 kb,
    so a boundary lost far outside PEAK_GUARD would enter and leave them inside a quiet zone and raise tau. A bin still counts
    only where the detrended track of every scale is finite. The score of the caller keeps the detrended tracks.
    """
    raw, n = eg._raw_tracks(chrom), len(chrom.is_a)
    raw = replace(raw, detrended=np.where(np.isfinite(raw.detrended), raw.minus_delta_is, np.nan))
    stratum = eg._strata(chrom.coverage, params.coverage_edges, n)
    sigma = np.column_stack([np.asarray(params.sigma_bs)[stratum], np.asarray(params.sigma_is).T[stratum]])
    z = eg._centred(raw, eg.silent_bins(chrom.meltron, params.silent_threshold, n)) / sigma
    corr = np.asarray(params.corr_is)
    return np.column_stack([z[:, 0], *(z[:, 1:][:, band].sum(axis=1) / sqrt(corr[band, band].sum())
                                       for band in eg.BANDS.values())])


def _distance_to(at, n):
    """Bins from every bin to the nearest one of ``at``; n where there is none."""
    at, x = np.asarray(at, dtype=int), np.arange(n)
    if not len(at):
        return np.full(n, n)
    after = np.searchsorted(at, x)
    return np.minimum(np.abs(at[np.minimum(after, len(at) - 1)] - x), np.abs(x - at[np.maximum(after - 1, 0)]))


def candidate_boundaries(bs):
    return find_peaks(np.where(np.isfinite(bs), bs, -1.0), height=PEAK_BS, distance=eg.PEAK_DISTANCE)[0]


def long_runs(mask, least=MIN_RUN):
    """The mask without its runs of fewer than ``least`` bins."""
    edges = np.flatnonzero(np.diff(np.concatenate([[False], mask, [False]]).astype(int))).reshape(-1, 2)
    result = np.zeros(len(mask), dtype=bool)
    for start, stop in edges:
        result[start:stop] = stop - start >= least
    return result


def quiet_zones(chroms, tracks):
    """{chromosome: mask} of the bins that set tau. The level is one median of max(BS_A, BS_B) for the whole pair."""
    strongest, eligible, far = {}, {}, {}
    for name, chrom in chroms.items():
        n = len(chrom.is_a)
        sides = [eg.boundary_strength_track(np.asarray(values, dtype=float))[0] for values in (chrom.is_a, chrom.is_b)]
        guard = v31.guard_of(chrom)
        strongest[name] = np.maximum(*sides)
        eligible[name] = guard.eligible & np.isfinite(tracks[name]).all(axis=1) & np.isfinite(strongest[name])
        peaks = np.union1d(*(candidate_boundaries(side) for side in sides))
        far[name] = (_distance_to(peaks, n) > PEAK_GUARD) & (_distance_to(np.flatnonzero(guard.masked), n) > MASK_GUARD)
    pooled = np.concatenate([strongest[name][eligible[name]] for name in chroms])
    level = np.median(pooled) if len(pooled) else -np.inf
    return {name: long_runs(eligible[name] & (strongest[name] <= level) & far[name]) for name in chroms}


@dataclass(frozen=True)
class PairScale:
    """Noise of one pair per channel, the variance of its logarithm, and why it could not be measured."""
    scale: tuple
    log_variance: tuple
    quiet_bins: int
    differences: int
    blocks: int
    lag5_over_lag1: tuple           # diagnostic only, never a reason to block a pair
    problems: tuple


def _spread(values):
    return eg._spread(values) if len(values) else float("nan")


def positive(values):
    """Finite and above 0, per value. A scale or a variance of 0 is a degenerate estimate, never a certain one."""
    values = np.array([np.nan if value is None else value for value in np.atleast_1d(values)], dtype=float)
    return np.isfinite(values) & (values > 0)


def measure(chroms, params):
    """Scale of the lag-1 differences inside quiet runs. A block is 5 Mb of one chromosome."""
    tracks = {name: channel_tracks(chrom, params) for name, chrom in chroms.items()}
    quiet = quiet_zones(chroms, tracks)
    steps, blocks, far_steps, offset = [], [], [], 0
    for name, track in tracks.items():
        mask = quiet[name]
        x = np.flatnonzero(mask[:-1] & mask[1:])
        steps.append(track[x + 1] - track[x])
        blocks.append(offset + x * eg.RESOLUTION // BLOCK_BP)
        offset += len(mask) * eg.RESOLUTION // BLOCK_BP + 1
        count = np.concatenate([[0], np.cumsum(mask)])
        first = np.arange(max(len(mask) - 5, 0))
        first = first[count[first + 6] - count[first] == 6]
        far_steps.append(track[first + 5] - track[first])
    steps, blocks, far_steps = np.concatenate(steps), np.concatenate(blocks), np.concatenate(far_steps)
    own, problems = np.unique(blocks), []
    if len(own) < MIN_BLOCKS:
        problems.append(f"{len(own)} quiet blocks, {MIN_BLOCKS} needed")
    if len(steps) < MIN_DIFFERENCES:
        problems.append(f"{len(steps)} quiet differences, {MIN_DIFFERENCES} needed")
    scale = np.array([_spread(column) for column in steps.T])
    variance = np.full(len(CHANNELS), np.nan)
    if not problems:
        if not positive(scale).all():
            problems.append("a channel has no finite positive noise scale")
        else:
            group = np.searchsorted(np.cumsum([len(part) for part in np.array_split(own, JACKKNIFE_GROUPS)]),
                                    np.searchsorted(own, blocks), side="right")
            with np.errstate(divide="ignore", invalid="ignore"):
                left = np.log([[_spread(column[group != g]) for column in steps.T] for g in range(JACKKNIFE_GROUPS)])
                left -= left[0]             # so that equal estimates give exactly 0, not the rounding error of their mean
                variance = (JACKKNIFE_GROUPS - 1) / JACKKNIFE_GROUPS * np.square(left - left.mean(axis=0)).sum(axis=0)
            if not positive(variance).all():
                problems.append("the variance of a noise scale is not finite and positive")
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.array([_spread(column) for column in far_steps.T]) / scale
    return PairScale(tuple(map(float, scale)), tuple(map(float, variance)), int(sum(mask.sum() for mask in quiet.values())),
                     len(steps), len(own), tuple(map(float, ratio)), tuple(problems))


# ── tau ──────────────────────────────────────────────────────────────────────

def reference_of(measured):
    """Level and spread of the reference pairs per channel, {channel: {...}}, from {pair: PairScale}."""
    unusable = lambda own: [text for text, values in (("a noise scale is not finite and positive", own.scale),
                                                      ("the variance of a noise scale is not finite and positive", own.log_variance))
                            if not positive(values).all()]
    found = {name: list(own.problems) or unusable(own) for name, own in measured.items()}
    blocked = [f"{name}: {'; '.join(problems)}" for name, problems in found.items() if problems]
    if blocked:
        raise ValueError(f"ERROR[REFERENCE_QC] a reference pair has no noise scale: {' | '.join(blocked)}")
    if len(measured) < 2:
        raise ValueError("ERROR[REFERENCE_QC] the noise of the query needs at least two reference pairs")
    result = {}
    for number, channel in enumerate(CHANNELS):
        scales = np.array([own.scale[number] for own in measured.values()])
        variances = [float(own.log_variance[number]) for own in measured.values()]
        noise = float(np.mean(variances))
        result[channel] = {"scales": dict(zip(measured, map(float, scales))), "log_variances": dict(zip(measured, variances)),
                           "centre": float(np.median(scales)), "centre_log_variance": noise / len(scales),
                           "omega2": max(MIN_OMEGA ** 2, float(np.var(np.log(scales), ddof=1)) - noise)}
    return result


@dataclass(frozen=True)
class Calibration:
    status: str                # "pass" or "qc_blocked"
    reasons: tuple
    tau: dict                  # {channel: factor >= 1}; None when the pair is blocked
    hat: dict                  # before the floor of 1; NaN where it is unknown
    observed: dict             # noise of the pair / level of the references, before shrinkage
    measured: PairScale

    def record(self):
        number = lambda values: {name: value if np.isfinite(value) else None for name, value in values.items()}
        own = asdict(self.measured)
        for name in ("scale", "log_variance", "lag5_over_lag1"):
            own[name] = number(dict(zip(CHANNELS, own[name])))
        return {"status": self.status, "reasons": list(self.reasons), "tau": self.tau, "hat_tau": number(self.hat),
                "observed_ratio": number(self.observed), "measured": own}


def calibrate_measured(measured, reference):
    """Normal shrinkage of log(noise ratio) toward 0. Only noise above that of the references changes anything."""
    hat, observed, reasons = {}, {}, list(measured.problems)
    for number, channel in enumerate(CHANNELS):
        own, scale, variance = reference[channel], measured.scale[number], measured.log_variance[number]
        usable = not measured.problems and positive([scale, variance]).all()
        observed[channel] = scale / own["centre"] if usable else float("nan")
        hat[channel] = exp(log(observed[channel]) * own["omega2"] / (own["omega2"] + variance + own["centre_log_variance"])) \
            if usable else float("nan")
        if not np.isfinite(hat[channel]):
            reasons += [] if measured.problems else [f"tau_{channel} cannot be estimated"]
        elif hat[channel] > MAX_TAU:
            reasons.append(f"tau_{channel} = {hat[channel]:.3f}, above {MAX_TAU}")
    tau = None if reasons else {channel: max(1.0, value) for channel, value in hat.items()}
    return Calibration(BLOCKED if reasons else "pass", tuple(reasons), tau, hat, observed, measured)


def calibrate(chroms, params, reference):
    return calibrate_measured(measure(chroms, params), reference)


def scaled(params, tau):
    """The same null parameters with the noise of this pair; caller v3.1 then runs as it is."""
    sigma_is = np.array(params.sigma_is, dtype=float)
    for channel, band in zip(CHANNELS[1:], eg.BANDS.values()):
        sigma_is[band] *= tau[channel]
    return replace(params, sigma_bs=tuple(float(value) * tau["bs"] for value in params.sigma_bs),
                   sigma_is=tuple(tuple(map(float, row)) for row in sigma_is))


def with_tau(table, tau):
    """A loci table of v3.1 with the four factors, the same in every row."""
    return table.assign(**{column: tau[channel] for column, channel in zip(TAU_COLUMNS, CHANNELS)})


# ── null parameters and threshold ────────────────────────────────────────────

def _parameters(pairs):
    params, diagnostics = eg.fit_null_params(pairs)
    return replace(params, gate="none", m0=None, tau_m=None), diagnostics


def _scores(name, chroms, params, measured, reference, boundary):
    found = calibrate_measured(measured, reference)
    if found.status == BLOCKED:
        raise ValueError(f"ERROR[REFERENCE_QC] tuning pair {name} is {BLOCKED}: {'; '.join(found.reasons)}")
    return found, v31.tuning_scores(chroms, scaled(params, found.tau), boundary)


def fit(pairs, boundary=strength.BoundaryStrengthSettings(), alpha=v31.ALPHA):
    """(params, reference, diagnostics, default call).

    A pair is never its own reference: t_j comes from the sigmas, correlations, r_0 and noise level of the OTHER pairs.
    The null rate of a left-out pair uses a threshold that was set without it at every step.
    """
    if len(pairs) < v31.MIN_TUNING_PAIRS:
        v31.combine_thresholds(dict.fromkeys(pairs, eg.PEAK_HEIGHT))
    params, diagnostics = _parameters(pairs)
    reference = reference_of({name: measure(chroms, params) for name, chroms in pairs.items()})
    rows, left_out = {}, {}
    for name, chroms in pairs.items():
        others = {other: own for other, own in pairs.items() if other != name}
        reduced, _ = _parameters(others)
        measured = {other: measure(own, reduced) for other, own in others.items()}
        level = reference_of(measured)
        found, own = _scores(name, chroms, reduced, measure(chroms, reduced), level, boundary)
        threshold, k = v31.pair_threshold(own, alpha)
        rows[name] = {"t_j": threshold, "k_j": k, "units_20kb": own.units, "candidates_20kb": len(own.scores),
                      "call_rate": None, "calibration": found.record()}
        inner = max(v31.pair_threshold(_scores(other, chrom, reduced, measured[other], level, boundary)[1], alpha)[0]
                    for other, chrom in others.items())
        left_out[name] = {"call_threshold": inner, "call_rate": v31.call_rate(own, inner)}
        rows[name]["scores"] = own
    threshold, ratio = v31.combine_thresholds({name: row["t_j"] for name, row in rows.items()})
    for row in rows.values():
        row["call_rate"] = v31.call_rate(row.pop("scores"), threshold)
    return params, reference, diagnostics, {"alpha": alpha, "call_threshold": threshold, "max_over_median": ratio,
                                            "pairs": rows, "leave_one_pair_out": left_out}


# ── parameter file ───────────────────────────────────────────────────────────

def locked_constants():
    return {**v31.locked_constants(), "is_mask": {"mode": masked_is.JOINT, **masked_is.rules()}, "channels": list(CHANNELS),
            "peak_bs": PEAK_BS, "peak_guard_bins": PEAK_GUARD, "mask_guard_bins": MASK_GUARD, "min_run_bins": MIN_RUN,
            "block_bp": BLOCK_BP, "jackknife_groups": JACKKNIFE_GROUPS, "min_blocks": MIN_BLOCKS,
            "min_differences": MIN_DIFFERENCES, "min_omega": MIN_OMEGA, "min_tau": 1.0, "max_tau": MAX_TAU}


def code_sha256():
    from knn_background import sha256
    return {Path(path).name: sha256(path) for path in (__file__, v31.__file__, eg.__file__, masked_is.__file__)}


def check_noise(path, reference, pairs):
    """Every frozen scale and variance, of each reference pair and of each left-out pair, is finite and positive."""
    values = {}
    for channel in CHANNELS:
        own = reference[channel]
        values.update({f"reference {channel} {name}": own.get(name) for name in ("centre", "centre_log_variance", "omega2")})
        for kind in ("scales", "log_variances"):
            if set(own.get(kind) or {}) != set(pairs):
                raise ValueError(f"ERROR[NOISE_SCALE] {path}: reference {channel} {kind} do not name every tuning pair")
            values.update({f"reference {channel} {kind} {name}": value for name, value in own[kind].items()})
        for name, pair in pairs.items():
            for kind in ("scale", "log_variance"):
                values[f"{name} {kind} {channel}"] = pair["calibration"]["measured"][kind][channel]
    wrong = [name for name, value in values.items() if not positive(value).all()]
    if wrong:
        raise ValueError(f"ERROR[NOISE_SCALE] {path}: not finite and positive: {', '.join(wrong)}")


def load_null_params(path):
    """The frozen parameters and the whole record, after every check that caller v3.1 makes on its own file."""
    record = json.loads(Path(path).read_text())
    if (record.get("schema"), record.get("schema_version")) != (SCHEMA, SCHEMA_VERSION):
        raise ValueError(f"{path} is not a {SCHEMA} file of version {SCHEMA_VERSION}")
    if record.get("pool_role") != "tuning" or not record.get("exclusion_units") or not record.get("sample_ids"):
        raise ValueError(f"{path}: null parameters must come from tuning pairs that are named")
    if record.get("code_sha256") != code_sha256():
        raise ValueError(f"{path} was written by another version of the caller; fit again")
    if record.get("constants") != locked_constants():
        raise ValueError(f"{path} was fitted with other constants")
    match, protocols = record["match"], record.get("tuning_protocols")
    if not protocols or len(protocols) != 1 or record.get("target_protocol") != match["protocol"]:
        raise ValueError(f"{path} does not say which protocols it was fitted on and for")
    v31.target_kind({"species": match["species"], "protocol": protocols[0]}, match["protocol"], record.get("cross_protocol_waiver"))
    params = eg.NullParams(**record["params"])
    eg.check_params(params)
    default = record["default_call"]
    threshold, ratio = v31.combine_thresholds({name: own["t_j"] for name, own in default["pairs"].items()})
    reference = record["reference"]
    if set(reference) != set(CHANNELS):
        raise ValueError(f"{path} has other channels")
    check_noise(path, reference, default["pairs"])
    sound = (params.gate == "none" and v31.location_source(params) == match["location_source"]
             and np.allclose([threshold, ratio], [default["call_threshold"], default["max_over_median"]], rtol=1e-12)
             and all(own["omega2"] >= MIN_OMEGA ** 2 - 1e-15
                     and np.isclose(own["centre"], np.median(list(own["scales"].values())), rtol=1e-12)
                     and np.isclose(own["centre_log_variance"], np.mean(list(own["log_variances"].values())) / len(default["pairs"]),
                                    rtol=1e-12, atol=0)
                     for own in reference.values()))
    if not sound:
        raise ValueError(f"{path} contradicts itself")
    return params, record


def run_fit_null(args):
    from compute_knn_empirical_pvalue import atomic_json
    from knn_background import read_sample_units, sha256
    from locus_fdr import read_chrom_sizes, read_null_pairs
    from thin_cool import git_state, refuse_existing
    refuse_existing([args.out])
    if args.target_cis <= 0:
        raise ValueError("--target-cis must be positive")
    sizes = read_chrom_sizes(args.chrom_sizes)
    registered = read_null_pairs(args.null_pairs, read_sample_units(args.sample_units)).set_index("pair_id")
    columns = ["pair_id", "is_a", "is_b", "cool_a", "cool_b", "meltron_tables"]
    manifest = pd.read_csv(args.manifest, sep="\t", dtype=str, keep_default_na=False)
    if list(manifest.columns) != columns or manifest["pair_id"].duplicated().any():
        raise ValueError(f"{args.manifest} needs unique pairs and the columns {', '.join(columns)}")
    unknown = sorted(set(manifest["pair_id"]) - set(registered.index))
    if unknown:
        raise ValueError(f"unregistered pairs: {', '.join(unknown)}")
    chosen = registered.loc[manifest["pair_id"]]
    if not chosen["role"].eq("tuning").all():
        raise ValueError("ERROR[CALIBRATION_LEAK] only tuning pairs may set the null parameters, not "
                         + ", ".join(chosen.index[chosen["role"].ne("tuning")]))
    if len(manifest) < v31.MIN_TUNING_PAIRS:
        raise ValueError(f"ERROR[TUNING_PAIRS] {len(manifest)} tuning pairs, at least {v31.MIN_TUNING_PAIRS} are needed")
    samples = sorted([*chosen["sample_a"], *chosen["sample_b"]])
    tuning = v31.sample_kind(args.sample_units, samples)
    kind = v31.target_kind(tuning, args.target_protocol, args.cross_protocol_waiver)
    folder, pairs, files, masks = Path(args.manifest).resolve().parent, {}, [], {}
    for row in manifest.itertuples(index=False):
        own = {name: [str(folder / part) for part in getattr(row, name).split(",") if part and part != "NA"] for name in columns[1:]}
        if len(own["is_a"]) != 1 or len(own["is_b"]) != 1 or not own["meltron_tables"]:
            raise ValueError(f"{row.pair_id} needs one insulation table per side and its Meltron tables")
        masks[row.pair_id] = masked_is.require_joint(own["is_a"][0], own["is_b"][0], own["cool_a"], own["cool_b"], pair=row.pair_id,
                                                     samples=tuple(chosen.loc[row.pair_id, ["sample_a", "sample_b"]]), chroms=sizes)
        files += [{"pair_id": row.pair_id, "kind": name, "path": path, "sha256": sha256(path)}
                  for name, paths in own.items() for path in paths]
        pairs[row.pair_id] = own
    v31.admit(json.loads(Path(args.pair_qc).read_text()), {
        name: {side: [own["sha256"] for own in files if (own["pair_id"], own["kind"]) == (name, f"cool_{side}")]
               for side in "ab"} for name in pairs})
    pairs = {name: eg.load_chromosomes(own["is_a"][0], own["is_b"][0], own["cool_a"], own["cool_b"],
                                       own["meltron_tables"], sizes) for name, own in pairs.items()}
    boundary = strength.BoundaryStrengthSettings()
    params, reference, diagnostics, default = fit(pairs, boundary)
    warnings = [text for text in diagnostics["warnings"] if "M_0" not in text]
    atomic_json({
        "schema": SCHEMA, "schema_version": SCHEMA_VERSION, "caller_mode": CALLER_V32, "pool_role": "tuning",
        "code_sha256": code_sha256(), **git_state(), "constants": locked_constants(), "params": asdict(params),
        "reference": reference, "is_mask": masks,
        "match": v31.match_key(kind["species"], kind["protocol"], args.target_cis, v31.location_source(params), boundary),
        "cross_protocol_waiver": args.cross_protocol_waiver, "tuning_protocols": [tuning["protocol"]],
        "target_protocol": kind["protocol"], "default_call": default, "diagnostics": diagnostics, "warnings": warnings,
        "chrom_sizes": sizes, "pair_ids": list(pairs), "exclusion_units": sorted(chosen["unit"]), "sample_ids": samples,
        "files": files, "pair_qc_sha256": sha256(args.pair_qc), "null_pairs_sha256": sha256(args.null_pairs),
        "sample_units_sha256": sha256(args.sample_units)}, args.out)
    print(f"t* = {default['call_threshold']:.4f}, max/median {default['max_over_median']:.3f}")
    for warning in warnings:
        print(f"[WARN] {warning}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    command = parser.add_subparsers(dest="command", required=True).add_parser(
        "fit-null", help="freeze null parameters, reference noise and t* from external tuning pairs")
    for option in ("--manifest", "--null-pairs", "--sample-units", "--chrom-sizes", "--out", "--pair-qc"):
        command.add_argument(option, required=True)
    command.add_argument("--target-cis", required=True, type=int, help="D*, the cis contacts every sample was thinned to")
    command.add_argument("--target-protocol", help="protocol of the query; default: that of the tuning pairs")
    command.add_argument("--cross-protocol-waiver", metavar="ID", help="as in ebmg_v31_caller.py")
    command.set_defaults(run=run_fit_null)
    args = parser.parse_args(argv)
    args.run(args)


if __name__ == "__main__":
    main()
