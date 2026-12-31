#!/usr/bin/env python3
"""Caller v3.1 (v3_1_1d): the peaks of v3 without psi, a proximal gap mask and a calibrated default call.

    score        locus_score = z_1d, exactly the track of ebmg_gls_caller.py with gate_mode 1d_only
    gap mask     a peak beside bins that ICE rejected is dropped AFTER the peak search
    default call z_1d > t*, where at most 0.5% of the 20 kb bins of any external tuning pair pass t*

v3.1 only removes peaks of v3: a kept one has the same position, direction and z_1d. A bin must never be
blanked before the smoothing, because that moves the artificial edge instead of removing it. The mask
reads the weights and insulation of the query alone, never a blacklist or any other evaluation track.

Rules and constants: docs/benchmark/v3_1_1d_spec.md, contract v1.2.3.
"""
import argparse
from dataclasses import asdict, dataclass, replace
import json
from pathlib import Path

import numpy as np
import pandas as pd

import boundary_strength_state as strength
import ebmg_gls_caller as eg

CALLER_V31, CALLER_VERSION = "v3_1_1d", "3.1"
GATE_MODE = "1d_only"
V31_COLUMNS = ("locus_score", "z_1d", "summit_subbin_bp", "near_valid_share", "nearest_masked_bins",
               "call_threshold", "called_default")
SCHEMA, SCHEMA_VERSION = "ebmg_v31_null_params", 1

# Locked constants, see tools.SNAP-HiC-Diff.v3_1_1d of the contract.
CORE_RADIUS = 3                       # smoothing half width 2, plus the neighbour a local maximum is compared with
NEAR_WIDTH = strength.FLANK_NEAR - 1  # the bins before the 6-25 flank of the direction rule
MIN_NEAR_VALID = 0.80
ALPHA = 0.005
MIN_TUNING_PAIRS = 3
MAX_THRESHOLD_RATIO = 1.35
# The only waivers there are; the same as v3_1_validation.gate_U2.cross_protocol_waiver of the contract (tested).
WAIVERS = {"U2_G1E_INSITU_TO_NORA_DILUTION_V1_2_1": {
    "species": "mouse", "tuning_protocols": ["in situ Hi-C"], "target_protocol": "Dilution Hi-C"}}
CORE, SHARE, FAR = "NEAR_GAP_CORE", "NEAR_GAP_SHARE", "FAR_FLANK"


# ── proximal gap mask ────────────────────────────────────────────────────────

def core_ok(usable, radius=CORE_RADIUS):
    """Every bin of x-radius..x+radius is usable; a bin outside the chromosome is not."""
    padded = np.pad(np.asarray(usable, dtype=int), radius)
    return np.convolve(padded, np.ones(2 * radius + 1, dtype=int), mode="valid") == 2 * radius + 1


def near_valid_share(masked, width=NEAR_WIDTH):
    """Share of unmasked bins among the ``width`` nearest ones, on the worse side of each bin."""
    count = np.concatenate([[0], np.cumsum(~np.asarray(masked, dtype=bool))])
    x, n = np.arange(len(masked)), len(masked)
    left = count[x] - count[np.maximum(x - width, 0)]
    right = count[np.minimum(x + width + 1, n)] - count[x + 1]
    return np.minimum(left, right) / width


def nearest_masked(masked):
    """Bins to the nearest masked one, 0 on it; the first bin outside the chromosome counts as masked."""
    n = len(masked)
    at = np.concatenate([[-1], np.flatnonzero(masked), [n]])
    x = np.arange(n)
    after = np.searchsorted(at, x)
    return np.minimum(at[after] - x, x - at[np.maximum(after - 1, 0)])


@dataclass(frozen=True)
class Guard:
    """Dense tracks of one chromosome. ``evaluable`` is the domain of v3, ``eligible`` that of v3.1."""
    masked: np.ndarray
    evaluable: np.ndarray
    eligible: np.ndarray
    near_share: np.ndarray
    nearest: np.ndarray
    reason: np.ndarray         # why a bin is not eligible, "" where it is


def guard_of(chrom):
    if chrom.coverage is None:
        raise ValueError("caller v3.1 needs the ICE weights of both samples")
    raw = eg._raw_tracks(chrom)
    masked = ~np.isfinite(chrom.coverage)
    core, near = core_ok(~masked & np.isfinite(raw.delta_bs)), near_valid_share(masked)
    near_ok = near >= MIN_NEAR_VALID - 1e-9
    reason = np.select([~core, ~near_ok, ~raw.evaluable], [CORE, SHARE, FAR], default="")
    return Guard(masked, raw.evaluable, core & near_ok & raw.evaluable, near, nearest_masked(masked), reason)


def _bins_20kb(mask):
    return len(np.unique(np.flatnonzero(mask) * eg.RESOLUTION // eg.PROJECTED))


def unit_counts(guards):
    """Both evaluable domains at 4 kb and 20 kb, and the three retention ratios with their denominators."""
    guards = list(guards.values())
    counts = {
        "unmasked_4kb": int(sum((~g.masked).sum() for g in guards)),
        "evaluable_4kb": int(sum(g.evaluable.sum() for g in guards)),
        "eligible_4kb": int(sum(g.eligible.sum() for g in guards)),
        "evaluable_20kb": sum(_bins_20kb(g.evaluable) for g in guards),
        "eligible_20kb": sum(_bins_20kb(g.eligible) for g in guards)}
    ratio = lambda top, bottom: counts[top] / counts[bottom] if counts[bottom] else None
    return {**counts, "el_u1_over_m0_4kb": ratio("eligible_4kb", "unmasked_4kb"),
            "el_u1_over_evaluable_4kb": ratio("eligible_4kb", "evaluable_4kb"),
            "eligible_over_evaluable_20kb": ratio("eligible_20kb", "evaluable_20kb")}


def domain_table(guards):
    """Both domains per 4 kb bin, so that an evaluation can use either of them."""
    return pd.concat([pd.DataFrame({
        "chrom": name, "start": np.arange(len(g.masked)) * eg.RESOLUTION, "masked": g.masked.astype(int),
        "evaluable": g.evaluable.astype(int), "eligible": g.eligible.astype(int)})
        for name, g in guards.items()], ignore_index=True)


def noise_scale(chroms, params, guards):
    """lambda: spread of z_BS over the silent eligible bins. Reported only; v3.1 never divides by it."""
    values = []
    for name, chrom in chroms.items():
        silent = eg.silent_bins(chrom.meltron, params.silent_threshold, len(chrom.is_a))
        values.append(eg.score_chromosome(chrom, params, GATE_MODE).z_bs[silent & guards[name].eligible])
    values = np.concatenate(values)
    return eg._spread(values) if len(values) else None


# ── loci tables ──────────────────────────────────────────────────────────────

def guard_table(table, guards, threshold):
    """(kept, excluded) rows of one loci table of v3 1d_only, with the columns of v3.1.

    Broad shifts carry no summit and pass through. ``called_default`` only labels rows: the candidate
    list is never cut at the threshold, because rankings and locus_fdr.py need all of it.
    """
    peak = table["locus_score"].notna()
    out = table.drop(columns=["psi_m", "w_gap"]).assign(
        near_valid_share=np.nan, nearest_masked_bins=pd.array([pd.NA] * len(table), dtype="Int64"),
        call_threshold=np.nan, called_default=False)
    reasons = pd.Series("", index=table.index)
    for chrom, own in table[peak].groupby("chrom"):
        x, guard = own["summit"].astype("int64").to_numpy() // eg.RESOLUTION, guards[chrom]
        reasons[own.index] = guard.reason[x]
        out.loc[own.index, "near_valid_share"] = guard.near_share[x]
        out.loc[own.index, "nearest_masked_bins"] = guard.nearest[x]
    out.loc[peak, "call_threshold"] = threshold
    out["called_default"] = (peak & table["confidence_tier"].eq("primary")
                             & table["boundary_state"].ne("not_at_boundary") & table["z_1d"].gt(threshold))
    others = [name for name in out if name not in V31_COLUMNS]
    keep = reasons.eq("")
    kept = out.loc[keep, others + list(V31_COLUMNS)].reset_index(drop=True)
    kept["rank_within_region"] = kept.groupby("region_id", sort=False).cumcount() + 1
    gone = [name for name in others if name != "rank_within_region"] + list(V31_COLUMNS[:5])
    return kept, out.loc[~keep, gone].assign(exclusion_reason=reasons[~keep]).reset_index(drop=True)


# ── default threshold ────────────────────────────────────────────────────────

@dataclass(frozen=True)
class TuningScores:
    """Best score of each called 20 kb bin of one pair, and how many such bins could be called."""
    scores: np.ndarray
    units: int


def best_per_bin(chrom, bins, scores):
    """One score per (chrom, bin_20kb). Two directions in one bin are one unit, as in unified_20kb."""
    frame = pd.DataFrame({"chrom": chrom, "bin": np.asarray(bins) * eg.RESOLUTION // eg.PROJECTED, "score": scores})
    return np.sort(frame.groupby(["chrom", "bin"])["score"].max().to_numpy(dtype=float))[::-1]


def tuning_scores(chroms, params, boundary=strength.BoundaryStrengthSettings()):
    """Candidates of one tuning pair after exactly the filters that a query goes through."""
    peaks, _ = eg.call_ebmg_gls_peaks(chroms, params, GATE_MODE)
    guards = {name: guard_of(chrom) for name, chrom in chroms.items()}
    keep = []
    for peak in peaks.itertuples():
        chrom = chroms[peak.chrom]
        state = strength.summit_state(chrom.is_a, chrom.is_b, peak.bin, boundary.tau, boundary.delta)
        keep.append(bool(guards[peak.chrom].eligible[peak.bin] and state["direction_evaluable"]
                         and np.sign(state["delta_bs"]) == peak.caller_direction
                         and state["boundary_state"] != "not_at_boundary"))
    called = peaks[np.array(keep, dtype=bool)]
    return TuningScores(best_per_bin(called["chrom"], called["bin"], called["z_1d"]),
                        unit_counts(guards)["eligible_20kb"])


def pair_threshold(own, alpha=ALPHA):
    """(t_j, k_j): at most k_j = floor(alpha U_j) units score above t_j, ties included."""
    if not own.units:
        raise ValueError("a tuning pair has no eligible 20 kb bin")
    k = int(np.floor(alpha * own.units + 1e-9))
    ordered = np.sort(own.scores)[::-1]
    return (max(eg.PEAK_HEIGHT, float(ordered[k])) if len(ordered) > k else eg.PEAK_HEIGHT), k


def call_rate(own, threshold):
    return float((own.scores > threshold).sum() / own.units)


def combine_thresholds(per_pair):
    """t* = the worst pair, unless that pair stands apart; then its matrices need a look, not its score."""
    if len(per_pair) < MIN_TUNING_PAIRS:
        raise ValueError(f"ERROR[TUNING_PAIRS] {len(per_pair)} tuning pairs, at least {MIN_TUNING_PAIRS} are needed")
    values = np.array(list(per_pair.values()))
    ratio = float(values.max() / np.median(values))
    if ratio > MAX_THRESHOLD_RATIO + 1e-9:
        listed = ", ".join(f"{name} {value:.3f}" for name, value in per_pair.items())
        raise ValueError(f"ERROR[TUNING_OUTLIER] max/median of t_j is {ratio:.3f}, above {MAX_THRESHOLD_RATIO}: {listed}. "
                         "Check the matrices of the outlier; a pair may leave only through the exclusion list of pair_qc.py")
    return max(eg.PEAK_HEIGHT, float(values.max())), ratio


def location_source(params):
    return "all_finite" if params.silent_threshold is None else "meltron_silent"


def fit(pairs, boundary=strength.BoundaryStrengthSettings(), alpha=ALPHA):
    """Null parameters of v3, without its gate, and the default threshold with its audit trail."""
    def parameters(chosen):
        params, diagnostics = eg.fit_null_params(chosen)
        return replace(params, gate="none", m0=None, tau_m=None), diagnostics
    if len(pairs) < MIN_TUNING_PAIRS:
        combine_thresholds(dict.fromkeys(pairs, eg.PEAK_HEIGHT))
    params, diagnostics = parameters(pairs)
    scored = {name: tuning_scores(chroms, params, boundary) for name, chroms in pairs.items()}
    fitted = {name: pair_threshold(own, alpha) for name, own in scored.items()}
    threshold, ratio = combine_thresholds({name: t for name, (t, _) in fitted.items()})
    left_out = {}
    for name, chroms in pairs.items():
        others = {other: own for other, own in pairs.items() if other != name}
        reduced, _ = parameters(others)
        without = max(pair_threshold(tuning_scores(own, reduced, boundary), alpha)[0] for own in others.values())
        left_out[name] = {"call_threshold": without,
                          "call_rate": call_rate(tuning_scores(chroms, reduced, boundary), without)}
    return params, diagnostics, {
        "alpha": alpha, "call_threshold": threshold, "max_over_median": ratio,
        "pairs": {name: {"t_j": t, "k_j": k, "units_20kb": scored[name].units, "candidates_20kb": len(scored[name].scores),
                         "call_rate": call_rate(scored[name], threshold)} for name, (t, k) in fitted.items()},
        "leave_one_pair_out": left_out}


# ── parameter file ───────────────────────────────────────────────────────────

def locked_constants():
    """Those of v3 that v3.1 uses, plus its own; a file fitted with others is refused."""
    base = {name: value for name, value in eg.locked_constants().items() if name != "psi_min"}
    return {**base, "core_radius_bins": CORE_RADIUS, "near_width_bins": NEAR_WIDTH, "min_near_valid": MIN_NEAR_VALID,
            "alpha": ALPHA, "deduplication": ["chrom", "bin_20kb"], "min_tuning_pairs": MIN_TUNING_PAIRS,
            "max_threshold_ratio": MAX_THRESHOLD_RATIO}


def code_sha256():
    from knn_background import sha256
    return {Path(path).name: sha256(path) for path in (__file__, eg.__file__)}


def load_null_params(path):
    record = json.loads(Path(path).read_text())
    if (record.get("schema"), record.get("schema_version")) != (SCHEMA, SCHEMA_VERSION):
        raise ValueError(f"{path} is not a {SCHEMA} file of version {SCHEMA_VERSION}")
    if record.get("pool_role") != "tuning":
        raise ValueError(f"{path}: null parameters must come from tuning pairs")
    if record.get("code_sha256") != code_sha256():
        raise ValueError(f"{path} was written by another version of the caller; fit again")
    if record.get("constants") != locked_constants():
        raise ValueError(f"{path} was fitted with other constants")
    if not record.get("exclusion_units") or not record.get("sample_ids"):
        raise ValueError(f"{path} does not say which samples it was fitted on")
    match, own = record["match"], record.get("tuning_protocols")
    if not own or len(own) != 1 or record.get("target_protocol") != match["protocol"]:
        raise ValueError(f"{path} does not say which protocols it was fitted on and for")
    target_kind({"species": match["species"], "protocol": own[0]}, match["protocol"], record.get("cross_protocol_waiver"))
    params = eg.NullParams(**record["params"])
    eg.check_params(params)
    default = record["default_call"]
    threshold, ratio = combine_thresholds({name: own["t_j"] for name, own in default["pairs"].items()})
    if params.gate != "none" or location_source(params) != record["match"]["location_source"]:
        raise ValueError(f"{path} contradicts itself")
    if not np.allclose([threshold, ratio], [default["call_threshold"], default["max_over_median"]], rtol=1e-12):
        raise ValueError(f"{path}: call_threshold does not follow from the tuning pairs")
    return params, record


def sample_kind(path, samples):
    """The one species and protocol of the samples, from the table of sample units."""
    from knn_background import _sample_unit_table
    table = _sample_unit_table(path).set_index("sample_id")
    unknown = sorted(set(samples) - set(table.index))
    if unknown:
        raise ValueError(f"samples missing from the sample unit table: {', '.join(unknown)}")
    kinds = table.loc[list(samples), ["species", "protocol"]].drop_duplicates()
    if len(kinds) != 1:
        raise ValueError("the samples differ in species or protocol: "
                         + "; ".join(" ".join(row) for row in kinds.itertuples(index=False)))
    return dict(kinds.iloc[0])


def match_key(species, protocol, target_cis, source, boundary):
    return {"species": species, "protocol": protocol, "target_cis": int(target_cis), "location_source": source,
            "tau": float(boundary.tau), "delta": float(boundary.delta)}


def refuse_mismatch(record, query):
    """t* holds for its own kind of data only. There is no fallback to the peak floor."""
    wrong = [f"{name}: null {record['match'].get(name)}, query {value}" for name, value in query.items()
             if record["match"].get(name) != value]
    if wrong:
        raise ValueError(f"ERROR[NULL_MISMATCH] the default threshold does not apply to this query; {'; '.join(wrong)}")


def target_kind(tuning, target_protocol=None, waiver=None):
    """The kind of query that the fitted threshold may serve: that of the tuning pairs, unless a waiver says otherwise.

    A waiver names one other protocol of the same species. The query is still held to exactly that protocol
    by refuse_mismatch, so nothing else becomes admissible.
    """
    if waiver is not None and waiver not in WAIVERS:
        raise ValueError(f"ERROR[WAIVER] {waiver!r} is not the id of a registered waiver: {', '.join(WAIVERS)}")
    target = target_protocol or tuning["protocol"]
    if target != tuning["protocol"] and waiver is None:
        raise ValueError(f"ERROR[NULL_MISMATCH] protocol: tuning pairs {tuning['protocol']}, target {target}; "
                         "only a pre-registered --cross-protocol-waiver admits this")
    if target == tuning["protocol"] and waiver is not None:
        raise ValueError(f"--cross-protocol-waiver {waiver} has nothing to waive: tuning pairs and target are both "
                         f"{target}; name the protocol of the query with --target-protocol")
    if waiver is not None:
        rule, found = WAIVERS[waiver], {"species": tuning["species"], "tuning_protocols": [tuning["protocol"]], "target_protocol": target}
        if found != rule:
            raise ValueError(f"ERROR[WAIVER] {waiver} admits {rule}, not {found}")
    return {**tuning, "protocol": target}


def admit(qc, matrices):
    """Every pair needs a pass of pair_qc.py, by its present metric, on exactly the matrices that are used."""
    from pair_qc import CONTACT_METRIC, SCHEMA as QC_SCHEMA
    if qc.get("schema") != QC_SCHEMA:
        raise ValueError(f"the pair QC file is not a {QC_SCHEMA} record")
    if qc.get("contact_metric") != CONTACT_METRIC:
        raise ValueError(f"ERROR[PAIR_QC] contact_metric is {qc.get('contact_metric')}, not {CONTACT_METRIC}; run pair_qc.py again")
    for name, sides in matrices.items():
        own = qc["pairs"].get(name)
        if own is None:
            raise ValueError(f"ERROR[PAIR_QC] {name} has no QC record")
        if own["status"] != "pass":
            raise ValueError(f"ERROR[PAIR_QC] {name}: {own['status']} ({'; '.join(own['reasons'])})")
        if any(sorted(own["matrices"][side]) != sorted(found) for side, found in sides.items()):
            raise ValueError(f"ERROR[PAIR_QC] {name} was checked on other matrices")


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
        wrong = ", ".join(chosen.index[chosen["role"].ne("tuning")])
        raise ValueError(f"ERROR[CALIBRATION_LEAK] only tuning pairs may set the null parameters, not {wrong}")
    if len(manifest) < MIN_TUNING_PAIRS:
        raise ValueError(f"ERROR[TUNING_PAIRS] {len(manifest)} tuning pairs, at least {MIN_TUNING_PAIRS} are needed")
    samples = sorted([*chosen["sample_a"], *chosen["sample_b"]])
    tuning = sample_kind(args.sample_units, samples)
    kind = target_kind(tuning, args.target_protocol, args.cross_protocol_waiver)
    folder, inputs, files = Path(args.manifest).resolve().parent, {}, []
    for row in manifest.itertuples(index=False):
        inputs[row.pair_id] = {name: [str(folder / part) for part in getattr(row, name).split(",") if part and part != "NA"]
                               for name in columns[1:]}
        for side in ("is_a", "is_b"):
            if len(inputs[row.pair_id][side]) != 1:
                raise ValueError(f"{row.pair_id}: {side} needs exactly one insulation table, "
                                 f"found {len(inputs[row.pair_id][side])}")
        if not inputs[row.pair_id]["meltron_tables"]:
            raise ValueError(f"{row.pair_id}: v3.1 takes its silent bins from Meltron, so its tables are needed")
        files += [{"pair_id": row.pair_id, "kind": kind_, "path": path, "sha256": sha256(path)}
                  for kind_, paths in inputs[row.pair_id].items() for path in paths]
    admit(json.loads(Path(args.pair_qc).read_text()), {
        name: {side: [own["sha256"] for own in files if (own["pair_id"], own["kind"]) == (name, f"cool_{side}")]
               for side in "ab"} for name in inputs})
    pairs = {name: eg.load_chromosomes(own["is_a"][0], own["is_b"][0], own["cool_a"], own["cool_b"],
                                       own["meltron_tables"], sizes) for name, own in inputs.items()}
    boundary = strength.BoundaryStrengthSettings()
    params, diagnostics, default = fit(pairs, boundary)
    # The gate of v3 is not used, so its warnings would only mislead.
    warnings = [text for text in diagnostics["warnings"] if "M_0" not in text]
    atomic_json({
        "schema": SCHEMA, "schema_version": SCHEMA_VERSION, "caller_mode": CALLER_V31, "pool_role": "tuning",
        "code_sha256": code_sha256(), **git_state(), "constants": locked_constants(), "params": asdict(params),
        "match": match_key(kind["species"], kind["protocol"], args.target_cis, location_source(params), boundary),
        "cross_protocol_waiver": args.cross_protocol_waiver, "tuning_protocols": [tuning["protocol"]],
        "target_protocol": kind["protocol"], "default_call": default, "diagnostics": diagnostics, "warnings": warnings, "chrom_sizes": sizes,
        "pair_ids": list(inputs), "exclusion_units": sorted(chosen["unit"]), "sample_ids": samples, "files": files,
        "pair_qc_sha256": sha256(args.pair_qc), "null_pairs_sha256": sha256(args.null_pairs),
        "sample_units_sha256": sha256(args.sample_units)}, args.out)
    print(f"t* = {default['call_threshold']:.4f}, max/median {default['max_over_median']:.3f}")
    if args.cross_protocol_waiver:
        print(f"[WARN] waiver {args.cross_protocol_waiver}: fitted on {tuning['protocol']}, for {kind['protocol']}")
    for warning in warnings:
        print(f"[WARN] {warning}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    command = commands.add_parser("fit-null", help="freeze null parameters and t* from external tuning pairs")
    command.add_argument("--manifest", required=True, help="as for ebmg_gls_caller.py fit-null; Meltron is mandatory")
    for option in ("--null-pairs", "--sample-units", "--chrom-sizes", "--out"):
        command.add_argument(option, required=True)
    command.add_argument("--pair-qc", required=True, help="output of pair_qc.py for these pairs and matrices")
    command.add_argument("--target-cis", required=True, type=int, help="D*, the cis contacts every sample was thinned to")
    command.add_argument("--target-protocol", help="protocol of the query; default: that of the tuning pairs")
    command.add_argument("--cross-protocol-waiver", metavar="ID", help="registered waiver that admits tuning pairs of another "
                         "protocol than --target-protocol; without it a mismatch is an error")
    command.set_defaults(run=run_fit_null)
    args = parser.parse_args(argv)
    args.run(args)


if __name__ == "__main__":
    main()
