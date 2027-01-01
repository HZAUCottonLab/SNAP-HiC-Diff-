#!/usr/bin/env python3
"""Check R5 of contract v1.3.0: are default calls enriched beside gaps by more than 1.5 times?

    0 < E < 5    exact one-sided Poisson test of H0: fold <= 1.5, p = P(Pois(1.5 E) >= O), Holm at 0.05
    E >= 5       unchanged: the 95% block-bootstrap interval of O/E lies above 1.5

The Holm family is fixed before any call is counted: EVERY cell 0 < E < 5 of one gate and one track, over its splits,
primary tiers, flanks, operating points and domains. A cell without a hit stays in the family with p = 1.

GRID lists every cell that a gate has to hold. The table is compared with it before anything else: a cell, split or track
that is missing, unknown or listed twice is ERROR[R5_GRID], because a smaller family would be a weaker test.

    scope external       a 20 kb tool: track unified_20kb alone
    scope snap_upgrade   a caller of SNAP-HiC-Diff: gates R and U1 need native_4kb as well; gate U2 never had that track

A passed test of few expected calls says little, so every exact cell also shows, at the first Holm step (0.05 / m):
the smallest count that would fail, the power at a true fold of 3, and the fold that is found with a power of 0.80.

    r5_exact.py evaluation/gap_enrichment.tsv --gate U1 --scope snap_upgrade --out r5.tsv
"""
import argparse
from itertools import product
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import gammaincinv
from scipy.stats import poisson

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

PRIMARY_TIERS = ("G1_sequence", "G2_mappability", "G3_raw_zero", "G4_ice_nan", "G1_4_union")
UNIFIED, NATIVE = "unified_20kb", "native_4kb"
ALPHA, NULL_FOLD, EXACT_BELOW = 0.05, 1.5, 5.0
POWER_FOLD, MIN_POWER = 3.0, 0.80
KEY = ["split", "track", "tier", "flank_bp", "operating_point", "domain"]
SUB_TIERS = tuple(f"{tier}.{part}" for tier in ("G3_raw_zero", "G4_ice_nan") for part in ("A_only", "B_only", "both"))    # shown, not judged
FLANKS = (0, 20_000, 40_000)
_BOTH, _FPR = ("v3_1", "v3_1d"), ("default", "top_200", "equal_fpr_0.005")
GRID = {          # {gate: {track: (splits, operating points, domains)}}, fixed in contract v3_2_validation.R5.grid
    "R": {UNIFIED: (("call_rep1", "call_rep2", "null"), _FPR, _BOTH), NATIVE: (("call_rep1", "call_rep2", "null"), ("default",), ("v3_1",))},
    "U1": {UNIFIED: (("K562", "HAP1"), ("default",), _BOTH), NATIVE: (("K562", "HAP1"), ("default",), ("v3_1",))},
    "U2": {UNIFIED: (("call_rep1", "null"), _FPR, _BOTH)},
}
SCOPES = ("external", "snap_upgrade")
ROLES = {UNIFIED: "gate", NATIVE: "snap_internal_upgrade"}


def tracks_of(gate, scope):
    if gate not in GRID or scope not in SCOPES:
        raise ValueError(f"ERROR[R5_GRID] no grid for gate {gate} and scope {scope}")
    return [track for track in GRID[gate] if track == UNIFIED or scope == "snap_upgrade"]


def expected_keys(gate, scope, tiers=PRIMARY_TIERS):
    """Every cell that the table of this gate has to hold, in the order of KEY."""
    return {(split, track, tier, flank, point, domain) for track in tracks_of(gate, scope)
            for split, point, domain in product(*GRID[gate][track]) for tier in tiers for flank in FLANKS}


def check_grid(rows, gate, scope):
    """The primary-tier rows, once they are exactly the declared grid. Expected counts are not looked at here."""
    absent = [name for name in KEY if name not in rows.columns]
    if absent:
        raise ValueError(f"ERROR[R5_GRID] gate {gate}: the table has no column {', '.join(absent)}")
    if rows[KEY].isna().any().any():
        raise ValueError(f"ERROR[R5_GRID] gate {gate}: a key is missing; a split called null must be read as text")
    keys = pd.Series(list(rows[KEY].itertuples(index=False, name=None)), index=rows.index, dtype=object)
    expected, shown = expected_keys(gate, scope), expected_keys(gate, scope, SUB_TIERS)
    problems = {"missing": expected - set(keys), "unexpected": set(keys) - expected - shown, "listed twice": set(keys[keys.duplicated()])}
    text = [f"{len(cells)} {name}, first {sorted(cells, key=str)[0]}" for name, cells in problems.items() if cells]
    if text:
        raise ValueError(f"ERROR[R5_GRID] gate {gate}, scope {scope}: {'; '.join(text)}")
    return rows[rows["tier"].isin(PRIMARY_TIERS)].reset_index(drop=True)


def holm(p):
    """Holm-adjusted p-values in the order given."""
    p = np.asarray(p, dtype=float)
    order, adjusted = np.argsort(p, kind="stable"), np.empty(len(p))
    adjusted[order] = np.minimum(1.0, np.maximum.accumulate((len(p) - np.arange(len(p))) * p[order]))
    return adjusted


def critical_count(expected, alpha):
    """Smallest O with P(Pois(1.5 E) >= O) <= alpha."""
    count = int(poisson.isf(alpha, NULL_FOLD * expected))
    while poisson.sf(count - 1, NULL_FOLD * expected) > alpha:
        count += 1
    while count > 0 and poisson.sf(count - 2, NULL_FOLD * expected) <= alpha:
        count -= 1
    return count


def _judge_track(rows):
    """The exact test and the verdict (pass or fail) of one complete track; judge_gate has checked the grid."""
    observed, expected = rows["observed"].to_numpy(int), rows["expected"].to_numpy(float)
    if not np.isfinite(expected).all() or ((expected <= 0) & (observed > 0)).any():
        raise ValueError("ERROR[R5_DOMAIN] calls were counted where none can be expected")
    exact = (expected > 0) & (expected < EXACT_BELOW)
    size = int(exact.sum())
    columns = {name: np.full(len(rows), np.nan) for name in ("p_exact", "p_holm", "critical_count", "power_at_3x", "min_detectable_fold")}
    if size:
        at = expected[exact]
        columns["p_exact"][exact] = poisson.sf(observed[exact] - 1, NULL_FOLD * at)
        columns["p_holm"][exact] = holm(columns["p_exact"][exact])
        count = np.array([critical_count(value, ALPHA / size) for value in at])
        columns["critical_count"][exact] = count
        columns["power_at_3x"][exact] = poisson.sf(count - 1, POWER_FOLD * at)
        columns["min_detectable_fold"][exact] = gammaincinv(count, MIN_POWER) / at       # P(Pois(x) >= c) = gammainc(c, x)
    low = rows["obs_exp_ci_low"].to_numpy(float)
    large = expected >= EXACT_BELOW
    if (large & (observed > 0) & ~np.isfinite(low)).any():
        raise ValueError("ERROR[R5_INTERVAL] a cell with at least 5 expected calls has no interval")
    failed = np.where(exact, columns["p_holm"] <= ALPHA, large & (low > NULL_FOLD))
    method = np.select([exact, large], ["exact_poisson_holm", "block_bootstrap"], "no_expectation")
    return rows.assign(method=method, family_size=size, **columns,
                       low_power=exact & (np.nan_to_num(columns["power_at_3x"]) < MIN_POWER),
                       verdict=np.where(failed, "fail", "pass"))


def judge_gate(rows, gate, scope):
    """All tracks of one gate. native_4kb is the internal upgrade gate of SNAP callers, never a rule for 20 kb tools."""
    rows = check_grid(rows, gate, scope)
    return pd.concat([_judge_track(rows[rows["track"].eq(track)].reset_index(drop=True)).assign(role=ROLES[track])
                      for track in tracks_of(gate, scope)], ignore_index=True)


def summary(judged):
    """{cells, exact_family, failed, low_power} of judged rows; low_power cells passed without much evidence."""
    return {"cells": len(judged), "exact_family": int(judged["family_size"].iloc[0]), "failed": int(judged["verdict"].eq("fail").sum()),
            "low_power": int(judged["low_power"].sum())}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("table", help="gap_enrichment.tsv of one whole gate")
    parser.add_argument("--gate", required=True, choices=list(GRID))
    parser.add_argument("--scope", required=True, choices=SCOPES)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    from benchmark import schema
    if Path(args.out).exists():
        parser.error(f"{args.out} exists already")
    rows = schema.read_table(args.table).drop(columns=["verdict", "judged"], errors="ignore")
    schema.write_table(judge_gate(rows, args.gate, args.scope), args.out)


if __name__ == "__main__":
    main()
