"""Where the excess of native 4 kb calls 20-40 kb from a gap sits. Read only, never a verdict.

Every evaluable 4 kb bin gets one level of each factor, and the calls are compared with a uniform placement among the evaluable bins
of their own chromosome, as in gap_evaluator. The levels of a factor are disjoint, so their excess adds up to that of the zone.

  zone            within_20kb, ring_20_40kb, beyond_40kb of a bin without ICE weight in A or B (near_gap of gap_evaluator)
  gap_kind        nearest run of such bins: shared (every bin missing in both), A_only, B_only, or mixed
  gap_ice_ratio   |log2(weight A / weight B)|, each relative to its chromosome median, mean of the 5 bins next to that run
  local_ice_ratio the same over the bin itself and 5 bins on both sides
  local_coverage  mean log2 coverage of both samples over the same 11 bins, 0 is the chromosome median

beyond_40kb is the control: a weight ratio or a coverage that explains the excess has to show it there as well. An excess that stays
in the ring at equal ratio and coverage comes from the gap itself. Weights are those of the matched matrices that define the gaps.
"""
import numpy as np
import pandas as pd

from benchmark import gap_evaluator as gap

NEXT = 5                                   # bins, the reach of the flank next to the centre
RATIOS = (0.25, 0.5, 1.0)                  # log2 units
COVERAGES = (-1.0, -0.5, 0.0, 0.5)
ZONES = ("within_20kb", "ring_20_40kb", "beyond_40kb")
COLUMNS = ["zone", "factor", "level", "units", "calls", "expected", "obs_exp", "excess"]


def _window_mean(track, first, last):
    """Mean of the finite values of track[first:last] for arrays of bounds; NaN where there is none."""
    good = np.isfinite(track)
    total, count = (np.concatenate([[0], np.cumsum(part)]) for part in (np.where(good, track, 0.0), good))
    first, last = np.clip(first, 0, len(track)), np.clip(last, 0, len(track))
    number = count[last] - count[first]
    return np.divide(total[last] - total[first], number, out=np.full(len(first), np.nan), where=number > 0)


def _levels(values, edges):
    names = [f"<{edges[0]:g}", *(f"{low:g}..{high:g}" for low, high in zip(edges, edges[1:])), f">={edges[-1]:g}"]
    return np.where(np.isfinite(values), np.array(names)[np.searchsorted(edges, values, side="right")], "unknown")


def _nearest(missing_a, missing_b, bins):
    """(kind of the nearest gap run, its edge that faces each bin, side of the bin: -1 left of the run, 1 right)."""
    union, count = missing_a | missing_b, len(missing_a)
    edges = np.flatnonzero(np.diff(np.concatenate([[False], union, [False]])))
    if not len(edges):
        return np.full(len(bins), "none"), np.zeros(len(bins), int), np.ones(len(bins), int)
    first, last = edges[::2], edges[1::2] - 1          # inclusive
    both, a, b = (np.concatenate([[0], np.cumsum(part)]) for part in (missing_a & missing_b, missing_a, missing_b))
    inside = lambda total: total[last + 1] - total[first]
    length = last - first + 1
    kinds = np.select([inside(both) == length, inside(b) == 0, inside(a) == 0], ["shared", "A_only", "B_only"], "mixed")
    after = np.searchsorted(first, bins)               # first run that starts at or right of the bin
    left, right = np.clip(after - 1, 0, None), np.clip(after, None, len(first) - 1)
    to_left = np.where(after > 0, bins - last[left], count)
    to_right = np.where(after < len(first), first[right] - bins, count)
    use_left = to_left <= to_right
    return kinds[np.where(use_left, left, right)], np.where(use_left, last[left], first[right]), np.where(use_left, 1, -1)


def unit_levels(coverage_a, coverage_b, bins):
    """Zone and level of every factor of the 4 kb bins of one chromosome. Coverage is log2(1 / weight), NaN without weight."""
    missing = np.isnan(coverage_a), np.isnan(coverage_b)
    size, centres = gap.BASE_BP, bins * gap.BASE_BP + gap.BASE_BP // 2
    near = [gap.near_gap(missing[0] | missing[1], centres, size, flank) for flank in (20_000, 40_000)]
    kind, edge, side = _nearest(*missing, bins)
    first = np.where(side > 0, edge + 1, edge - NEXT)
    ratio = coverage_b - coverage_a                    # = log2(weight A / weight B)
    beside = np.abs(_window_mean(ratio, first, first + NEXT))
    local = np.abs(_window_mean(ratio, bins - NEXT, bins + NEXT + 1))
    depth = _window_mean(0.5 * (coverage_a + coverage_b), bins - NEXT, bins + NEXT + 1)
    zone = np.select(near, ZONES[:2], ZONES[2])
    return pd.DataFrame({"zone": zone, "all": "all", "gap_kind": kind, "gap_ice_ratio": _levels(beside, RATIOS),
                         "local_ice_ratio": _levels(local, RATIOS), "local_coverage": _levels(depth, COVERAGES)})


def attribute(calls, units, coverage_a, coverage_b, sizes):
    """Observed and expected calls per zone, factor and level of one call set at 4 kb."""
    parts = []
    for chrom in sizes:
        bins = np.unique(units.loc[units["chrom"].eq(chrom), "start"].to_numpy() // gap.BASE_BP)
        at = calls.loc[calls["chrom"].eq(chrom), "point_bp"].to_numpy() // gap.BASE_BP
        if not np.isin(at, bins).all():
            raise ValueError(f"a call on {chrom} lies outside the evaluable bins")
        if len(bins):
            found = np.bincount(np.searchsorted(bins, at), minlength=len(bins))
            parts.append(unit_levels(coverage_a[chrom], coverage_b[chrom], bins).assign(
                calls=found, expected=len(at) / len(bins)))
    table, rows = pd.concat(parts, ignore_index=True), []
    for factor in ("all", "gap_kind", "gap_ice_ratio", "local_ice_ratio", "local_coverage"):
        for (zone, level), own in table.groupby(["zone", factor]):
            if zone == ZONES[2] and factor.startswith("gap_"):
                continue                               # no gap is close enough to matter
            observed, expected = int(own["calls"].sum()), float(own["expected"].sum())
            rows.append((zone, factor, level, len(own), observed, expected, observed / expected if expected else np.nan, observed - expected))
    return pd.DataFrame(rows, columns=COLUMNS)


def split_job(job):
    """One query: ``call_sets`` is {arm: (default calls, evaluable bins)} at native_4kb. The matrices are read once."""
    from ebmg_gls_caller import _sample_coverage
    gate, split, matched, sizes, call_sets = job
    coverage = [_sample_coverage([f"{matched}/{side}.mcool::resolutions/{gap.BASE_BP}"], sizes) for side in "AB"]
    return pd.concat([attribute(calls, units, *coverage, sizes).assign(gate=gate, split=split, arm=arm)
                      for arm, (calls, units) in call_sets.items()], ignore_index=True)
