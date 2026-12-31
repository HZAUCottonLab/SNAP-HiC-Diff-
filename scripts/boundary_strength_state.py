"""Boundary state of an IS-change summit from the change in boundary strength.

A lower insulation score (IS) means stronger insulation, so the strength of a
boundary is how far the IS at the summit lies below its flanks:

    BS(x) = median IS over the flanks (6-25 bins away, both sides, all scales)
            - median IS over the scales at x

The sign of the IS change alone is not a direction: inside a TAD the IS falls
when the whole signal flattens, although no boundary became stronger there.
"""

from collections.abc import Mapping
from dataclasses import dataclass
from math import isfinite

import numpy as np


BOUNDARY_STATE_COLUMNS = ("bs_a", "bs_b", "delta_bs", "direction_evaluable", "boundary_state")
STRENGTHENED = "strengthened_in_B"
WEAKENED = "weakened_in_B"
LOST = "lost_in_B"
GAINED = "gained_in_B"
BOTH = "boundary_in_both"
NONE = "not_at_boundary"
BOUNDARY_STATES = (STRENGTHENED, WEAKENED, LOST, GAINED, BOTH, NONE)

TAU = 0.1            # locked prior threshold on boundary depth
FLANK_NEAR = 6
FLANK_FAR = 25
MIN_SCALES = 8
MIN_FLANK_FINITE = 0.80


@dataclass(frozen=True)
class BoundaryStrengthSettings:
    tau: float = TAU
    delta: float = 0.05


def parse_boundary_strength(config):
    """Read is_change.boundary_strength; the caller and the verifier share it."""
    raw = config["is_change"].get("boundary_strength")
    if not isinstance(raw, Mapping) or set(raw) != {"tau", "delta_threshold"}:
        raise ValueError("is_change.boundary_strength must contain exactly tau and delta_threshold")
    for key, value in raw.items():
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not isfinite(value) or value < 0:
            raise ValueError(f"is_change.boundary_strength.{key} must be a finite nonnegative number")
    if raw["tau"] != TAU:
        raise ValueError(f"is_change.boundary_strength.tau is locked at {TAU}")
    return BoundaryStrengthSettings(float(raw["tau"]), float(raw["delta_threshold"]))


def _flanks(values, x):
    return (values[x - FLANK_FAR:x - FLANK_NEAR + 1],
            values[x + FLANK_NEAR:x + FLANK_FAR + 1])


def evaluable(values, x):
    """Whether bin x of a whole-chromosome (n_bins, n_scales) IS array has enough data."""
    if x - FLANK_FAR < 0 or x + FLANK_FAR > len(values) - 1:
        return False
    left, right = _flanks(values, x)
    return bool(np.isfinite(values[x]).sum() >= MIN_SCALES
                and np.isfinite(left).mean() >= MIN_FLANK_FINITE
                and np.isfinite(right).mean() >= MIN_FLANK_FINITE)


def boundary_strength(values, x):
    flank = np.concatenate(_flanks(values, x))
    centre = values[x]
    return float(np.median(flank[np.isfinite(flank)]) - np.median(centre[np.isfinite(centre)]))


def classify_state(bs_a, bs_b, is_evaluable, tau=TAU, delta=BoundaryStrengthSettings.delta):
    """Return ``(boundary_state, insulation_direction)``.

    The delta test comes before gained and lost, so that jitter across tau
    (0.099 to 0.101) is not reported as a new boundary.
    """
    if not is_evaluable or (bs_a < tau and bs_b < tau):
        return NONE, ""
    change = bs_b - bs_a
    if abs(change) <= delta:
        return BOTH, ""
    if bs_a < tau:
        return GAINED, "stronger_in_B"
    if bs_b < tau:
        return LOST, "weaker_in_B"
    return (STRENGTHENED, "stronger_in_B") if change > 0 else (WEAKENED, "weaker_in_B")


def blank_state():
    """The row of a locus without a summit, or without enough data in one sample."""
    return {"bs_a": np.nan, "bs_b": np.nan, "delta_bs": np.nan, "direction_evaluable": False,
            "boundary_state": NONE, "insulation_direction": ""}


def summit_state(is_a, is_b, x, tau=TAU, delta=BoundaryStrengthSettings.delta):
    """Strength columns and direction of the locus whose summit is in bin x."""
    if not (evaluable(is_a, x) and evaluable(is_b, x)):
        return blank_state()
    bs_a, bs_b = boundary_strength(is_a, x), boundary_strength(is_b, x)
    state, direction = classify_state(bs_a, bs_b, True, tau, delta)
    return {"bs_a": bs_a, "bs_b": bs_b, "delta_bs": bs_b - bs_a, "direction_evaluable": True,
            "boundary_state": state, "insulation_direction": direction}
