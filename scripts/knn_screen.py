"""The KNN screen that decides which windows go on to Meltron.

The rule and its two settings live only here and in the candidate_screen block of
the configuration. The screen uses raw empirical p-values. It narrows the search
and makes no significance claim.
"""

from dataclasses import dataclass
from typing import Any, Mapping

import numpy as np
import pandas as pd

from cworld_is_config import ConfigError


PVALUE_SUFFIX = "_empirical_pvalue"
N_METRICS = 5
_KEYS = ("pvalue_threshold", "min_metrics")
_REPLACED_KEYS = (
    ("is_change", "raw_knn_pvalue_threshold", "candidate_screen.pvalue_threshold"),
    ("meltron", "min_significant", "candidate_screen.min_metrics"),
)


@dataclass(frozen=True)
class CandidateScreen:
    pvalue_threshold: float
    min_metrics: int

    def __post_init__(self):
        threshold, count = self.pvalue_threshold, self.min_metrics
        if (
            isinstance(threshold, bool) or not isinstance(threshold, (int, float))
            or not 0 < threshold <= 1
        ):
            raise ConfigError("candidate_screen.pvalue_threshold must be in (0, 1]")
        if (
            isinstance(count, bool) or not isinstance(count, int)
            or not 1 <= count <= N_METRICS
        ):
            raise ConfigError(
                f"candidate_screen.min_metrics must be an integer from 1 to {N_METRICS}"
            )


def reject_replaced_keys(config: Mapping[str, Any]) -> None:
    for section, old, new in _REPLACED_KEYS:
        if old in (config.get(section) or {}):
            raise ConfigError(f"{section}.{old} was replaced by {new}; remove the old key")


def parse_candidate_screen(config: Mapping[str, Any]) -> CandidateScreen:
    reject_replaced_keys(config)
    raw = config.get("candidate_screen")
    if not isinstance(raw, Mapping) or set(raw) != set(_KEYS):
        raise ConfigError(f"candidate_screen must contain exactly: {', '.join(_KEYS)}")
    return CandidateScreen(**raw)


def pvalue_columns(frame: pd.DataFrame) -> list[str]:
    columns = [c for c in frame.columns if str(c).endswith(PVALUE_SUFFIX)]
    if len(columns) != N_METRICS:
        raise ValueError(
            "KNN input must contain exactly five empirical P-value columns, "
            f"found {len(columns)}"
        )
    return columns


def check_pvalues(values) -> np.ndarray:
    """Return values as floats; NaN is allowed, anything else outside [0, 1] is not."""
    values = np.asarray(values, dtype=float)
    if ((values < 0) | (values > 1)).any():
        raise ValueError("empirical P-values must be missing or between 0 and 1")
    return values


def count_passing_metrics(frame: pd.DataFrame, threshold: float) -> pd.Series:
    """Count metrics with p strictly below the threshold; NaN never counts."""
    values = check_pvalues(frame[pvalue_columns(frame)])
    return pd.Series((values < threshold).sum(axis=1), index=frame.index)


def screen_mask(frame: pd.DataFrame, threshold: float, min_metrics: int) -> pd.Series:
    """Mark windows where at least min_metrics p-values are below the threshold."""
    screen = CandidateScreen(threshold, min_metrics)
    return count_passing_metrics(frame, screen.pvalue_threshold) >= screen.min_metrics


def count_tested_windows(frame: pd.DataFrame) -> int:
    """Count windows with at least one finite p-value."""
    values = check_pvalues(frame[pvalue_columns(frame)])
    return int(np.isfinite(values).any(axis=1).sum())
