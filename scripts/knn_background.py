"""Leakage-free KNN background: sample units, dynamic k, tiers and diagnostics."""

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.neighbors import BallTree


SAMPLE_UNIT_COLUMNS = ("sample_id", "exclusion_unit", "species", "protocol", "bio_rep", "library_ids")
DEPTH_COLUMNS = ("sample_id", "cis_contacts", "evaluable_mb", "is_merged", "depth_json")
COVARIATES = ("EC", "IB", "SP")
MIN_WINDOWS = 50_000
MIN_WINDOWS_OVER_K = 50
MIN_PAIRS = 3
PREFERRED_PAIRS = 6
MAX_DROPPED_FRACTION = 0.20
MIN_IN_BOX = 0.95
MIN_JOINT_IN_BOX = 0.90
REFERENCE_WINDOWS = 2000


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def dynamic_k(n, cap=10_000):
    """min(cap, max(1000, floor(0.02 * n))), in integers."""
    return min(cap, max(1000, n // 50))


def background_tier(n_valid, k, n_pairs):
    """FAIL or CONDITIONAL. PASS also needs the held-out null calibration, which
    is not available when one comparison is scored."""
    enough = (n_valid >= MIN_WINDOWS and n_valid >= MIN_WINDOWS_OVER_K * k
              and n_pairs >= MIN_PAIRS)
    return "CONDITIONAL" if enough else "FAIL"


def _sample_unit_table(path):
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing = [column for column in SAMPLE_UNIT_COLUMNS if column not in table.columns]
    if missing:
        raise ValueError(f"{path} missing columns: {', '.join(missing)}")
    if table[["sample_id", "exclusion_unit"]].eq("").any(axis=None):
        raise ValueError(f"{path} has a blank sample_id or exclusion_unit")
    repeated = sorted(table.loc[table["sample_id"].duplicated(), "sample_id"].unique())
    if repeated:
        raise ValueError(f"{path} lists samples more than once: {', '.join(repeated)}")
    return table


def read_sample_units(path):
    """Return {sample_id: exclusion_unit}; names are looked up, never parsed."""
    table = _sample_unit_table(path)
    return dict(zip(table["sample_id"], table["exclusion_unit"]))


def merged_samples(path):
    """Samples that pool several replicates (bio_rep is 'merged')."""
    table = _sample_unit_table(path)
    return set(table.loc[table["bio_rep"].eq("merged"), "sample_id"])


def units_for(units, samples):
    """Sorted unique exclusion units of the samples."""
    unknown = sorted({str(sample) for sample in samples if sample not in units})
    if unknown:
        raise ValueError(f"samples missing from the sample unit table: {', '.join(unknown)}")
    return sorted({units[sample] for sample in samples})


def exclude_units(background, units, excluded):
    """Drop every row with either sample in an excluded unit.

    Returns the kept rows and the number of rows removed per unit. A row whose
    two samples belong to two excluded units counts under both.
    """
    unknown = sorted(set(excluded).difference(units.values()))
    if unknown:
        raise ValueError(f"excluded units missing from the sample unit table: {', '.join(unknown)}")
    units_for(units, pd.unique(background[["sample_a", "sample_b"]].to_numpy().ravel()))
    unit_a, unit_b = background["sample_a"].map(units), background["sample_b"].map(units)
    removed = {unit: int((unit_a.eq(unit) | unit_b.eq(unit)).sum()) for unit in sorted(set(excluded))}
    keep = ~(unit_a.isin(excluded) | unit_b.isin(excluded))
    return background.loc[keep].reset_index(drop=True), removed


def support_domain(query, background):
    """Share of query windows inside the background 1%-99% range.

    The three covariates decide support one by one; the joint share is reported
    beside them. Windows with a missing covariate get no p-value and are left out.
    """
    values = query[list(COVARIATES)].to_numpy(dtype=float)
    values = values[np.isfinite(values).all(axis=1)]
    low, high = np.percentile(background[list(COVARIATES)].to_numpy(dtype=float), [1, 99], axis=0)
    inside = (values >= low) & (values <= high)
    known = len(values) > 0
    shares = {c: float(inside[:, i].mean()) if known else None for i, c in enumerate(COVARIATES)}
    joint = float(inside.all(axis=1).mean()) if known else None
    return {
        "n_query": len(values),
        "quantile_box": {c: [float(low[i]), float(high[i])] for i, c in enumerate(COVARIATES)},
        "in_box": shares,
        "joint_in_box": joint,
        "thresholds": {"covariate": MIN_IN_BOX, "joint_in_box": MIN_JOINT_IN_BOX},
        "meets_covariates": all(share >= MIN_IN_BOX for share in shares.values()) if known else None,
        "meets_joint": joint >= MIN_JOINT_IN_BOX if known else None,
    }


def leave_one_out_medians(features, k, size=REFERENCE_WINDOWS):
    """Median distance from background windows to their k nearest other windows."""
    n = len(features)
    rows = np.arange(n)
    if n > size:
        rows = np.sort(np.random.default_rng(0).choice(n, size, replace=False))
    k = min(k, n - 1)
    distances, _ = BallTree(features, metric="euclidean").query(features[rows], k=k + 1)
    return np.median(distances[:, 1:], axis=1)   # column 0 is the window itself


def distance_ratios(query_medians, reference_medians):
    """R compares the medians of the per-window KNN distances, R_95 their 95th percentiles."""
    query_medians = np.asarray(query_medians, dtype=float)
    query_medians = query_medians[np.isfinite(query_medians)]
    result = {}
    for name, quantile in (("R", 50), ("R_95", 95)):
        reference = float(np.percentile(reference_medians, quantile))
        observed = float(np.percentile(query_medians, quantile)) if len(query_medians) else None
        result[f"query_p{quantile}"], result[f"background_p{quantile}"] = observed, reference
        result[name] = observed / reference if observed is not None and reference > 0 else None
    return result
