"""Leakage-free KNN background: sample units, dynamic k, tiers and diagnostics."""

import hashlib
import json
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
# Depth and distance limits; provisional until the held-out null pairs are scored.
RHO_PASS, RHO_CONDITIONAL = (0.90, 1.10), (0.80, 1.25)
MAX_PAIR_RATIO = 1.10
R_PASS, R_CONDITIONAL = 1.5, 2.5
MAX_RELATIVE_ERROR = 0.01
TIERS = ("PASS", "CONDITIONAL", "FAIL")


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


# ── depth ────────────────────────────────────────────────────────────────────

def read_depth_table(path):
    """Depth of every matrix, indexed by sample_id. Depth belongs to a matrix, not to a sample,
    so it is not part of the sample unit table. Record paths are relative to the table."""
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing = [column for column in DEPTH_COLUMNS if column not in table.columns]
    if missing:
        raise ValueError(f"{path} missing columns: {', '.join(missing)}")
    table = table[list(DEPTH_COLUMNS)].copy()
    if table["sample_id"].duplicated().any():
        raise ValueError(f"{path} lists a sample more than once")
    for column in ("cis_contacts", "evaluable_mb"):
        table[column] = pd.to_numeric(table[column], errors="coerce")
        if not (np.isfinite(table[column]) & (table[column] > 0)).all():
            raise ValueError(f"{path}: {column} must be a positive number")
    table["is_merged"] = table["is_merged"].str.lower().map({"true": True, "false": False})
    if table["is_merged"].isna().any():
        raise ValueError(f"{path}: is_merged must be True or False")
    table["is_merged"] = table["is_merged"].astype(bool)
    table["depth_json"] = [str(Path(path).parent / record) if record else "" for record in table["depth_json"]]
    return table.set_index("sample_id")


def pair_density(depths, a, b):
    """Geometric mean of the cis contacts per evaluable Mb of two samples."""
    unknown = sorted({a, b} - set(depths.index))
    if unknown:
        raise ValueError(f"samples missing from the depth table: {', '.join(unknown)}")
    density = depths["cis_contacts"] / depths["evaluable_mb"]
    return float(np.sqrt(density[a] * density[b]))


def depth_ratio(depths, query_pair, background_pairs):
    """rho: density of the query pair over the median density of the distinct background pairs."""
    distinct = sorted({tuple(sorted(pair)) for pair in background_pairs})
    return pair_density(depths, *query_pair) / float(np.median([pair_density(depths, *pair) for pair in distinct]))


def depth_tier(rho):
    if rho is None or not np.isfinite(rho) or rho <= 0:
        raise ValueError(f"rho must be a positive finite number, got {rho}")
    rho = round(float(rho), 9)
    if RHO_PASS[0] <= rho <= RHO_PASS[1]:
        return "PASS"
    return "CONDITIONAL" if RHO_CONDITIONAL[0] <= rho <= RHO_CONDITIONAL[1] else "FAIL"


def depth_record_problems(depths, samples, target_cis):
    """Why the samples cannot enter a confirmatory run at this target depth, one text per fault."""
    problems = []
    for sample in samples:
        row = depths.loc[sample]
        if not row["depth_json"] or not Path(row["depth_json"]).is_file():
            problems.append(f"{sample}: no depth record")
            continue
        record = json.loads(Path(row["depth_json"]).read_text())
        table = {"sample_id": sample, **{key: row[key] for key in ("cis_contacts", "evaluable_mb", "is_merged")}}
        for key, value in table.items():
            same = record.get(key) == value if key in ("sample_id", "is_merged") else (
                record.get(key) is not None and np.isclose(record[key], value, rtol=1e-9, atol=0))
            if not same:
                problems.append(f"{sample}: {key} disagrees between the depth table and its record")
        if record.get("target_cis") != target_cis:
            problems.append(f"{sample}: target_cis is {record.get('target_cis')}, not {target_cis}")
        error = record.get("relative_error")
        if error is None or not abs(error) <= MAX_RELATIVE_ERROR:
            problems.append(f"{sample}: relative_error is {error}")
        if row["is_merged"]:
            problems.append(f"{sample}: pooled sample")
    return problems


def support_tier(*, background_tier, n_pairs, rho, pair_ratio, support, distance):
    """Worst tier of all checks and every reason for it.

    PASS means only that nothing here rules it out; the held-out null calibration decides.
    ``distance`` is None when no neighbours were searched. An unknown depth, or no query
    window with covariates, caps the tier.
    """
    found = []

    def add(tier, reason):
        if tier != "PASS":
            found.append((tier, reason))
    if background_tier == "FAIL":
        add("FAIL", "background is too small")
    add("PASS" if n_pairs >= PREFERRED_PAIRS else "CONDITIONAL" if n_pairs >= MIN_PAIRS else "FAIL",
        f"{n_pairs} background pairs")
    if rho is None:
        add("CONDITIONAL", "rho is unknown without a depth table")
    else:
        add(depth_tier(rho), f"rho={rho:.4g}")
    if pair_ratio is not None and round(pair_ratio, 9) > MAX_PAIR_RATIO:
        add("CONDITIONAL", f"pair_ratio={pair_ratio:.4g} between the query samples")
    if support["joint_in_box"] is None:
        add("CONDITIONAL", "no query windows with covariates")
    else:
        for covariate, share in support["in_box"].items():
            add("PASS" if share >= MIN_IN_BOX else "CONDITIONAL", f"{covariate} in_box={share:.4f}")
        joint = support["joint_in_box"]
        add("PASS" if joint >= MIN_JOINT_IN_BOX else "CONDITIONAL", f"joint_in_box={joint:.4f}")
    for name in ("R", "R_95") if distance is not None else ():
        ratio = distance[name]
        if ratio is None:
            add("CONDITIONAL", f"{name} is undefined")
        else:
            add("PASS" if ratio <= R_PASS else "CONDITIONAL" if ratio <= R_CONDITIONAL else "FAIL",
                f"{name}={ratio:.4g}")
    return max((tier for tier, _ in found), key=TIERS.index, default="PASS"), [reason for _, reason in found]
