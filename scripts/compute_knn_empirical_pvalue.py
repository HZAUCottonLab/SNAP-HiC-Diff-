#!/usr/bin/env python3
# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-02（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 按EC、IB、SP匹配近邻背景，计算五种差异指标的经验概率与匹配诊断量。
# 使用说明: 经验概率采用(count+1)/(k+1)；背景按分辨率、窗口bin数和步长匹配。

"""
KNN-based empirical P-value computation for window pair metrics.

Usage:
    python scripts/compute_knn_empirical_pvalue.py \
        --comparison H1398_vs_L134 \
        --input results/window_compare/H1398_vs_L134/H1398_vs_L134_window_pair_metrics.tsv \
        --background /share/home/xhhuang24/project/PanTE/background_pool/results/window_compare/HiC_window_background.tsv \
        --config config/config.yaml --resolution-bp 4000 --window-bins 25 --step-bins 5 \
        --sample-units config/benchmark_sample_units.tsv --exclude-accessions H1398,L134 \
        --background-json results/knn_empirical_pvalue/H1398_vs_L134/H1398_vs_L134.background.json \
        --out results/knn_empirical_pvalue/H1398_vs_L134/H1398_vs_L134_knn_enriched.tsv \
        --log logs/knn_empirical_pvalue/H1398_vs_L134/knn_empirical_pvalue.log
"""

import argparse
import json
import os
import re
import tempfile
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from joblib import Parallel, delayed
from sklearn.neighbors import BallTree

from knn_background import (
    COVARIATES,
    MAX_DROPPED_FRACTION,
    MAX_PAIR_RATIO,
    background_tier,
    depth_ratio,
    depth_record_problems,
    depth_tier,
    distance_ratios,
    dynamic_k,
    exclude_units,
    leave_one_out_medians,
    merged_samples,
    read_depth_table,
    read_sample_units,
    sha256,
    support_domain,
    support_tier,
    units_for,
)

warnings.filterwarnings("ignore", category=FutureWarning)


SCALE_COLUMNS = [
    "resolution_bp",
    "window_bins",
    "window_size_bp",
    "step_bins",
    "step_size_bp",
]
WINDOW_COLUMNS = ["chrom", "window_id", "window_start", "window_end", "comparison"]
# Read here and written unchanged, so that shallow windows stay visible downstream.
PASS_THROUGH_COLUMNS = ["joint_valid_fraction"]
BACKGROUND_COLUMNS = [
    *COVARIATES, "MSE", "SSIM", "Spearman", "tw_statistic", "tw_pvalue", "NCC",
]


def attach_scale_metadata(frame, resolution_bp, window_bins, step_bins):
    values = (resolution_bp, window_bins, step_bins)
    if any(type(value) is not int or value <= 0 for value in values):
        raise ValueError("resolution_bp, window_bins, and step_bins must be positive integers")
    result = frame.copy()
    result["resolution_bp"] = resolution_bp
    result["window_bins"] = window_bins
    result["window_size_bp"] = resolution_bp * window_bins
    result["step_bins"] = step_bins
    result["step_size_bp"] = resolution_bp * step_bins
    return result


def empty_knn_output(query_df, score_cols):
    result = query_df[[*SCALE_COLUMNS, *WINDOW_COLUMNS, *PASS_THROUGH_COLUMNS]].copy()
    for column in ("knn_valid_k", "knn_dist_median", "knn_dist_max"):
        result[column] = pd.Series(index=result.index, dtype=float)
    for score in score_cols:
        result[f"{score}_empirical_pvalue"] = pd.Series(
            index=result.index, dtype=float
        )
        result[f"bg_{score}_median"] = pd.Series(index=result.index, dtype=float)
    return result


def atomic_tsv(frame, output):
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(
        dir=output.parent, prefix=f".{output.name}.", suffix=".tmp"
    )
    os.close(descriptor)
    try:
        frame.to_csv(temporary, sep="\t", index=False)
        os.replace(temporary, output)
    except BaseException:
        Path(temporary).unlink(missing_ok=True)
        raise


def log(msg, log_file):
    print(msg)
    if log_file:
        with open(log_file, "a") as f:
            f.write(f"{msg}\n")


def derive_scores(df, derive_configs):
    """Derive score columns: a column name, ``1 - column``, or the capped log p."""
    df = df.copy()
    for col, formula in derive_configs.items():
        formula = formula.strip()
        complement = re.fullmatch(r"1 - (\w+)", formula)
        if formula in df.columns:
            df[col] = df[formula]
        elif complement and complement[1] in df.columns:
            df[col] = 1.0 - df[complement[1]]
        elif formula == "-log10(max(tw_pvalue, 1e-30))":
            df[col] = -np.log10(np.maximum(df["tw_pvalue"], 1e-30))
        else:
            raise ValueError(f"derive_scores: cannot evaluate {col} = {formula!r}")
    return df


def robust_scaler_fit(data):
    """Fit robust scaler: median + IQR."""
    med = np.nanmedian(data)
    q75, q25 = np.nanpercentile(data, [75, 25])
    iqr = q75 - q25
    return med, iqr


def robust_scaler_transform(data, med, iqr):
    """Transform using fitted scaler."""
    if iqr == 0:
        return np.zeros_like(data, dtype=float)
    return (data - med) / iqr


def _knn_query_chunk(chunk_features, bg_features, knn_k):
    """Run BallTree.query on one chunk of query features.
    
    Each loky worker builds its own BallTree from bg_features, so we avoid
    passing the large tree object across process boundaries as an argument.
    Instead bg_features is captured via closure in the parent scope and each
    worker gets its own copy when the subprocess is forked/spawned.
    """
    tree = BallTree(bg_features, metric="euclidean")
    dists, indices = tree.query(chunk_features, k=knn_k)
    return dists, indices


def _one_window(indices, distances, position, bg_scores, query_scores):
    """Empirical p-values and background medians of one window with finite covariates."""
    k = len(indices)
    row = {
        "knn_valid_k": k,
        "knn_dist_median": float(np.median(distances)),
        "knn_dist_max": float(distances[-1]),
    }
    for col, background in bg_scores.items():
        neighbours, value = background[indices], query_scores[col][position]
        # A comparison with NaN is always false and would give the smallest p.
        row[f"{col}_empirical_pvalue"] = (
            (int(np.sum(neighbours >= value)) + 1) / (k + 1) if np.isfinite(value) else np.nan
        )
        row[f"bg_{col}_median"] = float(np.median(neighbours))
    return row


def _result_columns(score_cols):
    columns = ["knn_valid_k", "knn_dist_median", "knn_dist_max"]
    for col in score_cols:
        columns += [f"{col}_empirical_pvalue", f"bg_{col}_median"]
    return columns


def _blank_results(n_windows, score_cols):
    result = pd.DataFrame(np.nan, index=range(n_windows), columns=_result_columns(score_cols))
    result["knn_valid_k"] = 0
    return result


def finite_covariates(frame):
    return np.isfinite(frame[list(COVARIATES)].to_numpy(dtype=float)).all(axis=1)


def scaled_features(frame, bg_df, log_file=None):
    """Covariates scaled by the background median and IQR."""
    columns = []
    for name in COVARIATES:
        med, iqr = robust_scaler_fit(bg_df[name].values)
        log(f"[INFO] {name}  median={med:.6f}, IQR={iqr:.6f}", log_file)
        columns.append(robust_scaler_transform(frame[name].values, med, iqr))
    return np.column_stack(columns)


def compute_knn_pvalues(query_df, bg_df, knn_k, n_jobs, score_cols, log_file):
    """Compute KNN-based empirical P-values, parallelised by window.

    The background must be complete. Query rows with a missing covariate keep
    their place and get no neighbours and no p-values.
    """
    result = _blank_results(len(query_df), score_cols)
    usable = np.flatnonzero(finite_covariates(query_df))
    log(f"[INFO] {len(query_df) - len(usable)} of {len(query_df)} windows lack a covariate", log_file)
    if len(usable) == 0:
        return result

    bg_features = scaled_features(bg_df, bg_df, log_file)
    query_features = scaled_features(query_df.iloc[usable], bg_df)
    log(f"[INFO] BallTree feature matrix: n={len(bg_features)}, k={knn_k}", log_file)

    # Parallel KNN query: chunk windows and dispatch to loky workers
    n_windows = len(usable)
    chunk_size = max(1, n_windows // n_jobs)
    n_chunks = max(1, (n_windows + chunk_size - 1) // chunk_size)
    log(
        f"[INFO] Parallel KNN query: {n_windows} windows in {n_chunks} chunks "
        f"(~{chunk_size}/chunk) with {n_jobs} loky workers...",
        log_file,
    )
    chunk_results = Parallel(n_jobs=n_jobs, backend="loky", max_nbytes="1G")(
        delayed(_knn_query_chunk)(query_features[i : i + chunk_size], bg_features, knn_k)
        for i in range(0, n_windows, chunk_size)
    )
    all_dists = np.vstack([r[0] for r in chunk_results])
    all_indices = np.vstack([r[1] for r in chunk_results])
    log(f"[INFO] KNN query done. result shape: dists={all_dists.shape}, indices={all_indices.shape}", log_file)

    # Shared numpy arrays for thread workers
    bg_scores = {col: bg_df[col].values for col in score_cols}
    query_scores = {col: query_df[col].values for col in score_cols}
    log(f"[INFO] Computing per-window p-values with {n_jobs} threads...", log_file)
    rows = Parallel(n_jobs=n_jobs, backend="threading")(
        delayed(_one_window)(all_indices[i], all_dists[i], position, bg_scores, query_scores)
        for i, position in enumerate(usable)
    )
    log("[INFO] Parallel p-value computation done.", log_file)
    filled = pd.DataFrame(rows, index=usable)
    return filled.reindex(range(len(query_df))).fillna({"knn_valid_k": 0}).astype(
        {"knn_valid_k": int})[list(result.columns)]


def compute_global_pvalues(query_df, bg_df, score_cols):
    """Every background window is a neighbour; there is no covariate matching."""
    result = _blank_results(len(query_df), score_cols)
    usable, n = finite_covariates(query_df), len(bg_df)
    result.loc[usable, "knn_valid_k"] = n
    for col in score_cols:
        ordered = np.sort(bg_df[col].to_numpy(dtype=float))
        values = query_df[col].to_numpy(dtype=float)
        scored = usable & np.isfinite(values)
        at_least = n - np.searchsorted(ordered, values[scored], side="left")
        result.loc[scored, f"{col}_empirical_pvalue"] = (at_least + 1) / (n + 1)
        result.loc[usable, f"bg_{col}_median"] = float(np.median(ordered))
    return result


def atomic_json(data, output):
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_name(f".{output.name}.{os.getpid()}.tmp")
    try:
        temporary.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")
        os.replace(temporary, output)
    finally:
        temporary.unlink(missing_ok=True)


def _require(frame, columns, label):
    missing = sorted(set(columns).difference(frame.columns))
    if missing:
        raise ValueError(f"{label} missing columns: {', '.join(missing)}")


def prepare_background(args, query_df, knn_cfg):
    """Exclude, drop incomplete rows and grade. Returns the rows, their audit, faults and sample pairs."""
    mode = knn_cfg.get("background_mode", "knn")
    if mode not in ("knn", "global_null"):
        raise ValueError("knn_empirical_pvalue.background_mode must be knn or global_null")
    units = read_sample_units(args.sample_units)
    excluded = sorted({unit.strip() for unit in args.exclude_accessions.split(",") if unit.strip()})
    query_units = units_for(units, pd.unique(query_df[["sample_a", "sample_b"]].to_numpy().ravel()))
    not_excluded = sorted(set(query_units).difference(excluded))
    if not_excluded and not args.allow_overlap:
        raise ValueError(
            f"query units must be listed in --exclude-accessions: {', '.join(not_excluded)}")

    table = pd.read_csv(args.background, sep="\t")
    _require(table, [*BACKGROUND_COLUMNS, "sample_a", "sample_b"], "Background")
    # Exclusion comes first: neither the scaler nor the tree may see the excluded rows.
    table, removed = exclude_units(table, units, excluded)
    samples = table[["sample_a", "sample_b"]]
    remaining = units_for(units, pd.unique(samples.to_numpy().ravel()))
    overlap = sorted(set(remaining).intersection(query_units))
    if overlap and not args.allow_overlap:
        raise ValueError(f"background still shares units with the query: {', '.join(overlap)}")

    n_rows = len(table)
    complete = table[BACKGROUND_COLUMNS].replace([np.inf, -np.inf], np.nan).notna().all(axis=1)
    pairs = {tuple(sorted(pair)) for pair in
             samples[complete].drop_duplicates().itertuples(index=False, name=None)}
    background = derive_scores(
        table.loc[complete, BACKGROUND_COLUMNS].reset_index(drop=True), knn_cfg.get("derive_scores", {}))
    n = len(background)
    dropped = (n_rows - n) / n_rows if n_rows else 0.0
    k = n if mode == "global_null" else dynamic_k(n, knn_cfg["knn_k"])
    tier = background_tier(n, dynamic_k(n, knn_cfg["knn_k"]), len(pairs))
    here = Path(__file__).resolve().parent
    audit = {
        "comparison": args.comparison,
        "resolution_bp": args.resolution_bp, "window_bins": args.window_bins, "step_bins": args.step_bins,
        "background_mode": mode,
        "label": "exploratory" if mode == "global_null" else "provisional",
        "query_units": query_units, "excluded_units": removed, "allow_overlap": args.allow_overlap,
        "overlap_units": overlap, "remaining_units": remaining, "remaining_pairs": len(pairs),
        "n_rows": n_rows, "n_dropped": n_rows - n, "dropped_fraction": dropped, "n_valid": n, "k": k,
        "tier": tier,
        "pass_eligible": False,
        "calibration": "held-out null calibration is not checked here; PASS needs it",
        "support": None, "knn_distance": None,
        "analysis_role": args.analysis_role, "depth": None, "support_tier": None, "support_reasons": [],
        "background_file": str(Path(args.background).resolve()),
        "background_sha256": sha256(args.background),
        "sample_units_file": str(Path(args.sample_units).resolve()),
        "sample_units_sha256": sha256(args.sample_units),
        "code_sha256": {name: sha256(here / name) for name in
                        ("compute_knn_empirical_pvalue.py", "knn_background.py")},
    }
    log(f"[INFO] Background: excluded {removed}, dropped {n_rows - n} of {n_rows} incomplete rows "
        f"({dropped:.2%}), N={n}, pairs={len(pairs)}, k={k}, tier={tier}", args.log)
    reasons = []
    if n == 0:
        reasons.append("no complete background rows")
    if dropped > MAX_DROPPED_FRACTION and not args.downsampled_background:
        reasons.append(f"{dropped:.1%} of the background rows are incomplete")
    if mode == "knn" and tier == "FAIL":
        reasons.append(f"N={n}, k={k}, pairs={len(pairs)} is below the minimum")
    return background, audit, reasons, sorted(pairs)


def check_depth(args, query_df, background_pairs):
    """Depth of the query against the background: the audit entry and what forbids scoring.

    Equal covariates do not imply equal depth, so this check stands beside the support domain.
    """
    problems = []
    depths = read_depth_table(args.depth_table)
    query_pairs = list(query_df[["sample_a", "sample_b"]].drop_duplicates().itertuples(index=False, name=None))
    if len(query_pairs) != 1:
        raise ValueError("the depth check needs exactly one query sample pair")
    query = query_pairs[0]
    background = sorted({sample for pair in background_pairs for sample in pair})
    rho = depth_ratio(depths, query, background_pairs)
    contacts = [float(depths.loc[sample, "cis_contacts"]) for sample in query]
    effective = []
    for sample in query:
        record = Path(depths.loc[sample, "depth_json"] or os.devnull)
        effective.append(json.loads(record.read_text()).get("effective_cis_contacts") if record.is_file() else None)
    # The sample unit table also knows pooled samples, in case a depth record was not marked.
    depths["is_merged"] |= depths.index.isin(merged_samples(args.sample_units))
    entry = {
        "table": str(Path(args.depth_table).resolve()), "table_sha256": sha256(args.depth_table),
        "target_cis": args.target_cis, "rho": rho, "tier": depth_tier(rho),
        "pair_ratio": max(contacts) / min(contacts),
        "effective_ratio": max(effective) / min(effective) if all(effective) else None,
        "query": {sample: {"cis_contacts": float(depths.loc[sample, "cis_contacts"]),
                           "evaluable_mb": float(depths.loc[sample, "evaluable_mb"]),
                           "is_merged": bool(depths.loc[sample, "is_merged"])} for sample in query},
    }
    if entry["tier"] == "FAIL":
        problems.append(f"rho={rho:.4g} is outside the supported depth range")
    pooled = [sample for sample in query if depths.loc[sample, "is_merged"]]
    entry["pooled_query"] = bool(pooled)
    allowed = args.allow_merged_query and args.analysis_role == "exploratory"
    if pooled and not allowed and not depths.loc[background, "is_merged"].all():
        problems.append(f"pooled query {', '.join(pooled)} against single-replicate background")
    if args.analysis_role == "confirmatory":
        problems += depth_record_problems(depths, [*query, *background], args.target_cis)
    return entry, problems


def main():
    parser = argparse.ArgumentParser(description="Compute KNN-based empirical P-values for window pair metrics.")
    parser.add_argument("--comparison", required=True, help="Comparison name")
    parser.add_argument("--input", required=True, help="Input window_pair_metrics TSV file")
    parser.add_argument("--background", required=True, help="Background TSV file")
    parser.add_argument("--sample-units", required=True, help="Table mapping sample_id to exclusion_unit")
    parser.add_argument("--exclude-accessions", required=True,
                        help="Comma-separated exclusion units removed from the background")
    parser.add_argument("--background-json", required=True, help="Output audit of the background used")
    parser.add_argument("--allow-overlap", action="store_true",
                        help="Regression tests only: keep background rows of the query's own units")
    parser.add_argument("--downsampled-background", action="store_true",
                        help="Calibration background: record the incomplete share without failing on it")
    parser.add_argument("--calibration-diagnostics", action="store_true",
                        help="Exploratory runs only: score and record an unsupported background (tier FAIL) "
                             "instead of stopping")
    parser.add_argument("--out", required=True, help="Output TSV file")
    parser.add_argument("--log", required=True, help="Log file path")
    parser.add_argument("--config", required=True, help="Workflow YAML configuration")
    parser.add_argument("--resolution-bp", required=True, type=int)
    parser.add_argument("--window-bins", required=True, type=int)
    parser.add_argument("--step-bins", required=True, type=int)
    parser.add_argument("--n-jobs", type=int, help="Worker count; overrides configuration")
    parser.add_argument("--depth-table", help="Depth of every query and background matrix (thin_cool.py table)")
    parser.add_argument("--analysis-role", choices=["confirmatory", "exploratory"], default="exploratory")
    parser.add_argument("--target-cis", type=int, help="Registered common cis depth; needed for confirmatory runs")
    parser.add_argument("--allow-merged-query", action="store_true",
                        help="Exploratory runs only: score a pooled sample against single replicates")
    args = parser.parse_args()
    if args.analysis_role == "confirmatory" and not (args.depth_table and args.target_cis):
        raise ValueError("confirmatory runs need --depth-table and --target-cis")
    if args.calibration_diagnostics and args.analysis_role != "exploratory":
        raise ValueError("--calibration-diagnostics is for exploratory runs only")

    Path(args.log).parent.mkdir(parents=True, exist_ok=True)
    with open(args.config) as handle:
        knn_cfg = yaml.safe_load(handle)["knn_empirical_pvalue"]
    score_cols = knn_cfg["score_columns"]
    n_jobs = args.n_jobs if args.n_jobs is not None else knn_cfg.get("n_jobs", 80)
    if n_jobs < 1:
        raise ValueError("n_jobs must be positive")

    query_df = pd.read_csv(args.input, sep="\t")
    _require(query_df, [*WINDOW_COLUMNS, *PASS_THROUGH_COLUMNS, "sample_a", "sample_b", *COVARIATES], "Input")
    query_df = derive_scores(query_df, knn_cfg.get("derive_scores", {}))
    query_df = attach_scale_metadata(
        query_df, args.resolution_bp, args.window_bins, args.step_bins
    )

    bg_df, audit, reasons, pairs = prepare_background(args, query_df, knn_cfg)
    audit["calibration_diagnostics"] = args.calibration_diagnostics
    # Diagnostics still need k neighbours to exist.
    if reasons and not (args.calibration_diagnostics and len(bg_df) >= audit["k"] > 0):
        atomic_json(audit, args.background_json)
        raise ValueError(f"ERROR[BACKGROUND_FAIL] {'; '.join(reasons)}")
    audit["support"] = support_domain(query_df, bg_df)

    def grade():
        """Update the tier; pass_eligible is everything PASS needs except the held-out calibration."""
        depth = audit["depth"] or {}
        tier, notes = support_tier(
            background_tier=audit["tier"], n_pairs=audit["remaining_pairs"], rho=depth.get("rho"),
            pair_ratio=depth.get("pair_ratio"), support=audit["support"], distance=audit["knn_distance"])
        if reasons:
            tier, notes = "FAIL", [*reasons, *notes]
        audit["support_tier"], audit["support_reasons"] = tier, notes
        audit["pass_eligible"] = (tier == "PASS" and audit["background_mode"] == "knn"
                                  and not depth.get("pooled_query"))
        return tier

    if args.depth_table and not query_df.empty:
        audit["depth"], problems = check_depth(args, query_df, pairs)
        # A rho outside the range already grades FAIL; a pooled query still stops the run.
        tolerated = args.calibration_diagnostics and audit["depth"]["tier"] == "FAIL" and len(problems) == 1
        grade()
        if problems and not tolerated:
            audit["support_tier"], audit["pass_eligible"] = "FAIL", False
            audit["support_reasons"] = [*audit["support_reasons"], *problems]
            atomic_json(audit, args.background_json)
            raise ValueError(f"ERROR[DEPTH_SUPPORT] {'; '.join(problems)}")
        if (audit["depth"]["effective_ratio"] or 1) > MAX_PAIR_RATIO:
            log(f"[WARN] effective cis depth of the two samples differs {audit['depth']['effective_ratio']:.2f}-fold",
                args.log)
    grade()

    if query_df.empty:
        atomic_json(audit, args.background_json)
        atomic_tsv(empty_knn_output(query_df, score_cols), args.out)
        log("[INFO] Input contains zero windows; wrote a valid empty output", args.log)
        return

    if audit["background_mode"] == "global_null":
        knn_results = compute_global_pvalues(query_df, bg_df, score_cols)
    else:
        knn_results = compute_knn_pvalues(
            query_df, bg_df, audit["k"], n_jobs=n_jobs, score_cols=score_cols, log_file=args.log
        )
        reference = leave_one_out_medians(scaled_features(bg_df, bg_df), audit["k"])
        audit["knn_distance"] = distance_ratios(knn_results["knn_dist_median"], reference)
        # Without a depth table the distance is reported only, as before.
        if grade() == "FAIL" and args.depth_table and not args.calibration_diagnostics:
            atomic_json(audit, args.background_json)
            raise ValueError(f"ERROR[KNN_DISTANCE] {'; '.join(audit['support_reasons'])}")
    out_df = pd.concat(
        [
            query_df[[*SCALE_COLUMNS, *WINDOW_COLUMNS, *PASS_THROUGH_COLUMNS]].reset_index(drop=True),
            knn_results,
        ],
        axis=1,
    )
    atomic_json(audit, args.background_json)
    atomic_tsv(out_df, args.out)
    log(f"[INFO] Saved {len(out_df)} rows to {args.out}", args.log)


if __name__ == "__main__":
    main()
