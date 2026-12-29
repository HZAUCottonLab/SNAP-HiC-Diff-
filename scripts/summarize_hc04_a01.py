#!/usr/bin/env python3
"""Tables and report of the HC04_A01 calibration, read from finished stage A-C outputs.

Aggregation only: no p-value is changed and nothing is tested. Missing p-values are left out.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from hc04_a01 import SCALES, pair_file, read_pair, union_file, write_table
from knn_background import COVARIATES

ALPHA = 0.05
SUFFIX = "_empirical_pvalue"
BOUNDARY = ("This run stops at candidate_union.tsv. call_is_change_loci.py and locus_fdr.py were not run. "
            "The thinned matrices, IS tables, KNN p-values, Meltron tables and candidate unions "
            "are ready for EBMG-GLS.")


def support_row(audit, pair, units, scale):
    """One leave-one-accession-out background; raises unless exactly the query's accession was left out."""
    unit, others = pair["unit"], sorted(set(units) - {pair["unit"]})
    checks = {
        "comparison": audit["comparison"] == pair["pair_id"], "scale": f"w{audit['window_bins']}" == scale,
        "excluded unit": list(audit["excluded_units"]) == [unit] == audit["query_units"]
        and audit["excluded_units"][unit] > 0,
        "overlap": not audit["overlap_units"] and not audit["allow_overlap"],
        "remaining units": sorted(audit["remaining_units"]) == others and audit["remaining_pairs"] == len(others),
        "role": audit["analysis_role"] == "exploratory" and audit["background_mode"] == "knn",
        "depth": audit["depth"] is not None and audit["depth"]["target_cis"] == 300_000_000,
        "tier": audit["pass_eligible"] == (audit["support_tier"] == "PASS"),
    }
    wrong = [name for name, good in checks.items() if not good]
    if wrong:
        raise ValueError(f"{pair['pair_id']} {scale}: unexpected background audit: {', '.join(wrong)}")
    support, distance = audit["support"], audit["knn_distance"]
    row = dict(scale=scale, pair_id=pair["pair_id"], role=pair["role"], n_valid=audit["n_valid"], k=audit["k"],
               background_pairs=audit["remaining_pairs"], rho=audit["depth"]["rho"],
               pair_ratio=audit["depth"]["pair_ratio"])
    for name in COVARIATES:
        row[f"{name}_p01"], row[f"{name}_p99"] = support["quantile_box"][name]
        row[f"{name}_in_box"] = support["in_box"][name]
    return {**row, "joint_in_box": support["joint_in_box"], "R": distance["R"], "R_95": distance["R_95"],
            "support_tier": audit["support_tier"], "pass_eligible": audit["pass_eligible"],
            "support_reasons": "; ".join(audit["support_reasons"])}


def pvalue_rows(frame, keys):
    """Finite p-values and those at or below ALPHA, per metric, of one pair."""
    for column in (c for c in frame.columns if c.endswith(SUFFIX)):
        values = frame[column].to_numpy(dtype=float)
        values = values[np.isfinite(values)]
        yield {**keys, "metric": column.removesuffix(SUFFIX), "n_windows": len(frame), "n_finite": len(values),
               "n_at_or_below": int((values <= ALPHA).sum()),
               "rate": float((values <= ALPHA).mean()) if len(values) else np.nan}


def pvalue_summary(rows):
    """Pooled rate over windows, and mean and range of the per-pair rates, for all pairs and per role."""
    table = pd.concat([rows.assign(role="all"), rows], ignore_index=True)
    grouped = table.groupby(["scale", "metric", "role"], sort=False)
    result = grouped.agg(n_pairs=("pair_id", "nunique"), n_finite=("n_finite", "sum"),
                         n_at_or_below=("n_at_or_below", "sum"), pair_mean=("rate", "mean"),
                         pair_min=("rate", "min"), pair_max=("rate", "max")).reset_index()
    result.insert(5, "pooled_rate", result["n_at_or_below"] / result["n_finite"])
    return result


def meltron_stats(frame):
    numbers = frame.select_dtypes("number").to_numpy(dtype=float)
    passed = frame["meltron_passes_filter"].eq(True)
    return dict(n_intervals=len(frame), inf_count=int(np.isinf(numbers).sum()), n_pass=int(passed.sum()),
                pass_rate=float(passed.mean()) if len(frame) else np.nan)


def union_stats(union, chrom_bp):
    union = union.sort_values("region_start")
    start, end = union["region_start"].to_numpy(dtype=np.int64), union["region_end"].to_numpy(dtype=np.int64)
    if (end <= start).any() or (start[1:] < end[:-1]).any() or (len(end) and end[-1] > chrom_bp):
        raise ValueError("candidate regions overlap, are empty or leave the chromosome")
    lengths = end - start
    return dict(n_regions=len(union), covered_bp=int(lengths.sum()), coverage=float(lengths.sum() / chrom_bp),
                median_length_bp=float(np.median(lengths)) if len(union) else np.nan)


def markdown(frame):
    def text(value):
        return f"{value:.4g}" if isinstance(value, float) else str(value)
    lines = [list(frame.columns), ["---"] * len(frame.columns), *frame.itertuples(index=False, name=None)]
    return "\n".join("| " + " | ".join(map(text, line)) + " |" for line in lines)


def summarize(settings, pairs):
    out = Path(settings["outdir"])
    ice = pd.read_csv(out / "summary/A_ice_convergence.tsv", sep="\t")
    units = {p["unit"] for p in pairs}
    support, pvalues, meltron, unions = [], [], [], []
    for pair in pairs:
        keys = dict(pair_id=pair["pair_id"], role=pair["role"])
        for scale in SCALES:
            enriched = pair_file(out, scale, pair, "knn_enriched", "knn_empirical_pvalue")
            audit = json.loads((enriched.parent / f"{pair['pair_id']}.background.json").read_text())
            support.append(support_row(audit, pair, units, scale))
            pvalues.extend(pvalue_rows(pd.read_csv(enriched, sep="\t"), dict(scale=scale, **keys)))
            merged = pd.read_csv(pair_file(out, scale, pair, "meltron_merged", "meltron"), sep="\t")
            meltron.append(dict(scale=scale, **keys, **meltron_stats(merged)))
        unions.append(dict(**keys, **union_stats(pd.read_csv(union_file(out, pair), sep="\t"), settings["chrom_bp"])))
    support, pvalues, meltron, unions = map(pd.DataFrame, (support, pvalues, meltron, unions))
    rates = pvalue_summary(pvalues)
    for name, table in {"C_loo_support": support, "C_pvalue_by_pair": pvalues, "C_pvalue_summary": rates,
                        "C_meltron": meltron, "C_candidate_union": unions}.items():
        write_table(table, out / f"summary/{name}.tsv")

    converged, infinite = int(ice["converged"].eq(True).sum()), int(meltron["inf_count"].sum())
    tiers = pd.crosstab(support["scale"], support["support_tier"]).reindex(SCALES).reset_index()
    passing = meltron.groupby("scale", sort=False)[["n_intervals", "n_pass"]].sum().reset_index()
    passing["pass_rate"] = passing["n_pass"] / passing["n_intervals"]
    spread = unions[["coverage", "median_length_bp"]].agg(["min", "median", "max"]).rename_axis("value").reset_index()
    report = [
        "# HC04_A01 calibration at 300M genome-wide cis contacts", BOUNDARY,
        "Support is graded on HC04_A01 alone. `support_tier` FAIL at a scale with fewer than 50,000 background "
        "windows is expected there; those p-values are diagnostics, not a passed calibration.",
        "## ICE", f"Converged: {converged}/{len(ice)}. nan_weight_frac_increase: "
        f"{ice['nan_weight_frac_increase'].min():.4f} to {ice['nan_weight_frac_increase'].max():.4f}.",
        "## Leave-one-accession-out support tiers (pairs)", markdown(tiers),
        f"## Share of p <= {ALPHA}", markdown(rates[rates["role"] == "all"]),
        "## Meltron", f"Infinite values: {infinite}.", markdown(passing),
        "## Candidate union per pair", markdown(spread)]
    (out / "summary/REPORT.md").write_text("\n\n".join(report) + "\n")
    # The tables are written first, so that a failed check can be inspected.
    if converged != 2 * len(pairs) or infinite:
        raise ValueError(f"{converged} of {2 * len(pairs)} replicates converged; {infinite} infinite Meltron values")
    print(f"[INFO] wrote {out / 'summary'}")
