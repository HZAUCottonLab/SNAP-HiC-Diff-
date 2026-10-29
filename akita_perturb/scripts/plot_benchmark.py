#!/usr/bin/env python3
"""Render MSE benchmark curves from evaluate.py's CSVs (no scoring rerun).

Usage: python plot_benchmark.py --scores /path/to/scored_csv_directory
The KNN panel describes affected-window enrichment, not posterior FDR.
"""
import argparse
import hashlib
from io import BytesIO
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


CLASSES = ("ctcf_insert", "ctcf_delete", "random_delete")
CLASS_LABELS = ("CTCF insertion", "CTCF motif masking", "Random deletion")
SCALES = ("w25", "w50", "w75", "w100", "w125")
COLORS = ("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00")
EFFECT_BINS = ("[0.02,0.10)", "[0.10,0.15)", "[0.15,0.20)",
               "[0.20,0.30)", "[0.30,inf)")
P_BINS = ((0.0, 0.01), (0.01, 0.05), (0.05, 0.1),
          (0.1, 0.2), (0.2, 0.5), (0.5, 1.0))
FOOTNOTE = ("Truth regions padded by 50 kb per side. Windows and loci can overlap; "
            "independence is not assumed.\n"
            "Missing class/scale/bin measurements appear as gaps; no confidence intervals are estimated.")


def require_columns(frame, columns, name):
    missing = set(columns).difference(frame.columns)
    if missing:
        raise ValueError(f"{name} missing columns: {sorted(missing)}")


def validate_cells(frame, keys, name):
    if frame.empty:
        return
    for column, allowed in (("perturbation", CLASSES), ("scale", SCALES)):
        unknown = set(frame[column].dropna()).difference(allowed)
        if unknown or frame[column].isna().any():
            raise ValueError(f"{name} has invalid {column}: {sorted(map(str, unknown))}")
    if frame.duplicated(keys).any():
        raise ValueError(f"{name} has duplicate cells for {', '.join(keys)}")


def mse_rows(frame, name):
    selected = frame[frame["metric"] == "MSE"].copy()
    if not frame.empty and selected.empty:
        raise ValueError(f"{name} is nonempty but contains no MSE measurements")
    return selected


def read_input(path, inputs):
    # Parse and hash the same snapshot, including values used in cohort labels.
    content = path.read_bytes()
    frame = pd.read_csv(BytesIO(content))
    inputs[path.name] = {"path": str(path), "rows": len(frame),
                         "sha256": hashlib.sha256(content).hexdigest()}
    return frame


def read_cohort(scores, inputs):
    path = scores / "table1_class_scale.csv"
    if not path.exists():
        return []
    frame = read_input(path, inputs)
    require_columns(frame, ("scale", "perturbation", "detector", "n_loci", "status"), path.name)
    validate_cells(frame, ["scale", "perturbation", "detector"], path.name)
    fields = ["scale", "perturbation", "n_loci", "status"]
    if "n_loci_expected" in frame:
        fields.append("n_loci_expected")
    cohort = []
    for _, group in frame.groupby(["scale", "perturbation"], sort=False):
        # Detector rows describe the same loci; do not sum them as samples.
        unique = group[fields].drop_duplicates()
        if len(unique) != 1:
            raise ValueError(f"{path.name} has inconsistent cohort counts/status across detectors")
        record = json.loads(unique.to_json(orient="records"))[0]
        record["detectors"] = list(group["detector"])
        cohort.append(record)
    return cohort


def panel_title(label, cls, cohort):
    records = [row for row in cohort if row["perturbation"] == cls]
    if not records:
        return f"{label}\nLocus counts unavailable"
    counts = [int(row["n_loci"]) for row in records]
    count = str(min(counts)) if min(counts) == max(counts) else f"{min(counts)}–{max(counts)}"
    partial = any(row["status"] != "complete" for row in records)
    return f"{label}\n{count} scored loci per scale" + (" (partial)" if partial else "")


def draw_curves(frame, categories, labels, category_column, value_column,
                title, xlabel, ylabel, cohort, out, stem, chance=False):
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 5.3), sharex=True,
                             sharey=True, constrained_layout=True)
    x = np.arange(len(categories))
    for ax, cls, label in zip(axes, CLASSES, CLASS_LABELS):
        for scale, color in zip(SCALES, COLORS):
            group = frame[(frame["perturbation"] == cls) & (frame["scale"] == scale)]
            values = group.set_index(category_column)[value_column].reindex(categories)
            width = int(scale[1:]) * 4.096
            ax.plot(x, values.to_numpy(dtype=float), color=color, marker="o",
                    markersize=4.5, linewidth=1.8, label=f"{scale} ({width:g} kb)")
        if chance:
            ax.axhline(0.5, color="#666666", linestyle="--", linewidth=1,
                       zorder=0)
        ax.set_title(panel_title(label, cls, cohort), fontsize=11)
        ax.set_xticks(x, labels, rotation=32, ha="right", fontsize=9)
        ax.set_ylim(-0.02, 1.02)
        ax.set_xlim(-0.25, len(categories) - 0.75)
        ax.grid(axis="y", color="#DDDDDD", linewidth=0.7)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].set_ylabel(ylabel, fontsize=11)
    fig.supxlabel(xlabel, fontsize=11)
    fig.suptitle(title, fontsize=15)
    # Include the footer in the saved bounding box, below the data panels.
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center",
               ncol=5, frameon=False, title="Window scale (span)", fontsize=9,
               bbox_to_anchor=(0.5, -0.09))
    fig.text(0.5, -0.14, FOOTNOTE + (" Chance AUROC = 0.5 (dashed)." if chance else ""),
             ha="center", va="top", fontsize=8, color="#444444")
    paths = []
    for suffix in ("png", "pdf"):
        path = out / f"{stem}.{suffix}"
        fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
        paths.append(str(path))
    plt.close(fig)
    return paths


def plot_effect(frame, cohort, out):
    name = "table2_effect_auroc.csv"
    require_columns(frame, ("scale", "perturbation", "effect_bin", "metric", "auroc"), name)
    validate_cells(frame, ["scale", "perturbation", "effect_bin", "metric"], name)
    selected = mse_rows(frame, name)
    if selected.empty:
        return {"status": "empty", "mse_rows": 0, "figures": []}
    if not selected["effect_bin"].isin(EFFECT_BINS).all():
        raise ValueError(f"{name} contains an unsupported MSE effect_bin")
    selected["auroc"] = pd.to_numeric(selected["auroc"], errors="raise")
    values = selected["auroc"].dropna()
    if not values.between(0, 1).all():
        raise ValueError(f"{name} AUROC values must be in [0, 1]")
    paths = draw_curves(selected, EFFECT_BINS,
                        [label.replace("inf", "∞").replace(",", ", ") for label in EFFECT_BINS],
                        "effect_bin", "auroc", "MSE discrimination by perturbation effect",
                        "Truth-region effect bin (row_effect_max; categorical)", "MSE AUROC",
                        cohort, out, "effect_auroc_MSE", chance=True)
    return {"status": "rendered", "mse_rows": len(selected), "figures": paths}


def plot_enrichment(frame, cohort, out):
    name = "table3_calibration.csv"
    require_columns(frame, ("scale", "perturbation", "metric", "bin_lo", "bin_hi",
                            "n_windows", "n_hits", "observed_hit_rate", "status"), name)
    pending = frame["status"].eq("awaiting_knn_stage")
    if pending.any():
        if not pending.all():
            raise ValueError(f"{name} mixes pending KNN rows with scored measurements")
        return {"status": "pending", "reason": "awaiting_knn_stage", "mse_rows": 0, "figures": []}
    validate_cells(frame, ["scale", "perturbation", "metric", "bin_lo", "bin_hi"], name)
    selected = mse_rows(frame, name)
    if selected.empty:
        return {"status": "empty", "mse_rows": 0, "figures": []}
    if not selected["status"].eq("scored").all():
        raise ValueError(f"{name} has unsupported MSE status")
    for column in ("bin_lo", "bin_hi", "n_windows", "n_hits", "observed_hit_rate"):
        selected[column] = pd.to_numeric(selected[column], errors="raise")
    valid_counts = (selected["n_windows"].gt(0) & selected["n_hits"].ge(0)
                    & selected["n_hits"].le(selected["n_windows"]))
    if not valid_counts.all():
        raise ValueError(f"{name} has invalid window/hit counts")
    rates = selected["n_hits"] / selected["n_windows"]
    if not np.allclose(rates, selected["observed_hit_rate"], rtol=1e-7, atol=1e-12):
        raise ValueError(f"{name} observed_hit_rate disagrees with n_hits / n_windows")
    selected["rate"] = rates
    bins = list(zip(selected["bin_lo"], selected["bin_hi"]))
    if any(pair not in P_BINS for pair in bins):
        raise ValueError(f"{name} contains unsupported empirical P-value bins")
    selected["bin_index"] = [P_BINS.index(pair) for pair in bins]
    labels = [f"[{lo:g}, {hi:g}{']' if hi == 1 else ')'}" for lo, hi in P_BINS]
    paths = draw_curves(selected, range(len(P_BINS)), labels, "bin_index", "rate",
                        "Affected-window enrichment by empirical P-value",
                        "KNN empirical P-value bin (categorical; final bin includes P = 1)",
                        "Observed affected-window fraction (hits / windows)",
                        cohort, out, "knn_MSE_enrichment")
    return {"status": "rendered", "mse_rows": len(selected),
            "n_windows": int(selected["n_windows"].sum()),
            "n_hits": int(selected["n_hits"].sum()), "figures": paths}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", type=Path, required=True, help="Directory containing evaluator CSVs")
    parser.add_argument("--out", type=Path, help="Output directory (default: SCORES/figures)")
    args = parser.parse_args()
    scores = args.scores.resolve()
    out = args.out.resolve() if args.out else scores / "figures"
    inputs = {}
    frames = []
    for name in ("table2_effect_auroc.csv", "table3_calibration.csv"):
        path = scores / name
        frame = read_input(path, inputs)
        frames.append(frame)
    cohort = read_cohort(scores, inputs)
    out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "pdf.fonttype": 42, "ps.fonttype": 42})
    manifest = {"metric": "MSE", "inputs": inputs, "cohort": cohort,
                "truth_padding_bp_per_side": 50000,
                "effect_auroc": plot_effect(frames[0], cohort, out),
                "knn_enrichment": plot_enrichment(frames[1], cohort, out)}
    for kind in ("effect_auroc", "knn_enrichment"):
        item = manifest[kind]
        item["figure_sha256"] = {path: hashlib.sha256(Path(path).read_bytes()).hexdigest()
                                  for path in item["figures"]}
    manifest_path = out / "plot_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"manifest": str(manifest_path),
                      "effect_auroc": manifest["effect_auroc"]["status"],
                      "knn_enrichment": manifest["knn_enrichment"]["status"]}))


if __name__ == "__main__":
    main()
