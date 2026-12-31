"""User-selected numerical comparison deliverables, excluding all plot work."""
import argparse
import json
import os
from pathlib import Path
import sys
import tempfile

import pandas as pd
import yaml

WORK = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(WORK / "scripts"))
from audit_cohort import class_counts, validate_table
from cohort_catalog import write_stable

PLOT_RULES = frozenset({
    "plot_is_change_loci", "plot_locus_heatmap_batch", "plot_knn_significant_heatmap",
    "plot_knn_chrom", "effective_locus_heatmap_config", "filter_locus_heatmap",
    "scan_locus_heatmap", "prune_locus_heatmaps", "verify_locus_heatmap_provenance",
})
SCOPE = "numerical_without_plots"


def numerical_products(comparison, config):
    root = Path(config["outdir"])
    loci = root / f"multiscale/r{config['resolution']}/{comparison}/is_change"
    events = root / "tad_boundary_events"
    columns = ("chrom", "point_state", "position_state", "strength_state", "is_consistency_state")
    return [
        (loci / f"{comparison}_is_change_loci.boundary_annotated.tsv", columns),
        (loci / f"{comparison}_is_change_loci_preliminary.boundary_annotated.tsv", columns),
        (events / f"{comparison}.boundary_events.tsv", ("comparison", "position_state")),
        (events / f"{comparison}.boundary_point_map.tsv", ("comparison",)),
        (events / f"{comparison}.annotation_summary.tsv",
         ("confidence_tier", "position_state", "strength_state", "n_loci")),
        (events / f"{comparison}.boundary_strength_by_scale.tsv",
         ("comparison", "boundary_event_id", "IS_distance", "delta_strength")),
        (events / f"{comparison}.boundary_strength_summary.tsv",
         ("comparison", "boundary_event_id", "strength_state", "is_consistency_state")),
    ]


def numerical_targets(comparisons, config):
    return [str(path) for comparison in comparisons for path, _ in numerical_products(comparison, config)]


def audit_numerical(pairs_file, config):
    pairs = (yaml.safe_load(Path(pairs_file).read_text()) or {}).get("comparisons", [])
    rows = []
    for pair in pairs:
        c = pair["name"]
        row = dict(comparison=c, sample_a=pair["sample_a"], sample_b=pair["sample_b"],
                   status="ready", reason="", n_primary=0, n_preliminary=0,
                   figures_status="disabled_by_user", completion_scope=SCOPE)
        try:
            for i, (path, columns) in enumerate(numerical_products(c, config)):
                count = validate_table(path, columns)
                if i < 2:
                    row["n_primary" if i == 0 else "n_preliminary"] = count
        except (OSError, ValueError, KeyError) as error:
            row.update(status="invalid", reason=str(error))
        rows.append(row)
    return pd.DataFrame(rows, columns=["comparison", "sample_a", "sample_b", "status", "reason",
                                       "n_primary", "n_preliminary", "figures_status", "completion_scope"])


def publish_numerical(run, config, comparisons):
    if comparisons.empty or not comparisons.status.eq("ready").all():
        raise ValueError("All requested numerical comparisons must pass before publishing")
    root = Path(config["outdir"])
    output = Path(run) / "summary"
    output.mkdir(parents=True, exist_ok=True)
    write_stable(output / "comparison_summary.tsv", comparisons.to_csv(sep="\t", index=False))
    descriptor, temporary = tempfile.mkstemp(dir=output, prefix=".class-counts-")
    try:
        with os.fdopen(descriptor, "w") as handle:
            header = True
            for row in comparisons.itertuples():
                for tier, suffix in [("primary", ""), ("preliminary", "_preliminary")]:
                    path = root / f"multiscale/r{config['resolution']}/{row.comparison}/is_change/{row.comparison}_is_change_loci{suffix}.boundary_annotated.tsv"
                    frame = pd.read_csv(path, sep="\t")
                    class_counts(frame, row.comparison, tier).to_csv(handle, sep="\t", index=False, header=header)
                    header = False
        os.replace(temporary, output / "boundary_class_counts.tsv")
    except BaseException:
        Path(temporary).unlink(missing_ok=True)
        raise
    scope = dict(completion_scope=SCOPE, figures_required=False, figures_status="disabled_by_user",
                 accepted_comparisons=len(comparisons), reason="User requested no further plotting")
    write_stable(output / "completion_scope.json", json.dumps(scope, indent=2, sort_keys=True) + "\n")
    write_stable(output / "final_report.md",
                 f"# Numerical cohort completion\n\nComparisons audited: {len(comparisons)}\n\n"
                 "Completed: differential IS loci and TAD boundary classification tables.\n\n"
                 "Plot generation and figure acceptance disabled at user request. Existing figures are retained.\n\n"
                 "Direction: sample A to sample B. Primary and preliminary counts are separate.\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--pairs", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--publish-run-dir", type=Path)
    args = parser.parse_args()
    config = yaml.safe_load(args.config.read_text())
    result = audit_numerical(args.pairs, config)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    write_stable(args.report, result.to_csv(sep="\t", index=False))
    if result.empty or not result.status.eq("ready").all():
        print(result.loc[~result.status.eq("ready"), ["comparison", "reason"]].to_string(index=False), flush=True)
        return 1
    if args.publish_run_dir:
        publish_numerical(args.publish_run_dir, config, result)
    print(f"Accepted {len(result)} numerical comparisons; figures disabled by user", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
