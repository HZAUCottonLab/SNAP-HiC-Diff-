#!/usr/bin/env python3
"""Delete locus figures that no current batch manifest declares.

Snakemake never removes a file that leaves the DAG, so the output directory
would otherwise accumulate figures for loci that upstream no longer reports.
This rule runs after every batch and reconciles the directory against the
manifests that were just written.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd


REPORT_COLUMNS = ("path", "action", "reason")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, help="locus_heatmaps directory")
    parser.add_argument("--manifests", nargs="*", default=[])
    parser.add_argument("--report", required=True)
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args(argv)


def declared_paths(manifests):
    declared = set()
    for path in manifests:
        table = pd.read_csv(path, sep="\t")
        for column in ("png", "pdf"):
            if column not in table.columns:
                continue
            for value in table[column].dropna():
                text = str(value).strip()
                if text:
                    declared.add(str(Path(text).resolve()))
    return declared


def candidate_figures(root):
    root = Path(root)
    if not root.exists():
        return []
    return sorted(
        path for path in root.rglob("*")
        if path.is_file() and path.suffix.lower() in (".png", ".pdf")
    )


REFUSAL_REASON = (
    "no manifest declares any figure; refusing to delete (an empty declared "
    "set means the scan found no loci, not that every figure is orphaned)"
)


def plan(root, manifests):
    declared = declared_paths(manifests)
    candidates = candidate_figures(root)
    if not declared and candidates:
        # An empty `batches.tsv` is a supported scan outcome: a re-annotation
        # that filters out every primary locus produces one. Expanding it to
        # zero manifests would make every figure an orphan, so this is where a
        # correct-looking run would wipe the directory and record it as right.
        # Decline: report every candidate, delete nothing.
        rows = [
            {"path": str(path.resolve()), "action": "refused", "reason": REFUSAL_REASON}
            for path in candidates
        ]
        return pd.DataFrame(rows, columns=REPORT_COLUMNS)
    rows = []
    for path in candidates:
        resolved = str(path.resolve())
        if resolved in declared:
            rows.append({"path": resolved, "action": "keep", "reason": "declared"})
        else:
            rows.append({"path": resolved, "action": "delete", "reason": "orphan"})
    return pd.DataFrame(rows, columns=REPORT_COLUMNS)


def main(argv=None):
    args = parse_args(argv)
    report = plan(args.root, args.manifests)
    if not args.dry_run:
        for row in report.loc[report["action"] == "delete"].itertuples(index=False):
            Path(row.path).unlink(missing_ok=True)
    report_path = Path(args.report)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = report_path.with_name("." + report_path.name + ".tmp")
    try:
        report.to_csv(temporary, sep="\t", index=False)
        temporary.replace(report_path)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
    removed = int((report["action"] == "delete").sum())
    refused = int((report["action"] == "refused").sum())
    if refused:
        # Exit zero: the refusal is a recorded outcome, and a non-zero exit
        # would make snakemake discard the report that records why.
        print(
            f"prune: kept={len(report) - removed - refused} removed={removed} "
            f"refused={refused} ({REFUSAL_REASON})"
        )
    else:
        print(f"prune: kept={len(report) - removed} removed={removed}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
