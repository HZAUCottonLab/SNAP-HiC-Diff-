#!/usr/bin/env python3
"""DiffDomain (diffdomain_py3) on the union of A and B TADs.

Points that the adapter has to handle:
- the tool writes {stem}_20k_weight.cool beside its input, so it only sees symlinks in a
  scratch directory, and the source directory must be unchanged afterwards;
- it drops the first line of the BED file, so the file needs a header line;
- its default normalisation name KR does not exist in a cooler balanced by ``cooler balance``;
- its own ``adjustment`` command fails with pandas 2, so BH is computed here;
- p-values underflow to 0 for strong changes, and such ties are ordered by the
  Tracy-Widom statistic, of which p is a decreasing function;
- one domain with a diagonal that has no finite value ends the whole run (utils.py, np.max of an
  empty array). The domains are then tested one by one (diffdomain_isolate.py), and only those
  that raise this error get no p-value.
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from benchmark import schema
from benchmark.adapters import base, neutral_tads
from benchmark.adapters.diffdomain_isolate import EMPTY_MESSAGE, EMPTY_STATUS
from benchmark.runner import ToolFailure

TOOL = "DiffDomain"
TRACKS = ("unified_20kb",)
RESOLUTION = 20000
MIN_BINS = 10
MAX_NAN_SHARE = 0.5  # upstream default of --f
ALPHA = 0.05
OUTPUT_COLUMNS = ["chrom", "start", "end", "region", "statistic", "pvalue", "n_bins"]
ISOLATE = Path(__file__).with_name("diffdomain_isolate.py")


def log_score(pvalue):
    """-log10(p); p = 0 takes the smallest positive double, so it stays finite and best."""
    return -np.log10(np.maximum(np.asarray(pvalue, float), np.nextafter(0, 1)))


def parse(path):
    """The result table follows a block of '#' option lines and has no header; only the isolated run has a status."""
    table = pd.read_csv(path, sep="\t", header=None, names=[*OUTPUT_COLUMNS, "status"], comment="#",
                        dtype={"chrom": str})
    table["status"] = table["status"].fillna(table["pvalue"].isna().map({True: "no_pvalue", False: "ok"}))
    return table


def run_tool(context, output):
    """Run the tool; return whether the domains had to be tested one by one."""
    start = context.log_path.stat().st_size if context.log_path.exists() else 0
    try:
        context.run(["diffdomain_py3", "dvsd", "multiple", "A.mcool", "B.mcool", "domains.bed",
                     "--reso", RESOLUTION, "--hicnorm", "weight", "--min_nbin", MIN_BINS, "--ncore", context.cpus,
                     "--ofile", output.name], cwd=context.scratch)
        return False
    except ToolFailure as failure:
        if failure.outcome != "error" or failure.exit_code != 1 or not context.log_path.is_file():
            raise
        with open(context.log_path, "rb") as log:
            log.seek(start)
            lines = log.read().decode(errors="replace").rstrip().splitlines()
        # A worker traceback contains the upstream frame. The parent repeats the exception at the end.
        inside = any('diffdomain_py3/utils.py", line ' in line and line.endswith(", in normDiffbyMeanSD")
                     for line in lines)
        if not inside or lines[-1] != f"ValueError: {EMPTY_MESSAGE}":
            raise
    output.unlink(missing_ok=True)
    context.run(["python", ISOLATE, "A.mcool", "B.mcool", "domains.bed", output.name, RESOLUTION, "weight", MIN_BINS,
                 MAX_NAN_SHARE, context.cpus], cwd=context.scratch)
    return True


def scored(table, union):
    """BH over all tested domains; a domain without a p-value was not evaluated and is dropped."""
    table = table.merge(union, on=["chrom", "start", "end"], how="left", validate="one_to_one")
    if table["domain_id"].isna().any():
        raise ToolFailure("error", 1, "DiffDomain returned an unexpected domain")
    table = table[table["pvalue"].notna()].reset_index(drop=True)
    if not table["pvalue"].between(0, 1).all():
        raise ToolFailure("error", 1, "DiffDomain returned a p-value outside [0, 1]")
    table["qvalue"] = multipletests(table["pvalue"], method="fdr_bh")[1] if len(table) else np.array([], float)
    return table.assign(score=log_score(table["qvalue"]), called_default=table["qvalue"] <= ALPHA,
                        tie_statistic=table["statistic"],
                        information_resolution=RESOLUTION)


def run(context):
    tads = neutral_tads.ensure(context)
    union = tads["union"]
    bins = np.ceil(union["end"] / RESOLUTION) - np.floor(union["start"] / RESOLUTION)
    tested = union[bins >= MIN_BINS]
    if tested.empty:
        raise ToolFailure("error", 1, f"no neutral TAD has at least {MIN_BINS} bins")
    for label in base.SAMPLES:
        (context.scratch / f"{label}.mcool").symlink_to(context.mcool[label])
    tested[["chrom", "start", "end"]].to_csv(context.scratch / "domains.bed", sep="\t", index=False)
    output = context.scratch / "diffdomain.tsv"
    isolated = run_tool(context, output)
    raw = parse(output) if output.exists() else pd.DataFrame(columns=[*OUTPUT_COLUMNS, "status"])
    if len(raw) != len(tested):
        raise ToolFailure("error", 1, f"DiffDomain returned {len(raw)} of {len(tested)} domains")
    table = scored(raw, tested)
    status = tested[["domain_id", "chrom", "start", "end"]].merge(
        raw[["chrom", "start", "end", "statistic", "pvalue", "n_bins", "status"]], on=["chrom", "start", "end"],
        validate="one_to_one")
    schema.write_table(status, context.out_dir / schema.file_name(
        TOOL, context.comparison, context.split, TRACKS[0], "domain_status.tsv"))
    failed = status.loc[status["status"].eq(EMPTY_STATUS), "domain_id"].tolist()
    parameters = {"resolution": RESOLUTION, "hicnorm": "weight", "min_nbin": MIN_BINS, "f": MAX_NAN_SHARE, "alpha": ALPHA,
                  "neutral_tads": neutral_tads.settings(context.parameters.get("neutral_tads")),
                  "domains_union": len(union), "domains_tested": len(tested), "domains_with_p": len(table),
                  "total_domains": len(tested), "failed_domains": len(failed), "failed_domain_ids": failed,
                  "domains_without_p": int(status["status"].eq("no_pvalue").sum()), "tested_one_by_one": isolated,
                  "p_equal_zero": int(table["pvalue"].eq(0).sum())}
    return neutral_tads.domain_result(context, tads, table, base.package_version("diffDomain-py3"), parameters)


def main():
    parser = base.parser(__doc__)
    neutral_tads.add_arguments(parser)
    args = parser.parse_args()
    base.finish(base.context_from(args, neutral_tads=neutral_tads.overrides(args)), sys.modules[__name__])


if __name__ == "__main__":
    main()
