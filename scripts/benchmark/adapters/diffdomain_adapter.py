#!/usr/bin/env python3
"""DiffDomain (diffdomain_py3) on the union of A and B TADs.

Points that the adapter has to handle:
- the tool writes {stem}_20k_weight.cool beside its input, so it only sees symlinks in a
  scratch directory, and the source directory must be unchanged afterwards;
- it drops the first line of the BED file, so the file needs a header line;
- its default normalisation name KR does not exist in a cooler balanced by ``cooler balance``;
- its own ``adjustment`` command fails with pandas 2, so BH is computed here;
- p-values underflow to 0 for strong changes, and such ties are ordered by the
  Tracy-Widom statistic, of which p is a decreasing function.
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from benchmark.adapters import base, neutral_tads
from benchmark.runner import ToolFailure

TOOL = "DiffDomain"
TRACKS = ("unified_20kb",)
RESOLUTION = 20000
MIN_BINS = 10
ALPHA = 0.05
OUTPUT_COLUMNS = ["chrom", "start", "end", "region", "statistic", "pvalue", "n_bins"]


def log_score(pvalue):
    """-log10(p); p = 0 takes the smallest positive double, so it stays finite and best."""
    return -np.log10(np.maximum(np.asarray(pvalue, float), np.nextafter(0, 1)))


def parse(path):
    """The result table follows a block of '#' option lines and has no header."""
    return pd.read_csv(path, sep="\t", header=None, names=OUTPUT_COLUMNS, comment="#", dtype={"chrom": str})


def scored(table, union):
    """BH over all tested domains; a domain without a p-value was not evaluated and is dropped."""
    table = table.merge(union, on=["chrom", "start", "end"], how="left", validate="one_to_one")
    table = table[table["pvalue"].notna()].reset_index(drop=True)
    table["pvalue"] = table["pvalue"].clip(0, 1)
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
    links = {}
    for label in base.SAMPLES:
        links[label] = context.scratch / f"{label}.mcool"
        links[label].symlink_to(context.mcool[label])
    tested[["chrom", "start", "end"]].to_csv(context.scratch / "domains.bed", sep="\t", index=False)
    output = context.scratch / "diffdomain.tsv"
    context.run(["diffdomain_py3", "dvsd", "multiple", links["A"].name, links["B"].name, "domains.bed",
                 "--reso", RESOLUTION, "--hicnorm", "weight", "--min_nbin", MIN_BINS, "--ncore", context.cpus,
                 "--ofile", output.name], cwd=context.scratch)
    raw = parse(output) if output.exists() else pd.DataFrame(columns=OUTPUT_COLUMNS)
    if len(raw) != len(tested):
        raise ToolFailure("error", 1, f"DiffDomain returned {len(raw)} of {len(tested)} domains")
    table = scored(raw, tested)
    parameters = {"resolution": RESOLUTION, "hicnorm": "weight", "min_nbin": MIN_BINS, "f": 0.5, "alpha": ALPHA,
                  "neutral_tads": neutral_tads.settings(context.parameters.get("neutral_tads")),
                  "domains_union": len(union), "domains_tested": len(tested), "domains_with_p": len(table),
                  "p_equal_zero": int(table["pvalue"].eq(0).sum())}
    return neutral_tads.domain_result(context, tads, table, base.package_version("diffDomain-py3"), parameters)


def main():
    parser = base.parser(__doc__)
    neutral_tads.add_arguments(parser)
    args = parser.parse_args()
    base.finish(base.context_from(args, neutral_tads=neutral_tads.overrides(args)), sys.modules[__name__])


if __name__ == "__main__":
    main()
