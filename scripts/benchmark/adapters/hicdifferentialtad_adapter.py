#!/usr/bin/env python3
"""hicDifferentialTAD (HiCExplorer) on the neutral TADs of A and of B.

The tool compares each TAD with its left and right neighbour in the list and stops with a
TypeError when TADs overlap or nest, which the A/B union always does. The TADs of each
sample are therefore tested as their own list, with that sample as the target, and BH is
applied once over both directions. It always runs on one thread (THREAD_NOTE).
Rows of *_rejected.diff_tad ARE the differential TADs.
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

from benchmark.adapters import base, neutral_tads
from benchmark.contract import load_contract
from benchmark.runner import ToolFailure

TOOL = "hicDifferentialTAD"
TRACKS = ("unified_20kb",)
RESOLUTION = 20000
ALPHA = 0.05
P_COLUMNS = ["p_left", "p_right", "p_intra"]
W_COLUMNS = ["w_left", "w_right", "w_intra"]
THREADS = 1
THREAD_NOTE = ("hicDifferentialTAD 3.7.6 reuses stale result buffers from the previous chromosome when it "
               "reduces the thread count on a chromosome with fewer TADs than threads (hicDifferentialTAD.py:335-434)")
OUTPUT_COLUMNS = ["chrom", "start", "end", "name", "tad_score", "strand", *P_COLUMNS, *W_COLUMNS]


def parse(prefix):
    """Both output files; ``called_default`` marks the rejected null hypothesis."""
    parts = []
    for name, differential in (("rejected", True), ("accepted", False)):
        part = pd.read_csv(f"{prefix}_{name}.diff_tad", sep="\t", header=None, names=OUTPUT_COLUMNS, comment="#",
                           dtype={"chrom": str})
        parts.append(part.assign(called_default=differential))
    parts = [part for part in parts if len(part)] or parts[:1]
    return pd.concat(parts, ignore_index=True)


def scored(table):
    """score = -log10(min(1, 3 * smallest p)).

    The reported W is the normal rank-sum statistic, so log p is taken from W. This equals the
    reported p and keeps the order of domains whose p underflows to 0.
    """
    log_p = (np.log(2) + norm.logsf(table[W_COLUMNS].abs().to_numpy(float))) / np.log(10)
    table = table[np.isfinite(log_p).any(axis=1)].reset_index(drop=True)
    log_p = log_p[np.isfinite(log_p).any(axis=1)]
    combined = np.minimum(0.0, np.log10(3) + np.nanmin(log_p, axis=1)) if len(table) else np.array([], float)
    table = table.assign(score=-combined + 0.0, pvalue=10.0 ** combined, information_resolution=RESOLUTION)
    table["qvalue"] = multipletests(table["pvalue"], method="fdr_bh")[1] if len(table) else np.array([], float)
    return table


def check_domains(part, domains, target):
    """Check completeness before filtering or combining the two directions."""
    if len(part) != len(domains):
        raise ToolFailure("error", 1, f"hicDifferentialTAD returned {len(part)} of {len(domains)} {target} TADs")
    # Accepted and rejected rows can be reordered. A repeated row can also mask a missing one.
    coords = ["chrom", "start", "end"]
    actual = pd.MultiIndex.from_frame(part[coords]).sort_values()
    expected = pd.MultiIndex.from_frame(domains[coords]).sort_values()
    if not actual.equals(expected):
        raise ToolFailure("error", 1, f"hicDifferentialTAD returned mismatched {target} TAD coordinates")


def run(context):
    depth = {label: base.cis_total(context, label) for label in base.SAMPLES}
    limit = load_contract()["samples"]["depth_matching"]["max_cis_depth_ratio"]
    if max(depth.values()) > limit * min(depth.values()):
        raise ToolFailure("error", 1, f"cis depth differs by more than {limit}: {depth}; match the depth first")
    tads = neutral_tads.ensure(context)
    parts = []
    for target, control in (("A", "B"), ("B", "A")):
        domains = tads[target]
        if domains.empty:
            continue
        bed = context.scratch / f"{target}.bed"
        domains.assign(name=".", score=0, strand=".").to_csv(bed, sep="\t", index=False, header=False)
        prefix = context.scratch / f"target_{target}"
        context.run(["hicDifferentialTAD", "-tm", context.uri(target, RESOLUTION), "-cm",
                     context.uri(control, RESOLUTION), "-td", bed, "-o", prefix, "-p", ALPHA, "-m", "all",
                     "-mr", "one", "-t", THREADS])
        part = parse(prefix)
        check_domains(part, domains, target)
        parts.append(part)
    if not parts:
        raise ToolFailure("error", 1, "hicFindTADs found no TAD in either sample")
    table = scored(pd.concat(parts, ignore_index=True))
    # An interval present in both samples was tested twice; the schema keeps its best row.
    table = table.merge(tads["union"], on=["chrom", "start", "end"], how="left", validate="many_to_one")
    parameters = {"resolution": RESOLUTION, "pvalue": ALPHA, "mode": "all", "modeReject": "one",
                  "threads": THREADS, "thread_workaround": THREAD_NOTE,
                  "neutral_tads": neutral_tads.settings(context.parameters.get("neutral_tads")),
                  "cis_contacts": depth, "tests": len(table), "p_below_double": int((table["pvalue"] == 0).sum())}
    return neutral_tads.domain_result(context, tads, table, base.package_version("hicexplorer"), parameters)


def main():
    parser = base.parser(__doc__)
    neutral_tads.add_arguments(parser)
    args = parser.parse_args()
    base.finish(base.context_from(args, neutral_tads=neutral_tads.overrides(args)), sys.modules[__name__])


if __name__ == "__main__":
    main()
