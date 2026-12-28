#!/usr/bin/env python3
"""Neutral TADs of both samples by hicFindTADs, the shared input of the domain tools.

Writes A_domains.bed, B_domains.bed and union_domains.tsv (domain_id, chrom, start, end,
domain_source). The union is nested and overlapping by nature: see hicdifferentialtad_adapter.
"""
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd

from benchmark import ata_evaluator, schema
from benchmark.adapters import base
from benchmark.contract import load_contract

TOOL = "hicFindTADs"
RESOLUTION = 20000


def settings(overrides=None):
    """Locked parameters; another species needs an explicit override, which is recorded."""
    values = dict(load_contract()["tool_common_rules"]["domain_input_caller"]["parameters"])
    unknown = set(overrides or {}) - set(values)
    if unknown:
        raise ValueError(f"unknown hicFindTADs parameters: {sorted(unknown)}")
    values.update({key: value for key, value in (overrides or {}).items() if value is not None})
    return values


def read_domains(path):
    frame = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"],
                        dtype={"chrom": str})
    return frame.sort_values(["chrom", "start", "end"]).reset_index(drop=True)


def union(domains_a, domains_b):
    """Distinct intervals of A and B with their source; borders are never merged or moved."""
    table = domains_a.assign(_a=True).merge(domains_b.assign(_b=True), how="outer", on=["chrom", "start", "end"])
    in_a, in_b = table["_a"].notna(), table["_b"].notna()
    table["domain_source"] = "both"
    table.loc[~in_b, "domain_source"], table.loc[~in_a, "domain_source"] = "A", "B"
    table = table.sort_values(["chrom", "start", "end"]).reset_index(drop=True)
    table.insert(0, "domain_id", [f"{row.chrom}:{row.start}-{row.end}" for row in table.itertuples()])
    return table[["domain_id", "chrom", "start", "end", "domain_source"]]


def ensure(context):
    """Return {A, B, union} tables, running hicFindTADs once per output directory."""
    target = context.shared / "union_domains.tsv"
    parameters = settings(context.parameters.get("neutral_tads"))

    def compute():
        for label in base.SAMPLES:
            prefix = context.scratch / f"tads_{label}"
            context.run(["hicFindTADs", "-m", context.uri(label, RESOLUTION), "--outPrefix", prefix,
                         *[part for name, value in parameters.items() for part in (f"--{name}", value)],
                         "--chromosomes", *context.chroms, "-p", context.cpus])
            domains = read_domains(f"{prefix}_domains.bed")
            schema.write_table(domains, context.shared / f"{label}_domains.bed")
        tables = [read_domains(context.shared / f"{label}_domains.bed") for label in base.SAMPLES]
        schema.write_table(union(*tables), target)
        (context.shared / "neutral_tads.parameters.json").write_text(json.dumps(parameters) + "\n")

    context.shared_step("neutral_tads", compute)
    if json.loads((context.shared / "neutral_tads.parameters.json").read_text()) != parameters:
        raise ValueError("this output directory holds neutral TADs made with other parameters")
    result = {label: read_domains(context.shared / f"{label}_domains.bed") for label in base.SAMPLES}
    return {**result, "union": schema.read_table(target)}


def border_membership(domains, chroms, points):
    """Whether each (chrom, point) is a domain border of one sample."""
    borders = set(zip(domains["chrom"], domains["start"])) | set(zip(domains["chrom"], domains["end"]))
    return [pair in borders for pair in zip(chroms, points)]


def endpoint_calls(context, tads, domains):
    """Boundary calls from domain calls with the common direction rule and the A/B border state."""
    endpoints = schema.domain_endpoints(domains)
    direction, _ = base.common_direction(context, endpoints["chrom"], endpoints["point_bp"])
    in_a, in_b = (border_membership(tads[label], endpoints["chrom"], endpoints["point_bp"]) for label in base.SAMPLES)
    return endpoints.assign(direction=direction, change_class=base.change_class(direction, in_a, in_b))


def domain_direction(context, domains):
    """Sign of DS_B - DS_A on the CALLING matrices: a domain that loses contrast is weakened.

    The scoring replicate is never read here. A domain whose contrast cannot be computed in
    both samples is unresolved.
    """
    maps = [ata_evaluator.ObservedExpected(context.uri(label, RESOLUTION)) for label in base.SAMPLES]
    a, b = (np.array([ata_evaluator.domain_score(oe, row.chrom, row.start, row.end) for row in domains.itertuples()],
                     float) for oe in maps)
    return base.sign_direction(a - b)


def domain_result(context, tads, domains, tool_version, parameters):
    """Shared end of both domain tools.

    A domain tool can report a border wherever the TAD caller can place one, so its evaluable
    units are all bins that are valid in both samples plus the borders themselves.
    """
    calls = endpoint_calls(context, tads, domains)
    borders = pd.DataFrame({
        "chrom": calls["chrom"],
        "start": [min(point, context.chrom_sizes[chrom] - 1) // RESOLUTION * RESOLUTION
                  for chrom, point in zip(calls["chrom"], calls["point_bp"])]})
    units = pd.concat([base.valid_bins(context)[["chrom", "start"]], borders], ignore_index=True)
    # Border calls keep the direction of their own endpoint; only the domain table uses the contrast.
    domains = domains.assign(direction=domain_direction(context, domains) if len(domains) else schema.UNRESOLVED)
    return base.Result(tool_version, {"unified_20kb": calls}, {"unified_20kb": units}, domains, parameters)


def add_arguments(parser):
    for name in ("minDepth", "maxDepth", "step"):
        parser.add_argument(f"--{name}", type=int, help="override of the locked value, recorded in the parameters")


def overrides(args):
    return {name: getattr(args, name) for name in ("minDepth", "maxDepth", "step")}


def main():
    parser = base.parser(__doc__)
    add_arguments(parser)
    args = parser.parse_args()
    context = base.context_from(args, neutral_tads=overrides(args))
    context.log_path = context.out_dir / "logs" / "neutral_tads.log"
    context.scratch = context.shared
    context.shared.mkdir(parents=True, exist_ok=True)
    tables = ensure(context)
    print({name: len(table) for name, table in tables.items()})


if __name__ == "__main__":
    main()
