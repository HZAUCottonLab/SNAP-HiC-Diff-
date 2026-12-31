#!/usr/bin/env python3
"""Stage 2 pilot: one comparison and split on named chromosomes, all tools, full provenance.

  prepare   cis-depth matching, coarsening and ``cooler balance`` of the raw 4 kb inputs
  shared    neutral TADs and 20 kb insulation
  tools     one cell per tool; a failure is recorded and the next tool still runs

``--dry-run`` prints the plan and writes nothing. SNAP-HiC-Diff itself runs in its Snakemake
workflow; its loci table and insulation tables are inputs here. Without them the SNAP cell is
recorded as a failure, so it can never be mistaken for zero calls.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cooler

from benchmark import cis_depth, schema
from benchmark.adapters import (
    base, chess_adapter, cooltools_baselines, diffdomain_adapter, hicdifferentialtad_adapter, neutral_tads,
    snap_adapter, tadcompare_adapter,
)
from benchmark.contract import CONTRACT_PATH, load_contract
from benchmark.runner import Limits, ToolFailure
from code_provenance import git_state

ADAPTERS = {adapter.TOOL: adapter for adapter in (
    snap_adapter, snap_adapter.ABLATION, diffdomain_adapter, hicdifferentialtad_adapter, tadcompare_adapter, chess_adapter,
    *cooltools_baselines.ADAPTERS.values())}


def _input_record(uri):
    path = Path(str(uri).split("::")[0])
    status = path.stat()
    clr = cooler.Cooler(str(uri))
    return {"uri": str(uri), "bytes": status.st_size, "mtime_ns": status.st_mtime_ns, "bin_size": int(clr.binsize),
            "chromosomes": len(clr.chromnames)}


def cells(tools, comparison, split):
    return [(tool, comparison, split, track) for tool in tools for track in ADAPTERS[tool].TRACKS]


def make_plan(args):
    """Everything that defines the run, checked before anything is written."""
    inputs = {"A": _input_record(args.cool_a), "B": _input_record(args.cool_b)}
    names = cooler.Cooler(args.cool_a).chromnames
    unknown = [chrom for chrom in args.chrom if chrom not in names]
    if unknown:
        raise ValueError(f"unknown chromosomes: {unknown}")
    if any(record["bin_size"] != 4000 for record in inputs.values()):
        raise ValueError("the pilot starts from raw 4 kb matrices")
    if "/benchmark_external/" in f"{Path(args.out_dir).absolute()}/":
        raise ValueError("the external data directory is read-only")
    missing = [path for path in args.chess_reference or [] if not Path(path).is_file()]
    if missing:
        raise ValueError(f"missing CHESS reference tables: {missing}")
    incomplete = []
    if "CHESS" in args.tools and not args.chess_reference:
        incomplete.append(f"CHESS: {chess_adapter.NO_REFERENCE}")
    for tool in (snap_adapter.TOOL, snap_adapter.ABLATION_TOOL):
        if tool in args.tools and not (args.snap_loci and args.snap_is_a and args.snap_is_b):
            incomplete.append(f"{tool} needs --snap-loci, --snap-is-a and --snap-is-b")
    limits = Limits.from_contract(args.cpus)
    scope = args.depth_match_scope or cis_depth.default_scope(args.chrom, names)
    if scope == "per_chrom" and len(set(args.chrom)) != 1:
        raise ValueError("per_chrom depth matching needs exactly one chromosome")
    return {
        "comparison": args.comparison, "split": args.split, "chromosomes": args.chrom, "tools": args.tools,
        "expected_cells": cells(args.tools, args.comparison, args.split), "inputs": inputs,
        "will_be_recorded_as_error": incomplete,
        "depth": {"target_cis_contacts": args.target_depth, "seed": args.seed,
                  "depth_match_scope": scope, "max_ratio": cis_depth.scope_limit(scope),
                  "balance_max_iters": args.balance_max_iters},
        "neutral_tads": neutral_tads.settings(neutral_tads.overrides(args)),
        "limits": {"wall_seconds": limits.wall_seconds, "peak_rss_gb": limits.rss_gb, "cpus": limits.cpus, "attempts": 1},
        "parameters": {name: getattr(args, name) for name in (
            "snap_loci", "snap_is_a", "snap_is_b", "snap_commit", "chess_window", "chess_step", "chess_reference")},
        "provenance": {
            "contract_version": load_contract()["contract"]["version"],
            "contract_sha256": hashlib.sha256(CONTRACT_PATH.read_bytes()).hexdigest(),
            **git_state(),
            "python": platform.python_version(), "host": platform.node(), "argv": sys.argv[1:],
        },
    }


def execute(plan, args):
    out = Path(args.out_dir).absolute()
    if out.exists() and any(out.iterdir()):
        raise ValueError(f"{out} is not empty; every pilot run needs its own directory")
    out.mkdir(parents=True, exist_ok=True)
    manifest = out / "manifest.json"
    plan = {**plan, "started": datetime.now(timezone.utc).isoformat()}
    manifest.write_text(json.dumps(plan, indent=2) + "\n")
    limits, calls = Limits.from_contract(args.cpus), out / "calls"
    calls.mkdir()
    try:
        plan["matched_depth"] = cis_depth.prepare_pair(
            args.cool_a, args.cool_b, out / "matched", chroms=args.chrom, target=args.target_depth, seed=args.seed,
            limits=limits, scope=plan["depth"]["depth_match_scope"],
            balance_options=("--max-iters", str(args.balance_max_iters)) if args.balance_max_iters else ())
        context = base.Context(
            out / "matched" / "A.mcool", out / "matched" / "B.mcool", args.comparison, args.split, calls, args.chrom,
            limits=limits, parameters={**plan["parameters"], "neutral_tads": neutral_tads.overrides(args)})
    except Exception as error:
        reason = f"preparation failed: {getattr(error, 'reason', error)}"
        plan["preparation_error"] = reason
        for tool, comparison, split, track in plan["expected_cells"]:
            schema.record_outcome(calls / "outcomes.tsv", {
                "tool": tool, "comparison": comparison, "split": split, "track": track,
                "outcome": getattr(error, "outcome", "error"), "exit_code": getattr(error, "exit_code", 1),
                "wall_seconds": 0.0, "cpu_seconds": 0.0, "peak_rss_gb": 0.0, "tool_version": "NA",
                "command": "prepare_pair", "log_path": str(out / "matched" / "balance.log"), "reason": reason})
    else:
        plan["shared"] = _shared(context)
        plan["outcomes"] = {tool: base.run_cell(ADAPTERS[tool], context) for tool in args.tools}
    outcomes = schema.read_table(calls / "outcomes.tsv")
    absent = schema.missing_cells(plan["expected_cells"], outcomes)
    if absent:
        raise RuntimeError(f"cells without an outcome: {absent}")
    plan["finished"] = datetime.now(timezone.utc).isoformat()
    manifest.write_text(json.dumps(plan, indent=2, default=str) + "\n")
    return outcomes


def _shared(context):
    """Neutral TADs first, so that point-based tools also get derived domain calls."""
    context.log_path = context.out_dir / "logs" / "shared.log"
    context.scratch = context.shared
    context.shared.mkdir(parents=True, exist_ok=True)
    try:
        tables = neutral_tads.ensure(context)
    except (ToolFailure, OSError, ValueError) as error:
        # The domain tools repeat the step and record its failure in their own cells.
        return {"neutral_tads": f"failed: {error}"}
    return {"neutral_tads": {name: len(table) for name, table in tables.items()}, "commands": context.records}


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cool-a", required=True, help="raw 4 kb cooler URI of A in the calling replicate")
    parser.add_argument("--cool-b", required=True)
    parser.add_argument("--comparison", required=True)
    parser.add_argument("--split", required=True, choices=["call_rep1", "call_rep2", "merged", "null"])
    parser.add_argument("--chrom", action="append", required=True, help="repeat for several chromosomes")
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--tools", nargs="+", default=list(ADAPTERS), choices=list(ADAPTERS))
    parser.add_argument("--target-depth", type=int, help="common cis depth D*; default: the shallower sample")
    parser.add_argument("--depth-match-scope", choices=["genome_wide", "per_chrom"], help=cis_depth.SCOPE_HELP)
    parser.add_argument("--balance-max-iters", type=int, help="--max-iters of cooler balance on the matched matrices; default: that of cooler")
    parser.add_argument("--seed", type=int, default=load_contract()["samples"]["full_plan"]["tier4_null_and_depth"][
        "downsampling_seeds"][0])
    parser.add_argument("--cpus", type=int, default=1)
    parser.add_argument("--dry-run", action="store_true")
    snap_adapter.add_arguments(parser)
    chess_adapter.add_arguments(parser)
    neutral_tads.add_arguments(parser)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    plan = make_plan(args)
    if args.dry_run:
        print(json.dumps(plan, indent=2))
        return 0
    outcomes = execute(plan, args)
    print(outcomes[["tool", "track", "outcome", "wall_seconds", "peak_rss_gb", "reason"]].to_string(index=False))
    return int(outcomes["outcome"].ne("success").any())


if __name__ == "__main__":
    raise SystemExit(main())
