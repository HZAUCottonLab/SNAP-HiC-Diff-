"""What every adapter shares: inputs, command accounting, isolation, the common direction rule and outcomes."""
import argparse
from dataclasses import dataclass, field
from importlib.metadata import version
import json
from pathlib import Path
import shutil
import tempfile
import traceback

import cooler
import numpy as np
import pandas as pd

from benchmark import schema
from benchmark.contract import load_contract
from benchmark.runner import Limits, ToolFailure, run_command

SAMPLES = ("A", "B")
BLOCKED, BLOCKED_EXIT = "qc_blocked", 4          # as ebmg_v32_caller.py; never the generic failure 1


@dataclass
class Context:
    """One tool x comparison cell. A and B are matched .mcool files with 4 kb and 20 kb levels."""
    mcool_a: str
    mcool_b: str
    comparison: str
    split: str
    out_dir: str
    chroms: list = None
    cpus: int = 1
    limits: Limits = None
    parameters: dict = field(default_factory=dict)
    records: list = field(default_factory=list)
    scratch: Path = None
    log_path: Path = None
    shared: Path = None  # results that several tools read, such as neutral TADs and insulation

    def __post_init__(self):
        for path in (self.mcool_a, self.mcool_b):
            if not str(path).endswith(".mcool"):
                raise ValueError(f"adapters need .mcool inputs, found {path}")
        self.mcool = {"A": Path(self.mcool_a).absolute(), "B": Path(self.mcool_b).absolute()}
        self.out_dir = Path(self.out_dir).absolute()
        self.shared = self.out_dir / "shared"
        if any(self.out_dir.is_relative_to(path.resolve().parent) for path in self.mcool.values()):
            raise ValueError("the output directory must lie outside the input directories")
        self.limits = self.limits or Limits.from_contract(self.cpus)
        self.cpus = self.limits.cpus
        sizes = [cooler.Cooler(self.uri(label, 20000)).chromsizes.to_dict() for label in SAMPLES]
        if sizes[0] != sizes[1]:
            raise ValueError("A and B have different chromosome sizes")
        self.chroms = list(self.chroms or sizes[0])
        self.chrom_sizes = {chrom: int(sizes[0][chrom]) for chrom in self.chroms}

    def uri(self, label, resolution):
        return f"{self.mcool[label]}::resolutions/{resolution}"

    def run(self, command, cwd=None):
        try:
            record = run_command(command, self.log_path, self.limits, cwd)
        except ToolFailure as failure:
            self.records.append(failure.record)
            raise
        self.records.append(record)
        return record

    def shared_step(self, name, action, charge=True):
        """Run ``action`` once per output directory and remember its cost.

        Every tool that depends on the step is charged its full cost, whichever tool ran first,
        so resource figures describe each tool on its own.
        """
        cost = self.shared / f"{name}.cost.json"
        mark = len(self.records)
        if not cost.exists():
            self.shared.mkdir(parents=True, exist_ok=True)
            action()
            cost.write_text(json.dumps(self.records[mark:], indent=2) + "\n")
        elif charge:
            self.records += json.loads(cost.read_text())
        if not charge:
            del self.records[mark:]


@dataclass
class Result:
    """Native calls per track, the units the tool could have called, and optional domain calls."""
    tool_version: str
    boundaries: dict
    evaluable: dict
    domains: pd.DataFrame = None
    parameters: dict = field(default_factory=dict)


# ── isolation ────────────────────────────────────────────────────────────────

def snapshot(paths):
    """Names, sizes and modification times of the directories that hold the inputs."""
    result = {}
    for folder in sorted({Path(path).resolve().parent for path in paths}):
        for entry in sorted(folder.iterdir()):
            status = entry.lstat()
            result[str(entry)] = (status.st_size, status.st_mtime_ns)
    return result


def changed_entries(before, after):
    return sorted(name for name in before.keys() | after.keys() if before.get(name) != after.get(name))


# ── matrices and the common direction rule ───────────────────────────────────

def valid_bins(context, resolution=20000):
    """Bins with a finite balancing weight in both samples."""
    frames = [cooler.Cooler(context.uri(label, resolution)).bins()[:] for label in SAMPLES]
    good = np.isfinite(frames[0]["weight"]) & np.isfinite(frames[1]["weight"])
    bins = frames[0].loc[good, ["chrom", "start", "end"]].copy()
    bins["chrom"] = bins["chrom"].astype(str)
    return bins[bins["chrom"].isin(context.chroms)].reset_index(drop=True)


def insulation(context, label, resolution, windows, charge=True):
    """``cooltools insulation`` with default options; computed once per run and then reused."""
    name = f"insulation.{label}.{resolution}.{'_'.join(map(str, windows))}.tsv"
    path = context.shared / name

    def compute():
        partial = context.shared / f".{name}.part"
        context.run(["cooltools", "insulation", context.uri(label, resolution), *windows, "-o", partial])
        partial.rename(path)

    context.shared_step(name, compute, charge)
    table = pd.read_csv(path, sep="\t", dtype={"chrom": str})
    return table[table["chrom"].isin(context.chroms)].reset_index(drop=True)


def delta_insulation(context):
    """20 kb change in cooltools insulation of the CALLING matrices, B minus A, per bin."""
    window = load_contract()["tools"]["cooltools_delta_IS"]["window_bp"]
    column = f"log2_insulation_score_{window}"
    a, b = (insulation(context, label, 20000, [window], charge=False) for label in SAMPLES)
    return pd.Series((b[column] - a[column]).to_numpy(), index=pd.MultiIndex.from_frame(a[["chrom", "start"]]))


def sign_direction(delta_is):
    """Positive delta IS = weakened; missing or zero = unresolved."""
    delta_is = np.asarray(delta_is, float)
    return np.select([delta_is > 0, delta_is < 0], [schema.WEAKENED, schema.STRENGTHENED], schema.UNRESOLVED)


def common_direction(context, chroms, points):
    """Contract rule for tools without a native sign, evaluated in the 20 kb bin of the point."""
    delta = delta_insulation(context)
    last = np.array([context.chrom_sizes[chrom] - 1 for chrom in chroms], dtype="int64")
    bins = np.minimum(np.asarray(points, dtype="int64"), last) // 20000 * 20000
    values = delta.reindex(pd.MultiIndex.from_arrays([list(chroms), bins])).to_numpy()
    return sign_direction(values), values


def change_class(direction, in_a, in_b):
    """Lost and gained need a border in one sample only and a direction that agrees with it."""
    direction, in_a, in_b = np.asarray(direction, object), np.asarray(in_a, bool), np.asarray(in_b, bool)
    result = direction.copy()
    result[(direction == schema.WEAKENED) & in_a & ~in_b] = "lost_in_B"
    result[(direction == schema.STRENGTHENED) & in_b & ~in_a] = "gained_in_B"
    return result


def cis_total(context, label, resolution=20000):
    from benchmark.cis_depth import cis_contacts
    return cis_contacts(context.uri(label, resolution))


# ── one cell ─────────────────────────────────────────────────────────────────

def run_cell(adapter, context):
    """Run one adapter, validate and write its tables, and record one outcome per track.

    A failure of any kind becomes a recorded outcome, never an empty call set.
    """
    tracks, tool = adapter.TRACKS, adapter.TOOL
    context.out_dir.mkdir(parents=True, exist_ok=True)
    context.records = []
    context.log_path = context.out_dir / "logs" / f"{tool}.{context.comparison}.{context.split}.log"
    context.log_path.parent.mkdir(parents=True, exist_ok=True)
    context.scratch = Path(tempfile.mkdtemp(prefix=f"scratch.{tool}.", dir=context.out_dir))
    outcome, code, reason, result = "success", 0, "", None
    before = snapshot(context.mcool.values())
    try:
        result = adapter.run(context)
        changed = changed_entries(before, snapshot(context.mcool.values()))
        if changed:
            raise ToolFailure("error", 1, f"the tool changed its input directory: {changed[:3]}")
        _write_result(adapter, context, result)
    except ToolFailure as failure:
        outcome, code, reason = failure.outcome, failure.exit_code, failure.reason
    except Exception as error:  # an adapter bug must fill the cell too
        with open(context.log_path, "a") as log:
            log.write(traceback.format_exc())
        outcome, code, reason = "error", 1, f"{type(error).__name__}: {error}"
    finally:
        shutil.rmtree(context.scratch, ignore_errors=True)
    if outcome != "success":
        for path in context.out_dir.glob(f"{tool}.{context.comparison}.{context.split}.*"):
            path.unlink()  # half-written results of this cell only
    for track in tracks:
        schema.record_outcome(context.out_dir / "outcomes.tsv", {
            "tool": tool, "comparison": context.comparison, "split": context.split, "track": track,
            "outcome": outcome, "exit_code": code,
            "wall_seconds": sum(record["wall_seconds"] for record in context.records),
            "cpu_seconds": sum(record["cpu_seconds"] for record in context.records),
            "peak_rss_gb": max((record["peak_rss_gb"] for record in context.records), default=0.0),
            "tool_version": result.tool_version if result else "NA",
            "command": " && ".join(record["command"] for record in context.records) or f"adapter {tool}",
            "log_path": str(context.log_path), "reason": reason})
    return outcome


def _write_result(adapter, context, result):
    tool = adapter.TOOL
    for track in adapter.TRACKS:
        name = lambda suffix: context.out_dir / schema.file_name(tool, context.comparison, context.split, track, suffix)
        cell = dict(tool=tool, tool_version=result.tool_version, comparison=context.comparison,
                    split=context.split, track=track)
        table = schema.boundary_table(result.boundaries[track], context.chrom_sizes, **cell)
        units = schema.project_evaluable(result.evaluable[track], context.chrom_sizes, track)
        missed = table.merge(units[["chrom", "start"]], how="left", indicator=True)["_merge"].eq("left_only")
        if missed.any():
            raise schema.SchemaError(f"{int(missed.sum())} calls lie outside the evaluable units")
        schema.write_table(table, name("boundary.tsv"))
        schema.write_table(units, name("evaluable.bed"))
        direction, delta = common_direction(context, table["chrom"], table["point_bp"])
        schema.write_table(table[["chrom", "start", "end", "rank", "direction"]].assign(
            common_direction=direction, common_delta_is=delta), name("common_direction.tsv"))
        domains = result.domains
        if domains is None and track == "unified_20kb":
            union = context.shared / "union_domains.tsv"
            if union.exists():
                domains = schema.boundaries_to_domains(table, schema.read_table(union))
        if domains is not None and track == "unified_20kb":
            schema.write_table(schema.domain_table(domains, **cell), name("domain.tsv"))
    parameters = {"tool": tool, "tool_version": result.tool_version, "parameters": result.parameters,
                  "commands": [record["command"] for record in context.records]}
    path = context.out_dir / f"{tool}.{context.comparison}.{context.split}.parameters.json"
    path.write_text(json.dumps(parameters, indent=2, default=str) + "\n")


def package_version(name):
    return version(name)


def parser(description):
    result = argparse.ArgumentParser(description=description)
    result.add_argument("--mcool-a", required=True, help="depth-matched, balanced .mcool of A (4 kb and 20 kb)")
    result.add_argument("--mcool-b", required=True)
    result.add_argument("--comparison", required=True)
    result.add_argument("--split", required=True, choices=["call_rep1", "call_rep2", "merged", "null"])
    result.add_argument("--out-dir", required=True)
    result.add_argument("--chrom", action="append")
    result.add_argument("--cpus", type=int, default=1)
    return result


def context_from(args, **parameters):
    return Context(args.mcool_a, args.mcool_b, args.comparison, args.split, args.out_dir, args.chrom, args.cpus,
                   parameters=parameters)


def exit_code(outcomes):
    """0 when every cell succeeded, 4 when quality control blocked a pair and nothing else failed, otherwise 1."""
    failed = {outcome for outcome in outcomes if outcome != "success"}
    return 0 if outcomes and not failed else BLOCKED_EXIT if failed == {BLOCKED} else 1


def finish(context, *adapters):
    """Command-line end of the adapters; the exit code says what outcomes.tsv says, see exit_code."""
    outcomes = []
    for adapter in adapters:
        outcome = run_cell(adapter, context)
        outcomes.append(outcome)
        print(json.dumps({"tool": adapter.TOOL, "outcome": outcome, "log": str(context.log_path)}))
    raise SystemExit(exit_code(outcomes))
