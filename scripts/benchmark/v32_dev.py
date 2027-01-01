#!/usr/bin/env python3
"""Development runs M0-M6 of caller v3.2 on data that is already exposed (contract v3_2_validation.development).

  M0  caller v3.1 as archived: IS in legacy_zero_nan, fixed t*. Its calls and cells are only read.
  M1  IS in single_na, parameters and t* of M0: what skipping rejected bins alone does to the artefact beside gaps
  M2  IS in bilateral_valid_mask, parameters and t* of M0: the effect of the joint mask alone
  M3  caller v3.2, variant lag1: joint mask, tau per channel, its own t* from jointly masked tuning pairs
  M4  as M3, tau from second-order differences and a minimum number of them that follows the evaluated part of the genome
  M5  as M3, tau = 1, correction and mask for the valid pixels of each diamond
  M6  both changes of M4 and M5: the candidate of contract v1.5.0

Only M4-M6 are run. The IS tables, M1-M3 and the CHESS cells of U2 are read from outputs/v3_2_dev_v1_3_0 after v32_archive.py has
checked its commit and hashes. Later changes concern second-order tau, the valid-pixel correction and the evaluation, not the method
of caller v3.1 or of variant lag1; scores of a new M3 could differ by rounding only.

M3-M6 fit their own parameters and t*. So M6 against M5 is the effect of the second-order tau alone, and M6 against M4 that of
the valid-pixel correction alone; M5 against M2 also holds the new fit.

  plan GATE      check that every input exists and print the commands; computes nothing and writes nothing
  caller GATE    fit-null and the calls of M4-M6
  cells GATE     the harness tables of their call sets
  evaluate GATE  the same checks for all arms: checks.tsv, r5.tsv, attribution.tsv, and gap_diagnostic.tsv, which judges nothing

GATE is R, U1 or U2 (chr2 only). No other data is allowed: the 18 other autosomes of the mouse set (C1) and every Micro-C
set (C2) stay unread. Archived folders are only read; all output goes to a new folder. A pair that v3.2 blocks is shown as
qc_blocked in every check that needs it. It is never counted as zero calls, and never left out.
Exit codes, outcomes.tsv and run records have to agree (4 if and only if qc_blocked), IS tables have to carry the mode, pair
and samples of their arm, and the R5 table has to hold every declared cell; anything else stops the step.
v32_dev.sh runs the steps.
"""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from benchmark import v31_human as v31, v31_u2_mouse as u2, v32_archive as archive

REPO, PROJECT = v31.REPO, u2.PROJECT
OUTPUTS = PROJECT / "outputs"
DEFAULT_ROOT = OUTPUTS / "v3_2_dev_v1_5_0"
SEALED = (*v31.KEPT_FOLDERS, "v3_1_human_v1_2_4", "v3_1_u2_mouse_v1_2_3", archive.NAME)          # no output may go there
ARCHIVED = {"R": "v3_1_human_v1_2_3/gate_R", "U1": "v3_1_human_v1_2_4/gate_U1", "U2": "v3_1_u2_mouse_v1_2_3/primary_deep/gate_U2"}
V32, BLOCKED = "v3_2_adaptive", "qc_blocked"
VARIANTS = {"M3": "lag1", "M4": "second_order", "M5": "valid_fraction", "M6": "second_order_valid_fraction"}       # of caller v3.2
CALLERS = {"M0": v31.V31, "M1": v31.V31, "M2": v31.V31, **dict.fromkeys(VARIANTS, V32)}
MASKS = {"M0": "legacy_zero_nan", "M1": "single_na", **dict.fromkeys(("M2", *VARIANTS), "bilateral_valid_mask")}
NEW_ARMS = ("M4", "M5", "M6")         # M0 and archive.ARMS are only read
TAU_ARMS = ("M3", "M4", "M6")         # M5 sets tau to 1, so its ratio would pass without having been tested
CPUS = 16                             # of one cell, which is the whole job
CALLS_AT_ONCE = 9                     # single-threaded; all calls of gate R
EXIT_CODES = {"success": 0, BLOCKED: 4}       # of the caller and of the harness cell; every other code stops the run
TUNING_ERRORS = ("REFERENCE_QC", "TUNING_OUTLIER")          # v3.2 cannot be calibrated: qc_blocked, not a crash


def refuse_sealed(root):
    root = Path(root).resolve()
    sealed = [name for name in SEALED if name in root.parts]
    if sealed:
        raise ValueError(f"ERROR[SEALED] the output folder lies inside {sealed[0]}, which is only read")
    return root


def check_exposed(gate, chroms, paths):
    """Stop before anything outside the exposed development data is opened."""
    allowed = {"R": set(v31.CHROMS), "U1": set(v31.CHROMS), "U2": {u2.CHROM}}[gate]
    beyond = sorted(set(chroms) - allowed)
    if beyond or not chroms:
        raise ValueError(f"ERROR[UNEXPOSED] gate {gate} may not read {', '.join(beyond) or 'an empty set of chromosomes'}")
    microc = [str(path) for path in paths if re.search(r"micro-?c", str(path), re.IGNORECASE)]
    if microc:
        raise ValueError(f"ERROR[UNEXPOSED] Micro-C is kept for gate C2: {microc[0]}")


# ── one arm of one gate ──────────────────────────────────────────────────────

class _Arm:
    """Inputs of the archives, outputs of the new folder. M0 and M1-M3 are archives themselves and have no step that writes."""

    def _place(self, gate, arm, root, outputs):
        self.gate, self.arm, self.folder = gate, arm, refuse_sealed(root) / f"gate_{gate}"
        self.archived = Path(outputs) / ARCHIVED[gate]
        self.reused = Path(outputs) / archive.NAME / f"gate_{gate}"           # masks, M1-M3 and CHESS
        self.out = self.archived if arm == "M0" else (self.reused if arm in archive.ARMS else self.folder) / arm

    def loci(self, split, caller=None):
        return self.out / "calls" / CALLERS[self.arm] / split / "is_change_loci.tsv"

    def tables(self, pair, samples):
        """IS of both samples as this arm reads them."""
        import pair_masked_is as masked_is
        return [masked_is.table_path(self.reused / "is", sample, pair, MASKS[self.arm]) for sample in samples]

    def sizes(self):
        table = pd.read_csv(self.archived / "chrom.sizes", sep="\t", header=None)
        return {chrom: int(size) for chrom, size in table.itertuples(index=False)}

    def run_record(self, split):
        return json.loads(self.loci(split).with_suffix(".ebmg.json").read_text())

    def check_tables(self, pair, samples, results=None):
        """The IS tables of a pair carry the mode of this arm, this pair, these samples and exactly the chromosomes of the gate,
        and were made from the balanced matrices in ``results`` (of the queries by default), which are hashed each time."""
        import pair_masked_is as masked_is
        cools = [self.balanced(results or self.results, sample) for sample in samples]
        return masked_is.require_pair(*self.tables(pair, samples), cools, mode=MASKS[self.arm], pair=pair, samples=samples, chroms=self.chroms)

    def check_call(self, split, code):
        """Exit code, run record and loci table of one call say the same, and the call read the tables of this arm."""
        path, table = self.loci(split).with_suffix(".ebmg.json"), self.loci(split)
        record = self.run_record(split) if path.is_file() else {}
        # Records of v3.1 have no status and v3.1 never blocks a pair. v3.2 always states its status.
        outcome = record.get("status", "without status" if self.arm in VARIANTS else "success") if record else "absent"
        known = ("success", BLOCKED) if self.arm in VARIANTS else ("success",)
        if outcome not in known or code != EXIT_CODES[outcome] or table.exists() != (outcome == "success"):
            raise ValueError(f"ERROR[EXIT_CODE] call {self.gate} {self.arm} {split}: exit code {code}, run record {outcome}, "
                             f"loci table {'present' if table.exists() else 'absent'}")
        if record.get("caller_mode") != CALLERS[self.arm]:
            raise ValueError(f"ERROR[PROVENANCE] {path} is of caller {record.get('caller_mode')}, {CALLERS[self.arm]} needed")
        variant = record.get("variant")
        if self.arm == "M3" and "variant" not in record and archive.is_verified(self.reused):
            variant = VARIANTS["M3"]          # the code of that run had no other variant and no field for it
        if variant != VARIANTS.get(self.arm):
            raise ValueError(f"ERROR[PROVENANCE] {path} is of variant {variant}, {VARIANTS.get(self.arm)} needed")
        masks = self.check_tables(split, self.queries[split])
        if outcome == "success":
            read = [record.get("inputs", {}).get(str(Path(own).resolve())) for own in self.tables(split, self.queries[split])]
            if read != masks["table_sha256"]:
                raise ValueError(f"ERROR[PROVENANCE] {path}: the call did not read the {MASKS[self.arm]} tables of {split}")
        return outcome

    def record_exit(self, split, code):
        v31.write_json(self.cell(split) / "exit_code.json", {"exit_code": code})

    def status(self, split):
        """success, or qc_blocked with its reasons. Process, every row of outcomes.tsv, run record and loci table have to agree."""
        if self.arm == "M0":
            return "success", ""
        from benchmark import schema
        own = schema.read_table(self.cell(split) / "calls/outcomes.tsv")
        code = json.loads((self.cell(split) / "exit_code.json").read_text())["exit_code"]
        where = f"cell {self.gate} {self.arm} {split}"
        needed = sorted(("SNAP-HiC-Diff", *self.harness_name(split), track) for track in schema.TRACK_BP)
        found = sorted(own[schema.CELL_KEY].astype(str).itertuples(index=False, name=None))
        if found != needed:          # missing, extra, repeated or of another tool, comparison, split or track
            raise ValueError(f"ERROR[EXIT_CODE] {where}: outcomes.tsv has the rows {found}, {needed} needed")
        outcome = self.check_call(split, code)
        for row in own.itertuples(index=False):          # a missing value equals nothing, so it stops here too
            if row.outcome != outcome or row.exit_code != code:
                raise ValueError(f"ERROR[EXIT_CODE] {where} {row.track}: outcome {row.outcome} with exit code {row.exit_code} in "
                                 f"outcomes.tsv, the call is {outcome} with exit code {code}")
        return outcome, "" if outcome == "success" else str(own["reason"].iloc[0])


class Human(_Arm, v31.Gate):
    tuning = v31.TUNING

    def __init__(self, gate, arm, root, outputs=OUTPUTS, external=None):
        self._place(gate, arm, root, outputs)
        self.name, self.root = gate, self.folder.parent
        self.archive = Path(outputs) / "confirm_v1_1_6"
        self.old, self.queries = self.archive / "gate_b_human", v31.QUERIES[gate]
        self.external = Path(external or Path(outputs).parent / "data/benchmark_external/hg38")
        own = self.archived.parent / "gate_b_human/run/tune/results"
        self.tuning_results, self.results = (self.old / "run/tune/results", self.old / "run/gn_v3/results") if gate == "R" else (own, own)
        self.perturbed = [split for split in self.queries if split in v31.FOLDS]
        self.nulls = [split for split in self.queries if split not in v31.FOLDS]

    @property
    def chroms(self):
        return list(v31.CHROMS) if self.gate == "R" else json.loads((self.archived / "chromosomes.json").read_text())["chromosomes"]

    def balanced(self, results, sample):
        return self.cools(results, sample)

    def cell(self, split):
        return self.out / "runs" / split

    def matched(self, split):
        return self.old / f"runs/{split}/main/matched" if self.gate == "R" else self.archived / "runs" / split / "matched"

    def harness_name(self, split):
        return (v31.NAMES["R"], split) if self.gate == "R" else (split, "null")

    fit_command, call_command = (lambda self: v31.fit_command(self)), (lambda self, split: v31.call_command(self, split))

    def table(self, split, tool, suffix, track="unified_20kb"):
        from benchmark import schema
        path = v31.cell_path(self, split, tool, suffix, track)
        return schema.read_table(path, "boundary") if suffix == "boundary.tsv" else schema.read_bed(path)

    def auprc(self, split, tool, sizes):
        """A1 with n and prevalence, which describe the truth set."""
        return v31.auprc(self, split, tool, sizes)

    def gap_jobs(self, split, sizes, points, native):
        units = self.table(split, v31.V31, "evaluable.bed")
        fine = self.table(split, v31.V31, "evaluable.bed", "native_4kb")
        return [(v31.gap_job, (self, split, "unified_20kb", sizes, points, {"v3_1": units, "v3_1d": v31.v3_units(self, split, sizes)})),
                (v31.gap_job, (self, split, "native_4kb", sizes, native, {"v3_1": fine}))]

    def ata_job(self, split, calls):
        return v31.ata_job, (self, split, calls)

    def ata_v2(self, split):
        return v31.ata_values(self.old / f"evaluation_gn/ata/boundary/SNAP-HiC-Diff_v2.{split}.top_200.loci.tsv")


class Mouse(_Arm, u2.Arm):
    tuning = u2.TUNING

    def __init__(self, gate, arm, root, outputs=OUTPUTS, external=None):
        self._place(gate, arm, root, outputs)
        self.name, self.plan, self.root = u2.PRIMARY, u2.ARMS[u2.PRIMARY], self.folder.parent
        self.data = Path(outputs).parent / u2.DATA.relative_to(PROJECT)
        self.annotation = Path(external or Path(outputs).parent / u2.ANNOTATION.relative_to(PROJECT))
        self.results = self.tuning_results = self.archived.parent / "gate_b_human/run/tune/results"
        self.queries, self.chroms = self.plan.queries, list(u2.CHROMS)
        self.perturbed, self.nulls = [self.plan.call], [self.plan.null]

    def balanced(self, results, sample):
        return self.cools(sample)

    def cell(self, split):
        return self.runs(split, "main")

    def matched(self, split):
        return self.archived / "runs" / split / "main/matched"

    def harness_name(self, split):
        return u2.NAME, u2.harness_split(split)

    fit_command, call_command = (lambda self: u2.fit_command(self)), (lambda self, split: u2.call_command(self, split))

    def _archive_arm(self):
        return Mouse(self.gate, "M0", self.root, self.archived.parents[2])

    def table(self, split, tool, suffix, track="unified_20kb"):
        from benchmark import schema
        if track != "unified_20kb":
            path = self.cell(split) / "calls" / schema.file_name("SNAP-HiC-Diff", *self.harness_name(split), track, suffix)
            return schema.read_table(path, "boundary") if suffix == "boundary.tsv" else schema.read_bed(path)
        return u2.cell_table(self if tool == v31.V31 else self._archive_arm(), split, tool, suffix)

    def auprc(self, split, tool, sizes, calls=None):
        from benchmark import metrics_evaluator as me, schema
        peaks = {name: schema.read_bed(self.data / file) for name, file in u2.PEAKS.items()}
        base = pd.read_csv(self.archived / "runs" / split / "main/calls/shared/insulation.A.20000.100000.tsv", sep="\t")
        base = base[base["is_boundary_100000"].astype(bool) & base["chrom"].isin(sizes)].reset_index(drop=True)
        calls = self.table(split, tool, "boundary.tsv") if calls is None else calls
        return me.cobound_auprc(base.assign(point_bp=base["start"] + 10000), calls, peaks["CTCF"], peaks["RAD21"])

    def gap_jobs(self, split, sizes, points, native):
        domains = {"v3_1": self.table(split, v31.V31, "evaluable.bed"), "v3_1d": v31.v3_units(self, split, sizes)}
        return [(u2.gap_job, (self, split, sizes, points, domains))]          # as archived: the 20 kb track only

    def ata_job(self, split, calls):
        return u2.ata_job, (self, v31.V31, calls)

    def ata_v2(self, split):
        return v31.ata_values(self.archived / f"evaluation/ata/{v31.V2}.{split}.top_200.loci.tsv")


def arm_of(gate, arm, root, outputs=OUTPUTS, external=None):
    return (Mouse if gate == "U2" else Human)(gate, arm, root, outputs, external)


# ── commands ─────────────────────────────────────────────────────────────────

def swap(command, **options):
    """The command with other values of options that it already has; a missing option is an error, never ignored."""
    command = [str(part) for part in command]
    for name, value in options.items():
        command[command.index(f"--{name.replace('_', '-')}") + 1] = str(value)
    return command


def fit_command(own):
    command = swap(own.fit_command(), out=own.out / "null_params.v3_2.json")
    command[1] = str(REPO / "scripts/ebmg_v32_caller.py")
    return command + ["--variant", VARIANTS[own.arm]]


def call_command(own, split):
    a, b = own.tables(split, own.queries[split])
    command = swap(own.call_command(split), is_a=a, is_b=b, caller_mode=CALLERS[own.arm])
    return swap(command, null_params_json=own.out / "null_params.v3_2.json") + ["--is-pair", split] if own.arm in VARIANTS else command


def cell_command(own, split, commit):
    comparison, harness_split = own.harness_name(split)
    a, b = own.tables(split, own.queries[split])
    command = [sys.executable, REPO / "scripts/benchmark/adapters/snap_adapter.py", "--mcool-a", own.matched(split) / "A.mcool",
               "--mcool-b", own.matched(split) / "B.mcool", "--comparison", comparison, "--split", harness_split,
               "--out-dir", own.cell(split) / "calls", "--cpus", CPUS, "--snap-loci", own.loci(split), "--snap-is-a", a,
               "--snap-is-b", b, "--snap-commit", commit]
    return command + [part for chrom in own.chroms for part in ("--chrom", chrom)]


# ── steps ────────────────────────────────────────────────────────────────────

def needed_inputs(own):
    """Every archived file that the steps read, without opening one."""
    paths = [own.archived / name for name in ("chrom.sizes", "tuning.manifest.tsv", "null.manifest.tsv", "pair_qc.tuning.json",
                                              "pair_qc.null.json", "null_params.v3_1.json", "evaluation/gap_enrichment.tsv")]
    for results, pairs in ((own.tuning_results, own.tuning), (own.results, own.queries)):
        for pair, samples in pairs.items():
            name = f"{samples[0]}_vs_{samples[1]}" if pairs is own.tuning else own.query_name(pair)
            paths += [*v31.meltron(results, name), *(path for sample in samples for path in own.balanced(results, sample))]
            if pairs is own.queries:
                paths += [results / f"multiscale/r4000/{name}/candidate_union.tsv", *(v31.insulation(results, s) for s in samples)]
                paths += [own.matched(pair) / f"{side}.mcool" for side in "AB"]
    if own.gate == "U2":
        paths += [own.archived / "holdout" / f"{side}.mcool" for side in "AB"]
    return [Path(path) for path in paths]


def check_inputs(own):
    paths = needed_inputs(own)
    check_exposed(own.gate, own.chroms, paths)
    absent = [str(path) for path in paths if not path.is_file()]
    if absent:
        raise SystemExit(f"{len(absent)} inputs are missing, first: {absent[:3]}")
    if set(own.sizes()) != set(own.chroms):
        raise ValueError("the archived chrom.sizes does not hold the chromosomes of the gate")
    archive.check_files(own.reused.parent, own.gate)          # commit and file list; verify() hashes them
    return paths


def plan(own):
    import shlex
    paths = check_inputs(own)
    print(f"== gate {own.gate}: {len(own.chroms)} chromosomes, {len(paths)} archived inputs present, output {own.folder}"
          f"{'  EXISTS, a run would refuse it' if own.folder.exists() else ''}")
    show = lambda name, command: print(f"  {name}\t{shlex.join(str(part) for part in command)}")
    print(f"  reused\tIS tables, {', '.join(archive.ARMS)}{' and CHESS' if own.gate == 'U2' else ''} of {own.reused}")
    for arm in NEW_ARMS:
        show(f"{arm}.fit_null", fit_command(own(arm)))
        for split in own.queries:
            show(f"{arm}.call_{split}", call_command(own(arm), split))
            show(f"{arm}.cell_{split}", cell_command(own(arm), split, "COMMIT"))


def write_manifest(own):
    """The archived tuning manifest with jointly masked IS."""
    table = pd.read_csv(own.archived / "tuning.manifest.tsv", sep="\t", dtype=str, keep_default_na=False)
    if set(table["pair_id"]) != set(own.tuning):
        raise ValueError("the archived manifest holds other tuning pairs")
    tables = [own.tables(pair, own.tuning[pair]) for pair in table["pair_id"]]
    table.assign(is_a=[str(a) for a, _ in tables], is_b=[str(b) for _, b in tables]).to_csv(
        own.out / "tuning.manifest.tsv", sep="\t", index=False)


def block_all(own, reasons):
    """This arm has no parameters, so every query of the gate is blocked; each gets its own record."""
    from ebmg_gls_caller import run_record_path
    for split in own.queries:
        path = run_record_path(own.loci(split))
        v31.write_json(path, {"caller_mode": V32, "variant": VARIANTS[own.arm], "status": BLOCKED, "reasons": reasons, "calibration": None, "outputs": {}})


def check_all_tables(own, arms):
    """Every IS table that the calls and the fit will read, against the matrices of its pair."""
    from concurrent.futures import ThreadPoolExecutor
    jobs = [(view, pair, samples, view.results) for view in arms.values() for pair, samples in view.queries.items()]
    jobs += [(next(iter(arms.values())), pair, samples, own.tuning_results) for pair, samples in own.tuning.items()]
    with ThreadPoolExecutor(8) as pool:          # hashing releases the GIL
        list(pool.map(lambda job: job[0].check_tables(*job[1:]), jobs))


def tuning_error(log):
    """The message of the exception that ended fit-null, if it is one of TUNING_ERRORS, else None.

    Only the last line that starts with an exception counts. A traceback also prints the source of the ``raise``, where the same
    words stand in an f-string that was never filled in.
    """
    ends = [line for line in log.splitlines() if re.match(r"[A-Za-z_][\w.]*(Error|Exception|Exit|Interrupt)\b", line)]
    found = re.match(rf"ValueError: (ERROR\[(?:{'|'.join(TUNING_ERRORS)})\].*)", ends[-1]) if ends else None
    return found.group(1) if found else None


def caller(own):
    """Archived pair QC is checked again on the matrices themselves, and every IS table on the matrices and its sidecar."""
    own.folder.mkdir(parents=True)           # an existing folder is refused, so no result is ever overwritten
    logs = own.folder / "logs"
    for which in ("tuning", "null"):
        v31.check_pair_qc(own.archived, which)
    arms = {arm: own(arm) for arm in NEW_ARMS}
    check_all_tables(own, arms)
    for view in arms.values():
        for split in view.queries:
            view.loci(split).parent.mkdir(parents=True)
        for name in ("chrom.sizes", "pair_qc.tuning.json", "null_params.v3_1.json"):
            shutil.copyfile(own.archived / name, view.out / name)
        write_manifest(view)
    fitted = []
    for name, code in v31.run_codes({f"fit_null_{arm}": fit_command(arms[arm]) for arm in NEW_ARMS}, logs).items():
        arm, log = name.rsplit("_", 1)[-1], logs / f"{name}.log"
        reason = tuning_error(log.read_text(errors="replace")) if code == 1 else None
        if code == 0:
            fitted.append(arm)
        elif reason:             # a Python error that names its cause; never a killed process
            block_all(arms[arm], [reason])
        else:
            raise SystemExit(f"fit-null of {arm} failed with exit code {code}, see {log}")
    jobs = [(arm, split) for arm in fitted for split in own.queries]
    for start in range(0, len(jobs), CALLS_AT_ONCE):
        batch = jobs[start:start + CALLS_AT_ONCE]
        codes = v31.run_codes({f"call_{arm}_{split}": call_command(arms[arm], split) for arm, split in batch}, logs)
        for arm, split in batch:
            arms[arm].check_call(split, codes[f"call_{arm}_{split}"])          # 0 with a table or 4 with a blocked record; see its log


def cells(own):
    commit, logs = v31.clean_commit(), own.folder / "logs"
    commands, cells_of = {}, {}
    for arm in NEW_ARMS:
        view = own(arm)
        for split in view.queries:
            view.cell(split).mkdir(parents=True)
            (view.cell(split) / "matched").symlink_to(view.matched(split))          # the evaluators look there; only read
            commands[f"cell_{arm}_{split}"] = cell_command(view, split, commit)
            cells_of[f"cell_{arm}_{split}"] = view, split
        if own.gate == "U2":
            (view.out / "holdout").symlink_to(own.archived / "holdout")
    for name, command in commands.items():          # one at a time: a cell takes all cores of the job
        view, split = cells_of[name]
        view.record_exit(split, v31.run_codes({name: command}, logs)[name])
    for view, split in cells_of.values():
        view.status(split)                          # success or qc_blocked, by every witness; anything else stops here


# ── checks ───────────────────────────────────────────────────────────────────

def overall(verdicts):
    """fail, then qc_blocked, then undecidable, then pass; no verdict at all is undecidable."""
    return next((word for word in ("fail", BLOCKED, "undecidable") if word in verdicts), "pass" if verdicts else "undecidable")


def judge_r5(gate, gaps):
    """R5 rows of one arm, judged on the whole declared grid of the gate; a table with any other cells is refused."""
    from benchmark import r5_exact
    rows = gaps[gaps["operating_point"].ne("count_of_M0")] if len(gaps) else pd.DataFrame(columns=r5_exact.KEY)
    return r5_exact.judge_gate(rows, gate, "snap_upgrade")


def upgrade_verdict(gate, mine, internal):
    """The gate together with R5 at native_4kb, which gates R and U1 need. Without that track there is no upgrade verdict."""
    from benchmark import r5_exact
    if r5_exact.NATIVE in r5_exact.tracks_of(gate, "snap_upgrade") and not internal and BLOCKED not in mine:
        raise ValueError(f"ERROR[R5_GRID] gate {gate} has no native_4kb verdict, which an upgrade needs")
    return overall(mine + internal)


def tau_ratios(records, perturbed, null, limit):
    """Rows of the check tau_treat / tau_null per channel. Both pairs need a tau, otherwise the check is qc_blocked."""
    rows = []
    for split in perturbed:
        blocked = [name for name in (split, null) if records[name].get("status") == BLOCKED]
        if blocked:
            rows.append((split, BLOCKED, {"blocked": blocked}))
            continue
        own, reference = (records[name]["calibration"] for name in (split, null))
        ratio = {channel: own["tau"][channel] / reference["tau"][channel] for channel in own["tau"]}
        detail = {"ratio": ratio, "ratio_before_floor": {c: own["hat_tau"][c] / reference["hat_tau"][c] for c in own["hat_tau"]}, "limit": limit}
        rows.append((split, "pass" if max(ratio.values()) <= limit else "fail", detail))
    return rows


def retention(share, before, floor, limit):
    drop = before - share
    return "pass" if share >= floor and drop <= limit + 1e-12 else "fail", {"retention": share, "drop_from_M0": drop, "floor": floor,
                                                                           "max_drop": limit}


def null_rates(view, split, sizes, limit):
    """(verdict, detail) of the null call rate over the callable units, with the same calls over the baseline units beside it.

    Callable units are those the arm can call, as in the calibration of t*; the limit applies to them. Baseline units are the evaluable
    bins before any mask for valid pixels, so they are comparable between arms, and their rate cannot hide that units were lost.
    """
    calls = view.table(split, v31.V31, "boundary.tsv")
    found = v31.null_call_rate(calls, view.table(split, v31.V31, "evaluable.bed"), sizes, limit)
    baseline = v31.null_call_rate(calls, v31.v3_units(view, split, sizes), sizes, limit)
    passed = found.pop("pass")
    return "pass" if passed else "fail", {**found, "baseline_units": baseline["units"], "baseline_value": baseline["value"]}


def check_truth(split, found):
    """A1 is comparable only if every arm was ranked on the same baseline boundaries with the same truth; {name: auprc} if so.

    A boundary that an arm cannot call ranks last there, it never leaves the set."""
    sets = {name: (own["n"], own["prevalence"]) for name, own in found.items()}
    if len(set(sets.values())) != 1:
        raise ValueError(f"ERROR[TRUTH_SET] {split}: boundaries and prevalence differ between arms: {sets}")
    return {name: own["auprc"] for name, own in found.items()}


def reused_gaps(own, arm):
    """Gap rows of a reused arm. The evaluator and every table it read are pinned, so they are not computed again."""
    from benchmark import schema
    table = schema.read_table(own.reused / "evaluation/attribution.tsv")
    return table[table["arm"].eq(arm) & table["gate"].eq(own.gate)].drop(columns=["gate", "arm"]).reset_index(drop=True)


def gap_diagnostic(own, arms, usable, sizes, pool):
    """Origin of the native 4 kb excess beside gaps for every arm; see gap_diagnostic.py. It takes part in no verdict."""
    from benchmark import gap_diagnostic as origin
    jobs = []
    for split in own.queries:
        sets = {}
        for arm, view in arms.items():
            if split in usable[arm]:
                table = view.table(split, v31.V31, "boundary.tsv", "native_4kb")
                sets[arm] = table[table["called_default"]], view.table(split, v31.V31, "evaluable.bed", "native_4kb")
        jobs.append((own.gate, split, str(own.matched(split)), sizes, sets))
    return pd.concat(list(pool.map(origin.split_job, jobs)), ignore_index=True)


def archived_numbers(own):
    """{(check, split): value} of the published verdict, to show that arm M0 is the archived run."""
    path = next(p for p in (own.archived / "evaluation/verdict.tsv", own.archived / "verdict.tsv") if p.is_file())
    table, found = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False), {}
    for row in table.to_dict("records"):
        detail = json.loads(row["detail"])
        if row["check"] in ("R4", "null_call_rate"):
            found["null_call_rate", row.get("split", own.nulls[0])] = detail["value"]
        elif row["check"] in ("R2", "A1_auprc"):
            found["A1_auprc", row.get("split", (own.perturbed or [None])[0])] = detail.get(v31.V31, detail.get("v3_1"))
    return found


def _run(job):
    function, arguments = job
    return function(arguments)


def evaluate(own, workers):
    from concurrent.futures import ProcessPoolExecutor
    from benchmark import metrics_evaluator as me, r5_exact, schema
    from benchmark.contract import load_contract
    validation = load_contract()["v3_2_validation"]
    rules, history = validation["development"]["limits"], validation["R5"]
    folder, sizes, checks, r5, parts = own.folder / "evaluation", own.sizes(), [], [], []
    folder.mkdir()
    arms = {arm: own(arm) for arm in MASKS}
    null = own.nulls[0]
    word = lambda passed: "pass" if passed else "fail"

    def note(arm, check, split, verdict, role="gate", **detail):
        checks.append({"gate": own.gate, "arm": arm, "check": check, "split": split, "role": role, "verdict": verdict,
                       "detail": json.dumps(detail, default=float)})

    def fpr_threshold(view, tool, target):
        calls, units = view.table(null, tool, "boundary.tsv"), view.table(null, tool, "evaluable.bed")
        return me.calibrate_equal_fpr({null: (calls["score"].to_numpy(), len(units))}, target)["threshold"]

    share_of = lambda view, split: view.run_record(split)["units"]["eligible_over_evaluable_20kb"]
    before = {split: share_of(arms["M0"], split) for split in own.queries}
    states = {arm: {split: view.status(split) for split in own.queries} for arm, view in arms.items()}
    usable_of = {arm: [split for split in own.queries if states[arm][split][0] == "success"] for arm in arms}
    auprc = {split: check_truth(split, {"v2": own.auprc(split, v31.V2, sizes), **{
        arm: view.auprc(split, v31.V31, sizes) for arm, view in arms.items() if split in usable_of[arm]}}) for split in own.perturbed}
    m0_native = {split: int(arms["M0"].table(split, v31.V31, "boundary.tsv", "native_4kb")["called_default"].sum())
                 for split in own.queries} if own.gate != "U2" else {}

    for arm, view in arms.items():
        state, usable = states[arm], usable_of[arm]
        for split in own.queries:
            note(arm, "outcome", split, "pass" if split in usable else BLOCKED, reason=state[split][1])
        calls = {split: view.table(split, v31.V31, "boundary.tsv") for split in usable}
        for split in own.nulls:
            if split not in usable:
                note(arm, "null_call_rate", split, BLOCKED)
                continue
            verdict, detail = null_rates(view, split, sizes, rules["null_call_rate"])
            note(arm, "null_call_rate", split, verdict, **detail)
        for split in own.queries:
            if split in usable:
                verdict, detail = retention(share_of(view, split), before[split], rules["R6_floor"][own.gate], rules["R6_max_drop"])
                note(arm, "R6", split, verdict, **detail)
            else:
                note(arm, "R6", split, BLOCKED)
        strict, loose = (fpr_threshold(view, v31.V31, x) if own.perturbed and null in usable else np.nan for x in (0.001, 0.005))
        for split in own.perturbed:
            if split not in usable:
                for check in ("A1_auprc", "R3_calls_at_fpr_0.001"):
                    note(arm, check, split, BLOCKED)
                continue
            value, v2, m0 = (auprc[split][name] for name in (arm, "v2", "M0"))
            note(arm, "A1_auprc", split, word(value >= v2 + rules["A1_gain_over_v2"] and value >= m0 - rules["A1_max_loss_to_M0"]),
                 value=value, v2=v2, M0=m0)
            baseline = fpr_threshold(view, v31.V2, 0.001)
            count = {tool: len(me.operating_sets(table, threshold=at)["equal_fpr"][0]) if np.isfinite(at) else None
                     for tool, table, at in ((arm, calls[split], strict), ("v2", view.table(split, v31.V2, "boundary.tsv"), baseline))}
            verdict = BLOCKED if null not in usable else "undecidable" if None in count.values() else word(count[arm] >= 2.5 * count["v2"])
            note(arm, "R3_calls_at_fpr_0.001", split, verdict, role="gate" if own.gate == "R" else "report", **count)
        if arm in TAU_ARMS:
            for split, verdict, detail in tau_ratios({name: view.run_record(name) for name in own.queries}, own.perturbed, null, rules["tau_ratio"]):
                note(arm, "tau_treat_over_null", split, verdict, **detail)
        if arm in NEW_ARMS:
            for split in own.queries:          # also of blocked pairs, where tau is most in doubt; M1-M3 never measured it
                found = (view.run_record(split).get("calibration") or {}).get("autocorrelation")
                if found:
                    note(arm, "tau_by_smoothness", split, "differs" if any(row["differs"] for row in found.values()) else "similar",
                         role="report", **{channel: row["tau_by_smoothness"] for channel, row in found.items()})

        # R5 and held-out ATA. M0 and the reused arms keep their archived tables.
        points, native = {}, {}
        for split in usable:
            points[split] = {"default": calls[split][calls[split]["called_default"]]}
            if own.perturbed:
                points[split]["top_200"] = me.operating_sets(calls[split], top_k=200)["top_200"][0]
                if null in usable:
                    points[split]["equal_fpr_0.005"] = me.operating_sets(calls[split], threshold=loose)["equal_fpr"][0]
            if own.gate != "U2":
                table = view.table(split, v31.V31, "boundary.tsv", "native_4kb").sort_values("rank")
                native[split] = {"default": table[table["called_default"]], "count_of_M0": table.head(m0_native[split])}
        if arm == "M0":
            gaps = schema.read_table(own.archived / "evaluation/gap_enrichment.tsv").drop(columns=["judged", "verdict"])
        elif arm in archive.ARMS:
            gaps = reused_gaps(own, arm)
        else:
            jobs = [job for split in usable for job in view.gap_jobs(split, sizes, points[split], native.get(split))]
            jobs += [view.ata_job(split, points[split]["top_200"]) for split in own.perturbed
                     if split in usable and len(points[split]["top_200"])]
            with ProcessPoolExecutor(workers) as pool:
                found = [table for table in pool.map(_run, jobs) if isinstance(table, pd.DataFrame)]
            gaps = pd.concat(found, ignore_index=True) if found else pd.DataFrame()
        if len(gaps):
            parts.append(gaps.assign(gate=own.gate, arm=arm))
        if len(usable) < len(own.queries):           # the Holm family is fixed over all queries, so it cannot be judged
            note(arm, "R5", "all", BLOCKED, blocked=[split for split in own.queries if split not in usable])
        else:
            judged = judge_r5(own.gate, gaps)
            r5.append(judged.assign(gate=own.gate, arm=arm))
            for role, rows in judged.groupby("role"):
                note(arm, "R5" if role == "gate" else "R5_native_4kb", "all", overall(list(rows["verdict"])), role=role, **r5_exact.summary(rows))
        if own.perturbed:
            values = [view.out / f"evaluation/ata/{v31.V31}.{split}.top_200.loci.tsv" for split in own.perturbed]
            if any(split not in usable for split in own.perturbed):
                note(arm, "top_200_ATA", "all", BLOCKED)
            elif not all(path.is_file() for path in values):
                note(arm, "top_200_ATA", "all", "undecidable", reason="a query has no default call")
            else:
                result = v31.two_fold([[v31.ata_values(path) for path in values], [own.ata_v2(split) for split in own.perturbed]], sizes)
                note(arm, "top_200_ATA", "all", word(result["ci_low"] >= rules["ATA_noninferiority"]), **result)
        if arm == "M0":
            for track, name in ((r5_exact.UNIFIED, "history_unified_20kb"), (r5_exact.NATIVE, "history_native_4kb")):
                rows, known = judged[judged["track"].eq(track)], history[name].get(f"gate_{own.gate}")
                if known:
                    found = {"family": int(rows["family_size"].iloc[0]), "failed": int(rows["verdict"].eq("fail").sum())}
                    note(arm, f"M0_reproduces_R5_{track}", "all", word(all(found[key] == known[key] for key in found)), archived=known, recomputed=found)
            made = {(row["check"], row["split"]): json.loads(row["detail"]).get("value") for row in checks if row["arm"] == "M0"}
            for (check, split), value in archived_numbers(own).items():
                same = made.get((check, split)) is not None and np.isclose(made[check, split], value, rtol=1e-9, atol=0)
                note(arm, f"M0_reproduces_{check}", split, word(bool(same)), archived=value, recomputed=made.get((check, split)))
        mine = [row["verdict"] for row in checks if row["arm"] == arm and row["role"] == "gate"]
        note(arm, "gate", "all", overall(mine), role="summary", blocked=BLOCKED in mine)
        internal = [row["verdict"] for row in checks if row["arm"] == arm and row["role"] == "snap_internal_upgrade"]
        note(arm, "upgrade", "all", upgrade_verdict(own.gate, mine, internal), role="summary", internal=internal)

    if own.gate == "U2":
        chess_report(own, sizes, note)
    with ProcessPoolExecutor(min(workers, len(own.queries))) as pool:
        schema.write_table(gap_diagnostic(own, arms, usable_of, sizes, pool), folder / "gap_diagnostic.tsv")
    schema.write_table(pd.concat(parts, ignore_index=True), folder / "attribution.tsv")
    schema.write_table(pd.concat(r5, ignore_index=True), folder / "r5.tsv")
    v31.write_verdict(checks, folder / "checks.tsv")


def chess_report(own, sizes, note):
    """CHESS on the two queries of U2, reported only. A failure keeps its reason."""
    from benchmark import metrics_evaluator as me, schema
    split_path = lambda split, suffix: own.reused / "chess" / split / schema.file_name("CHESS", *own.harness_name(split), "unified_20kb", suffix)
    for split in own.queries:
        path = own.reused / "chess" / split / "outcomes.tsv"
        table = schema.read_table(path) if path.is_file() else pd.DataFrame(columns=["outcome", "reason"])
        outcome = table["outcome"].iloc[0] if len(table) else "error"
        if outcome != "success":
            note("CHESS", "outcome", split, outcome, role="report", reason=str(table["reason"].iloc[0]) if len(table) else "the reference pair failed")
            continue
        calls, units = schema.read_table(split_path(split, "boundary.tsv"), "boundary"), schema.read_bed(split_path(split, "evaluable.bed"))
        detail = {"default_calls": int(calls["called_default"].sum()), "units": len(units)}
        if split in own.nulls:
            detail["null_call_rate"] = me.null_rate(calls, len(units))["FDP_null"]
        else:
            detail["A1_auprc"] = own.auprc(split, None, sizes, calls)["auprc"]
        note("CHESS", "outcome", split, "pass", role="report", **detail)


class Views:
    """The archive view of a gate that also makes the views of its arms: own.queries, own("M2")."""

    def __init__(self, gate, root, outputs=OUTPUTS, external=None):
        self._make = lambda arm: arm_of(gate, arm, root, outputs, external)
        self._base = self._make("M0")

    def __call__(self, arm):
        return self._make(arm)

    def __getattr__(self, name):
        return getattr(self.__dict__["_base"], name)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("step", choices=["plan", "caller", "cells", "evaluate"])
    parser.add_argument("gate", choices=list(ARCHIVED))
    parser.add_argument("--root", default=str(DEFAULT_ROOT), help="output folder; default: %(default)s")
    parser.add_argument("--workers", type=int, default=8, help="processes of evaluate; default: %(default)s")
    args = parser.parse_args(argv)
    own = Views(args.gate, args.root)
    if args.step == "plan":
        plan(own)
        return
    if os.uname().nodename.startswith("cli-"):
        raise SystemExit("compute nodes only; submit the steps with v32_dev.sh")
    print(f"code {v31.clean_commit()}", flush=True)
    check_inputs(own)
    archive.verify(own.reused.parent, args.gate)          # each step is a process of its own and trusts nothing it has not hashed
    {"caller": lambda: caller(own), "cells": lambda: cells(own),
     "evaluate": lambda: evaluate(own, args.workers)}[args.step]()


if __name__ == "__main__":
    main()
