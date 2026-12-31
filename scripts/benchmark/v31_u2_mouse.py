#!/usr/bin/env python3
"""Gate U2 of caller v3_1_1d: mESC CTCF-AID replicates of Nora et al. 2017 on chr2 (contract v3_1_validation.gate_U2).

  --dry-run          check files, depths, tables and contract, and print the plan; reads no matrix
  preflight ARM      primary arm only: matrix QC before the full run, written to u2_preflight.json; no insulation, no caller
  ready ARM          primary arm only: check that record and write down why the auxiliary arm is not run; reads JSON only
  thin ARM SAMPLE    thin one library to the chr2 depth of the arm and balance it
  prepare ARM        manifests, chromosome sizes and the check of every input
  caller ARM         pair QC of the tuning and the null pairs, fit-null, then the calls of both queries
  cells ARM          harness cells of v3.1, v2 and all other tools, and the matrices of the held-out fold
  evaluate ARM       the checks of the arm, written to verdict.tsv
  guard ARM NAME -- COMMAND   auxiliary arm only: run COMMAND, record a failure and still end with success
  status ARM         auxiliary arm only: write aux_status.json from what guard has recorded

The arm primary_deep decides the gate. The arm aux_lowdepth was to repeat the analysis with the shallow second replicate.
It failed its matrix QC under contract v1.2.2 and is not run again: ``ready`` copies that verdict into aux_status.json.
Nothing of it can stop, change or fail primary_deep. v31_u2_mouse.sh runs the steps.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from benchmark import v31_human as v31

REPO = Path(__file__).resolve().parents[2]
PROJECT = Path("/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff")
DEFAULT_ROOT = PROJECT / "outputs/v3_1_u2_mouse_v1_2_3"
DATA = PROJECT / "data/benchmarks/u2_mouse_nora2017_reps"
ANNOTATION = PROJECT / "data/benchmark_external/mm10"
CHROM, SEED, TOOL_SEED = "chr2", 20261228, 11
GATE_CPUS, TOOL_CPUS = 48, 12          # cores of the gate job; four cells run side by side
CHROMS = [CHROM]
RESOLUTIONS = (4000, 10000, 20000)
WAIVER, TARGET_PROTOCOL = "U2_G1E_INSITU_TO_NORA_DILUTION_V1_2_1", "Dilution Hi-C"
FILES = {"mESC_CTCF_UT": "mESC_CTCF_UT.4DNES87HWQAX", "mESC_CTCF_auxin2d": "mESC_CTCF_auxin2d.4DNES7UKQHOX",
         "G1E-ER4_earlyG1": "G1E-ER4_earlyG1.4DNESL3AW546", "G1E-ER4_midG1": "G1E-ER4_midG1.4DNESWLWNWV8",
         "G1E-ER4_lateG1": "G1E-ER4_lateG1.4DNESWNF3Y23"}
PEAKS = {"CTCF": "4DNFI28QA1RF.bed", "RAD21": "4DNFIIN8X1PC.bed"}
MM10 = ("gap.txt.gz", "cytoBand.txt.gz", "mm10-blacklist.v2.bed.gz")
TUNING = {f"G1E-ER4_{phase}_bio1_bio2": (f"G1E-ER4_{phase}_bio1", f"G1E-ER4_{phase}_bio2")
          for phase in ("earlyG1", "midG1", "lateG1")}
CHESS_PAIR = TUNING["G1E-ER4_midG1_bio1_bio2"]       # external null pair of the CHESS thresholds
UT, AUXIN, NAME = "mESC_CTCF_UT_bio", "mESC_CTCF_auxin2d_bio", "mESC_CTCF_UT_vs_auxin2d"
REPLICATES = {"call_rep1": (UT + "1", AUXIN + "1"), "call_rep2": (UT + "2", AUXIN + "2")}
SHALLOW = AUXIN + "2"
LIBRARIES = sorted({s for pair in (*TUNING.values(), *REPLICATES.values()) for s in pair})
V31, V2, BS = v31.V31, v31.V2, "cooltools_delta_BS"
TOOLS = ["SNAP-HiC-Diff", BS, "cooltools_delta_IS", "cooltools_delta_IS_4kb", "TADCompare", "hicDifferentialTAD",
         "DiffDomain", "CHESS"]
QC_ERRORS = ("PAIR_QC", "ICE_NOT_CONVERGED", "NAN_WEIGHT_GROWTH", "DEPTH_BELOW_TARGET", "DEPTH_MISMATCH", "TUNING_OUTLIER")


@dataclass(frozen=True)
class Plan:
    target: int            # cis contacts of chr2 in every matrix: the exact minimum over ``depth_over``
    depth_over: tuple
    call: str              # the split with the perturbation; its held-out fold is the other replicate
    null: str
    gates: bool            # whether the arm decides gate U2

    @property
    def queries(self):
        return {self.call: REPLICATES[self.call], self.null: (UT + "1", UT + "2")}

    @property
    def samples(self):
        return list(dict.fromkeys(s for pair in (*TUNING.values(), *self.queries.values()) for s in pair))


PRIMARY, AUXILIARY = "primary_deep", "aux_lowdepth"
ARMS = {PRIMARY: Plan(13_537_913, tuple(s for s in LIBRARIES if s != SHALLOW), "call_rep1", "null", True),
        AUXILIARY: Plan(4_239_281, tuple(LIBRARIES), "call_rep2", "null_lowdepth", False)}
HOLDOUT_TARGET = ARMS[AUXILIARY].target       # the deepest depth that both replicates of auxin2d reach


def raw(sample, resolution=4000, data=DATA):
    line, bio = sample.rsplit("_bio", 1)
    return f"{data}/{FILES[line]}.bio{bio}.mcool::/resolutions/{resolution}"


class Arm:
    def __init__(self, name, root, data=DATA, annotation=ANNOTATION):
        self.name, self.plan, self.root = name, ARMS[name], Path(root).resolve() / name
        self.data, self.annotation = Path(data), Path(annotation)
        v31.refuse_kept(self.root)
        self.results = self.root / "gate_b_human/run/tune/results"
        self.thinned = self.root / "gate_b_human/run/main/results"
        self.out = self.root / "gate_U2"
        self.steps = self.root / "steps"
        self.queries = self.plan.queries

    def raw(self, sample, resolution=4000):
        return raw(sample, resolution, self.data)

    def query_name(self, split):
        return f"{NAME}.{split}"

    def loci(self, split, caller=V31):
        if caller == V31:
            return self.out / "calls" / V31 / split / "is_change_loci.tsv"
        name = self.query_name(split)
        return self.results / f"multiscale/r4000/{name}/is_change/{name}_is_change_loci.tsv"

    def cools(self, sample):
        return [str(self.results / f"balanced/{sample}/{sample}__{c}_iced.cool") for c in CHROMS]

    def runs(self, split, group):
        return self.out / "runs" / split / group


# ── checks before anything runs ──────────────────────────────────────────────

def chrom_depths(summary, chrom=CHROM):
    """{library: cis contacts of one chromosome}; every resolution has to give the same count."""
    table = pd.read_csv(summary, sep="\t", dtype=str, keep_default_na=False)
    table = table[table["chrom"].eq(chrom)]
    result = {}
    for sample in LIBRARIES:
        own = table[table["mcool"].eq(raw(sample).split("::")[0].rsplit("/", 1)[1])]
        if set(own["resolution_bp"].astype(int)) != set(RESOLUTIONS) or own["cis_contacts"].nunique() != 1:
            raise ValueError(f"{sample}: {chrom} needs one cis count at {', '.join(map(str, RESOLUTIONS))} bp")
        if not own["cis_only_ice_converged"].eq("True").all():
            raise ValueError(f"{sample}: ICE did not converge on {chrom} at full depth")
        result[sample] = int(own["cis_contacts"].iloc[0])
    return result


def check_design(depths):
    """The depths, samples and waiver of this file against the data, the contract and the two sample tables."""
    from benchmark.contract import load_contract
    from ebmg_v31_caller import WAIVERS, sample_kind
    from knn_background import read_sample_units
    from locus_fdr import read_null_pairs
    rules, units = load_contract()["v3_1_validation"]["gate_U2"], REPO / "config/benchmark_sample_units.tsv"
    for name, plan in ARMS.items():
        shallowest = min(plan.depth_over, key=depths.get)
        if depths[shallowest] != plan.target:
            raise ValueError(f"{name}: the shallowest matrix {shallowest} has {depths[shallowest]} cis contacts, not {plan.target}")
        listed = rules["arms"][name]
        found = {"target_cis": plan.target, "queries": {k: list(v) for k, v in plan.queries.items()}, "decides_the_gate": plan.gates}
        if any(listed[key] != value for key, value in found.items()):
            raise ValueError(f"{name} differs from the contract")
        if sample_kind(units, sorted({s for pair in plan.queries.values() for s in pair}))["protocol"] != TARGET_PROTOCOL:
            raise ValueError(f"the queries of {name} are not {TARGET_PROTOCOL}")
    waiver = rules["cross_protocol_waiver"]
    registered = {"species": waiver["species"], "tuning_protocols": [waiver["from"]], "target_protocol": waiver["to"]}
    if rules["chromosomes"] != CHROMS or waiver["id"] != WAIVER or WAIVERS.get(WAIVER) != registered:
        raise ValueError("chromosome or waiver differ from the contract")
    if TUNING.get(rules["chess_reference_pair"]) != CHESS_PAIR:
        raise ValueError("the CHESS reference pair differs from the contract")
    pairs = read_null_pairs(REPO / rules["null_pairs_table"], read_sample_units(units))
    if {row.pair_id: (row.sample_a, row.sample_b) for row in pairs.itertuples()} != TUNING:
        raise ValueError("the tuning pairs differ from the registered table")


def check_files(arm):
    names = [raw(s).split("::")[0].rsplit("/", 1)[1] for s in LIBRARIES] + [*PEAKS.values(), "PREPROCESS_SUMMARY.tsv", "BED_SUMMARY.tsv"]
    absent = [str(arm.data / n) for n in names if not (arm.data / n).is_file()]
    absent += [str(arm.annotation / n) for n in MM10 if not (arm.annotation / n).is_file()]
    if absent:
        raise SystemExit(f"{len(absent)} inputs are missing: {', '.join(absent)}")
    beds = pd.read_csv(arm.data / "BED_SUMMARY.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("file")["sha256"]
    for name in PEAKS.values():
        if hashlib.sha256((arm.data / name).read_bytes()).hexdigest() != beds[name]:
            raise ValueError(f"{name} is not the file of BED_SUMMARY.tsv")


def check_inputs(arm):
    check_files(arm)
    depths = chrom_depths(arm.data / "PREPROCESS_SUMMARY.tsv")
    check_design(depths)
    return depths


def dry_run(arms):
    """Everything that can be checked without a matrix, then the plan of every arm."""
    for arm in arms:
        depths, plan = check_inputs(arm), arm.plan
        print(f"== {arm.name}: {CHROM}, {plan.target} cis contacts, {'decides gate U2' if plan.gates else 'auxiliary, decides nothing'}")
        print(f"output {arm.out}{'  EXISTS, a real run would refuse it' if arm.out.exists() else ''}")
        for sample in plan.samples:
            print(f"  thin {sample}\t{depths[sample]}\tp = {plan.target / depths[sample]:.4f}")
        steps = {**{f"qc_{which}": qc_command(arm, which) for which in ("tuning", "null")}, "fit_null": fit_command(arm),
                 **{f"call_{split}": call_command(arm, split) for split in arm.queries},
                 **{f"cell_{split}_{group}": cell_command(arm, split, group, "COMMIT") for split in arm.queries for group in ("main", "v2")}}
        for name, command in steps.items():
            print(f"  {name}\t{Path(command[1]).name} -> {next(str(command[i + 1]) for i, p in enumerate(command) if p in OUTPUT_OPTIONS)}")
    if AUXILIARY not in {arm.name for arm in arms}:
        print(f"== {AUXILIARY}: not run again, qc_blocked since contract v1.2.2")
    print("dry run passed; no matrix was read and nothing was written")


# ── commands ─────────────────────────────────────────────────────────────────

OUTPUT_OPTIONS = ("--out", "--out-primary", "--out-dir")


def thin_command(arm, sample, out=None, threads=8):
    return [sys.executable, REPO / "scripts/thin_cool.py", "thin", "--sample-id", sample, "--input", arm.raw(sample),
            "--expected-chroms", CHROM, "--sample-units", REPO / "config/benchmark_sample_units.tsv",
            "--target-cis", arm.plan.target, "--seed", SEED, "--out-dir", out or arm.thinned, "--threads", threads]


def manifest_rows(arm):
    """The tuning pairs with everything fit-null reads, and the untreated replicates for a QC report of their own."""
    tuning = [{"pair_id": pair, "is_a": v31.insulation(arm.results, a), "is_b": v31.insulation(arm.results, b),
               "cool_a": ",".join(arm.cools(a)), "cool_b": ",".join(arm.cools(b)),
               "meltron_tables": ",".join(v31.meltron(arm.results, f"{a}_vs_{b}"))} for pair, (a, b) in TUNING.items()]
    a, b = arm.queries[arm.plan.null]
    return tuning, [{"pair_id": arm.plan.null, "cool_a": ",".join(arm.cools(a)), "cool_b": ",".join(arm.cools(b))}]


qc_command = v31.qc_command


def fit_command(arm):
    return [sys.executable, REPO / "scripts/ebmg_v31_caller.py", "fit-null", "--manifest", arm.out / "tuning.manifest.tsv",
            "--null-pairs", REPO / "config/mouse_u2_tuning_null_pairs.tsv", "--sample-units", REPO / "config/benchmark_sample_units.tsv",
            "--chrom-sizes", arm.out / "chrom.sizes", "--pair-qc", arm.out / "pair_qc.tuning.json",
            "--target-cis", arm.plan.target, "--target-protocol", TARGET_PROTOCOL, "--cross-protocol-waiver", WAIVER,
            "--out", arm.out / "null_params.v3_1.json"]


def call_command(arm, split):
    (a, b), name, table = arm.queries[split], arm.query_name(split), arm.loci(split)
    return [sys.executable, REPO / "scripts/call_is_change_loci.py",
            "--candidate-regions", arm.results / f"multiscale/r4000/{name}/candidate_union.tsv",
            "--is-a", v31.insulation(arm.results, a), "--is-b", v31.insulation(arm.results, b),
            "--cool-a", *arm.cools(a), "--cool-b", *arm.cools(b), "--config", REPO / "config/config.yaml",
            "--out-primary", table, "--out-preliminary", table.with_name("preliminary.tsv"),
            "--out-masked", table.with_name("masked.bed"), "--log", table.with_name("caller.log"),
            "--meltron-tables", *v31.meltron(arm.results, name), "--samples", a, b,
            "--sample-units", REPO / "config/benchmark_sample_units.tsv",
            "--out-20kb", table.with_name("calls_20kb.tsv"), "--out-evaluable-20kb", table.with_name("evaluable_20kb.bed"),
            "--caller-mode", "v3_1_1d", "--target-cis", arm.plan.target, "--null-params-json", arm.out / "null_params.v3_1.json"]


def harness_split(split):
    return split if split in REPLICATES else "null"


def chess_reference(arm):
    return arm.out / f"chess_reference/tables/CHESS.reference.{CHESS_PAIR[0]}_vs_{CHESS_PAIR[1]}.null.tsv"


def cell_command(arm, split, group, commit):
    """main: v3.1 and every other tool. v2: the same harness on the calls of caller v2."""
    a, b = arm.queries[split]
    command = [sys.executable, REPO / "scripts/benchmark/run_pilot.py", "--cool-a", arm.raw(a), "--cool-b", arm.raw(b),
               "--comparison", NAME, "--split", harness_split(split), "--out-dir", arm.runs(split, group), "--chrom", CHROM,
               "--target-depth", arm.plan.target, "--depth-match-scope", "per_chrom", "--seed", TOOL_SEED, "--cpus", TOOL_CPUS,
               "--snap-loci", arm.loci(split, V31 if group == "main" else V2), "--snap-is-a", v31.insulation(arm.results, a),
               "--snap-is-b", v31.insulation(arm.results, b), "--snap-commit", commit,
               "--tools", *(TOOLS if group == "main" else TOOLS[:1])]
    if group == "main" and chess_reference(arm).is_file():       # without it the harness records CHESS as an error
        command += ["--chess-reference", chess_reference(arm)]
    return command


def matched_command(pair, out, target, arm):
    return [sys.executable, REPO / "scripts/benchmark/cis_depth.py", "--cool-a", arm.raw(pair[0]), "--cool-b", arm.raw(pair[1]),
            "--out-dir", out, "--chrom", CHROM, "--target", target, "--seed", TOOL_SEED, "--depth-match-scope", "per_chrom"]


def holdout_pair(arm):
    return next(pair for split, pair in REPLICATES.items() if split != arm.plan.call)


def check_holdout(arm):
    """Stop unless the held-out matrices are finished, at their depth, from the other replicate, and converged where ATA reads them."""
    from benchmark.cis_depth import verify_matched
    return verify_matched(arm.out / "holdout", target=HOLDOUT_TARGET, chroms=CHROMS, inputs=map(arm.raw, holdout_pair(arm)),
                          converged_at=20000)


def background_audits(arm):
    return {w: arm.results / f"window_scales/r4000/w{w}/audits/knn_background.json" for w in v31.SCALES}


def background_note(arm):
    """How coarse the global-null p-values of every window size are. Reported, never judged."""
    result = {}
    for w, path in background_audits(arm).items():
        own = json.loads(path.read_text())
        if own["background_mode"] != "global_null":
            raise ValueError(f"{path}: the background was checked as {own['background_mode']}, not global_null")
        result[f"w{w}"] = {key: own[key] for key in ("valid_rows", "below_knn_floor", "empirical_p_resolution")}
    low = [w for w, own in result.items() if own["below_knn_floor"]]
    return {"scales": result, "below_knn_floor": low, "note": f"{', '.join(low)}: fewer rows than the floor of the knn mode, so the "
            "smallest empirical p-value is empirical_p_resolution" if low else None}


# ── before the full run ──────────────────────────────────────────────────────

PREFLIGHT = "u2_preflight.json"


def preflight_targets():
    from benchmark.contract import load_contract
    return {"arm": PRIMARY, "chrom": CHROM, "target_cis": ARMS[PRIMARY].target, "holdout_cis": HOLDOUT_TARGET, "seed": SEED,
            "limits": load_contract()["v3_1_validation"]["pair_qc"]["limits"]}


def qc_lines(log):
    """The QC errors in one log; an empty list means that the step failed for another reason."""
    lines = Path(log).read_text(errors="replace").splitlines()
    return list(dict.fromkeys(line.strip().split(": ", 1)[-1] for line in lines
                              if any(re.search(rf"^\w+: ERROR\[{name}\]", line.strip()) for name in QC_ERRORS)))


def preflight(arm):
    """Thin the nine libraries and build the held-out pair, then judge only their matrices.

    Tuning and null pairs are judged by pair_qc.py. The two treatment pairs get the same metrics beside the same limits, but the
    contract never judges treatment against control by them, because a perturbation may change P(s): they cannot block the gate.
    """
    from types import SimpleNamespace
    from benchmark.cis_depth import converged, verify_matched
    from pair_qc import judge, measure
    if not arm.plan.gates:
        raise ValueError(f"{arm.name} is not run again, so it has no preflight")
    root, commit, targets = arm.root.parent, v31.clean_commit(), preflight_targets()
    folder, path = root / "preflight", root / PREFLIGHT
    if path.exists() or folder.exists():
        raise SystemExit(f"{path} or {folder} exists already; a preflight is never overwritten")
    check_inputs(arm)
    folder.mkdir(parents=True)
    logs, thinned, holdout = folder / "logs", folder / "thinned", folder / "holdout"
    bench = os.environ["BENCH"]                 # the environment of the step ``cells``, which builds these matrices later
    commands = {f"thin_{sample}": thin_command(arm, sample, thinned, GATE_CPUS // len(arm.plan.samples)) for sample in arm.plan.samples}
    commands["holdout"] = ["env", f"PATH={bench}:{os.environ['PATH']}", f"{bench}/python",
                           *matched_command(holdout_pair(arm), holdout, HOLDOUT_TARGET, arm)[1:]]
    failed, reasons = v31.run_all(commands, logs, tolerate=True), []
    for name in failed:
        found = qc_lines(logs / f"{name}.log")
        if not found:
            raise SystemExit(f"{name} failed for a reason that is not QC, see {logs / name}.log")
        reasons += found

    cool = lambda sample: thinned / f"balanced/{sample}/{sample}__{CHROM}_iced.cool"
    made = {sample for sample in arm.plan.samples if f"thin_{sample}" not in failed}
    groups = {"tuning": TUNING, "null": {arm.plan.null: arm.queries[arm.plan.null]}}
    groups = {which: {name: pair for name, pair in pairs.items() if set(pair) <= made} for which, pairs in groups.items()}
    own, commands = SimpleNamespace(out=folder), {}
    for which, pairs in groups.items():
        if pairs:
            for suffix, column, uri in (("manifest", "cool", cool), ("totals", "total", lambda sample: arm.raw(sample, 20000))):
                pd.DataFrame([{"pair_id": name, f"{column}_a": uri(a), f"{column}_b": uri(b)} for name, (a, b) in pairs.items()]
                             ).to_csv(folder / f"{which}.{suffix}.tsv", sep="\t", index=False)
            commands[f"qc_{which}"] = qc_command(own, which)
    if commands:
        v31.run_all(commands, logs)
    judged = {}
    for which, pairs in groups.items():
        found = json.loads((folder / f"pair_qc.{which}.json").read_text())["pairs"] if pairs else {}
        judged |= {name: {key: found[name][key] for key in ("status", "reasons", "metrics")} for name in pairs}
        blocked = [f"ERROR[PAIR_QC] {name}: {'; '.join(found[name]['reasons'])}" for name in pairs if found[name]["status"] != "pass"]
        reasons += blocked
        if pairs and not blocked:
            v31.check_pair_qc(folder, which)          # the very check of the step ``caller``

    ice = {}
    if "holdout" not in failed:
        ice = {f"{side}_{resolution}": converged(f"{holdout}/{side}.mcool::resolutions/{resolution}") for side in "AB" for resolution in (4000, 20000)}
        verify_matched(holdout, target=HOLDOUT_TARGET, chroms=CHROMS, inputs=map(arm.raw, holdout_pair(arm)))
        reasons += [f"ERROR[ICE_NOT_CONVERGED] holdout {side} at 20000 bp" for side in "AB" if not ice[f"{side}_20000"]]

    treatment, sides = {}, {}
    if set(arm.queries[arm.plan.call]) <= made:
        sides[arm.plan.call] = (arm.queries[arm.plan.call], [str(cool(sample)) for sample in arm.queries[arm.plan.call]])
    if "holdout" not in failed:
        sides[next(s for s in REPLICATES if s != arm.plan.call)] = (
            holdout_pair(arm), [f"{holdout}/{side}.mcool::resolutions/4000" for side in "AB"])
    for name, (pair, uris) in sides.items():
        metrics = measure([uris[0]], [uris[1]], None, *(arm.raw(sample, 20000) for sample in pair))
        within, over = judge(metrics, targets["limits"])
        treatment[name] = {"within_limits": within == "pass", "over": over, "metrics": metrics, "matrices": uris}
    depths = {sample: json.loads((thinned / f"depth/{sample}.depth.json").read_text()) for sample in sorted(made)}
    status = "qc_blocked" if reasons else "pass"
    v31.write_json(path, {
        "schema": "v31-u2-preflight/1", "commit": commit, "status": status, "reasons": reasons, **targets, "pair_qc": judged,
        "treatment_pairs_report_only": treatment, "holdout_ice_converged": ice,
        "thinning": {sample: {key: own[key] for key in ("cis_contacts", "probability", "nan_weight_status", "by_chrom")}
                     for sample, own in depths.items()}})
    print(f"{status}: {path}", *reasons, sep="\n")


def read_preflight(root):
    """The preflight record of this output folder; the full run needs a pass that was made by the same code."""
    path = Path(root) / PREFLIGHT
    if not path.is_file():
        raise ValueError(f"ERROR[U2_PREFLIGHT] {path} is missing; run v31_u2_mouse.sh preflight-submit first")
    record = json.loads(path.read_text())
    wanted = {**preflight_targets(), "commit": json.loads((Path(root) / "code_provenance.json").read_text()).get("commit")}
    wrong = [key for key, value in wanted.items() if value is None or record.get(key) != value]
    if wrong:
        raise ValueError(f"ERROR[U2_PREFLIGHT] {path} does not fit this run: {', '.join(wrong)}")
    if record.get("status") != "pass" or record.get("reasons"):
        raise ValueError(f"ERROR[U2_PREFLIGHT] {path} is {record.get('status')}: {'; '.join(record.get('reasons') or [])}")
    return record


def preserved_status():
    """aux_status.json of the auxiliary arm, taken from its verified failure under contract v1.2.2."""
    from benchmark.contract import load_contract
    rules = load_contract()["v3_1_validation"]["gate_U2"]["arms"][AUXILIARY]["disposition"]
    source = PROJECT / rules["source"]
    if hashlib.sha256(source.read_bytes()).hexdigest() != rules["sha256"]:
        raise ValueError(f"{source} is not the record that the contract names")
    old = json.loads(source.read_text())
    lines = [line for own in old["failures"] for line in own["errors"]]
    growth = {m[1]: float(m[2]) for line in lines
              if (m := re.search(rf"ERROR\[NAN_WEIGHT_GROWTH\] (\S+) {CHROM}: .* grew by (\d+\.\d+)$", line))}
    if old["status"] != "qc_blocked" or old["target_cis"] != ARMS[AUXILIARY].target or growth != rules["nan_weight_growth"]:
        raise ValueError(f"{source} does not show the failure that the contract names")
    return {"arm": AUXILIARY, "status": "qc_blocked", "reason": "NAN_WEIGHT_GROWTH", "rerun": False,
            "role": "auxiliary; it never changes the verdict of primary_deep", "target_cis": ARMS[AUXILIARY].target,
            "nan_weight_growth": growth, "limit": rules["limit"],
            "provenance": {"source": str(source), "sha256": rules["sha256"], "commit": rules["commit"], "contract_version": rules["contract_version"]}}


def ready(arm):
    """Called before the first job of the full run."""
    if not arm.plan.gates:
        raise ValueError(f"{arm.name} is not run again")
    root = arm.root.parent
    read_preflight(root)
    record, path = preserved_status(), root / AUXILIARY / "gate_U2/aux_status.json"
    if path.is_file():
        if json.loads(path.read_text()) != record:
            raise ValueError(f"{path} holds another record")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        v31.write_json(path, record)
    print(f"preflight passed; {AUXILIARY} stays qc_blocked: {path}")


# ── steps ────────────────────────────────────────────────────────────────────

def prepare(arm):
    import cooler
    check_inputs(arm)
    arm.out.mkdir(parents=True)            # an existing folder is refused, so no result is ever overwritten
    tuning, null = manifest_rows(arm)
    pairs = {**TUNING, **arm.queries}
    for which, rows in (("tuning", tuning), ("null", null)):
        pd.DataFrame(rows).to_csv(arm.out / f"{which}.manifest.tsv", sep="\t", index=False)
        pd.DataFrame([{"pair_id": row["pair_id"], "total_a": arm.raw(pairs[row["pair_id"]][0], 20000),
                       "total_b": arm.raw(pairs[row["pair_id"]][1], 20000)} for row in rows]
                     ).to_csv(arm.out / f"{which}.totals.tsv", sep="\t", index=False)
    needed = [path for row in tuning + null for key, value in row.items() if key != "pair_id" for path in value.split(",")]
    for split, samples in arm.queries.items():
        needed += [arm.results / f"multiscale/r4000/{arm.query_name(split)}/candidate_union.tsv", arm.loci(split, V2),
                   *v31.meltron(arm.results, arm.query_name(split)), *(v31.insulation(arm.results, s) for s in samples)]
    needed += background_audits(arm).values()
    absent = [str(path) for path in needed if not Path(path).is_file()]
    if absent:
        raise SystemExit(f"{len(absent)} inputs are missing, first: {absent[:3]}")
    size = int(cooler.Cooler(arm.cools(arm.plan.samples[0])[0]).chromsizes[CHROM])
    (arm.out / "chrom.sizes").write_text(f"{CHROM}\t{size}\n")


def caller(arm):
    logs = arm.out / "logs"
    v31.run_all({f"qc_{which}": qc_command(arm, which) for which in ("tuning", "null")}, logs)
    for which in ("tuning", "null"):       # no threshold and no call before every pair passed
        v31.check_pair_qc(arm.out, which)
    v31.run_all({"fit_null": fit_command(arm)}, logs)
    for split in arm.queries:
        arm.loci(split).parent.mkdir(parents=True)
    v31.run_all({f"call_{split}": call_command(arm, split) for split in arm.queries}, logs)


def cells(arm):
    """Tools that fail are recorded in their own cell. The held-out matrices, v3.1, v2 and cooltools_delta_BS have to succeed."""
    from benchmark import schema
    commit, logs, pair = v31.clean_commit(), arm.out / "logs", CHESS_PAIR
    reference = arm.out / "chess_reference"
    matched = {"holdout": matched_command(holdout_pair(arm), arm.out / "holdout", HOLDOUT_TARGET, arm),
               "chess_matched": matched_command(pair, reference / "matched", arm.plan.target, arm)}
    failed = v31.run_all(matched, logs, tolerate=True)
    if "holdout" in failed:
        raise SystemExit(f"the held-out matrices failed, see {logs / 'holdout.log'}")
    check_holdout(arm)
    if "chess_matched" not in failed:
        v31.run_all({"chess_reference": [
            sys.executable, REPO / "scripts/benchmark/adapters/chess_adapter.py", "--mcool-a", reference / "matched/A.mcool",
            "--mcool-b", reference / "matched/B.mcool", "--comparison", f"{pair[0]}_vs_{pair[1]}", "--split", "null",
            "--out-dir", reference / "tables", "--chrom", CHROM, "--cpus", TOOL_CPUS, "--reference-only"]}, logs, tolerate=True)
    v31.run_all({f"cell_{split}_{group}": cell_command(arm, split, group, commit)
                 for split in arm.queries for group in ("main", "v2")}, logs, tolerate=True)
    broken = []
    for split in arm.queries:
        for group, tools in (("main", ("SNAP-HiC-Diff", BS)), ("v2", ("SNAP-HiC-Diff",))):
            path = arm.runs(split, group) / "calls/outcomes.tsv"
            outcomes = schema.read_table(path) if path.is_file() else pd.DataFrame(columns=["tool", "outcome", "reason"])
            for tool in tools:
                own = outcomes[outcomes["tool"].eq(tool)]
                if own.empty or own["outcome"].ne("success").any():
                    broken.append(f"{split}/{group}/{tool}: {'; '.join(map(str, own['reason'])) or 'no outcome'}")
    if broken:
        raise SystemExit(f"needed cells failed: {' | '.join(broken)}")


# ── checks ───────────────────────────────────────────────────────────────────

def boundary_scores(baseline, calls, tolerance):
    """Best call near each baseline boundary, as metrics_evaluator.cobound_auprc ranks them; none is -inf."""
    result = np.full(len(baseline), -np.inf)
    chroms, points = baseline["chrom"].to_numpy(), baseline["point_bp"].to_numpy()
    for chrom, group in calls.groupby("chrom"):
        at, score = group["point_bp"].to_numpy(), group["score"].to_numpy(float)
        for index in np.flatnonzero(chroms == chrom):
            near = np.abs(at - points[index]) <= tolerance
            if near.any():
                result[index] = score[near].max()
    return result


def block_draws(n_blocks, iterations=None, seed=None):
    from benchmark.contract import load_contract
    settings = load_contract()["ata"]["bootstrap"]
    return np.random.default_rng(settings["seed"] if seed is None else seed).multinomial(
        n_blocks, np.full(n_blocks, 1 / n_blocks), settings["iterations"] if iterations is None else iterations)


def _interval(value, draws):
    draws = np.asarray(draws, float)
    low, high = np.nanpercentile(draws, [2.5, 97.5]) if np.isfinite(draws).any() else (np.nan, np.nan)
    return {"value": float(value), "ci_low": float(low), "ci_high": float(high)}


def auprc_difference(truth, one, other, blocks):
    """AUPRC of the first minus the second score on the same boundaries, with a paired 5 Mb block bootstrap."""
    from benchmark.metrics_evaluator import average_precision
    names, block = np.unique(np.asarray(blocks, str), return_inverse=True)
    own = lambda at: average_precision(truth[at], one[at]) - average_precision(truth[at], other[at])
    every = np.arange(len(truth))
    return _interval(own(every), [own(np.repeat(every, weight[block])) for weight in block_draws(len(names))])


def count_difference(one, other, sizes):
    """Number of calls of the first minus the second set; every 5 Mb block of the chromosomes takes part."""
    from benchmark.resampling import BLOCK_BP, block_labels
    grid = [(c, p) for c, n in sizes.items() for p in range(0, n, BLOCK_BP)]
    names, _ = np.unique(block_labels(*zip(*grid), sizes).astype(str), return_inverse=True)
    counts = [np.bincount(np.searchsorted(names, block_labels(t["chrom"], t["point_bp"], sizes).astype(str)), minlength=len(names))
              if len(t) else np.zeros(len(names)) for t in (one, other)]
    difference = counts[0] - counts[1]
    return _interval(difference.sum(), block_draws(len(names)) @ difference)


def gap_job(job):
    """All E4 rows of one query. mm10 has no list of N runs here, so G1_sequence is the UCSC gap table alone."""
    from benchmark import gap_evaluator as gap, schema
    arm, split, sizes, points, domains = job
    own = lambda table: table[table["chrom"].isin(sizes)]
    sequence = pd.concat([own(gap.ucsc_gap(arm.annotation / MM10[0])), own(gap.ucsc_centromeres(arm.annotation / MM10[1]))])
    matched = arm.runs(split, "main") / "matched"
    tiers = gap.gap_tiers(sizes, "unified_20kb", sequence=sequence, mappability=own(schema.read_bed(arm.annotation / MM10[2])),
                          uri_a=f"{matched}/A.mcool::resolutions/4000", uri_b=f"{matched}/B.mcool::resolutions/4000")
    return pd.concat([gap.boundary_enrichment(calls, tiers, sizes, "unified_20kb", units).assign(
        split=split, track="unified_20kb", operating_point=label, domain=domain)
        for label, calls in points.items() for domain, units in domains.items()], ignore_index=True)


def ata_job(job):
    """Boundary ATA of the top 200 of one tool on the replicate that took no part in calling."""
    from benchmark import ata_evaluator as ata
    arm, tool, calls = job
    uri = lambda folder, side: f"{folder}/{side}.mcool::resolutions/20000"
    calling = ata.ObservedExpected(uri(arm.runs(arm.plan.call, "main") / "matched", "A"))
    scoring = [ata.ObservedExpected(uri(arm.out / "holdout", side)) for side in "AB"]
    prefix = arm.out / f"evaluation/ata/{tool}.{arm.plan.call}.top_200"
    ata.evaluate(calls, mode="boundary", operating_point="top_200", calling_a=calling, scoring_a=scoring[0], scoring_b=scoring[1],
                 calling_libraries=ata.library_ids(arm.queries[arm.plan.call]), scoring_libraries=ata.library_ids(holdout_pair(arm)),
                 out_prefix=prefix)
    return tool


def cell_table(arm, split, tool, suffix):
    from benchmark import schema
    group, name = ("v2", "SNAP-HiC-Diff") if tool == V2 else ("main", "SNAP-HiC-Diff" if tool == V31 else tool)
    path = arm.runs(split, group) / "calls" / schema.file_name(name, NAME, harness_split(split), "unified_20kb", suffix)
    return schema.read_table(path, "boundary") if suffix == "boundary.tsv" else schema.read_bed(path)


def usable_tools(arm):
    """v3.1, v2 and every other tool with a boundary table in both queries."""
    result = [V31, V2]
    for tool in TOOLS[1:]:
        try:
            for split in arm.queries:
                cell_table(arm, split, tool, "boundary.tsv"), cell_table(arm, split, tool, "evaluable.bed")
        except (OSError, ValueError):       # a tool without a valid table has no row
            continue
        result.append(tool)
    return result


def evaluate(arm, workers):
    from benchmark import metrics_evaluator as me, schema
    from benchmark.contract import load_contract
    from benchmark.resampling import block_labels
    contract, plan, folder, checks = load_contract(), arm.plan, arm.out / "evaluation", []
    rules, tolerance = contract["v3_1_validation"], contract["output_schema"]["matching"]["primary_tolerance_bp"]
    check_holdout(arm)
    folder.mkdir()
    sizes = {c: int(n) for c, n in pd.read_csv(arm.out / "chrom.sizes", sep="\t", header=None).itertuples(index=False)}
    word = lambda passed: "pass" if passed else "fail"

    def note(check, verdict, judged=True, **detail):
        role = ("gate" if plan.gates else "auxiliary") if judged else "report"
        checks.append({"arm": arm.name, "check": check, "role": role, "verdict": verdict, "detail": json.dumps(detail, default=float)})

    note("background", "report", judged=False, **background_note(arm))
    tools = usable_tools(arm)
    if BS not in tools:
        raise ValueError(f"{BS} has no usable table, but its comparison has to be reported")
    calls = {(t, s): cell_table(arm, s, t, "boundary.tsv") for t in tools for s in arm.queries}
    units = {(t, s): cell_table(arm, s, t, "evaluable.bed") for t in tools for s in arm.queries}
    threshold = {(t, x): me.calibrate_equal_fpr({plan.null: (calls[t, plan.null]["score"].to_numpy(), len(units[t, plan.null]))}, x)["threshold"]
                 for t in tools for x in (0.001, 0.005)}
    top = {t: me.operating_sets(calls[t, plan.call], top_k=200)["top_200"][0] for t in tools}
    equal = {(t, x): me.operating_sets(calls[t, plan.call], threshold=threshold[t, x])["equal_fpr"][0] for t in tools for x in (0.001, 0.005)}

    # A1: baseline boundaries of the untreated replicate, truth is CTCF and RAD21 nearby
    peaks = {name: schema.read_bed(arm.data / file) for name, file in PEAKS.items()}
    base = pd.read_csv(arm.runs(plan.call, "main") / "calls/shared/insulation.A.20000.100000.tsv", sep="\t")
    base = base[base["is_boundary_100000"].astype(bool) & base["chrom"].isin(sizes)].reset_index(drop=True)
    base["point_bp"] = base["start"] + 10000
    truth = me.near_peaks(base, peaks["CTCF"], tolerance) & me.near_peaks(base, peaks["RAD21"], tolerance)
    score = {t: boundary_scores(base, calls[t, plan.call], tolerance) for t in tools}
    auprc = {t: me.average_precision(truth, score[t]) for t in tools}
    legacy = {t: me.average_precision_legacy(truth, score[t]) for t in tools}         # shown beside it, never judged
    enough = int(truth.sum()) >= rules["gate_U2"]["min_cobound_boundaries"]
    blocks = block_labels(base["chrom"], base["point_bp"], sizes)
    note("A1_auprc", word(auprc[V31] >= auprc[V2] + 0.03) if enough else "undecidable", boundaries=len(base), cobound=int(truth.sum()),
         v3_1=auprc[V31], v2=auprc[V2], A1_auprc_legacy={t: legacy[t] for t in (V31, V2, BS)},
         difference=auprc_difference(truth, score[V31], score[V2], blocks) if truth.any() else None)

    # Null call rate of the untreated replicates; it is also the empirical check of the waiver
    result = v31.null_call_rate(calls[V31, plan.null], units[V31, plan.null], sizes, rules["null_call_rate"]["max"])
    note("null_call_rate", word(result.pop("pass")), waiver=WAIVER, **result)

    # E4 of both queries at the operating points of R5
    jobs = []
    for split in arm.queries:
        table = calls[V31, split]
        points = {"default": table[table["called_default"]], "top_200": me.operating_sets(table, top_k=200)["top_200"][0],
                  "equal_fpr_0.005": me.operating_sets(table, threshold=threshold[V31, 0.005])["equal_fpr"][0]}
        jobs.append((arm, split, sizes, points, {"v3_1": units[V31, split], "v3_1d": v31.v3_units(arm, split, sizes)}))
        counts = json.loads(Path(f"{arm.loci(split).with_suffix('')}.ebmg.json").read_text())["units"]
        note("retention", "report", judged=False, split=split, **counts)
    scored = [t for t in tools if len(top[t])]
    with ProcessPoolExecutor(workers) as pool:
        pending = {t: pool.submit(ata_job, (arm, t, top[t])) for t in scored}
        gaps = v31.judge_gaps(pd.concat(list(pool.map(gap_job, jobs)), ignore_index=True))
        problems = {t: repr(job.exception()) for t, job in pending.items() if job.exception()}
    needed = {t: text for t, text in problems.items() if t in (V31, V2, BS)}
    if needed:
        raise RuntimeError(f"held-out ATA failed: {needed}")
    schema.write_table(gaps, folder / "gap_enrichment.tsv")
    for split, own in gaps.groupby("split"):
        verdict, count = v31.gap_verdict(own)
        note("R5", verdict, split=split, **count)

    # Held-out ATA
    ata = {t: v31.ata_values(folder / f"ata/{t}.{plan.call}.top_200.loci.tsv") for t in scored if t not in problems}
    ata = {t: arrays for t, arrays in ata.items() if len(arrays[2])}

    def ata_difference(one, other):
        return v31.two_fold([[ata[one]], [ata[other]]], sizes) if one in ata and other in ata else None
    result = ata_difference(V31, V2)
    note("top_200_ATA", word(result["ci_low"] >= -0.03) if result else "undecidable", held_out=list(holdout_pair(arm)),
         held_out_cis=HOLDOUT_TARGET, **(result or {"reason": "no scored call in v3.1 or v2"}))

    # The comparison with the plain delta-BS baseline is always reported; better means a lower bound above 0
    versus = {"A1_auprc": auprc_difference(truth, score[V31], score[BS], blocks) if enough else None,
              "top_200_ATA": ata_difference(V31, BS)}
    for x in (0.001, 0.005):
        known = np.isfinite(threshold[V31, x]) and np.isfinite(threshold[BS, x])
        versus[f"equal_fpr_{x}_calls"] = count_difference(equal[V31, x], equal[BS, x], sizes) if known else None
    for name, result in versus.items():
        note(f"versus_{BS}.{name}", "undecidable" if result is None else "better" if result["ci_low"] > 0 else
             "worse" if result["ci_high"] < 0 else "no difference shown", judged=False, **(result or {}))

    rows = [{"arm": arm.name, "tool": t, "A1_auprc": auprc[t] if enough else np.nan,
             "A1_auprc_legacy": legacy[t] if enough else np.nan, "cobound": int(truth.sum()),
             "default_calls": int(calls[t, plan.call]["called_default"].sum()),
             "null_default_calls": int(calls[t, plan.null]["called_default"].sum()), "null_units": len(units[t, plan.null]),
             **{f"equal_fpr_{x}_calls": len(equal[t, x]) if np.isfinite(threshold[t, x]) else np.nan for x in (0.001, 0.005)},
             "top_200_n": len(top[t]), "top_200_ata": float(np.mean(ata[t][2])) if t in ata else np.nan,
             "ata_problem": problems.get(t, "")} for t in tools]
    schema.write_table(pd.DataFrame(rows), folder / "tools.tsv")
    judged = [own["verdict"] for own in checks if own["role"] != "report"]
    note("gate_U2" if plan.gates else AUXILIARY,
         next((verdict for verdict in ("fail", "undecidable") if verdict in judged), "pass"), missing_tools=sorted(set(TOOLS[1:]) - set(tools)))
    table = pd.DataFrame(checks)
    schema.write_table(table, arm.out / "verdict.tsv")
    print(table.to_string(index=False))


# ── isolation of the auxiliary arm ───────────────────────────────────────────

def need_auxiliary(arm):
    if arm.plan.gates:
        raise ValueError(f"{arm.name} decides the gate, so its failures have to stop it")


def failures(arm):
    records = [json.loads(path.read_text()) for path in sorted(arm.steps.glob("*.json"))]
    return [own for own in records if own["outcome"] == "failed"]


def guard(arm, name, command):
    """Run one step of the auxiliary arm. Its failure is written down and later steps are skipped; both end with 0."""
    need_auxiliary(arm)
    arm.steps.mkdir(parents=True, exist_ok=True)
    before, log = [own["step"] for own in failures(arm)], arm.steps / f"{name}.log"
    if before:
        record = {"step": name, "outcome": "skipped", "because_of": before}
    else:
        with open(log, "w") as handle:
            try:
                code = subprocess.run([str(part) for part in command], stdout=handle, stderr=subprocess.STDOUT).returncode
            except OSError as error:
                handle.write(f"{error}\n")
                code = 127
        record = {"step": name, "outcome": "failed" if code else "done", "exit_code": code, "log": str(log)}
    partial = arm.steps / f".{name}.partial"
    partial.write_text(json.dumps(record, indent=2) + "\n")
    partial.rename(arm.steps / f"{name}.json")
    print(record, flush=True)


def diagnose(record):
    """Error lines and the end of the log of a failed step and of the logs it names."""
    texts = [Path(record["log"]).read_text(errors="replace")]
    for name in dict.fromkeys(re.findall(r"/\S+\.log\b", texts[0])):
        if Path(name).is_file() and name != record["log"]:
            texts.append(Path(name).read_text(errors="replace"))
    lines = [line.strip() for text in texts for line in text.splitlines()]
    errors = list(dict.fromkeys(line for line in lines if re.search(r"ERROR\[|Error\b|exit \d+:", line)))
    return {**record, "errors": errors[:40], "log_tail": [text.strip().splitlines()[-8:] for text in texts]}


def write_status(arm):
    """aux_status.json: completed, qc_blocked (pair QC, ICE or depth) or failed (anything else)."""
    need_auxiliary(arm)
    found = [diagnose(own) for own in failures(arm)]
    text = "\n".join(line for own in found for line in own["errors"])
    qc = {}
    for which in ("tuning", "null"):
        path = arm.out / f"pair_qc.{which}.json"
        if path.is_file():
            own = json.loads(path.read_text())
            qc[which] = {"contact_metric": own.get("contact_metric"), "limits": own["limits"],
                         "pairs": {name: {key: pair[key] for key in ("status", "reasons", "metrics")} for name, pair in own["pairs"].items()}}
    blocked = any(f"ERROR[{name}]" in text for name in QC_ERRORS) or bool(re.search(r"(?i)not converge", text))
    finished = (arm.out / "verdict.tsv").is_file() and not found
    status = "completed" if finished else "qc_blocked" if blocked else "failed"
    record = {"arm": arm.name, "status": status, "role": "auxiliary; it never changes the verdict of primary_deep",
              "target_cis": arm.plan.target, "failures": found, "pair_qc": qc,
              "note": None if finished or found else "no failure was recorded and no verdict exists: a job was stopped from outside"}
    path = arm.out / "aux_status.json"
    if path.is_file() and json.loads(path.read_text()).get("rerun") is False:
        raise ValueError(f"{path} is the preserved record of an arm that is not run again")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, indent=2) + "\n")
    print(f"{status}: {path}")


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    argv, command = (argv[:argv.index("--")], argv[argv.index("--") + 1:]) if "--" in argv else (argv, [])
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("step", nargs="?", choices=["preflight", "ready", "thin", "prepare", "caller", "cells", "evaluate", "guard", "status"])
    parser.add_argument("arm", nargs="?", choices=list(ARMS))
    parser.add_argument("name", nargs="?", help="sample of thin, or name of the guarded step")
    parser.add_argument("--dry-run", action="store_true", help="check inputs and print the plan of the arm (default: primary_deep); reads no matrix")
    parser.add_argument("--root", default=str(DEFAULT_ROOT), help="output folder; default: %(default)s")
    parser.add_argument("--data", default=str(DATA))
    parser.add_argument("--annotation", default=str(ANNOTATION))
    parser.add_argument("--workers", type=int, default=16)
    args = parser.parse_args(argv)
    if args.dry_run:
        dry_run([Arm(name, args.root, args.data, args.annotation) for name in [args.arm or PRIMARY]])
        return
    if not args.step or not args.arm:
        parser.error("a step and an arm are needed, or --dry-run")
    arm = Arm(args.arm, args.root, args.data, args.annotation)
    if args.step in ("guard", "status"):
        if args.step == "guard" and not (args.name and command):
            parser.error("guard needs a name and, after --, a command")
        guard(arm, args.name, command) if args.step == "guard" else write_status(arm)
        return
    if args.step == "ready":               # small JSON files only, so the login node may do it
        ready(arm)
        return
    if not arm.plan.gates:
        raise SystemExit(f"{arm.name} is qc_blocked since contract v1.2.2 and is not run again")
    if os.uname().nodename.startswith("cli-"):
        raise SystemExit("compute nodes only; submit the steps with v31_u2_mouse.sh")
    print(f"code {v31.clean_commit()}", flush=True)
    if args.step == "thin":
        if args.name not in arm.plan.samples:
            parser.error(f"{args.name} is not a sample of {arm.name}")
        check_inputs(arm)
        subprocess.run([str(part) for part in thin_command(arm, args.name)], check=True)
    elif args.step == "preflight":
        preflight(arm)
    elif args.step == "evaluate":
        evaluate(arm, args.workers)
    else:
        {"prepare": prepare, "caller": caller, "cells": cells}[args.step](arm)


if __name__ == "__main__":
    main()
