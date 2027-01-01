#!/usr/bin/env python3
"""Gates R and U1 of caller v3_1_1d on human replicates (contract v3_1_validation).

  preflight U1   does ICE converge where it failed before? Sets the chromosomes of the whole gate, in u1_preflight.json
  prepare GATE   manifests, chromosome sizes and commands
  caller GATE    pair QC, fit-null, then the calls of every query (R also remakes v3 1d_only for check R1)
  cells GATE     one harness cell per query
  evaluate GATE  the checks of the gate, written to verdict.tsv
  u1-resume-* U1 finish U1 from the upstream jobs of contract v1.2.3; see v31_resume.py

Gate R always uses 21 autosomes. Gate U1 uses the same 21 (tier 1) or, when the preflight finds that chr9 or chr22 does
not converge, 19 for all ten samples (tier 2). v31_human.sh runs these steps in their environments. The v1.1.6 archive is only read. Gate R uses its
matrices, insulation, candidate regions and v2/v3 cells. Gate U1 needs the upstream results made by
``v31_human.sh u1-chain``. Every output goes to a new folder, and existing outputs are refused.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import json
from pathlib import Path
import shlex
import subprocess
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

REPO = Path(__file__).resolve().parents[2]
OUTPUTS = Path("/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/outputs")
DEFAULT_ROOT = OUTPUTS / "v3_1_human_v1_2_4"
# Evidence of earlier runs of gates R, U1 and U2 and the archive: no driver writes there.
KEPT_FOLDERS = ("confirm_v1_1_6", "v3_1_human", "v3_1_human_v1_2_1", "v3_1_u2_mouse_v1_2_1", "v3_1_human_v1_2_3")
CHROMS = [f"chr{n}" for n in range(1, 23) if n != 19]          # contract v3_confirmation.gate_B
GATE_CPUS = 48                              # cores of the gate job; up to three cells of TOOL_CPUS run side by side
SCALES, TOOL_SEED, TOOL_CPUS = (25, 50, 75, 100, 125), 11, 16
FILES = {"GM12878": "GM12878.4DNES3JX38V5", "IMR90": "IMR90.4DNES1ZEJNRU", "HFFc6": "HFFc6.4DNES2R6PUEK",
         "HCT116_RAD21_UT": "HCT116_RAD21_UT.4DNES3QAGOZZ", "HCT116_RAD21_IAA6h": "HCT116_RAD21_IAA6h.4DNESJV9TH8Q",
         "K562": "K562.4DNESI7DEJTM", "HAP1": "HAP1.4DNESUTEOMGQ"}
TUNING = {"GM12878_bio3_bio5": ("GM12878_bio3", "GM12878_bio5"), "IMR90_bio1_bio2": ("IMR90_bio1", "IMR90_bio2"),
          "HFFc6_bio1_bio2": ("HFFc6_bio1", "HFFc6_bio2")}
UT, IAA = "HCT116_RAD21_UT_bio", "HCT116_RAD21_IAA6h_bio"
QUERIES = {"R": {"call_rep1": (UT + "1", IAA + "1"), "call_rep2": (UT + "2", IAA + "2"), "null": (UT + "1", UT + "2")},
           "U1": {"K562": ("K562_bio1", "K562_bio2"), "HAP1": ("HAP1_bio2", "HAP1_bio3")}}
NAMES = {"R": "HCT116_RAD21_UT_vs_IAA6h", "U1": "U1_null"}
TARGETS = {"R": 300_000_000, "U1": 110_000_000}
# Contract gate_U1.ice: cis ICE of one chromosome with more iterations; the preflight decides the tier for all samples.
U1_MAX_ITERS, U1_SEED, U1_PREFLIGHT = 5000, 20261228, "u1_preflight.json"
U1_EXCLUDABLE = ("chr9", "chr22")
U1_CASES = (("K562_bio1", "chr9"), ("K562_bio2", "chr9"), ("HAP1_bio2", "chr9"), ("HAP1_bio2", "chr22"), ("HAP1_bio3", "chr22"))
FOLDS = {"call_rep1": "call_rep2", "call_rep2": "call_rep1"}
V31, V3, V2 = "v3_1_1d", "v3_1d", "v2"
PEAK = ["chrom", "summit", "refinement_direction"]
PRIMARY_TIERS = ("G1_sequence", "G2_mappability", "G3_raw_zero", "G4_ice_nan", "G1_4_union")   # contract gate_R.R5_rule
ANNOTATION = ("gap.txt.gz", "cytoBand.txt.gz", "hg38-blacklist.v2.bed.gz")


def refuse_kept(root):
    kept = [name for name in KEPT_FOLDERS if name in Path(root).parts]
    if kept:
        raise ValueError(f"the output folder lies inside {kept[0]}, which is only read; use another output folder")


class Gate:
    def __init__(self, name, root, archive, external=None):
        self.name, self.root, self.archive = name, Path(root).resolve(), Path(archive).resolve()
        if self.root == self.archive or self.archive in self.root.parents:
            raise ValueError("the output folder lies inside the archive")
        refuse_kept(self.root)
        # The archive is outputs/<name> of the project; the new root may lie anywhere.
        self.external = Path(external or self.archive.parents[1] / "data/benchmark_external/hg38").resolve()
        self.out = self.root / f"gate_{name}"
        self.old = self.archive / "gate_b_human"
        self.queries = QUERIES[name]
        if name == "R":
            self.tuning_results, self.results = self.old / "run/tune/results", self.old / "run/gn_v3/results"
        else:
            self.tuning_results = self.results = self.root / "gate_b_human/run/tune/results"

    @property
    def chroms(self):
        return CHROMS if self.name == "R" else read_preflight(self.root)["chromosomes"]

    def cools(self, results, sample):
        return cools(results, sample, self.chroms)

    def query_name(self, split):
        return f"{NAMES[self.name]}.{split}"

    def loci(self, split, caller=V31):
        return self.out / "calls" / caller / split / "is_change_loci.tsv"

    def raw(self, sample, resolution=4000):
        line, bio = sample.rsplit("_bio", 1)
        return f"{self.external}/{FILES[line]}.bio{bio}.mcool::/resolutions/{resolution}"

    def check_external(self):
        """Stop at once when a matrix or annotation of the gate is missing."""
        samples = {s for pair in (*TUNING.values(), *self.queries.values()) for s in pair}
        names = sorted(self.raw(s).split("::")[0].rsplit("/", 1)[1] for s in samples) + list(ANNOTATION)
        absent = [name for name in names if not (self.external / name).is_file()]
        if self.name == "R":
            absent += [p for p in (f"HCT116_{n}.*.narrowPeak.gz" for n in ("CTCF", "RAD21")) if not any(self.external.glob(p))]
        if absent:
            raise SystemExit(f"{self.external} lacks {', '.join(absent)}; see --external")


def cools(results, sample, chroms):
    return [str(results / f"balanced/{sample}/{sample}__{chrom}_iced.cool") for chrom in chroms]


def meltron(results, name):
    return [str(results / f"window_scales/r4000/w{w}/meltron/{name}/{name}_meltron_merged.tsv") for w in SCALES]


def insulation(results, sample):
    return str(results / f"IS/{sample}/{sample}_IS.tsv")


# ── chromosomes of gate U1 ───────────────────────────────────────────────────

def write_json(path, record):
    """Written in one step, so a reader never sees half a file."""
    partial = path.with_name(f".{path.name}.partial")
    partial.write_text(json.dumps(record, indent=2) + "\n")
    partial.replace(path)


def decide_tier(cases):
    """(tier, chromosomes) of gate U1 from the five cases that did not converge in 500 iterations."""
    found = {(own.get("sample"), own.get("chrom")): own for own in cases}
    if len(cases) != len(U1_CASES) or set(found) != set(U1_CASES) or any(type(own.get("converged")) is not bool for own in cases):
        raise ValueError(f"ERROR[U1_PREFLIGHT] one result is needed for each of {', '.join('/'.join(case) for case in U1_CASES)}")
    lost = ["/".join(case) for case, own in found.items() if own.get("nan_weight_status") == "FAIL"]
    if lost:       # not a question of iterations, so no tier covers it
        raise ValueError(f"ERROR[NAN_WEIGHT_GROWTH] {', '.join(lost)}: too many bins lost their weight")
    if all(own["converged"] for own in cases):
        return 1, list(CHROMS)
    return 2, [chrom for chrom in CHROMS if chrom not in U1_EXCLUDABLE]


def read_preflight(root):
    """The preflight record of this output folder; it is refused unless it follows from its own cases and this code."""
    path = Path(root) / U1_PREFLIGHT
    if not path.is_file():
        raise ValueError(f"ERROR[U1_PREFLIGHT] {path} is missing; run v31_human.sh preflight-submit first")
    record = json.loads(path.read_text())
    tier, chroms = decide_tier(record.get("cases", []))
    from benchmark import v31_resume
    resumed = v31_resume.read_record(root)      # a resumed folder keeps the preflight of its upstream commit
    commit = resumed["upstream_commit"] if resumed else json.loads((Path(root) / "code_provenance.json").read_text()).get("commit")
    wanted = {"tier": tier, "chromosomes": chroms, "max_iters": U1_MAX_ITERS, "target_cis": TARGETS["U1"], "seed": U1_SEED,
              "commit": commit}
    wrong = [key for key, value in wanted.items() if value is None or record.get(key) != value]
    if wrong:
        raise ValueError(f"ERROR[U1_PREFLIGHT] {path} does not fit this run: {', '.join(wrong)}")
    return record


def chromosome_record(gate):
    from knn_background import sha256
    record = read_preflight(gate.root)
    return {"tier": record["tier"], "chromosomes": record["chromosomes"], "excluded": record["excluded"],
            "max_iters": record["max_iters"], "preflight_sha256": sha256(gate.root / U1_PREFLIGHT)}


def _raw_contacts(job):
    import thin_cool
    return thin_cool.cis_contacts(job[0], [job[1]])


def preflight_case(job):
    """Thin and balance one chromosome exactly as driver/human_thin.py does in the full run."""
    import cooler
    import thin_cool as t
    uri, sample, chrom, p, work = job
    bins = cooler.Cooler(uri).bins()[["chrom", "start", "end"]].fetch(chrom).reset_index(drop=True)
    bins["chrom"] = bins["chrom"].astype(str)
    path, rng = work / f"{sample}__{chrom}_iced.cool", np.random.default_rng(t.chrom_seed(sample, TARGETS["U1"], U1_SEED, chrom))
    cooler.create_cooler(str(path), bins, t.thin_pixels(uri, chrom, p, rng), ordered=True, dtypes={"count": "int32"})
    contacts = t.cis_contacts(path, [chrom])
    t.run_balance(path, 1, work, max_iters=U1_MAX_ITERS)
    audit = t.balance_audit(uri if t._weights(uri, chrom)[0] is not None else None, path, chrom)
    return {"sample": sample, "chrom": chrom, "probability": p, "cis_contacts": contacts, **audit}


def preflight(gate, workers):
    """Balance the five known cases with more iterations and write the tier. Nothing of the caller is run."""
    import shutil
    import tempfile
    import cooler
    import thin_cool as t
    if gate.name != "U1":
        raise SystemExit("only gate U1 has a preflight; gate R keeps its 21 chromosomes")
    path = gate.root / U1_PREFLIGHT
    if path.exists():
        raise SystemExit(f"{path} exists already; it is never overwritten")
    commit, samples = clean_commit(), list(dict.fromkeys(sample for sample, _ in U1_CASES))
    names = {sample: cooler.Cooler(gate.raw(sample)).chromnames for sample in samples}
    if any(len(own) != 24 for own in names.values()):
        raise ValueError("ERROR[U1_PREFLIGHT] every library needs its 24 chromosomes")
    work = Path(tempfile.mkdtemp(dir=gate.root, prefix=".u1_preflight-"))
    try:
        with ProcessPoolExecutor(workers) as pool:
            jobs = [(gate.raw(sample), chrom) for sample in samples for chrom in names[sample]]
            depth = dict.fromkeys(samples, 0)
            for (sample, _), own in zip([(s, c) for s in samples for c in names[s]], pool.map(_raw_contacts, jobs)):
                depth[sample] += own
            p = {sample: t.thin_probability(own, TARGETS["U1"]) for sample, own in depth.items()}
            cases = list(pool.map(preflight_case, [(gate.raw(s), s, c, p[s], work) for s, c in U1_CASES]))
    finally:
        shutil.rmtree(work)          # this call made it
    print(pd.DataFrame(cases).to_string(index=False), flush=True)
    tier, chroms = decide_tier(cases)
    write_json(path, {"schema": "v31-u1-preflight/1", "commit": commit, "tier": tier, "chromosomes": chroms,
                      "excluded": [c for c in CHROMS if c not in chroms], "max_iters": U1_MAX_ITERS, "target_cis": TARGETS["U1"],
                      "seed": U1_SEED, "raw_cis_contacts": depth, "versions": t._versions(), "cases": cases})
    print(f"tier {tier}: {len(chroms)} chromosomes for all samples of U1; {path}")


# ── commands ─────────────────────────────────────────────────────────────────

def manifest_rows(gate):
    """The tuning pairs with everything fit-null reads, and the null queries for a QC report of their own."""
    tuning = [{"pair_id": pair, "is_a": insulation(gate.tuning_results, a), "is_b": insulation(gate.tuning_results, b),
               "cool_a": ",".join(gate.cools(gate.tuning_results, a)), "cool_b": ",".join(gate.cools(gate.tuning_results, b)),
               "meltron_tables": ",".join(meltron(gate.tuning_results, f"{a}_vs_{b}"))} for pair, (a, b) in TUNING.items()]
    null = [{"pair_id": split, "cool_a": ",".join(gate.cools(gate.results, a)), "cool_b": ",".join(gate.cools(gate.results, b))}
            for split, (a, b) in gate.queries.items() if split not in FOLDS]
    return tuning, null


def qc_command(gate, which):
    return [sys.executable, REPO / "scripts/pair_qc.py", "--manifest", gate.out / f"{which}.manifest.tsv",
            "--totals", gate.out / f"{which}.totals.tsv", "--out", gate.out / f"pair_qc.{which}.json"]


def fit_command(gate):
    return [sys.executable, REPO / "scripts/ebmg_v31_caller.py", "fit-null", "--manifest", gate.out / "tuning.manifest.tsv",
            "--null-pairs", REPO / "config/human_tuning_null_pairs.tsv", "--sample-units", REPO / "config/benchmark_sample_units.tsv",
            "--chrom-sizes", gate.out / "chrom.sizes", "--pair-qc", gate.out / "pair_qc.tuning.json",
            "--target-cis", TARGETS[gate.name], "--out", gate.out / "null_params.v3_1.json"]


def call_command(gate, split, caller=V31):
    (a, b), name, table = gate.queries[split], gate.query_name(split), gate.loci(split, caller)
    command = [sys.executable, REPO / "scripts/call_is_change_loci.py",
               "--candidate-regions", gate.results / f"multiscale/r4000/{name}/candidate_union.tsv",
               "--is-a", insulation(gate.results, a), "--is-b", insulation(gate.results, b),
               "--cool-a", *gate.cools(gate.results, a), "--cool-b", *gate.cools(gate.results, b), "--config", REPO / "config/config.yaml",
               "--out-primary", table, "--out-preliminary", table.with_name("preliminary.tsv"),
               "--out-masked", table.with_name("masked.bed"), "--log", table.with_name("caller.log"),
               "--meltron-tables", *meltron(gate.results, name), "--samples", a, b,
               "--sample-units", REPO / "config/benchmark_sample_units.tsv",
               "--out-20kb", table.with_name("calls_20kb.tsv"), "--out-evaluable-20kb", table.with_name("evaluable_20kb.bed")]
    if caller == V31:
        return command + ["--caller-mode", "v3_1_1d", "--target-cis", TARGETS[gate.name],
                          "--null-params-json", gate.out / "null_params.v3_1.json"]
    return command + ["--caller-mode", "v3_ebmg_gls", "--gate-mode", "1d_only",
                      "--null-params-json", gate.old / "human_null_params.json"]


def cell_command(gate, split, commit):
    a, b = gate.queries[split]
    command = [sys.executable, REPO / "scripts/benchmark/run_pilot.py", "--cool-a", gate.raw(a), "--cool-b", gate.raw(b),
               "--comparison", NAMES[gate.name] if gate.name == "R" else split, "--split", split if gate.name == "R" else "null",
               "--out-dir", gate.out / "runs" / split, "--target-depth", TARGETS[gate.name], "--depth-match-scope", "genome_wide",
               "--seed", TOOL_SEED, "--cpus", TOOL_CPUS, "--tools", "SNAP-HiC-Diff", "--snap-loci", gate.loci(split),
               "--snap-is-a", insulation(gate.results, a), "--snap-is-b", insulation(gate.results, b), "--snap-commit", commit]
    if gate.name == "U1":
        command += ["--balance-max-iters", U1_MAX_ITERS]
    for chrom in gate.chroms:
        command += ["--chrom", chrom]
    return command


def run_codes(commands, folder):
    """Run named commands side by side, each with its own log; {name: exit code} after all have ended."""
    folder.mkdir(parents=True, exist_ok=True)

    def one(item):
        name, command = item
        command = [str(part) for part in command]
        with open(folder / f"{name}.log", "w") as log:
            log.write(shlex.join(command) + "\n")
            log.flush()
            return name, subprocess.run(command, stdout=log, stderr=subprocess.STDOUT).returncode
    with ThreadPoolExecutor(len(commands)) as pool:
        codes = dict(pool.map(one, commands.items()))
    print(codes, flush=True)
    return codes


def run_all(commands, folder, tolerate=False):
    """run_codes, where a failure is reported after all have ended. Returns the names that failed."""
    codes = run_codes(commands, folder)
    failed = [name for name, code in codes.items() if code]
    if failed and not tolerate:
        raise SystemExit(f"failed, see {' '.join(f'{folder / name}.log' for name in failed)}")
    return failed


# ── steps ────────────────────────────────────────────────────────────────────

def prepare(gate):
    import cooler
    gate.out.mkdir(parents=True)           # an existing folder is refused, so no result is ever overwritten
    tuning, null = manifest_rows(gate)
    pairs = {**TUNING, **gate.queries}
    for which, rows in (("tuning", tuning), ("null", null)):
        pd.DataFrame(rows).to_csv(gate.out / f"{which}.manifest.tsv", sep="\t", index=False)
        totals = [{"pair_id": row["pair_id"], "total_a": gate.raw(pairs[row["pair_id"]][0], 20000),
                   "total_b": gate.raw(pairs[row["pair_id"]][1], 20000)} for row in rows]
        pd.DataFrame(totals).to_csv(gate.out / f"{which}.totals.tsv", sep="\t", index=False)
    needed = [path for row in tuning + null for key, value in row.items() if key != "pair_id" for path in value.split(",")]
    for split, samples in gate.queries.items():
        needed += [gate.results / f"multiscale/r4000/{gate.query_name(split)}/candidate_union.tsv",
                   *meltron(gate.results, gate.query_name(split)), *(insulation(gate.results, s) for s in samples)]
    absent = [str(path) for path in needed if not Path(path).is_file()]
    if absent:
        raise SystemExit(f"{len(absent)} inputs are missing, first: {absent[:3]}")
    first = next(iter(TUNING.values()))[0]
    sizes = {c: int(cooler.Cooler(path).chromsizes[c]) for c, path in zip(gate.chroms, gate.cools(gate.tuning_results, first))}
    (gate.out / "chrom.sizes").write_text("".join(f"{c}\t{n}\n" for c, n in sizes.items()))
    if gate.name == "U1":
        write_json(gate.out / "chromosomes.json", chromosome_record(gate))


def check_pair_qc(folder, which):
    """Stop unless every pair of one report passed under the limits of the contract, on the matrices of its manifest."""
    from benchmark.contract import load_contract
    from ebmg_v31_caller import admit
    from knn_background import sha256
    record = json.loads((folder / f"pair_qc.{which}.json").read_text())
    limits = load_contract()["v3_1_validation"]["pair_qc"]["limits"]
    if record.get("limits") != limits:
        raise ValueError(f"ERROR[PAIR_QC] pair_qc.{which}.json was judged by other limits than the contract")
    manifest = pd.read_csv(folder / f"{which}.manifest.tsv", sep="\t", dtype=str, keep_default_na=False)      # "null" is a pair
    admit(record, {row.pair_id: {side: [sha256(path) for path in getattr(row, f"cool_{side}").split(",")] for side in "ab"}
                   for row in manifest.itertuples()})


def caller(gate):
    logs = gate.out / "logs"
    run_all({f"qc_{which}": qc_command(gate, which) for which in ("tuning", "null")}, logs)
    for which in ("tuning", "null"):       # one rule for both: no threshold and no call before every pair passed
        check_pair_qc(gate.out, which)
    run_all({"fit_null": fit_command(gate)}, logs)
    arms = (V31, V3) if gate.name == "R" else (V31,)
    for split in gate.queries:
        for arm in arms:
            gate.loci(split, arm).parent.mkdir(parents=True)
    run_all({f"call_{arm}_{split}": call_command(gate, split, arm) for split in gate.queries for arm in arms}, logs)


def clean_commit():
    """The commit that every output of the gate records; compute nodes have no git, so it comes from the frozen copy."""
    from code_provenance import git_state
    state = git_state()
    if not state["commit"] or state["uncommitted_changes"] is not False:
        raise SystemExit("the code has no clean commit; freeze it with v31_human.sh freeze")
    return state["commit"]


def cells(gate):
    commit = clean_commit()
    run_all({f"cell_{split}": cell_command(gate, split, commit) for split in gate.queries}, gate.out / "logs")


# ── checks ───────────────────────────────────────────────────────────────────

def compare_peaks(old, kept, excluded):
    """R1: the peaks of v3 1d_only are exactly the kept and the excluded ones, with unchanged scores."""
    tables = [t[t["z_1d"].notna()].set_index(PEAK) for t in (old, kept, excluded)]
    if any(t.index.duplicated().any() for t in tables):
        raise ValueError("a peak is listed twice")
    old, kept, excluded = tables
    both, joined = kept.index.intersection(excluded.index), kept.index.append(excluded.index)
    lost, new = old.index.difference(joined), joined.difference(old.index)
    shared = kept.index.intersection(old.index)
    change = float((kept.loc[shared, "z_1d"] - old.loc[shared, "z_1d"]).abs().max()) if len(shared) else 0.0
    unexplained = int(excluded["exclusion_reason"].fillna("").eq("").sum()) if len(excluded) else 0
    return {"v3_peaks": len(old), "kept": len(kept), "excluded": len(excluded), "lost_without_reason": len(lost) + unexplained,
            "new": len(new), "in_both": len(both), "max_abs_dz": change,
            "pass": not (len(lost) or len(new) or len(both) or unexplained) and change <= 1e-9}


def null_call_rate(calls, units, sizes, limit):
    """Default calls per evaluable 20 kb bin of a null pair, with the 5 Mb block interval."""
    from benchmark import metrics_evaluator as me
    from benchmark.resampling import block_labels, bootstrap_mean
    rate = me.null_rate(calls, len(units))
    at = pd.MultiIndex.from_frame(units[["chrom", "start"]])
    called = at.isin(pd.MultiIndex.from_frame(calls.loc[calls["called_default"], ["chrom", "start"]]))
    if called.sum() != rate["null_calls"]:
        raise ValueError("a default call is outside the evaluable bins or shares its bin")
    interval = bootstrap_mean(called.astype(float), block_labels(units["chrom"], units["start"], sizes))
    return {"calls": rate["null_calls"], "units": len(units), "value": rate["FDP_null"], "ci_low": interval["ci_low"],
            "ci_high": interval["ci_high"], "limit": limit, "ci_excludes_excess": bool(interval["ci_high"] <= limit),
            "pass": bool(rate["FDP_null"] <= limit)}


def judge_gaps(rows):
    """R5 per row. No hit is no enrichment, however few were expected; hits without a ratio are undecidable.

    Only the primary tiers of the 20 kb track are ``judged``; the A_only, B_only and both parts are diagnostics.
    """
    low = rows["obs_exp_ci_low"].astype(float)
    return rows.assign(judged=rows["tier"].isin(PRIMARY_TIERS) & rows["track"].eq("unified_20kb"),
                       verdict=np.select([rows["observed"].eq(0), low.isna(), low > 1.5],
                                         ["pass_zero_hits", "undecidable", "fail"], "pass"))


def gap_verdict(rows):
    """(verdict, counts) of R5 for one query from its judged rows; a primary tier that is absent is an error."""
    own = rows[rows["judged"]]
    absent = sorted(set(PRIMARY_TIERS) - set(own["tier"]))
    if absent:
        raise ValueError(f"no E4 row for {', '.join(absent)}")
    count = own["verdict"].value_counts().to_dict()
    return next((word for word in ("fail", "undecidable") if word in count), "pass"), count


def two_fold(arms, sizes, iterations=1000, seed=20261228):
    """Mean over folds of a per-locus value, first arm minus second, with one joint block bootstrap.

    arms: per tool a list of (chrom, position, value) per fold. Same estimator as in the v3 confirmation.
    """
    from benchmark.resampling import block_labels
    labels = [[block_labels(c, p, sizes).astype(str) for c, p, _ in arm] for arm in arms]
    names = np.unique(np.concatenate([own for arm in labels for own in arm]))
    draws = np.random.default_rng(seed).multinomial(len(names), np.full(len(names), 1 / len(names)), iterations)
    weights, total = np.vstack([np.ones(len(names), int), draws]), 0
    for sign, arm, own in zip((1, -1), arms, labels):
        for (_, _, value), block in zip(arm, own):
            index = np.searchsorted(names, block)
            top = weights @ np.bincount(index, value, len(names))
            bottom = weights @ np.bincount(index, minlength=len(names))
            with np.errstate(invalid="ignore", divide="ignore"):
                total = total + sign * np.where(bottom > 0, top / bottom, np.nan) / len(arm)
    low, high = np.nanpercentile(total[1:], [2.5, 97.5])
    return {"value": float(total[0]), "ci_low": float(low), "ci_high": float(high)}


def v3_units(gate, split, sizes):
    """20 kb bins with a 4 kb bin that is evaluable in v3 1d_only, from the domain table of the v3.1 run."""
    table = pd.read_csv(f"{gate.loci(split)}.domains.tsv.gz", sep="\t")
    table = table[table["evaluable"].eq(1)]
    units = table.assign(start=table["start"] // 20000 * 20000)[["chrom", "start"]].drop_duplicates()
    return units.assign(end=np.minimum(units["start"] + 20000, units["chrom"].map(sizes))).reset_index(drop=True)


def cell_path(gate, split, tool, suffix, track="unified_20kb"):
    from benchmark import schema
    comparison, own = (NAMES["R"], split) if gate.name == "R" else (split, "null")
    folder = {V31: gate.out / "runs" / split, V3: gate.old / f"runs/{split}/v3_gn", V2: gate.old / f"runs/{split}/v2_gn"}[tool]
    name = "SNAP-HiC-Diff_1D" if tool == V3 else "SNAP-HiC-Diff"
    return folder / "calls" / schema.file_name(name, comparison, own, track, suffix)


def matched_folder(gate, split):
    """Gate R reads the matched matrices of the archive, gate U1 its own."""
    return (gate.old / f"runs/{split}/main" if gate.name == "R" else gate.out / "runs" / split) / "matched"


def matrix(gate, split, label, resolution=20000):
    return f"{matched_folder(gate, split)}/{label}.mcool::resolutions/{resolution}"


def gap_job(job):
    """All E4 rows of one query and track."""
    from benchmark import gap_evaluator as gap, schema
    gate, split, track, sizes, points, domains = job
    external = gate.external
    own = lambda table: table[table["chrom"].isin(sizes)]
    sequence = pd.concat([own(pd.read_csv(gate.old / "evaluation_gn/fasta_N_runs.tsv", sep="\t")), own(gap.ucsc_gap(external / "gap.txt.gz")),
                          own(gap.ucsc_centromeres(external / "cytoBand.txt.gz"))])
    tiers = gap.gap_tiers(sizes, track, sequence=sequence, mappability=own(schema.read_bed(external / "hg38-blacklist.v2.bed.gz")),
                          uri_a=matrix(gate, split, "A", 4000), uri_b=matrix(gate, split, "B", 4000))
    return pd.concat([gap.boundary_enrichment(calls, tiers, sizes, track, units).assign(
        split=split, track=track, operating_point=label, domain=domain)
        for label, calls in points.items() for domain, units in domains.items()], ignore_index=True)


def ata_job(job):
    """Boundary ATA of the top 200 of one fold on the matrices of the other fold; writes the loci table."""
    from benchmark import ata_evaluator as ata
    gate, split, calls = job
    oe = {key: ata.ObservedExpected(matrix(gate, *key)) for key in ((split, "A"), (FOLDS[split], "A"), (FOLDS[split], "B"))}
    prefix = gate.out / f"evaluation/ata/{V31}.{split}.top_200"
    ata.evaluate(calls, mode="boundary", operating_point="top_200", calling_a=oe[split, "A"], scoring_a=oe[FOLDS[split], "A"],
                 scoring_b=oe[FOLDS[split], "B"], calling_libraries=ata.library_ids(gate.queries[split]),
                 scoring_libraries=ata.library_ids(gate.queries[FOLDS[split]]), out_prefix=prefix)
    return split


def ata_values(path):
    table = pd.read_csv(path, sep="\t", na_values="NA")
    table = table[np.isfinite(table["E_minus_background"].astype(float))]
    return table["chrom"].to_numpy(), table["point_bp"].to_numpy(), table["E_minus_background"].to_numpy(float)


def auprc(gate, split, tool, sizes):
    """A1 of one fold: auprc is judged, auprc_legacy is shown beside it."""
    from benchmark import metrics_evaluator as me, schema
    peaks = {n: schema.read_bed(next(gate.external.glob(f"HCT116_{n}.*.narrowPeak.gz"))) for n in ("CTCF", "RAD21")}
    peaks = {n: p[p["chrom"].isin(sizes)] for n, p in peaks.items()}
    table = pd.read_csv(gate.old / f"runs/{split}/main/calls/shared/insulation.A.20000.100000.tsv", sep="\t")
    table = table[table["is_boundary_100000"].astype(bool) & table["chrom"].isin(sizes)].reset_index(drop=True)
    calls = schema.read_table(cell_path(gate, split, tool, "boundary.tsv"), "boundary")
    return me.cobound_auprc(table.assign(point_bp=table["start"] + 10000), calls, peaks["CTCF"], peaks["RAD21"])


def evaluate(gate, workers):
    from benchmark import metrics_evaluator as me, schema
    from benchmark.cis_depth import verify_matched
    from benchmark.contract import load_contract
    folder, rules = gate.out / "evaluation", load_contract()["v3_1_validation"]
    for split, samples in gate.queries.items():        # held-out ATA and gap tiers read these; a failed preparation stops here
        verify_matched(matched_folder(gate, split), target=TARGETS[gate.name], chroms=gate.chroms, inputs=map(gate.raw, samples),
                       converged_at=(4000, 20000) if gate.name == "U1" else None)
    folder.mkdir()
    limit, checks = rules["null_call_rate"]["max"], []
    sizes = {c: int(n) for c, n in pd.read_csv(gate.out / "chrom.sizes", sep="\t", header=None).itertuples(index=False)}
    if set(sizes) != set(gate.chroms):
        raise ValueError("chrom.sizes does not hold the chromosomes of the gate")
    boundary = lambda split, tool, track="unified_20kb": schema.read_table(cell_path(gate, split, tool, "boundary.tsv", track), "boundary")
    units = lambda split, tool, track="unified_20kb": schema.read_bed(cell_path(gate, split, tool, "evaluable.bed", track))
    note = lambda check, split, verdict, **detail: checks.append(
        {"check": check, "split": split, "verdict": verdict, "detail": json.dumps(detail, default=float)})
    word = lambda passed: "pass" if passed else "fail"

    if gate.name == "U1":
        note("chromosomes", "all", "report", **chromosome_record(gate))

    # Null call rate and coverage
    for split in gate.queries:
        if split not in FOLDS:
            result = null_call_rate(boundary(split, V31), units(split, V31), sizes, limit)
            note("R4" if gate.name == "R" else "null_call_rate", split, word(result.pop("pass")), **result)
        counts = json.loads(Path(f"{gate.loci(split).with_suffix('')}.ebmg.json").read_text())["units"]
        share = counts["eligible_over_evaluable_20kb"]
        note("R6", split, word(share is not None and share >= 0.85), **counts)

    # Operating points; in U1 there is no common null, so only the default calls are judged
    points = {split: {"default": (t := boundary(split, V31))[t["called_default"]]} for split in gate.queries}
    if gate.name == "R":
        threshold = {(tool, target): me.calibrate_equal_fpr(
            {"null": (boundary("null", tool)["score"].to_numpy(), len(units("null", tool)))}, target)["threshold"]
            for tool in (V31, V3, V2) for target in (0.001, 0.005)}
        for split in gate.queries:
            table = boundary(split, V31)
            points[split] |= {"top_200": me.operating_sets(table, top_k=200)["top_200"][0],
                              "equal_fpr_0.005": me.operating_sets(table, threshold=threshold[V31, 0.005])["equal_fpr"][0]}
        for split in FOLDS:
            peaks = lambda caller, *names: pd.concat([pd.read_csv(gate.loci(split, caller).with_name(name), sep="\t",
                                                                  float_precision="round_trip") for name in names])
            both = ("is_change_loci.tsv", "preliminary.tsv")
            result = compare_peaks(peaks(V3, *both), peaks(V31, *both), peaks(V31, "is_change_loci.tsv.excluded_peaks.tsv"))
            note("R1", split, word(result.pop("pass")), **result)
            found = {tool: auprc(gate, split, tool, sizes) for tool in (V31, V3, V2)}
            score = {tool: own["auprc"] for tool, own in found.items()}
            note("R2", split, word(score[V31] >= score[V2] + 0.03 and score[V31] >= score[V3] - 0.02), **score,
                 A1_auprc_legacy={tool: own["auprc_legacy"] for tool, own in found.items()})
            found = {tool: len(me.operating_sets(boundary(split, tool), threshold=threshold[tool, 0.001])["equal_fpr"][0])
                     for tool in (V31, V3, V2)}
            decidable = np.isfinite(threshold[V31, 0.001]) and np.isfinite(threshold[V2, 0.001])
            note("R3", split, word(found[V31] >= 2.5 * found[V2]) if decidable else "undecidable", **found,
                 **{f"threshold_{tool}": threshold[tool, 0.001] for tool in (V31, V3, V2)})

    # Gap enrichment: the 20 kb track is judged, the native 4 kb track is reported
    jobs = []
    for split in gate.queries:
        jobs.append((gate, split, "unified_20kb", sizes, points[split], {"v3_1": units(split, V31), "v3_1d": v3_units(gate, split, sizes)}))
        native = boundary(split, V31, "native_4kb")
        jobs.append((gate, split, "native_4kb", sizes, {"default": native[native["called_default"]]}, {"v3_1": units(split, V31, "native_4kb")}))
    folds = list(FOLDS) if gate.name == "R" else []
    with ProcessPoolExecutor(workers) as pool:
        scored = [pool.submit(ata_job, (gate, split, points[split]["top_200"])) for split in folds]
        gaps = judge_gaps(pd.concat(list(pool.map(gap_job, jobs)), ignore_index=True))
        for job in scored:
            job.result()
    schema.write_table(gaps, folder / "gap_enrichment.tsv")
    for split, own in gaps.groupby("split"):
        verdict, count = gap_verdict(own)
        note("R5", split, verdict, **count)
    if folds:
        arms = [[ata_values(folder / f"ata/{V31}.{split}.top_200.loci.tsv") for split in folds],
                [ata_values(gate.old / f"evaluation_gn/ata/boundary/SNAP-HiC-Diff_v2.{split}.top_200.loci.tsv") for split in folds]]
        for label, chosen in (("both", slice(None)), *((split, slice(i, i + 1)) for i, split in enumerate(folds))):
            result = two_fold([arm[chosen] for arm in arms], sizes)
            note("R7" if label == "both" else "R7 per fold, report only", label, word(result["ci_low"] >= -0.03), **result)
    write_verdict(checks, folder / "verdict.tsv")


def write_verdict(checks, path):
    """The log names the table and its length only: all gates are opened together, and logs are read before that."""
    from benchmark import schema
    schema.write_table(pd.DataFrame(checks), path)
    print(f"evaluation finished: {len(checks)} rows in {path}", flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("step", choices=["preflight", "prepare", "caller", "cells", "evaluate",
                                         "u1-resume-tail", "u1-resume-seal", "u1-resume-verify", "u1-resume-plan"])
    parser.add_argument("gate", choices=list(QUERIES))
    parser.add_argument("--root", default=str(DEFAULT_ROOT), help="output folder; default: %(default)s")
    parser.add_argument("--archive", required=True, help="the read-only v1.1.6 confirmation")
    parser.add_argument("--external", help="hg38 matrices and annotation; default: data/benchmark_external/hg38 of the archive's project")
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--upstream-root", help="u1-resume-tail: the v1.2.3 folder of gates R and U1, only read")
    parser.add_argument("--u2-upstream-root", help="u1-resume-tail: the v1.2.3 folder of gate U2, only read")
    parser.add_argument("--dry-run", action="store_true", help="u1-resume-tail: check everything and write nothing")
    args = parser.parse_args(argv)
    resume = args.step.startswith("u1-resume-")
    if resume and args.gate != "U1":
        parser.error("only gate U1 is resumed")
    if (args.step == "u1-resume-tail") != bool(args.upstream_root and args.u2_upstream_root):
        parser.error("u1-resume-tail, and no other step, needs --upstream-root and --u2-upstream-root")
    gate = Gate(args.gate, args.root, args.archive, args.external)
    gate.check_external()
    print(f"code {clean_commit()}", flush=True)
    if resume:
        from benchmark import v31_resume
        {"tail": lambda: v31_resume.tail(gate, args.upstream_root, args.u2_upstream_root, args.dry_run),
         "seal": lambda: v31_resume.seal(gate, args.workers),
         "verify": lambda: v31_resume.verify(gate, args.workers),
         "plan": lambda: v31_resume.check_plan(gate)}[args.step.removeprefix("u1-resume-")]()
    elif args.step == "preflight":
        preflight(gate, args.workers)
    elif args.step == "evaluate":
        evaluate(gate, args.workers)
    else:
        {"prepare": prepare, "caller": caller, "cells": cells}[args.step](gate)


if __name__ == "__main__":
    main()
