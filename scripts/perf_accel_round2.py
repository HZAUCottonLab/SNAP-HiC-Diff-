#!/usr/bin/env python3
"""Round 2 jobs: the fast gap QC and sliding windows against r2 on HC04_A01. r2 is only read.

prepare  (login node) copies the base commit and HEAD, and gives the pair job its inputs, in TOP/NAME.
submit   (login node) sends jobs, each with a hard time limit, and prints their ledger rows.
collect  (login node) prints summaries, scheduler usage and the step times next to round 1; it does not wait.
steps_*  both programs for every scale of the two replicates of one line; every file compared with r2.
pair     one whole pair job with 4 cores and both fast steps; its 86 files compared with r2, then a second start.
plan     the default Snakemake plan of the base commit and of HEAD.
suite_*  the older tests in the tree of either commit.
The last three reuse perf_accel_stage_a.py.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import shutil
import socket
from statistics import median
import subprocess
import sys
import time

import yaml

import hc04_a01 as r2_run
import perf_accel_stage_a as round1
from compare_numeric_outputs import compare_files
from window_backend import STEPS, check_output_root, covered_files

ROOT = Path(__file__).resolve().parent.parent
BASE = "18b11f1"
LINES = ("L319", "H1409", "L227", "L158")
PAIR = "L319_rep1_vs_rep2"                  # ran with 4 cores and the reference programs in round 1
PAIR_SAMPLES = ["L319_rep1", "L319_rep2"]
# name: (cores, memory in GB, time limit in s)
JOBS = {**{f"steps_{line}": (4, 20, 900) for line in LINES}, "pair": (4, 20, 2400), "plan": (1, 5, 600),
        "suite_before": (4, 20, 1800), "suite_after": (4, 20, 1800)}
GAP, WINDOWS = STEPS["gap_qc"][1], STEPS["sliding_window"][1]


# ── login node ───────────────────────────────────────────────────────────────

def pair_change(config):
    round1.pair_change(config)
    for step in STEPS:
        config[step] = {"backend": "fast"}


def prepare(top):
    if r2_run.git("status", "--porcelain", "--untracked-files=no"):
        raise ValueError("commit every change first; the jobs run a copy of HEAD")
    if top.exists():
        raise FileExistsError(top)
    for folder in ("logs", "summary", "tmp"):
        (top / folder).mkdir(parents=True)
    for folder, name in (("plan/before", BASE), ("plan/after", "HEAD"), ("code", "HEAD")):
        commit = r2_run.git("rev-parse", name)
        (top / folder).mkdir(parents=True)
        archive = subprocess.run(["git", "-C", str(ROOT), "archive", commit], check=True, capture_output=True).stdout
        subprocess.run(["tar", "-x", "-C", str(top / folder)], input=archive, check=True)
        for record in [top / f"{folder}.provenance.json"] + ([top / r2_run.PROVENANCE] if folder == "code" else []):
            record.write_text(json.dumps({"commit": commit, "uncommitted_changes": False}) + "\n")
    round1.prepare_run(top / "pair", "pair", JOBS["pair"][0], f"pair_{PAIR}", PAIR, PAIR_SAMPLES, pair_change)
    print(f"[INFO] prepared {top}")


def submit(top, names, nodes):
    settings, *_ = round1.plan_settings(top, "is", 1)
    for name in names:
        cores, memory, limit = JOBS[name]
        command = (f"env SNAP_CODE_PROVENANCE={top}/{r2_run.PROVENANCE} OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "
                   f"{settings['snaphic']}/bin/python -B {top}/code/scripts/perf_accel_round2.py {name} --top {top}")
        done = subprocess.run(["dsub", "-n", f"r2_{name}", "-q", "arm", "-aa", "-R", f"cpu={cores},mem={memory}000MB",
                               "-T", str(limit), "-nl", nodes, "-oo", f"{top}/logs/{name}_%J.log", command],
                              stdin=subprocess.DEVNULL, capture_output=True, text=True)
        job = re.search(r"<(\d+)>", done.stdout)
        if not job:
            raise RuntimeError(f"submission of {name} failed: {done.stdout}{done.stderr}")
        print(job[1], f"round 2 {name}", cores, memory, limit, f"{round1.core_hours(cores, memory, limit):.2f}", "",
              "SUBMITTED", f"{top.parent.parent.name}/{top.parent.name}/{top.name}/logs/{name}_{job[1]}.log", sep="\t",
              flush=True)


def collect(top):
    for name, (cores, memory, _) in JOBS.items():
        for log in sorted((top / "logs").glob(f"{name}_[0-9]*.log")):
            usage = round1.scheduler_usage(log)
            charge = round1.core_hours(cores, memory, usage["MRUN_TIME"]) if "MRUN_TIME" in usage else None
            print(log.name, usage, "charged core-hours:", charge and round(charge, 3))
        path = top / "summary" / f"{name}{'.job' if name.startswith('suite_') else ''}.json"
        summary = json.loads(path.read_text()) if path.exists() else {}
        print(f"  {name}:", json.dumps({k: v for k, v in summary.items() if k != "programs"}) if summary else "no summary")
    comparison = top / "summary/suite_comparison.json"
    if comparison.exists():
        print("  suites:", comparison.read_text())
    step_times(top)


def step_times(top):
    """Medians of wall s, CPU s and memory in MiB: round 1 with 4 cores (Snakemake's benchmark), the fast programs."""
    fast = {}
    for path in (top / "summary").glob("steps_*.json"):
        for row in json.loads(path.read_text()).get("programs", []):
            fast.setdefault((row["step"], row["scale"]), []).append((row["wall_s"], row["cpu_s"], row["max_rss_mb"]))
    old = {}
    for path in (top.parent.parent / "perf_accel_round1" / round1.CONTROL).glob("*/window_scales/*/*/benchmark/*/*.tsv"):
        folder, scale = path.parent.name, path.parents[2].name
        row = round1.benchmark_row(path)
        old.setdefault((folder, scale), []).append(tuple(float(row[k]) for k in ("s", "cpu_time", "max_rss")))

    def middle(rows):
        return len(rows), *(round(median(values), 1) for values in zip(*rows))
    for table, title in ((old, "reference"), (fast, "fast")):
        for key in sorted(table):
            print(title, *key, *middle(table[key]), sep="\t")


# ── compute node ─────────────────────────────────────────────────────────────

def measured(command, log):
    """Run one program; wall time, CPU time and peak memory of exactly this process."""
    start = time.monotonic()
    with open(log, "w") as output:
        child = subprocess.Popen(list(map(str, command)), stdin=subprocess.DEVNULL, stdout=output, stderr=output)
        _, status, usage = os.wait4(child.pid, 0)
        child.returncode = os.waitstatus_to_exitcode(status)
    if child.returncode:
        raise RuntimeError(f"exit code {child.returncode}: {log}: {log.read_text()[-1500:]}")
    return {"wall_s": round(time.monotonic() - start, 1), "cpu_s": round(usage.ru_utime + usage.ru_stime, 1),
            "max_rss_mb": round(usage.ru_maxrss / 1024, 1)}


def sample_files(sample, scale):
    name = f"window_scales/r4000/{scale}/windows/{sample}/{sample}__{r2_run.CHROM}"
    return [name + ending for ending in (*GAP, *WINDOWS)]


def compare_scale(source, out, sample, scale):
    files = sample_files(sample, scale)
    return compare_files(source, out, files, [str(Path(files[0]).parent)])


def scale_bins():
    from window_scale_config import build_window_scales
    config = yaml.safe_load((ROOT / "config/config.yaml").read_text())
    return config, build_window_scales(config)


def steps(top, line):
    """Gap QC of a sample alone on the node's cores, then its sliding windows, four scales at a time."""
    source = Path(r2_run.load_plan()[0]["outdir"])
    config, scales = scale_bins()
    out, chrom = top / "steps" / line, r2_run.CHROM
    root = out / "window_scales" / f"r{config['resolution']}"
    root.mkdir(parents=True)
    programs, samples = [], [f"{line}_rep1", f"{line}_rep2"]
    python = [sys.executable, "-B"]
    for sample in samples:
        programs.append({"step": "gap_qc", "scale": "all", "sample": sample, **measured(
            [*python, ROOT / "scripts/compute_gap_qc_fast.py", "--sample", sample, "--chroms", chrom,
             "--balanced-cool-files", source / f"balanced/{sample}/{sample}__{chrom}_iced.cool", "--scale-root", root,
             "--scales", *(f"{name}:{s['window_size_bp']}:{s['step_size_bp']}" for name, s in scales.items()),
             "--resolution", config["resolution"], "--gradient-threshold", config["gap"]["gradient_threshold"],
             "--min-low-ratio", config["gap"]["min_low_ratio"],
             "--dynamic-raw-sum-cpm-pct", config["qc"]["dynamic_raw_sum_cpm_pct"],
             "--max-bad-bin-frac", config["qc"]["max_bad_bin_frac"],
             "--nan-abnormal-threshold", config["nan_density_breakpoint"]["abnormal_threshold"]],
            out / f"gap_qc_{sample}.log")})

    def windows(task):
        sample, name = task
        folder = root / name / "windows" / sample
        return {"step": "windows", "scale": name, "sample": sample, **measured(
            [*python, ROOT / "scripts/sliding_window_fast.py", "--sample", sample, "--chroms", chrom,
             "--gap-tsv-files", folder / f"{sample}__{chrom}_gaps.tsv",
             "--ln-oe-files", source / f"oe/{sample}/{sample}__{chrom}_oe.npz", "--outdir", folder,
             "--resolution", config["resolution"], "--window-size", scales[name]["window_size_bp"],
             "--step-size", scales[name]["step_size_bp"], "--sigma", config["smoothing"]["sigma"],
             "--log-file", out / "unused.log"], out / f"windows_{name}_{sample}.log")}
    tasks = [(sample, name) for sample in samples for name in scales]
    with ThreadPoolExecutor(4) as pool:
        programs += pool.map(windows, tasks)
    differences, compared = {}, 0
    with ProcessPoolExecutor(4) as pool:
        for count, found in pool.map(compare_scale, *zip(*((source, out, *task) for task in tasks))):
            compared += count
            differences.update(found)
    for step in STEPS:
        check_output_root(root, step, "fast")
        for sample, name in tasks:
            covered_files(root / name, step, sample, contents=True)
    expected = sum(len(sample_files(*task)) for task in tasks)
    return {"ok": compared == expected == 60 and not differences, "files_expected": expected, "files_compared": compared,
            "files_different": len(differences), "differences": dict(list(differences.items())[:20]),
            "programs": programs}


def pair(top):
    out = top / "pair"
    result = round1.run_pair(out, PAIR)
    # Once more: a finished folder has to be accepted and left alone.
    entry = next(p for p in r2_run.load_plan()[1] if p["pair_id"] == PAIR)
    files = [out / name for name in round1.pair_files(entry)[0]]
    before = [path.stat().st_mtime_ns for path in files]
    settings, *_ = round1.plan_settings(out, "pair", JOBS["pair"][0])
    targets = [r2_run.pair_file(out, scale, entry) for scale in r2_run.SCALES]
    _, again = round1.timed(lambda: r2_run.snakemake(settings, "pair", f"pair_{PAIR}", targets))
    unchanged = before == [path.stat().st_mtime_ns for path in files]
    return {**result, "ok": result["ok"] and result["files_compared"] == 86 and unchanged,
            "second_start": {**again, "files_unchanged": unchanged}}


def plan(top):
    work = Path(os.environ.get("TMPDIR", "/tmp")) / f"round2_plan_{os.getpid()}"
    try:
        with ThreadPoolExecutor(2) as pool:
            before, after = pool.map(lambda side: round1.dry_run_text(top / "plan" / side, work / side),
                                     ("before", "after"))
    finally:
        shutil.rmtree(work, ignore_errors=True)
    result = {}
    for target in before:
        a, b = before[target], after[target]
        result[target] = {"equal": a["blocks"] == b["blocks"], "exit_codes": [a["exit_code"], b["exit_code"]],
                          "jobs": [a["jobs"], b["jobs"]],
                          "only_before": [x for x in a["blocks"] if x not in b["blocks"]][:3],
                          "only_after": [x for x in b["blocks"] if x not in a["blocks"]][:3]}
    ok = all(r["equal"] and r["exit_codes"] == [0, 0] and r["jobs"][0] > 0 for r in result.values())
    return {"ok": ok, "base": BASE, **result}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["prepare", "submit", "collect", *JOBS])
    parser.add_argument("names", nargs="*", help="for submit: jobs")
    parser.add_argument("--top", type=Path, required=True, help="a new folder below outputs/perf_accel_round2")
    parser.add_argument("--nodes", default="!agent-ARM-03", help="for submit: value of dsub -nl")
    args = parser.parse_args()
    top, command = args.top.absolute(), args.command
    if command in ("prepare", "collect"):
        return {"prepare": prepare, "collect": collect}[command](top)
    if command == "submit":
        return submit(top, args.names, args.nodes)
    if socket.gethostname().startswith("cli"):
        raise RuntimeError("this is a login node; use submit")
    start = time.monotonic()
    try:
        if command.startswith("steps_"):
            result = steps(top, command.removeprefix("steps_"))
        elif command.startswith("suite_"):
            result = round1.suite(top, command.removeprefix("suite_"))
        else:
            result = {"pair": pair, "plan": plan}[command](top)
    except Exception as error:
        result = {"ok": False, "error": f"{type(error).__name__}: {error}"[-3000:]}
    result = {"job": command, "host": socket.gethostname(), **result, "job_wall_s": round(time.monotonic() - start, 1)}
    round1.write_summary(top, f"{command}.job" if command.startswith("suite_") else command, result)
    print(json.dumps(result, indent=1))
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
