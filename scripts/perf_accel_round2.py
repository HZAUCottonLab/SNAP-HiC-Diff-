#!/usr/bin/env python3
"""Round 2 jobs: the fast gap QC and sliding windows against r2 on HC04_A01. r2 is only read.

prepare  (login node) copies the base commit and HEAD, and gives the pair job its inputs, in TOP/NAME.
submit   (login node) sends jobs, each with a hard time limit, and prints their ledger rows.
collect  (login node) prints summaries, scheduler usage and the step times next to round 1; it does not wait.
prepare_rest  (login node) copies HEAD for the jobs rest_* into another TOP.
steps_*  both programs for every scale of the two replicates of one line; every file compared with r2.
rest_*   the same for the other 56 samples of r2, eight in each job.
rest_2_tail  only the comparisons that rest_2, stopped by its time limit, had not reported; no step runs again.
pair     one whole pair job with 4 cores and both fast steps; its 86 files compared with r2, then a second start.
plan     the default Snakemake plan of the base commit and of HEAD.
suite_*  the older tests in the tree of either commit.
pair, plan and suite_* reuse perf_accel_stage_a.py.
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
from window_backend import STEPS, check_output_root, covered_files, done_path

ROOT = Path(__file__).resolve().parent.parent
BASE = "18b11f1"
LINES = ("L319", "H1409", "L227", "L158")
REST = range(1, 8)                          # 28 lines, four in each job
PAIR = "L319_rep1_vs_rep2"                  # ran with 4 cores and the reference programs in round 1
PAIR_SAMPLES = ["L319_rep1", "L319_rep2"]
# name: (cores, memory in GB, time limit in s)
# Four programs at a time use two and a half cores, because they also wait for the disk; the tests use two. The slowest
# node needed 1,100 s for a rest_* job.
JOBS = {**{f"steps_{line}": (3, 15, 1200) for line in LINES}, "pair": (4, 20, 2400), "plan": (1, 5, 600),
        "suite_before": (3, 15, 3000), "suite_after": (3, 15, 3000), **{f"rest_{k}": (3, 15, 2400) for k in REST},
        "rest_2_tail": (2, 10, 1500)}
GAP, WINDOWS = STEPS["gap_qc"][1], STEPS["sliding_window"][1]


# ── login node ───────────────────────────────────────────────────────────────

def pair_change(config):
    round1.pair_change(config)
    for step in STEPS:
        config[step] = {"backend": "fast"}


def prepare(top, rest=False):
    if r2_run.git("status", "--porcelain", "--untracked-files=no"):
        raise ValueError("commit every change first; the jobs run a copy of HEAD")
    if top.exists():
        raise FileExistsError(top)
    for folder in ("logs", "summary", "tmp"):
        (top / folder).mkdir(parents=True)
    for folder, name in (("plan/before", BASE), ("plan/after", "HEAD"), ("code", "HEAD"))[2 if rest else 0:]:
        commit = r2_run.git("rev-parse", name)
        (top / folder).mkdir(parents=True)
        archive = subprocess.run(["git", "-C", str(ROOT), "archive", commit], check=True, capture_output=True).stdout
        subprocess.run(["tar", "-x", "-C", str(top / folder)], input=archive, check=True)
        for record in [top / f"{folder}.provenance.json"] + ([top / r2_run.PROVENANCE] if folder == "code" else []):
            record.write_text(json.dumps({"commit": commit, "uncommitted_changes": False}) + "\n")
    if not rest:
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
    for path in [*(top / "summary").glob("steps_*.json"), *(top / "summary").glob("rest_*.json")]:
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
    """Against r2, and against the records of the fast programs with SHA-256."""
    files = sample_files(sample, scale)
    for step in STEPS:
        folder = out / Path(files[0]).parents[2]
        covered_files(folder, step, sample, contents=True)
        if not done_path(folder, step, sample).exists():
            raise FileNotFoundError(done_path(folder, step, sample))
    return compare_files(source, out, files, [str(Path(files[0]).parent)])


def rest_lines(number):
    """Four of the lines of r2 that the steps_* jobs leave out."""
    samples = {sample for entry in r2_run.load_plan()[1] for sample in (entry["sample_a"], entry["sample_b"])}
    lines = sorted({sample.split("_")[0] for sample in samples} - set(LINES))
    if len(samples) != 64 or samples != {f"{line}_rep{k}" for line in (*lines, *LINES) for k in (1, 2)}:
        raise ValueError(f"unexpected samples in the plan of r2: {sorted(samples)}")
    return lines[number - 1::len(REST)]


def scale_bins():
    from window_scale_config import build_window_scales
    config = yaml.safe_load((ROOT / "config/config.yaml").read_text())
    return config, build_window_scales(config)


def steps(top, name, lines):
    """Gap QC of all samples, then the sliding windows, then the comparison; four processes at a time.

    The jobs steps_* ran at commit e1ee096, where the gap QC of a sample had the four cores to itself.
    """
    source = Path(r2_run.load_plan()[0]["outdir"])
    config, scales = scale_bins()
    out, chrom = top / "steps" / name, r2_run.CHROM
    root = out / "window_scales" / f"r{config['resolution']}"
    root.mkdir(parents=True)
    samples = [f"{line}_rep{k}" for line in lines for k in (1, 2)]
    python = [sys.executable, "-B"]

    def gap_qc(sample):
        return {"step": "gap_qc", "scale": "all", "sample": sample, **measured(
            [*python, ROOT / "scripts/compute_gap_qc_fast.py", "--sample", sample, "--chroms", chrom,
             "--balanced-cool-files", source / f"balanced/{sample}/{sample}__{chrom}_iced.cool", "--scale-root", root,
             "--scales", *(f"{name}:{s['window_size_bp']}:{s['step_size_bp']}" for name, s in scales.items()),
             "--resolution", config["resolution"], "--gradient-threshold", config["gap"]["gradient_threshold"],
             "--min-low-ratio", config["gap"]["min_low_ratio"],
             "--dynamic-raw-sum-cpm-pct", config["qc"]["dynamic_raw_sum_cpm_pct"],
             "--max-bad-bin-frac", config["qc"]["max_bad_bin_frac"],
             "--nan-abnormal-threshold", config["nan_density_breakpoint"]["abnormal_threshold"]],
            out / f"gap_qc_{sample}.log")}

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
    tasks = [(sample, scale) for scale in scales for sample in samples]
    with ThreadPoolExecutor(4) as pool:
        programs = [*pool.map(gap_qc, samples), *pool.map(windows, tasks)]
    differences, result = {}, {"ok": False, "samples": samples, "files_compared": 0}
    expected = sum(len(sample_files(*task)) for task in tasks)
    with ProcessPoolExecutor(4) as pool:
        for count, found in pool.map(compare_scale, *zip(*((source, out, *task) for task in tasks))):
            differences.update(found)
            result.update(files_expected=expected, files_compared=result["files_compared"] + count,
                          files_different=len(differences), differences=dict(list(differences.items())[:20]),
                          programs=programs)
            round1.write_summary(top, name, {"job": name, "complete": False, **result})
    for step in STEPS:
        check_output_root(root, step, "fast")
    result["ok"] = result["files_compared"] == expected == 30 * len(samples) and not differences
    return {**result, "complete": True}


def unreported(top, name):
    """(sample, scale) that the unfinished job `name` had not reported. It adds up its results in the order of tasks."""
    summary = json.loads((top / "summary" / f"{name}.json").read_text())
    tasks = [(sample, scale) for scale in scale_bins()[1] for sample in summary["samples"]]
    each = len(sample_files(*tasks[0]))
    if summary["complete"] or summary["files_expected"] != each * len(tasks) or summary["files_compared"] % each:
        raise ValueError(f"{name} is not an unfinished comparison")
    return tasks[summary["files_compared"] // each:]


def rest_tail(top, name):
    """Compare what is left of job `name` in the neighbouring folder validation_rest, which is only read."""
    first = top.parent / "validation_rest"
    tasks, out = unreported(first, name), first / "steps" / name
    source = Path(r2_run.load_plan()[0]["outdir"])
    files = [file for task in tasks for file in sample_files(*task)]
    compared, differences = 0, {}
    with ProcessPoolExecutor(2) as pool:
        for count, found in pool.map(compare_scale, *zip(*((source, out, *task) for task in tasks))):
            compared += count
            differences.update(found)
    for step in STEPS:          # rest_2 was stopped before this check of the whole folder
        check_output_root(out / "window_scales/r4000", step, "fast")
    return {"ok": compared == len(files) == 30 and not differences, "completes": name, "files_expected": len(files),
            "files_compared": compared, "files_different": len(differences), "differences": differences, "files": files}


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
    parser.add_argument("command", choices=["prepare", "prepare_rest", "submit", "collect", *JOBS])
    parser.add_argument("names", nargs="*", help="for submit: jobs")
    parser.add_argument("--top", type=Path, required=True, help="a new folder below outputs/perf_accel_round2")
    parser.add_argument("--nodes", default="!agent-ARM-03 !agent-ARM-35", help="for submit: value of dsub -nl")
    args = parser.parse_args()
    top, command = args.top.absolute(), args.command
    if command == "collect":
        return collect(top)
    if command.startswith("prepare"):
        return prepare(top, rest=command == "prepare_rest")
    if command == "submit":
        return submit(top, args.names, args.nodes)
    if socket.gethostname().startswith("cli"):
        raise RuntimeError("this is a login node; use submit")
    start = time.monotonic()
    try:
        if command.startswith("steps_"):
            result = steps(top, command, [command.removeprefix("steps_")])
        elif command == "rest_2_tail":
            result = rest_tail(top, "rest_2")
        elif command.startswith("rest_"):
            result = steps(top, command, rest_lines(int(command.removeprefix("rest_"))))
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
