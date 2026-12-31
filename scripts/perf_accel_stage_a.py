#!/usr/bin/env python3
"""Stage A jobs: the banded insulation backend against Perl and r2, and one pair job with 4 cores.

prepare  (login node) clones HEAD and copies the few inputs each run needs out of r2, which is only read.
submit   (login node) sends the jobs, each with a hard time limit, and prints their ledger rows.
collect  (login node) reads the summaries and scheduler logs of finished jobs; it does not wait.
plan, crop, full and pair run on a compute node; each writes summary/NAME.json.

The jobs of FIX_JOBS belong to the folder FIX, made by prepare_fix: they judge the outputs of stage_a again
with corrected comparison programs, compare the names of failing tests between the base commit and HEAD, and run
the banded rules once more in a new output folder, since the merge rule and the records changed.

The jobs of CONTROLS repeat three more pairs of r2 with 4 cores in the folder pair_controls, made by
prepare_controls. Their rule and limits are in docs/perf-accel/pair_controls.md. `judge` (login node) repeats the
verdict with the scheduler's own peak memory and run time once a job has ended.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
from pathlib import Path
import re
import resource
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import time
from xml.etree import ElementTree

import psutil
import yaml

import hc04_a01 as r2_run
from compare_numeric_outputs import compare_files
from cworld_is_backend import check_output_root
from cworld_is_config import parse_cworld_is_settings

ROOT = Path(__file__).resolve().parent.parent
BASE = "f71808c06986453c1d6795c8d220934c009ba66c"
FULL, CROP, PAIR = "H1394_rep1", "L158_rep1", "L158_rep1_vs_rep2"
CROP_BINS = 3000
# name: (cores, memory in GB, time limit in s)
JOBS = {"plan": (1, 5, 900), "crop_start": (4, 20, 1500), "crop_masked": (4, 20, 1500),
        "crop_end": (4, 20, 1500), "full": (2, 10, 1800), "pair": (4, 20, 7200)}
FIX = "stage_a_fix2"            # one folder per round of review; stage_a_fix belongs to commit b8e70eb
FIX_JOBS = {"recheck_is": (1, 5, 600), "recheck_pair": (1, 5, 2400), "recheck_plan": (1, 5, 600),
            "full_again": (2, 10, 450),
            "suite_before": (4, 20, 1800), "suite_after": (4, 20, 1800)}
CONTROL = "pair_controls"
# pair: (time limit in s, wall time in s of 12 cores to compare with). H1409 ran on a busy node, 3027 s; the median
# of the 32 pairs stands in for it.
CONTROLS = {"L319_rep1_vs_rep2": (3000, 1104), "H1409_rep1_vs_rep2": (5400, 1170), "L227_rep1_vs_rep2": (3000, 1341)}
ALL_JOBS = {**JOBS, **FIX_JOBS, **{name: (4, 20, limit) for name, (limit, _) in CONTROLS.items()}}
PEAK_LIMIT_MB, WALL_FACTOR, CHARGE_FACTOR = 18000, 1.5, 0.6
SUITE = ("locus_heatmap", "benchmark_p0", "cworld_is", "multiscale", "is_boundary", "is_change")   # slowest first


def core_hours(cores, memory, seconds):
    return max(cores, math.ceil(memory / 5)) * seconds / 3600


def folder_of(name):
    return FIX if name in FIX_JOBS else CONTROL if name in CONTROLS else "stage_a"


def plan_settings(out, stage, cores):
    settings, pairs = r2_run.load_plan()
    rows = r2_run.read_inventory(settings, pairs)
    source = Path(settings["outdir"])
    return dict(settings, outdir=str(out), cpu=dict(settings["cpu"], **{stage: cores})), pairs, rows, source


def edit_config(run, change):
    path = run / "config/config.yaml"
    config = yaml.safe_load(path.read_text())
    change(config)
    path.write_text(yaml.safe_dump(config, sort_keys=False))


# ── login node ───────────────────────────────────────────────────────────────

def prepare_run(out, stage, cores, name, pair_id, samples, change):
    """An output root that looks like r2 just before this job: same inputs, same time stamps."""
    settings, pairs, rows, source = plan_settings(out, stage, cores)
    pair = next(p for p in pairs if p["pair_id"] == pair_id)
    (out / "tmp").mkdir(parents=True)
    subprocess.run(["git", "clone", "-q", "--depth", "1", f"file://{ROOT}", str(out / "code")], check=True)
    head = r2_run.git("rev-parse", "HEAD")
    (out / r2_run.PROVENANCE).write_text(json.dumps({"commit": head, "uncommitted_changes": False}) + "\n")
    files = ["depth_table.tsv", "logs/convert_to_mcool/detect_manifest.tsv"]
    for sample in samples:
        files += [f"raw/{sample}/{sample}__{r2_run.CHROM}.raw.cool",
                  f"balanced/{sample}/{sample}__{r2_run.CHROM}_iced.cool", f"depth/{sample}.depth.json",
                  f"logs/extract_balance/{sample}.done", f"logs/convert_to_mcool/{sample}.converted"]
    for file in files:
        (out / file).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source / file, out / file)
    r2_run.make_run_folder(settings, rows, out, name, stage, [pair])
    age_code_and_tables(out, name, source)
    edit_config(out / "runs" / name, change)


def age_code_and_tables(out, name, source):
    """Give the clone and the run's tables the time of r2's tables, which precede r2's thinned matrices.

    The thinning step lists its own scripts as inputs; newer ones would make Snakemake rebuild the copies.
    """
    stamp = (source / "runs" / name / "data/manifest.tsv").stat().st_mtime
    for path in [*(out / "code").rglob("*"), *(out / "runs" / name).rglob("*")]:
        if ".git" not in path.parts:
            os.utime(path, (stamp, stamp), follow_symlinks=False)


def full_change(config):
    config["meltron"]["cworld_is"]["backend"] = "banded"


def pair_change(config):
    # The run differs from r2 in two ways: 4 threads per job and one BLAS thread per process.
    config["parallel"]["single_thread_blas"] = True
    config["hictk"]["threads"] = 12


def prepare_full(top):
    prepare_run(top / "full", "is", JOBS["full"][0], f"is_{FULL}", FULL.replace("_rep1", "_rep1_vs_rep2"), [FULL],
                full_change)


def prepare(top):
    if r2_run.git("status", "--porcelain", "--untracked-files=no"):
        raise ValueError("commit every change first; the jobs run a clone of HEAD")
    if (top / "stage_a").exists():
        raise FileExistsError(top / "stage_a")
    for folder in ("logs", "summary", "plan"):
        (top / "stage_a" / folder).mkdir(parents=True)
    top = top / "stage_a"
    prepare_full(top)
    prepare_run(top / "pair", "pair", JOBS["pair"][0], f"pair_{PAIR}", PAIR, ["L158_rep1", "L158_rep2"], pair_change)
    for name, commit in (("before", BASE), ("after", "HEAD")):
        (top / "plan" / name).mkdir()
        archive = subprocess.run(["git", "-C", str(ROOT), "archive", commit], check=True, capture_output=True).stdout
        subprocess.run(["tar", "-x", "-C", str(top / "plan" / name)], input=archive, check=True)
    shutil.copytree(top / "full/code", top / "code")
    shutil.copy2(top / "full" / r2_run.PROVENANCE, top / r2_run.PROVENANCE)
    print(f"[INFO] prepared {top}")


def prepare_controls(top):
    if r2_run.git("status", "--porcelain", "--untracked-files=no"):
        raise ValueError("commit every change first; the jobs run a clone of HEAD")
    top = top / CONTROL
    if top.exists():
        raise FileExistsError(top)
    for folder in ("logs", "summary"):
        (top / folder).mkdir(parents=True)
    for name in CONTROLS:
        entry = next(p for p in r2_run.load_plan()[1] if p["pair_id"] == name)
        prepare_run(top / name, "pair", ALL_JOBS[name][0], f"pair_{name}", name, [entry["sample_a"], entry["sample_b"]],
                    pair_change)
    shutil.copytree(top / name / "code", top / "code")
    shutil.copy2(top / name / r2_run.PROVENANCE, top / r2_run.PROVENANCE)
    print(f"[INFO] prepared {top}")


def submit(rounds, names, nodes):
    settings, *_ = plan_settings(rounds, "is", 1)
    for name in names:
        top = rounds / folder_of(name)
        cores, memory, limit = ALL_JOBS[name]
        script = f"{top}/code/scripts/perf_accel_stage_a.py"
        command = (f"env SNAP_CODE_PROVENANCE={top}/{r2_run.PROVENANCE} "
                   f"{settings['snaphic']}/bin/python -B {script} {name} --top {rounds}")
        done = subprocess.run(["dsub", "-n", f"perf_{name}", "-q", "arm", "-aa", "-R", f"cpu={cores},mem={memory}000MB",
                               "-T", str(limit), "-nl", nodes, "-oo", f"{top}/logs/{name}_%J.log", command],
                              stdin=subprocess.DEVNULL, capture_output=True, text=True)
        job = re.search(r"<(\d+)>", done.stdout)
        if not job:
            raise RuntimeError(f"submission of {name} failed: {done.stdout}{done.stderr}")
        print(job[1], f"stage A {name}", cores, memory, limit, f"{core_hours(cores, memory, limit):.2f}", "",
              "SUBMITTED", f"outputs/{rounds.name}/{top.name}/logs/{name}_{job[1]}.log", sep="\t")


def collect(rounds):
    for name, (cores, memory, _) in ALL_JOBS.items():
        top = rounds / folder_of(name)
        for log in sorted((top / "logs").glob(f"{name}_[0-9]*.log")):
            usage = dict(re.findall(r"^\s+(EXIT_CODE|MRUN_TIME|USER_CPU_TIME|MEM_MAX):\s+(\d+)", log.read_text(), re.M))
            charge = core_hours(cores, memory, int(usage["MRUN_TIME"])) if "MRUN_TIME" in usage else None
            print(log.name, usage, "charged core-hours:", charge and round(charge, 3))
        summary = top / "summary" / f"{name}.json"
        print(f"  {name}:", json.dumps(json.loads(summary.read_text()), indent=1) if summary.exists() else "no summary")


def scheduler_usage(log):
    return {key: int(value) for key, value in re.findall(
        r"^\s+(EXIT_CODE|MRUN_TIME|MEM_MAX|MEM_MAX_SUM):\s+(\d+)", log.read_text(errors="replace"), re.M)}


def judge(rounds, names):
    """The verdict of each control with the scheduler's numbers, in summary/PAIR.final.json; earlier files stay."""
    top, passed = rounds / CONTROL, True
    for name in names or CONTROLS:
        logs = sorted((top / "logs").glob(f"{name}_[0-9]*.log"))
        usage = scheduler_usage(logs[-1]) if logs else {}
        summary = top / "summary" / f"{name}.json"
        if "MRUN_TIME" not in usage:
            print(name, "has not ended")
            passed = False
            continue
        inside = json.loads(summary.read_text()) if summary.exists() else {}
        result = {"job": name, "log": str(logs[-1]), "scheduler": usage, "exit_code_0": usage.get("EXIT_CODE") == 0}
        if "workflow" in inside:
            result.update(pair_criteria(name, inside, inside["workflow"]["wall_s"],
                                        usage.get("MEM_MAX_SUM", usage["MEM_MAX"]), usage["MRUN_TIME"]))
        else:
            result["error"] = inside.get("error", "the job wrote no summary")
        result["ok"] = result.get("ok", False) and result["exit_code_0"]
        write_summary(top, f"{name}.final", result)
        print(json.dumps(result, indent=1))
        passed &= result["ok"]
    return 0 if passed else 1


# ── compute node ─────────────────────────────────────────────────────────────

def timed(action):
    """Wall time, CPU time of the child processes, and the largest single child."""
    before, start = resource.getrusage(resource.RUSAGE_CHILDREN), time.monotonic()
    result = action()
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    return result, {"wall_s": round(time.monotonic() - start, 1),
                    "cpu_s": round(after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime, 1),
                    "largest_process_mb": round(after.ru_maxrss / 1024, 1)}


def with_peak(action, interval=5):
    """Result of `action` and the peak memory in MiB of all processes below this one together.

    Samples of the shares (PSS) miss short peaks, so the largest single process, which the kernel keeps, also counts.
    """
    peak, stop = [0.0], threading.Event()

    def watch():
        while not stop.wait(interval):
            total = 0
            for process in psutil.Process().children(recursive=True):
                try:
                    total += process.memory_full_info().pss
                except psutil.Error:        # it ended in the meantime
                    pass
            peak[0] = max(peak[0], total / 2**20)
    thread = threading.Thread(target=watch, daemon=True)
    thread.start()
    try:
        result = action()
    finally:
        stop.set()
        thread.join()
    return result, round(max(peak[0], resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024), 1)


def benchmark_row(path):
    names, values = (line.split("\t") for line in path.read_text().splitlines()[:2])
    return dict(zip(names, values))


def is_settings():
    return parse_cworld_is_settings(yaml.safe_load((ROOT / "config/config.yaml").read_text()))


def compare_is(reference, candidate, samples, extra=()):
    """Chromosome HC04_A01 with all configured distances, nothing else."""
    extra = ["--chroms", r2_run.CHROM, "--distances", *map(str, is_settings().is_distances_bp), *extra]
    done = subprocess.run([sys.executable, "-B", str(ROOT / "scripts/compare_is_backends.py"), "--reference",
                           str(reference), "--candidate", str(candidate), "--samples", *samples, *extra],
                          capture_output=True, text=True)
    if not done.stdout:
        raise RuntimeError(done.stderr)
    report = json.loads(done.stdout)
    report["differences"] = report["differences"][:12]
    return report


def compare_crop(out, sample):
    # Perl wrote each bedGraph in work/dDISTANCE; is_parity.py moved it.
    return compare_is(out / "perl", out / "banded", [sample], ["--reference-moved-from", f"{out}/work/d{{distance}}"])


def dry_run_text(code, work):
    """Plan of the whole default workflow for two samples, one pair and two chromosomes."""
    for folder in ("config", "data", "out/logs/convert_to_mcool"):
        (work / folder).mkdir(parents=True)
    shutil.copyfile(code / "Snakefile", work / "Snakefile")
    for name in ("scripts", "rules", "env", "config/benchmark_sample_units.tsv"):
        (work / name).symlink_to(code / name)
    config = yaml.safe_load((code / "config/config.yaml").read_text())
    config.update(outdir=str(work / "out"), tmpdir=str(work / "tmp"))
    (work / "config/config.yaml").write_text(yaml.safe_dump(config))
    (work / "config/chroms.yaml").write_text("chroms: [HC04_A01, HC04_A02]\n")
    rows = "sample_id\tcool_uri\tassembly\n"
    for sample in ("L158_rep1", "L158_rep2"):
        (work / f"data/{sample}.mcool").touch()
        rows += f"{sample}\t{work}/data/{sample}.mcool\tHC04\n"
    for table in ("manifest.tsv", "manifest_mcool.tsv"):
        (work / "data" / table).write_text(rows)
    (work / "data/window_compare_pairs.yaml").write_text(yaml.safe_dump({"comparisons": [
        dict(name=PAIR, sample_a="L158_rep1", sample_b="L158_rep2")]}))
    texts = {}
    for name, targets in (("is", [str(work / f"out/IS/{s}/{s}_IS.tsv") for s in ("L158_rep1", "L158_rep2")]),
                          ("default", [])):
        done = subprocess.run([f"{sys.prefix}/bin/snakemake", "-n", "-p", "--rerun-triggers", "mtime", "--configfile",
                               "config/config.yaml", "--", *targets], cwd=work, capture_output=True, text=True,
                              env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
        text = (done.stdout + done.stderr).replace(str(work), "WORK").replace(str(code), "CODE")
        # The clock and the order of ready jobs are not part of the plan.
        blocks = re.sub(r"^\[\w{3} \w{3} .*\]$", "", text, flags=re.M)
        blocks = re.sub(r"^(\s+jobid: |\s+reason: ).*$", "", blocks, flags=re.M)
        # Nor is the banner: run time, run number, host and a hash that covers the work folder's name.
        blocks = sorted(block for block in re.split(r"\n\s*\n", blocks) if not block.startswith("SNAKEMAKE\n"))
        texts[name] = {"exit_code": done.returncode, "blocks": blocks,
                       "jobs": len(re.findall(r"^\s+jobid: ", text, re.M)), "tail": text[-1500:]}
    return texts


def plan(top):
    work = Path(os.environ.get("TMPDIR", "/tmp")) / f"perf_plan_{os.getpid()}"
    try:
        plans = {name: dry_run_text(top / "plan" / name, work / name) for name in ("before", "after")}
    finally:
        shutil.rmtree(work, ignore_errors=True)
    result = {"base": BASE}
    for target in ("is", "default"):
        a, b = plans["before"][target], plans["after"][target]
        result[target] = {"equal": a["blocks"] == b["blocks"], "exit_codes": [a["exit_code"], b["exit_code"]],
                          "jobs": [a["jobs"], b["jobs"]],
                          "only_before": [x for x in a["blocks"] if x not in b["blocks"]][:4],
                          "only_after": [x for x in b["blocks"] if x not in a["blocks"]][:4]}
        if a["exit_code"] or b["exit_code"]:
            result[target]["tail"] = b["tail"]
    result["ok"] = all(result[t]["equal"] and result[t]["exit_codes"] == [0, 0] and result[t]["jobs"][0] > 0
                       for t in ("is", "default"))
    return result


def crop(top, region):
    settings, _, _, source = plan_settings(top, "is", 1)
    python, chrom = f"{settings['cworld']}/bin/python", r2_run.CHROM
    out = top / "crops" / region
    cool, sample, name = out / "crop.cool", f"{CROP}_{region}", f"{CROP}_{region}__{chrom}"
    parsed = is_settings()
    distances = [str(d) for d in parsed.is_distances_bp]
    env = dict(r2_run.environment(dict(settings, outdir=str(top)), "is"), CWORLD_PREFIX=settings["cworld"])
    parity = [python, "-B", str(ROOT / "test/cworld_is/is_parity.py")]

    def run(command):
        done = subprocess.run(list(map(str, command)), env=env, capture_output=True, text=True)
        print(done.stdout[-3000:], done.stderr[-3000:], flush=True)
        if done.returncode:
            raise RuntimeError(f"exit code {done.returncode}: {command[:4]}")
        return done.stdout.strip()
    result = {"crop": run([*parity, "crop", "--region", region, "--bins", CROP_BINS, "--chrom", chrom, "--out", cool,
                           "--cool", source / f"balanced/{CROP}/{CROP}__{chrom}_iced.cool"])}
    _, result["banded"] = timed(lambda: run(
        [python, "-B", ROOT / "scripts/compute_is_banded.py", "--cool", cool, "--chrom", chrom, "--distances",
         *distances, "--ids-divisor", parsed.ids_divisor, "--expected-bin-size", parsed.source_resolution_bp,
         "--prefix", out / "banded/cworld_insulation" / sample / name, "--log", out / "banded.log"]))
    _, result["perl"] = timed(lambda: run(
        [*parity, "reference", "--cool", cool, "--chrom", chrom, "--sample", sample, "--distances", *distances,
         "--work", out / "work", "--out", out / "perl", "--jobs", JOBS[f"crop_{region}"][0]]))
    for side in ("banded", "perl"):
        manifest = out / side / "cworld_insulation" / sample / f"{name}.is_manifest.tsv"
        run([python, "-B", ROOT / "scripts/convert_cworld_IS_to_meltron_IS.py", "--sample", sample, "--chroms", chrom,
             "--manifests", manifest, "--outdir", out / side, "--is-distances", ",".join(distances),
             "--expected-bin-size", parsed.source_resolution_bp, "--log", out / f"{side}_merge.log"])
    result["comparison"] = compare_crop(out, sample)
    result["ok"] = result["comparison"]["identical"]
    return result


def full(top):
    out = top / "full"
    settings, _, _, source = plan_settings(out, "is", JOBS["full"][0])
    _, usage = timed(lambda: r2_run.snakemake(settings, "is", f"is_{FULL}", [out / f"IS/{FULL}/{FULL}_IS.tsv"]))
    check_output_root(out, "banded")
    log = f"benchmark/compute_IS/{FULL}__{r2_run.CHROM}_compute_IS.tsv"
    old, new = benchmark_row(source / log), benchmark_row(out / log)
    speedup = float(old["s"]) / float(new["s"])
    comparison = compare_is(source, out, [FULL])
    return {"ok": comparison["identical"] and speedup >= 50 and usage["largest_process_mb"] <= 5000,
            "workflow": usage, "rule_seconds": {"r2": old["s"], "banded": new["s"]}, "speedup": round(speedup, 1),
            "rule_max_rss_mb": {"r2": old["max_rss"], "banded": new["max_rss"]}, "comparison": comparison}


def pair_files(entry):
    """Every file the pair job makes, from the rules' output names: (relative paths, their folders)."""
    files, chrom, scales = [], r2_run.CHROM, [f"window_scales/r4000/{scale}" for scale in r2_run.SCALES]
    for sample in (entry["sample_a"], entry["sample_b"]):
        name = f"{sample}/{sample}__{chrom}"
        files += [f"expected/{name}_cooltools.tsv", f"expected/{name}_expected.npz", f"oe/{name}_oe.npz"]
        files += [f"{scale}/windows/{name}_{kind}" for scale in scales for kind in (
            "gap_filled.h5", "gaps.tsv", "gaussian.h5", "ln_oe.h5", "window_qc.tsv", "zscore.h5")]
    pair_id = entry["pair_id"]
    files += [f"{scale}/window_compare/{pair_id}/{pair_id}_{kind}.tsv" for scale in scales
              for kind in ("covariates", "gaussian_metrics", "tw", "window_pair_metrics")]
    return files, sorted({str(Path(file).parent) for file in files})


def compare_pair(source, out, entry):
    expected, folders = pair_files(entry)
    files, differences = compare_files(source, out, expected, folders)
    return {"files_expected": len(expected), "files_compared": files, "files_different": len(differences),
            "differences": dict(list(differences.items())[:60])}


def run_pair(out, pair_id):
    """One pair with 4 cores in its own output root, compared with r2."""
    settings, pairs, _, source = plan_settings(out, "pair", JOBS["pair"][0])
    entry = next(p for p in pairs if p["pair_id"] == pair_id)
    targets = [r2_run.pair_file(out, scale, entry) for scale in r2_run.SCALES]
    (_, usage), peak = with_peak(lambda: timed(
        lambda: r2_run.snakemake(settings, "pair", f"pair_{pair_id}", targets)))
    comparison = compare_pair(source, out, entry)
    return {"ok": not comparison["files_different"], "workflow": {**usage, "peak_mb": peak}, **comparison}


def pair(top):
    return {**run_pair(top / "pair", PAIR), "r2_median_of_12_cores": {"wall_s": 1170, "peak_mib": 15399}}


def pair_criteria(name, comparison, workflow_s, peak_mb, job_s):
    """The four criteria of docs/perf-accel/pair_controls.md. The charge is that of the whole job, comparison included."""
    cores, memory, _ = ALL_JOBS[name]
    reference = CONTROLS[name][1]
    charge, full = core_hours(cores, memory, job_s), core_hours(12, 60, reference)
    criteria = {
        "identical": {"ok": comparison["files_expected"] == comparison["files_compared"] == 86
                      and comparison["files_different"] == 0,
                      "value": comparison["files_compared"] - comparison["files_different"], "limit": 86},
        "peak_mb": {"ok": peak_mb <= PEAK_LIMIT_MB, "value": peak_mb, "limit": PEAK_LIMIT_MB},
        "workflow_wall_s": {"ok": workflow_s <= WALL_FACTOR * reference, "value": workflow_s,
                            "limit": WALL_FACTOR * reference},
        "charged_core_hours": {"ok": charge <= CHARGE_FACTOR * full, "value": round(charge, 3),
                               "limit": round(CHARGE_FACTOR * full, 3)}}
    return {"ok": all(c["ok"] for c in criteria.values()), "reference_wall_s": reference, "criteria": criteria}


def control(top, name, start):
    result = run_pair(top / name, name)
    return {**result, **pair_criteria(name, result, result["workflow"]["wall_s"], result["workflow"]["peak_mb"],
                                      time.monotonic() - start),
            "note": "peak and charge are measured inside the job; `judge` repeats them with the scheduler's numbers"}


# ── second look, after the review: nothing is computed again ─────────────────

def write_summary(top, name, result):
    (top / "summary" / f"{name}.json").write_text(json.dumps(result, indent=1) + "\n")


def recheck_is(top):
    """The outputs of `full` and of the crops, judged by the comparison program of this commit."""
    old = top.parent / "stage_a"
    *_, source = plan_settings(old, "is", 1)
    result = {"full.recheck": compare_is(source, old / "full", [FULL])}
    for region in ("start", "masked", "end"):
        out = old / "crops" / region
        result[f"crop_{region}.recheck"] = compare_crop(out, f"{CROP}_{region}")
    for name, report in result.items():
        write_summary(top, name, report)
    return {"ok": all(report["identical"] for report in result.values()), **result}


def recheck_pair(top):
    old = top.parent / "stage_a"
    finished = json.loads((old / "summary/pair.json").read_text())
    if "workflow" not in finished:
        raise RuntimeError(f"the pair job did not finish its workflow: {finished.get('error')}")
    _, pairs, _, source = plan_settings(old, "pair", 1)
    comparison = compare_pair(source, old / "pair", next(p for p in pairs if p["pair_id"] == PAIR))
    return {"ok": not comparison["files_different"], **comparison}


def outcomes(report, file):
    """{test: [passed, skipped, failed or error, message]} from a JUnit report"""
    found = {}
    for test in ElementTree.parse(report).iter("testcase"):
        bad = [child for child in test if child.tag in ("failure", "error")]
        status = {"failure": "failed", "error": "error"}[bad[-1].tag] if bad else \
            "skipped" if test.find("skipped") is not None else "passed"
        key = f"{file}::{test.get('classname', '')}::{test.get('name')}"
        if key not in found or status in ("failed", "error"):
            found[key] = [status, bad[-1].get("message", "")[:300] if bad else ""]
    return found


def suite(top, side):
    """The older tests, one pytest process per file, in a tree of `side`. They wait for the disk about half of the time,
    so there are two processes per core.

    Both trees lie under the project folder: some tests look for its .snakemake/conda in the folders above them.
    """
    tree, (cores, _, _) = top / "plan" / side, FIX_JOBS[f"suite_{side}"]
    settings, *_ = plan_settings(top, "is", 1)
    env = dict(os.environ, CWORLD_PREFIX=settings["cworld"], IS_PARITY_REQUIRED="1", PYTHONDONTWRITEBYTECODE="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", PATH=f"{settings['snaphic']}/bin:{os.environ['PATH']}",
               SNAP_CODE_PROVENANCE=str(top / "plan" / f"{side}.provenance.json"))
    files = [path for folder in SUITE for path in sorted((tree / "test" / folder).glob("test_*.py"))]
    tests, seconds, lock = {}, {}, threading.Lock()

    def save(complete):
        write_summary(top, f"suite_{side}", {"complete": complete, "files": len(files), "files_done": len(seconds),
                                             "seconds": seconds, "tests": dict(sorted(tests.items()))})

    def run(path, scratch):
        file, start = str(path.relative_to(tree)), time.monotonic()
        report = scratch / f"{path.parent.name}_{path.stem}.xml"
        done = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "--tb=short",
                               f"--basetemp={report.with_suffix('')}", f"--junitxml={report}", file], cwd=tree, env=env,
                              stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        found = outcomes(report, file) if report.exists() else {}
        if done.returncode not in (0, 1) or not found:
            found[f"{file}::whole file"] = ["error", f"pytest exit code {done.returncode}: {done.stdout[-300:]}"]
        with lock:
            print(f"== {file}\n{done.stdout[-6000:]}", flush=True)
            tests.update(found)
            seconds[file] = round(time.monotonic() - start, 1)
            save(False)
    with tempfile.TemporaryDirectory(prefix="perf_suite_") as scratch, ThreadPoolExecutor(2 * cores) as pool:
        list(pool.map(lambda path: run(path, Path(scratch)), files))
    save(True)
    sides = [top / "summary" / f"suite_{name}.json" for name in ("before", "after")]
    if all(path.exists() and json.loads(path.read_text())["complete"] for path in sides):
        before, after = (json.loads(path.read_text())["tests"] for path in sides)
        write_summary(top, "suite_comparison", compare_suites(before, after))
    return {"ok": True, "tests": len(tests), "not_passed": sum(s in ("failed", "error") for s, _ in tests.values())}


def compare_suites(before, after):
    """Names, not counts. `ok`: nothing fails that passed before, no test is gone, no new test fails."""
    bad = [{name for name, (status, _) in tests.items() if status in ("failed", "error")} for tests in (before, after)]
    shared = before.keys() & after.keys()
    changed = {name: [before[name][0], *after[name]] for name in sorted(shared) if before[name][0] != after[name][0]}
    worse = sorted((bad[1] - bad[0]) & shared)
    new_bad, gone = sorted(bad[1] - shared), sorted(before.keys() - shared)
    return {"ok": not (worse or new_bad or gone), "tests": [len(before), len(after)], "bad": [len(b) for b in bad],
            "bad_in_both": {name: before[name][0] for name in sorted(bad[0] & bad[1])},
            "only_after_is_bad": worse, "only_before_is_bad": sorted((bad[0] - bad[1]) & shared),
            "changed_status": changed, "new_tests": len(after.keys() - shared), "new_tests_bad": new_bad, "gone": gone}


def prepare_fix(top):
    """Trees of the base and of HEAD, and a third one the jobs run from, all without git."""
    if r2_run.git("status", "--porcelain", "--untracked-files=no"):
        raise ValueError("commit every change first; the jobs run a copy of HEAD")
    top = top / FIX
    if top.exists():
        raise FileExistsError(top)
    for folder in ("logs", "summary", "tmp"):
        (top / folder).mkdir(parents=True)
    head = r2_run.git("rev-parse", "HEAD")
    for folder, commit in (("plan/before", BASE), ("plan/after", head), ("code", head)):
        (top / folder).mkdir(parents=True)
        archive = subprocess.run(["git", "-C", str(ROOT), "archive", commit], check=True, capture_output=True).stdout
        subprocess.run(["tar", "-x", "-C", str(top / folder)], input=archive, check=True)
        for record in [top / f"{folder}.provenance.json"] + ([top / r2_run.PROVENANCE] if folder == "code" else []):
            record.write_text(json.dumps({"commit": commit, "uncommitted_changes": False}) + "\n")
    prepare_full(top)
    print(f"[INFO] prepared {top}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["prepare", "prepare_fix", "prepare_controls", "submit", "collect", "judge",
                                            *ALL_JOBS])
    parser.add_argument("names", nargs="*", help="for submit and judge: jobs")
    parser.add_argument("--top", type=Path, required=True, help="output folder of round 1")
    parser.add_argument("--nodes", default="!agent-ARM-03", help="for submit: value of dsub -nl")
    args = parser.parse_args()
    top = args.top.absolute()
    if args.command == "prepare":
        return prepare(top)
    if args.command == "prepare_fix":
        return prepare_fix(top)
    if args.command == "prepare_controls":
        return prepare_controls(top)
    if args.command == "judge":
        return judge(top, args.names)
    if args.command == "submit":
        return submit(top, args.names, args.nodes)
    if args.command == "collect":
        return collect(top)
    if socket.gethostname().startswith("cli"):
        raise RuntimeError("this is a login node; use submit")
    top, start = top / folder_of(args.command), time.monotonic()
    try:
        if args.command in CONTROLS:
            result = control(top, args.command, start)
        elif args.command.startswith("crop_"):
            result = crop(top, args.command.removeprefix("crop_"))
        elif args.command.startswith("suite_"):
            result = suite(top, args.command.removeprefix("suite_"))
        else:
            result = {"plan": plan, "full": full, "pair": pair, "recheck_is": recheck_is, "recheck_pair": recheck_pair,
                      "recheck_plan": plan,
                      "full_again": full}[args.command](top)
    except Exception as error:
        result = {"ok": False, "error": f"{type(error).__name__}: {error}"[-3000:]}
    result = {"job": args.command, "host": socket.gethostname(), **result,
              "job_wall_s": round(time.monotonic() - start, 1)}
    # The suites keep their own file, with the outcome of every test.
    write_summary(top, f"{args.command}.job" if args.command.startswith("suite_") else args.command, result)
    print(json.dumps(result, indent=1))
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
