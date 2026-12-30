#!/usr/bin/env python3
"""Stage A jobs: the banded insulation backend against Perl and r2, and one pair job with 4 cores.

prepare  (login node) clones HEAD and copies the few inputs each run needs out of r2, which is only read.
submit   (login node) sends the jobs, each with a hard time limit, and prints their ledger rows.
collect  (login node) reads the summaries and scheduler logs of finished jobs; it does not wait.
plan, crop, full and pair run on a compute node; each writes summary/NAME.json.
"""
import argparse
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
import time

import yaml

import hc04_a01 as r2_run
from compare_numeric_outputs import compare_folders

ROOT = Path(__file__).resolve().parent.parent
BASE = "f71808c06986453c1d6795c8d220934c009ba66c"
FULL, CROP, PAIR = "H1394_rep1", "L158_rep1", "L158_rep1_vs_rep2"
CROP_BINS = 3000
# name: (cores, memory in GB, time limit in s)
JOBS = {"tests": (4, 16, 1500), "plan": (1, 5, 900), "crop_start": (4, 20, 1500), "crop_masked": (4, 20, 1500),
        "crop_end": (4, 20, 1500), "full": (2, 10, 1800), "pair": (4, 20, 7200)}


def core_hours(cores, memory, seconds):
    return max(cores, math.ceil(memory / 5)) * seconds / 3600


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


def prepare(top):
    if r2_run.git("status", "--porcelain", "--untracked-files=no"):
        raise ValueError("commit every change first; the jobs run a clone of HEAD")
    if (top / "stage_a").exists():
        raise FileExistsError(top / "stage_a")
    for folder in ("logs", "summary", "plan"):
        (top / "stage_a" / folder).mkdir(parents=True)
    top = top / "stage_a"
    prepare_run(top / "full", "is", JOBS["full"][0], f"is_{FULL}", FULL.replace("_rep1", "_rep1_vs_rep2"), [FULL],
                full_change)
    prepare_run(top / "pair", "pair", JOBS["pair"][0], f"pair_{PAIR}", PAIR, ["L158_rep1", "L158_rep2"], pair_change)
    for name, commit in (("before", BASE), ("after", "HEAD")):
        (top / "plan" / name).mkdir()
        archive = subprocess.run(["git", "-C", str(ROOT), "archive", commit], check=True, capture_output=True).stdout
        subprocess.run(["tar", "-x", "-C", str(top / "plan" / name)], input=archive, check=True)
    shutil.copytree(top / "full/code", top / "code")
    shutil.copy2(top / "full" / r2_run.PROVENANCE, top / r2_run.PROVENANCE)
    print(f"[INFO] prepared {top}")


def submit(top, names):
    top = top / "stage_a"
    settings, *_ = plan_settings(top, "is", 1)
    for name in names:
        cores, memory, limit = JOBS[name]
        script = f"{top}/code/scripts/perf_accel_stage_a.py"
        command = f"{settings['snaphic']}/bin/python -B {script} {name} --top {top.parent}"
        done = subprocess.run(["dsub", "-n", f"perf_{name}", "-q", "arm", "-aa", "-R", f"cpu={cores},mem={memory}000MB",
                               "-T", str(limit), "-nl", "!agent-ARM-03", "-oo", f"{top}/logs/{name}_%J.log", command],
                              stdin=subprocess.DEVNULL, capture_output=True, text=True)
        job = re.search(r"<(\d+)>", done.stdout)
        if not job:
            raise RuntimeError(f"submission of {name} failed: {done.stdout}{done.stderr}")
        print(job[1], f"stage A {name}", cores, memory, limit, f"{core_hours(cores, memory, limit):.2f}", "",
              "SUBMITTED", f"outputs/{top.parent.name}/stage_a/logs/{name}_{job[1]}.log", sep="\t")


def collect(top):
    top = top / "stage_a"
    for name, (cores, memory, _) in JOBS.items():
        for log in sorted((top / "logs").glob(f"{name}_[0-9]*.log")):
            usage = dict(re.findall(r"^\s+(EXIT_CODE|MRUN_TIME|USER_CPU_TIME|MEM_MAX):\s+(\d+)", log.read_text(), re.M))
            charge = core_hours(cores, memory, int(usage["MRUN_TIME"])) if "MRUN_TIME" in usage else None
            print(log.name, usage, "charged core-hours:", charge and round(charge, 3))
        summary = top / "summary" / f"{name}.json"
        print(f"  {name}:", json.dumps(json.loads(summary.read_text()), indent=1) if summary.exists() else "no summary")


# ── compute node ─────────────────────────────────────────────────────────────

def timed(action):
    """Wall time, CPU time of the child processes, and the largest single child."""
    before, start = resource.getrusage(resource.RUSAGE_CHILDREN), time.monotonic()
    result = action()
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    return result, {"wall_s": round(time.monotonic() - start, 1),
                    "cpu_s": round(after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime, 1),
                    "largest_process_mb": round(after.ru_maxrss / 1024, 1)}


def benchmark_row(path):
    names, values = (line.split("\t") for line in path.read_text().splitlines()[:2])
    return dict(zip(names, values))


def compare_is(reference, candidate, samples, extra=()):
    done = subprocess.run([sys.executable, "-B", str(ROOT / "scripts/compare_is_backends.py"), "--reference",
                           str(reference), "--candidate", str(candidate), "--samples", *samples, *extra],
                          capture_output=True, text=True)
    if not done.stdout:
        raise RuntimeError(done.stderr)
    report = json.loads(done.stdout)
    report["differences"] = report["differences"][:12]
    return report


def run_tests(top):
    settings, *_ = plan_settings(top, "is", 1)
    env = dict(os.environ, CWORLD_PREFIX=settings["cworld"], IS_PARITY_REQUIRED="1", PYTHONDONTWRITEBYTECODE="1",
               PATH=f"{settings['snaphic']}/bin:{os.environ['PATH']}")
    parity = "test/cworld_is/test_is_banded.py"
    groups = {"parity": [parity], "cworld_is": ["test/cworld_is", "test/multiscale", f"--ignore={parity}"],
              "benchmark": ["test/benchmark_p0"],
              "workflow": ["test/is_boundary", "test/is_change", "test/locus_heatmap"]}
    running = {name: subprocess.Popen([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "--tb=short",
                                       *arguments], cwd=ROOT, env=env, stdout=subprocess.PIPE,
                                      stderr=subprocess.STDOUT, text=True) for name, arguments in groups.items()}
    result = {}
    for name, process in running.items():
        text = process.communicate()[0]
        print(text)
        lines = text.splitlines()
        result[name] = {"exit_code": process.returncode, "last_line": lines[-1] if lines else "",
                        "failed": [line for line in lines if line.startswith(("FAILED", "ERROR"))][:40]}
    return {"ok": all(entry["exit_code"] == 0 for entry in result.values()), **result}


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
    cworld_is = yaml.safe_load((ROOT / "config/config.yaml").read_text())
    from cworld_is_config import parse_cworld_is_settings
    parsed = parse_cworld_is_settings(cworld_is)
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
    result["comparison"] = compare_is(out / "perl", out / "banded", [sample])
    result["ok"] = result["comparison"]["identical"]
    return result


def full(top):
    out = top / "full"
    settings, _, _, source = plan_settings(out, "is", JOBS["full"][0])
    _, usage = timed(lambda: r2_run.snakemake(settings, "is", f"is_{FULL}", [out / f"IS/{FULL}/{FULL}_IS.tsv"]))
    log = f"benchmark/compute_IS/{FULL}__{r2_run.CHROM}_compute_IS.tsv"
    old, new = benchmark_row(source / log), benchmark_row(out / log)
    speedup = float(old["s"]) / float(new["s"])
    comparison = compare_is(source, out, [FULL])
    return {"ok": comparison["identical"] and speedup >= 50 and usage["largest_process_mb"] <= 5000,
            "workflow": usage, "rule_seconds": {"r2": old["s"], "banded": new["s"]}, "speedup": round(speedup, 1),
            "rule_max_rss_mb": {"r2": old["max_rss"], "banded": new["max_rss"]}, "comparison": comparison}


def pair(top):
    out = top / "pair"
    settings, pairs, _, source = plan_settings(out, "pair", JOBS["pair"][0])
    entry = next(p for p in pairs if p["pair_id"] == PAIR)
    targets = [r2_run.pair_file(out, scale, entry) for scale in r2_run.SCALES]
    _, usage = timed(lambda: r2_run.snakemake(settings, "pair", f"pair_{PAIR}", targets))
    folders = [f"{kind}/{entry[key]}" for kind in ("expected", "oe") for key in ("sample_a", "sample_b")]
    for scale in r2_run.SCALES:
        folders += [f"window_scales/r4000/{scale}/windows/{entry[key]}" for key in ("sample_a", "sample_b")]
        folders.append(f"window_scales/r4000/{scale}/window_compare/{PAIR}")
    files, differences = compare_folders(source, out, folders)
    return {"ok": files > 0 and not differences, "workflow": usage, "files_compared": files,
            "files_different": len(differences), "differences": dict(list(differences.items())[:60]),
            "r2_median_of_12_cores": {"wall_s": 1170, "peak_mib": 15399}}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["prepare", "submit", "collect", *JOBS])
    parser.add_argument("names", nargs="*", help="for submit: jobs, all by default")
    parser.add_argument("--top", type=Path, required=True, help="output folder of round 1")
    args = parser.parse_args()
    top = args.top.absolute()
    if args.command == "prepare":
        return prepare(top)
    if args.command == "submit":
        return submit(top, args.names or list(JOBS))
    if args.command == "collect":
        return collect(top)
    if socket.gethostname().startswith("cli"):
        raise RuntimeError("this is a login node; use submit")
    top, start = top / "stage_a", time.monotonic()
    try:
        if args.command.startswith("crop_"):
            result = crop(top, args.command.removeprefix("crop_"))
        else:
            result = {"tests": run_tests, "plan": plan, "full": full, "pair": pair}[args.command](top)
    except Exception as error:
        result = {"ok": False, "error": f"{type(error).__name__}: {error}"[-3000:]}
    result = {"job": args.command, "host": socket.gethostname(), **result,
              "job_wall_s": round(time.monotonic() - start, 1)}
    (top / "summary" / f"{args.command}.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps(result, indent=1))
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
