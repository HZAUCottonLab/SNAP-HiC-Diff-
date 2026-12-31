#!/usr/bin/env python3
"""HC04_A01 calibration at a common genome-wide depth of 300M cis contacts.

  inventory     print the input table (config/hc04_a01_d300m.inputs.tsv); reads file metadata only
  prepare       create the output folder: a clone of this commit and one work folder per job
  thin SAMPLE   stage A: thin and balance HC04_A01 of one replicate
  audit         stage A: require all 64 replicates converged; write the depth and convergence tables
  pair PAIR     stage B: expected, O/E, gap QC, windows and window metrics of one replicate pair
  is SAMPLE     stage B: the ten CWorld insulation distances of one replicate
  final         stage C: pool, leave-one-accession-out KNN, Meltron, candidate union and summary
  prepare-probe create the small folder of a probe: the clone, but no work folders
  probe         try every program and import of all stages on this node; reads no matrix

It ends at candidate_union.tsv; call_is_change_loci.py and locus_fdr.py never run. This program
never submits jobs. config/dsub_submit_hc04_a01.sh does, and it has a --dry-run mode.
"""
import argparse
from collections import Counter
import csv
import json
import os
from pathlib import Path
import re
import shutil
import socket
import subprocess
import sys

import h5py
import pandas as pd
import yaml

from benchmark.cis_depth import cis_contacts
from code_provenance import VARIABLE
from knn_background import merged_samples, read_sample_units, units_for
from thin_cool import balance_audit, depth_table, thin_probability

ROOT = Path(__file__).resolve().parents[1]
PLAN = ROOT / "config/hc04_a01_d300m.yaml"
CHROM = "HC04_A01"
RUN_NAME = "hc04_a01_d300m_upstream_cal_r2"    # the first run stopped in stage A; its folder stays as it is
SCALES = ("w25", "w50", "w75", "w100", "w125")
PROVENANCE = "code_provenance.json"
UNITS = ROOT / "config/benchmark_sample_units.tsv"


def records(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_plan():
    settings = yaml.safe_load(PLAN.read_text())
    if (settings["chrom"] != CHROM or settings["target_cis"] != 300_000_000
            or Path(settings["outdir"]).name != RUN_NAME):
        raise ValueError("wrong pilot chromosome, depth or output directory")
    pairs = records(ROOT / settings["pairs"])
    units, merged = read_sample_units(UNITS), merged_samples(UNITS)
    for p in pairs:
        samples = (p["sample_a"], p["sample_b"])
        unit, = units_for(units, samples)
        if merged.intersection(samples) or samples != (unit + "_rep1", unit + "_rep2"):
            raise ValueError(f"expected two single replicates of {unit}")
        p["unit"] = unit
    if (Counter(p["role"] for p in pairs) != {"tuning": 6, "calibration": 26}
            or len({p["unit"] for p in pairs}) != 32 or len({p["pair_id"] for p in pairs}) != 32):
        raise ValueError("need 32 distinct cotton pairs and units, 6 tuning and 26 calibration")
    return settings, pairs


def chrom_metadata(path, chrom, balanced=False):
    """Read only single-chromosome 4 kb Cooler metadata. Never open a genome-wide mcool."""
    if Path(path).suffix != ".cool":
        raise ValueError(f"expected a per-chromosome cooler: {path}")
    with h5py.File(path, "r") as handle:
        attrs = handle.attrs
        if (list(handle["chroms/name"].asstr()[:]) != [chrom] or attrs["bin-size"] != 4000
                or attrs["storage-mode"] != "symmetric-upper" or handle["pixels/count"].dtype.kind not in "iu"):
            raise ValueError(f"wrong chromosome, resolution, storage or counts: {path}")
        cis, length = int(attrs["cis"]), int(handle["chroms/length"][0])
        if cis <= 0 or cis != attrs["sum"] or attrs["nbins"] != (length + 3999) // 4000:
            raise ValueError(f"inconsistent single-chromosome counts or bins: {path}")
        if balanced:
            w = handle.get("bins/weight")
            if w is None or w.shape != (attrs["nbins"],) or not bool(w.attrs.get("converged", False)):
                raise ValueError(f"missing or unconverged baseline weights: {path}")
        return cis, length


def paths(settings, sample):
    folder = Path(settings["source"])
    return (folder / "raw" / sample / f"{sample}__{CHROM}.raw.cool",
            folder / "balanced" / sample / f"{sample}__{CHROM}_iced.cool")


def inventory_row(settings, pair, sample):
    chroms = yaml.safe_load((ROOT / "config/chroms.yaml").read_text())["chroms"]
    if set(chroms) != {f"HC04_{g}{n:02d}" for g in "AD" for n in range(1, 14)} or len(chroms) != 26:
        raise ValueError("expected exactly the 26 cotton chromosomes")
    raw, balanced = paths(settings, sample)
    counts = {c: chrom_metadata(raw.with_name(f"{sample}__{c}.raw.cool"), c) for c in chroms}
    if counts[CHROM][1] != settings["chrom_bp"] or chrom_metadata(balanced, CHROM, True) != counts[CHROM]:
        raise ValueError(f"baseline does not match raw chromosome: {sample}")
    genome = sum(cis for cis, _ in counts.values())
    return dict(sample_id=sample, pair_id=pair["pair_id"], role=pair["role"], n_chroms="26", D_genome=str(genome),
                p=str(thin_probability(genome, settings["target_cis"])), cis_A01=str(counts[CHROM][0]),
                raw=str(raw), balanced_before=str(balanced), before_converged="True")


def inventory(settings, pairs):
    rows = [inventory_row(settings, p, p[key]) for p in pairs for key in ("sample_a", "sample_b")]
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


def read_inventory(settings, pairs):
    rows = records(ROOT / settings["inventory"])
    samples = {p[key]: p for p in pairs for key in ("sample_a", "sample_b")}
    if len(rows) != len(samples) or {r["sample_id"] for r in rows} != samples.keys():
        raise ValueError("inventory samples disagree with the registered pairs")
    for r in rows:
        sample = r["sample_id"]
        pair = samples[sample]
        if (pair["pair_id"] != r["pair_id"] or pair["role"] != r["role"] or r["n_chroms"] != "26"
                or tuple(map(str, paths(settings, sample))) != (r["raw"], r["balanced_before"])
                or r["before_converged"] != "True"
                or thin_probability(int(r["D_genome"]), settings["target_cis"]) != float(r["p"])):
            raise ValueError(f"invalid inventory for {sample}")
    return {r["sample_id"]: r for r in rows}


# ── configuration of the shared workflow ─────────────────────────────────────

def pool_file(out, scale):
    return Path(out) / "background" / scale / "HiC_window_background.tsv"


def pair_file(out, scale, pair, kind="window_pair_metrics", step="window_compare"):
    return Path(out) / "window_scales/r4000" / scale / step / pair["pair_id"] / f"{pair['pair_id']}_{kind}.tsv"


def union_file(out, pair):
    return Path(out) / "multiscale/r4000" / pair["pair_id"] / "candidate_union.tsv"


R2_PAIR_CORES = 12


def workflow_config(settings, out, stage):
    """config/config.yaml with this run's chromosomes, folders and threads; no statistical setting changes.

    Other genomes set ``chroms``, ``assembly``, ``sample_units`` and ``backend`` in the settings
    (scripts/multispecies_background.py). Without them everything is as in the cotton runs.
    """
    config = yaml.safe_load((ROOT / "config/config.yaml").read_text())
    threads = 4 if stage == "final" else settings["cpu"][stage]
    # With depth matching on, a rebuild of the thinned files would stop at DEPTH_BELOW_TARGET,
    # because one chromosome is below the target. It can never bring unthinned matrices back.
    config.update(chroms=settings.get("chroms", [CHROM]), outdir=str(out), tmpdir=str(Path(out) / "tmp"),
                  depth_matching=dict(enabled=True, target_cis_contacts=settings["target_cis"], seed=settings["seed"]))
    config["hictk"]["threads"] = config["parallel"]["threads_per_job"] = threads
    for step in ("gaussian_metrics", "tw"):
        config["window_compare"][step]["n_jobs"] = threads
    if stage == "pair" and threads < R2_PAIR_CORES:
        # The tested combination, see docs/perf-accel/pair_controls.md: without the limit every joblib worker starts
        # BLAS threads of its own; cooltools keeps the number of processes it had in run r2.
        config["parallel"]["single_thread_blas"] = True
        config["hictk"]["threads"] = R2_PAIR_CORES
    if settings.get("backend") == "fast":       # docs/perf-accel/usage.md
        config["gap_qc"], config["sliding_window"] = {"backend": "fast"}, {"backend": "fast"}
        config["meltron"]["cworld_is"]["backend"] = "banded"
    for section in ("tad", "is_boundary_annotation", "locus_heatmap", "knn_significant_heatmap"):
        config[section]["enabled"] = False
    knn = config["knn_empirical_pvalue"]
    knn.update(depth_table=str(Path(out) / "depth_table.tsv"), target_cis=settings["target_cis"],
               analysis_role="exploratory", calibration_diagnostics=True, n_jobs=threads)
    for preset in knn["background_presets"]:
        preset["file"] = str(pool_file(out, f"w{preset['window_bins']}"))
    return config


def make_run_folder(settings, rows, out, name, stage, pairs):
    """Work folder of one job, so that the jobs share outputs but no Snakemake state."""
    run = Path(out) / "runs" / name
    for folder in ("config", "data"):
        (run / folder).mkdir(parents=True)
    code = Path(out) / "code"
    shutil.copyfile(code / "Snakefile", run / "Snakefile")
    for link in ("scripts", "rules", "env"):
        (run / link).symlink_to(code / link)
    (run / "config/benchmark_sample_units.tsv").symlink_to(
        settings.get("sample_units", code / "config/benchmark_sample_units.tsv"))
    (run / "config/config.yaml").write_text(yaml.safe_dump(workflow_config(settings, out, stage), sort_keys=False))
    (run / "config/chroms.yaml").write_text(yaml.safe_dump({"chroms": settings.get("chroms", [CHROM])}))
    manifest = pd.DataFrame([dict(sample_id=s, cool_uri=rows[s]["raw"], assembly=settings.get("assembly", "HC04"))
                             for p in pairs for s in (p["sample_a"], p["sample_b"])])
    for table in ("manifest.tsv", "manifest_mcool.tsv"):
        manifest.to_csv(run / "data" / table, sep="\t", index=False)
    (run / "data/window_compare_pairs.yaml").write_text(yaml.safe_dump({"comparisons": [
        dict(name=p["pair_id"], sample_a=p["sample_a"], sample_b=p["sample_b"]) for p in pairs]}))


def make_run_folders(settings, pairs, rows, out):
    # The inputs are already split by chromosome, so the mcool conversion counts as done.
    marks = Path(out) / "logs/convert_to_mcool"
    marks.mkdir(parents=True)
    (marks / "detect_manifest.tsv").write_text("sample_id\taction\n" + "".join(f"{s}\tSKIP\n" for s in rows))
    for sample in rows:
        (marks / f"{sample}.converted").touch()
    for pair in pairs:
        make_run_folder(settings, rows, out, f"pair_{pair['pair_id']}", "pair", [pair])
    # A replicate can belong to several pairs of another species, but it is computed once.
    for sample, pair in {pair[key]: pair for pair in pairs for key in ("sample_a", "sample_b")}.items():
        make_run_folder(settings, rows, out, f"is_{sample}", "is", [pair])
    make_run_folder(settings, rows, out, "final", "final", pairs)
    # One time stamp for all of them: Snakemake rebuilds whatever is older than its input.
    prepared = [*marks.iterdir(), *(Path(out) / "runs").glob("*/data/*")]
    stamp = max(path.stat().st_mtime for path in prepared)
    for path in prepared:
        os.utime(path, (stamp, stamp))


def git(*command):
    return subprocess.run(["git", "-C", str(ROOT), *command], check=True, capture_output=True, text=True).stdout.strip()


def prepare(settings, pairs, rows, probe=False):
    out = Path(settings["outdir"])
    if os.path.lexists(out):
        raise FileExistsError(f"output folder already exists: {out}")
    if git("status", "--porcelain"):
        raise ValueError("commit every change first; the jobs run a clone of HEAD")
    if not probe and shutil.disk_usage(out.parent).free < settings["min_free_gb"] * 1e9:
        raise ValueError(f"less than {settings['min_free_gb']} GB free")
    (out / "logs/dsub").mkdir(parents=True)
    (out / "tmp").mkdir()
    subprocess.run(["git", "clone", "-q", "--depth", "1", f"file://{ROOT}", str(out / "code")], check=True)
    head = git("rev-parse", "HEAD")
    if subprocess.run(["git", "-C", str(out / "code"), "rev-parse", "HEAD"], check=True, capture_output=True,
                      text=True).stdout.strip() != head:
        raise RuntimeError("the clone is not at HEAD")
    # The compute nodes have no git. The tree was clean, and the jobs run this clone of it.
    (out / PROVENANCE).write_text(json.dumps({"commit": head, "uncommitted_changes": False}) + "\n")
    if not probe:
        make_run_folders(settings, pairs, rows, out)
    # Only Rscript comes from the Meltron environment; Python stays the one that runs the workflow.
    (out / "bin").mkdir()
    (out / "bin/Rscript").write_text(f'#!/bin/sh\nexec {settings["meltron"]}/bin/Rscript "$@"\n')
    (out / "bin/Rscript").chmod(0o755)
    print(f"[INFO] prepared {out} at commit {head}")


# ── stages ───────────────────────────────────────────────────────────────────

KEPT = ("HOME", "USER", "LOGNAME", "CCS_JOB_ID")    # all that a stage takes over from the submitting shell


def environment(settings, stage):
    """The whole environment of the subprocesses of a stage.

    Bash reads ~/.bashrc, which puts the conda base in front of PATH, also for ``bash -c`` if SSH_CLIENT is set or
    stdin is a socket, and SHLVL is not above 0; and it reads BASH_ENV and exported functions. So only KEPT is taken
    over, and SHLVL is set.
    """
    out = Path(settings["outdir"])
    first = {"is": f"{settings['cworld']}/bin", "final": out / "bin"}.get(stage)
    path = [first, f"{settings['snaphic']}/bin", "/usr/bin", "/bin"]
    keep = {key: os.environ[key] for key in KEPT if key in os.environ}
    return {**keep, "SHLVL": "1", "LANG": "en_US.UTF-8",
            "PATH": os.pathsep.join(str(p) for p in path if p), "TMPDIR": str(out / "tmp"),
            VARIABLE: str(out / PROVENANCE),
            "XDG_CACHE_HOME": str(out / "tmp/cache"), "MPLCONFIGDIR": str(out / "tmp/mpl"),
            "PYTHONDONTWRITEBYTECODE": "1",
            **dict.fromkeys(("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"), "1"),
            "OMP_MAX_ACTIVE_LEVELS": "1", "NUMEXPR_MAX_THREADS": "256"}


def check_shell(settings, stage):
    """Stop unless a shell opened by Snakemake's own function finds the programs and R packages of this stage."""
    env = environment(settings, stage)
    wanted = {name: shutil.which(name, path=env["PATH"]) for name in ("python", "Rscript")}
    if stage == "final":
        wanted["Rscript"] = str(Path(settings["outdir"]) / "bin/Rscript")
    wanted = {name: path for name, path in wanted.items() if path}
    commands = [f"echo {name}=$(command -v {name})" for name in wanted]
    if stage == "final":
        packages = re.findall(r"require\((\w+)\)", (ROOT / "scripts/vendor/meltron/Meltron.R").read_text())
        commands.append("Rscript -e '" + "; ".join(f"library({name})" for name in packages) + "'")
    opened = "import sys; from snakemake.shell import shell; shell(sys.argv[1])"
    done = subprocess.run([f"{settings['snaphic']}/bin/python", "-I", "-c", opened, "; ".join(commands)], env=env,
                          capture_output=True, text=True)
    found = dict(re.findall(r"^(python|Rscript)=(.*)$", done.stdout, re.M))
    if done.returncode or found != wanted:
        raise RuntimeError(f"a shell of Snakemake does not have the programs of stage {stage}: expected {wanted}, "
                           f"found {found}; exit code {done.returncode}\n{done.stderr[-2000:]}")
    print(f"[INFO] shells of stage {stage} use {found}", flush=True)


def thin_command(settings, row):
    return [sys.executable, str(ROOT / "scripts/thin_cool.py"), "thin", "--sample-id", row["sample_id"],
            "--input", row["raw"], "--balanced-before", row["balanced_before"], "--expected-chroms", CHROM,
            "--sample-units", str(UNITS), "--target-cis", str(settings["target_cis"]), "--genome-cis", row["D_genome"],
            "--seed", str(settings["seed"]), "--threads", str(settings["cpu"]["thin"]), "--out-dir", settings["outdir"]]


def thin(settings, pair, row):
    """Count the whole genome again from its pixels, then thin and balance HC04_A01."""
    sample = row["sample_id"]
    if inventory_row(settings, pair, sample) != row:
        raise ValueError(f"inputs of {sample} changed since the inventory was made")
    chroms = yaml.safe_load((ROOT / "config/chroms.yaml").read_text())["chroms"]
    genome = sum(cis_contacts(Path(row["raw"]).with_name(f"{sample}__{c}.raw.cool"), [c]) for c in chroms)
    if genome != int(row["D_genome"]):
        raise ValueError(f"{sample}: the pixels hold {genome} cis contacts, not {row['D_genome']}")
    out = Path(settings["outdir"])
    if not (out / f"depth/{sample}.depth.json").exists():
        subprocess.run(thin_command(settings, row), check=True, env=environment(settings, "thin"))
    done = out / f"logs/extract_balance/{sample}.done"
    done.parent.mkdir(parents=True, exist_ok=True)
    done.touch()


def write_table(frame, path):
    """Replace the file only when its content changes, so that a repeated stage rebuilds nothing."""
    path, text = Path(path), frame.to_csv(sep="\t", index=False)
    if path.exists() and path.read_text() == text:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp")
    temporary.write_text(text)
    os.replace(temporary, path)


def audit_row(settings, row):
    out, sample = Path(settings["outdir"]), row["sample_id"]
    record = json.loads((out / f"depth/{sample}.depth.json").read_text())
    wanted = dict(sample_id=sample, seed=settings["seed"], genome_target_cis=settings["target_cis"], is_merged=False,
                  genome_cis_before=int(row["D_genome"]), probability=float(row["p"]), cis_before=int(row["cis_A01"]),
                  **json.loads((out / PROVENANCE).read_text()))
    wrong = [key for key, value in wanted.items() if record.get(key) != value]
    if wrong or list(record["by_chrom"]) != [CHROM]:
        raise ValueError(f"{sample}: depth record disagrees with the plan: {', '.join(wrong) or 'chromosomes'}")
    entry = record["by_chrom"][CHROM]
    # Read the weights again rather than trusting the record.
    now = balance_audit(row["balanced_before"], out / f"balanced/{sample}/{sample}__{CHROM}_iced.cool", CHROM)
    if any(now[key] != entry[key] for key in ("converged", "nan_weight_frac_increase")):
        raise ValueError(f"{sample}: balanced file disagrees with its depth record")
    return dict(sample_id=sample, pair_id=row["pair_id"], role=row["role"], D_genome=row["D_genome"], p=row["p"],
                cis_before=record["cis_before"], cis_after=record["cis_contacts"],
                relative_error=record["relative_error"],
                converged=now["converged"], nan_weight_frac_before=now["nan_weight_frac_before"],
                nan_weight_frac_after=now["nan_weight_frac_after"],
                nan_weight_frac_increase=now["nan_weight_frac_increase"], nan_weight_status=now["nan_weight_status"])


def audit(settings, rows):
    out = Path(settings["outdir"])
    table = pd.DataFrame([audit_row(settings, row) for row in rows.values()])
    write_table(table, out / "summary/A_ice_convergence.tsv")
    if not table["converged"].eq(True).all() or table["nan_weight_frac_increase"].isna().any():
        raise ValueError(f"{int(table['converged'].eq(True).sum())} of {len(table)} replicates converged, "
                         f"{int(table['nan_weight_frac_increase'].isna().sum())} lack weights from before thinning")
    write_table(depth_table([out / f"depth/{sample}.depth.json" for sample in rows]), out / "depth_table.tsv")
    print(f"[INFO] {len(table)}/{len(table)} converged; largest nan_weight_frac_increase "
          f"{table['nan_weight_frac_increase'].max():.4f}")


def planned_rules(settings, stage, name, targets):
    """The Snakemake call of one job and the rules it would run; raises if one of them is out of bounds."""
    run = Path(settings["outdir"]) / "runs" / name
    command = [f"{settings['snaphic']}/bin/snakemake", "-s", "Snakefile", "--configfile", "config/config.yaml",
               "--cores", str(settings["cpu"][stage]), "--rerun-triggers", "mtime",
               "--rerun-incomplete", "--nolock", "--scheduler", "greedy", "-p"]
    env = environment(settings, stage)
    plan = subprocess.run([*command, "-n", "--", *map(str, targets)], cwd=run, env=env, capture_output=True, text=True)
    if plan.returncode:
        raise RuntimeError(f"snakemake cannot plan {name}: {(plan.stdout + plan.stderr)[-3000:]}")
    rules = set(re.findall(r"^(?:local)?(?:rule|checkpoint) (\w+):", plan.stdout + plan.stderr, re.M))
    forbidden = rules & {"extract_and_balance_sample", "generate_mcool_manifest", "detect_cool_samples",
                         "call_is_change_loci", "plot_is_change_loci"}
    if forbidden:
        raise RuntimeError(f"{name} would run {', '.join(sorted(forbidden))}")
    return command, run, env, rules


def snakemake(settings, stage, name, targets, allowed=()):
    """Build the targets; with ``allowed``, Snakemake itself runs no rule besides those."""
    check_shell(settings, stage)
    command, run, env, _ = planned_rules(settings, stage, name, targets)
    limit = ["--allowed-rules", *sorted(allowed)] if allowed else []
    subprocess.run([*command, *limit, "--", *map(str, targets)], cwd=run, env=env, check=True)


def read_pair(path, pair):
    frame = pd.read_csv(path, sep="\t")
    wanted = dict(chrom=CHROM, comparison=pair["pair_id"], sample_a=pair["sample_a"], sample_b=pair["sample_b"])
    if frame.empty or any(not frame[column].eq(value).all() for column, value in wanted.items()):
        raise ValueError(f"empty table, or rows of another pair or chromosome: {path}")
    return frame


def write_pools(settings, pairs):
    out = Path(settings["outdir"])
    for scale in SCALES:
        write_table(pd.concat([read_pair(pair_file(out, scale, p), p) for p in pairs], ignore_index=True),
                    pool_file(out, scale))


def final(settings, pairs, rows, allowed=()):
    out = Path(settings["outdir"])
    write_pools(settings, pairs)
    snakemake(settings, "final", "final", [union_file(out, pair) for pair in pairs], allowed)
    from summarize_hc04_a01 import summarize
    summarize(settings, pairs)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["inventory", "prepare", "thin", "audit", "pair", "is", "final",
                                            "prepare-probe", "probe"])
    parser.add_argument("name", nargs="?", help="sample for thin and is, pair_id for pair")
    parser.add_argument("--output-dir", help=f"instead of the planned one; its name must start with {RUN_NAME}")
    args = parser.parse_args(argv)
    settings, pairs = load_plan()
    if args.output_dir:
        if not Path(args.output_dir).name.startswith(RUN_NAME):
            parser.error(f"the name of --output-dir must start with {RUN_NAME}")
        settings["outdir"] = str(Path(args.output_dir).absolute())
    if args.command == "inventory":
        return inventory(settings, pairs)
    rows, out = read_inventory(settings, pairs), Path(settings["outdir"])
    if args.command.startswith("prepare"):
        return prepare(settings, pairs, rows, probe=args.command == "prepare-probe")
    if args.command == "probe":
        from hc04_a01_probe import probe
        row = next(iter(rows.values()))
        return probe(settings, environment, lambda: chrom_metadata(row["raw"], CHROM))
    if socket.gethostname().startswith("cli"):
        raise RuntimeError("this is a login node; submit the stage with config/dsub_submit_hc04_a01.sh")
    if args.command == "audit":
        return audit(settings, rows)
    if args.command == "final":
        return final(settings, pairs, rows)
    names = {p["pair_id"]: p for p in pairs} if args.command == "pair" else {
        p[key]: p for p in pairs for key in ("sample_a", "sample_b")}
    if args.name not in names:
        parser.error(f"{args.command} needs one of the registered names, got {args.name}")
    pair = names[args.name]
    if args.command == "thin":
        return thin(settings, pair, rows[args.name])
    if args.command == "pair":
        return snakemake(settings, "pair", f"pair_{args.name}", [pair_file(out, s, pair) for s in SCALES])
    return snakemake(settings, "is", f"is_{args.name}", [out / f"IS/{args.name}/{args.name}_IS.tsv"])


if __name__ == "__main__":
    main()
