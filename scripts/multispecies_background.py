#!/usr/bin/env python3
"""Window background from replicate pairs of several species, scored with the cotton pipeline.

  check RUN          read the manifest and print the plan; reads no matrix
  jobs RUN           the samples and pairs that need a job, for the submission script
  prepare RUN        login node: new output folder with a clone of HEAD
  sample RUN NAME    import one replicate at 4 kb, thin it to the common density, balance, insulation score, windows
  pair RUN NAME      the window metrics of one replicate pair at the five scales
  final RUN          shared pool, leave-one-unit-out KNN, Meltron and candidate union of every pair
  report RUN         locus-level output with both null sets, and the result tables
  prepare_md5 RUN    login node: new folder OUT_md5 for the next command
  md5 RUN            compare the MD5 of all pairs files of a run with the download manifests

A dataset is a row of the manifest (config/multispecies_pairs.tsv); docs/multispecies_background.md explains the
columns, the balance rule and the read-outs. Every assembly has its own folder below OUT/groups, because one workflow
run has one list of chromosomes and one backend. The pool is shared. Cotton comes from a finished run, which is only
read. This program never submits jobs; config/dsub_submit_multispecies_background.sh does.
"""
import argparse
import contextlib
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import shutil
import socket
import subprocess
import sys
import tempfile

import cooler
from cooler.fileops import is_cooler, list_coolers
from joblib import Parallel, delayed
import numpy as np
import pandas as pd
import yaml

import hc04_a01 as pilot
import hc04_a01_rerun as rerun
from benchmark.cis_depth import cis_contacts
from compute_knn_empirical_pvalue import (
    BACKGROUND_COLUMNS, _knn_query_chunk, atomic_json, derive_scores, finite_covariates, scaled_features)
from knn_background import MIN_WINDOWS, SAMPLE_UNIT_COLUMNS, dynamic_k, exclude_units, read_sample_units
from locus_fdr import BIN, dense_delta_bs, floor_q, load_pair, read_chrom_sizes, single_fold_locus_fdr
from summarize_hc04_a01 import union_stats
from thin_cool import depth_table, run_balance, thin_pixels, thin_probability

ROOT = Path(__file__).resolve().parents[1]
PLAN = ROOT / "config/multispecies_background.yaml"
BINSIZE = 4000
COLUMNS = ["pair_id", "species", "assembly", "chrom_sizes", "chroms", "enzyme", "independence_group",
           "sample_a", "input_a", "format_a", "sample_b", "input_b", "format_b"]
COOLER_FORMATS, TEXT_FORMATS = ("cool", "mcool"), {"pairs": "4dn", "validpairs": "validpairs"}
# The rule of the cotton contacts: both ends MAPQ >= 10, and one pair per position. Public text files may lack either.
MIN_MAPQ = 10
# Reads a pairs file and writes the pairs to keep. The mapping quality is found by the names in the header of a 4DN file
# and in columns 11 and 12 of HiC-Pro. Like HiC-Pro, it takes pairs with the same two positions as duplicates, whatever
# their strands; 4DN files had theirs removed by pairtools. HiC-Pro sorts by both ends and compares neighbours. Here only
# the first end has to be sorted: all second ends seen at the current first end are kept in memory.
# Of several files, the header of the first one is passed on.
TEXT_FILTER = r"""
BEGIN { FS = OFS = "\t"; if (form == "validpairs") { q1 = 11; q2 = 12 } }
/^#/ {
    if ($0 ~ /^#columns:/) { n = split($0, name, /[ \t]+/); for (i = 2; i <= n; i++) { if (name[i] == "mapq1") q1 = i - 1
                                                                                  if (name[i] == "mapq2") q2 = i - 1 } }
    if (first) print
    next
}
!q1 || !q2 || $q1 !~ /^[0-9]+$/ || $q2 !~ /^[0-9]+$/ { bad = "no mapping quality in line " NR; exit }
{ seen++ }
form == "validpairs" {
    if ($2 != c1) { if ($2 in done) { bad = "not sorted at line " NR; exit } done[$2]; c1 = $2 }
    else if ($3 + 0 < p1) { bad = "not sorted at line " NR; exit }
    p1 = $3 + 0
}
$q1 < min || $q2 < min { low++; next }
form == "validpairs" {
    if ($2 != k1 || $3 != k2) { delete seconds; k1 = $2; k2 = $3 }
    if (($5, $6) in seconds) { twice++; next }
    seconds[$5, $6]
}
{ print }
END {
    if (bad) { print file ": " bad > "/dev/stderr"; exit 3 }
    printf "{\"min_mapq\": %d, \"pairs_read\": %.0f, \"below_min_mapq\": %.0f, \"duplicates\": %.0f}\n",
        min, seen, low, twice > report
}
"""
# Runs gzip and the filter on one file after the other, into one hictk. The first failure ends the stream and, through
# pipefail, the import. gzip -cdf also passes a file on that is not compressed.
TEXT_IMPORT = r"""
set -o pipefail
form=$1 min=$2 work=$3 filter=$4 count=$5
shift 5
for ((i = 1; i <= count; i++)); do
    gzip -cdf -- "${!i}" | LC_ALL=C awk -v form="$form" -v min="$min" -v first=$((i == 1)) -v file="${!i}" \
        -v report="$work/text_filter.$i.json" "$filter" || exit
done 2> "$work/text_filter.err" | "${@:count+1}"
"""
FINISHED = "finished"                       # a replicate of the finished cotton run, linked and not computed again
FORMATS = (*COOLER_FORMATS, "hic", *TEXT_FORMATS, FINISHED)


# ── manifest ─────────────────────────────────────────────────────────────────

def read_manifest(path, assemblies=None):
    """Rows of the manifest, with the exclusion unit of each pair; raises if two rows contradict each other."""
    rows = pilot.records(path)
    if not rows or list(rows[0]) != COLUMNS or not all(all(row.values()) for row in rows):
        raise ValueError(f"{path}: need rows with {', '.join(COLUMNS)}, none of them empty")
    rows = [row for row in rows if assemblies is None or row["assembly"] in assemblies]
    if not rows or len({row["pair_id"] for row in rows}) != len(rows):
        raise ValueError(f"{path}: no rows, or a pair_id occurs twice")
    samples, genomes = {}, {}
    for row in rows:
        if row["sample_a"] == row["sample_b"]:
            raise ValueError(f"{row['pair_id']}: a pair needs two replicates")
        for side in "ab":
            if row[f"format_{side}"] not in FORMATS:
                raise ValueError(f"{row['pair_id']}: unknown format {row[f'format_{side}']}; use {', '.join(FORMATS)}")
            source = (row["assembly"], row[f"input_{side}"], row[f"format_{side}"], row["enzyme"])
            if samples.setdefault(row[f"sample_{side}"], source) != source:
                raise ValueError(f"{row[f'sample_{side}']}: two rows describe this replicate differently")
        # Replicates of one assembly share a workflow run, so its chromosomes and sizes are the same in every row.
        genome = (row["species"], row["chrom_sizes"], row["chroms"], FINISHED in (row["format_a"], row["format_b"]))
        if genomes.setdefault(row["assembly"], genome) != genome:
            raise ValueError(f"{row['pair_id']}: species, chrom_sizes, chroms and use of a finished run must be the "
                             f"same in all rows of assembly {row['assembly']}")
        if {row["format_a"], row["format_b"]} != {FINISHED} and genome[3]:
            raise ValueError(f"{row['pair_id']}: only one of the replicates comes from a finished run")
    files = []
    for sample, (_, path, form, _) in samples.items():
        if "," in path and form not in TEXT_FORMATS:
            raise ValueError(f"{sample}: only {' and '.join(TEXT_FORMATS)} take several files")
        files += [] if form == FINISHED else path.split(",")
    if len(set(files)) != len(files):
        raise ValueError("an input file occurs twice")
    units = exclusion_units(rows)
    return [{**row, "unit": units[row["sample_a"]]} for row in rows]


def exclusion_units(rows, known=None):
    """{sample: unit}: samples connected through a pair, an independence group or the project's unit table are one unit.

    A pair is therefore never scored against a pair that shares a replicate or the material with it.
    """
    known = read_sample_units(pilot.UNITS) if known is None else known
    parent = {}

    def find(node):
        parent.setdefault(node, node)
        while parent[node] != node:
            node = parent[node]
        return node
    for row in rows:
        group = find(("group", row["independence_group"]))
        for sample in (row["sample_a"], row["sample_b"]):
            parent[find(("sample", sample))] = group = find(group)
            if sample in known:
                parent[find(("known", known[sample]))] = group = find(group)
    names = {}
    for row in rows:
        names.setdefault(find(("sample", row["sample_a"])), set()).add(row["independence_group"])
    return {s: "+".join(sorted(names[find(("sample", s))])) for row in rows for s in (row["sample_a"], row["sample_b"])}


def workflow_name(chrom):
    """Chromosome name in our own files. Later steps read a bare number from a table as an integer and lose it."""
    return f"chr{chrom}" if chrom.isdigit() else chrom


class Group:
    """The pairs of one assembly and the settings of their workflow run."""

    def __init__(self, run, assembly, rows):
        first = rows[0]
        self.assembly, self.species, self.pairs = assembly, first["species"], rows
        self.finished = first["format_a"] == FINISHED
        # Exactly the chromosomes that count as genome, with the names of the input files.
        self.source_sizes = read_chrom_sizes(ROOT / first["chrom_sizes"])
        self.source_names = {workflow_name(chrom): chrom for chrom in self.source_sizes}
        self.sizes = {workflow_name(chrom): size for chrom, size in self.source_sizes.items()}
        self.chroms = list(self.sizes) if first["chroms"] == "all" else [
            workflow_name(chrom) for chrom in first["chroms"].split(",")]
        if (not set(self.chroms) <= set(self.sizes) or len(set(self.chroms)) != len(self.chroms)
                or len(self.sizes) != len(self.source_sizes)):
            raise ValueError(f"{assembly}: chroms must be different names of {first['chrom_sizes']}")
        self.out = Path(run["outdir"]) / "groups" / assembly
        # The same number of contacts per base pair as 300M in the whole cotton genome.
        self.target = round(run["target_cis"] * sum(self.sizes.values()) / run["target_genome_bp"])
        self.settings = {**run, "outdir": str(self.out), "target_cis": self.target, "chroms": self.chroms,
                         "assembly": assembly, "sample_units": str(Path(run["outdir"]) / "sample_units.tsv"),
                         "backend": "reference" if self.finished else run["backend"]}
        self.samples = {row[f"sample_{side}"]: dict(raw=row[f"input_{side}"], format=row[f"format_{side}"], pair=row)
                        for row in rows for side in "ab"}

    @property
    def lengths(self):
        return {chrom: self.sizes[chrom] for chrom in self.chroms}


def load(name):
    """Settings of a run of the plan and its groups, in the order of the manifest."""
    plan = yaml.safe_load(PLAN.read_text())
    run = {**pilot.load_plan()[0], **{k: v for k, v in plan.items() if k != "runs"}, **plan["runs"][name]}
    rows, left_out = read_manifest(ROOT / run["manifest"], run.get("assemblies")), set(run.get("leave_out", []))
    if not left_out <= {row["pair_id"] for row in rows}:
        raise ValueError(f"{name}: leave_out names pairs that are not in {run['manifest']}")
    return run, make_groups(run, [row for row in rows if row["pair_id"] not in left_out])


def make_groups(run, rows):
    groups = [Group(run, a, [r for r in rows if r["assembly"] == a]) for a in dict.fromkeys(r["assembly"] for r in rows)]
    finished = [group for group in groups if group.finished]
    if len(finished) > 1:
        raise ValueError("only one assembly can come from a finished run")
    for group in finished:
        settings, pairs, inventory, source, _ = rerun.load_run(run["finished_run"])
        wanted = [(p["pair_id"], p["sample_a"], p["sample_b"], p["unit"]) for p in pairs]
        if ([(p["pair_id"], p["sample_a"], p["sample_b"], p["unit"]) for p in group.pairs] != wanted
                or {s["raw"] for s in group.samples.values()} != {str(source)} or group.chroms != [pilot.CHROM]
                or group.target != settings["target_cis"] or group.lengths[pilot.CHROM] != settings["chrom_bp"]):
            raise ValueError(f"the rows of {group.assembly} are not the pairs and the genome of {run['finished_run']}")
        group.source, group.inventory, group.before = source, inventory, Path(settings["outdir"])
    return groups


def find_pair(groups, name):
    return next((group, pair) for group in groups for pair in group.pairs if pair["pair_id"] == name)


# ── folders ──────────────────────────────────────────────────────────────────

def unit_table(groups):
    """The sample units of this run, in the format of config/benchmark_sample_units.tsv."""
    known = {row["sample_id"]: row for row in pilot.records(pilot.UNITS)}
    rows = []
    for group in groups:
        for sample, entry in group.samples.items():
            pair, old = entry["pair"], known.get(sample, {})
            if old.get("bio_rep") == "merged":
                raise ValueError(f"{sample} pools several replicates")
            rows.append(dict(sample_id=sample, exclusion_unit=pair["unit"], species=group.species,
                             protocol=pair["enzyme"], bio_rep=old.get("bio_rep", "1" if sample == pair["sample_a"] else "2"),
                             library_ids=old.get("library_ids", "NA")))
    return pd.DataFrame(rows, columns=SAMPLE_UNIT_COLUMNS)


def build(run, groups):
    """Everything below an output folder that already holds code, bin, tmp and the provenance."""
    out = Path(run["outdir"])
    (out / "background").mkdir()
    pilot.write_table(unit_table(groups), out / "sample_units.tsv")
    for group in groups:
        (group.out / "tmp").mkdir(parents=True)
        for name in ("code", "bin", "background", pilot.PROVENANCE):
            (group.out / name).symlink_to(Path("../..") / name)
        if group.finished:
            files = rerun.link_upstream(group.settings, group.pairs, group.inventory, group.source)
            pilot.write_table(rerun.input_table({str(group.source / f): read for f, read in files.items()}),
                              group.out / "inputs.tsv")
            continue
        # A sample job runs two snakemake calls with other programs on PATH, hence two work folders.
        for sample, entry in group.samples.items():
            pilot.make_run_folder(group.settings, group.samples, group.out, f"windows_{sample}", "pair", [entry["pair"]])
        pilot.make_run_folders(group.settings, group.pairs, group.samples, group.out)


def wanted_sizes(run, entry):
    """{pairs file: bytes} of one replicate, from the download manifests."""
    known = {row["path"]: int(row["bytes"]) for row in pilot.records(ROOT / run["input_sizes"])}
    files = source_files(entry, [])
    for path in files:
        if path not in known:
            raise ValueError(f"{path}: add its size to {run['input_sizes']}")
    return {path: known[path] for path in files}


def check_size(run, entry):
    """Refuse a pairs file that is not complete.

    gzip reports a file that ends within a block, but not one that ends between two blocks. 4DN files consist of many.
    """
    if entry["format"] not in TEXT_FORMATS:
        return
    for path, wanted in wanted_sizes(run, entry).items():
        size = os.path.getsize(path)
        if size != wanted:
            raise ValueError(f"{path} is not complete: {size} of {wanted} bytes")


def time_limit(run, entry):
    """Seconds for the job of one replicate; for pairs files they follow the size of the complete input."""
    limit = run["sample_seconds"]
    if entry["format"] not in TEXT_FORMATS:
        return limit[entry["format"]]
    return max(limit["text_least"], math.ceil(sum(wanted_sizes(run, entry).values()) / 1e9 * limit["text_per_gb"]))


def prepare(run, groups):
    for group in groups:
        for sample, entry in group.samples.items():
            if not group.finished and not all(map(os.path.isfile, source_files(entry, group.source_sizes))):
                raise FileNotFoundError(f"{sample}: {entry['raw']}")
            check_size(run, entry)
    pilot.prepare(run, None, None, probe=True)              # clone of HEAD, provenance and Rscript only
    build(run, groups)


def md5_folder(run):
    """Apart from the folder of the run, which must not exist before the run is submitted."""
    return {**run, "outdir": f"{run['outdir']}_md5"}


def expected_md5(run):
    """{file: MD5} from the two download manifests; a file without a published MD5 is missing here."""
    found = {}
    for path in run["download_manifests"]:
        for row in pilot.records(path):
            if "expected_md5" in row:
                name, value = row["dest_path"], row["expected_md5"]
            else:                           # the older manifest has it at the end of its notes
                name, value = row["file_path"], row["notes"].rpartition("MD5 ")[2]
            if re.fullmatch("[0-9a-f]{32}", value):
                found[name] = value
    return found


def check_md5(run, groups, threads=8):
    """One line per pairs file of the run: OK, FAILED, or NO_EXPECTED_MD5 if its source publishes none."""
    expected, sizes = expected_md5(run), {}
    for group in groups:
        for entry in group.samples.values():
            if entry["format"] in TEXT_FORMATS:
                sizes.update(wanted_sizes(run, entry))

    def check(path):
        size = os.path.getsize(path) if os.path.isfile(path) else 0
        if size != sizes[path]:
            return "FAILED", f"{size} of {sizes[path]} bytes", path
        with open(path, "rb") as handle:
            value = hashlib.file_digest(handle, "md5").hexdigest()
        if path not in expected:
            return "NO_EXPECTED_MD5", value, path
        return "OK" if value == expected[path] else "FAILED", value, path
    states = []
    with ThreadPoolExecutor(threads) as pool, open(Path(run["outdir"]) / "md5.tsv", "w", buffering=1) as out:
        for line in pool.map(check, sorted(sizes, key=sizes.get, reverse=True)):    # largest first
            states.append(line[0])
            print(*line, sep="\t", file=out)
            print(*line, sep="\t", flush=True)
    print(f"[INFO] {len(states)} files: " + ", ".join(f"{states.count(s)} {s}" for s in sorted(set(states))))
    if "FAILED" in states:
        raise SystemExit(1)


# ── import at 4 kb ───────────────────────────────────────────────────────────

def source_files(entry, chroms):
    """``{chrom}`` in the path of a cool file stands for one file per chromosome; pairs files are separated by commas."""
    path = entry["raw"]
    return [path.replace("{chrom}", c) for c in chroms] if "{chrom}" in path else path.split(",")


def usable_resolution(resolutions, label):
    """The coarsest resolution that divides 4 kb. A coarser or odd one cannot give 4 kb bins without interpolation."""
    usable = [r for r in resolutions if r and BINSIZE % r == 0]
    if not usable:
        raise ValueError(f"ERROR[RESOLUTION] {label}: none of the bin sizes {sorted(filter(None, resolutions))} "
                         f"divides {BINSIZE}")
    return max(usable)


def hictk(*command):
    done = subprocess.run(["hictk", *map(str, command)], capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(f"hictk {command[0]} failed: {done.stderr.strip()[-800:]}")
    return done.stdout


def open_source(entry, sizes, work, threads):
    """{chromosome: cooler uri} of one replicate; all four formats become a cooler of a bin size that divides 4 kb."""
    path, form = entry["raw"], entry["format"]
    if form in COOLER_FORMATS:
        uris = {}
        for file in source_files(entry, sizes):
            found = {cooler.Cooler(f"{file}::{g}").binsize: f"{file}::{g}" for g in list_coolers(file)}
            uri = found[usable_resolution(found, file)]
            for chrom in cooler.Cooler(uri).chromnames:
                if chrom in uris:
                    raise ValueError(f"chromosome {chrom} occurs in two files of {path}")
                uris[chrom] = uri
    else:
        target = Path(work) / "import.cool"
        if form == "hic":
            best = usable_resolution([int(r) for r in hictk("dump", "-t", "resolutions", path).split()], path)
            hictk("convert", path, target, "--resolutions", best, "--normalization-methods", "NONE", "--tmpdir", work,
                  "--threads", 2)
        else:
            table = Path(work) / "chrom.sizes"
            table.write_text("".join(f"{chrom}\t{size}\n" for chrom, size in sizes.items()))
            load = ["hictk", "load", "-", target, "--format", TEXT_FORMATS[form], "--chrom-sizes", table, "--bin-size",
                    BINSIZE, "--drop-unknown-chroms", "--transpose-lower-triangular-pixels", "--tmpdir", work,
                    "--threads", max(2, threads)]
            files = source_files(entry, [])
            done = subprocess.run(["bash", "-c", TEXT_IMPORT, "import", form, str(MIN_MAPQ), str(work), TEXT_FILTER,
                                   str(len(files)), *files, *map(str, load)], capture_output=True, text=True)
            if done.returncode:
                # hictk takes the end of the stream for the end of the file, so its log hides what went wrong before it.
                before = (Path(work) / "text_filter.err").read_text()
                own = "\n".join(line for line in done.stderr.splitlines() if "[info]" not in line)
                raise RuntimeError(f"import of {path} failed.\ngzip and filter: {before[:2000].strip() or 'no message'}\n"
                                   f"hictk: {own[-2000:].strip() or 'no error'}")
        if not is_cooler(str(target)):
            raise RuntimeError(f"hictk made no cooler of {path}")
        uris = dict.fromkeys(cooler.Cooler(str(target)).chromnames, str(target))
    missing = [chrom for chrom in sizes if chrom not in uris]
    if missing:
        raise ValueError(f"{path} lacks chromosomes of its chrom.sizes: {', '.join(missing[:5])}")
    for chrom, size in sizes.items():
        length = int(cooler.Cooler(uris[chrom]).chromsizes[chrom])
        if length != size:
            raise ValueError(f"{path}: {chrom} has {length} bp, not {size}; is it another assembly?")
    return {chrom: uris[chrom] for chrom in sizes}


def extract(uri, chrom, path, name):
    """One chromosome as a raw 4 kb cooler of its own, in which it is called ``name``."""
    clr = cooler.Cooler(uri)
    bins = clr.bins()[["chrom", "start", "end"]].fetch(chrom).reset_index(drop=True)
    bins["chrom"] = name
    native = path if clr.binsize == BINSIZE else path.with_suffix(f".{clr.binsize}.cool")
    cooler.create_cooler(str(native), bins, thin_pixels(uri, chrom, 1, None), ordered=True, dtypes={"count": "int32"})
    if native != path:
        cooler.coarsen_cooler(str(native), str(path), BINSIZE // clr.binsize, chunksize=10_000_000)
        native.unlink()
    return str(path)


def import_sample(group, sample, threads):
    """Count the genome, extract the chromosomes of this run, balance them once as they are, thin and balance again."""
    entry, out = group.samples[sample], group.out
    if (out / f"depth/{sample}.depth.json").exists():       # written last
        return
    check_size(group.settings, entry)
    env = pilot.environment(group.settings, "thin")
    os.environ.update(PATH=env["PATH"], TMPDIR=env["TMPDIR"])
    with tempfile.TemporaryDirectory(dir=out / "tmp", prefix=f"import-{sample}-") as work:
        uris = open_source(entry, group.source_sizes, work, threads)
        counted = Parallel(n_jobs=threads)(delayed(cis_contacts)(uri, [chrom]) for chrom, uri in uris.items())
        counts = {chrom: int(count) for chrom, count in zip(uris, counted)}
        genome = sum(counts.values())
        probability = thin_probability(genome, group.target)        # refuses a replicate below the density
        print(f"[INFO] {sample}: {genome} cis contacts, target {group.target}, keep {probability:.4f}", flush=True)
        names = [(group.source_names[c], c) for c in group.chroms]
        files = [os.path.abspath(f) for f in source_files(entry, group.source_sizes)]
        filtered = [json.loads((Path(work) / f"text_filter.{i + 1}.json").read_text()) for i in range(len(files))
                    ] if entry["format"] in TEXT_FORMATS else None      # one record per file
        atomic_json(dict(sample_id=sample, format=entry["format"], text_filter=filtered,
                         source_bin_size=int(cooler.Cooler(uris[names[0][0]]).binsize),
                         files=[dict(path=f, size=os.stat(f).st_size, mtime_ns=os.stat(f).st_mtime_ns) for f in files],
                         genome_bp=sum(group.sizes.values()), genome_cis=genome, target_cis=group.target,
                         probability=probability, target_per_mb=group.target / sum(group.sizes.values()) * 1e6,
                         cis_by_chrom=counts), out / f"import/{sample}.json")
        raw = [extract(uris[old], old, Path(work) / f"{sample}__{c}.raw.cool", c) for old, c in names]
        balanced = [shutil.copyfile(path, path.replace(".raw.cool", ".before.cool")) for path in raw]
        for path in balanced:               # the weights from before thinning show whether thinning loses bins
            run_balance(path, threads, work)
        whole = ["--genome-cis", str(genome)] if set(group.chroms) != set(group.sizes) else []
        subprocess.run([sys.executable, str(ROOT / "scripts/thin_cool.py"), "thin", "--sample-id", sample,
                        "--input", *raw, "--balanced-before", *balanced, "--expected-chroms", ",".join(group.chroms),
                        "--sample-units", group.settings["sample_units"], "--target-cis", str(group.target), *whole,
                        "--seed", str(group.settings["seed"]), "--threads", str(threads), "--out-dir", str(out)],
                       check=True, env=env)


def run_sample(run, group, sample):
    import_sample(group, sample, run["cpu"]["thin"])
    done = group.out / f"logs/extract_balance/{sample}.done"
    if not done.exists():                   # made by the import instead of the workflow's own extraction rule
        done.parent.mkdir(parents=True, exist_ok=True)
        done.touch()
    pilot.snakemake(group.settings, "is", f"is_{sample}", [group.out / f"IS/{sample}/{sample}_IS.tsv"])
    pilot.snakemake(group.settings, "pair", f"windows_{sample}",
                    [group.out / f"window_scales/r4000/{scale}/logs/windows/{sample}.done" for scale in pilot.SCALES])


def run_pair(group, pair):
    pilot.snakemake(group.settings, "pair", f"pair_{pair['pair_id']}",
                    [pilot.pair_file(group.out, scale, pair) for scale in pilot.SCALES])


# ── shared pool ──────────────────────────────────────────────────────────────

def read_windows(group, scale, pair):
    path = pilot.pair_file(group.out, scale, pair)
    if group.finished:
        return pilot.read_pair(path, pair)
    frame = pd.read_csv(path, sep="\t", dtype={"chrom": str})
    wanted = dict(comparison=pair["pair_id"], sample_a=pair["sample_a"], sample_b=pair["sample_b"])
    if set(frame["chrom"]) != set(group.chroms) or any(not frame[c].eq(v).all() for c, v in wanted.items()):
        raise ValueError(f"rows of another pair, or not the chromosomes of this run: {path}")
    return frame


def complete_rows(frame):
    return frame[BACKGROUND_COLUMNS].replace([np.inf, -np.inf], np.nan).notna().all(axis=1)


def allowance(n_reference_windows, n_reference_pairs, n_species_pairs):
    """Most windows that one pair of another species may give: a typical reference pair, and no more pairs than those."""
    return int(np.median(n_reference_windows) * min(1, n_reference_pairs / n_species_pairs))


def balanced_pool(tables, reference):
    """Pool of one scale and its composition. ``tables`` holds (pair, windows) in the order of the manifest.

    The reference species enters unchanged. A pair of another species gives at most ``allowance`` complete windows,
    evenly spaced along its genome, so that neighbouring windows are not preferred.
    """
    pairs_of = pd.Series([pair["species"] for pair, _ in tables]).value_counts()
    n_reference = [int(complete_rows(frame).sum()) for pair, frame in tables if pair["species"] == reference]
    if not n_reference:
        raise ValueError(f"no pair of the reference species {reference}")
    parts, rows = [], []
    for pair, frame in tables:
        used, complete = frame, frame[complete_rows(frame)]
        if pair["species"] != reference:
            limit = allowance(n_reference, len(n_reference), pairs_of[pair["species"]])
            used = complete
            if len(used) > limit:
                used = used.iloc[np.linspace(0, len(used) - 1, limit).round().astype(int)]
        parts.append(used.assign(species=pair["species"], pair_id=pair["pair_id"],
                                 independence_group=pair["independence_group"]))
        rows.append(dict(species=pair["species"], pair_id=pair["pair_id"], windows=len(frame), complete=len(complete),
                         used=int(complete_rows(used).sum())))
    return pd.concat(parts, ignore_index=True), pd.DataFrame(rows)


def write_shared(run, groups):
    """The pool of every scale and one depth table for all samples; both the same in every group."""
    out, composition = Path(run["outdir"]), []
    for scale in pilot.SCALES:
        tables = [(pair, read_windows(group, scale, pair)) for group in groups for pair in group.pairs]
        pool, rows = balanced_pool(tables, run["reference_species"])
        pilot.write_table(pool, pilot.pool_file(out, scale))
        composition.append(rows.assign(scale=scale))
    pilot.write_table(pd.concat(composition), out / "summary/pool_composition.tsv")
    parts = [pd.read_csv(group.source / "depth_table.tsv", sep="\t", dtype=str, keep_default_na=False) if group.finished
             else depth_table([group.out / f"depth/{s}.depth.json" for s in group.samples]) for group in groups]
    for group in groups:
        pilot.write_table(pd.concat(parts) if len(parts) > 1 else parts[0], group.out / "depth_table.tsv")


def finished_guard(groups):
    """The guards of the rerun around everything that touches links to the finished run."""
    finished = [group for group in groups if group.finished]
    return rerun.guarded(finished[0].settings, finished[0].source) if finished else contextlib.nullcontext()


def final(run, groups, only=None):
    """``only`` limits the scored pairs, not the pool; for tests."""
    with finished_guard(groups):
        write_shared(run, groups)
        for group in groups:
            targets = [pilot.union_file(group.out, p) for p in group.pairs if only is None or p["pair_id"] in only]
            if not targets:
                continue
            foreign = pilot.planned_rules(group.settings, "final", "final", targets)[3] - rerun.STAGE_C
            if foreign:
                raise RuntimeError(f"{group.assembly}: files from earlier jobs are missing or outdated; stage C would "
                                   f"run {', '.join(sorted(foreign))}")
            pilot.snakemake(group.settings, "final", "final", targets, rerun.STAGE_C)


# ── report ───────────────────────────────────────────────────────────────────

def neighbour_shares(group, scale, pair, knn, sample_units):
    """Species of the K neighbours of one pair, found again with the functions of the KNN step.

    The p-values of the first metric are computed from these neighbours too and must equal the ones of the pipeline.
    """
    table, _ = exclude_units(pd.read_csv(pilot.pool_file(group.out, scale), sep="\t"), sample_units, {pair["unit"]})
    table = table[complete_rows(table)].reset_index(drop=True)
    background = derive_scores(table[BACKGROUND_COLUMNS], knn["derive_scores"])
    query = derive_scores(pd.read_csv(pilot.pair_file(group.out, scale, pair), sep="\t"), knn["derive_scores"])
    k, usable = dynamic_k(len(background), knn["knn_k"]), finite_covariates(query)
    with contextlib.redirect_stdout(io.StringIO()):
        features = scaled_features(background, background), scaled_features(query[usable], background)
    _, neighbours = _knn_query_chunk(features[1], features[0], k)
    metric = knn["score_columns"][0]
    values = query.loc[usable, metric].to_numpy(dtype=float)
    p = ((background[metric].to_numpy()[neighbours] >= values[:, None]).sum(axis=1) + 1) / (k + 1)
    scored = rerun.read_enriched(group.out, scale, pair).loc[usable.tolist(), f"{metric}_empirical_pvalue"].to_numpy()
    finite = np.isfinite(values)
    if not np.allclose(p[finite], scored[finite], rtol=0, atol=1e-12):
        raise RuntimeError(f"{scale} {pair['pair_id']}: these are not the neighbours that the pipeline used")
    species, code = np.unique(table["species"], return_inverse=True)
    counts, pool = np.bincount(code[neighbours].ravel(), minlength=len(species)), np.bincount(code)
    return [dict(scale=scale, pair_id=pair["pair_id"], species=name, k=k, n_background=len(table),
                 pool_share=pool[i] / len(table), neighbour_share=counts[i] / counts.sum(),
                 neighbour_over_pool=counts[i] / counts.sum() / (pool[i] / len(table)))
            for i, name in enumerate(species)]


def pair_readouts(group, pairs):
    """Shares of small p-values and candidate coverage of pairs that are not in the finished run."""
    rows, covered, size = [], [], sum(group.lengths.values())
    for p in pairs:
        for scale in rerun.READOUT_SCALES:
            path = pilot.pair_file(group.out, scale, p, "knn_enriched", "knn_empirical_pvalue")
            audit = json.loads((path.parent / f"{p['pair_id']}.background.json").read_text())
            rows += rerun.shares(rerun.read_enriched(group.out, scale, p), dict(scale=scale, pair_id=p["pair_id"]), dict(
                n_background=audit["n_valid"], n_background_pairs=audit["remaining_pairs"], k=audit["k"]))
        union = pd.read_csv(pilot.union_file(group.out, p), sep="\t", dtype={"chrom": str})
        bp = sum(union_stats(own, group.sizes[chrom])["covered_bp"] for chrom, own in union.groupby("chrom"))
        covered.append(dict(pair_id=p["pair_id"], covered_bp=bp, chrom_bp=size, coverage=bp / size))
    return pd.DataFrame(rows), pd.DataFrame(covered)


def background_sizes(groups):
    """Usable background windows, neighbours and support of every pair and scale."""
    rows = []
    for group in groups:
        for pair in group.pairs:
            for scale in pilot.SCALES:
                path = pilot.pair_file(group.out, scale, pair, "knn_enriched", "knn_empirical_pvalue")
                audit = json.loads((path.parent / f"{pair['pair_id']}.background.json").read_text())
                rows.append(dict(scale=scale, species=group.species, pair_id=pair["pair_id"], n_background=audit["n_valid"],
                                 n_background_pairs=audit["remaining_pairs"], k=audit["k"],
                                 excluded=",".join(audit["excluded_units"]), support_tier=audit["support_tier"],
                                 use="window calls" if audit["n_valid"] >= MIN_WINDOWS else "diagnostic only"))
    return pd.DataFrame(rows)


def locus_scores(group, pair, folder):
    """IS-change calls of one pair on the 20 kb grid of the locus-level FDR."""
    name = pair["pair_id"]
    work = folder / name
    work.mkdir(parents=True, exist_ok=True)
    tables = [group.out / f"IS/{pair[key]}/{pair[key]}_IS.tsv" for key in ("sample_a", "sample_b")]
    coolers = [[str(group.out / f"balanced/{pair[key]}/{pair[key]}__{c}_iced.cool") for c in group.chroms]
               for key in ("sample_a", "sample_b")]
    subprocess.run([sys.executable, str(ROOT / "scripts/call_is_change_loci.py"),
                    "--candidate-regions", str(pilot.union_file(group.out, pair)),
                    "--is-a", str(tables[0]), "--is-b", str(tables[1]), "--cool-a", *coolers[0], "--cool-b", *coolers[1],
                    "--config", str(group.out / "runs/final/config/config.yaml"),
                    "--out-primary", str(work / "is_change_loci.tsv"),
                    "--out-preliminary", str(work / "is_change_loci_preliminary.tsv"),
                    "--out-masked", str(work / "is_change_masked.bed"), "--log", str(work / "caller.log")],
                   check=True, stdout=subprocess.DEVNULL, env=pilot.environment(group.settings, "pair"))
    loci = pd.read_csv(work / "is_change_loci.tsv", sep="\t", dtype={"chrom": str})
    loci = loci[loci["summit"].notna() & loci["delta_bs"].notna()]
    calls = pd.DataFrame(dict(chrom=loci["chrom"], start=loci["summit"].astype(np.int64) // BIN * BIN,
                              delta_bs=loci["delta_bs"]))
    calls.to_csv(work / "calls_20kb.tsv", sep="\t", index=False)
    bins = dense_delta_bs(*tables, group.lengths)[["chrom", "start"]]
    bins["end"] = np.minimum(bins["start"] + BIN, bins["chrom"].map(group.sizes))
    bins.to_csv(work / "evaluable_20kb.bed", sep="\t", index=False, header=False)
    return load_pair(name, work / "calls_20kb.tsv", work / "evaluable_20kb.bed", group.lengths)


def locus_outputs(queries, everyone, out):
    """Each reference pair against the other reference pairs, and against the pairs of all species; no choice is made.

    ``queries`` and ``everyone`` hold (pair, scores). A null pair of the query's own unit is left out.
    """
    summary = []
    for name, nulls in (("cotton_only", queries), ("all_species", everyone)):
        for pair, scores in queries:
            used = [other for p, other in nulls if p["unit"] != pair["unit"]]
            if not used:
                continue
            frame = single_fold_locus_fdr(scores, used)
            pilot.write_table(frame, Path(out) / name / f"{pair['pair_id']}.tsv")
            confirmed = frame[frame["confirmed"]]
            summary.append(dict(null=name, pair_id=pair["pair_id"], n_null_pairs=len(used),
                                n_null_units=frame.attrs["n_null_units"], evaluable_bins=scores.n_bins,
                                called_units=len(frame), confirmed_units=len(confirmed),
                                confirmed_loci=confirmed["locus_id"].nunique(),
                                floor_q=floor_q(scores.n_bins, frame.attrs["n_null_units"])))
    return pd.DataFrame(summary)


def comparison(before, after, ids):
    """Median, SD and maximum of the shares and the coverage in the cotton-only run and in this one."""
    rows = []
    shares = [rerun.share_statistics(run[0], ids) for run in (before, after)]
    for key in shares[0]:
        rows.append((*key, shares[0][key], shares[1][key]))
    covered = [rerun.statistics(run[1].set_index("pair_id")["coverage"].loc[ids]) for run in (before, after)]
    rows += [("coverage", "all", "union", name, covered[0][name], covered[1][name]) for name in covered[0]]
    return pd.DataFrame(rows, columns=["readout", "scale", "metric", "statistic", "cotton_only", "multispecies"])


def report(run, groups, cores):
    out = Path(run["outdir"])
    summary, reference = out / "summary", [g for g in groups if g.species == run["reference_species"]]
    knn = yaml.safe_load((ROOT / "config/config.yaml").read_text())["knn_empirical_pvalue"]
    units = read_sample_units(out / "sample_units.tsv")
    with finished_guard(groups):
        sizes = background_sizes(groups)
        pilot.write_table(sizes, summary / "background_windows.tsv")
        found = Parallel(n_jobs=cores, batch_size=1)(delayed(neighbour_shares)(g, scale, p, knn, units)
                                                     for g in reference for scale in pilot.SCALES for p in g.pairs)
        found = pd.DataFrame([row for part in found for row in part])
        pilot.write_table(found, summary / "neighbour_composition.tsv")
        for group in groups:
            if group.finished:
                ids = [p["pair_id"] for p in group.pairs]
                chrom_bp = group.lengths[pilot.CHROM]
                runs = [rerun.read_run(folder, group.pairs, chrom_bp, group.source) for folder in (group.before, group.out)]
                pilot.write_table(comparison(*runs, ids), summary / "comparison.tsv")
                for part, name in enumerate(("reference_pair_shares", "reference_pair_coverage")):
                    pilot.write_table(pd.concat([r[part].assign(run=n) for n, r in zip(("cotton_only", "multispecies"), runs)]),
                                      summary / f"{name}.tsv")
            else:
                for part, name in zip(pair_readouts(group, group.pairs), ("shares", "coverage")):
                    pilot.write_table(part, summary / f"{group.assembly}_{name}.tsv")
        tasks = [(group, pair) for group in groups for pair in group.pairs]
        scores = Parallel(n_jobs=cores, batch_size=1)(delayed(locus_scores)(g, p, out / "locus/calls") for g, p in tasks)
        everyone = [(pair, score) for (_, pair), score in zip(tasks, scores)]
        queries = [(pair, score) for pair, score in everyone if pair["species"] == run["reference_species"]]
        loci = locus_outputs(queries, everyone, out / "locus")
        pilot.write_table(loci, out / "locus/summary.tsv")
    show = dict(index=False, float_format=lambda value: f"{value:.4g}")
    print(sizes.groupby(["species", "scale"], sort=False)["n_background"].describe()[["min", "50%", "max"]].to_string())
    print(found.groupby(["scale", "species"], sort=False)[["pool_share", "neighbour_share"]].agg(["median", "min", "max"])
          .to_string(float_format="{:.3f}".format))
    print(loci.groupby("null", sort=False)[["n_null_pairs", "confirmed_loci", "floor_q"]].agg(["median", "max"]).to_string())
    if (summary / "comparison.tsv").exists():
        print(pd.read_csv(summary / "comparison.tsv", sep="\t").to_string(**show))


# ── command line ─────────────────────────────────────────────────────────────

def show_plan(run, groups):
    print(f"[INFO] output {run['outdir']}")
    for g in groups:
        print(f"[INFO] {g.assembly} ({g.species}): {len(g.pairs)} pairs in {len({p['unit'] for p in g.pairs})} units, "
              f"{len(g.samples)} replicates; target {g.target} cis in {sum(g.sizes.values())} bp "
              f"({g.target / sum(g.sizes.values()) * 1e6:.1f} per Mb); runs {sum(g.lengths.values()) / 1e6:.1f} Mb of "
              f"{len(g.chroms)} chromosomes; {'links to ' + str(g.source) if g.finished else run['backend'] + ' backend'}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["check", "jobs", "prepare", "sample", "pair", "final", "report",
                                            "prepare_md5", "md5"])
    parser.add_argument("run", help="a run of config/multispecies_background.yaml")
    parser.add_argument("name", nargs="?", help="replicate for sample, pair_id for pair")
    args = parser.parse_args(argv)
    if bool(args.name) != (args.command in ("sample", "pair")):
        parser.error("sample and pair need a name, the other commands take none")
    run, groups = load(args.run)
    if args.command == "check":
        return show_plan(run, groups)
    if args.command == "jobs":              # kind, name, and the time limit or the samples it needs
        for group in (g for g in groups if not g.finished):
            for sample, entry in group.samples.items():
                print("sample", sample, time_limit(run, entry), sep="\t")
            for pair in group.pairs:
                print("pair", pair["pair_id"], pair["sample_a"], pair["sample_b"], sep="\t")
        return None
    if args.command == "prepare":
        return prepare(run, groups)
    if args.command == "prepare_md5":
        return pilot.prepare(md5_folder(run), None, None, probe=True)
    if socket.gethostname().startswith("cli"):
        raise RuntimeError("this is a login node; submit with config/dsub_submit_multispecies_background.sh")
    if args.command == "sample":
        found = [group for group in groups if not group.finished and args.name in group.samples]
        if not found:
            parser.error(f"no replicate {args.name} to import")
        return run_sample(run, found[0], args.name)
    if args.command == "pair":
        group, pair = find_pair(groups, args.name)
        if group.finished:
            parser.error(f"{args.name} comes from the finished run")
        return run_pair(group, pair)
    if args.command == "md5":
        return check_md5(md5_folder(run), groups)
    if args.command == "final":
        return final(run, groups)
    return report(run, groups, run["cpu"]["report"])


if __name__ == "__main__":
    # Imported by name, because the worker processes must find the functions in a module.
    from multispecies_background import main as start
    start()
