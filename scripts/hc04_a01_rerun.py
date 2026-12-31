#!/usr/bin/env python3
"""Stage C of the HC04_A01 calibration again, without the accessions named in exclusion tables.

  prepare RUN...    login node: new output folders whose upstream files are links to the finished run
  positive-control  nothing excluded: one pair must give the files of the finished run again
  mark-passed       success marker of the test job; prepare needs it for every other run
  final RUN         pool, leave-one-accession-out KNN, Meltron, candidate union and summary of one run
  size-control      KNN p-values of the pairs of drop10, each against 21 randomly chosen background pairs
  compare           one table of the read-outs before and after

The runs are listed in config/hc04_a01_clean_pool.yaml; the read-outs are defined in
docs/hc04_a01_clean_pool.md. Each upstream file is linked by itself. A folder is never linked, so
stage C creates its files in the new folder. This program never submits jobs;
config/dsub_submit_hc04_a01_clean_pool.sh does.
"""
import argparse
import ast
import contextlib
from fractions import Fraction
from functools import lru_cache
import io
import json
import os
from pathlib import Path
import socket
import sys
import time

from joblib import Parallel, delayed
import numpy as np
import pandas as pd
import yaml

import hc04_a01 as pilot
from compute_knn_empirical_pvalue import BACKGROUND_COLUMNS, atomic_json, compute_knn_pvalues, derive_scores
from knn_background import dynamic_k, exclude_units, read_sample_units, sha256
from summarize_hc04_a01 import SUFFIX, union_stats

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "config/hc04_a01_clean_pool.yaml"
TABLE_COLUMNS = ["accession", "reason", "evidence", "decision_date"]
STAGE_C = {"validate_knn_background", "knn_empirical_pvalue", "meltron_per_comparison", "build_is_change_candidates"}
THRESHOLDS = (0.05, 0.001)
HIGH = 0.10
READOUT_SCALES = ("w25", "w50")
MARKER = "summary/PASSED.json"
WINDOW_KEYS = ["chrom", "window_id", "window_start", "window_end", "comparison"]
# All that decides a draw of the size control, besides its source files; see accept_draws.
DRAW_FILES = ["scripts/compute_knn_empirical_pvalue.py", "scripts/knn_background.py", "config/config.yaml",
              "config/hc04_a01_d300m.yaml", "config/hc04_a01_d300m.inputs.tsv", "config/hc04_a01_excluded_pairs.tsv",
              "config/confirmatory_null_pairs.tsv", "config/benchmark_sample_units.tsv"]
DRAW_DEFINITIONS = {
    "scripts/hc04_a01_rerun.py": ["THRESHOLDS", "excluded_accessions", "load_run", "size_control_files", "dropped",
                                  "pool", "score", "attainable", "shares", "control_task", "size_control"],
    "scripts/hc04_a01.py": ["CHROM", "SCALES", "UNITS", "records", "load_plan", "pool_file", "pair_file", "read_pair"]}
SHARE_KEYS = ["scale", "pair_id", "metric", "threshold"]


# ── pairs of a run ───────────────────────────────────────────────────────────

def excluded_accessions(tables, known):
    """Accessions named in the exclusion tables; raises unless each is known and named once."""
    names = []
    for path in tables:
        rows = pilot.records(ROOT / path)
        if not rows or list(rows[0]) != TABLE_COLUMNS or not all(all(row.values()) for row in rows):
            raise ValueError(f"{path}: need rows with {', '.join(TABLE_COLUMNS)}, none of them empty")
        names += [row["accession"] for row in rows]
    wrong = sorted({name for name in names if name not in known or names.count(name) > 1})
    if wrong:
        raise ValueError(f"excluded accessions unknown or named twice: {', '.join(wrong)}")
    return set(names)


def load_run(name):
    """Settings, remaining pairs, their inventory rows, the finished run and all 32 pairs."""
    settings, everyone = pilot.load_plan()          # still checks for 32 pairs, 6 tuning and 26 calibration
    rows, source = pilot.read_inventory(settings, everyone), Path(settings["outdir"])
    run = yaml.safe_load(RUNS.read_text())["runs"][name]
    out = Path(run["outdir"])
    if out == source or source in out.parents or out in source.parents:
        raise ValueError("a rerun needs its own folder outside the finished run")
    excluded = excluded_accessions(run["exclusions"], {p["unit"] for p in everyone})
    pairs = [p for p in everyone if p["unit"] not in excluded]
    return {**settings, "outdir": str(out)}, pairs, {s: rows[s] for s in samples_of(pairs)}, source, everyone


def samples_of(pairs):
    return [p[key] for p in pairs for key in ("sample_a", "sample_b")]


# ── new folder with links to the upstream files ──────────────────────────────

def upstream_files(pairs):
    """{path below the output folder: whether stage C reads it}. Snakemake only looks at the others."""
    files = {"depth_table.tsv": True}
    for s in samples_of(pairs):
        files.update({f"depth/{s}.depth.json": True, f"IS/{s}/{s}_IS.tsv": True})
        files.update(dict.fromkeys((
            f"raw/{s}/{s}__{pilot.CHROM}.raw.cool", f"balanced/{s}/{s}__{pilot.CHROM}_iced.cool",
            f"logs/extract_balance/{s}.done", f"logs/expected/{s}_cooltools.done", f"logs/expected/{s}_to_npz.done",
            f"logs/oe/{s}.done", f"oe/{s}/{s}__{pilot.CHROM}_oe.npz",
            f"cworld_insulation/{s}/{s}__{pilot.CHROM}.is_manifest.tsv"), False))
    for scale in pilot.SCALES:
        root = f"window_scales/r4000/{scale}"
        for s in samples_of(pairs):
            stem = f"{root}/windows/{s}/{s}__{pilot.CHROM}"
            files.update(dict.fromkeys((f"{stem}_gaps.tsv", f"{stem}_window_qc.tsv", f"{root}/logs/gap_qc/{s}.done",
                                        f"{root}/logs/windows/{s}.done"), False))
        for p in pairs:
            for kind in ("covariates", "gaussian_metrics", "tw", "window_pair_metrics"):
                files[str(pilot.pair_file("", scale, p, kind))] = kind == "window_pair_metrics"
    return files


def input_table(files):
    """Path, size and time stamp of the source files; ``files`` maps a path to whether stage C reads it."""
    stats = {path: os.stat(path) for path in files}
    return pd.DataFrame([dict(path=str(path), size=stats[path].st_size, mtime_ns=stats[path].st_mtime_ns, read=read)
                         for path, read in files.items()])


def link_upstream(settings, pairs, rows, source):
    """Work folder of the final stage, one link per upstream file, and one time stamp for all of them."""
    out = Path(settings["outdir"])
    pilot.make_run_folder(settings, rows, out, "final", "final", pairs)
    files = upstream_files(pairs)
    for name in files:
        if not (source / name).is_file():
            raise FileNotFoundError(source / name)
        (out / name).parent.mkdir(parents=True, exist_ok=True)
        (out / name).symlink_to(source / name)
    # As in pilot.make_run_folders: the inputs are already split by chromosome.
    marks = out / "logs/convert_to_mcool"
    marks.mkdir(parents=True)
    (marks / "detect_manifest.tsv").write_text("sample_id\taction\n" + "".join(f"{s}\tSKIP\n" for s in rows))
    for s in rows:
        (marks / f"{s}.converted").touch()
    ice = pd.read_csv(source / "summary/A_ice_convergence.tsv", sep="\t", dtype=str, keep_default_na=False)
    pilot.write_table(ice[ice["sample_id"].isin(rows)], out / "summary/A_ice_convergence.tsv")
    # Snakemake rebuilds what is older than its input. It takes the time of the link itself for an output, so the
    # links get one common time that no code file exceeds. The time stamps of the source stay as they are.
    upstream = [*(out / name for name in files), *marks.iterdir(), *(out / "runs").glob("*/data/*")]
    code = [os.path.join(folder, f) for folder, _, names in os.walk(out / "code") for f in names]
    stamp = max(os.lstat(path).st_mtime_ns for path in [*upstream, *code])
    for path in upstream:
        os.utime(path, ns=(stamp, stamp), follow_symlinks=False)
    return files


def prepare(names):
    if set(names) != {"positive_control"}:
        require_passed(pilot.git("rev-parse", "HEAD"))
    loaded = {name: load_run(name) for name in names}
    for settings, *_ in loaded.values():            # all of them, before the first one is created
        if os.path.lexists(settings["outdir"]):
            raise FileExistsError(f"output folder already exists: {settings['outdir']}")
    for name, (settings, pairs, rows, source, everyone) in loaded.items():
        pilot.prepare(settings, pairs, rows, probe=True)        # clone of HEAD, provenance and Rscript only
        if name in ("size_control", "compare"):
            files = {str(path): True for path in size_control_files(source, pairs)}
        else:
            files = {str(source / f): read for f, read in link_upstream(settings, pairs, rows, source).items()}
        pilot.write_table(input_table(files), Path(settings["outdir"]) / "inputs.tsv")
        print(f"[INFO] {name}: {len(pairs)} pairs, {len(files)} source files")


# ── guards around every job ──────────────────────────────────────────────────

def check_links(out, source):
    """No link below ``out`` may lead a new file into the source: only registered single files are linked."""
    out, source = Path(out), Path(source)
    allowed = set(pd.read_csv(out / "inputs.tsv", sep="\t")["path"])
    for folder, folders, names in os.walk(out):
        if Path(folder) == out:
            folders.remove("code")
        for path in (Path(folder) / name for name in [*folders, *names]):
            if not path.is_symlink():
                continue
            target, real = path.resolve(), source.resolve()
            if real == target or real in target.parents:
                if path.is_dir() or os.readlink(path) not in allowed or path.relative_to(out) != Path(
                        os.readlink(path)).relative_to(source):
                    raise RuntimeError(f"unexpected link into the finished run: {path}")


@contextlib.contextmanager
def guarded(settings, source):
    """Checksums of the inputs before the work; afterwards the finished run must hold the same files."""
    out = Path(settings["outdir"])
    registered = pd.read_csv(out / "inputs.tsv", sep="\t")

    def state():
        now = input_table(dict(zip(registered["path"], registered["read"])))
        if not now.equals(registered):
            raise RuntimeError("source files differ in size or time stamp from inputs.tsv")
        return now[now["read"]].assign(sha256=[sha256(path) for path in now.loc[now["read"], "path"]])
    check_links(out, source)
    before = state()
    pilot.write_table(before.drop(columns="read"), out / "summary/input_checksums.tsv")
    try:
        yield
    finally:                    # also after a failure; an error of the work itself stays visible as the context
        check_links(out, source)
        if not state().equals(before):
            raise RuntimeError("source files changed while the job ran")
    print(f"[INFO] {len(registered)} source files unchanged, {len(before)} of them by checksum")


# ── stage C ──────────────────────────────────────────────────────────────────

def check_rules(settings, pairs):
    """Only the four rules of stage C may run; nothing upstream is computed again."""
    targets = [pilot.union_file(settings["outdir"], p) for p in pairs]
    rules = pilot.planned_rules(settings, "final", "final", targets)[3]
    if rules != STAGE_C:
        raise RuntimeError(f"expected the rules {sorted(STAGE_C)}, planned are {sorted(rules)}")


def final(settings, pairs, rows, source):
    pilot.check_shell(settings, "final")
    with guarded(settings, source):
        pilot.write_pools(settings, pairs)
        check_rules(settings, pairs)
        pilot.final(settings, pairs, rows, STAGE_C)


def control_items(pair):
    """Names of the results that the positive control must report, for its pair."""
    paths = [path for scale in pilot.SCALES for path in (
        pilot.pool_file("", scale), pilot.pair_file("", scale, pair, "knn_enriched", "knn_empirical_pvalue"),
        pilot.pair_file("", scale, pair, "meltron_merged", "meltron"))]
    return [*map(str, [*paths, pilot.union_file("", pair)]),
            *(f"size control without a removal, {scale}" for scale in READOUT_SCALES)]


def check_control_table(settings, pairs):
    """The positive control must have reported every expected result once, and each as identical."""
    path = Path(settings["outdir"]) / "summary/positive_control.tsv"
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if list(table.columns) != ["result", "identical"] or sorted(table["result"]) != sorted(
            control_items(pairs[0])) or not table["identical"].eq("True").all():
        raise RuntimeError(f"the positive control is incomplete or has failed: {path}")
    return len(table)


def mark_passed(settings, pairs):
    """Called by the test job only when the unit tests and the positive control both ended with exit code 0."""
    out, items = Path(settings["outdir"]), check_control_table(settings, pairs)
    commit = json.loads((out / pilot.PROVENANCE).read_text())["commit"]
    atomic_json({"commit": commit, "identical_results": items}, out / MARKER)
    print(f"[INFO] tests and positive control passed at commit {commit}")


def require_passed(commit):
    """The test job must have passed at the commit that is about to be submitted."""
    settings, pairs, *_ = load_run("positive_control")
    marker = Path(settings["outdir"]) / MARKER
    if not marker.is_file():
        raise RuntimeError(f"the test job has not passed: {marker} is missing")
    tested = json.loads(marker.read_text())["commit"]
    if tested != commit:
        raise RuntimeError(f"the test job passed at commit {tested}, but HEAD is {commit}")
    check_control_table(settings, pairs)


def positive_control(settings, pairs, source):
    """All pools and the first pair up to its candidate union, byte for byte; then the path of the size control."""
    out, pair, results, trial = Path(settings["outdir"]), pairs[0], [], []
    removed = dropped({p["unit"] for p in pairs}, pair["unit"], 10, 0)      # seed 0 is no registered draw
    pilot.check_shell(settings, "final")
    with guarded(settings, source):
        pilot.write_pools(settings, pairs)
        check_rules(settings, pairs[:1])
        pilot.snakemake(settings, "final", "final", [pilot.union_file(out, pair)], STAGE_C)
        for scale in pilot.SCALES:
            for path in (pilot.pool_file(out, scale),
                         pilot.pair_file(out, scale, pair, "knn_enriched", "knn_empirical_pvalue"),
                         pilot.pair_file(out, scale, pair, "meltron_merged", "meltron")):
                results.append((str(path.relative_to(out)), sha256(path) == sha256(source / path.relative_to(out))))
        path = pilot.union_file(out, pair)
        results.append((str(path.relative_to(out)), sha256(path) == sha256(source / path.relative_to(out))))
        for scale in READOUT_SCALES:
            path = pilot.pair_file(source, scale, pair, "knn_enriched", "knn_empirical_pvalue")
            scores = score(source, scale, pair, ())[0]
            finished = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)[list(scores.columns)]
            same = scores.to_csv(sep="\t", index=False) == finished.to_csv(sep="\t", index=False)
            results.append((f"size control without a removal, {scale}", same))
            started = time.time()
            trial += control_task(source, scale, pair, 0, removed, float("inf"))
            print(f"[INFO] size control, one pair at {scale}: {time.time() - started:.1f} s on one core")
        # The programs that read the results, on real files; they raise if anything does not fit.
        pilot.write_table(pd.DataFrame(trial), draw_file(out, 0))
        shares_before = read_run(out, pairs[:1], settings["chrom_bp"], source)[0]
        if list(read_draws(out, [0], shares_before, len(pairs) - 1 - len(removed))) != [0]:
            raise RuntimeError("the trial draw was not read back")
        clean = load_run("drop10")[1]
        accepted = accept_draws(read_run(source, clean, settings["chrom_bp"], source)[0], clean, pairs, source)
        print(f"[INFO] {len(accepted[0])} draws of the finished size control are valid for this commit")
    table = pd.DataFrame(results, columns=["result", "identical"])
    pilot.write_table(table, out / "summary/positive_control.tsv")
    print(table.to_string(index=False))
    if not table["identical"].all():
        sys.exit("[ERROR] POSITIVE CONTROL FAILED")
    check_control_table(settings, pairs)
    print("[INFO] POSITIVE CONTROL PASSED")


# ── control for the size of the pool ─────────────────────────────────────────

def size_control_files(source, pairs):
    return [path for scale in yaml.safe_load(RUNS.read_text())["size_control_scales"]
            for path in (pilot.pool_file(source, scale), *(pilot.pair_file(source, scale, p) for p in pairs))]


def dropped(units, own, n, seed):
    """The first n units, other than the scored pair's own one, in the random order given by the seed.

    The own accession never counts as background. Skipping it leaves every scored pair equally many background pairs.
    """
    order = np.random.default_rng(seed).permutation(sorted(units))
    return [str(unit) for unit in order if unit != own][:n]


@lru_cache(maxsize=2)
def pool(source, scale):
    """The pool of the finished run, the table of sample units and the KNN settings; kept by each worker."""
    return (pd.read_csv(pilot.pool_file(source, scale), sep="\t"), read_sample_units(pilot.UNITS),
            yaml.safe_load((ROOT / "config/config.yaml").read_text())["knn_empirical_pvalue"])


def score(source, scale, pair, removed):
    """KNN p-values of one pair against the finished run's pool without ``removed`` and its own accession.

    The same steps as prepare_background in compute_knn_empirical_pvalue.py, without its audit. Returned with the
    size of the background: usable windows, pairs and neighbours k.
    """
    table, units, knn = pool(source, scale)
    table, _ = exclude_units(table, units, {*removed, pair["unit"]})
    complete = table[BACKGROUND_COLUMNS].replace([np.inf, -np.inf], np.nan).notna().all(axis=1)
    background = derive_scores(table.loc[complete, BACKGROUND_COLUMNS].reset_index(drop=True), knn["derive_scores"])
    query = pilot.read_pair(pilot.pair_file(source, scale, pair), pair)
    size = dict(n_background=len(background), n_background_pairs=table.loc[complete, "comparison"].nunique(),
                k=dynamic_k(len(background), knn["knn_k"]))
    with contextlib.redirect_stdout(io.StringIO()):
        return compute_knn_pvalues(derive_scores(query, knn["derive_scores"]), background, size["k"], 1,
                                   knn["score_columns"], None), size


def attainable(k, limit):
    """Share of p <= limit under the null, p being (count + 1) / (k + 1): exact, because 0.05 has no exact float."""
    return int(Fraction(str(limit)) * (k + 1)) / (k + 1)


def shares(frame, keys, size):
    """Finite p-values at or below each threshold, per metric: count, denominator, share and share / attainable."""
    if set(frame["knn_valid_k"]) - {0} != {size["k"]}:
        raise ValueError(f"windows with another number of neighbours than k = {size['k']}: {keys}")
    rows = []
    for column in (c for c in frame.columns if c.endswith(SUFFIX)):
        values = frame[column].to_numpy(dtype=float)
        values = values[np.isfinite(values)]
        if not len(values):
            raise ValueError(f"no finite value of {column}: {keys}")
        for limit in THRESHOLDS:
            count, null = int((values <= limit).sum()), attainable(size["k"], limit)
            share = count / len(values)
            rows.append({**keys, "metric": column.removesuffix(SUFFIX), "threshold": limit, "count": count,
                         "n_finite": len(values), "share": share, **size, "attainable": null,
                         "share/attainable": share / null if null else np.nan})
    return rows


def control_task(source, scale, pair, seed, removed, stop):
    if time.time() > stop:
        return None
    scores, size = score(source, scale, pair, removed)
    keys = dict(draw=seed, scale=scale, pair_id=pair["pair_id"], removed=",".join(removed))
    return shares(scores, keys, size)


def draw_file(out, seed):
    return Path(out) / f"summary/draws/seed_{seed:02d}.tsv"


def size_control(settings, pairs, everyone, source, cores, max_seconds):
    """One file per draw, in the order of the seeds, written as soon as the draw is complete.

    A job killed at its time limit therefore leaves whole draws only. A draw that --max-seconds cuts short is
    left out.
    """
    out, stop = Path(settings["outdir"]), time.time() + max_seconds
    config, units = yaml.safe_load(RUNS.read_text()), {p["unit"] for p in everyone}
    seeds, scales, n = config["size_control_seeds"], config["size_control_scales"], len(everyone) - len(pairs)
    finished = 0
    with guarded(settings, source):
        done = Parallel(n_jobs=cores, batch_size=1, return_as="generator")(
            delayed(control_task)(source, scale, pair, seed, dropped(units, pair["unit"], n, seed), stop)
            for seed in seeds for scale in scales for pair in pairs)
        for seed in seeds:
            parts = [next(done) for _ in range(len(scales) * len(pairs))]
            if all(part is not None for part in parts):
                pilot.write_table(pd.DataFrame([row for part in parts for row in part]), draw_file(out, seed))
                finished += 1
                print(f"[INFO] draw {seed} complete", flush=True)
    print(f"[INFO] {finished} of {len(seeds)} draws complete")
    if not finished:
        raise RuntimeError("the time limit left no complete draw")


# ── read-outs ────────────────────────────────────────────────────────────────

def read_enriched(out, scale, pair):
    # The default parser of pandas may miss the last digit, which would make or break ties.
    return pd.read_csv(pilot.pair_file(out, scale, pair, "knn_enriched", "knn_empirical_pvalue"), sep="\t",
                       float_precision="round_trip")


def require_same_windows(before, after, label):
    """Same windows in the same order, and the same windows with a finite p-value in every metric."""
    columns = [c for c in before.columns if c.endswith(SUFFIX)]
    same = (len(before) and columns and columns == [c for c in after.columns if c.endswith(SUFFIX)]
            and before[WINDOW_KEYS].equals(after[WINDOW_KEYS]))
    if same:
        finite = np.isfinite(before[columns].to_numpy(dtype=float))
        same = finite.any(axis=0).all() and np.array_equal(finite, np.isfinite(after[columns].to_numpy(dtype=float)))
    if not same:
        raise RuntimeError(f"{label}: no windows, or other windows or finite p-values than in the finished run")


def read_run(out, pairs, chrom_bp, source):
    """Per-pair counts of small p-values and per-pair coverage of one stage C, on the windows of the finished run."""
    rows, covered = [], []
    for scale in READOUT_SCALES:
        for p in pairs:
            frame, pair_id = read_enriched(out, scale, p), p["pair_id"]
            require_same_windows(read_enriched(source, scale, p), frame, f"{out}, {scale}, {pair_id}")
            path = pilot.pair_file(out, scale, p, "knn_enriched", "knn_empirical_pvalue")
            audit = json.loads((path.parent / f"{pair_id}.background.json").read_text())
            rows += shares(frame, dict(scale=scale, pair_id=pair_id), dict(
                n_background=audit["n_valid"], n_background_pairs=audit["remaining_pairs"], k=audit["k"]))
    for p in pairs:
        stats = union_stats(pd.read_csv(pilot.union_file(out, p), sep="\t"), chrom_bp)
        covered.append(dict(pair_id=p["pair_id"], covered_bp=stats["covered_bp"], chrom_bp=chrom_bp,
                            coverage=stats["coverage"]))
    return pd.DataFrame(rows), pd.DataFrame(covered)


def read_draws(out, seeds, before, n_background_pairs):
    """{seed: table} of the finished draws; each must hold the pairs, windows and pool size of the registered design."""
    draws, wanted = {}, before.set_index(SHARE_KEYS)["n_finite"].sort_index()
    for seed in seeds:
        path = draw_file(out, seed)
        if not path.is_file():
            continue
        table = pd.read_csv(path, sep="\t", float_precision="round_trip")
        if not table["draw"].eq(seed).all() or not table["n_background_pairs"].eq(n_background_pairs).all() \
                or not table.set_index(SHARE_KEYS)["n_finite"].sort_index().equals(wanted):
            raise RuntimeError(f"draw with other pairs, windows or number of background pairs: {path}")
        draws[seed] = table
    return draws


def definitions(path):
    """{name: syntax tree} of the functions and constants of a program; comments and layout do not count."""
    found = {}
    for node in ast.parse(Path(path).read_text()).body:
        names = [node.name] if isinstance(node, ast.FunctionDef) else [
            target.id for target in getattr(node, "targets", []) if isinstance(target, ast.Name)]
        found.update(dict.fromkeys(names, ast.dump(node)))
    return found


def accept_draws(before, pairs, everyone, source):
    """The draws of the finished size control, and the record of why another commit may use them.

    The size control is not repeated. Its folder must hold the registered commit, the files and definitions that make
    a draw must be the same there and here, and so must the source files and the accessions dropped for every pair.
    """
    config = yaml.safe_load(RUNS.read_text())
    folder, commit = Path(config["runs"]["size_control"]["outdir"]), config["runs"]["size_control"]["commit"]
    if json.loads((folder / pilot.PROVENANCE).read_text())["commit"] != commit:
        raise RuntimeError(f"{folder} does not come from the registered commit {commit}")
    changed = [name for name in DRAW_FILES if sha256(folder / "code" / name) != sha256(ROOT / name)]
    for name, wanted in DRAW_DEFINITIONS.items():
        old, new = definitions(folder / "code" / name), definitions(ROOT / name)
        changed += [f"{name}: {item}" for item in wanted if item not in old or old[item] != new.get(item)]
    old = yaml.safe_load((folder / "code/config/hc04_a01_clean_pool.yaml").read_text())
    changed += [key for key in ("size_control_seeds", "size_control_scales") if old[key] != config[key]]
    now = input_table({str(path): True for path in size_control_files(source, pairs)})
    sums = pd.read_csv(folder / "summary/input_checksums.tsv", sep="\t")
    if not now.equals(pd.read_csv(folder / "inputs.tsv", sep="\t")) or list(sums["path"]) != list(now["path"]) \
            or list(sums["sha256"]) != [sha256(path) for path in now["path"]]:
        changed.append("source files")
    if changed:
        raise RuntimeError(f"the draws of commit {commit} do not belong to this code: {', '.join(changed)}")
    draws = read_draws(folder, config["size_control_seeds"], before, len(pairs) - 1)
    units, own = {p["unit"] for p in everyone}, {p["pair_id"]: p["unit"] for p in pairs}
    for seed, table in draws.items():
        for pair_id, removed in table[["pair_id", "removed"]].drop_duplicates().itertuples(index=False):
            if removed != ",".join(dropped(units, own[pair_id], len(everyone) - len(pairs), seed)):
                raise RuntimeError(f"draw {seed} dropped other accessions for {pair_id}")
    return draws, dict(folder=str(folder), draws_commit=commit, identical_files=DRAW_FILES,
                       identical_definitions=DRAW_DEFINITIONS, n_source_files=len(now),
                       sha256={str(seed): sha256(draw_file(folder, seed)) for seed in draws})


def statistics(values):
    return {"median": float(values.median()), "sd": float(values.std(ddof=1)), "max": float(values.max())}


def share_statistics(table, pair_ids):
    """{(read-out, scale, metric, statistic): value} over the given pairs, always in the same order of pairs."""
    found, table = {}, table.set_index("pair_id")
    for (limit, scale, metric), group in table.groupby(["threshold", "scale", "metric"], sort=False):
        group = group.loc[pair_ids]
        if len(group) != len(pair_ids):
            raise ValueError("a pair occurs more than once")
        numbers = {**statistics(group["share"]), f"pairs>={HIGH:.2f}": float((group["share"] >= HIGH).sum())}
        found.update({(f"share p<={limit}", scale, metric, name): value for name, value in numbers.items()})
        found.update({(f"share/attainable p<={limit}", scale, metric, name): value
                      for name, value in statistics(group["share/attainable"]).items()})
        # The same for all metrics.
        found[f"attainable p<={limit}", scale, "all", "median"] = float(group["attainable"].median())
        found["k", scale, "all", "median"] = float(group["k"].median())
    return found


def comparison(runs, sets, draws, n_planned):
    """The one table of read-outs.

    ``runs`` maps before, drop10 and drop10_h1410 to the results of read_run, ``sets`` a name to (pair ids, runs
    compared on them). ``draws`` holds the finished draws of the size control, which match the pool of drop10 and
    therefore appear only where drop10 alone is compared with the finished run.
    """
    rows = []
    for name, (ids, compared) in sets.items():
        found = {run: share_statistics(runs[run][0], ids) for run in compared}
        drawn = [share_statistics(table, ids) for table in draws.values()] if "drop10_h1410" not in compared else []
        for key, before in found["before"].items():
            readout, scale, metric, statistic = key
            row = dict(pairs=name, readout=readout, scale=scale, metric=metric, statistic=statistic, before=before,
                       **{run: found[run][key] for run in compared if run != "before"})
            if drawn:
                values, clean = np.array([d[key] for d in drawn]), row["drop10"]
                below, equal = int((values < clean).sum()), int((values == clean).sum())
                row.update(draws=f"{len(values)}/{n_planned}", draws_min=values.min(), draws_median=np.median(values),
                           draws_max=values.max(), draws_below=below, draws_equal=equal, drop10_rank=below + 1)
            rows.append(row)
        covered = {run: runs[run][1].set_index("pair_id")["coverage"].loc[ids] for run in compared}
        numbers = {run: statistics(c) | c.to_dict() for run, c in covered.items()}
        rows += [dict(pairs=name, readout="coverage", scale="all", metric="union", statistic=statistic,
                      **{run: numbers[run][statistic] for run in compared}) for statistic in numbers["before"]]
    table = pd.DataFrame(rows)
    return table[sorted(table.columns, key=lambda c: c.startswith("draws") or c == "drop10_rank")]


def compare():
    settings, clean, _, source, everyone = load_run("drop10")
    sensitivity, fewer, *_ = load_run("drop10_h1410")
    own, seeds = load_run("compare")[0], yaml.safe_load(RUNS.read_text())["size_control_seeds"]
    summary = Path(own["outdir"]) / "summary"
    folders = {"before": (source, clean), "drop10": (settings["outdir"], clean),
               "drop10_h1410": (sensitivity["outdir"], fewer)}
    ids, ids_fewer = ([p["pair_id"] for p in pairs] for pairs in (clean, fewer))
    with guarded(own, source):
        runs = {name: read_run(out, pairs, settings["chrom_bp"], source) for name, (out, pairs) in folders.items()}
        draws, record = accept_draws(runs["before"][0], clean, everyone, source)
        commit = json.loads((Path(own["outdir"]) / pilot.PROVENANCE).read_text())["commit"]
        atomic_json({**record, "compare_commit": commit}, summary / "draws_provenance.json")
        table = comparison(runs, {str(len(ids)): (ids, ["before", "drop10"]),
                                  str(len(ids_fewer)): (ids_fewer, ["before", "drop10", "drop10_h1410"])},
                           draws, len(seeds))
        for part, name in enumerate(("pair_shares", "pair_coverage")):
            pilot.write_table(pd.concat([found[part].assign(run=run) for run, found in runs.items()]),
                              summary / f"{name}.tsv")
        pilot.write_table(table, summary / "comparison.tsv")
    print(table.to_string(index=False, float_format=lambda value: f"{value:.4g}", na_rep="-"))
    print(f"[INFO] The random draws come from commit {record['draws_commit']}, this table from {commit}; why they may "
          f"be compared is recorded in {summary}/draws_provenance.json.\n"
          f"[INFO] {len(draws)} of {len(seeds)} random draws are complete. Range, median and rank among them only "
          "describe; no significance is claimed.\n"
          "[INFO] A lower raw share alone is no improvement: k and with it the attainable share differ between the "
          "runs. The pooled share of p <= 0.05 is near 5% by construction. Read the spread between pairs. No "
          "read-out may be added to this table after the results are known.\n"
          f"[INFO] Counts and denominators of every pair: {summary}/pair_shares.tsv and pair_coverage.tsv")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["prepare", "positive-control", "mark-passed", "final", "size-control",
                                            "compare"])
    parser.add_argument("runs", nargs="*", help="runs of config/hc04_a01_clean_pool.yaml, for prepare and final")
    parser.add_argument("--cores", type=int, default=4, help="Snakemake cores, or processes of size-control")
    parser.add_argument("--max-seconds", type=int, default=1200, help="size-control starts nothing new after this")
    args = parser.parse_args(argv)
    known = {"prepare": ("positive_control", "drop10", "drop10_h1410", "size_control", "compare"),
             "final": ("drop10", "drop10_h1410")}.get(args.command, ())
    if bool(args.runs) != bool(known) or not set(args.runs) <= set(known) or (
            args.command == "final" and len(args.runs) != 1):
        parser.error(f"{args.command} takes {'runs out of ' + ', '.join(known) if known else 'no run'}")
    if args.command == "prepare":
        return prepare(args.runs)
    if socket.gethostname().startswith("cli"):
        raise RuntimeError("this is a login node; submit with config/dsub_submit_hc04_a01_clean_pool.sh")
    if args.command == "compare":
        return compare()
    if args.command == "mark-passed":
        return mark_passed(*load_run("positive_control")[:2])
    name = args.runs[0] if args.runs else args.command.replace("-", "_")
    settings, pairs, rows, source, everyone = load_run(name)
    settings = {**settings, "cpu": {**settings["cpu"], "final": args.cores}}
    if args.command == "positive-control":
        return positive_control(settings, pairs, source)
    if args.command == "size-control":
        return size_control(settings, pairs, everyone, source, args.cores, args.max_seconds)
    return final(settings, pairs, rows, source)


if __name__ == "__main__":
    # Imported by name, because the worker processes of size-control must find its functions in a module.
    from hc04_a01_rerun import main as run
    run()
