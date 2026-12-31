#!/usr/bin/env python3
"""Stage C of the HC04_A01 calibration again, without the accessions named in exclusion tables.

  prepare RUN...    login node: new output folders whose upstream files are links to the finished run
  positive-control  nothing excluded: one pair must give the files of the finished run again
  final RUN         pool, leave-one-accession-out KNN, Meltron, candidate union and summary of one run
  size-control      KNN p-values of the same pairs against pools without 10 random accessions
  compare           one table of the read-outs before and after

The runs are listed in config/hc04_a01_clean_pool.yaml; the read-outs are defined in
docs/hc04_a01_clean_pool.md. Each upstream file is linked by itself. A folder is never linked, so
stage C creates its files in the new folder. This program never submits jobs;
config/dsub_submit_hc04_a01_clean_pool.sh does.
"""
import argparse
import contextlib
from functools import lru_cache
import io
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
from compute_knn_empirical_pvalue import BACKGROUND_COLUMNS, compute_knn_pvalues, derive_scores
from knn_background import dynamic_k, exclude_units, read_sample_units, sha256
from summarize_hc04_a01 import SUFFIX, union_stats

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "config/hc04_a01_clean_pool.yaml"
TABLE_COLUMNS = ["accession", "reason", "evidence", "decision_date"]
STAGE_C = {"validate_knn_background", "knn_empirical_pvalue", "meltron_per_comparison", "build_is_change_candidates"}
THRESHOLDS = (0.05, 0.001)
HIGH = 0.10
READOUT_SCALES = ("w25", "w50")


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
    loaded = {name: load_run(name) for name in names}
    for settings, *_ in loaded.values():            # all of them, before the first one is created
        if os.path.lexists(settings["outdir"]):
            raise FileExistsError(f"output folder already exists: {settings['outdir']}")
    for name, (settings, pairs, rows, source, everyone) in loaded.items():
        pilot.prepare(settings, pairs, rows, probe=True)        # clone of HEAD, provenance and Rscript only
        if name == "size_control":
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
    yield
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
    with guarded(settings, source):
        pilot.write_pools(settings, pairs)
        check_rules(settings, pairs)
        pilot.final(settings, pairs, rows)


def positive_control(settings, pairs, source):
    """All pools and the first pair up to its candidate union, byte for byte; then the path of the size control."""
    out, pair, results = Path(settings["outdir"]), pairs[0], []
    with guarded(settings, source):
        pilot.write_pools(settings, pairs)
        check_rules(settings, pairs[:1])
        pilot.snakemake(settings, "final", "final", [pilot.union_file(out, pair)])
        for scale in pilot.SCALES:
            for path in (pilot.pool_file(out, scale),
                         pilot.pair_file(out, scale, pair, "knn_enriched", "knn_empirical_pvalue"),
                         pilot.pair_file(out, scale, pair, "meltron_merged", "meltron")):
                results.append((str(path.relative_to(out)), sha256(path) == sha256(source / path.relative_to(out))))
        path = pilot.union_file(out, pair)
        results.append((str(path.relative_to(out)), sha256(path) == sha256(source / path.relative_to(out))))
        for scale in READOUT_SCALES:
            path = pilot.pair_file(source, scale, pair, "knn_enriched", "knn_empirical_pvalue")
            scores = score(source, scale, pair, frozenset())
            finished = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)[list(scores.columns)]
            same = scores.to_csv(sep="\t", index=False) == finished.to_csv(sep="\t", index=False)
            results.append((f"size control without a removal, {scale}", same))
            started = time.time()
            score(source, scale, pair, frozenset(p["unit"] for p in pairs[-10:]))
            print(f"[INFO] size control, one pair at {scale}: {time.time() - started:.1f} s on one core")
    table = pd.DataFrame(results, columns=["result", "identical"])
    pilot.write_table(table, out / "summary/positive_control.tsv")
    print(table.to_string(index=False))
    if not table["identical"].all():
        sys.exit("[ERROR] POSITIVE CONTROL FAILED")
    print("[INFO] POSITIVE CONTROL PASSED")


# ── control for the size of the pool ─────────────────────────────────────────

def size_control_files(source, pairs):
    return [path for scale in yaml.safe_load(RUNS.read_text())["size_control_scales"]
            for path in (pilot.pool_file(source, scale), *(pilot.pair_file(source, scale, p) for p in pairs))]


def draw(units, n, seed):
    """n of the units at random; the order of ``units`` does not matter."""
    return frozenset(map(str, np.random.default_rng(seed).choice(sorted(units), n, replace=False)))


@lru_cache(maxsize=2)
def pool(source, scale):
    """The pool of the finished run, the table of sample units and the KNN settings; kept by each worker."""
    return (pd.read_csv(pilot.pool_file(source, scale), sep="\t"), read_sample_units(pilot.UNITS),
            yaml.safe_load((ROOT / "config/config.yaml").read_text())["knn_empirical_pvalue"])


def score(source, scale, pair, removed):
    """KNN p-values of one pair against the finished run's pool without ``removed`` and its own accession.

    The same steps as prepare_background in compute_knn_empirical_pvalue.py, without its audit.
    """
    table, units, knn = pool(source, scale)
    table, _ = exclude_units(table, units, {*removed, pair["unit"]})
    complete = table[BACKGROUND_COLUMNS].replace([np.inf, -np.inf], np.nan).notna().all(axis=1)
    background = derive_scores(table.loc[complete, BACKGROUND_COLUMNS].reset_index(drop=True), knn["derive_scores"])
    query = derive_scores(pilot.read_pair(pilot.pair_file(source, scale, pair), pair), knn["derive_scores"])
    with contextlib.redirect_stdout(io.StringIO()):
        return compute_knn_pvalues(query, background, dynamic_k(len(background), knn["knn_k"]), 1,
                                   knn["score_columns"], None)


def rates(frame, keys):
    """Share of the finite p-values at or below each threshold, per metric."""
    rows = []
    for column in (c for c in frame.columns if c.endswith(SUFFIX)):
        values = frame[column].to_numpy(dtype=float)
        values = values[np.isfinite(values)]
        for limit in THRESHOLDS:
            rows.append({**keys, "metric": column.removesuffix(SUFFIX), "threshold": limit, "n_finite": len(values),
                         "rate": float((values <= limit).mean()) if len(values) else np.nan})
    return rows


def control_task(source, scale, pair, seed, removed, stop):
    if time.time() > stop:
        return None
    return rates(score(source, scale, pair, removed), dict(draw=seed, scale=scale, pair_id=pair["pair_id"]))


def size_control(settings, pairs, everyone, source, cores, max_seconds):
    """All draws in the order of their seeds. A draw that the time limit cuts short is left out as a whole."""
    out, stop = Path(settings["outdir"]), time.time() + max_seconds
    config, units = yaml.safe_load(RUNS.read_text()), {p["unit"] for p in everyone}
    seeds, scales = config["size_control_seeds"], config["size_control_scales"]
    clean = {p["unit"] for p in pairs}
    draws = {seed: draw(units, len(units) - len(clean), seed) for seed in seeds}
    with guarded(settings, source):
        done = Parallel(n_jobs=cores, batch_size=1)(
            delayed(control_task)(source, scale, pair, seed, draws[seed], stop)
            for seed in seeds for scale in scales for pair in pairs)
        size = len(scales) * len(pairs)
        parts = {seed: done[i * size:(i + 1) * size] for i, seed in enumerate(seeds)}
        complete = [seed for seed in seeds if all(part is not None for part in parts[seed])]
        pilot.write_table(pd.DataFrame([dict(
            draw=seed, complete=seed in complete, n_shared_with_drop10=len(draws[seed] - clean),
            removed=",".join(sorted(draws[seed]))) for seed in seeds]), out / "summary/draws.tsv")
        if not complete:
            raise RuntimeError("the time limit left no complete draw")
        pilot.write_table(pd.DataFrame([row for seed in complete for part in parts[seed] for row in part]),
                          out / "summary/size_control.tsv")
    print(f"[INFO] {len(complete)} of {len(seeds)} draws complete")


# ── read-outs ────────────────────────────────────────────────────────────────

def read_run(out, pairs, chrom_bp):
    """Per-pair p-value shares and per-pair coverage of one finished stage C."""
    shares = [row for scale in READOUT_SCALES for p in pairs for row in rates(
        pd.read_csv(pilot.pair_file(out, scale, p, "knn_enriched", "knn_empirical_pvalue"), sep="\t"),
        dict(scale=scale, pair_id=p["pair_id"]))]
    coverage = {p["pair_id"]: union_stats(pd.read_csv(pilot.union_file(out, p), sep="\t"), chrom_bp)["coverage"]
                for p in pairs}
    return pd.DataFrame(shares), pd.Series(coverage, dtype=float)


def statistics(values):
    return {"median": float(values.median()), "sd": float(values.std(ddof=1)), "max": float(values.max()),
            f"pairs>={HIGH:.2f}": float((values >= HIGH).sum())}


def share_statistics(table, pair_ids):
    """{(threshold, scale, metric, statistic): value} over the given pairs."""
    table = table[table["pair_id"].isin(pair_ids)]
    return {(limit, scale, metric, name): value
            for (limit, scale, metric), group in table.groupby(["threshold", "scale", "metric"], sort=False)
            for name, value in statistics(group["rate"]).items()}


def comparison(runs, sets, control=None):
    """The one table of read-outs.

    ``runs`` maps before, drop10 and drop10_h1410 to the results of read_run, ``sets`` a name to (pair ids, runs
    compared on them). ``control`` holds the shares of the size control. The clean pool is drop10.
    """
    rows = []
    for name, (ids, compared) in sets.items():
        found = {run: share_statistics(runs[run][0], ids) for run in compared}
        drawn = [] if control is None else [
            share_statistics(part, ids) for _, part in control.groupby("draw", sort=False)]
        for key in found["before"]:
            limit, scale, metric, statistic = key
            row = dict(pairs=name, readout=f"share p<={limit}", scale=scale, metric=metric, statistic=statistic,
                       **{run: found[run][key] for run in compared})
            if drawn:
                values = np.array([d[key] for d in drawn])
                row.update(draws_min=values.min(), draws_median=np.median(values), draws_max=values.max(),
                           draws_below=int((values < row["drop10"]).sum()),
                           draws_equal=int((values == row["drop10"]).sum()), n_draws=len(values))
            rows.append(row)
        covered = {run: runs[run][1].loc[ids] for run in compared}
        numbers = {run: {k: v for k, v in statistics(c).items() if not k.startswith("pairs")} | c.to_dict()
                   for run, c in covered.items()}
        rows += [dict(pairs=name, readout="coverage", scale="all", metric="union", statistic=statistic,
                      **{run: numbers[run][statistic] for run in compared}) for statistic in numbers["before"]]
    columns = ["pairs", "readout", "scale", "metric", "statistic", "before", "drop10", "drop10_h1410"]
    table = pd.DataFrame(rows)
    return table[[*columns, *(c for c in table.columns if c.startswith(("draws", "n_draws")))]]


def compare():
    settings, clean, _, source, _ = load_run("drop10")
    sensitivity, fewer, *_ = load_run("drop10_h1410")
    control = Path(load_run("size_control")[0]["outdir"]) / "summary"
    draws = control / "size_control.tsv"            # without it the table has no columns on random draws
    folders = {"before": (source, clean), "drop10": (settings["outdir"], clean),
               "drop10_h1410": (sensitivity["outdir"], fewer)}
    runs = {name: read_run(out, pairs, settings["chrom_bp"]) for name, (out, pairs) in folders.items()}
    ids, ids_fewer = ([p["pair_id"] for p in pairs] for pairs in (clean, fewer))
    table = comparison(runs, {str(len(ids)): (ids, ["before", "drop10"]),
                              str(len(ids_fewer)): (ids_fewer, ["before", "drop10", "drop10_h1410"])},
                       pd.read_csv(draws, sep="\t") if draws.exists() else None)
    pilot.write_table(table, control / "comparison.tsv")
    print(table.to_string(index=False, float_format=lambda value: f"{value:.4g}", na_rep="-"))
    print("[INFO] The pooled share of p <= 0.05 is near 5% by construction and is no evidence of improvement; "
          "read the spread between pairs. No read-out may be added to this table after the results are known.")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["prepare", "positive-control", "final", "size-control", "compare"])
    parser.add_argument("runs", nargs="*", help="runs of config/hc04_a01_clean_pool.yaml, for prepare and final")
    parser.add_argument("--cores", type=int, default=4, help="Snakemake cores, or processes of size-control")
    parser.add_argument("--max-seconds", type=int, default=1200, help="size-control starts nothing new after this")
    args = parser.parse_args(argv)
    known = {"prepare": ("positive_control", "drop10", "drop10_h1410", "size_control"),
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
