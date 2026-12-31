#!/usr/bin/env python3
"""Which replicate pairs of other species may join the cotton null background; the rule is `admission` in the plan.

  check RUN      login node: the run is finished, its window tables are whole, and the output folder is free
  prepare RUN    login node: check, then the new folder OUT_admission with a clone of HEAD
  run RUN        compute node: test every pair alone, then cotton against cotton with all pairs that passed
With --attempt N, after a failed job, the folder is OUT_admission_N. SUCCESS.json in it is written last; a folder without
it holds no result.

One pair C at a time is added to a cotton background and every cotton pair is scored without its own unit, once with
and once without C. The cotton pairs, treated the same way, are the yardstick. docs/multispecies_background.md has the
rule. The run itself is only read.
"""
import argparse
import contextlib
from functools import lru_cache
import io
import json
import os
from pathlib import Path
import re
import socket

from joblib import Parallel, delayed
import numpy as np
import pandas as pd
import yaml

import hc04_a01_rerun as rerun
import multispecies_background as ms
from compute_knn_empirical_pvalue import (
    BACKGROUND_COLUMNS, _knn_query_chunk, derive_scores, finite_covariates, scaled_features)
from knn_background import dynamic_k, exclude_units, read_sample_units, sha256

pilot = ms.pilot
P, KEYS = 0.05, rerun.WINDOW_KEYS
# "matched" decides. "ordered" is the rule as first written, in which a foreign pair joins 20 cotton pairs and a cotton
# pair only 19; it is reported beside the other one.
DESIGNS = ("matched", "ordered")
BLOCK = 500             # query windows at a time, for the memory
SUCCESS = "SUCCESS.json"
VERDICT = {"pass": "通过", "fail": "不通过", "not_used": "几乎不被用到", "not_estimable": "数据太少，无法判断"}


# ── one background ───────────────────────────────────────────────────────────

@lru_cache(maxsize=8)
def read_table(path):
    return pd.read_csv(path, sep="\t", dtype={"chrom": str})        # numbers are read as the KNN step reads them


def score(folder, scale, query, removed, added, tracked, knn):
    """p-values of one cotton pair against one background, and what the tracked pairs give to its neighbours.

    ``query``: (pair_id, path of its windows, its unit). ``removed``: units that leave the pool besides the unit of the
    query. ``added``: pairs of other species in the pool. ``split``: at how many query windows, for each metric, equal
    values lie on both sides of the edge of the most extreme 5% and 1%.
    """
    pool, units = read_table(str(Path(folder) / f"pool/{scale}.tsv")), read_sample_units(Path(folder) / "sample_units.tsv")
    table, _ = exclude_units(pool[pool["reference"] | pool["pair_id"].isin(added)], units, {query[2], *removed})
    table = table[ms.complete_rows(table)].reset_index(drop=True)
    background = derive_scores(table[BACKGROUND_COLUMNS], knn["derive_scores"])
    windows = derive_scores(read_table(query[1]), knn["derive_scores"])
    usable, k = np.flatnonzero(finite_covariates(windows)), dynamic_k(len(background), knn["knn_k"])
    with contextlib.redirect_stdout(io.StringIO()):
        features = scaled_features(background, background), scaled_features(windows.iloc[usable], background)
    metrics = knn["score_columns"]
    scores = [background[metric].to_numpy() for metric in metrics]
    values = [windows[metric].to_numpy(dtype=float) for metric in metrics]
    codes, names = pd.factorize(table["pair_id"])
    n5, n1 = max(1, k // 20), max(1, k // 100)
    p = np.full((len(windows), len(metrics)), np.nan)
    used = np.zeros(len(table), dtype=np.int64)
    extreme, split = np.zeros((2, len(metrics), len(names))), np.zeros((2, len(metrics)), dtype=np.int64)
    for start in range(0, len(usable), BLOCK):
        rows = usable[start:start + BLOCK]
        _, neighbours = _knn_query_chunk(features[1][start:start + BLOCK], features[0], k)
        if tracked:
            used += np.bincount(neighbours.ravel(), minlength=len(table))
        for m, (known, value) in enumerate(zip(scores, values)):
            found, own = known[neighbours], value[rows]
            p[rows, m] = np.where(np.isfinite(own), ((found >= own[:, None]).sum(axis=1) + 1) / (k + 1), np.nan)
            if tracked:
                ordered = np.partition(found, (k - n5, k - n1), axis=1)
                for e, size in enumerate((n5, n1)):
                    counts, shared = extreme_counts(found, codes[neighbours], ordered[:, k - size], size, len(names))
                    extreme[e, m] += counts
                    split[e, m] += shared
    names = list(names)
    return dict(k=k, n=len(table), p=p, split=split, queries=len(usable), slots=len(usable) * np.array([k, n5, n1]), pairs={
        name: dict(pool=int((codes == names.index(name)).sum()), used=used[codes == names.index(name)],
                   e5=extreme[0, :, names.index(name)], e1=extreme[1, :, names.index(name)]) for name in tracked})


def extreme_counts(found, owners, edge, size, n_owners):
    """How many of the ``size`` largest values of every row belong to each owner, summed over the rows.

    ``edge`` is the size-th largest value of a row. If more values equal it than places are left, each of them gets an
    equal part of these places. Whole numbers are summed first and the rows in their order, so the order of the
    background cannot change even the last digit. Also returns the number of rows with such a tie.
    """
    rows, columns = np.nonzero(found >= edge[:, None])
    owner, above = owners[rows, columns], found[rows, columns] > edge[rows]
    n_above = np.bincount(rows[above], minlength=len(found))
    n_equal = np.bincount(rows[~above], minlength=len(found))
    places = size - n_above
    shared = np.flatnonzero(places < n_equal)
    whole = above | (places == n_equal)[rows]
    counts = np.bincount(owner[whole], minlength=n_owners).astype(float)
    if len(shared):
        line = np.full(len(found), -1)
        line[shared] = np.arange(len(shared))
        rest = ~whole
        equal = np.bincount(line[rows[rest]] * n_owners + owner[rest], minlength=len(shared) * n_owners)
        for part, row in zip(equal.reshape(len(shared), n_owners), shared):
            counts += part * places[row] / n_equal[row]
    return counts, len(shared)


# ── one candidate ────────────────────────────────────────────────────────────

def ratio(a, b):
    return a / b if b else np.nan


def compare(trials, metrics, overlap):
    """Rows per metric of one candidate at one scale. ``trials``: (without C, with C, the record of C) of every query.

    Counts are summed over the queries before dividing. One window of C is a neighbour of many query windows, and
    neighbouring windows overlap, so the number of neighbours says little about the precision. ``independent`` is
    (sum w)^2 / sum w^2 over the windows of C, w being how often a window is used, divided by the overlap.
    """
    slots = sum(after["slots"] for _, after, _ in trials)
    used = sum(own["used"] for _, _, own in trials)
    share, pool = used.sum() / slots[0], np.mean([own["pool"] / after["n"] for _, after, own in trials])
    independent = ratio(float(used.sum()) ** 2, float((used.astype(float) ** 2).sum())) / overlap if used.any() else 0.0
    rows, queries = [], sum(after["queries"] for _, after, _ in trials)
    for m, metric in enumerate(metrics):
        pairs = [(before["p"][:, m], after["p"][:, m]) for before, after, _ in trials]
        pairs = [(b[np.isfinite(b)], a[np.isfinite(b)]) for b, a in pairs]      # finite in both or in none
        small = [(b <= P, a <= P) for b, a in pairs]
        change = np.array([a.mean() - b.mean() for b, a in small])
        before, after = (np.concatenate(side) for side in zip(*small))
        e5, e1 = (sum(own[e][m] for _, _, own in trials) / slots[i] for e, i in (("e5", 1), ("e1", 2)))
        rows.append(dict(
            metric=metric, queries=len(trials), pool_share=pool, neighbour_share=share, use=share / pool,
            split5=sum(after["split"][0, m] for _, after, _ in trials) / queries,
            split1=sum(after["split"][1, m] for _, after, _ in trials) / queries,
            expected_extreme=P * independent, error_log2_E5=log2_error(P * independent),
            extreme5_share=e5, extreme1_share=e1, E5=ratio(e5, share), E1=ratio(e1, share),
            mean_change=change.mean(), mean_abs_change=np.abs(change).mean(),
            lost=ratio((before & ~after).sum(), before.sum()), gained=ratio((after & ~before).sum(), after.sum())))
    return rows


def log2_error(n):
    """Approximate standard error of log2 of a count with mean ``n``."""
    return 1 / (np.log(2) * np.sqrt(n)) if n > 0 else np.inf


def distance_from_one(ratios):
    """|log2 E5|. E5 = 0 means that C never gives an extreme value; that is infinitely too quiet, not a missing value."""
    ratios = np.asarray(ratios, dtype=float)
    with np.errstate(divide="ignore"):
        return np.abs(np.log2(ratios))


def decide(readouts, rule, metrics):
    """One row per design and candidate, with the limits that the cotton pairs set.

    S and the change are means over all readouts; with one of its values missing, the mean is missing. Whether
    they keep within the limits is given for every candidate, also for one that is not judged by them.
    """
    wanted, rows = {(scale, metric) for scale in rule["scales"] for metric in metrics}, []
    for (design, pair, reference), own in readouts.groupby(["design", "pair_id", "reference"], sort=False):
        got = own.set_index(["scale", "metric"])
        if got.index.has_duplicates or not set(got.index) <= wanted:
            raise ValueError(f"{pair}: readouts that are not part of the rule")
        undefined = got.index[got[["E5", "mean_abs_change"]].isna().any(axis=1)]
        missing = sorted((wanted - set(got.index)) | set(undefined))
        whole = set(own["scale"]) == set(rule["scales"])
        by_scale = own.drop_duplicates("scale")
        rows.append(dict(
            design=design, pair_id=pair, species=own["species"].iloc[0], reference=reference,
            S=np.nan if missing else distance_from_one(own["E5"]).mean(),
            change=np.nan if set(got.index) != wanted else own["mean_abs_change"].to_numpy().mean(),
            use=by_scale["use"].to_numpy().mean() if whole else np.nan,
            expected_extreme=by_scale["expected_extreme"].to_numpy().min() if whole else np.nan,
            missing=",".join(f"{scale}:{metric}" for scale, metric in missing)))
    table = pd.DataFrame(rows)
    table["error_log2_E5"] = table["expected_extreme"].map(log2_error)
    enough = table["missing"].eq("") & table["expected_extreme"].ge(rule["min_expected_extreme"])
    for _, own in table.groupby("design"):
        cotton = own[own["reference"]]
        if len(cotton) != rule["cotton_pairs"]:
            raise ValueError(f"the rule needs {rule['cotton_pairs']} cotton pairs, not {len(cotton)}")
        if not enough[cotton.index].all():
            raise ValueError("the yardstick cannot be estimated; readouts are missing or too few independent windows for "
                             + ", ".join(cotton.loc[~enough[cotton.index], "pair_id"]))
        for name in ("S", "change"):
            limit = np.sort(cotton[name])[rule["pass_rank"] - 1]
            if not np.isfinite(limit):
                raise ValueError(f"the yardstick cannot be estimated: the limit of {name} is not finite")
            table.loc[own.index, f"{name}_limit"] = limit
    for name in ("S", "change"):
        within = np.where(table[name] <= table[f"{name}_limit"], "yes", "no")
        table[f"{name}_within"] = np.where(table[name].isna(), "unknown", within)

    def verdict(row):
        if row["use"] < rule["min_use"]:
            return "not_used", f"使用率低于 {rule['min_use']}"
        if row["missing"]:
            return "not_estimable", f"缺少读数 {row['missing']}"
        if row["expected_extreme"] < rule["min_expected_extreme"]:
            return "not_estimable", f"预期独立窗口数低于 {rule['min_expected_extreme']}"
        over = [text for name, text in (("S", "S"), ("change", "比例变化")) if row[f"{name}_within"] != "yes"]
        return ("fail", f"{'、'.join(over)}超过上限") if over else ("pass", "")
    table[["verdict", "reason"]] = [verdict(row) for _, row in table.iterrows()]
    return table


# ── all candidates ───────────────────────────────────────────────────────────

def trial_plan(cotton, foreign):
    """{design: {candidate: [(query, removed cotton pair or None, C is added)]}}.

    A cotton candidate C is absent in the background without it; the background with it lacks only the query. To give a
    foreign pair the same size of background, every query also loses the cotton pair after it in the manifest.
    """
    after = dict(zip(cotton, [*cotton[1:], cotton[0]]))
    own = {c: [(q, c, False) for q in cotton if q != c] for c in cotton}
    return {"matched": {**own, **{f: [(q, after[q], True) for q in cotton] for f in foreign}},
            "ordered": {**own, **{f: [(q, None, True) for q in cotton] for f in foreign}}}


def backgrounds(candidate, trial):
    """The two backgrounds of a trial as (removed cotton pair, added pair): without and with the candidate."""
    _, removed, added = trial
    return (removed, None), ((removed, candidate) if added else (None, None))


def judge_candidates(folder, pairs, paths, rule, knn, cores, production):
    """Rows per design, candidate, scale and metric. ``pairs``: rows of the manifest; ``paths``: {(scale, pair): file}.

    ``production(scale, pair)`` reads the p-values of the finished cotton run, which must come out again.
    """
    pool_pairs = {p["pair_id"]: p for p in pairs}
    cotton = [i for i, p in pool_pairs.items() if p["reference"]]
    foreign = [i for i in pool_pairs if i not in cotton]
    plan = trial_plan(cotton, foreign)
    wanted = {}                 # {(scale, query, removed, added): candidates to track}
    for scale in rule["scales"]:
        for candidates in plan.values():
            for candidate, trials in candidates.items():
                for trial in trials:
                    without, with_it = backgrounds(candidate, trial)
                    wanted.setdefault((scale, trial[0], *without), set())
                    wanted.setdefault((scale, trial[0], *with_it), set()).add(candidate)
        for query in cotton:    # the backgrounds of the finished cotton run
            wanted.setdefault((scale, query, None, None), set())

    def job(key):
        scale, query, removed, added = key
        return delayed(score)(folder, scale, (query, str(paths[scale, query]), pool_pairs[query]["unit"]),
                              [pool_pairs[removed]["unit"]] if removed else [], [added] if added else [],
                              sorted(wanted[key]), knn)
    done = dict(zip(wanted, Parallel(n_jobs=cores, batch_size=1)(job(key) for key in wanted)))
    print(f"[INFO] {len(done)} backgrounds scored", flush=True)
    for scale in rule["scales"]:
        for query in cotton:
            check_production(read_table(str(paths[scale, query])), done[scale, query, None, None]["p"],
                             production(scale, pool_pairs[query]), knn["score_columns"], f"{scale} {query}")
    print(f"[INFO] the p-values of the finished cotton run came out again for {len(cotton)} pairs, all windows", flush=True)
    rows = []
    for design, candidates in plan.items():
        for candidate, trials in candidates.items():
            for scale in rule["scales"]:
                found = []
                for trial in trials:
                    before, after = (done[(scale, trial[0], *b)] for b in backgrounds(candidate, trial))
                    found.append((before, after, after["pairs"][candidate]))
                rows += [dict(design=design, pair_id=candidate, species=pool_pairs[candidate]["species"],
                              reference=candidate in cotton, scale=scale, **row)
                         for row in compare(found, knn["score_columns"], overlap(paths[scale, candidate]))]
    return pd.DataFrame(rows)


def check_production(query, p, enriched, metrics, label):
    """Every window of both tables once, and the same p-values or none at the same windows."""
    columns = [f"{m}_empirical_pvalue" for m in metrics]
    ours = pd.concat([query[KEYS].reset_index(drop=True), pd.DataFrame(p, columns=columns)], axis=1)
    theirs = enriched[[*KEYS, *columns]].astype({"chrom": str})
    if ours.duplicated(KEYS).any() or theirs.duplicated(KEYS).any():
        raise RuntimeError(f"{label}: a window occurs twice")
    both = ours.merge(theirs, on=KEYS, how="outer", suffixes=("", "_finished"), indicator=True)
    if not both["_merge"].eq("both").all() or not np.allclose(
            both[columns], both[[f"{c}_finished" for c in columns]], rtol=0, atol=1e-12, equal_nan=True):
        raise RuntimeError(f"{label}: these windows or p-values differ from the finished cotton run")


def overlap(path):
    """Windows that cover one position: window size over step."""
    table = read_table(str(path))
    size = (table["window_end"] - table["window_start"]).median()
    return max(1.0, size / table.groupby("chrom")["window_start"].diff().median())


def together(folder, pairs, paths, passed, scales, knn, cores):
    """p <= 0.05 shares of the cotton pairs, all windows, against cotton alone and cotton with all pairs that passed."""
    cotton = [p for p in pairs if p["reference"]]
    keys = [(scale, p, added) for scale in scales for p in cotton for added in ([], passed)]
    done = Parallel(n_jobs=cores, batch_size=1)(
        delayed(score)(folder, scale, (p["pair_id"], str(paths[scale, p["pair_id"]]), p["unit"]), [], added, [], knn)
        for scale, p, added in keys)
    rows = []
    for (scale, p, added), found in zip(keys, done):
        for m, metric in enumerate(knn["score_columns"]):
            values = found["p"][:, m]
            rows.append(dict(scale=scale, metric=metric, background="cotton_and_passed" if added else "cotton_only",
                             pair_id=p["pair_id"], n_background=found["n"], k=found["k"],
                             share=(values[np.isfinite(values)] <= P).mean()))
    shares = pd.DataFrame(rows)
    groups = shares.groupby(["scale", "metric", "background"], sort=False)["share"]
    table = groups.agg(median="median", sd="std", min="min", max="max")
    table["sd/median"] = table["sd"] / table["median"]
    table["iqr/median"] = (groups.quantile(0.75) - groups.quantile(0.25)) / table["median"]
    return shares, table.reset_index()


# ── a run ────────────────────────────────────────────────────────────────────

def folder_of(run, attempt=1):
    return Path(f"{run['outdir']}_admission" + (f"_{attempt}" if attempt > 1 else ""))


def tables_of(groups, scales):
    return {(scale, p["pair_id"]): pilot.pair_file(g.out, scale, p) for scale in scales for g in groups for p in g.pairs}


def check_folder(run, attempt):
    """A new folder every time. A second attempt needs a first one, and none may have succeeded."""
    done = [str(folder) for folder in (folder_of(run, n) for n in range(1, 100)) if (folder / SUCCESS).exists()]
    if done:
        raise FileExistsError(f"already finished: {done[0]}")
    if os.path.lexists(folder_of(run, attempt)):
        raise FileExistsError(f"output folder already exists: {folder_of(run, attempt)}; if its job has ended without "
                              f"{SUCCESS}, use --attempt {attempt + 1}")
    if attempt > 1 and not folder_of(run, attempt - 1).is_dir():
        raise FileNotFoundError(f"there is no attempt {attempt - 1}")


def check_final(outdir):
    """The scheduler's own record says that the last job `final` of the run succeeded."""
    jobs = [line.split("\t") for line in (outdir / "logs/dsub/submitted.tsv").read_text().splitlines()]
    ids = [job[0] for job in jobs if job[1] == "final"]
    log = outdir / f"logs/dsub/final_{ids[-1]}.log" if ids else None
    if not log or not log.is_file() or not re.search(r"^\s*EXIT_CODE:\s+0\s*$", log.read_text(errors="replace"), re.M):
        raise RuntimeError(f"{outdir} is incomplete: the job final has no record of success")


def check_table(group, scale, pair, counted):
    """The window table is whole. ``counted``: its row in summary/pool_composition.tsv, which `final` wrote.

    The windows that pass the filters are not known from the genome alone. They are in the table of the covariates, which
    was written before the metrics were merged, and in the table of the p-values, written after; both must hold the same
    windows. Start and end follow from the number of the window.
    """
    path = pilot.pair_file(group.out, scale, pair)
    frame = ms.read_windows(group, scale, pair).astype({"chrom": str})
    scored = rerun.read_enriched(group.out, scale, pair).astype({"chrom": str})
    before = pd.read_csv(pilot.pair_file(group.out, scale, pair, "covariates"), sep="\t", dtype={"chrom": str})
    if (len(frame), int(ms.complete_rows(frame).sum())) != (counted["windows"], counted["complete"]):
        raise ValueError(f"not the number of windows that the job final counted: {path}")
    keys = pd.MultiIndex.from_frame(frame[KEYS])
    others = [pd.MultiIndex.from_frame(table.assign(comparison=pair["pair_id"])[KEYS]) for table in (scored, before)]
    if keys.has_duplicates or any(o.has_duplicates or len(o) != len(keys) or not keys.isin(o).all() for o in others):
        raise ValueError(f"a window is missing, or there twice: {path}")
    size, step = (scored[column].iloc[0] for column in ("window_size_bp", "step_size_bp"))
    end = np.minimum(frame["window_start"] + size, frame["chrom"].map(group.lengths))
    if not (frame["window_start"].eq(frame["window_id"] * step) & frame["window_end"].eq(end)).all():
        raise ValueError(f"window positions that do not fit their numbers: {path}")


def check_source(run, groups):
    """Raises if the run is not finished or one of the tables is not whole."""
    outdir = Path(run["outdir"])
    if not outdir.is_dir():
        raise FileNotFoundError(f"{outdir} is incomplete: there is no such folder")
    wanted = [outdir / name for name in ("sample_units.tsv", "summary/pool_composition.tsv", "logs/dsub/submitted.tsv")]
    wanted += tables_of(groups, pilot.SCALES).values()
    missing = [str(path) for path in wanted if not path.is_file() or not path.stat().st_size]
    if missing:
        raise FileNotFoundError(f"{outdir} is incomplete: {len(missing)} of {len(wanted)} files are missing, "
                                f"the first is {missing[0]}")
    if all(group.species == run["reference_species"] for group in groups):
        raise ValueError("this run has no pair of another species")
    if not any(group.finished for group in groups):
        raise ValueError("this run has no finished cotton run to compare the p-values with")
    check_final(outdir)
    counted = pd.read_csv(wanted[1], sep="\t").set_index(["scale", "pair_id"])
    for scale in run["admission"]["scales"]:
        for group in groups:
            for pair in group.pairs:
                check_table(group, scale, pair, counted.loc[(scale, pair["pair_id"])])


def write_pools(folder, tables, scale):
    """The windows of cotton as they are, and of every other pair what production lets into the pool if it is alone."""
    cotton = [(pair, frame) for pair, frame in tables if pair["reference"]]
    species = cotton[0][0]["species"]
    parts = [frame.assign(species=species, pair_id=pair["pair_id"]) for pair, frame in cotton]
    for pair, frame in tables:
        if not pair["reference"]:
            pool, _ = ms.balanced_pool([*cotton, (pair, frame)], species)
            parts.append(pool[pool["pair_id"] == pair["pair_id"]])
    pool = pd.concat(parts, ignore_index=True).drop(columns="independence_group", errors="ignore")
    ids = [pair["pair_id"] for pair, _ in cotton]
    pilot.write_table(pool.assign(reference=pool["pair_id"].isin(ids)), folder / f"pool/{scale}.tsv")


def publish(out, work):
    """Move the results into the folder, the verdicts near the end, and write the marker of success last."""
    late = ["summary.md", "verdicts.tsv"]
    names = [*sorted(path.name for path in work.iterdir() if path.name not in late), *late]
    sums = {name: sha256(work / name) for name in names if (work / name).is_file()}
    for name in names:
        os.rename(work / name, out / name)
    work.rmdir()
    temporary = out / f".{SUCCESS}"
    temporary.write_text(json.dumps({"job": os.environ.get("CCS_JOB_ID"), "sha256": sums}, indent=1) + "\n")
    os.rename(temporary, out / SUCCESS)


def run_admission(run, groups, attempt=1):
    out, rule, cores = folder_of(run, attempt), run["admission"], run["admission"]["cores"]
    work = out / "unfinished"
    work.mkdir()                # fails if a job already ran in this folder
    if (out / SUCCESS).exists():
        raise FileExistsError(f"already finished: {out}")
    knn = yaml.safe_load((ms.ROOT / "config/config.yaml").read_text())["knn_empirical_pvalue"]
    pairs = [{**p, "reference": g.species == run["reference_species"]} for g in groups for p in g.pairs]
    paths = tables_of(groups, rule["scales"])
    finished = next(g for g in groups if g.finished)
    composition = Path(run["outdir"]) / "summary/pool_composition.tsv"
    inputs = [Path(run["outdir"]) / "sample_units.tsv", composition, *paths.values(), *(
        pilot.pair_file(finished.before, scale, p, "knn_enriched", "knn_empirical_pvalue")
        for scale in rule["scales"] for p in finished.pairs)]
    before = {str(path): sha256(path) for path in inputs}
    check_source(run, groups)
    units = read_sample_units(inputs[0])
    if any({units.get(p["sample_a"]), units.get(p["sample_b"])} != {p["unit"]} for p in pairs):
        raise ValueError("the units of the run are not the units of its manifest")
    cotton = [p["unit"] for p in pairs if p["reference"]]
    if len(set(cotton)) != len(cotton) or set(cotton) & {p["unit"] for p in pairs if not p["reference"]}:
        raise ValueError("every cotton pair must be a unit of its own")
    (work / "sample_units.tsv").write_bytes(inputs[0].read_bytes())
    for scale in rule["scales"]:
        write_pools(work, [({**p, "reference": g.species == run["reference_species"]}, ms.read_windows(g, scale, p))
                           for g in groups for p in g.pairs], scale)
    readouts = judge_candidates(work, pairs, paths, rule, knn, cores,
                                lambda scale, pair: rerun.read_enriched(finished.before, scale, pair))
    pilot.write_table(readouts, work / "readouts.tsv")
    verdicts = decide(readouts, rule, knn["score_columns"])
    pilot.write_table(verdicts, work / "verdicts.tsv")
    mine = verdicts[verdicts["design"].eq("matched") & ~verdicts["reference"]]
    passed, joint = mine.loc[mine["verdict"].eq("pass"), "pair_id"].tolist(), None
    if passed:
        shares, joint = together(work, pairs, paths, passed, rule["scales"], knn, cores)
        pilot.write_table(shares, work / "together_shares.tsv")
        pilot.write_table(joint, work / "together.tsv")
    if {str(path): sha256(path) for path in inputs} != before:
        raise RuntimeError("the input tables changed while this job ran")
    pilot.write_table(pd.DataFrame(before.items(), columns=["path", "sha256"]), work / "inputs.tsv")
    text = summary(run, verdicts, readouts, joint)
    (work / "summary.md").write_text(text)
    publish(out, work)
    print(text)


def markdown(frame):
    rows = [frame.columns, ["---"] * frame.shape[1], *frame.itertuples(index=False)]
    return "\n".join("| " + " | ".join(map(str, row)) + " |" for row in rows)


def summary(run, verdicts, readouts, joint):
    """The result in Chinese."""
    rule, parts = run["admission"], []
    foreign = verdicts[~verdicts["reference"]].set_index(["design", "pair_id"])
    ids = foreign.loc["matched"].index
    passed = [i for i in ids if foreign.loc[("matched", i), "verdict"] == "pass"]
    parts.append(f"# 外来配对能否进入棉花背景\n\n**结论：{len(ids)} 对里有 {len(passed)} 对通过"
                 + (f"：{'、'.join(passed)}。**" if passed else "。背景池只用棉花，不再做合并比较。**"))
    first = foreign.loc["matched"].iloc[0]
    def shown(row, name, factor):
        within = row[f"{name}_within"]
        return "算不出" if within == "unknown" else f"{row[name] * factor:.3f}（{'未超' if within == 'yes' else '超过'}）"
    rows = [{"配对": i, "物种": r["species"], "S": shown(r, "S", 1), "p<=0.05 比例变化（百分点）": shown(r, "change", 100),
             "使用率": f"{r['use']:.2f}", "极端 5% 预期独立窗口数": f"{r['expected_extreme']:.1f}",
             "判定": VERDICT[r["verdict"]], "理由": r["reason"], "原规则判定": VERDICT[foreign.loc[("ordered", i), "verdict"]]}
            for i, r in foreign.loc["matched"].iterrows()]
    parts.append(markdown(pd.DataFrame(rows)))
    parts.append(f"上限来自棉花自己，取 {rule['cotton_pairs']} 对中第 {rule['pass_rank']} 小的值：S 不超过 "
                 f"{first['S_limit']:.3f}，比例变化不超过 {first['change_limit'] * 100:.3f} 个百分点。使用率低于 "
                 f"{rule['min_use']} 记为“{VERDICT['not_used']}”，预期独立窗口数低于 {rule['min_expected_extreme']} 记为"
                 f"“{VERDICT['not_estimable']}”。“原规则”是背景大小没有配平的版本，只作对照。"
                 "S 和比例变化后面的括号说明是否超过上限，与判定无关：没有判“不通过”的配对也可能超过。")
    cotton = verdicts[verdicts["reference"] & verdicts["design"].eq("matched")]
    parts.append("棉花自己的值（中位数，范围）：" + "；".join(
        f"{label} {cotton[c].median() * f:.3f}（{cotton[c].min() * f:.3f} 到 {cotton[c].max() * f:.3f}）"
        for c, label, f in (("S", "S", 1), ("change", "比例变化", 100), ("use", "使用率", 1),
                            ("expected_extreme", "预期独立窗口数", 1),
                            ("error_log2_E5", "单个 log2 E5 的近似标准误", 1))) + "。")
    ties = readouts[readouts["design"].eq("matched")].groupby("metric", sort=False)[["split5", "split1"]].max() * 100
    parts.append("在极端 5% 和 1% 的边界上有并列值的查询窗口，各候选和尺度中的最大比例（%）；并列值平分剩余名额：" + "；".join(
        f"{metric} {row['split5']:.2f} 和 {row['split1']:.2f}" for metric, row in ties.iterrows()) + "。")
    e5 = readouts[readouts["design"].eq("matched") & ~readouts["reference"]].copy()
    e5["列"] = e5["scale"] + " " + e5["metric"]
    wide = e5.pivot(index="pair_id", columns="列", values="E5").loc[ids, list(dict.fromkeys(e5["列"]))]
    parts.append("极端 5% 富集 E5（1 表示与棉花一样，大于 1 偏吵，小于 1 偏静）：\n\n"
                 + markdown(wide.map("{:.2f}".format).rename_axis("配对").reset_index()))
    if joint is not None:
        shown = joint.assign(**{c: joint[c].mul(100).map("{:.2f}".format) for c in ("median", "min", "max")},
                             **{c: joint[c].map("{:.3f}".format) for c in ("sd/median", "iqr/median")}).drop(columns="sd")
        parts.append(f"棉花单独，与棉花加全部通过的配对（{rule['cotton_pairs']} 对棉花的 p<=0.05 比例，%）。这里只列数字，没有设判定标准：\n\n"
                     + markdown(shown))
    return "\n\n".join(parts) + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["check", "prepare", "run"])
    parser.add_argument("run", help="a run of config/multispecies_background.yaml")
    parser.add_argument("--attempt", type=int, default=1, choices=range(1, 100), metavar="N")
    args = parser.parse_args(argv)
    run, groups = ms.load(args.run)
    if args.command == "run":
        if socket.gethostname().startswith("cli"):
            raise RuntimeError("this is a login node; submit with config/dsub_submit_multispecies_background.sh")
        return run_admission(run, groups, args.attempt)
    check_folder(run, args.attempt)
    check_source(run, groups)
    if args.command == "prepare":
        pilot.prepare({**run, "outdir": str(folder_of(run, args.attempt))}, None, None, probe=True)
        print("[INFO] rule: " + json.dumps(run["admission"]))
    return None


if __name__ == "__main__":
    # Imported by name, because the worker processes must find the functions in a module.
    from multispecies_admission import main as start
    start()
