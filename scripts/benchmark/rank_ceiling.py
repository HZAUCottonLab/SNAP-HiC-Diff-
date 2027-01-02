#!/usr/bin/env python3
"""Stage 0 of the ranking plan: what endpoint A1 rewards, and a draft held-out change endpoint (HC).

Part A (default) scores archived tables of exposed data on the unchanged A1. Part B (``--hc-prevalence``, later
``--hc-score``) is off unless the owner's approval is named with ``--hc-approved-by``.
Definitions: docs/benchmark/rank_stage0.md. Compute nodes only; archives are only read.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import socket
import sys

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))

import numpy as np
import pandas as pd

from benchmark import metrics_evaluator as me, multitool_figures as f, schema
from benchmark import v31_u2_mouse as u2
from benchmark.contract import load_contract
from benchmark.resampling import block_labels
import ebmg_gls_caller as ebmg
from knn_background import sha256

SEALED = ("confirm_v1_1_6", "v3_1_human_v1_2_3", "v3_1_u2_mouse_v1_2_3", "v3_1_human_v1_2_4",
          "v3_2_dev_v1_3_0", "v3_2_dev_v1_5_0", "multitool_comparison_v1")
FOLDS = (("RAD21", "call_rep1"), ("RAD21", "call_rep2"), ("Nora", "call_rep1"))
IS_ROOT = {"RAD21": f.ROOT / "v3_2_dev_v1_3_0/gate_R/is", "Nora": f.ROOT / "v3_2_dev_v1_3_0/gate_U2/is"}
STEM = {"RAD21": ("HCT116_RAD21_UT", "HCT116_RAD21_IAA6h"), "Nora": ("mESC_CTCF_UT", "mESC_CTCF_auxin2d")}
NORA_AP = {f.DEV31: 0.47202405890164595, f.BS: 0.47778891435188686, "cooltools_delta_IS": 0.41491504913692506,
           "cooltools_delta_IS_4kb": 0.3899675637079426, "TADCompare": 0.3920279516519758,
           "hicDifferentialTAD": 0.42611350391037744, "DiffDomain": 0.40894513589960657, f.V2: 0.36961680999540597}
SITES = {("RAD21", "call_rep1"): (19909, 7922), ("RAD21", "call_rep2"): (20756, 8331), ("Nora", "call_rep1"): (1524, 464)}
REPLAY_ATOL = 1e-10
BIN, WINDOW = 20_000, 100_000
REACH = {BIN: 1, ebmg.RESOLUTION: 5}            # bins whose centre lies within +/-20 kb of a 20 kb bin centre
DECILES = 10
MAD = 1.4826

# Antigravity, Wave 47: |dBS| on UT vs IAA6h (rep1, rep2), on Nora, and on UT vs UT in the rep1 universe.
DBS_CLAIM = {("RAD21", "call_rep1"): .6850, ("RAD21", "call_rep2"): .6764, ("Nora", "call_rep1"): .5339}
DBS_NULL_CLAIM = .5863
DBS_VARIANTS = ("abs_dBS20_fill0_direct", "abs_dBS20_fill0_max", "abs_dBS20_unscored_direct",
                "abs_dBS20_bestB_direct", "abs_dBS10_direct", "abs_dBS10_max")
STATIC_CLAIMS = {"BS_A20_direct": (.6924, .6888, .5435), "BS_A20_max": (.6924, .6888, .5435),
                 "bs_a_4kb_table_max": (.6907, .6802, None), "BS_A20_other_max": (.6950, None, None),
                 "BS_A20_avg_direct": (.7120, None, None), "BS_A20_avg_max": (.7120, None, None)}

# Candidate 1, fixed before any run. Strata are symmetric in A and B: mean ten-scale strength.
C1_STRATA = (0.0, 0.05, 0.1, 0.2, 0.4)
C1_MIN_SCALES = 8
C1_MIN_NULL_BINS = 200
# Bins on either side that one contrast value depends on: both flanks of the widest box, then the widest insulation window.
C1_SUPPORT = 2 * ebmg.detrend_half_bins(ebmg.SCALES[-1]) + ebmg.SCALES[-1] // ebmg.RESOLUTION
# Ranker, fixed before any run.
RIDGE_C = 1.0

INPUTS = set()


def used(path):
    INPUTS.add(str(path))
    return path


# ── Guards ───────────────────────────────────────────────────────────────────

def new_folder(path):
    path = Path(path).resolve()
    if set(path.parts) & set(SEALED):
        raise ValueError(f"{path} lies inside a sealed folder")
    path.mkdir(parents=True)                    # an existing folder is an error
    return path


def expected_samples(ds, split):
    """(A, B) sample names of a split. The null split is UT bio1 against UT bio2."""
    control, treated = STEM[ds]
    if split == "null":
        return f"{control}_bio1", f"{control}_bio2"
    rep = {"call_rep1": "bio1", "call_rep2": "bio2"}[split]
    return f"{control}_{rep}", f"{treated}_{rep}"


def check_manifest(manifest, ds, split):
    """Replicates are checked by library file name, so a swapped replicate or side stops the run."""
    if manifest["split"] != split:
        raise ValueError(f"manifest is for split {manifest['split']}, not {split}")
    for side, sample in zip("AB", expected_samples(ds, split)):
        name = Path(manifest["inputs"][side]["uri"].split("::")[0]).name
        stem, rep = sample.rsplit("_", 1)
        if not (name.startswith(stem + ".") and name.endswith(f".{rep}.mcool")):
            raise ValueError(f"{ds} {split} side {side} was made from {name}, expected {sample}")


def check_identical(first, second):
    if sha256(used(first)) != sha256(used(second)):
        raise ValueError(f"{first} and {second} should hold the same library and differ")


def table20(ds, split, side):
    root = f.HUMAN if ds == "RAD21" else f.MOUSE
    return root / "runs" / split / "main/calls/shared" / f"insulation.{side}.{BIN}.{WINDOW}.tsv"


def other_untreated(ds, split):
    """The untreated replicate that a fold was NOT called on."""
    own = expected_samples(ds, split)[0]
    other, = set(expected_samples(ds, "null")) - {own}
    return other


def check_replicates():
    for ds, split in (*FOLDS, ("RAD21", "null"), ("Nora", "null")):
        for path in sorted({f.cell(ds, split, tool).parents[1] / "manifest.json" for tool in f.TOOLS}):
            check_manifest(json.loads(used(path).read_text()), ds, split)
    for ds in ("RAD21", "Nora"):                # the null split reuses the calling matrices
        check_identical(table20(ds, "null", "A"), table20(ds, "call_rep1", "A"))
    check_identical(table20("RAD21", "null", "B"), table20("RAD21", "call_rep2", "A"))


# ── A1, unchanged ────────────────────────────────────────────────────────────

def universe(ds, split, sizes):
    """Boundaries of the calling untreated map, their CTCF and RAD21 label and 5 Mb blocks; no score is read."""
    table = pd.read_csv(used(table20(ds, split, "A")), sep="\t")
    base = table[table[f"is_boundary_{WINDOW}"].astype(bool) & table.chrom.isin(sizes)].reset_index(drop=True)
    base = base[["chrom", "start"]].assign(point_bp=base.start + BIN // 2)
    tol = tolerance()
    files = ([f.PEAKS / f"HCT116_{x}.narrowPeak.gz" for x in ("CTCF.ENCFF273SBR", "RAD21.ENCFF391AAM")]
             if ds == "RAD21" else [u2.DATA / u2.PEAKS[x] for x in ("CTCF", "RAD21")])
    peaks = [schema.read_bed(used(p)) for p in files]
    truth = np.logical_and.reduce([me.near_peaks(base, p[p.chrom.isin(sizes)], tol) for p in peaks])
    return base, truth, block_labels(base.chrom, base.point_bp, sizes)


def tolerance():
    return load_contract()["output_schema"]["matching"]["primary_tolerance_bp"]


def tool_scores(ds, split, base):
    calls = {tool: f.calls_for(ds, split, tool) for tool in f.TOOLS}
    for tool in f.TOOLS:
        used(f.cell(ds, split, tool))
    return {tool: u2.boundary_scores(base, table, tolerance()) for tool, table in calls.items()}, calls[f.BS]


def replay(ds, split, truth, scores, reference):
    """Stop unless every archived AP comes back."""
    if (len(truth), int(truth.sum())) != SITES[ds, split]:
        raise ValueError(f"{ds} {split}: {len(truth)} sites, {truth.sum()} positives, expected {SITES[ds, split]}")
    rows = [dict(dataset=ds, split=split, tool=tool, archived=reference[tool],
                 replayed=me.average_precision(truth, scores[tool])) for tool in f.TOOLS]
    wrong = [r for r in rows if not abs(r["replayed"] - r["archived"]) <= REPLAY_ATOL]
    if wrong:
        raise ValueError(f"replay mismatch: {wrong}")
    return rows


def archived_ap(ds, split):
    if ds == "Nora":
        return NORA_AP
    table = pd.read_csv(used(f.INDEX / "figures_v1/main/grouped_AP.tsv"), sep="\t")
    table = table[table.reference.eq("absolute") & table.split.eq(split)]
    return table.set_index("tool")["value"].to_dict()


def loss_split(truth, scores):
    """1 - AP as missing + order + ties, each exact and never negative.

    missing: unscored positives, all finite positives ranked first. ties: each finite tie split into its positives, still tied
    with each other, and then its negatives. The -inf group stays one tie throughout, so it only counts as missing.
    """
    truth, scores = np.asarray(truth, bool), np.asarray(scores, float)
    found = np.isfinite(scores)
    n, positives, k = len(truth), truth.sum(), (truth & found).sum()
    best = k / positives + (1 - k / positives) * positives / n
    untied = np.full(n, -np.inf)
    untied[found] = 2 * np.unique(scores[found], return_inverse=True)[1] + truth[found]
    split, ap = me.average_precision(truth, untied), me.average_precision(truth, scores)
    return dict(AP=ap, missing=1 - best, order=best - split, ties=split - ap,
                finite_scores=int(found.sum()), finite_positives=int(k))


# ── Maps ─────────────────────────────────────────────────────────────────────

def read20(path, sizes):
    """{column: {chrom: value per 20 kb bin}}. Strength exists only at local minima; NaN elsewhere."""
    table = pd.read_csv(used(path), sep="\t")
    result = {"bs": {}, "is": {}}
    for chrom, size in sizes.items():
        own = table[table.chrom.eq(chrom)]
        for key, column in (("bs", f"boundary_strength_{WINDOW}"), ("is", f"log2_insulation_score_{WINDOW}")):
            values = np.full(-(-int(size) // BIN), np.nan)
            values[own.start.to_numpy() // BIN] = own[column].to_numpy(float)
            result[key][chrom] = np.where(np.isfinite(values), values, np.nan)
    return result


def read10(ds, sample, split, sizes):
    """Ten-scale 4 kb insulation, checked against its sidecar, with strength at every bin."""
    path = IS_ROOT[ds] / f"{sample}.{split}.legacy_zero_nan_IS.tsv"
    sidecar = json.loads(Path(used(f"{path}.mask.json")).read_text())
    if (sidecar["sample"], sidecar["mask_mode"], sidecar["table_sha256"]) != (sample, "legacy_zero_nan", sha256(used(path))):
        raise ValueError(f"{path} does not match its sidecar")
    values = ebmg.read_is_arrays(path, sizes)
    strength = {}
    for chrom, array in values.items():
        bs, share = ebmg.boundary_strength_track(array)
        strength[chrom] = np.where(share >= ebmg.strength.MIN_FLANK_FINITE, bs, np.nan)
    return {"is10": values, "bs10": strength}


def window(track, base, step, reach=None):
    """Values around each site, one row per site, NaN outside the chromosome; the middle column is the site's own bin."""
    reach = REACH[step] if reach is None else reach
    out = np.full((len(base), 2 * reach + 1), np.nan)
    chroms, centre = base.chrom.to_numpy(), base.point_bp.to_numpy() // step
    for chrom in np.unique(chroms):
        here = np.flatnonzero(chroms == chrom)
        at = centre[here, None] + np.arange(-reach, reach + 1)
        values = track[chrom]
        inside = (at >= 0) & (at < len(values))
        out[here] = np.where(inside, values[at.clip(0, len(values) - 1)], np.nan)
    return out


def scored(values):
    """A site without a value is unscored, never zero."""
    return np.where(np.isnan(values), -np.inf, values)


def direct(track, base, step):
    return scored(window(track, base, step, 0)[:, 0])


def best(track, base, step):
    values = window(track, base, step)
    return np.where(np.isnan(values), -np.inf, values).max(axis=1)


def per_chrom(function, *tracks):
    return {chrom: function(*(t[chrom] for t in tracks)) for chrom in tracks[0]}


def static_scores(a, other, base):
    """Scores that never see the treated map."""
    average = per_chrom(lambda x, y: (x + y) / 2, *(per_chrom(np.nan_to_num, s["bs"]) for s in (a, other)))
    return {"BS_A20_direct": direct(a["bs"], base, BIN), "BS_A20_max": best(a["bs"], base, BIN),
            "BS_A20_other_direct": direct(other["bs"], base, BIN), "BS_A20_other_max": best(other["bs"], base, BIN),
            "BS_A20_avg_direct": direct(average, base, BIN), "BS_A20_avg_max": best(average, base, BIN),
            "BS_A10_direct": direct(a["bs10"], base, ebmg.RESOLUTION),
            "BS_A10_max": best(a["bs10"], base, ebmg.RESOLUTION)}


def table_strength(ds, split, calls, null_calls, base):
    """Calling-map strength at the candidates of the delta-BS table, for the pair and for UT vs UT.

    Candidates include boundaries of B, so the twin takes them from the null table, never from the treated one. The null table
    has bio1 as A and bio2 as B.
    """
    column = "bs_a" if expected_samples(ds, split)[0] == expected_samples(ds, "null")[0] else "bs_b"
    result = []
    for table, name in ((calls, "bs_a"), (null_calls, column)):
        table = table.assign(score=table[name]).dropna(subset=["score"])
        result.append({"bs_a_4kb_table_direct": u2.boundary_scores(base, table, ebmg.RESOLUTION // 2),
                       "bs_a_4kb_table_max": u2.boundary_scores(base, table, tolerance())})
    return result


def change_scores(a, b, base):
    """Dense scores of one pair. Called once for A against treated B and once for A against the other untreated map."""
    zero_a, zero_b = (per_chrom(np.nan_to_num, s["bs"]) for s in (a, b))
    fill0 = per_chrom(lambda x, y: np.abs(y - x), zero_a, zero_b)
    change20 = per_chrom(lambda x, y: y - x, a["bs"], b["bs"])
    change10 = per_chrom(lambda x, y: y - x, a["bs10"], b["bs10"])
    change_is = per_chrom(lambda x, y: y - x, a["is"], b["is"])
    own = window(zero_a, base, BIN, 0)[:, 0]
    step = ebmg.RESOLUTION
    return {"abs_dBS20_fill0_direct": direct(fill0, base, BIN), "abs_dBS20_fill0_max": best(fill0, base, BIN),
            "abs_dBS20_unscored_direct": direct(per_chrom(np.abs, change20), base, BIN),
            "abs_dBS20_bestB_direct": np.abs(np.nanmax(window(zero_b, base, BIN), axis=1) - own),
            "abs_dBS10_direct": direct(per_chrom(np.abs, change10), base, step),
            "abs_dBS10_max": best(per_chrom(np.abs, change10), base, step),
            "abs_dIS20_direct": direct(per_chrom(np.abs, change_is), base, BIN),
            "abs_dIS20_max": best(per_chrom(np.abs, change_is), base, BIN),
            "signed_loss_BS20_fill0_direct": own - window(zero_b, base, BIN, 0)[:, 0],
            "signed_loss_BS10_max": best(per_chrom(np.negative, change10), base, step),
            "signed_loss_IS20_direct": direct(change_is, base, BIN)}


# ── Candidate 1 ──────────────────────────────────────────────────────────────

def contrasts(a, b):
    """Detrended insulation change per scale: {chrom: (bins, scales)}."""
    return {chrom: np.column_stack([ebmg.detrend_is(b["is10"][chrom][:, i] - a["is10"][chrom][:, i], scale)
                                    for i, scale in enumerate(ebmg.SCALES)]) for chrom in a["is10"]}


def held_out(lengths):
    """(own, searched, training) bin masks per variance fold: chromosomes, or the two halves of a single chromosome.

    ``searched`` adds the bins that the +/-20 kb search of an own site can reach. In one chromosome the training bins stay
    far enough away that neither their flanks nor the contacts behind their insulation overlap those of a searched bin.
    """
    sizes = list(lengths.values())
    if len(sizes) > 1:
        group = np.repeat(np.arange(len(sizes)), sizes)
        return [(group == g, group == g, group != g) for g in range(len(sizes))]
    bins, middle, reach = np.arange(sizes[0]), sizes[0] // 2, REACH[ebmg.RESOLUTION]
    gap = reach + 2 * C1_SUPPORT
    return [(bins < middle, bins < middle + reach, bins >= middle + gap),
            (bins >= middle, bins >= middle - reach, bins < middle - gap)]


def combine(change, spread):
    """Mean over scales of the change in units of its null spread."""
    unit = change / spread
    count = np.isfinite(unit).sum(axis=1)
    return np.where(count >= C1_MIN_SCALES, np.nansum(unit, axis=1) / np.maximum(count, 1), np.nan)


def candidate1(a, b, other, base):
    """Shrunken multi-scale contrast at each site for (A, B) and for its own null (A, other).

    The null variance comes from the untreated pair on held-out bins, and one calibration covers the whole search window of a
    site. ``candidate1_pooled_max`` is the control with one variance for all strengths. No label and no g_bnd enters.
    """
    chroms = list(a["is10"])
    lengths = {c: len(a["is10"][c]) for c in chroms}
    starts = dict(zip(chroms, np.cumsum([0, *lengths.values()])))
    change, strata = {}, {}
    for name, side in (("pair", b), ("null", other)):
        parts = contrasts(a, side)
        change[name] = np.concatenate([parts[c] for c in chroms])
        mean = np.concatenate([(a["bs10"][c] + side["bs10"][c]) / 2 for c in chroms])
        strata[name] = np.where(np.isnan(mean), -1, np.searchsorted(C1_STRATA, mean, side="right"))
    at = base.chrom.map(starts).to_numpy(int) + base.point_bp.to_numpy() // ebmg.RESOLUTION
    names = ("candidate1_max", "candidate1_pooled_max")
    result = {pair: {name: np.full(len(base), -np.inf) for name in names} for pair in change}
    cuts = list(starts.values())[1:]
    for own, searched, train in held_out(lengths):
        sites = np.flatnonzero(own[at])
        if not len(sites):
            continue
        spread = MAD * np.nanmedian(np.abs(change["null"][train]), axis=0)
        if not (spread > 0).all():
            raise ValueError("a scale without null spread")
        null, level = combine(change["null"][train], spread), strata["null"][train]
        overall = (MAD * np.nanmedian(np.abs(null))) ** 2
        variance = np.full(len(C1_STRATA) + 2, overall)          # index -1: strength unknown
        for stratum in range(len(C1_STRATA) + 1):
            part = null[(level == stratum) & np.isfinite(null)]
            if len(part) >= C1_MIN_NULL_BINS:
                variance[stratum] = (MAD * np.median(np.abs(part))) ** 2
        for pair in change:
            value = np.abs(combine(change[pair][searched], spread))
            for name, scale in zip(names, ((variance[strata[pair][searched]] + overall) / 2, overall)):
                track = np.full(len(own), np.nan)
                track[searched] = value / np.sqrt(scale)
                result[pair][name][sites] = best(dict(zip(chroms, np.split(track, cuts))), base.iloc[sites], ebmg.RESOLUTION)
    return result["pair"], result["null"]


# ── Cross-fitted ranker ──────────────────────────────────────────────────────

def features(a, b, base):
    """(change features, static features) per site, NaN where missing. No peak, motif or coordinate."""
    step = ebmg.RESOLUTION
    change = contrasts(a, b)
    columns = []
    for i in range(len(ebmg.SCALES)):
        track = {c: v[:, i] for c, v in change.items()}
        columns += [window(track, base, step, 0)[:, 0], best(per_chrom(np.abs, track), base, step)]
    d10 = per_chrom(lambda x, y: y - x, a["bs10"], b["bs10"])
    d_is = per_chrom(lambda x, y: y - x, a["is"], b["is"])
    columns += [window(d10, base, step, 0)[:, 0], best(per_chrom(np.abs, d10), base, step),
                window(d_is, base, BIN, 0)[:, 0], best(per_chrom(np.abs, d_is), base, BIN)]
    static = [window(a["bs"], base, BIN, 0)[:, 0], window(a["is"], base, BIN, 0)[:, 0], best(a["bs10"], base, step)]
    static += [window({c: v[:, i] for c, v in a["is10"].items()}, base, step, 0)[:, 0] for i in range(len(ebmg.SCALES))]
    clean = [np.column_stack(x) for x in (columns, static)]
    return tuple(np.where(np.isfinite(x), x, np.nan) for x in clean)


def ridge():
    from sklearn.impute import SimpleImputer
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    return make_pipeline(SimpleImputer(strategy="median", add_indicator=True, keep_empty_features=True),
                         StandardScaler(), LogisticRegression(C=RIDGE_C, max_iter=2000))


def cross_fit(x, truth, chroms, *applied):
    """Leave one chromosome out. ``chroms`` covers the rows of BOTH replicates, so a chromosome never sits on both sides.

    Returns the held-out score of ``x`` and of every matrix in ``applied`` (same rows, for example UT-vs-UT features).
    """
    x, truth, chroms = np.asarray(x, float), np.asarray(truth, bool), np.asarray(chroms, str)
    results = [np.full(len(x), np.nan) for _ in (x, *applied)]
    for chrom in np.unique(chroms):
        test = chroms == chrom
        model = ridge().fit(x[~test], truth[~test])
        for result, matrix in zip(results, (x, *applied)):
            result[test] = model.decision_function(matrix[test])
    return results


# ── Intervals ────────────────────────────────────────────────────────────────

def decile_codes(strength):
    strength = np.asarray(strength, float)
    edges = np.quantile(strength, np.arange(1, DECILES) / DECILES)
    return np.searchsorted(edges, strength, side="right"), edges


def normalised(truth, scores):
    p = truth.mean() if len(truth) else np.nan
    return (me.average_precision(truth, scores) - p) / (1 - p) if 0 < p < 1 else np.nan


def within_deciles(truth, scores, strata, wanted=range(DECILES)):
    """Mean over strata of (AP - p) / (1 - p); NaN as soon as one stratum lacks positives or negatives."""
    return float(np.mean([normalised(truth[strata == d], scores[strata == d]) for d in wanted]))


METRICS = {"AP": lambda truth, scores, strata: me.average_precision(truth, scores), "decile_nAP": within_deciles}
FLOORS = ("BS_A20_direct", "BS_A20_other_direct")
STATIC = ("BS_A20_direct", "BS_A20_max", "BS_A20_other_direct", "BS_A20_other_max", "BS_A20_avg_direct", "BS_A20_avg_max",
          "bs_a_4kb_table_direct", "bs_a_4kb_table_max", "BS_A10_direct", "BS_A10_max", "ridge_static")
MIN_FINITE_DRAWS = .95          # share of draws in which every decile kept both classes


def compare(truth, scores, null, blocks, strata, iterations=None):
    """Paired 5 Mb block intervals. ``null`` holds the UT-vs-UT twin of each score; static scores are their own twin."""
    missing = set(scores) - set(null)
    if missing:
        raise ValueError(f"no UT-vs-UT twin for {sorted(missing)}")
    names, code = np.unique(np.asarray(blocks, str), return_inverse=True)
    if len(names) < 2:
        raise ValueError("at least two blocks are needed")
    every = {("pair", n): s for n, s in scores.items()}
    every.update({("null", n): null[n] for n in scores if null[n] is not scores[n]})
    rows = np.arange(len(truth))
    samples = [rows] + [np.repeat(rows, w[code]) for w in u2.block_draws(len(names), iterations)]
    values = {(metric, key): np.array([measure(truth[at], score[at], strata[at]) for at in samples])
              for metric, measure in METRICS.items() for key, score in every.items()}
    result = []
    for metric in METRICS:
        own = {n: values[metric, ("pair", n)] for n in scores}
        twin = {n: values.get((metric, ("null", n)), own[n]) for n in scores}
        for name in scores:
            series = {"absolute": own[name], "UT_vs_UT": twin[name], "minus_UT_vs_UT": own[name] - twin[name]}
            series |= {f"minus_{ref}": own[name] - own[ref] for ref in (*FLOORS, f.BS) if ref in own}
            result += [dict(score=name, metric=metric, quantity=q, **u2._interval(v[0], v[1:]),
                            finite_draws=int(np.isfinite(v[1:]).sum()), draws=len(v) - 1, n_blocks=len(names))
                       for q, v in series.items()]
    return pd.DataFrame(result)


def decile_check(table):
    """A score passes only if it beats BOTH untreated-strength floors and its own UT-vs-UT twin within deciles.

    Each gap needs a finite estimate and enough finite draws. A score of untreated strength alone can never pass.
    """
    own = table[table.metric.eq("decile_nAP")]
    own = own.assign(finite_share=own.finite_draws / own.draws).set_index(["score", "quantity"])
    gates = [*(f"minus_{x}" for x in FLOORS), "minus_UT_vs_UT"]
    low, value, share = (own[c].unstack()[gates] for c in ("ci_low", "value", "finite_share"))
    above = low.gt(0) & np.isfinite(value)
    enough, static = share.min(axis=1).ge(MIN_FINITE_DRAWS), low.index.isin(STATIC)
    return above.assign(finite_share=share.min(axis=1), enough_draws=enough, static=static,
                        passes=above.all(axis=1) & enough & ~static).reset_index()


def check_intervals(split, table, reference):
    """Archived human intervals use the same draws, so they must come back as well."""
    own = table[table.metric.eq("AP") & table.quantity.eq("absolute")].set_index("score")
    old = reference[reference.reference.eq("absolute") & reference.split.eq(split)].set_index("tool")
    for column in ("ci_low", "ci_high"):
        gap = (own.loc[list(f.TOOLS), column] - old.loc[list(f.TOOLS), column]).abs()
        if not gap.le(REPLAY_ATOL).all():
            raise ValueError(f"{split}: {column} differs from the archive by up to {gap.max()}")


# ── Part A ───────────────────────────────────────────────────────────────────

def load_dataset(ds):
    """Everything but the ranker, per fold."""
    sizes = f.sizes_for(ds)
    folds = [split for d, split in FOLDS if d == ds]
    maps = {}
    for split in folds:
        a, b = expected_samples(ds, split)
        maps[a] = read20(table20(ds, split, "A"), sizes) | read10(ds, a, split, sizes)
        maps[b] = read20(table20(ds, split, "B"), sizes) | read10(ds, b, split, sizes)
    second = expected_samples(ds, "null")[1]
    if second not in maps:
        maps[second] = read20(table20(ds, "null", "B"), sizes) | read10(ds, second, "null", sizes)
    result = {}
    for split in folds:
        base, truth, blocks = universe(ds, split, sizes)
        a, b = (maps[s] for s in expected_samples(ds, split))
        other = maps[other_untreated(ds, split)]
        tools, calls = tool_scores(ds, split, base)
        null_tools, null_calls = tool_scores(ds, "null", base)
        static = static_scores(a, other, base)
        table, null_table = table_strength(ds, split, calls, null_calls, base)
        candidate, null_candidate = candidate1(a, b, other, base)
        scores = tools | static | table | change_scores(a, b, base) | candidate
        null = null_tools | static | null_table | change_scores(a, other, base) | null_candidate
        strata, edges = decile_codes(static["BS_A20_direct"])
        result[ds, split] = dict(
            base=base, truth=truth, blocks=blocks, scores=scores, null=null, strata=strata, edges=edges,
            x=features(a, b, base), x_null=features(a, other, base),
            masked_b=int(np.isnan(window(b["is"], base, BIN, 0)).sum()),
            no_minimum_b=int(np.isnan(window(b["bs"], base, BIN, 0)).sum()))
    return result


def add_rankers(folds):
    """Human scores leave the chromosome out in both replicates; Nora gets one model of all human rows."""
    human = [folds[k] for k in FOLDS if k[0] == "RAD21"]
    truth = np.concatenate([d["truth"] for d in human])
    chroms = np.concatenate([d["base"].chrom.to_numpy(str) for d in human])
    cuts = np.cumsum([len(d["truth"]) for d in human])[:-1]
    nora = folds["Nora", "call_rep1"]
    for name, pick in (("ridge_change", lambda x: x[0]), ("ridge_change_static", np.hstack), ("ridge_static", lambda x: x[1])):
        x, x_null = (np.concatenate([pick(d[key]) for d in human]) for key in ("x", "x_null"))
        for key, values in zip(("scores", "null"), cross_fit(x, truth, chroms, x_null)):
            for data, part in zip(human, np.split(values, cuts)):
                data[key][name] = part
        model = ridge().fit(x, truth)
        for key, matrix in (("scores", "x"), ("null", "x_null")):
            nora[key][name] = model.decision_function(pick(nora[matrix]))
    for data in folds.values():                 # static features are the same in both pairs, so the twin is the score
        data["null"]["ridge_static"] = data["scores"]["ridge_static"]


def claims(points):
    """Antigravity's numbers against ours. ``points``: {(fold, kind, score): AP}, kind "pair" or "null"."""
    def same(value, claim):
        return abs(value - claim) <= 5.0001e-5
    rows = []
    for name, targets in STATIC_CLAIMS.items():
        rows += [dict(claim="static", score=name, fold=":".join(k), claimed=c, ours=points[k, "pair", name],
                      verdict="reproduced" if same(points[k, "pair", name], c) else "differs")
                 for k, c in zip(FOLDS, targets) if c is not None]
    first, matched = FOLDS[0], []
    for name in DBS_VARIANTS:
        hits = [same(points[k, "pair", name], c) for k, c in DBS_CLAIM.items()]
        matched += [name] if all(hits) else []
        rows += [dict(claim="abs_dBS", score=name, fold=":".join(k), claimed=c, ours=points[k, "pair", name],
                      verdict="reproduced" if hit else "differs") for hit, (k, c) in zip(hits, DBS_CLAIM.items())]
    for name in DBS_VARIANTS:
        value = points[first, "null", name]
        verdict = ("confirmed" if same(value, DBS_NULL_CLAIM) else "refuted") if name in matched else (
            "other definition" if matched else "definition not identified")
        rows.append(dict(claim="abs_dBS_UT_vs_UT", score=name, fold=":".join(first), claimed=DBS_NULL_CLAIM, ours=value,
                         verdict=verdict))
    return rows


def _compare_fold(data):
    return compare(data["truth"], data["scores"], data["null"], data["blocks"], data["strata"])


def part_a(out, workers=3):
    check_replicates()
    rows = []
    for ds, split in FOLDS:                     # replay first: a mismatch stops before anything new is scored
        base, truth, _ = universe(ds, split, f.sizes_for(ds))
        rows += replay(ds, split, truth, tool_scores(ds, split, base)[0], archived_ap(ds, split))
    f.save(rows, out / "replay.tsv")
    folds = {}
    for ds in ("RAD21", "Nora"):
        folds |= load_dataset(ds)
    add_rankers(folds)

    points, losses, deciles, audit = {}, [], [], []
    for (ds, split), d in folds.items():
        key = dict(dataset=ds, split=split)
        for kind, scores in (("pair", d["scores"]), ("null", d["null"])):
            for name, score in scores.items():
                points[(ds, split), kind, name] = me.average_precision(d["truth"], score)
                losses.append(key | dict(pair=kind, score=name) | loss_split(d["truth"], score))
                for q in range(DECILES):
                    here = d["strata"] == q
                    deciles.append(key | dict(pair=kind, score=name, decile=q + 1, n=int(here.sum()),
                                              positives=int(d["truth"][here].sum()),
                                              AP=me.average_precision(d["truth"][here], score[here]),
                                              normalised_AP=normalised(d["truth"][here], score[here])))
        audit.append(key | dict(sites=len(d["truth"]), positives=int(d["truth"].sum()), masked_B_bin=d["masked_b"],
                                B_bin_without_local_minimum=d["no_minimum_b"],
                                decile_edges=",".join(map(repr, map(float, d["edges"])))))
        table = d["base"][["chrom", "point_bp"]].assign(truth=d["truth"], block=d["blocks"], decile=d["strata"] + 1)
        f.save(pd.concat([table, pd.DataFrame(d["scores"]), pd.DataFrame(d["null"]).add_prefix("UT_vs_UT.")], axis=1),
               out / f"sites.{ds}.{split}.tsv")
    f.save(losses, out / "loss_split.tsv")
    f.save(deciles, out / "per_decile.tsv")
    f.save(audit, out / "audit.tsv")
    f.save(claims(points), out / "claims.tsv")

    with ProcessPoolExecutor(workers) as pool:
        tables = dict(zip(folds, pool.map(_compare_fold, folds.values())))
    parts = [(ds, split, table) for (ds, split), table in tables.items()]
    f.save(pd.concat([t.assign(dataset=ds, split=split) for ds, split, t in parts]), out / "intervals.tsv")
    f.save(pd.concat([decile_check(t).assign(dataset=ds, split=split) for ds, split, t in parts]), out / "decile_check.tsv")
    archived = pd.read_csv(f.INDEX / "figures_v1/main/grouped_AP.tsv", sep="\t")
    for ds, split, table in parts:              # Nora has no archived interval of this kind
        if ds == "RAD21":
            check_intervals(split, table, archived)


# ── Part B: draft endpoint HC, off by default ────────────────────────────────

HC_TARGET, HC_SEED = 300_000_000, 11
HC_QUANTILE, HC_MIN_NULL, HC_MIN_CLASS, HC_MIN_DECILES, HC_MIN_PAIRS = .95, 100, 50, 6, 2
HC_FOLDS = {"call_rep1": "call_rep2", "call_rep2": "call_rep1"}     # calling: held-out replicate
HC_NULL = {                                     # untreated replicate pairs; the first exists already
    "HFFc6": (("HFFc6_bio1", "HFFc6.4DNES2R6PUEK.bio1.mcool"), ("HFFc6_bio2", "HFFc6.4DNES2R6PUEK.bio2.mcool")),
    "IMR90": (("IMR90_bio1", "IMR90.4DNES1ZEJNRU.bio1.mcool"), ("IMR90_bio2", "IMR90.4DNES1ZEJNRU.bio2.mcool")),
    "GM12878": (("GM12878_bio3", "GM12878.4DNES3JX38V5.bio3.mcool"), ("GM12878_bio5", "GM12878.4DNES3JX38V5.bio5.mcool"))}
HFFC6 = f.HUMAN / "chess_reference/HFFc6_bio1_vs_HFFc6_bio2"


def hc_cut(values_by_pair):
    """Nearest-rank 95th percentile of |dBC| with equal weight per null pair; NaN with fewer than two usable pairs."""
    usable = [v for v in (np.asarray(v, float)[np.isfinite(v)] for v in values_by_pair.values()) if len(v) >= HC_MIN_NULL]
    if len(usable) < HC_MIN_PAIRS:
        return np.nan
    values = np.concatenate(usable)
    weights = np.concatenate([np.full(len(v), 1 / (len(usable) * len(v))) for v in usable])
    order = np.argsort(values, kind="stable")
    at = np.searchsorted(np.cumsum(weights[order]), HC_QUANTILE - 1e-9)
    return float(values[order][min(at, len(values) - 1)])


def hc_label(change, strata, cuts):
    """(label, usable deciles). A decile without a cut-off stays unlabelled: undecided, not negative."""
    change, cuts = np.abs(np.asarray(change, float)), np.asarray(cuts, float)
    eligible = np.isfinite(change) & np.isfinite(cuts[strata])
    label = eligible & (change > np.nan_to_num(cuts[strata], nan=np.inf))
    usable = [d for d in range(DECILES) if min((label & (strata == d)).sum(),
                                             (eligible & ~label & (strata == d)).sum()) >= HC_MIN_CLASS]
    return label, eligible, usable


def hc_status(cuts, usable):
    if np.isnan(cuts).any():
        return "undecided"
    return "usable" if len(usable) >= HC_MIN_DECILES else "not judged"


def hc_folder(split):
    """Matched calling pair of a fold; scored folds read the OTHER replicate's pair."""
    return f.HUMAN / "runs" / split / "main"


def hc_change(folder, sizes, sources):
    """BC(B) - BC(A) per 20 kb bin of one depth-matched pair; replicates are never pooled."""
    from benchmark import ata_evaluator as ata, cis_depth
    cis_depth.verify_matched(folder, target=HC_TARGET, chroms=sizes, inputs=sources, converged_at=BIN)
    if json.loads((Path(folder) / "depth.json").read_text())["seed"] != HC_SEED:
        raise ValueError(f"{folder} was not thinned with seed {HC_SEED}")
    maps = [ata.ObservedExpected(f"{folder}/{side}.mcool::resolutions/{BIN}") for side in "AB"]
    return {chrom: np.subtract(*(ata.boundary_contrast(m, chrom) for m in reversed(maps))) for chrom in sizes}


def hc_null_pair(name, out, sizes):
    """BC change per bin between the two replicates of an external untreated pair."""
    from benchmark import cis_depth
    uris = [f"{f.PEAKS / file}::/resolutions/4000" for _, file in HC_NULL[name]]
    folder = HFFC6 if name == "HFFc6" else out / "null" / name
    if name != "HFFc6":
        cis_depth.prepare_pair(*uris, folder, chroms=list(sizes), target=HC_TARGET, seed=HC_SEED)
    return hc_change(folder, sizes, uris)


def hc_call_hashes():
    """SHA-256 of every tool table. Only the digest step and the scoring step may call this, never the prevalence step."""
    return {str(f.cell("RAD21", split, tool)): sha256(f.cell("RAD21", split, tool)) for split in HC_FOLDS for tool in f.TOOLS}


def hc_check_libraries(calling, null_names):
    from benchmark import ata_evaluator as ata
    held = HC_FOLDS[calling]
    own, scoring = (ata.library_ids(expected_samples("RAD21", s)) for s in (calling, held))
    ata.check_holdout(own, scoring)
    for name in null_names:
        ata.check_holdout(own | scoring, ata.library_ids([sample for sample, _ in HC_NULL[name]]))


def hc_digests(out):
    """Stage 0: fix the tool tables. A run of its own, so that stage 1 never has to open them."""
    (out / "call_digests.json").write_text(json.dumps(hc_call_hashes(), indent=2) + "\n")


def hc_prevalence(out, approved_by, cell_mismatched_null, digests):
    """Stage 1: labels, prevalence and usable deciles. Opens no tool file, not even for a hash, then stops."""
    sizes, null_names = f.sizes_for("RAD21"), tuple(HC_NULL) if cell_mismatched_null else ()
    record = dict(endpoint="HC draft 2", approved_by=approved_by, cell_mismatched_null=bool(cell_mismatched_null),
                  null_pairs=null_names, call_sha256=json.loads(Path(digests).read_text()),
                  status={}, usable_deciles={}, sites_sha256={})
    for calling in HC_FOLDS:
        check_manifest(json.loads((hc_folder(calling) / "manifest.json").read_text()), "RAD21", calling)
        hc_check_libraries(calling, null_names)
    if not null_names:                          # HCT116 has no spare untreated pair of this depth
        record["status"] = {calling: "undecided" for calling in HC_FOLDS}
        record["reason"] = "no disjoint cell-matched, protocol-matched and depth-matched untreated replicate pair"
    else:
        null = {name: hc_null_pair(name, out, sizes) for name in null_names}
        rows = []
        for calling, held in HC_FOLDS.items():
            base, _, blocks = universe("RAD21", calling, sizes)
            strength = direct(read20(table20("RAD21", calling, "A"), sizes)["bs"], base, BIN)
            strata, _ = decile_codes(strength)
            manifest = json.loads((hc_folder(held) / "manifest.json").read_text())
            sources = [manifest["inputs"][side]["uri"] for side in "AB"]
            change = window(hc_change(hc_folder(held) / "matched", sizes, sources), base, BIN, 0)[:, 0]
            spare = {name: np.abs(window(track, base, BIN, 0)[:, 0]) for name, track in null.items()}
            common = np.logical_and.reduce([np.isfinite(v) for v in (change, *spare.values())])
            no_contrast = ~np.isfinite(change)
            change = np.where(common, change, np.nan)           # every map is judged on the same bins

            def cut_offs(names):
                return [hc_cut({name: spare[name][common & (strata == d)] for name in names}) for d in range(DECILES)]
            cuts = cut_offs(spare)
            label, eligible, usable = hc_label(change, strata, cuts)
            left_out = {name: hc_label(change, strata, cut_offs([n for n in spare if n != name]))[:2] for name in spare}
            record["status"][calling], record["usable_deciles"][calling] = hc_status(cuts, usable), usable
            for d in range(DECILES):
                here = strata == d
                n, k = int((eligible & here).sum()), int((label & here).sum())
                rows.append(dict(calling=calling, held_out=held, decile=d + 1, sites=int(here.sum()),
                                 no_contrast=int((here & no_contrast).sum()), eligible=n, positives=k,
                                 prevalence=k / n if n else np.nan, cut=cuts[d], usable=d in usable,
                                 **{f"prevalence_without_{name}": lab[ok & here].mean() if (ok & here).any() else np.nan
                                    for name, (lab, ok) in left_out.items()}))
            path = out / f"hc_sites.{calling}.tsv"
            f.save(base[["chrom", "point_bp"]].assign(block=blocks, strength=strength, stratum=strata, change=change,
                                                      eligible=eligible, label=label), path)
            record["sites_sha256"][calling] = sha256(path)
        f.save(rows, out / "hc_prevalence.tsv")
    (out / "hc_record.json").write_text(json.dumps(record, indent=2) + "\n")


def simultaneous(points, draws):
    """Studentised max-|t| 95% limits over the columns; a column without spread has no limits."""
    points, draws = np.asarray(points, float), np.asarray(draws, float)
    spread = np.nanstd(draws, axis=0, ddof=1)
    ok = spread > 0
    low, high = np.full(len(points), np.nan), np.full(len(points), np.nan)
    if ok.any():
        critical = np.nanpercentile(np.nanmax(np.abs(draws[:, ok] - points[ok]) / spread[ok], axis=1), 95)
        low[ok], high[ok] = points[ok] - critical * spread[ok], points[ok] + critical * spread[ok]
    return low, high


def hc_compare(label, scores, blocks, strata, usable, iterations=None):
    """Decile-normalised AP of every tool against the untreated strength of the CALLING map."""
    names, code = np.unique(np.asarray(blocks, str), return_inverse=True)
    rows = np.arange(len(label))
    samples = [rows] + [np.repeat(rows, w[code]) for w in u2.block_draws(len(names), iterations)]
    values = {n: np.array([within_deciles(label[at], s[at], strata[at], usable) for at in samples]) for n, s in scores.items()}
    tools = [n for n in scores if n != "BS_A20"]
    gaps = np.column_stack([values[n] - values["BS_A20"] for n in tools])
    low, high = simultaneous(gaps[0], gaps[1:])
    limits = {n: (a, b) for n, a, b in zip(tools, low, high)}
    result = []
    for name, v in values.items():
        gap = v - values["BS_A20"]
        joint = limits.get(name, (np.nan, np.nan))
        finite = dict(finite_draws=int(np.isfinite(gap[1:]).sum()), draws=len(gap) - 1)
        finite["enough_draws"] = finite["finite_draws"] >= MIN_FINITE_DRAWS * finite["draws"]
        result.append(dict(score=name, quantity="absolute", **u2._interval(v[0], v[1:]), **finite))
        result.append(dict(score=name, quantity="minus_BS_A20", **u2._interval(gap[0], gap[1:]),
                           joint_low=joint[0], joint_high=joint[1], **finite))
    return result


def hc_score(out, stage1):
    """Stage 2. Refuses tables that changed since stage 1; a site without a call stays in as a miss."""
    stage1 = Path(stage1)
    record = json.loads((stage1 / "hc_record.json").read_text())
    if not (stage1 / "COMPLETE").is_file():
        raise ValueError(f"{stage1} is not a finished stage 1")
    if hc_call_hashes() != record["call_sha256"]:
        raise ValueError("a tool table changed after the labels were fixed")
    rows, deciles = [], []
    for calling, status in record["status"].items():
        if status != "usable":
            rows.append(dict(calling=calling, status=status))
            continue
        path = stage1 / f"hc_sites.{calling}.tsv"
        if sha256(path) != record["sites_sha256"][calling]:
            raise ValueError(f"{path} changed after stage 1")
        sites = pd.read_csv(path, sep="\t")
        scores = tool_scores("RAD21", calling, sites)[0] | {"BS_A20": sites.strength.to_numpy()}
        usable = record["usable_deciles"][calling]
        keep = (sites.eligible & sites.stratum.isin(usable)).to_numpy()
        label, strata = sites.label.to_numpy(bool)[keep], sites.stratum.to_numpy()[keep]
        scores = {n: s[keep] for n, s in scores.items()}
        rows += [dict(calling=calling, status=status, sites=len(label), **r)
                 for r in hc_compare(label, scores, sites.block.to_numpy()[keep], strata, usable)]
        for name, score in scores.items():
            for d in usable:
                here = strata == d
                ap, p = me.average_precision(label[here], score[here]), label[here].mean()
                deciles.append(dict(calling=calling, score=name, decile=d + 1, n=int(here.sum()), prevalence=p, AP=ap,
                                    AP_minus_prevalence=ap - p, unscored=int(np.isneginf(score[here]).sum())))
    f.save(rows, out / "hc_scores.tsv")
    f.save(pd.DataFrame(deciles), out / "hc_scores_per_decile.tsv")


# ── Command line ─────────────────────────────────────────────────────────────

def parse(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, help="new folder")
    parser.add_argument("--workers", type=int, default=3)
    stage = parser.add_mutually_exclusive_group()
    stage.add_argument("--hc-digests", action="store_true", help="Part B stage 0, needs --hc-approved-by")
    stage.add_argument("--hc-prevalence", action="store_true", help="Part B stage 1, needs --hc-approved-by")
    stage.add_argument("--hc-score", metavar="STAGE1_FOLDER", help="Part B stage 2, needs --hc-approved-by")
    parser.add_argument("--hc-approved-by", help="who approved Part B, and when")
    parser.add_argument("--hc-call-digests", metavar="FILE", help="call_digests.json of stage 0, for --hc-prevalence")
    parser.add_argument("--hc-cell-mismatched-null", action="store_true",
                        help="owner option: HFFc6, IMR90 and GM12878 as null pairs; without it HC is undecided")
    args = parser.parse_args(argv)
    if (args.hc_digests or args.hc_prevalence or args.hc_score) and not (args.hc_approved_by or "").strip():
        parser.error("Part B is a draft and off by default: name the owner's approval with --hc-approved-by")
    if args.hc_cell_mismatched_null and not args.hc_prevalence:
        parser.error("--hc-cell-mismatched-null belongs to --hc-prevalence")
    if bool(args.hc_call_digests) != args.hc_prevalence:
        parser.error("--hc-prevalence and --hc-call-digests belong together")
    return args


def main(argv=None):
    args = parse(argv)
    if socket.gethostname().startswith("cli-"):
        raise SystemExit("compute nodes only")
    out = new_folder(args.out)
    if args.hc_digests:
        hc_digests(out)
    elif args.hc_prevalence:
        hc_prevalence(out, args.hc_approved_by, args.hc_cell_mismatched_null, args.hc_call_digests)
    elif args.hc_score:
        hc_score(out, args.hc_score)
    else:
        part_a(out, args.workers)
    code = os.environ.get("SNAP_CODE_PROVENANCE")
    (out / "provenance.json").write_text(json.dumps(dict(
        arguments=vars(args), code=json.loads(Path(code).read_text()) if code else None,
        inputs={path: sha256(path) for path in sorted(INPUTS)}), indent=2) + "\n")
    (out / "COMPLETE").touch()


if __name__ == "__main__":
    main()
