#!/usr/bin/env python3
"""Held-out aggregate TAD analysis with external software only (cooltools, coolpup.py).

Mode A piles up windows centred on called boundaries, mode B piles up rescaled domains.
Pileups are drawn by coolpup.py; the scalars are computed per locus from the same
log2(O/E) definition, because an interval needs one value per locus.

  BC = W - X   W: O/E within the two flanks, X: O/E across the point (log2 of means)
  E  = d * (BC_B - BC_A), d = +1 strengthened, -1 weakened
  DS = O/E inside a domain - O/E between the domain and its flanks (log2 of means)

Both modes subtract a matched background whose strata use the calling matrix of A only.
"""
import argparse
import json
import logging
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cooler
import cooltools
import numpy as np
import pandas as pd

from benchmark.contract import SAMPLE_UNITS_PATH, load_contract
from benchmark.resampling import block_labels, bootstrap_mean
from benchmark.schema import STRENGTHENED, WEAKENED, read_table, write_table

SIGN = {STRENGTHENED: 1.0, WEAKENED: -1.0}
MIN_DISTINCT_CONTROLS = 20


# ── leakage ──────────────────────────────────────────────────────────────────

def library_ids(sample_ids, table=SAMPLE_UNITS_PATH):
    """Libraries of samples by exact lookup; names are never parsed."""
    units = pd.read_csv(table, sep="\t", dtype=str, keep_default_na=False)
    result = set()
    for sample in sample_ids:
        rows = units[units["sample_id"].eq(sample)]
        if len(rows) != 1:
            raise ValueError(f"sample {sample!r} is registered {len(rows)} times in {table}")
        if rows["library_ids"].iloc[0] in ("", "NA"):
            raise ValueError(f"sample {sample!r} has no registered libraries, so leakage cannot be excluded")
        result |= {name.strip() for name in rows["library_ids"].iloc[0].split(";") if name.strip()}
    return result


def check_holdout(calling, scoring):
    """Calls may only be scored on libraries that did not produce them."""
    calling, scoring = set(calling), set(scoring)
    if not calling or not scoring:
        raise ValueError("calling and scoring library ids are both required")
    shared = calling & scoring
    if shared:
        raise ValueError(f"leakage: calling and scoring share libraries {sorted(shared)}")


# ── O/E ──────────────────────────────────────────────────────────────────────

class ObservedExpected:
    """Balanced O/E of one matrix with the cooltools cis expected."""

    def __init__(self, uri):
        self.settings = load_contract()["ata"]
        self.uri = str(uri)
        self.clr = cooler.Cooler(self.uri)
        self.resolution = self.clr.binsize
        self.ignore = 2
        self.expected = cooltools.expected_cis(self.clr, ignore_diags=self.ignore)
        self._by_distance = {chrom: group.sort_values("dist")["balanced.avg"].to_numpy()
                             for chrom, group in self.expected.groupby("region1", observed=True)}
        self._bands = {}

    def band(self, chrom, width):
        """Array [distance, bin] of O/E for pixels (bin, bin + distance); masked pixels are NaN."""
        if (chrom, width) not in self._bands:
            first, last = self.clr.extent(chrom)
            weight = self.clr.bins()["weight"].fetch(chrom).to_numpy()
            n = last - first
            band = np.zeros((width, n))
            pixels = self.clr.matrix(balance=False, as_pixels=True, sparse=True).fetch(chrom)
            i, j = pixels["bin1_id"].to_numpy() - first, pixels["bin2_id"].to_numpy() - first
            keep = j - i < width
            band[(j - i)[keep], i[keep]] = pixels["count"].to_numpy()[keep]
            expected = self._by_distance[chrom]
            for distance in range(width):
                if distance < self.ignore or distance >= len(expected) or distance >= n:
                    band[distance] = np.nan
                    continue
                band[distance, :n - distance] *= weight[:n - distance] * weight[distance:]
                band[distance, n - distance:] = np.nan
                band[distance] /= expected[distance] if expected[distance] > 0 else np.nan
            self._bands[chrom, width] = band
        return self._bands[chrom, width]

    def square(self, chrom, first, last):
        """Dense O/E of bins [first, last) of a chromosome."""
        offset = self.clr.offset(chrom)
        matrix = self.clr.matrix(balance=True)[offset + first:offset + last, offset + first:offset + last]
        distance = np.abs(np.subtract.outer(np.arange(last - first), np.arange(last - first)))
        expected = self._by_distance[chrom][distance]
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where((distance >= self.ignore) & (expected > 0), matrix / expected, np.nan)


def _log2(values):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(values > 0, np.log2(values), np.nan)


def _quadrant_offsets(resolution):
    """Bin offsets of one flank: a 100 kb quadrant beyond the excluded 20 kb centre."""
    settings = load_contract()["ata"]["boundary_ata"]
    first = settings["exclude_center_bp"] // 2 // resolution + 1
    return np.arange(first, first + settings["quadrant_bp"] // resolution)


def boundary_contrast(oe, chrom):
    """BC of a boundary placed in every bin of the chromosome (NaN where too few pixels are valid)."""
    offsets = _quadrant_offsets(oe.resolution)
    band = oe.band(chrom, 2 * offsets[-1] + 1)
    n = band.shape[1]
    totals = {"X": np.zeros(n), "W": np.zeros(n)}
    valid = {"X": np.zeros(n), "W": np.zeros(n)}
    possible = {"X": 0, "W": 0}

    def add(region, distance, shift):
        """Add pixel (centre + shift, centre + shift + distance) for every centre."""
        possible[region] += 1
        centre = np.arange(max(0, -shift), min(n, n - shift - distance))
        if not len(centre):
            return
        values = band[distance, centre + shift]
        good = np.isfinite(values)
        totals[region][centre[good]] += values[good]
        valid[region][centre[good]] += 1

    for left in offsets:
        for right in offsets:
            add("X", left + right, -left)
    for near in offsets:
        for far in offsets[offsets - near >= oe.ignore]:
            add("W", far - near, near)
            add("W", far - near, -far)
    fraction = load_contract()["ata"]["boundary_ata"]["min_valid_pixel_fraction"]
    means = {}
    for region in ("X", "W"):
        enough = valid[region] >= fraction * possible[region]
        means[region] = np.where(enough, totals[region] / np.maximum(valid[region], 1), np.nan)
    return _log2(means["W"]) - _log2(means["X"])


def domain_score(oe, chrom, start, end):
    """DS of one domain against flanks of one domain length."""
    size = oe.resolution
    first, last = start // size, -(-end // size)
    length, n = last - first, oe.clr.extent(chrom)[1] - oe.clr.offset(chrom)
    low, high = max(0, first - length), min(n, last + length)
    square = oe.square(chrom, low, high)
    inside = slice(first - low, last - low)
    upper = np.triu(np.ones((length, length), bool), oe.ignore)
    within = square[inside, inside][upper]
    between = np.concatenate([square[:first - low, inside].ravel(), square[inside, last - low:].ravel()])
    fraction = load_contract()["ata"]["boundary_ata"]["min_valid_pixel_fraction"]
    means = [np.nanmean(part) if len(part) and np.isfinite(part).mean() >= fraction else np.nan
             for part in (within, between)]
    return float(_log2(means[0]) - _log2(means[1]))


def domain_score_track(oe, chrom, length, max_length=None):
    """DS of an interval of ``length`` bins starting in every bin, equal to ``domain_score``.

    NaN where one interval length does not fit on both sides.
    """
    band = oe.band(chrom, 2 * (max_length or length))
    n = band.shape[1]
    starts, result = np.arange(length, n - 2 * length + 1), np.full(n, np.nan)
    if not len(starts):
        return result
    totals = {"within": np.zeros(len(starts)), "between": np.zeros(len(starts))}
    valid = {"within": np.zeros(len(starts)), "between": np.zeros(len(starts))}
    possible = {"within": 0, "between": 0}
    for distance in range(1, 2 * length):
        values = band[distance]
        good = np.isfinite(values)
        total = np.append(0, np.cumsum(np.where(good, values, 0)))
        count = np.append(0, np.cumsum(good))
        # Offsets of the first bin of a pixel: inside the interval, across its start, across its end.
        spans = [("within", 0, length - distance)] if distance >= oe.ignore else []
        spans += [("between", max(-length, -distance), min(0, length - distance)),
                  ("between", max(0, length - distance), min(length, 2 * length - distance))]
        for part, low, high in spans:
            if high > low:
                possible[part] += high - low
                totals[part] += total[starts + high] - total[starts + low]
                valid[part] += count[starts + high] - count[starts + low]
    fraction = load_contract()["ata"]["boundary_ata"]["min_valid_pixel_fraction"]
    means = [np.where(valid[part] >= max(1, fraction * possible[part]), totals[part] / np.maximum(valid[part], 1),
                      np.nan) for part in ("within", "between")]
    result[starts] = _log2(means[0]) - _log2(means[1])
    return result


# ── mode A ───────────────────────────────────────────────────────────────────

def _quintile(values, reference=None):
    """Quintile 0..4 of each value, -1 when missing; the edges come from ``reference`` when given."""
    values = np.asarray(values, float)
    reference = values if reference is None else np.asarray(reference, float)
    result = np.full(len(values), -1)
    good, known = np.isfinite(values), reference[np.isfinite(reference)]
    if len(known):
        edges = np.unique(np.quantile(known, [0.2, 0.4, 0.6, 0.8]))
        result[good] = np.searchsorted(edges, values[good], side="right")
    return result


def _gap_distance(bad):
    index = np.arange(len(bad))
    if not bad.any():
        return np.full(len(bad), np.inf)
    where = np.flatnonzero(bad)
    right = np.searchsorted(where, index).clip(0, len(where) - 1)
    left = (right - 1).clip(0)
    return np.minimum(np.abs(where[right] - index), np.abs(where[left] - index)).astype(float)


def _strata(baseline, coverage, bad):
    """Matching covariates of every bin: baseline strength, joint coverage and distance to a gap."""
    distance = np.where(np.isinf(_gap_distance(bad)), len(bad), _gap_distance(bad))
    return np.stack([_quintile(baseline), _quintile(coverage), _quintile(distance)], axis=1)


def boundary_scores(calls, scoring_a, scoring_b, calling_a, seed=None):
    """Per-locus E and |delta BC| on the scoring matrices with matched background controls.

    The baseline strength used for matching comes from the calling matrix of A, so the
    controls are not selected on the noise of the scoring matrix.
    """
    settings = load_contract()["ata"]
    seed = settings["bootstrap"]["seed"] if seed is None else seed
    wanted = settings["matched_background"]["controls_per_locus"]
    rng = np.random.default_rng(seed)
    size = scoring_a.resolution
    if len({oe.resolution for oe in (scoring_a, scoring_b, calling_a)}) != 1:
        raise ValueError("calling and scoring matrices have different resolutions")
    parts = []
    for chrom, group in calls.groupby("chrom", sort=True):
        bc_a, bc_b = boundary_contrast(scoring_a, chrom), boundary_contrast(scoring_b, chrom)
        change = bc_b - bc_a
        weights = [oe.clr.bins()["weight"].fetch(chrom).to_numpy() for oe in (scoring_a, scoring_b)]
        # The balancing weight is the inverse of coverage, so the larger weight is the poorer sample.
        coverage = -np.maximum(*weights)
        strata = _strata(boundary_contrast(calling_a, chrom), coverage, np.isnan(coverage))
        bins = group["point_bp"].to_numpy() // size
        free = np.isfinite(change) & (strata >= 0).all(axis=1)
        reach = settings["boundary_ata"]["quadrant_bp"] // size
        for bin_ in bins:
            free[max(0, bin_ - reach):bin_ + reach + 1] = False
        part = group[["chrom", "start", "end", "point_bp", "direction", "change_class", "score", "rank"]].copy()
        part["bc_a"], part["bc_b"], part["delta_bc"] = bc_a[bins], bc_b[bins], change[bins]
        part["d"] = part["direction"].map(SIGN)
        control_mean, control_abs, control_n = [], [], []
        for bin_ in bins:
            pool = np.flatnonzero(free & (strata == strata[bin_]).all(axis=1)) if strata[bin_].min() >= 0 else []
            control_n.append(len(pool))
            if len(pool) < MIN_DISTINCT_CONTROLS:
                control_mean.append(np.nan)
                control_abs.append(np.nan)
                continue
            picked = change[rng.choice(pool, wanted, replace=len(pool) < wanted)]
            control_mean.append(picked.mean())
            control_abs.append(np.abs(picked).mean())
        part["control_delta_bc"], part["control_abs_delta_bc"] = control_mean, control_abs
        part["n_distinct_controls"] = control_n
        parts.append(part)
    if not parts:
        return pd.DataFrame()
    table = pd.concat(parts, ignore_index=True)
    table["matched"] = table["n_distinct_controls"] >= MIN_DISTINCT_CONTROLS
    table["E"] = table["d"] * table["delta_bc"]
    table["E_minus_background"] = table["d"] * (table["delta_bc"] - table["control_delta_bc"])
    table["abs_delta_bc"] = table["delta_bc"].abs()
    table["abs_minus_background"] = table["abs_delta_bc"] - table["control_abs_delta_bc"]
    return table


def summarize(table, metrics, chrom_sizes, position):
    """Mean of each per-locus metric with its block-bootstrap interval."""
    rows = []
    blocks = block_labels(table["chrom"], table[position], chrom_sizes) if len(table) else np.array([])
    for metric in metrics:
        values = table[metric].to_numpy(float) if len(table) else np.array([])
        rows.append({"metric": metric, "n_loci": len(table), **bootstrap_mean(values, blocks)})
    return pd.DataFrame(rows)


# ── mode B ───────────────────────────────────────────────────────────────────

def usable_domains(domains, chrom_sizes):
    settings = load_contract()["ata"]["rescaled_domain_ata"]
    length = domains["end"] - domains["start"]
    # One full domain length must fit on both sides, otherwise coolpup.py drops the domain as well.
    room = (domains["start"] >= length) & (domains["end"] + length <= domains["chrom"].map(chrom_sizes))
    return domains[length.between(settings["min_domain_bp"], settings["max_domain_bp"]) & room]


def _spaced_windows(starts, length, taken):
    """Greedy choice, left to right, of windows that overlap neither each other nor ``taken`` intervals."""
    chosen, reached = [], -1
    for start in starts:
        if start >= reached and not any(start < end and first < start + length for first, end in taken):
            chosen.append(start)
            reached = start + length
    return np.array(chosen, dtype=int)


def domain_scores(domains, scoring_a, scoring_b, calling_a, neutral, called=None, seed=None):
    """Per-domain delta DS on the scoring matrices with matched background controls.

    Controls are neutral TADs of the same chromosome that are not called, from the same quintile
    of length and of DS in the CALLING matrix of A. When a stratum holds too few, windows of the
    same length and DS quintile are added; their centre lies at least one domain length from every
    called domain, and they do not overlap each other, so 20 controls are 20 separate places.
    ``called`` is the whole call set when ``domains`` is only its usable part.
    """
    settings = load_contract()["ata"]
    seed = settings["bootstrap"]["seed"] if seed is None else seed
    wanted = settings["matched_background"]["controls_per_locus"]
    called = domains if called is None else called
    size = scoring_a.resolution
    if len({oe.resolution for oe in (scoring_a, scoring_b, calling_a)}) != 1:
        raise ValueError("calling and scoring matrices have different resolutions")
    step = max(1, settings["matched_background"]["domain"]["window_step_bp"] // size)
    neutral = usable_domains(neutral, {chrom: int(value) for chrom, value in scoring_a.clr.chromsizes.items()})
    rng = np.random.default_rng(seed)
    table = domains[["domain_id", "chrom", "start", "end", "direction", "score", "rank"]].reset_index(drop=True)
    names = ["ds_a", "ds_b", "control_delta_ds", "control_abs_delta_ds", "n_control_tads", "n_control_windows"]
    values = {name: np.full(len(table), 0 if name.startswith("n_") else np.nan) for name in names}
    for chrom, group in table.groupby("chrom", sort=True):
        def bins_of(frame):
            """Distinct (first, last) bins of the intervals on this chromosome."""
            frame = frame[frame["chrom"].eq(chrom)]
            return list(zip(frame["start"] // size, -(-frame["end"] // size)))

        own, blocked = bins_of(group), sorted(set(bins_of(called)))
        pool = np.array(sorted(set(bins_of(neutral)) - set(blocked)), dtype=int).reshape(-1, 2)
        longest = max(last - first for first, last in [*own, *map(tuple, pool)])
        tracks = {}

        def score(oe, first, length):
            if (oe.uri, length) not in tracks:
                tracks[oe.uri, length] = domain_score_track(oe, chrom, length, longest)
            return tracks[oe.uri, length][first]

        def change(intervals):
            return np.array([score(scoring_b, a, b - a) - score(scoring_a, a, b - a) for a, b in intervals], float)

        def baseline(intervals):
            return np.array([score(calling_a, a, b - a) for a, b in intervals], float)

        # Every quintile edge comes from the TADs of this chromosome, never from the added windows.
        everything = sorted({*own, *map(tuple, pool)})
        lengths, strengths = np.array([b - a for a, b in everything]), baseline(everything)
        pool_change = change(pool)
        pool_strata = np.stack([_quintile(pool[:, 1] - pool[:, 0], lengths), _quintile(baseline(pool), strengths)], 1)
        own_strata = np.stack([_quintile([b - a for a, b in own], lengths), _quintile(baseline(own), strengths)], 1)
        for row, (first, last), stratum in zip(group.index, own, own_strata):
            length = last - first
            values["ds_a"][row], values["ds_b"][row] = (score(oe, first, length) for oe in (scoring_a, scoring_b))
            if stratum.min() < 0:
                continue
            same = np.isfinite(pool_change) & (pool_strata == stratum).all(axis=1)
            controls = pool_change[same]
            values["n_control_tads"][row] = len(controls)
            if len(controls) < MIN_DISTINCT_CONTROLS:
                starts = np.arange(0, scoring_a.clr.extent(chrom)[1] - scoring_a.clr.offset(chrom), step)
                delta = score(scoring_b, starts, length) - score(scoring_a, starts, length)
                free = np.isfinite(delta) & (_quintile(score(calling_a, starts, length), strengths) == stratum[1])
                centre = starts + length / 2
                for low, high in blocked:
                    free &= np.maximum(low - centre, centre - high) >= length
                extra = _spaced_windows(starts[free], length, pool[same])
                values["n_control_windows"][row] = len(extra)
                controls = np.concatenate([controls, score(scoring_b, extra, length) - score(scoring_a, extra, length)])
            if len(controls) < MIN_DISTINCT_CONTROLS:
                continue
            picked = rng.choice(controls, wanted, replace=len(controls) < wanted)
            values["control_delta_ds"][row], values["control_abs_delta_ds"][row] = picked.mean(), np.abs(picked).mean()
    table = table.assign(**values)
    table["n_distinct_controls"] = table["n_control_tads"] + table["n_control_windows"]
    table["matched"] = table["n_distinct_controls"] >= MIN_DISTINCT_CONTROLS
    sign = table["direction"].map(SIGN).astype(float)
    table["delta_ds"] = table["ds_b"] - table["ds_a"]
    table["directed_delta_ds"] = sign * table["delta_ds"]
    table["directed_minus_background"] = sign * (table["delta_ds"] - table["control_delta_ds"])
    table["abs_delta_ds"] = table["delta_ds"].abs()
    table["abs_minus_background"] = table["abs_delta_ds"] - table["control_abs_delta_ds"]
    return table


# ── pileups ──────────────────────────────────────────────────────────────────

def pileup(oe, features, *, rescale=False):
    """Mean O/E by coolpup.py, then log2."""
    from coolpuppy import coolpup
    logging.getLogger("coolpuppy").setLevel(logging.WARNING)
    settings = load_contract()["ata"]
    if rescale:
        frame = features[["chrom", "start", "end"]]
        options = {"rescale": True, "rescale_flank": 1, "rescale_size": settings["rescaled_domain_ata"]["rescaled_bins"]}
        shape = options["rescale_size"]
    else:
        start = features["point_bp"] // oe.resolution * oe.resolution
        frame = pd.DataFrame({"chrom": features["chrom"], "start": start, "end": start + oe.resolution})
        flank = settings["boundary_ata"]["half_window_bp"]
        options = {"flank": flank}
        shape = 2 * flank // oe.resolution + 1
    if frame.empty:
        return np.full((shape, shape), np.nan), 0
    result = coolpup.pileup(oe.clr, frame.reset_index(drop=True), features_format="bed", expected_df=oe.expected,
                            local=True, min_diag=oe.ignore, nproc=1, **options)
    if result.empty:
        return np.full((shape, shape), np.nan), 0
    return _log2(np.asarray(result["data"].iloc[0], float)), int(result["n"].iloc[0])


def color_limits():
    scale = load_contract()["ata"]["color_scale"]
    return {name: (scale[name]["vmin"], scale[name]["vmax"]) for name in ("per_condition", "difference_B_minus_A")}


def clipped_fraction(matrix, limits):
    finite = matrix[np.isfinite(matrix)]
    return float(((finite < limits[0]) | (finite > limits[1])).mean()) if len(finite) else np.nan


def draw(panels, summary, metric_pair, path, title):
    """One row per direction: A, B and B - A on the locked scales; the undirected contrast beside them."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    limits, cmap = color_limits(), load_contract()["ata"]["color_scale"]["colormap"]
    with plt.rc_context({"font.family": "DejaVu Sans", "pdf.fonttype": 42}):
        figure = plt.figure(figsize=(7.2, 1.0 + 1.7 * len(panels)), constrained_layout=True)
        grid = figure.add_gridspec(len(panels), 4, width_ratios=[1, 1, 1, 0.9])
        for row, (name, content) in enumerate(panels.items()):
            for column, label in enumerate(("A", "B", "B - A")):
                axis = figure.add_subplot(grid[row, column])
                low, high = limits["difference_B_minus_A" if column == 2 else "per_condition"]
                shown = axis.imshow(content[label], cmap=cmap, vmin=low, vmax=high, interpolation="nearest")
                axis.set_xticks([])
                axis.set_yticks([])
                if row == 0:
                    axis.set_title(label, fontsize=8)
                if column == 0:
                    axis.set_ylabel(f"{name}\n(n = {content['n']})", fontsize=7)
                bar = figure.colorbar(shown, ax=axis, shrink=0.7, ticks=[low, 0, high])
                bar.ax.tick_params(labelsize=6)
        axis = figure.add_subplot(grid[:, 3])
        rows = summary.set_index("metric").loc[list(metric_pair)]
        for index, row in enumerate(rows.itertuples()):
            axis.plot(index, row.value, "o", color="black", markersize=4)
            if np.isfinite(row.ci_low):
                axis.plot([index, index], [row.ci_low, row.ci_high], color="black", linewidth=1)
        axis.axhline(0, color="0.6", linewidth=0.6)
        axis.set_xlim(-0.6, 1.6)
        axis.set_xticks([0, 1], ["directed", "undirected"], fontsize=7)
        axis.tick_params(axis="y", labelsize=6)
        axis.set_ylabel("mean contrast (log2 O/E)", fontsize=7)
        figure.suptitle(title, fontsize=8)
        figure.savefig(path)
        plt.close(figure)
    return path


# ── evaluation ───────────────────────────────────────────────────────────────

def evaluate(calls, *, mode, operating_point, calling_a, scoring_a, scoring_b, calling_libraries,
             scoring_libraries, out_prefix, title="", neutral=None):
    """Score one call set in one fold and write scalars, matrices and the figure.

    Domain mode needs ``neutral``, the neutral TAD union that supplies the background controls.
    """
    check_holdout(calling_libraries, scoring_libraries)
    sizes = {chrom: int(length) for chrom, length in scoring_a.clr.chromsizes.items()}
    prefix = Path(out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    if mode == "boundary":
        used = calls
        loci = boundary_scores(calls, scoring_a, scoring_b, calling_a)
        metrics = ["E", "E_minus_background", "abs_delta_bc", "abs_minus_background"]
        pair, position = ("E_minus_background", "abs_minus_background"), "point_bp"
    elif mode == "domain":
        if neutral is None:
            raise ValueError("domain ATA needs the neutral TADs for its matched background")
        used = usable_domains(calls, sizes)
        loci = domain_scores(used, scoring_a, scoring_b, calling_a, neutral, called=calls)
        metrics = ["directed_delta_ds", "directed_minus_background", "abs_delta_ds", "abs_minus_background"]
        pair, position = ("directed_minus_background", "abs_minus_background"), "start"
    else:
        raise ValueError(f"unknown ATA mode {mode}")
    summary = summarize(loci, metrics, sizes, position)
    limits, panels, arrays, clipped = color_limits(), {}, {}, []
    for name, direction in (("weakened", WEAKENED), ("strengthened", STRENGTHENED), ("all calls", None)):
        chosen = used if direction is None else used[used["direction"].eq(direction)]
        (a, n), (b, _) = (pileup(oe, chosen, rescale=mode == "domain") for oe in (scoring_a, scoring_b))
        panels[name] = {"A": a, "B": b, "B - A": b - a, "n": n}
        for label, matrix, scale in (("A", a, "per_condition"), ("B", b, "per_condition"),
                                     ("B_minus_A", b - a, "difference_B_minus_A")):
            arrays[f"{name.replace(' ', '_')}.{label}"] = matrix
            clipped.append({"panel": name, "matrix": label, "n": n, "vmin": limits[scale][0],
                            "vmax": limits[scale][1], "clipped_fraction": clipped_fraction(matrix, limits[scale])})
    summary.insert(0, "mode", mode)
    summary.insert(1, "operating_point", operating_point)
    summary["n_input"], summary["n_used"] = len(calls), len(used)
    if len(loci):
        summary["n_unmatched"] = int((~loci["matched"]).sum())
    write_table(summary, f"{prefix}.summary.tsv")
    write_table(loci, f"{prefix}.loci.tsv")
    write_table(pd.DataFrame(clipped), f"{prefix}.scale.tsv")
    np.savez_compressed(f"{prefix}.pileup.npz", **arrays)
    draw(panels, summary, pair, f"{prefix}.pdf", title or f"{mode} ATA, {operating_point}")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--calls", required=True)
    parser.add_argument("--mode", choices=["boundary", "domain"], required=True)
    parser.add_argument("--calling-a", required=True, help="cooler URI of A in the calling replicate")
    parser.add_argument("--scoring-a", required=True)
    parser.add_argument("--scoring-b", required=True)
    parser.add_argument("--calling-samples", nargs="+", required=True, help="sample_id values of the unit table")
    parser.add_argument("--scoring-samples", nargs="+", required=True)
    parser.add_argument("--neutral-domains", help="shared/union_domains.tsv; required with --mode domain")
    parser.add_argument("--top-k", type=int)
    parser.add_argument("--threshold", type=float, help="equal-FPR score threshold")
    parser.add_argument("--out-prefix", required=True)
    args = parser.parse_args()
    if args.mode == "domain" and not args.neutral_domains:
        parser.error("--mode domain needs --neutral-domains")
    from benchmark.metrics_evaluator import operating_sets
    libraries = library_ids(args.calling_samples), library_ids(args.scoring_samples)
    check_holdout(*libraries)
    calls = read_table(args.calls, args.mode)
    neutral = read_table(args.neutral_domains) if args.neutral_domains else None
    matrices = {name: ObservedExpected(getattr(args, name)) for name in ("calling_a", "scoring_a", "scoring_b")}
    for name, (subset, note) in operating_sets(calls, args.top_k, args.threshold).items():
        summary = evaluate(subset, mode=args.mode, operating_point=name, **matrices,
                           calling_libraries=libraries[0], scoring_libraries=libraries[1], neutral=neutral,
                           out_prefix=f"{args.out_prefix}.{args.mode}.{name}")
        print(json.dumps({"operating_point": name, **note}), summary.to_string(index=False), sep="\n")


if __name__ == "__main__":
    main()
