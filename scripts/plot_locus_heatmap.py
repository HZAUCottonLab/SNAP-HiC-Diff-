#!/usr/bin/env python3
"""Render one comparable Hi-C figure per rearrangement locus.

Two sample rows, six stages, square B-A Diff, boundary tracks and IS curves.
Colour norms are shared
between the two samples inside a figure, never across figures.
"""

import argparse
import json
import os
import sys
import traceback
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm, LogNorm
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextToPath
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.ndimage import gaussian_filter
import cooler

from locus_heatmap_common import MANIFEST_COLUMNS, write_atomic, output_paths
from locus_heatmap_config import parse_locus_heatmap_settings
from locus_heatmap_tracks import TrackCache, track_inputs_sha256, track_source_paths
from locus_heatmap_common import write_json_if_changed
from verify_locus_heatmap_provenance import validate_report, source_paths, sha256
from sliding_window import _build_2d_gap_masks, classify_gap_bins, global_robust_zscore

plt.rcParams['ps.fonttype'] = 42
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']

SEQUENTIAL_CMAP = "YlOrRd"
DIVERGING_CMAP = "RdBu_r"
MASKED_COLOUR = "0.85"
BOUNDARY_COLOUR = "white"
POINT_COLOUR = "black"
DIAGONAL_SKIP = 1


class MissingWeightError(RuntimeError):
    """A balanced cooler exists but carries no ICE weights."""


class BatchCache:
    """Per-batch reuse of the expensive, per-chromosome inputs.

    One batch is one process. Loading the whole chromosome's ln(O/E) for every
    locus, and opening the same cooler for every locus, is what took a real
    50-locus job through its memory ceiling before it wrote a single figure.

    Cooler handles are kept for the process lifetime: `cooler.Cooler` reads only
    the chromosome sizes and the info group, and every `matrix(...).fetch(...)`
    opens and closes the HDF5 file itself, so a retained handle holds no open
    file and no pixel data. The sparse ln(O/E) matrices are far larger, so they
    are dropped as soon as the batch moves off their chromosome: the batch holds
    one chromosome, never all of them.
    """

    def __init__(self):
        self.coolers = {}
        self.matrices = {}
        self.gap_cache = {}

    def cooler(self, path):
        handle = self.coolers.get(path)
        if handle is None:
            handle = self.coolers[path] = cooler.Cooler(path)
        return handle

    def oe_matrix(self, path, chrom):
        key = (path, chrom)
        matrix = self.matrices.get(key)
        if matrix is None:
            # A batch deals loci round-robin across point states, so its
            # chromosomes need not be contiguous: returning to chr1 after chr2
            # re-loads it. That costs at most one load per contiguous run, and
            # keeps the peak at one chromosome instead of the genome.
            self._release_chromosomes_other_than(chrom)
            matrix = self.matrices[key] = sp.load_npz(path).tocsr()
        return matrix

    def gap_classes(self, path, chrom, chrom_size, resolution, max_fill_bins):
        key = (path, chrom, chrom_size, resolution, max_fill_bins)
        if key not in self.gap_cache:
            self._release_chromosomes_other_than(chrom)
            if resolution <= 0 or chrom_size < 0:
                raise ValueError("invalid chromosome grid")
            table = pd.read_csv(path, sep="\t")
            if not {"chrom", "bin_start", "bin_end"}.issubset(table.columns):
                raise ValueError("invalid gap TSV columns")
            mask = np.zeros((chrom_size + resolution - 1) // resolution, dtype=bool)
            for row in table.itertuples(index=False):
                if row.chrom != chrom:
                    raise ValueError("gap chromosome mismatch")
                start, end = row.bin_start, row.bin_end
                if (not np.isfinite(start) or not np.isfinite(end) or start < 0
                        or start % resolution or start >= chrom_size
                        or end != min(start + resolution, chrom_size)):
                    raise ValueError("gap grid mismatch")
                mask[int(start) // resolution] = True
            self.gap_cache[key] = classify_gap_bins(mask, max_fill_bins=max_fill_bins)
        return self.gap_cache[key]

    def _release_chromosomes_other_than(self, chrom):
        for key in [key for key in self.gap_cache if key[1] != chrom]:
            del self.gap_cache[key]
        for key in [key for key in self.matrices if key[1] != chrom]:
            del self.matrices[key]


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batches", required=True)
    parser.add_argument("--batch-id", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--comparison", required=True)
    parser.add_argument("--raw-a", nargs="+", default=[])
    parser.add_argument("--raw-b", nargs="+", default=[])
    parser.add_argument("--iced-a", nargs="+", default=[])
    parser.add_argument("--iced-b", nargs="+", default=[])
    parser.add_argument("--oe-a", nargs="+", default=[])
    parser.add_argument("--oe-b", nargs="+", default=[])
    parser.add_argument("--gaps-a", nargs="+", default=[])
    parser.add_argument("--gaps-b", nargs="+", default=[])
    parser.add_argument("--boundary-events", default=None)
    parser.add_argument("--boundaries-a", required=True)
    parser.add_argument("--boundaries-b", required=True)
    parser.add_argument("--provenance-report", required=True)
    parser.add_argument("--viewport", nargs=2, type=int)
    return parser.parse_args(argv)


# ── input plumbing ────────────────────────────────────────────────────────────

def _index_by_chrom(paths, suffix):
    indexed = {}
    for path in paths:
        name = Path(path).name
        if not name.endswith(suffix):
            raise ValueError(f"{path} does not end with {suffix}")
        chrom = name[: -len(suffix)]
        chrom = chrom.rsplit("__", 1)[-1]
        if chrom in indexed:
            raise ValueError(f"duplicate {suffix} input for chromosome {chrom}")
        indexed[chrom] = path
    return indexed


def genome_raw_total(paths, cache=None):
    """Genome-wide raw pixel total, summed across per-chromosome coolers."""
    total = 0.0
    for path in paths:
        handle = cache.cooler(path) if cache is not None else cooler.Cooler(path)
        total += float(handle.info.get("sum", 0.0))
    return total


# ── matrix assembly ───────────────────────────────────────────────────────────

def common_chrom_sizes(a: dict, b: dict) -> dict:
    """Only shared chromosomes, clipped to the shorter sample's length."""
    return {chrom: min(int(a[chrom]), int(b[chrom])) for chrom in a.keys() & b.keys()}


def locus_interval(locus, settings, chrom_sizes):
    resolution = settings.resolution
    lo = max(0, int(locus.event_start) - settings.context_bp)
    hi = min(int(chrom_sizes[locus.chrom]), int(locus.event_end) + settings.context_bp)
    return ((lo + resolution - 1) // resolution * resolution,
            hi // resolution * resolution)


def _densify_ln_oe(path, chrom, lo, hi, resolution, cache=None, *, diagnostics=None):
    """Slice one chromosome's sparse ln(O/E) and mark presence explicitly.

    The stored matrix holds only pixels where O/E was computable and positive;
    a zero in the densified array means "absent", not "ln(O/E) = 0".
    """
    if cache is not None:
        matrix = cache.oe_matrix(path, chrom)
    else:
        matrix = sp.load_npz(path).tocsr()
    lo_bin = lo // resolution
    hi_bin = hi // resolution
    if (matrix.shape[0] != matrix.shape[1] or lo < 0 or hi <= lo
            or lo % resolution or hi % resolution or hi_bin > matrix.shape[0]):
        raise ValueError(
            f"O/E grid mismatch for {chrom}:{lo}-{hi} at {resolution} bp: "
            f"source shape {matrix.shape} does not cover the requested complete bins"
        )
    block = matrix[lo_bin:hi_bin, lo_bin:hi_bin].tocoo()
    dense = np.zeros(block.shape, dtype=float)
    presence = np.zeros(block.shape, dtype=bool)
    dense[block.row, block.col] = block.data
    presence[block.row, block.col] = True
    if diagnostics is not None:
        diagnostics.update(sparse_unstored_pixels=int((~presence).sum()),
                           stored_nonfinite_pixels=int((presence & ~np.isfinite(dense)).sum()))
    return np.where(presence, dense, np.nan)


def _mask_diagonal(matrix, skip):
    masked = matrix.copy()
    n = masked.shape[0]
    idx = np.arange(n)
    masked[np.abs(idx[:, None] - idx[None, :]) <= skip] = np.nan
    return masked


def _gap_bin_mask(path, chrom, lo, hi, resolution, n_bins):
    mask = np.zeros(n_bins, dtype=bool)
    if path is None:
        return mask
    table = pd.read_csv(path, sep="\t")
    if table.empty:
        return mask
    rows = table[(table["chrom"] == chrom) & (table["bin_start"] >= lo) & (table["bin_start"] < hi)]
    for start in rows["bin_start"]:
        if not np.isfinite(start) or start % resolution:
            raise ValueError(f"gap grid mismatch for {chrom}: off-grid bin_start {start}")
        local = int(start) // resolution - lo // resolution
        if 0 <= local < n_bins:
            mask[local] = True
    return mask


def _nearest_source_indices(source_mask, target_mask):
    """Minimise the reference Euclidean score with 0.5 row/column discounts.

    An ordinary EDT candidate covers all unaligned sources. Only a source on
    the target's row or column can improve it through a discount; directional
    scans provide those candidates. Work and memory stay O(matrix cells),
    rather than O(targets * sources). Equal weighted minima may break ties
    differently from the reference's row-major scan.
    """
    from scipy.ndimage import distance_transform_edt

    indices = distance_transform_edt(~source_mask, return_distances=False, return_indices=True)
    y, x = np.where(target_mask)
    best_y, best_x = indices[0][target_mask], indices[1][target_mask]
    best_score = (np.hypot(y - best_y, x - best_x)
                  - 0.5 * (y == best_y) - 0.5 * (x == best_x))
    for axis in (0, 1):
        size = source_mask.shape[axis]
        coordinate = np.arange(size).reshape((-1, 1) if axis == 0 else (1, -1))
        before = np.maximum.accumulate(np.where(source_mask, coordinate, -size), axis=axis)
        after = np.flip(np.minimum.accumulate(
            np.flip(np.where(source_mask, coordinate, 2 * size), axis=axis), axis=axis), axis=axis)
        target_coordinate = y if axis == 0 else x
        for candidates in (before, after):
            candidate = candidates[target_mask]
            score = np.abs(target_coordinate - candidate) - 0.5
            better = (candidate >= 0) & (candidate < size) & (score < best_score)
            best_y[better] = candidate[better] if axis == 0 else y[better]
            best_x[better] = x[better] if axis == 0 else candidate[better]
            best_score[better] = score[better]
    return best_y, best_x


def fill_gaps_vectorized(sub_oe, gap_mask):
    """Replicate `_fill_gaps_2d_nearest` with a vectorised nearest lookup."""
    n = sub_oe.shape[0]
    idx = np.arange(n)
    diag_skip = np.abs(idx[:, None] - idx[None, :]) <= DIAGONAL_SKIP
    fill_cand, hard = _build_2d_gap_masks(gap_mask, n)
    nan_mask = np.isnan(sub_oe)

    fill_input = sub_oe.copy()
    fill_input[nan_mask] = 0.0
    if gap_mask.any():
        fill_input[diag_skip] = 0.0
    fill_input[hard] = 0.0

    target = np.zeros((n, n), dtype=bool)
    target[fill_cand] = True
    target[nan_mask] = True

    def _finalize(values):
        result = values.copy()
        result[hard] = np.nan
        result[diag_skip & ~hard] = np.nan
        return result

    if not target.any():
        return _finalize(fill_input)

    source = fill_input != 0.0
    if not source.any():
        result = fill_input.copy()
        result[target] = 0.0
        return _finalize(result)

    yy, xx = _nearest_source_indices(source, target)
    result = fill_input.copy()
    result[target] = fill_input[yy, xx]
    return _finalize(result)


def fill_gaps_classified(ln_oe, short_bins, hard_bins):
    values = np.asarray(ln_oe, dtype=float)
    n = len(short_bins)
    if values.shape != (n, n) or len(hard_bins) != n:
        raise ValueError("classified gap grid mismatch")
    short_bins = np.asarray(short_bins, dtype=bool)
    hard_bins = np.asarray(hard_bins, dtype=bool)
    if np.any(short_bins & hard_bins):
        raise ValueError("short and hard gap bins overlap")
    hard = hard_bins[:, None] | hard_bins[None, :]
    short = short_bins[:, None] | short_bins[None, :]
    positions = np.arange(n)
    diagonal = np.abs(positions[:, None] - positions[None, :]) <= DIAGONAL_SKIP
    excluded = hard | diagonal
    sources = np.isfinite(values) & ~excluded
    targets = (short | ~np.isfinite(values)) & ~excluded
    result = values.copy()
    result[~np.isfinite(result) | excluded] = np.nan
    if sources.any() and targets.any():
        yy, xx = _nearest_source_indices(sources, targets)
        result[targets] = values[yy, xx]
    elif targets.any():
        result[targets] = np.nan
    return result


def build_panels(ln_oe, gap_mask, sigma, *, gap_classes=None):
    """Derive Fill gap, Z-score and Gaussian exactly as sliding_window does."""
    filled = (fill_gaps_vectorized(ln_oe, gap_mask) if gap_classes is None
              else fill_gaps_classified(ln_oe, *gap_classes))
    zscore = global_robust_zscore(filled)
    nan_mask = np.isnan(zscore)
    temp = zscore.copy()
    temp[nan_mask] = 0.0
    smoothed = gaussian_filter(temp, sigma=sigma, mode="constant", cval=0.0)
    smoothed[nan_mask] = np.nan
    return filled, zscore, smoothed


def hard_gap_mask(gap_mask, n_bins):
    return _build_2d_gap_masks(gap_mask, n_bins)[1]


# ── colour handling ───────────────────────────────────────────────────────────

class ClippedTwoSlopeNorm(TwoSlopeNorm):
    """TwoSlopeNorm ignores clip in Matplotlib 3.8. Saturate outside both limits."""

    def __init__(self, vmin, vmax):
        super().__init__(vmin=vmin, vcenter=0.0, vmax=vmax)
        self.clip = True

    def __call__(self, value, clip=None):
        # Preserve the mask and leave the input matrix untouched.
        return super().__call__(np.ma.clip(value, self.vmin, self.vmax))


def display_values(matrix, *, signed):
    """Preserve neutral log ratios. Only count-like panels require positive data."""
    valid = np.isfinite(matrix)
    if not signed:
        valid &= matrix > 0
    return np.where(valid, matrix, np.nan)


def shared_norm(values_a, values_b, percentiles, signed, *, display_only=False):
    pooled = np.concatenate([
        array[np.isfinite(array)].ravel() for array in (values_a, values_b)
    ])
    if pooled.size == 0:
        return None
    low, high = np.percentile(pooled, percentiles)
    if display_only:
        # Inputs are the masked display copies. Pool both rows, independently
        # for each column, and retain the two empirical tails.
        if not signed:
            if not np.isfinite(low) or low <= 0:
                low = pooled[pooled > 0].min()
            if high <= low:
                low, high = low / 1.01, high * 1.01
            return LogNorm(vmin=float(low), vmax=float(high), clip=True)
        if low < 0 < high:
            return ClippedTwoSlopeNorm(float(low), float(high))
        if low == high:
            pad = max(abs(float(low)) * 1e-6, 1e-12)
            low, high = low - pad, high + pad
        return Normalize(vmin=float(low), vmax=float(high), clip=True)
    if signed:
        limit = float(max(abs(low), abs(high)))
        if not np.isfinite(limit) or limit <= 0:
            limit = 1.0
        return Normalize(vmin=-limit, vmax=limit, clip=True)
    low = float(low)
    high = float(high)
    if not np.isfinite(low) or low < 0:
        low = 0.0
    if not np.isfinite(high) or high <= low:
        high = low + 1.0
    return Normalize(vmin=low, vmax=high, clip=True)


# ── figure ────────────────────────────────────────────────────────────────────

def _draw(axis, matrix, start, end, norm, cmap, boundaries, point_bp=None):
    cmap_object = plt.get_cmap(cmap).copy()
    cmap_object.set_bad(MASKED_COLOUR)
    image = axis.imshow(
        np.ma.masked_invalid(matrix),
        extent=(start, end, end, start),
        origin="upper",
        aspect="equal",
        cmap=cmap_object,
        norm=norm,
        interpolation="nearest",
    )
    if point_bp is not None:
        axis.axvline(point_bp, linestyle="--", linewidth=0.8, color=POINT_COLOUR)
    axis.set_box_aspect(1)
    axis.set_xlim(start, end)
    axis.set_ylim(end, start)
    axis.set_xticks([])
    axis.set_yticks([])
    return image


def state_chip(locus):
    """Validate point metadata and keep the classification in diagnostics.

    Indexed, not `.get(..., "")`: a table that still lacks `point_state` must
    fail visibly for that locus instead of rendering a blank chip that reads
    like a cosmetic glitch.
    """
    return "{} / {} / {}".format(
        locus["point_state"], locus["point_source"], locus["evidence_tier"],
    )


def point_bp_for(locus):
    """The base pair the figure should mark.

    The annotated table states the point outright; only a table written before
    that column existed falls back to re-deriving it the way the classifier
    did — the summit when the row says the summit was the source, else the
    event start.
    """
    value = locus.get("point_bp")
    if value is not None:
        try:
            number = float(value)
        except (TypeError, ValueError):
            number = float("nan")
        if np.isfinite(number):
            return int(number)
    if locus.get("point_source") == "summit":
        return int(locus["summit"])
    return int(locus["event_start"])


def _colourbar(figure, cax, image):
    bar = figure.colorbar(image, cax=cax, orientation="horizontal")
    bar.set_ticks([])
    bar.minorticks_off()
    bar.outline.set_visible(False)
    for x, text, align in ((0., "L", "left"), (1., "H", "right")):
        cax.text(x, 1.12, text, ha=align, va="bottom", transform=cax.transAxes, fontsize=21)


def _set_genomic_ticks(axis, start, end, chrom):
    # The chromosome label is not a coordinate. Keep the summit line at point_bp.
    chrom = str(chrom)
    if chrom[:3].lower() == 'chr':
        chrom = 'Chr' + chrom[3:]
    elif chrom.isdecimal() or chrom in {'X', 'Y', 'M', 'MT', '2L', '2R', '3L', '3R'}:
        chrom = 'Chr' + chrom
    def kb(bp):
        return f'{bp / 1000:,.3f}'.rstrip('0').rstrip('.')
    texts = [kb(start), chrom, kb(end) + ' kb']
    axis.set_xticks([start, (start + end) / 2, end], labels=texts)
    width = axis.get_position().width * axis.figure.get_figwidth() * 72
    left, middle, right = [_text_width(s, 12) for s in texts]
    fontsize = min(12, 12 * (width / 2 - 5) / max(1, max(left, right) + middle / 2))
    for label, alignment in zip(axis.get_xticklabels(), ('left', 'center', 'right')):
        label.set_ha(alignment)
        label.set_fontsize(fontsize)


def render_locus(panels, settings, locus, sample_a, sample_b, boundaries_a, boundaries_b,
                 start, end, output_paths, point_bp=None, *, tracks=None):
    if tracks is None:
        raise ValueError("tracks_v2 requires tracks")
    return _render_tracks(panels, settings, locus, sample_a, sample_b,
                          start, end, output_paths, point_bp, tracks)


# Physical sizes in inches. Leave room for tick labels and the outside legend.
PANEL, COLUMN_GAP, ROW_GAP = 2.45, 0.085, 0.060
TRACK, TRACK_GAP = PANEL / 8, 0.060
BOTTOM, TOP, RIGHT = 0.49, 0.60, 0.99
TRACK_FONT = 15.5


def _text_width(text, size):
    return TextToPath().get_text_width_height_descent(text, FontProperties(size=size), False)[0]


def _fit_size(text, max_points, preferred):
    return preferred * min(1., max_points / max(_text_width(text, preferred), 1.))


def figure_size(sample_a, sample_b):
    margin = max(_text_width(name, TRACK_FONT) for name in (sample_a, sample_b)) / 72 + .22
    return (margin + PANEL * 7 + COLUMN_GAP * 6 + RIGHT,
            BOTTOM + 2 * (TRACK + TRACK_GAP) + 2 * PANEL + ROW_GAP + TOP)


def layout_axes(figure):
    width, height = figure.get_size_inches()
    left = width - PANEL * 7 - COLUMN_GAP * 6 - RIGHT
    lower = BOTTOM + 2 * (TRACK + TRACK_GAP)
    upper = lower + PANEL + ROW_GAP

    def axis(column, y, h):
        return figure.add_axes([(left + column * (PANEL + COLUMN_GAP)) / width,
                                y / height, PANEL / width, h / height])
    return {'heatmaps': [[axis(c, y, PANEL) for c in range(6)] for y in (upper, lower)],
            'delta': axis(6, upper, PANEL), 'is': axis(6, lower, PANEL),
            'boundaries': [[axis(c, y, TRACK) for c in range(6)]
                           for y in (BOTTOM + TRACK + TRACK_GAP, BOTTOM)],
            'colorbars': [axis(c, upper + PANEL + .080, .113) for c in range(7)]}


def geometry_report(figure, axes):
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    def measure(axis):
        box = axis.get_window_extent(renderer)
        return {'ratio': box.width / box.height, 'x0': box.x0, 'x1': box.x1,
                'y0': box.y0, 'y1': box.y1}
    return {'heatmaps': [measure(ax) for row in axes['heatmaps'] for ax in row] + [measure(axes['delta'])],
            'boundaries': [measure(ax) for row in axes['boundaries'] for ax in row],
            'is': measure(axes['is'])}


def _render_tracks(panels, settings, locus, sample_a, sample_b, start, end, paths, point_bp, tracks):
    figure = plt.figure(figsize=figure_size(sample_a, sample_b))
    try:
        axes = layout_axes(figure)
        specs = [('Raw', 'raw', False, SEQUENTIAL_CMAP), ('Iced', 'iced', False, SEQUENTIAL_CMAP),
                 ('Ln(O/E)', 'ln_oe', True, DIVERGING_CMAP), ('Fill gap', 'filled', True, DIVERGING_CMAP),
                 ('Z-score', 'zscore', True, DIVERGING_CMAP), ('Gaussian', 'gaussian', True, DIVERGING_CMAP)]
        for col, (title, key, signed, cmap) in enumerate(specs):
            a, b = panels[key + '_a'], panels[key + '_b']
            if col < 4:
                a, b = display_values(a, signed=signed), display_values(b, signed=signed)
            norm = shared_norm(a, b, settings.colour_percentiles, signed, display_only=col < 4)
            for row, values in enumerate((a, b)):
                ax = axes['heatmaps'][row][col]
                image = _draw(ax, values, start, end, norm, cmap, [], point_bp)
                if norm is None:
                    ax.text(.5, .5, 'no data', ha='center', transform=ax.transAxes)
                elif row == 0:
                    _colourbar(figure, axes['colorbars'][col], image)
                ax.set_box_aspect(1)
            axes['boundaries'][1][col].set_xlabel(title, fontsize=24, labelpad=4)
        for row, name in enumerate((sample_a, sample_b)):
            axes['heatmaps'][row][0].set_ylabel(
                name, rotation=90, fontsize=_fit_size(name, PANEL * 68, 21.5), labelpad=5)
        delta = panels['delta']
        norm = shared_norm(delta, delta, settings.delta_percentiles, True)
        image = _draw(axes['delta'], delta, start, end, norm, DIVERGING_CMAP, [], point_bp)
        if norm is not None:
            _colourbar(figure, axes['colorbars'][6], image)
        else:
            axes['delta'].text(.5, .5, 'no data', ha='center', transform=axes['delta'].transAxes)
        axes['delta'].set_box_aspect(1)
        difference = f'{sample_b} − {sample_a}'
        delta_ax = axes['delta']
        delta_ax.yaxis.set_label_position('right')
        delta_ax.set_ylabel('Differentiation', rotation=90, labelpad=5,
                            fontsize=20.5, va='top', ha='center')
        sample_colours = ('#66D3C0', '#3C4252')
        for row, side in enumerate(('a', 'b')):
            axes['boundaries'][row][0].set_ylabel(
                (sample_a, sample_b)[row], fontsize=TRACK_FONT,
                rotation=0, ha='right', va='center', labelpad=6)
            for ax in axes['boundaries'][row]:
                for center in tracks['boundaries_' + side]['center_bp']:
                    ax.axvline(center, color=sample_colours[row], linewidth=.7)
                ax.set_xlim(start, end)
                ax.set_ylim(0, 1)
                ax.set_yticks([])
                ax.set_xticks([])
                ax.tick_params(axis='x', bottom=False, top=False, labelbottom=False, labeltop=False)
        is_ax = axes['is']
        data = tracks['is']
        for key, name, color, style in [('a', sample_a, sample_colours[0], '--'), ('b', sample_b, sample_colours[1], '--'), ('delta', f'{sample_b} − {sample_a}', '#fb8500', '-')]:
            is_ax.plot(data.index, data[key], color=color, linestyle=style, label=name, linewidth=1)
        is_ax.axhline(0, color='0.8', linewidth=.7)
        if point_bp is not None:
            is_ax.axvline(point_bp, color=POINT_COLOUR, linestyle='--', linewidth=.8)
        figure.locus_diagnostics = {'no_finite_is': not np.isfinite(data[['a', 'b', 'delta']].to_numpy(dtype=float)).any()}
        if figure.locus_diagnostics['no_finite_is']:
            is_ax.text(.5, .5, 'no finite IS', ha='center', transform=is_ax.transAxes)
        is_ax.set_xlim(start, end)
        is_ax.yaxis.tick_right()
        is_ax.yaxis.set_label_position('right')
        is_ax.set_ylabel('Insulation score', rotation=90, va='top', labelpad=5, fontsize=20)
        is_ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=5, prune='both'))
        is_ax.tick_params(axis='y', labelsize=14, length=6, pad=3)
        is_ax.tick_params(axis='x', labelsize=12, length=6, pad=3)
        _set_genomic_ticks(is_ax, start, end, locus['chrom'])
        # Anchor in physical space below the genomic ticks. Keep the full B − A
        # label, scaling the legend to fit the available right-hand margin.
        legend_size = _fit_size(difference, (PANEL + RIGHT - .65) * 72, 13)
        is_ax.legend(fontsize=legend_size, loc='upper left', bbox_to_anchor=(.018, -.171),
                     borderaxespad=0, handlelength=1.55, handletextpad=.48,
                     labelspacing=.29, borderpad=.38, framealpha=1., fancybox=False)
        figure.locus_diagnostics['classification'] = state_chip(locus)
        report = geometry_report(figure, axes)
        assert all(abs(item['ratio'] - 1) < 1e-3 for item in report['heatmaps'])
        assert all(abs(item['ratio'] - 8) < 1e-3 for item in report['boundaries'])
        assert axes['delta'].get_position().y0 > axes['is'].get_position().y1
        assert all(abs(axes['boundaries'][r][c].get_position().x0 - axes['heatmaps'][r][c].get_position().x0) < 1e-9 for r in range(2) for c in range(6))
        _save(figure, paths, settings.dpi)
        return {**figure.locus_diagnostics, 'geometry': report}
    except BaseException:
        plt.close(figure)
        raise


def _save(figure, output_paths, dpi):
    for fmt, path in output_paths.items():
        target = Path(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        temporary = target.with_name("." + target.name + ".tmp." + fmt)
        try:
            figure.savefig(temporary, dpi=dpi, format=fmt)
            os.replace(temporary, target)
        except BaseException:
            Path(temporary).unlink(missing_ok=True)
            raise
    plt.close(figure)


def render_placeholder(paths, message, dpi):
    figure = plt.figure(figsize=(6.4, 3.2))
    # Same guarantee as `render_locus`: `_save` closes on the success path, so
    # a failed write must close here or the figure stays in the registry.
    try:
        axis = figure.add_subplot(1, 1, 1)
        axis.axis("off")
        axis.text(0.5, 0.5, message, ha="center", va="center", wrap=True, fontsize=11)
        _save(figure, paths, dpi)
    except BaseException:
        plt.close(figure)
        raise


def boundary_spans(frame, chrom, start, end):
    """Return individual unified intervals intersecting a half-open viewport."""
    hits = frame[(frame["chrom"] == chrom) & (frame["start"] < end) & (frame["end"] > start)]
    return sorted(set(zip(hits["start"].astype(int), hits["end"].astype(int))))


def validate_panel_grids(panels, inputs, chrom, start, end, resolution, cache=None):
    """Require exact, common complete-bin coordinates before deriving any panels."""
    expected_starts = np.arange(start, end, resolution)
    expected_ends = expected_starts + resolution
    expected_shape = (len(expected_starts), len(expected_starts))
    for name, matrix in panels.items():
        if matrix.shape != expected_shape:
            raise ValueError(f"{name} grid mismatch: shape {matrix.shape}, expected {expected_shape}")
    for family in ("raw", "iced"):
        for side in ("a", "b"):
            path = inputs[family][side][chrom]
            handle = cache.cooler(path) if cache is not None else cooler.Cooler(path)
            if handle.binsize != resolution:
                raise ValueError(
                    f"{family}_{side} grid mismatch: resolution {handle.binsize}, expected {resolution}"
                )
            bins = handle.bins().fetch(f"{chrom}:{start}-{end}")
            if (not np.array_equal(bins["chrom"].astype(str).to_numpy(),
                                   np.repeat(chrom, len(expected_starts)))
                    or not np.array_equal(bins["start"].to_numpy(), expected_starts)
                    or not np.array_equal(bins["end"].to_numpy(), expected_ends)):
                raise ValueError(
                    f"{family}_{side} grid mismatch for {chrom}:{start}-{end}: "
                    "bin coordinates differ from the requested complete-bin grid"
                )


def assemble_panels(locus, settings, sigma, inputs, sample_a, sample_b, raw_totals,
                    cache=None, *, viewport=None):
    chrom = locus["chrom"]
    if chrom not in inputs["sizes"]:
        return {"start": 0, "end": 0, "status": "missing_cooler", "panels": {}}
    size = inputs["sizes"][chrom]
    if viewport is None:
        start, end = locus_interval(pd.Series(locus), settings, {chrom: size})
    else:
        start, end = viewport
        if not (type(start) is int and type(end) is int and 0 <= start < end <= size
                and start % settings.resolution == end % settings.resolution == 0):
            raise ValueError('invalid explicit viewport')
    width_bins = (end - start) // settings.resolution
    result = {
        "start": start,
        "end": end,
        "status": "ok",
        "panels": {},
    }
    if width_bins <= 0:
        result["status"] = "no_coverage"
        return result
    if not start <= point_bp_for(locus) < end:
        result["status"] = "no_coverage"
        result["status_detail"] = "point_outside_full_bin_window"
        return result
    if width_bins > settings.max_bins:
        result["status"] = "too_wide"
        result["status_detail"] = (f"too_wide: interval=[{start},{end}); "
                                   f"width_bins={width_bins}; max_bins={settings.max_bins}")
        return result

    for key in ("raw", "iced", "oe"):
        for side in ("a", "b"):
            if chrom not in inputs[key][side]:
                result["status"] = "missing_cooler"
                return result
    diagnostics = {side: {'raw': {}, 'iced': {}, 'ln_oe': {}} for side in ('a', 'b')}
    result['diagnostics'] = diagnostics
    ln_oe_a = _mask_diagonal(
        _densify_ln_oe(inputs["oe"]["a"][chrom], chrom, start, end, settings.resolution,
                       cache, diagnostics=diagnostics['a']['ln_oe']),
        DIAGONAL_SKIP,
    )
    ln_oe_b = _mask_diagonal(
        _densify_ln_oe(inputs["oe"]["b"][chrom], chrom, start, end, settings.resolution,
                       cache, diagnostics=diagnostics['b']['ln_oe']),
        DIAGONAL_SKIP,
    )
    if not np.isfinite(ln_oe_a).any() or not np.isfinite(ln_oe_b).any():
        result["status"] = "no_coverage"
        return result

    raw_a = _raw_block(inputs["raw"]["a"][chrom], chrom, start, end, raw_totals["a"], cache, diagnostics=diagnostics['a']['raw'])
    raw_b = _raw_block(inputs["raw"]["b"][chrom], chrom, start, end, raw_totals["b"], cache, diagnostics=diagnostics['b']['raw'])
    iced_a = _iced_block(inputs["iced"]["a"][chrom], chrom, start, end, cache, diagnostics=diagnostics['a']['iced'])
    iced_b = _iced_block(inputs["iced"]["b"][chrom], chrom, start, end, cache, diagnostics=diagnostics['b']['iced'])
    if raw_a is None or iced_b is None or raw_b is None or iced_a is None:
        result["status"] = "no_coverage"
        return result
    validate_panel_grids(
        {"raw_a": raw_a, "raw_b": raw_b, "iced_a": iced_a, "iced_b": iced_b,
         "ln_oe_a": ln_oe_a, "ln_oe_b": ln_oe_b},
        inputs, chrom, start, end, settings.resolution, cache,
    )

    classes = {}
    gap_cache = cache if cache is not None else BatchCache()
    for side in ('a', 'b'):
        full_size = inputs['sample_sizes'][side][chrom]
        full = gap_cache.gap_classes(inputs['gaps'][side][chrom], chrom, full_size,
                                     settings.resolution, settings.max_fill_gap_bins)
        classes[side] = tuple(mask[start // settings.resolution:end // settings.resolution] for mask in full)
        mask = full[0] | full[1]
        edges = np.diff(np.r_[False, mask, False].astype(int))
        diagnostics[side]['gap_runs'] = [
            {'start': int(lo * settings.resolution), 'end': int(min(hi * settings.resolution, full_size)),
             'bins': int(hi-lo), 'fillable': bool(hi-lo <= settings.max_fill_gap_bins)}
            for lo, hi in zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1))
            if lo * settings.resolution < end and hi * settings.resolution > start]
        diagnostics[side].update(visible_short_gap_bins=int(classes[side][0].sum()),
                                 visible_hard_gap_bins=int(classes[side][1].sum()))
    filled_a, zscore_a, gaussian_a = build_panels(ln_oe_a, None, sigma, gap_classes=classes['a'])
    filled_b, zscore_b, gaussian_b = build_panels(ln_oe_b, None, sigma, gap_classes=classes['b'])
    delta = np.where(np.isfinite(filled_a) & np.isfinite(filled_b), filled_b-filled_a, np.nan)

    result["panels"] = {
        "raw_a": raw_a, "raw_b": raw_b,
        "iced_a": iced_a, "iced_b": iced_b,
        "ln_oe_a": ln_oe_a, "ln_oe_b": ln_oe_b,
        "filled_a": filled_a, "filled_b": filled_b,
        "zscore_a": zscore_a, "zscore_b": zscore_b,
        "gaussian_a": gaussian_a, "gaussian_b": gaussian_b,
        "delta": delta,
    }
    diagnostics['stage_nonfinite_pixels'] = {key: int((~np.isfinite(value)).sum()) for key, value in result['panels'].items()}
    diagnostics['diagonal_excluded_pixels'] = int((np.abs(np.subtract.outer(np.arange(width_bins), np.arange(width_bins))) <= DIAGONAL_SKIP).sum())
    diagnostics['count_note'] = 'Causes overlap; counts are not additive. Diagonal exclusion applies from Ln(O/E).'
    return result


def _raw_block(path, chrom, start, end, total, cache=None, *, diagnostics=None):
    if not total or not np.isfinite(total):
        return None
    handle = cache.cooler(path) if cache is not None else cooler.Cooler(path)
    matrix = np.asarray(handle.matrix(balance=False).fetch(f"{chrom}:{start}-{end}"), dtype=float)
    if matrix.size == 0:
        return None
    if diagnostics is not None:
        diagnostics.update(nonpositive_pixels=int((matrix <= 0).sum()), nonfinite_pixels=int((~np.isfinite(matrix)).sum()))
    matrix = np.where(np.isfinite(matrix) & (matrix > 0), matrix / total * 1e6, np.nan)
    return matrix


def _iced_block(path, chrom, start, end, cache=None, *, diagnostics=None):
    handle = cache.cooler(path) if cache is not None else cooler.Cooler(path)
    try:
        matrix = np.asarray(
            handle.matrix(balance=True).fetch(f"{chrom}:{start}-{end}"), dtype=float
        )
    except ValueError as error:
        if "weight" in str(error):
            raise MissingWeightError(path) from error
        raise
    if matrix.size == 0:
        return None
    if diagnostics is not None:
        weights = handle.bins().fetch(f'{chrom}:{start}-{end}')['weight'].to_numpy(dtype=float)
        diagnostics.update(nonpositive_pixels=int((matrix <= 0).sum()), nonfinite_pixels=int((~np.isfinite(matrix)).sum()),
                           nonfinite_weight_bins=int((~np.isfinite(weights)).sum()))
    # A non-positive balanced value is absent data, not a low signal: a
    # structural zero would otherwise be painted at the bottom of `YlOrRd`
    # while the raw panel masks the same pixel grey.
    return np.where(np.isfinite(matrix) & (matrix > 0), matrix, np.nan)


def _load_events(path):
    if path is None or not Path(path).exists():
        return None
    return pd.read_csv(path, sep="\t")


def sample_pair(comparison):
    """Split a comparison name into its two sample ids.

    Two identifier shapes reach this script. The rule's `comparison` wildcard
    carries the pipeline comparison name from `data/window_compare_pairs.yaml`
    (`H1398_vs_L134`), which also names the results directory. Some callers use
    the `A__vs__B` form that the change-call scripts build. The double
    underscore is checked first: `_vs_` is a substring of `__vs__`, so trying it
    first would split `H1398__vs__L134` into `H1398_` and `_L134`.
    """
    for separator in ("__vs__", "_vs_"):
        if separator in comparison:
            sample_a, sample_b = comparison.split(separator, 1)
            return sample_a, sample_b
    raise ValueError(
        f"comparison {comparison!r} has no '__vs__' or '_vs_' separator; "
        "expected a name such as 'H1398_vs_L134'"
    )



def main(argv=None):
    args = parse_args(argv)
    import yaml

    with open(args.config) as handle:
        config = yaml.safe_load(handle)
    settings = parse_locus_heatmap_settings(config, int(config["resolution"]))
    if config["comparison"] != args.comparison:
        raise ValueError("effective configuration comparison does not match batch")
    sample_a, sample_b = config["sample_a"], config["sample_b"]
    label_a, label_b = config.get("display_labels", (sample_a, sample_b))
    sigma = config["smoothing"]["sigma"]
    expected_sources = source_paths(config["source_outdir"], args.comparison, config["resolution"])
    if args.boundary_events:
        expected_sources["events"] = args.boundary_events
    validated = validate_report(
        args.provenance_report, args.comparison, sample_a, sample_b,
        args.boundaries_a, args.boundaries_b, args.config,
        expected_sources,
    )
    # Partition once per batch; rendering never uses event envelopes as lines.
    boundary_index = {side: {chrom: group for chrom, group in frame.groupby("chrom", sort=False)}
                      for side, frame in validated.items()}
    batches = pd.read_csv(args.batches, sep="\t")
    batch = batches.loc[batches["batch_id"].astype(str) == str(args.batch_id)].copy()
    if batch.empty:
        raise SystemExit(f"batch {args.batch_id} has no loci in {args.batches}")
    if args.viewport is not None and len(batch) != 1:
        raise ValueError('explicit viewport requires exactly one selected locus')
    records = [(locus, output_paths(locus, settings.formats, config["output_outdir"]))
               for locus in batch.to_dict("records")]
    hashes = {"config_sha256": sha256(args.config), "boundaries_a_sha256": sha256(args.boundaries_a),
              "boundaries_b_sha256": sha256(args.boundaries_b), "provenance_sha256": sha256(args.provenance_report)}
    track_paths = track_source_paths(config['source_outdir'], sample_a, sample_b, config['chroms'], settings.is_window_bp)
    if track_paths != config['track_source_paths']:
        raise ValueError('track sources differ from effective configuration; refresh snapshot')
    hashes.update(track_inputs_sha256=track_inputs_sha256(track_paths), layout_version=settings.layout_version)
    tracks_cache = TrackCache(track_paths, sample_a, sample_b, resolution=settings.resolution, window_bp=settings.is_window_bp)

    inputs = {
        "raw": {
            "a": _index_by_chrom(args.raw_a, ".raw.cool"),
            "b": _index_by_chrom(args.raw_b, ".raw.cool"),
        },
        "iced": {
            "a": _index_by_chrom(args.iced_a, "_iced.cool"),
            "b": _index_by_chrom(args.iced_b, "_iced.cool"),
        },
        "oe": {
            "a": _index_by_chrom(args.oe_a, "_oe.npz"),
            "b": _index_by_chrom(args.oe_b, "_oe.npz"),
        },
        "gaps": {
            "a": _index_by_chrom(args.gaps_a, "_gaps.tsv"),
            "b": _index_by_chrom(args.gaps_b, "_gaps.tsv"),
        },
        "sizes": {},
    }
    # One cache for the whole batch: the coolers are opened here or on the
    # first locus that needs them, and every later locus reuses them. The
    # whole-chromosome ln(O/E) matrices move in and out of it as the batch
    # walks through the chromosomes.
    cache = BatchCache()
    sample_sizes = {"a": {}, "b": {}}
    for side, paths in (("a", args.iced_a), ("b", args.iced_b)):
        for path in paths:
            handle = cache.cooler(path)
            sample_sizes[side].update({str(k): int(v) for k, v in handle.chromsizes.items()})
    inputs["sizes"] = common_chrom_sizes(sample_sizes["a"], sample_sizes["b"])
    inputs['sample_sizes'] = sample_sizes
    if args.viewport is not None:
        start, end = args.viewport
        locus = records[0][0]
        if not (0 <= start < end <= inputs['sizes'].get(locus['chrom'], 0)
                and start % settings.resolution == end % settings.resolution == 0
                and start <= point_bp_for(locus) < end):
            raise ValueError('invalid explicit viewport or point outside viewport')

    raw_totals = {
        "a": genome_raw_total(args.raw_a, cache),
        "b": genome_total_or_zero(args.raw_b, cache),
    }

    rows, diagnostics = [], []
    for locus, paths in records:
        row = {
            "batch_id": args.batch_id,
            "locus_id": locus["locus_id"],
            "comparison": locus["comparison"],
            "region_id": locus["region_id"],
            "chrom": locus["chrom"],
            "event_start": int(locus["event_start"]),
            "event_end": int(locus["event_end"]),
            "plot_start": "",
            "plot_end": "",
            "status": "failed",
            "gap_scale": settings.gap_scale,
            "png": paths.get("png", ""),
            "pdf": paths.get("pdf", ""),
            "status_detail": "",
            **hashes,
        }
        try:
            assembled = assemble_panels(
                locus, settings, sigma, inputs, sample_a, sample_b, raw_totals, cache,
                **({'viewport': tuple(args.viewport)} if args.viewport is not None else {})
            )
            row["status"] = assembled["status"]
            row["plot_start"] = assembled.get("start", "")
            row["plot_end"] = assembled.get("end", "")
            if assembled["status"] == "ok":
                boundaries_a, boundaries_b = [boundary_spans(
                    boundary_index[side].get(locus["chrom"], validated[side].iloc[:0]),
                    locus["chrom"], assembled["start"], assembled["end"])
                    for side in ("a", "b")]
                tracks = tracks_cache.for_locus(locus['chrom'], assembled['start'], assembled['end'])
                geometry = render_locus(
                    assembled["panels"], settings, locus, label_a, label_b,
                    boundaries_a, boundaries_b,
                    assembled["start"], assembled["end"], paths,
                    point_bp=point_bp_for(locus),
                    tracks=tracks,
                )
                visible_audit = {}
                for side in ('a', 'b'):
                    audit = tracks['audit_' + side]
                    audit = audit[(audit['start'] < assembled['end']) & (audit['end'] > assembled['start'])]
                    visible_audit[side] = json.loads(audit.to_json(orient='records'))
                diagnostics.append({'locus_id': locus['locus_id'], 'point_bp': point_bp_for(locus),
                    'start': assembled['start'], 'end': assembled['end'],
                    'matrices': assembled.get('diagnostics', {}), 'render': geometry,
                    'boundary_audit': visible_audit})
            else:
                row["status_detail"] = assembled.get(
                    "status_detail", "{}: {}".format(assembled["status"], locus["locus_id"]))
                render_placeholder(
                    paths,
                    "{}: {}".format(assembled["status"], locus["locus_id"]),
                    settings.dpi,
                )
        except MissingWeightError as error:
            row["status"] = "missing_cooler"
            row["status_detail"] = f"{type(error).__name__}: {error}"
            print(f"ERROR locus {locus['locus_id']}: {error}", file=sys.stderr, flush=True)
            try:
                render_placeholder(
                    paths, "missing_cooler: {}\nno ICE weights".format(locus["locus_id"]),
                    settings.dpi,
                )
            except Exception as placeholder_error:
                row["status"] = "failed"
                row["status_detail"] += f"; placeholder failed: {placeholder_error}"
        except Exception as error:  # finish diagnostics, then fail the batch
            row["status"] = "failed"
            row["status_detail"] = f"{type(error).__name__}: {error}"
            traceback.print_exc()
            print(f"ERROR locus {locus['locus_id']}: {type(error).__name__}: {error}",
                  file=sys.stderr, flush=True)
            # Diagnostic output must survive even if placeholder rendering failed.
        rows.append(row)

    write_json_if_changed(Path(args.manifest).with_suffix('.diagnostics.json'),
                          {'inputs': hashes, 'track_source_paths': track_paths,
                           'raw_genome_totals': raw_totals, 'loci': diagnostics})
    if any(row["status"] == "failed" for row in rows):
        diagnostic = Path(args.manifest).with_name(f"batch_{args.batch_id}.failed.tsv")
        write_atomic(pd.DataFrame(rows), diagnostic, MANIFEST_COLUMNS)
        return 1
    write_atomic(pd.DataFrame(rows), Path(args.manifest), MANIFEST_COLUMNS)
    Path(args.manifest).with_name(f"batch_{args.batch_id}.failed.tsv").unlink(missing_ok=True)
    print(f"batch {args.batch_id}: {len(rows)} loci")


def genome_total_or_zero(paths, cache=None):
    return genome_raw_total(paths, cache) if paths else 0.0


if __name__ == "__main__":
    sys.exit(main())
