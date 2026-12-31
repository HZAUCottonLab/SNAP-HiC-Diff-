#!/usr/bin/env python3
"""Aggregate filtered boundary gains and losses on a point-centred grid."""
import argparse
import json
from pathlib import Path
from time import monotonic

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd

from locus_heatmap_common import write_atomic
from locus_heatmap_config import parse_locus_heatmap_settings
from locus_heatmap_tracks import TrackCache, track_source_paths
from locus_heatmap_workflow import aggregate_sources
from plot_locus_heatmap import BatchCache, _densify_ln_oe
from scan_locus_heatmap import load_primary
from verify_locus_heatmap_provenance import source_paths, validate_report


STATES = ("gained_in_B", "lost_in_B")
NAMES = ("a", "b", "b_minus_a")


class FiniteMean:
    """Streaming nanmean and support, independent of the number of loci."""

    def __init__(self, shape):
        self.total = np.zeros(shape, dtype=float)
        self.count = np.zeros(shape, dtype=np.int64)
        self.valid_loci = np.zeros(shape[0], dtype=np.int64)

    def add(self, block):
        valid = np.isfinite(block)
        np.add(self.total, block, out=self.total, where=valid)
        self.count += valid
        self.valid_loci += valid.reshape(len(block), -1).any(axis=1)

    def mean(self):
        return np.divide(self.total, self.count, where=self.count > 0,
                         out=np.full_like(self.total, np.nan))


class Group:
    def __init__(self, half):
        width = 2 * half + 1
        self.matrices = FiniteMean((3, width, width))
        self.profiles = FiniteMean((2, width))
        self.n = 0
        self.truncated = np.zeros(2, dtype=np.int64)
        self.truncated_either = 0
        self.central = np.zeros(3, dtype=np.int64)
        self.middle = slice(half - 1, half + 2)

    def add(self, matrices, profiles, clipped):
        self.n += 1
        self.truncated += clipped
        self.truncated_either += int(any(clipped))
        # Subtract before averaging, using only paired, finite observations.
        stack = np.stack((matrices[0], matrices[1], matrices[1] - matrices[0]))
        self.matrices.add(stack)
        self.profiles.add(profiles)
        self.central += np.isfinite(stack[:, self.middle, self.middle]).any(axis=(1, 2))

    def stats(self, state, reference, config, settings):
        row = dict(comparison=config["comparison"], point_state=state,
                   source="filtered_loci.tsv", reference="boundary_primary",
                   sample_a=config["sample_a"], sample_b=config["sample_b"],
                   label_a=config["display_labels"][0], label_b=config["display_labels"][1],
                   resolution_bp=settings.resolution, half_width_bp=settings.aggregate_half_width_bp,
                   half_bins=settings.aggregate_half_bins, width_bins=self.matrices.count.shape[-1],
                   is_window_bp=settings.is_window_bp, n=self.n, boundary_primary_n=reference,
                   filtered_out_n=reference - self.n, truncated_n=self.truncated_either,
                   delta_method="mean_of_paired_B_minus_A",
                   center_method="finite_pixel_mean_of_aggregate_3x3")
        means = self.matrices.mean()
        for i, label in enumerate(NAMES):
            center = means[i, self.middle, self.middle]
            pixels = center[np.isfinite(center)]
            row[f"valid_loci_{label}"] = self.matrices.valid_loci[i]
            row[f"all_nan_loci_{label}"] = self.n - self.matrices.valid_loci[i]
            row[f"finite_observations_{label}"] = self.matrices.count[i].sum()
            row[f"covered_pixels_{label}"] = np.count_nonzero(self.matrices.count[i])
            row[f"center_3x3_valid_loci_{label}"] = self.central[i]
            row[f"center_3x3_pixels_{label}"] = len(pixels)
            row[f"center_3x3_mean_{label}"] = pixels.mean() if len(pixels) else None
            if i < 2:
                row[f"truncated_{label}"] = self.truncated[i]
                row[f"is_valid_loci_{label}"] = self.profiles.valid_loci[i]
                row[f"is_finite_observations_{label}"] = self.profiles.count[i].sum()
        return row


def window(cache, chrom, paths, length, point, settings, is_values):
    """Place complete bins at their true offsets, never shift the centre at an end."""
    _, oe, gaps = paths
    step, half = settings.resolution, settings.aggregate_half_bins
    center = point // step
    first, stop = center - half, center + half + 1
    lo, hi = max(first, 0), min(stop, length // step)
    width = stop - first
    matrix = np.full((width, width), np.nan)
    curve = np.full(width, np.nan)
    if hi > lo:
        dest = slice(lo - first, hi - first)
        block = _densify_ln_oe(oe, chrom, lo * step, hi * step, step, cache)
        short, hard = cache.gap_classes(gaps, chrom, length, step, settings.max_fill_gap_bins)
        invalid = short[lo:hi] | hard[lo:hi]
        block[invalid, :] = np.nan
        block[:, invalid] = np.nan
        block[~np.isfinite(block)] = np.nan
        matrix[dest, dest] = block
        curve[dest] = np.where(invalid, np.nan, is_values[lo:hi])
    return matrix, curve, (lo != first or hi != stop)


def populations(filtered, annotated, comparison):
    """Check subset membership by locus ID, not just by group size."""
    kept = load_primary(filtered)
    full = load_primary(annotated)
    for frame in (kept, full):
        if not frame.comparison.eq(comparison).all():
            raise ValueError("aggregate comparison mismatch")
    selected = kept.loc[kept.point_state.isin(STATES)]
    if not selected.empty:
        cols = ["locus_id", "chrom", "point_bp", "point_state"]
        overlap = selected[cols].merge(full.reindex(columns=cols), on=cols, validate="one_to_one")
        if len(overlap) != len(selected):
            raise ValueError("filtered locus not found in the annotated primary set")
    return selected, full.point_state.value_counts().to_dict()


def accumulate(selected, config, settings):
    groups = {state: Group(settings.aggregate_half_bins) for state in STATES}
    if selected.empty:
        return groups
    samples = config["sample_a"], config["sample_b"]
    step = settings.resolution
    paths = aggregate_sources(config["source_outdir"], samples, config["chroms"],
                              step, settings.gap_scale)
    tracks = track_source_paths(config["source_outdir"], *samples, config["chroms"],
                                settings.is_window_bp)
    if tracks != config["track_source_paths"]:
        raise ValueError("track sources differ from effective configuration")
    track_cache = TrackCache(tracks, *samples, resolution=step, window_bp=settings.is_window_bp)
    cache = BatchCache()
    for chrom, rows in selected.groupby("chrom", sort=True, dropna=False):
        chrom = str(chrom)
        inputs = [paths[sample, chrom] for sample in samples]
        sizes = []
        for iced, oe, _ in inputs:
            handle = cache.cooler(iced)
            length = int(handle.chromsizes[chrom])
            bins = (length + step - 1) // step
            if handle.binsize != step or cache.oe_matrix(oe, chrom).shape != (bins, bins):
                raise ValueError(f"aggregate grid mismatch for {chrom} in {oe}")
            sizes.append(length)
        # TrackCache reads each chromosome once. Slice arrays for every locus.
        end = ((max(sizes) + step - 1) // step) * step
        profiles = track_cache.for_locus(chrom, 0, end)["is"][["a", "b"]].to_numpy().T
        for row in rows.itertuples(index=False):
            point = row.point_bp
            if not np.isfinite(point) or point < 0 or point % step:
                raise ValueError(f"invalid point_bp for {row.locus_id}")
            blocks = [window(cache, chrom, files, size, int(point), settings, profile)
                      for files, size, profile in zip(inputs, sizes, profiles)]
            matrices, curves, clipped = zip(*blocks)
            groups[row.point_state].add(np.asarray(matrices), np.asarray(curves), clipped)
    return groups


def symmetric_norm(arrays):
    values = np.concatenate([a[np.isfinite(a)] for a in arrays])
    limit = float(np.max(np.abs(values))) if values.size else 0
    limit = limit or 1.
    return Normalize(-limit, limit)


def cjk_font():
    for family in ("Noto Sans CJK SC", "Source Han Sans SC", "Microsoft YaHei", "SimHei"):
        try:
            return font_manager.FontProperties(fname=font_manager.findfont(family, fallback_to_default=False))
        except ValueError:
            continue
    return None


def plot(groups, config, settings, output):
    ink, muted = "#142F43", "#475E70"
    labels = config["display_labels"]
    half = settings.aggregate_half_bins
    span = settings.aggregate_half_width_bp / 1000
    offsets = np.arange(-half, half + 1) * settings.resolution / 1000
    ticks = [-span, 0, span]
    pad = settings.resolution / 2000
    edge = span + pad
    mats = [g.matrices.mean() for g in groups.values()]
    norms = [symmetric_norm([m[:2] for m in mats]), symmetric_norm([m[2] for m in mats])]
    cmaps = [plt.get_cmap(name).with_extremes(bad="#E8EDF1") for name in ("RdBu_r", "PuOr_r")]
    curves = [g.profiles.mean() for g in groups.values()]
    finite = np.concatenate([c[np.isfinite(c)] for c in curves])
    if finite.size:
        margin = max(.08 * np.ptp(finite), .01)
        bounds = (finite.min() - margin, finite.max() + margin)
    font = cjk_font()
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = output.with_suffix(".tmp.pdf")
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9, "axes.labelcolor": ink,
                         "axes.edgecolor": "#A5B6C2", "xtick.color": muted, "ytick.color": muted,
                         "pdf.fonttype": 3, "text.parse_math": False}):
        fig = plt.figure(figsize=(14.6, 9.5))
        fig.text(.052, .947, "Boundary-centred contacts", color=ink, weight="bold", fontsize=19)
        fig.text(.052, .907, f"Filtered primary loci     /     ±{span:g} kb around point_bp"
                 f"     /     {settings.resolution / 1000:g} kb bins     /     {2*half+1} × {2*half+1}",
                 fontsize=10.5, color=muted)
        title = "  →  ".join(labels)
        fig.text(.95, .947, title, ha="right", weight="bold", color="#006C70",
                 fontsize=min(15, 480 / max(len(title), 1)))
        lefts = (.060, .278, .496)
        width = .177
        height = width * 14.6 / 9.5
        lines = ("#006B76", "#C04D25")
        for i, state in enumerate(STATES):
            group = groups[state]
            y = (.556, .192)[i]
            ytitle = y + height + .043
            fig.text(.052, ytitle, state, weight="bold", fontsize=12, color=ink)
            phrase = ("Split candidate", "Fusion candidate")[i]
            chinese = ("分裂候选", "融合候选")[i]
            if font:
                fig.text(.186, ytitle, chinese, fontproperties=font, fontsize=10, color=muted)
            fig.text(.235 if font else .186, ytitle, phrase, color=muted, fontsize=10)
            fig.text(.396, ytitle, f"n = {group.n:,}", color=ink, weight="bold", fontsize=11)
            for j, panel in enumerate(("A   " + labels[0], "B   " + labels[1], "B − A")):
                ax = fig.add_axes([lefts[j], y, width, height])
                image = mats[i][j]
                variant = int(j == 2)
                ax.imshow(image, cmap=cmaps[variant], norm=norms[variant], origin="lower",
                          interpolation="nearest", extent=(-edge, edge, -edge, edge))
                if not np.isfinite(image).any():
                    ax.text(.5, .5, "n = 0" if not group.n else "No finite contacts",
                            ha="center", va="center", transform=ax.transAxes, color=muted, fontsize=11)
                else:
                    ax.axhline(0, color=ink, ls="--", lw=.65)
                    ax.axvline(0, color=ink, ls="--", lw=.65)
                ax.set_title(panel, color=ink, loc="center", pad=5,
                             fontsize=min(10, 155 / max(len(panel), 1)), weight="bold")
                ax.set_xticks(ticks)
                ax.set_yticks(ticks)
                ax.tick_params(length=2.5, labelsize=8)
            ax = fig.add_axes([.748, y, .204, height])
            fig.text(.748, ytitle, f"Insulation score   /   {settings.is_window_bp/1000:g} kb",
                     weight="bold", color=ink, fontsize=10)
            ax.set_xticks(ticks)
            ax.set_xlim(-edge, edge)
            ax.spines[["top", "right"]].set_visible(False)
            if np.isfinite(curves[i]).any():
                ax.set_ylim(*bounds)
                ax.grid(axis="y", color="#DFE6EB", lw=.65)
                ax.axvline(0, ls="--", lw=.7, color=muted)
                for j, curve in enumerate(curves[i]):
                    ax.plot(offsets, curve, color=lines[j], label="AB"[j], lw=1.6,
                            marker=".", ms=2.2, ls=("-", "--")[j])
                ax.legend(loc="lower left", bbox_to_anchor=(0, 1.015), ncol=2,
                          borderaxespad=0, borderpad=0, frameon=False, fontsize=9)
            else:
                ax.set_yticks([])
                ax.text(.5, .5, "n = 0" if not group.n else "No finite IS", transform=ax.transAxes,
                        ha="center", va="center", color=muted, fontsize=11)
            ax.tick_params(length=2.5, labelsize=8)
        for j, (left, text) in enumerate(((.060, "Mean ln(O/E)   ·   A and B"),
                                          (.396, "Paired mean   ·   B − A"))):
            bar = fig.add_axes([left, .111, .248, .012])
            fig.colorbar(matplotlib.cm.ScalarMappable(norm=norms[j], cmap=cmaps[j]),
                         cax=bar, orientation="horizontal", ticks=[norms[j].vmin, 0, norms[j].vmax])
            bar.set_title(text, loc="left", fontsize=9, color=ink, pad=5)
            bar.tick_params(labelsize=8, length=2)
        fig.text(.748, .130, "Distance from point_bp (kb)", fontsize=9, color=ink, weight="bold")
        fig.text(.748, .102, "Grey pixels have no finite observations.", fontsize=9, color=muted)
        fig.text(.052, .035, "Source: filtered_loci.tsv    /    Boundary gains and losses alone do not establish TAD splits or fusions.",
                 fontsize=9, color=muted)
        if font:
            fig.text(.95, .035, "仅表征边界增失，不等同完整 TAD 分裂或融合。", ha="right",
                     fontproperties=font, fontsize=9, color=muted)
        try:
            fig.savefig(tmp, format="pdf", dpi=180)
            tmp.replace(output)
        finally:
            plt.close(fig)


def main(argv=None):
    start = monotonic()
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("config", "filtered", "annotated", "chart", "stats"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args(argv)
    config = json.loads(args.config.read_text(encoding="utf8"))
    settings = parse_locus_heatmap_settings(config, config["resolution"])
    key = config["comparison"]
    selected, reference = populations(args.filtered, args.annotated, key)
    if not selected.empty:
        expected = source_paths(config["source_outdir"], key, settings.resolution)
        expected["primary"] = str(args.annotated)
        validate_report(config["provenance_report"], key, config["sample_a"], config["sample_b"],
                        config["boundaries_a"], config["boundaries_b"], args.config, expected)
    groups = accumulate(selected, config, settings)
    table = pd.DataFrame([g.stats(state, reference.get(state, 0), config, settings)
                          for state, g in groups.items()])
    plot(groups, config, settings, args.chart)
    write_atomic(table, args.stats, table.columns)
    print(f"comparison={key} processed={len(selected)} gained={groups[STATES[0]].n} "
          f"lost={groups[STATES[1]].n} elapsed_seconds={monotonic()-start:.3f}")


if __name__ == "__main__":
    main()
