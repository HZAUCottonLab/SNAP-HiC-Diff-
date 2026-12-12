#!/usr/bin/env python3
"""Schematic of the TAD-boundary position and strength annotation states.

Every panel shows the same thing: an insulation-score (IS) profile for sample A
(dashed grey) and sample B (solid orange). In an IS track a *dip* is a boundary
and a deeper dip is a stronger boundary, which is the opposite of the intuitive
"higher = more" reading; the key panel states this explicitly.

These are idealized cartoons, not measured tracks.
"""

import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, "/share/home/xhhuang24/.claude/skills/scipilot-figure-skill/scripts")
from export_figure import export_figure
from setup_style import setup_style
from visual_qa import audit_layout, print_report

COL_A = "#7f7f7f"
COL_B = "#D55E00"
COL_MASK = "#d9d9d9"
COL_ANCHOR = "#eaf2f8"

X = np.linspace(-200, 200, 401)


def is_track(valleys, seed=0):
    """Smooth IS baseline with Gaussian dips at the given (position, depth, width)."""
    y = 0.26 * np.sin(X / 58.0 + 0.4 * seed) + 0.11 * np.sin(X / 21.0 + 1.1 * seed)
    for position, depth, width in valleys:
        y -= depth * np.exp(-0.5 * ((X - position) / width) ** 2)
    return y


def depth_at(valleys, position):
    """IS value at one coordinate, for placing the boundary marker."""
    return is_track(valleys)[int(np.argmin(np.abs(X - position)))]


def draw_panel(ax, valleys_a, valleys_b, calls_a, calls_b, mask=None,
               anchor=True, title="", desc="", note=""):
    if anchor:
        ax.axvspan(-22, 22, color=COL_ANCHOR, zorder=0, lw=0)

    track_a = is_track(valleys_a, seed=0)
    track_b = is_track(valleys_b, seed=2)
    if mask is not None:
        lo, hi = mask
        track_a = np.where((X >= lo) & (X <= hi), np.nan, track_a)
        track_b = np.where((X >= lo) & (X <= hi), np.nan, track_b)
        ax.axvspan(lo, hi, color=COL_MASK, alpha=0.55, zorder=1, lw=0)
        ax.text((lo + hi) / 2, 0.92, "覆盖缺失" if title else "",
                ha="center", va="top", fontsize=5.2, color="#555555",
                transform=ax.get_xaxis_transform())

    ax.plot(X, track_a, color=COL_A, lw=1.0, ls="--", zorder=3)
    ax.plot(X, track_b, color=COL_B, lw=1.3, zorder=4)

    for position in calls_a:
        ax.plot(position, depth_at(valleys_a, position), marker="v", ms=4.6,
                color=COL_A, mec="white", mew=0.4, zorder=5, clip_on=False)
    for position in calls_b:
        ax.plot(position, depth_at(valleys_b, position) - 0.10, marker="v", ms=4.6,
                color=COL_B, mec="white", mew=0.4, zorder=5, clip_on=False)

    ax.set_xlim(-200, 200)
    ax.set_ylim(-2.05, 0.75)
    ax.set_xticks([-150, 0, 150])
    ax.set_yticks([])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(labelsize=5.8, length=2.0, pad=1.2)
    ax.set_xlabel("距位点的距离 (kb)", fontsize=5.8, labelpad=1.8)
    ax.set_title(title, fontsize=7.0, pad=5.0)
    if desc:
        ax.annotate(desc, xy=(0.5, -0.30), xycoords="axes fraction",
                    ha="center", va="top", fontsize=5.6, color="#3a3a3a",
                    linespacing=1.35)
    if note:
        ax.annotate(note, xy=(0.5, -0.52), xycoords="axes fraction",
                    ha="center", va="top", fontsize=5.2, color="#8a8a8a",
                    linespacing=1.35)


def position_figure(zh):
    fig = plt.figure(figsize=(7.2, 5.35), layout="none")
    gs = fig.add_gridspec(
        2, 4, left=0.045, right=0.985, top=0.855, bottom=0.175,
        hspace=0.80, wspace=0.26,
    )

    specs = [
        dict(title="conserved\n位置保守" if zh else "conserved",
             va=[(-8, 1.05, 10)], vb=[(-8, 1.05, 10)], ca=[-8], cb=[-8],
             desc="A、B 在同一位置都有边界\n位置相符（精确或在抖动容差内）" if zh else
                  "both samples have a boundary\nat the same position"),
        dict(title="gained_in_B\nB 中获得" if zh else "gained_in_B",
             va=[], vb=[(0, 1.05, 10)], ca=[], cb=[0],
             desc="A 没有边界，B 有\n→ B 中新增了一个边界" if zh else
                  "boundary absent in A,\npresent in B"),
        dict(title="lost_in_B\nB 中丢失" if zh else "lost_in_B",
             va=[(0, 1.05, 10)], vb=[], ca=[0], cb=[],
             desc="A 有边界，B 没有\n→ B 中失去了这个边界" if zh else
                  "boundary present in A,\nabsent in B"),
        dict(title="shifted\n位置偏移" if zh else "shifted",
             va=[(-52, 1.05, 10)], vb=[(52, 1.05, 10)], ca=[-52], cb=[52],
             desc="两侧都有边界，但位置移动了\n位移超过抖动容差（12 kb）" if zh else
                  "both have a boundary but the\nposition moved beyond tolerance"),
        dict(title="complex\n多重候选" if zh else "complex",
             va=[(-95, 0.85, 9), (-10, 1.00, 9), (95, 0.85, 9)],
             vb=[(-90, 0.85, 9), (-6, 1.00, 9), (90, 0.85, 9)],
             ca=[-95, -10, 95], cb=[-90, -6, 90],
             desc="多个边界事件叠在位点上\n无法唯一归属" if zh else
                  "several boundary events overlap\nthe locus; no unique assignment"),
        dict(title="ambiguous\n无法评估" if zh else "ambiguous",
             va=[(0, 1.05, 10)], vb=[(0, 1.05, 10)], ca=[], cb=[],
             mask=(-70, 70),
             desc="覆盖缺失或 TAD 检出不全\n无法判断是否存在" if zh else
                  "coverage gap or incomplete TAD\ncalls: existence is unknown"),
        dict(title="no_boundary_association\n无边界关联" if zh else
                  "no_boundary_{association}",
             va=[], vb=[], ca=[], cb=[],
             desc="附近没有检出任何边界\n与边界变化无关" if zh else
                  "no boundary called anywhere near\nthe locus"),
    ]

    for index, spec in enumerate(specs):
        row, col = divmod(index, 4)
        ax = fig.add_subplot(gs[row, col])
        draw_panel(ax, spec["va"], spec["vb"], spec["ca"], spec["cb"],
                   mask=spec.get("mask"), title=spec["title"], desc=spec["desc"])
        if col == 0 and row == 0:
            ax.set_ylabel("IS", fontsize=6.2, labelpad=2.0)

    # Key panel in the last cell.
    ax = fig.add_subplot(gs[1, 3])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    lines = [
        ("IS 越低 → 边界越强", "lower IS = stronger boundary") if zh
        else ("Lower IS = stronger boundary", ""),
        ("", ""),
        ("灰色三角 = A 检出的边界", "grey triangle = boundary in A") if zh
        else ("grey triangle = boundary in A", ""),
        ("橙色三角 = B 检出的边界", "orange triangle = boundary in B") if zh
        else ("orange triangle = boundary in B", ""),
        ("浅蓝底 = IS-change 位点锚定窗口", "blue band = IS-change locus")
        if zh else ("blue band = IS-change locus", ""),
        ("灰底 = 覆盖缺失，不可评估", "grey = missing coverage") if zh
        else ("grey = missing coverage", ""),
    ]
    ax.text(0.02, 0.95, lines[0][0], fontsize=6.0, va="top", fontweight="bold")
    y = 0.74
    for left, _right in lines[2:]:
        ax.text(0.02, y, left, fontsize=5.5, va="top", color="#333333")
        y -= 0.17
    ax.text(0.02, 0.06, "A 为参照，所有方向标签均从 A 指向 B"
            if zh else "A is the reference; all labels go A → B",
            fontsize=5.2, va="bottom", color="#777777")

    fig.text(0.045, 0.965, "TAD 边界位置状态的判定依据"
             if zh else "How boundary position states are assigned",
             fontsize=7.6, fontweight="bold")
    print_report(audit_layout(fig))
    return fig


def strength_figure(zh):
    fig = plt.figure(figsize=(7.2, 2.75), layout="none")
    gs = fig.add_gridspec(
        1, 4, left=0.05, right=0.985, top=0.80, bottom=0.34, wspace=0.26,
    )

    specs = [
        dict(title="strengthened_in_B\nB 中增强" if zh else "strengthened_in_B",
             va=[(0, 0.62, 12)], vb=[(0, 1.45, 12)],
             desc="位置不变，B 的谷更深\n→ B 的边界更强" if zh else
                  "same position, deeper dip in B"),
        dict(title="weakened_in_B\nB 中减弱" if zh else "weakened_in_B",
             va=[(0, 1.45, 12)], vb=[(0, 0.62, 12)],
             desc="位置不变，B 的谷更浅\n→ B 的边界更弱" if zh else
                  "same position, shallower dip in B"),
        dict(title="stable_strength\n强度稳定" if zh else "stable_strength",
             va=[(0, 1.05, 12)], vb=[(0, 1.05, 12)],
             desc="位置和深度都没有明显变化" if zh else
                  "neither position nor depth changed"),
        dict(title="discordant_or_unevaluable\n尺度间不一致" if zh else
                  "discordant_or_unevaluable",
             va=[(0, 1.05, 12)], vb=[(0, 1.05, 12)], discordant=True,
             desc="小尺度说 B 更强，大尺度说更弱\n或有效尺度不足两个" if zh else
                  "scales disagree, or fewer than two\nvalid scales"),
    ]

    for index, spec in enumerate(specs):
        ax = fig.add_subplot(gs[0, index])
        draw_panel(ax, spec["va"], spec["vb"], [], [], anchor=False,
                   title=spec["title"], desc=spec["desc"])
        ax.set_ylim(-2.05, 0.75)
        if index == 0:
            ax.set_ylabel("IS", fontsize=6.2, labelpad=2.0)
        if spec.get("discordant"):
            inset = ax.inset_axes([0.60, 0.60, 0.36, 0.32])
            bands = ["小", "中", "大"] if zh else ["S", "M", "L"]
            values = [1.4, -1.2, 0.3]
            inset.bar(np.arange(3), values,
                      color=[COL_B if v > 0 else "#8fb8d8" for v in values],
                      width=0.62, lw=0)
            inset.set_xticks(np.arange(3))
            inset.set_xticklabels(bands)
            inset.axhline(0, color="#999999", lw=0.5)
            inset.set_yticks([])
            inset.tick_params(labelsize=4.6, length=1.6, pad=1.0)
            for spine in ("top", "right", "left"):
                inset.spines[spine].set_visible(False)
            inset.set_title("各尺度 z" if zh else "z by band", fontsize=4.6, pad=1.5)

    fig.text(0.05, 0.955, "TAD 边界强度状态的判定依据（仅对位置保守的边界）"
             if zh else "How boundary strength states are assigned (conserved positions only)",
             fontsize=7.6, fontweight="bold")
    print_report(audit_layout(fig))
    return fig


def main():
    zh = "--en" not in sys.argv
    setup_style(journal="nature", lang="zh" if zh else "en")
    matplotlib.rcParams["figure.constrained_layout.use"] = False

    suffix = "" if zh else "_en"
    base = "results/figures/is_change_type_schematic/"

    fig = position_figure(zh)
    export_figure(fig, basename=base + "fig_boundary_position_states" + suffix,
                  formats=["pdf", "svg", "png"], size_inches=(7.2, 5.35),
                  dpi=600, grayscale_preview=True, tight=False)

    fig = strength_figure(zh)
    export_figure(fig, basename=base + "fig_boundary_strength_states" + suffix,
                  formats=["pdf", "svg", "png"], size_inches=(7.2, 2.75),
                  dpi=600, grayscale_preview=True, tight=False)


if __name__ == "__main__":
    main()
