#!/usr/bin/env python3
"""Draw the conceptual schematic of the five IS-change event types.

The panels are idealized cartoons, not measured tracks: each panel is built from
an analytic delta-IS profile so that the qualitative shape of one detection
class is unmistakable. The three metric badges under each panel record which of
the three detection metrics this shape is meant to satisfy.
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
COL_D = "#0072B2"
COL_ON = "#009E73"
COL_OFF = "#b9b9b9"


def transition_delta(x):
    """A sustained level change: IS steps from one plateau to the other."""
    return -1.20 * np.tanh((x - 0.0) / 11.0)


def broad_shift_delta(x):
    """A wide block of shifted IS with gradual shoulders, no single summit."""
    return -1.00 * (1.0 / (1.0 + np.exp(-(x + 28) / 8.0))) * (
        1.0 / (1.0 + np.exp((x - 28) / 8.0))
    )


def focal_pulse_delta(x):
    """A narrow spike against a flat background."""
    return 1.85 * np.exp(-0.5 * ((x - 1.0) / 3.2) ** 2)


def mixed_delta(x):
    """Step plus narrow spike plus a broad bump all at the same locus."""
    step = -0.60 * np.tanh((x - 5.0) / 10.0)
    spike = 1.20 * np.exp(-0.5 * ((x - 1.0) / 2.8) ** 2)
    bump = -0.50 * np.exp(-0.5 * ((x + 3.0) / 17.0) ** 2)
    return step + spike + bump


PANELS = [
    ("transition", "台阶式", "整段平台平移，单点没有尖峰",
     transition_delta, ("Amp", "Trans")),
    ("focal_pulse", "孤立尖峰", "背景平坦，只有极窄一段凸起",
     focal_pulse_delta, ("Amp", "Pulse")),
    ("broad_shift", "宽幅平移", "几十个 bin 同向偏移，没有明确峰顶",
     broad_shift_delta, ("Amp",)),
    ("mixed", "复合形状", "台阶、尖峰、宽幅起伏叠在同一位置",
     mixed_delta, ("Amp", "Trans", "Pulse")),
]

EN_SUBS = ["step change", "narrow spike", "broad block", "all three"]


def main():
    zh = "--en" not in sys.argv
    setup_style(journal="nature", lang="zh" if zh else "en")
    # setup_style enables constrained layout globally; it overrides the manual
    # gridspec margins below, so it must be switched off for this figure.
    matplotlib.rcParams["figure.constrained_layout.use"] = False

    fig = plt.figure(figsize=(7.2, 4.7), layout="none")
    gs = fig.add_gridspec(
        2, 5, height_ratios=[1.0, 1.10],
        left=0.105, right=0.988, top=0.795, bottom=0.355,
        hspace=0.40, wspace=0.30,
    )

    x = np.linspace(-45, 45, 181)
    base = 0.55 * np.sin(x / 23.0) + 0.20 * np.sin(x / 7.0 + 1.0)
    base = 1.35 * (base - base.mean()) / base.std()

    for col in range(5):
        ax_top = fig.add_subplot(gs[0, col])
        ax_d = fig.add_subplot(gs[1, col], sharex=ax_top)

        if col < 4:
            name, zh_sub, desc, delta_fn, active = PANELS[col]
            sub = zh_sub if zh else EN_SUBS[col]
            delta_curves = [delta_fn(x)]
        else:
            name = "recovered_peak\n/ recovered_valley"
            sub = "低幅但多尺度同峰" if zh else "3 scales agree"
            desc = "单尺度幅度不足，三尺度同峰"
            delta_curves = [
                0.55 * np.exp(-0.5 * ((x - 1.0) / 5.0) ** 2),
                0.42 * np.exp(-0.5 * ((x - 1.0) / 9.5) ** 2),
                0.31 * np.exp(-0.5 * ((x - 1.0) / 15.0) ** 2),
            ]
            active = ("Amp", "Pulse")

        ax_top.plot(x, base, color=COL_A, lw=1.0, ls="--", zorder=3)
        ax_top.plot(x, base + delta_curves[0], color=COL_B, lw=1.3, zorder=4)

        ax_d.fill_between(x, 0, delta_curves[0], color=COL_D, alpha=0.20, lw=0)
        if col < 4:
            ax_d.plot(x, delta_curves[0], color=COL_D, lw=1.35, zorder=3)
        else:
            for d, c, ls in zip(delta_curves, ["#002b3d", COL_D, "#7ab8de"],
                                ["-", "--", ":"]):
                ax_d.plot(x, d, color=c, lw=1.05, ls=ls, zorder=3)
            ax_d.text(0.50, 0.055, "小 / 中 / 大尺度" if zh else "3 scales",
                      transform=ax_d.transAxes, ha="center", va="bottom",
                      fontsize=5.2, color="#5a5a5a")

        for ax in (ax_top, ax_d):
            ax.set_xlim(-45, 45)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.tick_params(labelsize=6.0, length=2.2, pad=1.5)
            ax.set_xticks([-40, 0, 40])

        ax_top.tick_params(labelbottom=False)
        ax_top.set_ylim(-3.3, 3.3)
        ax_top.set_yticks([])
        ax_top.set_ylabel("IS" if col == 0 else "", fontsize=6.4, labelpad=2.0)

        ax_d.set_ylim(-2.7, 2.9)
        ax_d.set_yticks([-2, 0, 2])
        ax_d.set_xticklabels(["-160", "0", "+160"])
        ax_d.axhline(0, color="#b0b0b0", lw=0.6, zorder=1)
        ax_d.set_xlabel("距事件中心 (kb)" if zh else "distance (kb)",
                        fontsize=6.2, labelpad=2.5)
        ax_d.set_ylabel("ΔIS" if col == 0 else "", fontsize=6.4, labelpad=2.0)

        ax_top.set_title(f"{name}\n{sub}", fontsize=6.9, pad=5.0, linespacing=1.35)

        # Metric badges: active metrics bold green, inactive grey.
        badge_x = 0.04
        for metric in ("Amp", "Trans", "Pulse"):
            on = metric in active
            ax_d.text(badge_x, 0.945, metric, transform=ax_d.transAxes,
                      ha="left", va="center", fontsize=5.4,
                      color=COL_ON if on else COL_OFF,
                      fontweight="bold" if on else "normal")
            badge_x += 0.31

        if zh:
            ax_top.annotate(desc, xy=(0.5, -0.09), xycoords="axes fraction",
                            ha="center", va="top", fontsize=5.5, color="#4a4a4a")

    fig.text(0.012, 0.700, "A", fontsize=10.5, fontweight="bold", va="center")
    fig.text(0.012, 0.330, "B", fontsize=10.5, fontweight="bold", va="center")
    fig.text(
        0.075, 0.930,
        "A  两个样本的绝缘分数曲线       B  差值 ΔIS = B − A（全基因组稳健标准化）"
        if zh else
        "A  insulation-score tracks       B  ΔIS = B − A, robustly standardized",
        fontsize=7.4, ha="left",
    )

    handles = [
        plt.Line2D([0], [0], color=COL_A, ls="--", lw=1.0,
                   label="样本 A" if zh else "sample A"),
        plt.Line2D([0], [0], color=COL_B, lw=1.3,
                   label="样本 B" if zh else "sample B"),
        plt.Line2D([0], [0], color=COL_D, lw=1.35,
                   label="ΔIS" if zh else "ΔIS"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
               fontsize=6.5, bbox_to_anchor=(0.545, 0.185), handlelength=1.8,
               columnspacing=2.2)
    fig.text(
        0.545, 0.092,
        "Amp = 局部偏离幅度     Trans = 跨点过渡     Pulse = 孤立脉冲\n"
        "绿色 = 通过该指标阈值     灰色 = 未通过"
        if zh else
        "Amp = local deviation     Trans = step across the point     Pulse = isolated spike\n"
        "green = metric passes threshold     grey = does not",
        fontsize=6.1, ha="center", va="center", linespacing=1.55,
    )

    print_report(audit_layout(fig))
    out = export_figure(
        fig,
        basename="results/figures/is_change_type_schematic/fig_is_change_types"
        + ("" if zh else "_en"),
        formats=["pdf", "svg", "png"],
        size_inches=(7.2, 4.7),
        dpi=600,
        grayscale_preview=True,
        tight=False,
    )
    print("\n".join(out))


if __name__ == "__main__":
    main()
