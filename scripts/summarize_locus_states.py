"""Count annotated primary loci before any heatmap filtering, once per comparison."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import pandas as pd

from locus_heatmap_common import POINT_STATES, write_atomic
from scan_locus_heatmap import load_primary


STYLES = {
    "strengthened_in_B": ("Strengthened", "#175967"),
    "weakened_in_B": ("Weakened", "#DB8053"),
    "gained_in_B": ("Gained", "#52B6AA"),
    "lost_in_B": ("Lost", "#A34253"),
    "shifted_in_B": ("Shifted", "#7564A2"),
    "boundary_in_both": ("In both, unclassified", "#A99757"),
    "not_at_boundary": ("Not at a boundary", "#C4CDD5"),
}


def count_states(frame, comparison):
    if not frame.comparison.eq(comparison).all():
        raise ValueError("primary table contains a different comparison")
    if not frame.point_state.isin(POINT_STATES).all():
        raise ValueError("unknown primary point_state")
    rows = []
    for scope, subset in (("all_primary", frame),
                          ("boundary_primary", frame[frame.point_state != "not_at_boundary"])):
        counts = subset.point_state.value_counts()
        n = len(subset)
        for state in POINT_STATES:
            if scope == "boundary_primary" and state == "not_at_boundary":
                continue
            k = int(counts.get(state, 0))
            rows.append((comparison, scope, state, k, n, k / n if n else None))
    table = pd.DataFrame(rows, columns=["comparison", "scope", "point_state", "count", "total", "fraction"])
    # Preserve a single machine-readable header for pandas and spreadsheet imports.
    table["all_primary_n_including_not_at_boundary"] = len(frame)
    table["boundary_primary_n_excluding_not_at_boundary"] = int(
        (frame.point_state != "not_at_boundary").sum()
    )
    return table


def plot_summary(table, labels, output):
    with plt.rc_context({"pdf.fonttype": 42, "font.family": "DejaVu Sans"}):
        figure = plt.figure(figsize=(10.8, 4.65))
        ink = "#1B3542"
        title = "  →  ".join(labels)
        figure.text(.045, .89, title, fontsize=min(17, 905 / max(1, len(title))),
                    color=ink, fontweight="bold")
        figure.text(.045, .815, "Primary loci before filtering for heatmaps", fontsize=11, color="#485F70")
        for i, (scope, title) in enumerate((("all_primary", "All loci"),
                                            ("boundary_primary", "At boundaries"))):
            ax = figure.add_axes([.025 + .275*i, .14, .27, .59])
            data = table[table.scope == scope]
            n = int(data.total.iloc[0])
            active = data[data["count"] > 0]
            if n:
                ax.pie(active["count"], colors=[STYLES[s][1] for s in active.point_state],
                       startangle=90, counterclock=False,
                       wedgeprops={"width": .30, "edgecolor": "white", "linewidth": .8})
            else:
                ax.set(aspect="equal", xlim=(-1.25, 1.25), ylim=(-1.25, 1.25))
                ax.add_patch(Circle((0, 0), .84, fill=False, color="#E5EBF0", lw=18))
                ax.axis("off")
            ax.text(0, .08, f"{n:,}", ha="center", va="center", color=ink,
                    fontsize=23, fontweight="bold")
            ax.text(0, -.20, title, ha="center", color=ink, fontsize=10)
        for x, title, ha in ((.61, "State in B", "left"), (.825, "Count", "right"),
                             (.89, "All", "right"), (.97, "Boundary", "right")):
            figure.text(x, .728, title, fontsize=9, ha=ha, fontweight="bold", color=ink)
        for i, state in enumerate(POINT_STATES):
            label, color = STYLES[state]
            by_scope = table[table.point_state == state].set_index("scope")
            y = .65 - .074*i
            figure.text(.588, y, "●", color=color, fontsize=10)
            figure.text(.61, y, label, fontsize=9, color=ink)
            figure.text(.825, y, f"{int(by_scope.at['all_primary', 'count']):,}",
                        ha="right", fontsize=9, color=ink)
            for x, scope in ((.89, "all_primary"), (.97, "boundary_primary")):
                ratio = by_scope.at[scope, "fraction"] if scope in by_scope.index else None
                figure.text(x, y, "—" if pd.isna(ratio) else f"{ratio:.1%}",
                            fontsize=9, ha="right", color=ink)
        figure.text(.045, .067, "B relative to A    /    Boundary gains and losses alone do not establish TAD splits or fusions.",
                    fontsize=9, color="#485F70")
        output.parent.mkdir(parents=True, exist_ok=True)
        tmp = output.with_suffix(".tmp.pdf")
        try:
            figure.savefig(tmp, format="pdf")
            tmp.replace(output)
        finally:
            plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("annotated", "config", "counts", "chart"):
        parser.add_argument("--" + option, type=Path, required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8"))
    table = count_states(load_primary(args.annotated), config["comparison"])
    labels = config.get("display_labels") or (config["sample_a"], config["sample_b"])
    plot_summary(table, labels, args.chart)
    write_atomic(table, args.counts, list(table.columns))


if __name__ == "__main__":
    main()
