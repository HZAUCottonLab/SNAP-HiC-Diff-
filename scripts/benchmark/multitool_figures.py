#!/usr/bin/env python3
"""Wave 42. Redraw archived figures and write descriptive checks on a compute node."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
os.environ["MPLBACKEND"] = "Agg"
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))

import numpy as np
import pandas as pd

from benchmark import metrics_evaluator as me, multitool_diagnostics as posthoc, schema
from benchmark import v31_u2_mouse as u2
from benchmark.contract import load_contract
from benchmark.resampling import block_labels, bootstrap_mean

ROOT = Path("/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/outputs")
INDEX = ROOT / "multitool_comparison_v1"
HUMAN = ROOT / "confirm_v1_1_6/gate_b_human"
DEV = ROOT / "v3_1_human_v1_2_3/gate_R"
MOUSE = ROOT / "v3_1_u2_mouse_v1_2_3/primary_deep/gate_U2"
PEAKS = ROOT.parent / "data/benchmark_external/hg38"
V2, DEV31, BS = "SNAP_v2", "SNAP_v3.1", "cooltools_delta_BS"
TOOLS = (V2, DEV31, BS, "cooltools_delta_IS", "cooltools_delta_IS_4kb",
         "TADCompare", "DiffDomain", "hicDifferentialTAD")
LABELS = dict(zip(TOOLS, ("SNAP v2 · official", "SNAP v3.1 · development", "cooltools ΔBS",
                          "cooltools ΔIS", "cooltools ΔIS (4 kb)", "TADCompare", "DiffDomain",
                          "hicDifferentialTAD\n(domain-projected)")))
FOLDS = {"RAD21": ("call_rep1", "call_rep2"), "Nora": ("call_rep1",)}
CAP = {"RAD21": 196, "Nora": 75}
CONTROLS = {"call_rep1": (0.47101551136645287, 0.6069105324052397),
            "call_rep2": (0.451173977489303, 0.5817412085015075)}
DIRECTIONS = {"weakened": schema.WEAKENED, "strengthened": schema.STRENGTHENED}
LIMIT = {"A": 1., "B": 1., "B_minus_A": .5}
KEY = ["chrom", "point_bp"]


def save(frame, path):
    pd.DataFrame(frame).to_csv(path, sep="\t", index=False, na_rep="NA", mode="x")


def sizes_for(ds):
    path = (DEV if ds == "RAD21" else MOUSE) / "chrom.sizes"
    sizes = dict(pd.read_csv(path, sep="\t", header=None).itertuples(index=False, name=None))
    allowed = {"chr2"} if ds == "Nora" else {f"chr{i}" for i in range(1, 23) if i != 19}
    if set(sizes) != allowed:
        raise ValueError(f"unexpected chromosome set in {path}")
    return sizes


def cell(ds, split, tool, suffix="boundary.tsv"):
    if split not in (*FOLDS[ds], "null") or tool not in TOOLS:
        raise ValueError((ds, split, tool))
    name = "SNAP-HiC-Diff" if tool in (V2, DEV31) else tool
    if ds == "RAD21":
        group = {V2: "v2_gn", BS: "v3_gn"}.get(tool, "main")
        folder = DEV / "runs" / split if tool == DEV31 else HUMAN / "runs" / split / group
        comparison = "HCT116_RAD21_UT_vs_IAA6h"
    else:
        folder = MOUSE / "runs" / split / ("v2" if tool == V2 else "main")
        comparison = u2.NAME
    return folder / "calls" / schema.file_name(name, comparison, split, "unified_20kb", suffix)


def calls_for(ds, split, tool):
    calls = schema.read_table(cell(ds, split, tool), "boundary")
    if not set(calls.chrom) <= set(sizes_for(ds)) or not calls.split.eq(split).all():
        raise ValueError(f"unexpected calls for {ds} {tool} {split}")
    return calls


def ap_intervals(truth, scores, blocks):
    """Same draws as U2 auprc_difference, shared across all tools and both references."""
    names, code = np.unique(np.asarray(blocks, str), return_inverse=True)
    if len(names) < 2 or not truth.any():
        raise ValueError("A1 requires positives and at least two occupied blocks")
    points = {t: me.average_precision(truth, score) for t, score in scores.items()}
    every = np.arange(len(truth))
    draws = {t: [] for t in scores}
    for weights in u2.block_draws(len(names)):
        at = np.repeat(every, weights[code])
        for t, score in scores.items():
            draws[t].append(me.average_precision(truth[at], score[at]))
    result = []
    for tool, value in points.items():
        for ref in (None, V2, DEV31):
            if ref == tool:
                continue
            diff = np.asarray(draws[tool]) - (draws[ref] if ref else 0)
            result.append(dict(tool=tool, reference=ref or "absolute", n_blocks=len(names),
                               finite_draws=np.isfinite(diff).sum(),
                               **u2._interval(value - points.get(ref, 0), diff)))
    return result


def check_controls(split, values):
    for tool, target in zip((V2, DEV31), CONTROLS[split]):
        if not np.isclose(values[tool], target, atol=1e-10, rtol=0):
            raise ValueError(f"R2 mismatch {tool} {split}: {values[tool]} vs {target}")


def insulation(split, side):
    return HUMAN / "runs" / split / "main/calls/shared" / f"insulation.{side}.20000.100000.tsv"


def ranked_boundaries(ds, split, calls, sizes):
    path = (insulation(split, "A") if ds == "RAD21" else
            MOUSE / "runs" / split / "main/calls/shared/insulation.A.20000.100000.tsv")
    baseline = pd.read_csv(path, sep="\t")
    base = baseline[baseline.is_boundary_100000.astype(bool) & baseline.chrom.isin(sizes)].reset_index(drop=True)
    base["point_bp"] = base.start + 10000
    contract = load_contract()
    tol = contract["output_schema"]["matching"]["primary_tolerance_bp"]
    files = ([PEAKS / f"HCT116_{f}.narrowPeak.gz" for f in ("CTCF.ENCFF273SBR", "RAD21.ENCFF391AAM")]
             if ds == "RAD21" else [u2.DATA / u2.PEAKS[f] for f in ("CTCF", "RAD21")])
    peaks = [schema.read_bed(p) for p in files]
    truth = np.logical_and.reduce([me.near_peaks(base, p[p.chrom.isin(sizes)], tol) for p in peaks])
    scores = {t: u2.boundary_scores(base, c, tol) for t, c in calls.items()}
    blocks = block_labels(base.chrom, base.point_bp, sizes)
    if ds == "RAD21":
        check_controls(split, {t: me.average_precision(truth, scores[t]) for t in (V2, DEV31)})
        rows = ap_intervals(truth, scores, blocks)
    else:
        rows = [dict(tool=t, reference="absolute", value=me.average_precision(truth, s)) for t, s in scores.items()]
    precision = posthoc.equal_k(truth, scores, blocks)
    for row in rows + precision:
        t, ref = row["tool"], row["reference"]
        row.update(dataset=ds, split=split, boundaries=len(base), positives=truth.sum(), candidates=len(calls[t]),
                   finite_scores=np.isfinite(scores[t]).sum(), source=cell(ds, split, t),
                   reference_source=cell(ds, split, ref) if ref in calls else None,
                   baseline=path, ctcf=files[0], rad21=files[1],
                   tolerance_bp=tol, evaluator_contract=contract["contract"]["version"])
    return rows, precision


def classify_sites(loci):
    """Exact bin overlap, before finite-score filtering. Retain each tool's own controls."""
    parts = []
    for tool, other, unique in ((V2, DEV31, "v2_only"), (DEV31, V2, "v3.1_only")):
        frame = loci[tool].merge(loci[other][KEY], on=KEY, how="left", indicator=True, validate="1:1")
        parts.append(frame.assign(tool=tool, subset=np.where(frame.pop("_merge") == "both", "shared", unique)))
    return pd.concat(parts, ignore_index=True)


def diagnostic(split, loci, calls):
    frame = classify_sites(loci)
    bs = pd.concat([calls[t][KEY + ["bs_a", "bs_b"]].assign(tool=t) for t in (V2, DEV31)])
    frame = frame.merge(bs, on=["tool", *KEY], how="left", validate="1:1")
    if frame[["bs_a", "bs_b"]].isna().any().any():
        raise ValueError("missing summit BS in 4c")
    score = "log2_insulation_score_100000"
    for side in "AB":
        x = pd.read_csv(insulation(split, side), sep="\t", usecols=["chrom", "start", score])
        x = x.assign(point_bp=x.start + 10000).rename(columns={score: side})
        frame = frame.merge(x[KEY + [side]], on=KEY, how="left", validate="m:1")
    frame["delta_IS_20kb"] = frame["B"] - frame["A"]
    frame["split"] = split
    rule = load_contract()["direction_rule"]
    frame["tau"] = rule["tau"]["value"]
    for tau in rule["tau_sensitivity"]["grid"]:
        frame[f"either_BS_ge_{tau}"] = frame[["bs_a", "bs_b"]].max(axis=1) >= tau
    return frame


def describe_sites(sites):
    rows = []
    for (split, tool, subset), part in sites.groupby(["split", "tool", "subset"]):
        for chrom, group in [("ALL", part), *part.groupby("chrom")]:
            row = dict(split=split, tool=tool, subset=subset, chrom=chrom, n=len(group))
            for col in ["bs_a", "bs_b", "delta_IS_20kb", "bc_a", "bc_b", "E", "E_minus_background"]:
                x = group[col].dropna()
                row.update({f"{col}_n": len(x), f"{col}_mean": x.mean(), f"{col}_median": x.median(),
                            f"{col}_q25": x.quantile(.25), f"{col}_q75": x.quantile(.75)})
            for col in group.filter(regex="^either_BS_ge_"):
                row[col] = group[col].sum()
            rows.append(row)
    return rows


def check_tiles(matrices):
    for key in LIMIT:
        if matrices[key].shape != (21, 21):
            raise ValueError(f"invalid ATA grid for {key}")
    np.testing.assert_allclose(matrices["B"] - matrices["A"], matrices["B_minus_A"], equal_nan=True)


def panel_stats(loci, sizes, plotted):
    blocks = block_labels(loci.chrom, loci.point_bp, sizes)
    result = bootstrap_mean(loci.E_minus_background.to_numpy(float), blocks)
    matched = result.pop("n")
    return dict(n_selected=len(loci), n_plotted=plotted, n_finite=int(np.isfinite(loci.E).sum()),
                n_matched=matched, insufficient=min(plotted, matched) < 20, **result)


def archive_tiles(record, sizes):
    from benchmark import ata_evaluator as ata
    scale = ROOT / record["source"]
    path = ROOT / record["pileup.npz"]
    if path != scale.with_name(scale.name.removesuffix(".scale.tsv") + ".pileup.npz"):
        raise ValueError(f"ATA index mismatch: {path}")
    loci_path = scale.with_name(scale.name.removesuffix(".scale.tsv") + ".loci.tsv")
    loci = schema.read_table(loci_path)
    if not set(loci.chrom) <= set(sizes):
        raise ValueError(loci_path)
    metadata = schema.read_table(scale).set_index(["panel", "matrix"], verify_integrity=True)
    panels = {}
    with np.load(path, allow_pickle=False) as archive:
        for panel, direction in DIRECTIONS.items():
            chosen = loci[loci.direction == direction]
            matrices = {k: archive[f"{panel}.{k}"] for k in LIMIT}
            check_tiles(matrices)
            for k, lim in LIMIT.items():
                item = metadata.loc[(panel, k)]
                clip = ata.clipped_fraction(matrices[k], (-lim, lim))
                if (item.vmin, item.vmax) != (-lim, lim) or not np.isclose(clip, item.clipped_fraction, equal_nan=True):
                    raise ValueError(f"scale mismatch: {scale}, {panel}, {k}")
                stats = panel_stats(chosen, sizes, int(item.n))
                stats.update(panel=panel, matrix=k, clip=clip, finite_all=int(np.isfinite(loci.E).sum()),
                             selected_all=len(loci), loci=loci_path, pileup=path, scale=scale,
                             contract=record["contract"], commit=record["commit"])
                panels[panel, k] = matrices[k], stats
    return panels, loci


def nora_values(path):
    frame = schema.read_table(path)
    chosen = frame[(frame.tier == "G1_4_union") & (frame.flank_bp == 0) & (frame.split == "call_rep1")
                   & (frame.track == "unified_20kb") & (frame.operating_point == "default")
                   & (frame.universe == "tool_evaluable")]
    values = chosen.set_index("tool", verify_integrity=True).obs_exp
    if set(values.index) != set(TOOLS) or not np.isfinite(values).all():
        raise ValueError("incomplete Nora E4")
    return values


def overview(ds, split, ap):
    wide = schema.read_table(INDEX / "wide.tsv")
    wide = wide[(wide.dataset == ds) & wide.tool.isin(TOOLS)].set_index("tool", verify_integrity=True)
    tag = "r" + split[-1]
    source = INDEX / ("figures_v1/optional/Nora_default_E4.tsv" if ds == "Nora" else "wide.tsv")
    gap = nora_values(source) if ds == "Nora" else wide[tag + "_OE_0"]
    if ds == "Nora":
        np.testing.assert_allclose([ap[t] for t in TOOLS], wide.loc[list(TOOLS), "r1_AP"], atol=1e-10, rtol=0)
    return [dict(dataset=ds, split=split, tool=t, default=wide.loc[t, tag + "_default"],
                 FPR001=wide.loc[t, tag + "_FPR001"], null_rate=wide.loc[t, "null_FDP_null"],
                 gap_OE=gap[t], gap_source=source, AP=ap[t] if ds == "RAD21" else wide.loc[t, "r1_AP"],
                 versions=wide.loc[t, "versions"], long_lines=wide.loc[t, "long_lines"]) for t in TOOLS]


def number(x, fmt=".3f"):
    return format(x, fmt) if np.isfinite(x) else "NA"


def draw_overview(fig, rows):
    """Numeric strip with within-column bars. A log axis keeps the null reference visible."""
    from matplotlib.patches import Rectangle
    columns = [("default", "Default", ",.0f"), ("FPR001", "At FPR 0.001", ",.0f"),
               ("null_rate", "Null rate  |  line at 0.010", ".5f"),
               ("gap_OE", "Gap O/E  ·  0 kb", ".3f"), ("AP", "Grouped AUPRC", ".4f")]
    for col, (field, title, fmt) in enumerate(columns):
        ax = fig.add_axes([.205 + col * .157, .782, .087, .145])
        ax.set_title(title, x=.78, fontsize=10, color="#16304a", weight="bold")
        ax.set_ylim(-.5, 7.5)
        ax.set_axis_off()
        end = 1 if field in ("AP", "null_rate") else max(1, np.nanmax([r[field] for r in rows]))
        if field == "null_rate":
            ax.set_xscale("log")
            ax.axvline(.010, color="#ac3918", lw=1.3, zorder=3)
            ax.text(.5, -.07, "log scale  0.001 – 1", transform=ax.transAxes, ha="center", fontsize=8)
        elif field == "gap_OE":
            ax.axvline(1., color="#ac3918", lw=1.3, zorder=3)
            ax.text(.5, -.07, "line at 1.0", transform=ax.transAxes, ha="center", fontsize=8)
        left = .001 if field == "null_rate" else 0
        ax.set_xlim(left, end)
        for i, row in enumerate(rows):
            value = row[field]
            color = ("#abd4ed", "#84d0ba", "#d5dfe7")[min(i, 2)]
            if np.isfinite(value):
                ax.add_patch(Rectangle((left, 7-i-.37), value-left, .74, fc=color))
            ax.text(1.59, 7-i, number(value, fmt), transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=10)
            if col == 0:
                ax.text(-.13, 7-i, LABELS[row["tool"]].replace("\n", " "), transform=ax.get_yaxis_transform(),
                        ha="right", va="center", fontsize=9, weight="bold" if i < 2 else "normal")


def draw_page(ds, split, tiles, rows, out, pdf):
    import matplotlib.pyplot as plt
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    plt.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    descriptive = split == "null"
    title = "HCT116 RAD21" if ds == "RAD21" else "Nora CTCF · chr2"
    tag = (f"Descriptive same-pair null · top {CAP[ds]} defaults · no held-out inference" if descriptive
           else f"Call replicate {split[-1]} · score replicate {3-int(split[-1])} · top 200 defaults or all available")
    fig = plt.figure(figsize=(17, 19 if descriptive else 23), facecolor="white")
    fig.text(.025, .967, title, fontsize=20, color="#16304a", weight="bold")
    fig.text(.975, .968, tag, fontsize=14, ha="right")
    top = .89 if descriptive else .684
    if rows:
        draw_overview(fig, rows)
        fig.text(.025, .755, "FPR counts are projected borders for hicDifferentialTAD.   NA = unavailable or ineligible.   "
                 "Gap expectations use tool-specific universes.", fontsize=10)
        fig.text(.025, .741, "SNAP v2 emits default calls only, which truncates its AUPRC.   "
                 "SNAP v3.1 was developed with RAD21 and Nora chr2 data exposed.", fontsize=10, weight="bold")
    for i, label in enumerate(("Loss  ·  weakened in B", "Gain  ·  strengthened in B")):
        fig.text(.36 + i*.416, top+.028, label, ha="center", fontsize=14, weight="bold", color="#16304a")
    grid = fig.add_gridspec(8, 7, width_ratios=[1, 1, 1, .24, 1, 1, 1], left=.167, right=.97,
                            top=top, bottom=.115 if descriptive else .093, wspace=.08, hspace=.68)
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#e2e5e8")
    for i, t in enumerate(TOOLS):
        for j, panel in enumerate(DIRECTIONS):
            for m, (key, lim) in enumerate(LIMIT.items()):
                matrix, s = tiles[t][panel, key]
                ax = fig.add_subplot(grid[i, 4*j+m])
                ax.imshow(matrix, interpolation="nearest", cmap=cmap, vmin=-lim, vmax=lim)
                ax.set(xticks=[], yticks=[])
                if j == m == 0:
                    box = ax.get_position()
                    y = (box.y0 + box.y1) / 2
                    fig.text(.022, y, LABELS[t], va="center", fontsize=11, weight="bold" if i < 2 else "normal")
                    if t == "TADCompare" and not descriptive:
                        n, total = s["finite_all"], s["selected_all"]
                        fig.text(.022, y-.014, f"{n}/{total} finite E",
                                 color="#a1351a" if 2*n < total else "#16304a", fontsize=9)
                name = {"A": "A", "B": "B", "B_minus_A": "B−A"}[key]
                text = f"{name}   plotted {s['n_plotted']}   clip {number(s['clip'], '.1%')}"
                if not descriptive:
                    text += f"\nfinite {s['n_finite']}   matched {s['n_matched']}"
                    if key == "B_minus_A":
                        ax.set_xlabel(f"E−bg {number(s['value'])}  [{number(s['ci_low'])}, {number(s['ci_high'])}]",
                                      fontsize=8, labelpad=2)
                ax.set_title(text, fontsize=8.5, pad=3)
                if s["n_plotted"] == 0:
                    ax.text(.5, .5, "missing", transform=ax.transAxes, ha="center", va="center")
                if key == "B" and s["insufficient"]:
                    ax.set_xlabel("insufficient n", fontsize=8, color="#972b13", labelpad=2)
    for i, (lim, text) in enumerate(((1, "A and B  ·  log₂ mean O/E"), (.5, "B−A  ·  difference"))):
        ax = fig.add_axes([.215+.41*i, .075 if descriptive else .054, .28, .009])
        fig.colorbar(ScalarMappable(Normalize(-lim, lim), cmap), cax=ax, orientation="horizontal",
                     ticks=[-lim, 0, lim]).set_label(text, fontsize=10)
    footer = ("A and B are untreated replicates. No matching or E3 interval." if descriptive else
              "A untreated, B depleted. E−bg is the directional matched effect with a 95% block CI. "
              "Insufficient n if plotted or matched < 20.")
    note = "Calls with unresolved direction are not shown."
    if ds == "RAD21" and not descriptive:
        note += "   TADCompare: most plotted windows lack finite E. Fewer than 20 sites per direction have matched effects."
    fig.text(.5, .024, note, ha="center", fontsize=10)
    fig.text(.5, .012, "20 kb bins · ±200 kb · grey = missing · clip = fraction of finite pixels outside scale.   " + footer,
             ha="center", fontsize=10)
    pdf.savefig(fig)
    fig.savefig(out / f"{ds}_{split}.png", dpi=220)
    plt.close(fig)


def audit_counts(split, calls, loci):
    """Recheck raw-table claims separately from controls that determine job validity."""
    thresholds = schema.read_table(HUMAN / "evaluation_gn/E1_null.tsv")
    thresholds = thresholds[thresholds.track == "unified_20kb"].set_index("tool", verify_integrity=True)
    hic, delta = "hicDifferentialTAD", "cooltools_delta_IS_4kb"
    thr = thresholds.loc[hic, "threshold_0.001"]
    domains = schema.read_table(cell("RAD21", split, hic, "domain.tsv"))
    t = loci["TADCompare"]
    sizes = sizes_for("RAD21")
    near_end = (t.start < 200000) | (t.end + 200000 > t.chrom.map(sizes))
    n_domains, n_borders = (domains.score >= thr).sum(), (calls[hic].score >= thr).sum()
    return dict(split=split, domain_threshold=thr, domains=n_domains, borders=n_borders,
                borders_per_domain=n_borders / n_domains if n_domains else np.nan,
                v2_all_default=calls[V2].called_default.all(),
                IS4_threshold=thresholds.loc[delta, "threshold_0.001"],
                IS4_max=calls[delta].score.max(), IS4_median=calls[delta].score.median(),
                IS4_top_min=loci[delta].score.min(), IS4_null_max=calls_for("RAD21", "null", delta).score.max(),
                TADCompare_edge_windows=near_end.sum(),
                TADCompare_missing_both=t[["bc_a", "bc_b"]].isna().all(axis=1).sum(),
                TADCompare_finite=np.isfinite(t.E).sum(), TADCompare_matched=np.isfinite(t.E_minus_background).sum())


def indexed_tiles(idx, ds, split, tool, sizes):
    record = idx.loc[(ds, split, tool)]
    gate = MOUSE if ds == "Nora" else DEV if tool == DEV31 else HUMAN
    for key in ("source", "pileup.npz"):
        if not (ROOT / record[key]).resolve().is_relative_to(gate.resolve()):
            raise ValueError(f"outside archive for {ds} {tool}: {record[key]}")
    return archive_tiles(record, sizes)


def figures(out):
    from matplotlib.backends.backend_pdf import PdfPages
    idx = schema.read_table(INDEX / "ata.tsv")
    idx = idx[(idx["mode"] == "boundary") & (idx["op"] == "top_200") &
              idx.tool.isin(TOOLS) & idx.dataset.isin(FOLDS)]
    idx = idx.set_index(["dataset", "split", "tool"], verify_integrity=True)
    all_ap, overview_rows, stats, diagnostic_rows, checks = [], [], [], [], []
    precision_rows, selected = [], {}
    for ds, folds in FOLDS.items():
        sizes = sizes_for(ds)
        with PdfPages(out / ("main_RAD21.pdf" if ds == "RAD21" else "supplement_Nora.pdf")) as pdf:
            for split in folds:
                tiles, loci, ap = {}, {}, {}
                for t in TOOLS:
                    tiles[t], loci[t] = indexed_tiles(idx, ds, split, t, sizes)
                    stats.extend(dict(dataset=ds, split=split, tool=t, **s) for _, s in tiles[t].values())
                calls = {t: calls_for(ds, split, t) for t in TOOLS}
                results, precision = ranked_boundaries(ds, split, calls, sizes)
                for r in results + precision:
                    for prefix, tool in (("", r["tool"]), ("reference_", r["reference"])):
                        if tool in TOOLS:
                            for key in ("contract", "commit"):
                                r[prefix + key] = idx.loc[(ds, split, tool), key]
                precision_rows.extend(precision)
                ap = {r["tool"]: r["value"] for r in results if r["reference"] == "absolute"}
                if ds == "RAD21":
                    all_ap.extend(results)
                    diagnostic_rows.append(diagnostic(split, loci, calls))
                    checks.append(audit_counts(split, calls, loci))
                    selected[split] = {t: loci[t].assign(source=tiles[t]["weakened", "A"][1]["loci"])
                                       for t in (*posthoc.IS_TOOLS, "TADCompare")}
                rows = overview(ds, split, ap)
                overview_rows.extend(rows)
                draw_page(ds, split, tiles, rows, out, pdf)
    sites = pd.concat(diagnostic_rows, ignore_index=True)
    save(sites, out / "4c_sites.tsv")
    save(describe_sites(sites), out / "4c_summary.tsv")
    save(checks, out / "audit_counts.tsv")
    save(all_ap, out / "grouped_AP.tsv")
    save(stats, out / "panels.tsv")
    display = pd.DataFrame(overview_rows)
    for col in ("default", "FPR001"):
        display[col] = display[col].astype("Int64")
    save(display, out / "overview.tsv")
    save(precision_rows, out / "posthoc_precision.tsv")
    redraw_null(out)
    cap = CAP["RAD21"]
    selected["null"] = {}
    for t in posthoc.IS_TOOLS:
        sites = me.operating_sets(calls_for("RAD21", "null", t), top_k=cap)[f"top_{cap}"][0]
        selected["null"][t] = sites.assign(source=cell("RAD21", "null", t))
    for split, tools in selected.items():
        for t, sites in tools.items():
            if len(sites) != (cap if split == "null" else 200):
                raise ValueError(f"unexpected selection size: {split} {t}")
    for name, table in posthoc.rad21(selected, HUMAN, PEAKS, sizes_for("RAD21")).items():
        save(table, out / f"posthoc_{name}.tsv")


def redraw_null(out):
    """Reuse the completed v1 null pileups without regenerating them."""
    from matplotlib.backends.backend_pdf import PdfPages
    from benchmark.ata_evaluator import clipped_fraction
    folder = INDEX / "figures_v1/optional"
    if not (folder / "COMPLETE").is_file():
        raise ValueError("incomplete null archive")
    records = schema.read_table(folder / "same_pair_null.tsv").set_index(
        ["dataset", "tool", "panel", "matrix"], verify_integrity=True)
    with PdfPages(out / "descriptive_same_pair_null.pdf") as pdf:
        for ds in FOLDS:
            tiles = {t: {} for t in TOOLS}
            for t in TOOLS:
                with np.load(folder / f"{ds}_{t}.same_pair_null.npz", allow_pickle=False) as arrays:
                    for panel in DIRECTIONS:
                        matrices = {k: arrays[f"{panel}.{k}"] for k in LIMIT}
                        check_tiles(matrices)
                        for k, lim in LIMIT.items():
                            s = records.loc[(ds, t, panel, k)].to_dict()
                            clip = clipped_fraction(matrices[k], (-lim, lim))
                            if (s["cap"] != CAP[ds] or s["insufficient"] != (s["n_plotted"] < 20)
                                    or not np.isclose(clip, s["clip"], equal_nan=True)):
                                raise ValueError(f"null metadata mismatch: {ds} {t} {panel} {k}")
                            tiles[t][panel, k] = matrices[k], s
            draw_page(ds, "null", tiles, None, out, pdf)


def matrix_uri(ds, split, side, resolution):
    """Optional invocation only. Check contigs before any pixel operation."""
    import cooler
    if (ds, split, resolution) not in {("RAD21", "null", 20000), ("Nora", "null", 20000),
                                       ("Nora", "call_rep1", 4000), ("Nora", "null", 4000)}:
        raise ValueError("outside optional scope")
    gate = HUMAN if ds == "RAD21" else MOUSE
    path = gate / "runs" / split / "main/matched" / f"{side}.mcool"
    uri = f"{path}::resolutions/{resolution}"
    if set(cooler.Cooler(uri).chromnames) != set(sizes_for(ds)):
        raise ValueError(f"unexpected chromosomes: {uri}")
    return uri


def descriptive_null(ds, out):
    """The two matrices also made the calls. No holdout E3, tests or background fit."""
    from benchmark import ata_evaluator as ata
    pair = [ata.ObservedExpected(matrix_uri(ds, "null", side, 20000)) for side in "AB"]
    tiles = {}
    for t in TOOLS:
        selected = me.operating_sets(calls_for(ds, "null", t), top_k=CAP[ds])[f"top_{CAP[ds]}"][0]
        if len(selected) != CAP[ds]:
            raise ValueError(f"{ds} {t}: fewer than {CAP[ds]} null defaults")
        tiles[t], arrays = {}, {}
        for panel, direction in DIRECTIONS.items():
            chosen = selected[selected.direction == direction]
            (a, na), (b, nb) = [ata.pileup(oe, chosen) for oe in pair]
            if na != nb:
                raise ValueError(f"null A/B windows differ: {ds} {t} {panel}")
            matrices = dict(A=a, B=b, B_minus_A=b-a)
            check_tiles(matrices)
            for k, matrix in matrices.items():
                arrays[f"{panel}.{k}"] = matrix
                stats = dict(dataset=ds, tool=t, panel=panel, matrix=k, n_selected=len(chosen), cap=CAP[ds],
                             n_plotted=na, insufficient=na < 20, source=cell(ds, "null", t),
                             A=pair[0].uri, B=pair[1].uri, clip=ata.clipped_fraction(matrix, (-LIMIT[k], LIMIT[k])))
                tiles[t][panel, k] = matrix, stats
        np.savez_compressed(out / f"{ds}_{t}.same_pair_null.npz", **arrays)
    return tiles


def nora_gap():
    """U2 default boundary E4 against each tool's own units. Reuse tiers across tools."""
    from benchmark import gap_evaluator as gap
    sizes = sizes_for("Nora")
    gaps, bands, blacklist = [u2.ANNOTATION / name for name in u2.MM10]
    sequence = pd.concat([gap.ucsc_gap(gaps), gap.ucsc_centromeres(bands)])
    mask = schema.read_bed(blacklist)
    rows = []
    for split in ("call_rep1", "null"):
        a, b = [matrix_uri("Nora", split, side, 4000) for side in "AB"]
        tiers = gap.gap_tiers(sizes, "unified_20kb", sequence=sequence[sequence.chrom == "chr2"],
                              mappability=mask[mask.chrom == "chr2"], uri_a=a, uri_b=b)
        for tool in TOOLS:
            calls = calls_for("Nora", split, tool)
            path = cell("Nora", split, tool, "evaluable.bed")
            frame = gap.boundary_enrichment(calls[calls.called_default], tiers, sizes, "unified_20kb",
                                            schema.read_bed(path))
            denominator = frame.n_queries.replace(0, np.nan)
            frame["observed_share"] = frame.observed / denominator
            frame["expected_share"] = frame.expected / denominator
            rows.append(frame.assign(tool=tool, split=split, track="unified_20kb", operating_point="default",
                                     universe="tool_evaluable", source=cell("Nora", split, tool), units=path, A=a, B=b))
    return pd.concat(rows, ignore_index=True)


def optional(out):
    from matplotlib.backends.backend_pdf import PdfPages
    rows = []
    with PdfPages(out / "descriptive_same_pair_null.pdf") as pdf:
        for ds in FOLDS:
            tiles = descriptive_null(ds, out)
            draw_page(ds, "null", tiles, None, out, pdf)
            rows.extend(s for t in TOOLS for _, s in tiles[t].values())
    save(rows, out / "same_pair_null.tsv")
    save(nora_gap(), out / "Nora_default_E4.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--optional-null-and-gap", action="store_true", help="separate job, reads matched matrices")
    args = parser.parse_args()
    out = INDEX / "figures_v2" / ("optional" if args.optional_null_and_gap else "main")
    out.parent.mkdir(parents=True, exist_ok=True)
    scratch = Path(tempfile.mkdtemp(prefix=out.name + "_tmp_", dir=out.parent))
    os.environ["TMPDIR"] = str(scratch)
    os.environ["MPLCONFIGDIR"] = str(scratch / "mpl")
    os.environ["PYTEST_DISABLE_PLUGIN_AUTOLOAD"] = "1"
    subprocess.run([sys.executable, "-B", "-m", "pytest", "-q", "-p", "no:cacheprovider",
                    "--basetemp", str(scratch / "pytest"), "test/benchmark_harness/test_multitool_figures.py"],
                   cwd=REPO, check=True)
    out.mkdir(parents=True, exist_ok=False)
    (optional if args.optional_null_and_gap else figures)(out)
    (out / "COMPLETE").write_text("Tests and job completed.\n")
    print(out, flush=True)


if __name__ == "__main__":
    main()
