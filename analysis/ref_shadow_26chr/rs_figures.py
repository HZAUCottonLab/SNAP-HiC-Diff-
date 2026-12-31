"""Three multi-panel figures (PNG + PDF, 300 dpi, Okabe-Ito colours).  Uses the scipilot style and
layout audit when importable; falls back to plain matplotlib otherwise (recorded in the return dict)."""
import math
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

OI = dict(orange="#E69F00", sky="#56B4E9", green="#009E73", yellow="#F0E442", blue="#0072B2",
          vermillion="#D55E00", purple="#CC79A7", black="#000000", grey="#999999")
SCIPILOT = "/share/home/xhhuang24/.claude/skills/scipilot-figure-skill/scripts"


def _style():
    info = dict(style="matplotlib_default")
    try:
        sys.path.insert(0, SCIPILOT)
        from setup_style import setup_style
        setup_style(journal="nature", lang="en")
        info["style"] = "scipilot_nature_en"
    except Exception as e:  # pragma: no cover - environment dependent
        info["style_error"] = f"{type(e).__name__}: {e}"
        plt.rcParams.update({"font.size": 7, "axes.spines.top": False, "axes.spines.right": False})
    plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42})
    return info


def _audit(fig):
    try:
        from visual_qa import audit_layout
        r = audit_layout(fig)
        return str(r)[:500]
    except Exception as e:  # pragma: no cover
        return f"audit_unavailable: {type(e).__name__}"


def _f(x):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return math.nan
    return x


def ci_bars(ax, x, y, lo, hi, color="k", lw=0.6, marker=None, ms=3):
    """Draw [lo, hi] intervals as vertical segments and (optionally) point estimates separately.
    Percentile block-bootstrap CIs of nonlinear statistics need not bracket the full-sample point (pt < lo or
    pt > hi is legitimate), so errorbar's yerr = [pt - lo, hi - pt] could be negative and raise; segments
    are drawn only where lo <= hi are both finite.  Returns the number of intervals drawn."""
    x, y, lo, hi = (np.asarray(v, float) for v in (x, y, lo, hi))
    ok = np.isfinite(lo) & np.isfinite(hi) & (lo <= hi)
    if ok.any():
        ax.vlines(x[ok], lo[ok], hi[ok], colors=color, lw=lw)
    if marker is not None:
        f = np.isfinite(y)
        if f.any():
            ax.plot(x[f], y[f], marker, ms=ms, color=color, ls="none")
    return int(ok.sum())


def _save(fig, out, name):
    paths = []
    for ext in ("png", "pdf"):
        p = out / f"{name}.{ext}"
        fig.savefig(p, dpi=300)
        paths.append(p.name)
    plt.close(fig)
    return paths


def fig1(out, t1, perchrom):
    rows = [r for r in t1 if r["chrom"] != "genome"]
    ch = [r["chrom"] for r in rows]
    x = np.arange(len(ch))
    fig, ax = plt.subplots(3, 1, figsize=(7.2, 6.0), constrained_layout=True)
    for k, (key, lab, col) in enumerate((("FDRlt0p05", "FDR<0.05", OI["blue"]), ("R2gt0p30", "R2>0.30", OI["orange"]))):
        y = np.array([_f(r.get(f"{key}_shadow")) for r in rows])
        lo = np.array([_f(r.get(f"{key}_shadow_ci_lo")) for r in rows])
        hi = np.array([_f(r.get(f"{key}_shadow_ci_hi")) for r in rows])
        xx = x + (k - 0.5) * 0.36
        ax[0].bar(xx, np.nan_to_num(y), 0.34, color=col, label=lab)
        ci_bars(ax[0], xx, y, lo, hi, lw=0.6)
        for xi in xx[~np.isfinite(y)]:
            ax[0].text(xi, 0.02, "n.e.", rotation=90, fontsize=5, ha="center")
    ax[0].axhline(0, color="k", lw=0.5)
    ax[0].set_xticks(x, ch, rotation=90)
    ax[0].set_ylabel("Shadow = 1 - dR2_own/dR2_L128")
    ax[0].legend(frameon=False, ncol=2)
    ax[0].set_title("a  Per-chromosome reference shadow (Primary_29_LH_adj)", loc="left")
    for key, lab, col in (("FDRlt0p05_dR2_L", "dR2 L128", OI["blue"]), ("FDRlt0p05_dR2_own", "dR2 own", OI["vermillion"])):
        ax[1].plot(x, [_f(r.get(key)) for r in rows], "o-", ms=3, color=col, label=lab)
    ax[1].axhline(0, color="k", lw=0.5)
    ax[1].set_xticks(x, ch, rotation=90)
    ax[1].set_ylabel("Excess R2 (FDR<0.05 bins)")
    ax[1].legend(frameon=False)
    ax[1].set_title("b  Excess local-genotype R2 in both coordinates", loc="left")
    ax[2].bar(x - 0.2, [_f(r.get("ctrlA_pct_exact_of_fwd_median")) for r in rows], 0.38, color=OI["green"], label="round-trip |dbin|=0")
    ax[2].bar(x + 0.2, [100 * _f(r.get("ctrlB_pearson")) for r in rows], 0.38, color=OI["purple"], label="cworld vs native r x100")
    ax[2].set_xticks(x, ch, rotation=90)
    ax[2].set_ylabel("%")
    ax[2].legend(frameon=False, ncol=2)
    ax[2].set_title("c  Technical controls A (liftover) and B (insulation pipelines)", loc="left")
    a = _audit(fig)
    return dict(files=_save(fig, out, "fig1_26chr_shadow_atlas"), audit=a)


def fig2(out, t2):
    sc = [r for r in t2 if r.get("section") == "threshold_scan"]
    cv = [r for r in t2 if r.get("section") == "split_half_cv" and str(r.get("set", "")).startswith("all|")]
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6), constrained_layout=True)
    lab = [r["set"] for r in sc]
    x = np.arange(len(lab))
    ax[0].plot(x, [_f(r.get("dR2_L")) for r in sc], "o-", ms=3, color=OI["blue"], label="dR2 L128")
    ax[0].plot(x, [_f(r.get("dR2_own")) for r in sc], "s-", ms=3, color=OI["vermillion"], label="dR2 own")
    ax[0].set_xticks(x, lab, rotation=90, fontsize=5)
    ax[0].set_ylabel("Excess R2")
    ax[0].legend(frameon=False)
    ax[0].set_title("a  Threshold scan", loc="left")
    y = np.array([_f(r.get("shadow")) for r in sc])
    lo = np.array([_f(r.get("shadow_ci_lo")) for r in sc])
    hi = np.array([_f(r.get("shadow_ci_hi")) for r in sc])
    ci_bars(ax[1], x, y, lo, hi, color=OI["black"], lw=0.7, marker="o", ms=3)
    ax[1].axhline(0, color="k", lw=0.5)
    ax[1].set_xticks(x, lab, rotation=90, fontsize=5)
    ax[1].set_ylabel("Shadow (95% block CI)")
    ax[1].set_title("b  Shadow vs threshold", loc="left")
    for mode, mk in (("excess", "o"), ("raw", "^")):
        rr = sorted([r for r in cv if f"|{mode}|" in r["set"]], key=lambda r: -_f(r.get("q")))
        q = [100 * _f(r.get("q")) for r in rr]
        ax[2].plot(q, [_f(r.get("delta_fwd_mean")) for r in rr], mk + "-", ms=3, color=OI["blue"],
                   label=f"fwd ({mode})")
        ax[2].plot(q, [_f(r.get("delta_rev_mean")) for r in rr], mk + "--", ms=3, color=OI["orange"],
                   label=f"rev ({mode})")
    ax[2].axhline(0, color="k", lw=0.5)
    ax[2].invert_xaxis()
    ax[2].set_xlabel("Top q% selected in discovery half")
    ax[2].set_ylabel("delta (validation half)")
    ax[2].legend(frameon=False, fontsize=5)
    ax[2].set_title("c  Bidirectional split-half CV", loc="left")
    a = _audit(fig)
    return dict(files=_save(fig, out, "fig2_multithreshold_bidirectional"), audit=a)


def fig3(out, t3):
    en = [r for r in t3 if r.get("section") == "enrichment"]
    ts = [r for r in t3 if r.get("section") == "tier_shadow" and r.get("subgenome") == "All"]
    ls = [r for r in t3 if r.get("section") == "length_strata"]
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.8), constrained_layout=True)
    tiers = ["Tier1_TE_PAV", "Chimeric_PAV", "Tier2_NonTE_PAV", "Tier1_broad_te50"]
    sets = sorted({r["set"] for r in en}, key=lambda s: ["R2>0.20", "R2>0.30", "FDR<0.05", "Top5%"].index(s)
                  if s in ["R2>0.20", "R2>0.30", "FDR<0.05", "Top5%"] else 9)
    cols = [OI["vermillion"], OI["purple"], OI["sky"], OI["orange"]]
    w = 0.8 / max(1, len(tiers))
    for k, (tn, col) in enumerate(zip(tiers, cols)):
        y, lo, hi = [], [], []
        for s in sets:
            r = next((r for r in en if r["set"] == s and r["tier"] == tn), {})
            y.append(_f(r.get("OR_vs_T3")))
            lo.append(_f(r.get("OR_vs_T3_ci_lo")))
            hi.append(_f(r.get("OR_vs_T3_ci_hi")))
        y, lo, hi = map(np.array, (y, lo, hi))
        xx = np.arange(len(sets)) + (k - 1.5) * w
        ax[0].bar(xx, np.nan_to_num(y), w, color=col, label=tn)
        ci_bars(ax[0], xx, y, lo, hi, lw=0.5)
    ax[0].axhline(1, color="k", lw=0.5)
    ax[0].set_xticks(np.arange(len(sets)), sets, rotation=45)
    ax[0].set_ylabel("Odds ratio vs Tier3 (pure SNP)")
    ax[0].legend(frameon=False, fontsize=5)
    ax[0].set_title("a  Tier enrichment in screen hits", loc="left")
    order = ["Tier1_TE_PAV", "Chimeric_PAV", "Tier2_NonTE_PAV", "Tier3_Pure_SNP", "Tier1_broad_te50"]
    for k, (s, col) in enumerate(zip(["FDR<0.05", "R2>0.30"], [OI["blue"], OI["orange"]])):
        y, lo, hi = [], [], []
        for tn in order:
            r = next((r for r in ts if r["set"] == s and r["tier"] == tn), {})
            y.append(_f(r.get("shadow")))
            lo.append(_f(r.get("shadow_ci_lo")))
            hi.append(_f(r.get("shadow_ci_hi")))
        y, lo, hi = map(np.array, (y, lo, hi))
        xx = np.arange(len(order)) + (k - 0.5) * 0.38
        ax[1].bar(xx, np.nan_to_num(y), 0.36, color=col, label=s)
        ci_bars(ax[1], xx, y, lo, hi, lw=0.5)
    ax[1].axhline(0, color="k", lw=0.5)
    ax[1].set_xticks(np.arange(len(order)), [o.replace("_", "\n", 1) for o in order], fontsize=5)
    ax[1].set_ylabel("Shadow")
    ax[1].legend(frameon=False, fontsize=5)
    ax[1].set_title("b  Tier-specific shadow", loc="left")
    strata = [r for r in ls if r.get("set") == "FDR<0.05"]
    ax[2].bar(np.arange(len(strata)), [np.nan_to_num(_f(r.get("shadow"))) for r in strata], color=OI["green"])
    ax[2].set_xticks(np.arange(len(strata)), [str(r.get("tier")).replace("maxdL", "") for r in strata],
                     rotation=45, fontsize=5)
    ax[2].axhline(0, color="k", lw=0.5)
    ax[2].set_ylabel("Shadow (FDR<0.05 bins)")
    ax[2].set_title("c  Shadow by max PAV length", loc="left")
    a = _audit(fig)
    return dict(files=_save(fig, out, "fig3_te_3tier_bridge"), audit=a)


def make_all(out, t1, t2, t3, perchrom):
    info = _style()
    info["fig1"] = fig1(out, t1, perchrom)
    info["fig2"] = fig2(out, t2)
    info["fig3"] = fig3(out, t3)
    return info
