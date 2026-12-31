"""REPORT_zh.md for the formal run (numbers only from the computed tables)."""
import math


def _n(x, nd=3):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return "NA"
    if not math.isfinite(x):
        return "NA"
    return f"{x:.{nd}f}"


def _ci(r, k):
    return f"[{_n(r.get(k + '_lo'))}, {_n(r.get(k + '_hi'))}]"


def write_report(out, summary, t1, t2, t3, t4, fig_info):
    g = next(r for r in t1 if r["chrom"] == "genome")
    L = ["# 26 条染色体双坐标参考影子与 3 层 TE 桥接：正式运行报告", ""]
    L += ["## 1 规模与质控", ""]
    sc = summary["screen"]
    L.append(f"- L128 20 kb bin 共 {summary['n_bins_genome']} 个；Layer 0 清洁 {summary['n_layer0_clean']} 个"
             f"（端部 {g['n_end_mask']}，比对率 <80% {g['n_lowmap']}，断点 ±5 bin {g['n_breakpoint']}）。")
    L.append(f"- 断点来源计数：{summary['breakpoint_sources']}。")
    for k, v in sc.items():
        L.append(f"- 筛选 {k}：宇宙 {v['universe']} bin，FDR<0.05 {v['fdr05']}，R²>0.30 {v['r2gt030']}，"
                 f"SVD 回退 {v['n_fallback']} 窗，q 单调 {v['q_monotone']}。")
    L.append(f"- 对照 A（L128→own→L128 往返；分母为正向可映射 bin，反向失败计为不一致）：|Δbin|=0 中位 "
             f"{_n(g['ctrlA_pct_exact_of_fwd_median'], 2)}%，≤1 中位 {_n(g['ctrlA_pct_le1_of_fwd_median'], 2)}%，"
             f"最低 {_n(g['ctrlA_pct_exact_of_fwd_min'], 2)}%；辅助（分母为双向均可映射）|Δbin|=0 中位 "
             f"{_n(g['ctrlA_pct_exact_of_both_median'], 2)}%（正向 {g['ctrlA_n_fwd_mapped']}，双向 {g['ctrlA_n_both_mapped']}）。")
    rb = [r for r in t1 if r["chrom"] != "genome"]
    pr = [float(r["ctrlB_pearson"]) for r in rb if r.get("ctrlB_pearson") is not None and math.isfinite(float(r["ctrlB_pearson"]))]
    if pr:
        L.append(f"- 对照 B（L128 cworld 120 kb vs Features 原生 100 kb）：Pearson 中位 {_n(sorted(pr)[len(pr) // 2])}，"
                 f"范围 {_n(min(pr))}–{_n(max(pr))}。")
    L += ["", "## 2 主结果（Primary_29_LH_adj，252 L 筛选）", ""]
    for r in t2:
        if r.get("section") == "threshold_scan" and r.get("set") in ("FDR<0.05", "R2>0.30", "Top5%", "R2>0.20"):
            L.append(f"- {r['set']}：n={r.get('n_bins')}，ΔR²_L={_n(r.get('dR2_L'), 4)} {_ci(r, 'dR2_L_ci')}，"
                     f"ΔR²_own={_n(r.get('dR2_own'), 4)} {_ci(r, 'dR2_own_ci')}，影子={_n(r.get('shadow'))} "
                     f"{_ci(r, 'shadow_ci')}（点估计 {r.get('status')}，CI {r.get('ci_status')}），P_boot={_n(r.get('p_boot_two_sided'), 4)}，"
                     f"P_flip={_n(r.get('p_flip_two_sided'), 4)}。")
    L += ["", "## 3 亚基因组与分半交叉验证", ""]
    for r in t2:
        if r.get("section") == "At_vs_Dt_test":
            L.append(f"- {r['set']}：At 中位影子 {_n(r.get('median_At'))}（{r.get('n_At')} 条），Dt {_n(r.get('median_Dt'))}"
                     f"（{r.get('n_Dt')} 条），MWU P={_n(r.get('mwu_p'), 4)}，同源配对 Wilcoxon P={_n(r.get('wilcoxon_p'), 4)}。")
    for r in t2:
        if r.get("section") == "split_half_cv" and str(r.get("set", "")).startswith("all|excess"):
            L.append(f"- CV {r['set']}：δ_fwd={_n(r.get('delta_fwd_mean'))}，δ_rev={_n(r.get('delta_rev_mean'))}，"
                     f"Δδ_asym={_n(r.get('asym_mean'))}（分割 2.5–97.5%：{_n(r.get('asym_p2.5'))}–{_n(r.get('asym_p97.5'))}；"
                     f"块自助 CI [{_n(r.get('asym_ci_boot_lo'))}, {_n(r.get('asym_ci_boot_hi'))}]，{r.get('ci_status')}），"
                     f"Δδ>0 比例 {_n(r.get('frac_asym_gt0'))}。")
    for r in t2:
        if r.get("section") == "grid_native_cv" and "|excess|" in str(r.get("set", "")):
            L.append(f"- 原生网格反向检验 {r['set']}（bin 起源于 {r.get('grid')} 自身 20 kb 网格，经其反向 CIGAR 映射到 L128）："
                     f"δ_fwd={_n(r.get('delta_fwd_mean'))}，δ_rev={_n(r.get('delta_rev_mean'))}，Δδ_asym={_n(r.get('asym_mean'))}"
                     f"（块自助 CI [{_n(r.get('asym_ci_boot_lo'))}, {_n(r.get('asym_ci_boot_hi'))}]），Δδ>0 比例 "
                     f"{_n(r.get('frac_asym_gt0'))}。")
    L.append(f"- 原生网格样本量：{summary.get('cv', {}).get('native_grid')}。")
    L.append("- 分半 CV 的置换零模型用分层内置换下 R² 期望的精确闭式解（即 N_perm→∞ 的极限），向量化计算，"
             "没有蒙特卡洛噪声；选择与验证只用两半、两坐标都有效的 bin；选中 bin <10 或验证 ΔR² ≤0.005 记为 "
             "unestimable_low_signal，点估计与块自助重抽样用同一规则（每个重抽样内按块重数计的选中 bin <10 或 ΔR² ≤0.005 "
             "记 NaN；有限重抽样 <20% 时不给 CI，ci_status=unestimable_ci_low_signal，但点估计 status 与数值保留，"
             "亚基因组检验只按点估计 status 筛选）。原生网格 bin 必须落在主网格 CV 集合 Ucv 内。主网格 L128 用 "
             f"{summary.get('cv', {}).get('n_splits')} 次分半，两个原生网格各用 "
             f"{summary.get('cv', {}).get('n_splits_native_grid')} 次。")
    L += ["", "## 4 TE 三层桥接（W ±100 kb，ΔL≥200）", ""]
    L.append(f"- 事件：{ {k: v for k, v in summary['events'].items() if not isinstance(v, dict)} }。")
    L.append("- 分层掩码直接用全部事件的原始并集（clusters.tsv + 29 份 PAF 中全部 ≥50 bp InDel + PAV VCF ≥50 bp），"
             "不做跨来源去重；事件计数与 sum_ΔL 用同位点合并表（te 与 ΔL 取成员最大值）。2×2 表任一边际为 0 时 OR、CI、P "
             "记 NaN，状态 unestimable_zero_margin。每个 bin 恰属四类之一：Tier1（±W 内 ΔL≥ΔL_min 且 te≥0.80）、"
             "Tier3（±100 kb 内无 ≥50 bp 事件）、Tier2（±W 内有 te<0.10 且 ΔL≥ΔL_min 的事件，且无 te≥0.10 或 te 未知的 "
             "≥50 bp 事件）、Bucket4（其余：嵌合、短于 ΔL_min 的 SV、te 未知等）；Bucket4 只计数（tier_audit），"
             "不进入 Tier 1/2/3 的 OR 与影子比较。")
    for r in t3:
        if r.get("section") == "enrichment" and r.get("set") == "FDR<0.05":
            L.append(f"- 富集 FDR<0.05 {r['tier']}：集合内 {r.get('n_in')}/{r.get('n_set')}，OR vs T3={_n(r.get('OR_vs_T3'))} "
                     f"{_ci(r, 'OR_vs_T3_ci')}，P={_n(r.get('p_vs_T3'), 4)}（{r.get('status_vs_T3')}）；"
                     f"OR vs 背景={_n(r.get('OR_vs_background'))}（{r.get('status_vs_background')}）。")
    for r in t3:
        if r.get("section") == "tier_shadow" and r.get("subgenome") == "All" and r.get("set") in ("FDR<0.05", "R2>0.30"):
            L.append(f"- 分层影子 {r['set']} {r['tier']}：n={r.get('n_bins')}，影子={_n(r.get('shadow'))} {_ci(r, 'shadow_ci')}"
                     f"（点估计 {r.get('status')}，CI {r.get('ci_status')}）。")
    for r in t3:
        if r.get("section") == "ols_cluster_robust" and r.get("set") == "R2>0.20" and r.get("model") == "M1":
            L.append(f"- OLS（R²>0.20，1 Mb 聚类稳健）{r.get('term')}：β={_n(r.get('beta'), 4)}，SE={_n(r.get('se'), 4)}，"
                     f"P={_n(r.get('p'), 4)}。")
    L += ["", "## 5 敏感性与 A01 桥", ""]
    br = summary.get("bridge") or {}
    for tag in ("266L", "252L_drop14L"):
        r = br.get(tag, {})
        L.append(f"- A01 桥 {tag}：n={r.get('n_bins')}，衰减={_n(r.get('attenuation'), 6)}。")
    L.append(f"- 266L 复现旧值（n=426，0.816293）：{br.get('reproduced_266L')}；252L 软检查：{br.get('soft_check_252L')}；"
             f"is301 交叉检查最大差 {br.get('is301_crosscheck_max_abs_diff')}。")
    for r in t4:
        if r.get("section") == "cohort_x_screen" and r.get("set") == "FDR<0.05":
            L.append(f"- {r['cohort']} × {r['screen']}：n={r.get('n_bins')}，影子={_n(r.get('shadow'))} {_ci(r, 'shadow_ci')}"
                     f"（点估计 {r.get('status')}，CI {r.get('ci_status')}）。")
    L += ["", "## 6 文件", "",
          "- table1_26chr_summary.tsv / table2_multithreshold_bidirectional.tsv / table3_te_3tier_decomposition.tsv / "
          "table4_sensitivity_matrix.tsv", "- fig1_26chr_shadow_atlas / fig2_multithreshold_bidirectional / "
          "fig3_te_3tier_bridge（png+pdf，300 dpi）", f"- 作图：{ {k: v for k, v in fig_info.items() if k in ('style', 'error')} }",
          "- 辅助：controlA_roundtrip_29x26.tsv、controlB_cworld_vs_native_L128.tsv、perchrom_shadow.tsv、"
          "cv_split_evaluations.tsv、run_summary.json、per_bin_primary.npz", ""]
    (out / "REPORT_zh.md").write_text("\n".join(L), encoding="utf-8")
