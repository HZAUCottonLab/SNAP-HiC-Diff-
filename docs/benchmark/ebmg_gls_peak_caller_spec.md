# EBMG-GLS v3 找峰器规格

- 配套契约：`docs/benchmark/benchmark_contract.yaml` 1.1.7，条目 `tools.SNAP-HiC-Diff.v3_ebmg_gls`、`tools.SNAP-HiC-Diff_1D`、`v3_confirmation`。两份文件冲突时以契约为准。
- 实现：`scripts/ebmg_gls_caller.py`（算法与零参数拟合）、`scripts/call_is_change_loci.py`（命令行）、`scripts/locus_fdr.py`（S6）。
- 状态：**候选，未确认**。默认找峰器仍是 `v2_region_percentile`。本版没有在真实数据上运行过 v3。
- 标记：**[规定]** 实现必须照做；**[合成]** 只在合成数据上验证；**[已曝光]** 来自人 chr19 试点，只作诊断。

## 1. 为什么换掉 v2

v2 在每个候选区内取第 95 百分位作为门槛，由此产生两个问题：

1. 区内变化越多，门槛越高，真峰互相压制。
2. 分数没有绝对尺度。重复之间的微小差异也总有 5% 超过门槛，所以人 chr19 的零对照报出 51 个位点，而两次检验只有 37 和 27 个 [已曝光]。

v3 改用外部重复零对照的噪声作单位，在整条染色体上打分。查询数据只提供位置（静默区中位数），不提供任何尺度。

## 2. 记号

| 记号 | 含义 |
|---|---|
| $x$ | 4 kb bin |
| $s$ | 10 个 IS 距离：32、60、92、120、152、180、212、240、272、300 kb |
| $d\in\{+1,-1\}$ | $+1$ 表示 B 中边界更强（ΔBS > 0），$-1$ 表示更弱 |
| $\Delta IS = IS_B - IS_A$ | 边界处 IS 是谷，所以变强时 ΔIS < 0 |
| $\Delta BS = BS_B - BS_A$ | 定义同契约 `direction_rule` |
| $M(x)$ | Meltron 分数在 4 kb 网格上的投影 |

两个方向始终分开计算，找峰之前不取绝对值。启动时检查 $\mathrm{corr}(\Delta BS, -\Delta IS) > 0$，不满足则写入警告。

## 3. 算法 [规定]

### 3.1 一维去基线

$$h_s=\max\!\left(2,\ \mathrm{round}\frac{s}{2\cdot 4000}\right)$$

$$D_s(x) = -\Delta IS_s(x) - \tfrac12\Big[\overline{-\Delta IS_s}(x-2h_s\,..\,x-h_s-1) + \overline{-\Delta IS_s}(x+h_s+1\,..\,x+2h_s)\Big]$$

每侧至少 80% 的 bin 有值，否则 $D_s(x)$ 缺失；染色体外的 bin 按缺失计。窗口内为常数的平移得到 $D_s=0$，因此宽平移（`broad_shift`）内部不产生峰。

### 3.2 标准化

$$Z_{BS}(x)=\frac{\Delta BS(x)-m_{BS}}{\sigma_{0,BS,l(x)}},\qquad Z_{IS,s}(x)=\frac{D_s(x)-m_s}{\sigma_{0,s,l(x)}}$$

- $m$ 是查询本条染色体静默 bin 的中位数。静默条件为 $M(x)\le Q_{0.50}^{null}(M)$；有值的静默 bin 少于 200 个时，改用全部有值的 bin。
- $l(x)$ 是 5 个等频覆盖度层之一。覆盖度为 A、B 的 $\log_2(1/w_{ICE})$ 减去各自染色体中位数后的平均。ICE 剔除的 bin 不提供证据。
- $\sigma_0$ 来自外部调参零对照，并向全局 MAD 收缩（$\nu_0=50$）：

$$\sigma_{0,l}^2=\frac{\nu_0\,\sigma_{glob}^2+n_l\,\sigma_l^2}{\nu_0+n_l},\qquad \sigma=1.4826\cdot\mathrm{MAD}$$

### 3.3 三个频带的等权合并

频带为 $B_1=\{32,60,92\}$、$B_2=\{120,152,180\}$、$B_3=\{212,240,272,300\}$ kb。$\Sigma$ 是零对照上的尺度相关矩阵。

$$Z_b^{(d)}(x)=\frac{\sum_{s\in B_b} d\,Z_{IS,s}(x)}{\sqrt{\mathbf 1^\top\Sigma_b\mathbf 1}}$$

有缺失尺度时，分子和 $\Sigma_b$ 都只取可用尺度。频带内至少两个尺度满足 $d\,Z_{IS,s}>0.5$ 才算一致（$\rho_b^{(d)}=1$）。

$$\tilde Z_{IS}^{(d)}(x)=\max_b\ \rho_b^{(d)}(x)\,\max\big(0,Z_b^{(d)}(x)\big)$$

### 3.4 与 ΔBS 合并

$$Z_{1D}^{(d)}(x)=\frac{\max(0,d\,Z_{BS}(x))+\tilde Z_{IS}^{(d)}(x)}{\sqrt{2(1+r_0)}}$$

$r_0$ 是零对照上 $Z_{BS}$ 与带符号的 $\tilde Z_{IS}^{(+)}-\tilde Z_{IS}^{(-)}$ 的相关系数，截断到 $[-0.95,\,0.99]$。

缺口权重 $w_{gap}(x)=\mathrm{clip}\big((v(x)-0.5)/0.3,\,0,\,1\big)$，其中 $v(x)$ 是 A、B 左右两侧 20×10 窗口有值比例的最小值。

### 3.5 平滑和找峰

$$S_{1D}^{(d)}=K_5*\big(w_{gap}\cdot Z_{1D}^{(d)}\big),\qquad K_5=[0.06136,\,0.24477,\,0.38774,\,0.24477,\,0.06136]$$

$K_5$ 是 σ = 1 bin 的高斯在各 bin 内的积分，归一化为 1。然后在 $S_{1D}^{(d)}$ 上运行 `find_peaks(height=1.5, distance=5, prominence=1.0)`。

峰顶用 $(x^*-1,x^*,x^*+1)$ 的抛物线顶点细化，偏移不超过半个 bin，写入 `summit_subbin_bp`。

### 3.6 二维门控只作用于已找到的峰

$$\psi(M)=\psi_{min}+\frac{1-\psi_{min}}{1+\exp\!\big(-(M-M_0)/\tau_M\big)},\qquad \psi_{min}=0.20$$

$$\text{locus\_score}=\psi\big(M(x^*)\big)\cdot S_{1D}^{(d)}(x^*)$$

- $M(x)$ 取覆盖 $x$ 的所有窗口中最大的 `meltron_best_score`；没有覆盖或全为 NA 时取 0。
- $M_0=Q_{0.99}^{null}(M)$，$\tau_M=\max\big(0.5,\ (Q_{0.995}^{null}-Q_{0.95}^{null})/2.2\big)$。
- $\psi$ 不为 0，因此每个峰的分数都大于 0，满足 S6 的要求。

### 3.7 边界状态和分级

- 边界状态仍由 `boundary_strength_state.py` 按 τ = 0.1 判定，`broad_shift` 没有方向也没有分数，单独列出，不替换任何峰。
- 找峰方向与 ΔBS 符号不一致，或方向不可判定的峰，进入初步表，不进主表。
- 候选区之外的峰记 `region_id = 0`，因为 v3 在全染色体上找峰。

## 4. 锁定常量

| 常量 | 值 | 代码名 |
|---|---|---|
| 覆盖度层数、收缩强度 | 5、50 | `N_STRATA`、`NU_0` |
| 静默 bin 下限 | 200 | `MIN_SILENT_BINS` |
| 去基线每侧有值比例 | 0.80 | `MIN_DETREND_FINITE` |
| 频带一致性 | Z > 0.5，至少 2 个尺度 | `BAND_Z`、`MIN_BAND_SCALES` |
| 缺口权重 | 从 0.5 起，跨度 0.3 | `GAP_ZERO`、`GAP_RAMP` |
| 峰高、间距、突出度 | 1.5、5 bin、1.0 | `PEAK_HEIGHT`、`PEAK_DISTANCE`、`PEAK_PROMINENCE` |
| 门控下限 | 0.20 | `PSI_MIN` |
| $M_0$ 兜底值及触发条件 | 5.0，$Q_{0.99}^{null}(M)<1.0$ | `M0_FALLBACK`、`MIN_NULL_Q99` |
| $\tau_M$ 下限 | 0.5 | `MIN_TAU_M` |

所有物种用同一组常量。登记测试会比对契约中的数值和代码。

## 5. 六项前置修正

| 编号 | 原方案的问题 | 现在的做法 |
|---|---|---|
| 1 | 先乘 ψ 再找峰，等于把门槛放大 5 倍；chr19 零对照峰数变为 0，S6 无法校准 [已曝光] | 先找峰，后乘 ψ |
| 2 | 反演 $\Sigma_b+0.05I$ 在 152、240、272 kb 上得到负权重 −0.272、−0.169、−0.076 [已曝光] | 等权求和，除以零对照标准差，不求逆 |
| 3 | 投影前的 ±4 kb 晕圈（γ = 0.85）与 S6 折 2 的 ±1 bin 扩张叠加 | 删除晕圈，精确落入 20 kb bin |
| 4 | 用查询自身重复估参会泄漏；$Q_{0.50}^{null}(M)=0$ 时严格小于号选不到 bin | 只用外部调参对；改用 `<=`；$Q_{0.99}^{null}(M)<1$ 时 $M_0=5.0$ |
| 5 | S6 只认 `delta_bs`，同一 bin 内两个方向互相覆盖 | 增加 `--score-column`、按方向去重和 `dense-ebmg` |
| 6 | 只凭已曝光的 chr19 无法判断 ψ 是否有益 | 强制 ψ ≡ 1 消融，并登记未曝光确认 |

## 6. 零参数文件 [规定]

```bash
python scripts/ebmg_gls_caller.py fit-null --manifest <表> --null-pairs config/confirmatory_null_pairs.tsv \
    --sample-units config/benchmark_sample_units.tsv --chrom-sizes <文件> --out null_params.json
```

- 只接受 `role = tuning` 的重复对。查询自身的重复和 S6 的 `calibration` 对都不能用，违反时报 `ERROR[CALIBRATION_LEAK]` 或 `ERROR[TUNING_LEAK]`。
- JSON 记录代码哈希、常量、样本编号、`exclusion_units` 和警告。代码、常量或格式版本不同时拒绝读取，需要重新拟合。
- 没有外部 Meltron 零对照时 ψ ≡ 1，结果只作探索，并写入警告。
- ICE 剔除的 bin 没有 IS 值。拟合、打分和峰顶的 `bs_a`、`bs_b` 都先把这些 bin 设为缺失，IS 表中残留的数值不会影响邻近 bin。剔除区间写入运行记录的 `masked_bp`。
- 没有任何外部重复对时，$\sigma_0$、$\Sigma$、$r_0$ 都无从估计，**v3 不能运行，包括 ψ ≡ 1 的消融**。

## 7. 与 S6 衔接 [规定]

1. `--out-20kb` 按 (染色体, 20 kb bin, 方向) 保留最高分，`--out-evaluable-20kb` 给出可评估单元。
2. 每个零对照对用 `locus_fdr.py dense-ebmg` 生成密集轨道，使 ρ 描述真正进入检验的分数。
3. `calibrate`、`single`、`two-fold` 都加 `--score-column locus_score`。校准与查询所用的列不同会报错。
4. 校准与查询必须使用同一份零参数和同一个 `--gate-mode`。`locus_fdr.py` 从每张表旁的 `.ebmg.json` 读取两者，写入校准 JSON，不一致时报 `ERROR[CALLER_MISMATCH]`。没有记录的表须用 `--null-params-json` 和 `--gate-mode` 声明，声明不能与记录冲突。重复之间的位置容差只由折 2 的 ±1 bin 扩张提供。

不加 `--score-column` 时，S6 的行为与之前完全相同：每个 bin 只留 $|\Delta BS|$ 最大的一条。按方向去重只在给出分数列时生效，因为 Home 的现有测试要求默认路径每个 bin 只留一条。

### 7.1 Snakemake 配置

```yaml
is_change:
  caller_mode: v3_ebmg_gls
  ebmg_gls:
    null_params_json: /绝对路径/null_params.json   # 相对路径以 config/ 为基准
    gate_mode: ebmg                                # 或 1d_only
    write_20kb: true                               # 可选，输出 S6 所需的 20 kb 表
  allow_terminal_end_mismatch: false               # 可选，v2、v3 通用
```

不写 `caller_mode` 时使用 v2，规则的命令和参数与之前相同。

## 8. 基准中的两条轨道 [规定]

| 工具名 | 分数 | 用途 |
|---|---|---|
| `SNAP-HiC-Diff` | `locus_score` | 主轨道 |
| `SNAP-HiC-Diff_1D` | `z_1d`，即 ψ ≡ 1 | 强制消融，不进入 Holm 家族和 min_N |

- 两条轨道来自同一张位点表。找峰先于门控，所以位点相同，只有排序不同。投影到 20 kb 后，同一 bin 内若有多个峰，两条轨道留下的峰可能不同。
- `delta_bs` 保留在统一表中，供 $|\Delta BS|$ 敏感性排序使用。`drop_lowest_delta_is_percent` 必须为 0。
- 适配器要求位点表旁有运行记录 `*.ebmg.json`，并核对：记录中的哈希与该表一致；零参数与查询样本已核对过（调用时给出 `--samples`）；主轨道的 `gate_mode` 为 `ebmg`。
- 适配器还核对 `locus_score = psi_m × z_1d`，并用 IS 表重算 `bs_a`、`bs_b`。
- v2 位点表没有一维分数，此时 `SNAP-HiC-Diff_1D` 记为报错，不记为零检出。

## 9. 合成数据验证 [合成]

| 检验 | 要求 | 结果 |
|---|---|---|
| 零对照的 ΔIS、ΔBS 缩小到 0.01 倍 | 0 个峰 | 3 对 × 2 种门控，共 6 次，全部为 0 |
| K = 10 与 K = 200 个边界，比较前 10 个的分数 | 漂移 < 2%，召回不降 | 最大漂移 1.42%；前 10 个召回 100% → 100%，200 个全部找到 |

第二项使用尖锐边界，间隔 85 bin。这个结论有适用范围，见下节。

## 10. 已知限制

1. **密集、同向的宽弱边界会使分数偏高。** 200 个边界全部朝一个方向变化、且 Meltron 只标记峰芯时，间隔 85 bin 的最大漂移为 +8.75%。前 10 个召回仍为 100%，200 个的召回为 97%。

   原因是未被标记的边界侧翼仍留在静默区，使静默中位数偏移（ΔBS 约 −0.008，去基线 IS 约 −0.014）。分数随之升高，不是互相压制。把静默中位数固定为 K = 10 时的值，漂移即为 0。

   | 间隔 | 方向 | 漂移范围 | 固定中位数后的漂移（只剩去基线窗口重叠） |
   |---|---|---|---|
   | 85 bin | 全部同向 | +4.5% 至 +8.75% | 0 |
   | 85 bin | 正反交替 | −0.20% 至 +0.17% | 0 |
   | 40 bin | 全部同向 | +2.7% 至 +6.6% | −1.6% 至 0 |
   | 40 bin | 正反交替 | −0.57% 至 +3.5% | −0.06% 至 +3.2% |

   双向变化时漂移低于 0.5%，但只限间隔 85 bin。间隔 40 bin 时，相邻的反向边界落入去基线窗口，会抬高分数。
2. **宽平移的陡峭边缘会被当成峰。** 平移内部归零，但两端在 $2h_s$ 以内（最远 76 bin）仍有响应。
3. **候选区外的峰不能用旧图和置换检验。** `plot_is_change_loci.py` 和 `is_boundary_permutation.py` 会拒绝 `region_id = 0`。因此 v3 流程不生成 `figures/manifest.tsv`；同时开启 v3 和置换检验时，Snakemake 直接报错。

## 11. chr19 曝光说明 [已曝光]

下表来自前置审计的只读原型，不是本次提交的实现，也不能作为 v3 有效的证据。两个数对应 rep1 / rep2。

| 方案 | 零对照检出 | 检验检出 | FPR 0.001 检出 | AUPRC | 留出 ATA |
|---|---|---|---|---|---|
| v2 | 51 | 37 / 27 | 31 / 11 | 0.663 / 0.626 | 0.326 / 0.393 |
| v3，ψ_min = 0.20 | 91 | 201 / 180 | 88 / 88 | 0.729 / 0.719 | 0.370 / 0.267 |
| v3，ψ ≡ 1 | 91 | 201 / 180 | 48 / 30 | 0.747 / 0.719 | 0.385 / 0.349 |
| `cooltools_delta_BS` | 532 | 686 / 649 | 129 / 58 | 0.774 / 0.754 | 0.304 / 0.335 |

其中有三点对 v3 不利：AUPRC 仍低于 `cooltools_delta_BS`；门控增加了 FPR 0.001 下的检出，却降低了留出 ATA；v3 的 rep2 留出 ATA 低于 v2。

## 12. 确认方案 [规定]

本方案由负责人在 v3 首次运行于这些数据之前批准。读到关口 A 或 B 的任何 v3 结果后，关口、阈值和判定规则都不得更改。

### 12.1 关口 A：棉花，$D^*$ = 300M，全基因组

独立物种。6 个 `tuning` 对拟合零参数，24 个 `calibration` 对做 S6 留一检查，查询为 H1398 vs L134 的双折留出。A1、A2 都满足才通过。

| 检查 | 条件 |
|---|---|
| A1 | `calibrate --score-column locus_score` 不是 provisional：留一检查为 `pass`，且 `floor_q <= 0.05` |
| A2 | 固定 top_200，双折留出边界 ATA 的 `E_minus_background` 95% CI 下界 > 0 |

曝光说明：v1.1.1 之前看过 H1398_vs_L134 的 KNN 通过数，没有看过 v3 结果。

### 12.2 关口 B：人 HCT116 RAD21，21 条常染色体

使用 chr1–18 和 chr20–22，严格排除 chr19，深度 $D^*_{human}$ = 300M 顺式接触。零参数来自 3 个非 HCT116 细胞系：`GM12878_bio3/5`、`IMR90_bio1/2`、`HFFc6_bio1/2`。

证据类型标为 `within_experiment_held_out_chromosomes`。它**不是独立实验**：同一批重复的 chr19 影响过 v3 的设计，合并矩阵的全基因组方向结果也已看过。B1、B2、B3 都满足才通过。

| 检查 | 条件 |
|---|---|
| B1 | `call_rep1` 和 `call_rep2` 的默认 20 kb 峰数都大于 `HCT116_UT_bio1_vs_bio2` 零对照 |
| B2 | E2（τ = 0.1）减背景的 95% CI > 0，并报告完整 A5 网格；且两折各自满足 `A1_auprc` ≥ v2 + 0.03 |
| B3 | 固定 top_200，双折平均留出边界 ATA 的 `E_minus_background` 95% CI > 0 |

### 12.3 规则一：是否用 v3 替换 v2

关口 A、B 都通过，并且在关口 B 上同时满足：

1. **逐折判定**：`call_rep1` 和 `call_rep2` 各自满足 `equal_fpr_0.001` 检出数比 v2 增加 ≥ 50%，且 `A1_auprc` ≥ v2 + 0.03。任一折不达标即不通过。
2. 在 K = min(n_v2, n_v3)（上限 200）处，双折平均的配对留出 E3 的 `E_minus_background(v3 − v2)` 95% CI 下界 ≥ −0.05（非劣效）。

否则默认仍为 v2，v3 报告为未确认。

### 12.4 规则二：是否保留 ψ

只在规则一成立后使用。关口 A 的 S6 留一检查须仍为 `pass`，并满足下列之一：

1. 固定 top_200，双折平均配对 E3 的 `E_minus_background(ebmg − 1d)` 在关口 B 的 95% CI > 0，在关口 A 的下界 ≥ −0.05。
2. 在关口 B 同时满足：
   - **双折平均**：`equal_fpr_0.001` 下 `ebmg` 的检出数比 `1d_only` 多 ≥ 20%，且 `A1_auprc(ebmg − 1d)` ≥ −0.01；
   - **单折不退步**：每一折的检出数增幅 ≥ 0%，且 `A1_auprc(ebmg − 1d)` ≥ −0.02；
   - top_200 处双折平均配对 E3 差值的 CI 下界 ≥ −0.05。

否则默认采用 `gate_mode = "1d_only"`（ψ ≡ 1）。

E3 的所有判定（A2、B3、`matched_K`、`top_200`）都用双折平均。95% CI 对两折（配对时也对两个方法）联合重抽染色体区块，迭代 1,000 次。

### 12.5 外部重复：小鼠 dRAD21 Micro-C

投稿前补做，不阻塞 v3 的确认。GSE178982 只有合并矩阵，需要先重建重复矩阵，再用 dCTCF、dWAPL、dYY1 的重复对拟合零参数。不得借用其他物种或协议的零参数。

### 12.6 运行前还缺什么

- 棉花：背景池在 $D^*$ 重建，再补跑 32 对的 IS 和 Meltron。
- 人：所有对抽稀到 300M，再计算背景、IS 和 Meltron。零对照表已登记：`config/human_tuning_null_pairs.tsv`（1.1.7）。
