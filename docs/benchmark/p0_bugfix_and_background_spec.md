# P0 修复与背景池规格

- 版本：1.5.0。1.1.0 关闭 Gate 0 审计的 B1–B8（第 11 节）；1.1.1 加入 Meltron 修复、KNN 初筛、顺式深度口径和外部样本登记（第 12 节）。1.1.2 锁定试点前的五项修订（第 13 节）。1.1.3 锁定试点启动设置（第 14 节）。1.1.4 合入 S5 扩展、S6、S7，并绕开两个上游缺陷（第 15 节）。1.1.5 登记找峰器 v3 及其消融（第 16 节）。1.1.6 锁定 v3 的确认方案并修复四个缺陷（第 17 节）。1.1.7 锁定双折合并方式（第 18 节）。1.2.0 登记找峰器 v3.1 及其验证方案（第 19 节）。1.2.1 修订样本对 QC 和门 U2（第 20 节）。1.2.2 修订 A1_auprc 的同分规则并修复四处代码偏差（第 21 节）。1.2.3 规定门 U1 的 ICE 分档、`global_null` 的行数检查和两项预检（第 22 节）。1.2.4 为深度匹配的运行放开背景缺失行上限，并规定门 U1 只补跑最后两步（第 23 节）。1.3.0 登记找峰器 v3.2、双侧掩膜和精确 R5（第 24 节）。1.4.0 修订 v3.2 的噪声倍率，并增加有效像素校正（第 25 节）。1.5.0 修复 1.4.0 实现的审计缺陷，并复用 M1–M3（第 26 节）。前文与后面的章节不一致时，以后面的章节为准。
- 基准提交：`a09cc62`；行号均以此为准。
- 配套契约：`docs/benchmark/benchmark_contract.yaml`。两份文件冲突时以契约为准，并上报天枢。
- 分工：Codex 按 TDD 实现（先提交失败测试），Antigravity 用自己的脚本审计。
- 标记：**[实测]** 本次在真实数据或模拟上算过；**[规定]** 实现必须照做；**[待定]** 只能在 Gate 2 用零对照数据定一次，目前只有 δ。

## 0. 先看结论

1. **RAD21 方向异常的根因是语义错误。** `call_is_change_loci.py:35` 把 ΔIS 的正负号直接当成边界强弱。在 TAD 内部，IS 下降只是信号变平，却被记成"边界增强"。A/B 没有颠倒，IS 符号也没有反。
2. 改用边界强度差 ΔBS 后，HCT116 边界位点中减弱或丢失的比例从 48.9%（旧规则，2,807 个有 summit 的位点）变为 82.0%（1,307/1,594）。两个数都不含 `broad_shift`。这条规则是看过数据后提出的，只能算诊断结果，须用未曝光数据确认（第 5.5 节）。
3. 5 项修复会让**现有全部窗口结果和背景池失效**，两边必须用同一版代码重算。
4. 任务书有几处前提与实测不符，见第 8 节，其中两处影响执行：chr19 上不可能取 Top-100；目前下载的果蝇重复不能用作零重叠背景。

### 实施顺序

| 步 | 内容 | 依赖 |
|---|---|---|
| 1 | Bug 3 窗口边界 | 无 |
| 2 | Bug 2 缺失像素、z 值、平滑 | 1 |
| 3 | Bug 3 二维 SSIM 与联合掩膜 | 2 |
| 4 | Bug 4 TW | 无 |
| 5 | Bug 1 NaN 与 FDR；TW 分数 | 4 |
| 6 | RAD21 方向规则 | 无 |
| 7 | 背景剔除参数、校准检查 | 5 |
| 8 | 基准运行模式（关闭 3DNetMod） | 6 |
| 9 | 背景池改用主仓库脚本并重算 | 1–5、7 |

每步一次提交。测试放入 `test/benchmark_p0/`，每个文件单独可跑，合成数据，单文件不超过 1 分钟。

---

## 1. Bug 1：NaN 得到最小 p 值

**位置**：`scripts/compute_knn_empirical_pvalue.py:92`、`:141-147`、`:170-173`；`scripts/prepare_meltron_intervals.py:45-75`、`:150`。

**错误**：`:144` 的 `np.sum(bg_vals >= NaN)` 恒为 0，`:145` 得到 `1/(k+1)`，即最显著。`:92` 的 `np.maximum(NaN, 1e-30)` 仍是 NaN，会一路传到这里。`benjamini_hochberg` 把 NaN 计入 n，反向累积最小值又把 NaN 传给所有检验。

**[规定] 定义**

对指标 m、查询窗口 i，邻域 N_k(i)：

```
q_i 非有限，或 (EC, IB, SP) 任一非有限  →  p_i = NaN
否则  p_i = (1 + #{ j ∈ N_k(i) : b_j ≥ q_i }) / (1 + k)
```

- **查询行全部非有限时，不调用 `BallTree.query`**：在 `:170-194` 分块之前判断有限行数，为 0 则直接写出全 NaN 的结果表并正常退出（退出码 0）。
- 协变量非有限的行不进入 `BallTree.query`；该行 `knn_valid_k = 0`，全部 p、距离和背景中位数为 NaN。行不能删，顺序不变。
- 背景仍按完整行 `dropna`，日志写出剔除行数和比例；比例超过 20% 时报错退出。分母和分子**只数背景表的行**，查询行的 NaN 永远不计入（另见第 4.3 节）。
- 指标和协变量中的 `±inf` 先转 NaN；p 值中的 `±inf` 按下文报错。

**[规定] BH**：令 F 为有限 p 的集合，m = |F|。只在 F 内排序：

```
q_(r) = min_{s ≥ r} ( p_(s) · m / s )，上限 1；F 之外 q = NaN；m = 0 时全 NaN
```

范围检查只看有限值，`±inf` 单独拒绝，NaN 合法：

```python
if np.isinf(p).any():
    raise ValueError("p-values contain inf")
finite = np.isfinite(p)
if ((p[finite] < 0) | (p[finite] > 1)).any():
    raise ValueError("p-values outside [0, 1]")
```

1.1.1 起，q 只写入 `*_window_BH_descriptive` 列，不参与过滤；初筛规则见第 12.2 节。

**TW 分数一并修改**：`tw_pvalue` 在 w125 有 22.7% 的窗口等于 0 **[实测]**，`-log10(max(p, 1e-30))` 全部封顶为 30，失去排序能力。改为：

- `config/config.yaml` 的 `derive_scores.tw_score: "tw_statistic"`。
- `derive_scores()` 增加一个分支：公式恰为已有列名时直接复制。未识别的公式抛错；目前会静默跳过。
- `bg_cols`（`:252`）加入 `tw_statistic`；背景表已有此列。
- `validate_knn_background.py:14` 的 `NUMERIC_COLUMNS` 同步加入 `tw_statistic`，见第 6.2 节。

**测试** `test_nan_pvalues.py`

| 测试 | 期望 |
|---|---|
| 背景 `[1,2,3]`，k=3，q=NaN | p=NaN，不是 0.25 |
| 同上，q=3；q=4 | 0.5；0.25 |
| EC=NaN 的一行混在正常行中 | 该行全 NaN，不抛错，其余行与单独计算一致 |
| 5 个指标中 1 个 NaN | 只有该指标为 NaN |
| BH `[0.01, NaN, 0.04, 0.03]` | `[0.03, NaN, 0.04, 0.04]` |
| BH 全 NaN；空输入 | 全 NaN；空数组 |
| BH 含 `+inf`、`-inf`、−0.1 或 1.1 | 均抛 `ValueError` |
| 查询行的协变量全部非有限 | `BallTree.query` 调用 0 次（mock 计数），行数不变，全 NaN，退出码 0 |
| BH 无 NaN 的随机输入 | 与旧实现误差 < 1e-12 |
| 全指标 NaN 的窗口 | 不通过 `screen_mask`，也不进入 `select_final_windows` |

---

## 2. Bug 2：缺失像素被当成 ln(O/E)=0

**位置**：`scripts/sliding_window.py:212-218`、`:40-53`、`:58-114`、`:136-186`、`:279-289`；`scripts/plot_locus_heatmap.py:269-305`、`:308-331`、`:334-344`。

**错误**：`compute_oe_matrix.py:36-53` 只存 O/E>0 的像素，`toarray()` 把其余填成 0，也就是"恰好等于期望"。

**规模 [实测]**，A、B 都有覆盖的 bin 对中缺失像素的比例：

| 样本 | 8–100 kb | 100–200 kb | 200–400 kb | 400–500 kb |
|---|---|---|---|---|
| HCT116 UT chr21 | 0.1% | 1.1% | 6.1% | 13.1% |
| HCT116 IAA chr21 | 0.3% | 3.8% | 15.5% | 26.0% |
| H1398 rep1 chrA01 | 6.4% | 21.2% | 37.5% | 48.8% |

**只改 `:213` 不够，而且有害**：`_fill_gaps_2d_nearest` 的 `nan_mask`（`:92`）把所有非 gap 的 NaN 都列为插值目标。改成 NaN 后，它们会被最近邻值填满，双重循环也会非常慢。第 2.1–2.4 节必须同时改。

### 2.1 稠密化 [规定]

```python
coo = sparse_oe.tocoo(); coo.sum_duplicates()
ln_oe = np.full(coo.shape, np.nan, dtype=np.float32)
ln_oe[coo.row, coo.col] = coo.data
```

- 以"是否存储"判断存在；显式存储的 0 是有效值。
- **上游不得丢掉显式 0**。`compute_oe_matrix.py:36-53` 用 `csr_matrix((data,(rows,cols)))` 构造，会保留显式 0；`compute_oe_matrix_batch.py:52-58` 只以子进程调用前者。`scripts/` 目前没有任何 `eliminate_zeros` **[实测，grep 0 处]**。实现时保持如此，由下面两条测试守住。读取端也不得用 `M[M != 0]`、`M.nonzero()` 或 `M != 0` 判断存在。
- npz 已含上下三角。检查对称（`equal_nan=True`，容差 1e-6），不对称时报错，不再做 `(M+M.T)/2`。
- |i−j| ≤ 1 设 NaN。结果须与 `_densify_ln_oe`（`plot_locus_heatmap.py:182-213`）逐元素相同；抽成共用函数。

### 2.2 gap 填充 [规定]

```
hard    = 任一轴在连续 ≥3 个 gap bin 内
target  = 任一轴在连续 1–2 个 gap bin 内，且非 hard、非对角
source  = 有限，且非 hard、非对角           # 值为 0 也可以当源
输出    = target 用最近源（沿用同行/同列优先规则）；没有源 → NaN；其余 NaN 保持 NaN
```

- 短 gap 行内原本有限的像素以自己为源，数值不变，与现状一致。
- 主流程改用已有的向量化查找 `_nearest_source_indices`；保留循环版作测试参照。
- `fill_gaps_vectorized` 和 `fill_gaps_classified` 同步改：`:285` 与 `:323` 不再把非 gap 的 NaN 列为目标。
- **短 gap 上限统一为 2 个 bin**，与 `sliding_window.py:117` 的 `max_fill_bins=2` 一致。四处都要改：`config/config.yaml:281`（`max_fill_gap_bins: 3` → `2`）、`scripts/locus_heatmap_config.py:94`（默认值 3 → 2）、同文件 `:149`（`raw.get(..., 3)` → `2`）、`test/locus_heatmap/test_locus_heatmap_config.py:41`（断言改为 2）。`plot_locus_heatmap.py:771,777` 与 `plot_aggregate_loci.py:111` 从设置读取，不改。
- `test_locus_heatmap_redesign.py:13,45,46` 显式传入 3，测的是参数本身，可保留。
- 要更新的旧测试在 `test/locus_heatmap/test_plot_locus_heatmap.py`：`test_vectorized_fill_matches_the_reference_loop`、`test_weighted_fill_prefers_unique_same_row_minimum`（设 `gap[10]=True`）、`test_weighted_fill_empty_zero_and_exact_masks`；`test_locus_heatmap_redesign.py` 的 `test_explicit_sources` 与 `test_fill_negative_infinity_and_short_hard_intersection`，它们原先要求填充非 gap 的缺失像素。
- gap 连续段在**全染色体**上分类，再切到窗口，与热图一致；否则窗口边缘会把 3 个 bin 的长 gap 切成可填充的短 gap。
- 等距的源取行优先顺序的第一个；对称矩阵只填上三角再镜像，保证输出对称。

### 2.3 `global_robust_zscore` [规定]

`z = (x − median) / MAD`，只用有限值；不乘 1.4826，与现状一致。MAD < 1e-6 时整窗返回 NaN；原来除以 1e-10 会产生极大值。

### 2.4 平滑 [规定]

```
m = isfinite(z)
S = G(m·z) / G(m)          # 同一 sigma，mode="constant", cval=0
support = G(m) / G(1)
输出 = S，若 m 且 support ≥ 0.5；否则 NaN
```

**[实测]** 常数矩阵 2.0：新公式处处为 2.0；旧公式在对角附近降到 1.29。

### 2.5 联合掩膜 [规定]

四个指标共用 `J = isfinite(a) & isfinite(b) & (|i−j| ≥ 2)`，MSE、Spearman、NCC 只取上三角。

- `joint_fraction = |J 上三角| / ((n−1)(n−2)/2)`，写入输出新列 `joint_valid_fraction`。异常分支（`:162`）也要带这一列，值为 NaN。
- **合并时不能丢列**：`scripts/merge_window_pair_metrics.py:51`（审计报告写作 :55）改为
  `gauss_df[merge_keys + ["MSE", "SSIM", "Spearman", "NCC", "joint_valid_fraction"]]`。缺列时报错，不补 NaN。KNN 输出原样保留此列，A8 从这里取数。它不进入 `NUMERIC_COLUMNS` 或 `bg_cols`，不参与 KNN。
- `joint_fraction < 0.30` 或有效像素 < 100：四个指标全为 NaN。
- Spearman 或 NCC 遇到常数输入：NaN。
- 形状不一致时报错；删除 `:49-52` 的静默裁剪。`:161` 附近的裸 `except` 改为只处理已知异常，其余抛出。

**0.30 的依据 [实测]**：

| 数据 | <0.30 的窗口 | <0.50 的窗口 |
|---|---|---|
| H1398 rep1/rep2 chrA01，w25→w125 | 2.3%→3.3% | 6.9%→21.3% |
| HCT116 UT/IAA chr19，各尺度 | 7.2%–7.7% | 7.5%–8.9% |

若用 0.50，棉花大窗口会丢掉五分之一。

**剩余风险**：两侧 bin 都有效时，缺失像素其实是真实的 0 计数。改 NaN 消除了假值，但缺失与深度有关，低接触像素会被选择性排除。因此必须匹配深度（≤1.10 倍），并报告 `joint_valid_fraction`。

**测试** `test_missing_pixels.py`

| 测试 | 期望 |
|---|---|
| 某像素 O/E 恰为 1，经 `compute_oe_matrix.py` 写出再读入 | 该位置仍被存储，值为 0.0 |
| 源码检查 | `scripts/compute_oe_matrix*.py` 不含 `eliminate_zeros` |
| 合并两表 | 输出含 `joint_valid_fraction` 且逐行相等；输入缺此列则报错 |
| 默认热图配置 | `max_fill_gap_bins == 2`；连续 3 个 gap bin 不填 |
| 含缺失与显式 0 的 npz | 缺失为 NaN，显式 0 仍为 0，与 `_densify_ln_oe` 相同 |
| 无 gap、有缺失 | 填充后缺失仍是 NaN |
| 1、2、3 个连续 gap | 前两种被填，第三种全 NaN |
| 唯一的源值为 0 | 填 0，不是 NaN |
| 没有源 | NaN，不是 0 |
| 循环版与向量化版，随机 50 次 | 逐元素相同 |
| 常数矩阵加缺失，平滑 | 有效处等于原常数，误差 < 1e-6 |
| MAD=0 | 全 NaN |
| joint_fraction 0.29 / 0.31 | 四指标全 NaN / MSE、Spearman、NCC 有限。有效像素成片时 SSIM 也有限；零散分布时局部支持不足 50%，SSIM 可为 NaN |
| `build_panels` 与 `sliding_window` 同一输入 | 三个阶段逐元素相同 |

---

## 3. Bug 3：窗口少一个 bin，SSIM 不是二维

### 3.1 窗口边界 [规定]

`scripts/compute_gap_qc.py:155` 与 `scripts/sliding_window.py:242` 改为 `int(bin_idx[-1]) + 1`。切片 `:177-183`、`:255-260` 不变。

- `bin_end` 从此一律为**不包含**的上界，满足 `bin_end − bin_start == bin_count`。`window_qc.tsv`（`:246`）沿用此含义。
- 完整窗口为 25×25、50×50、75×75、100×100、125×125。染色体末端允许更短，保留 `≥ bins/2` 规则，查询与背景一致。
- `gaps.tsv` 中的 `bin_start`/`bin_end` 是基因组坐标（bp），**不要改**；`detect_breakpoint_by_nan_density.py` 和 `plot_locus_heatmap.py:97-103` 依赖它。
- `bad_bin_frac` 等比例的分母随之变化，窗口标记须重算。
- 背景池两份脚本已是 `+1`。所以当前查询用 124×124，背景用 125×125 **[实测]**，两者一直不可比。

### 3.2 二维掩膜 SSIM [规定]

**位置**：`scripts/compare_gaussian_smoothed_windows.py:46-120`，替换 `:71-99`。新建 `scripts/masked_ssim.py`。

**实际错误**：`:81-85` 的 `reshape` 分支几乎不触发。抽查 421 个查询窗口触发 0 次，459 个背景窗口触发 2 次 **[实测]**。几乎所有窗口走的是 `:86-99`，那是不含空间信息的全局公式：同时打乱两矩阵的 bin 顺序，结果仅从 0.9387 变为 0.9386。

```python
import numpy as np
from scipy.ndimage import uniform_filter


def masked_ssim(a, b, win=7, min_local=0.5, k1=0.01, k2=0.03):
    """Mean local SSIM of two symmetric matrices, ignoring non-finite pixels."""
    if a.shape != b.shape or a.ndim != 2:
        raise ValueError("masked_ssim needs equal 2D shapes")
    if min(a.shape) < win:
        return np.nan
    m = np.isfinite(a) & np.isfinite(b)
    if not m.any():
        return np.nan
    lo = min(a[m].min(), b[m].min())
    span = max(a[m].max(), b[m].max()) - lo
    if span <= 0:
        return 1.0
    x = np.where(m, (np.where(m, a, 0.0) - lo) / span, 0.0)
    y = np.where(m, (np.where(m, b, 0.0) - lo) / span, 0.0)
    mean = lambda z: uniform_filter(z.astype(np.float64), win, mode="constant")
    frac = mean(m)
    n = np.rint(frac * win * win)
    w = np.where(n > 0, frac, 1.0)
    mx, my = mean(x) / w, mean(y) / w
    c = n / np.maximum(n - 1, 1)
    vx = np.maximum(c * (mean(x * x) / w - mx * mx), 0.0)
    vy = np.maximum(c * (mean(y * y) / w - my * my), 0.0)
    cov = c * (mean(x * y) / w - mx * my)
    c1, c2 = k1**2, k2**2
    s = (2 * mx * my + c1) * (2 * cov + c2) / ((mx**2 + my**2 + c1) * (vx + vy + c2))
    p = (win - 1) // 2
    ok = m & (n >= min_local * win * win)
    ok[:p] = ok[-p:] = False
    ok[:, :p] = ok[:, -p:] = False
    return float(s[ok].mean()) if ok.any() else np.nan
```

- 输入是平滑后的完整对称矩阵，不是上三角向量。
- **调用方必须先施加第 2.5 节的 J**。`masked_ssim` 自己不屏蔽 |i−j| ≤ 1。`compare_gaussian_smoothed_windows.py` 中固定写法：

```python
i, j = np.indices(a.shape)
J = np.isfinite(a) & np.isfinite(b) & (np.abs(i - j) >= 2)
ssim = masked_ssim(np.where(J, a, np.nan), np.where(J, b, np.nan))
```

- 窗口短于 7 个 bin 时返回 NaN，该窗口记一行日志，染色体其余窗口照常计算。形状不一致仍是错误，必须抛出。
- 先做两矩阵**联合** min–max 缩放。SSIM 的亮度项不具平移不变性，因此与 `skimage` 比较时，必须把同样缩放后的矩阵传给它，`data_range=1.0`。
- `span = 0` 表示两矩阵在 J 上是同一常数，返回 1。
- 第 2.5 节的联合掩膜门槛先于 SSIM 判断。

**[实测]** 完整矩阵（n = 7–125，30 组）与 `skimage.metrics.structural_similarity` 最大差 4.2e-15；自身比较为 1；交换对称；联合仿射变换差 2e-15。随机缺失 10%/30%/50% 时平均偏差 −0.0002/−0.0008/−0.0025。缺失 70% 时 20 次中 3 次为 NaN。

**测试** `test_window_shape_and_ssim.py`

| 测试 | 期望 |
|---|---|
| 五种窗口 | HDF5 与 QC 切片形状精确为 25/50/75/100/125 |
| 染色体末端窗口 | 含最后一个 bin；`bin_end − bin_start == bin_count` |
| 完整矩阵对 `skimage`（同缩放） | 差 < 1e-10 |
| `ssim(a,a)`；`ssim(a,b) − ssim(b,a)` | 1；0（1e-12） |
| 联合仿射 `3x+5` | 差 < 1e-10 |
| 同时打乱两矩阵的 bin 顺序 | 结果明显变化（> 1e-3） |
| 30% 随机缺失 | 与完整值差 < 0.01 |
| 全 NaN；两者同一常数 | NaN；1 |
| 6×6 窗口混在正常窗口中 | 该窗口 SSIM 为 NaN，其余窗口不受影响，不抛错 |
| 只改动 \|i−j\| ≤ 1 的像素 | 四个指标都不变 |
| 近常数矩阵（扰动 1e-9） | 结果有限，且 ≤ 1 + 1e-12 |

---

## 4. Bug 4：TW 统计量缺对数且不对称

**位置**：`scripts/compare_iced_windows_tw.py:169-190`、`:45-73`、`:76-111`。

**错误**：文档写明用 log，`:170` 却是 `mat_a / mat_b`。`:190` 把 inf 换成 1.0，而 `0/x = 0` 被保留，A、B 互换后不等价。

**规模 [实测]**：Poisson 模拟，n=50，|T(A,B) − T(B,A)| 的中位数在近对角均值 2000/200/30 时为 0.245/0.628/1.092，最大 4.88。取对数后差为 0。

### 4.1 公式 [规定]

```
V_ij = 有限且 A_ij > 0 且 B_ij > 0
D_ij = ln A_ij − ln B_ij   (V)；否则 NaN
行保留：NaN 比例 ≤ na_fraction（行列用同一集合）；保留数 < min_nbin → NaN, "INSUFFICIENT_VALID"
每条对角线 k ≥ 1：Z = (D − mean_k) / sd_k   (ddof=1)
    有效数 < 2，或 sd_k ≤ 1e-12 · max(1, |mean_k|) → 该对角线 Z = 0
剩余 NaN → 0；主对角 → 0
λ = max |eig( Z / √n )|
T = n^(2/3) · (λ − 2)
```

- **不加伪计数**。伪计数会引入随深度变化的偏差。
- `sd_k` 的容差不能省：B = c·A 时 D 是常数，舍入误差会让 sd 略大于 0，归一化后变成纯噪声。
- 删除 `:190`。
- 所有失败状态的 `tw_statistic` 与 `tw_pvalue` 均为 NaN；`:92`、`:107` 现在返回 p=1.0，要改。

**对称性证明**：交换 A、B 使 D → −D，故 Z → −Z，特征值全部变号，max|eig| 不变。

### 4.2 零分布 [规定]

- Z 是对称矩阵，适用的渐近零分布是 **GOE（β=1）**，不是 Wishart。Wishart 针对样本协方差矩阵 XXᵀ，这里没有这种结构。
- λ 取绝对值，等于同时看上下两个边缘。两个边缘渐近独立，所以

```
tw_pvalue = 1 − F1(T)²        # 现为 1 − F1(T)
```

**[实测]** 名义 0.05 下的拒绝率：

| n | GOE，1−F1 | GOE，1−F1² | 加逐对角线标准化，1−F1 | 加标准化，1−F1² |
|---|---|---|---|---|
| 25 | .021 | .008 | .001 | 0 |
| 50 | .026 | .013 | .007 | 0 |
| 125 | .022 | .004 | .016 | .008 |

有限 n 与标准化使检验偏保守。真实 Hi-C 像素又相互相关，会反向推高 T。所以 `tw_pvalue` **只是名义值，不能写成有效的显著性检验**。推断只来自重复对背景：KNN 使用 `tw_statistic`。

### 4.3 取矩阵与极低深度 [规定]

**切片**：`scripts/compare_iced_windows_tw.py:122` 的 `.fetch(f"{chrom}:{win_start}-{win_end}")` 按坐标取数，可能多带一个只部分重叠的 bin。改为按 bin 编号取，与 `compute_gap_qc.py:147`、`sliding_window.py` 的窗口一致：

```python
lo, hi = clr.extent(chrom)
if win_start % resolution:
    raise ValueError("window start is off the bin grid")
s = win_start // resolution
e = min(-(-win_end // resolution), hi - lo)      # 不包含的上界
mat = clr.matrix(balance=True, sparse=False)[lo + s:lo + e, lo + s:lo + e]
```

窗口末端要么在网格上，要么就是染色体末端，所以向上取整只会纳入最后那个不足 4 kb 的 bin，这正是 QC 所含的 bin。`e − s` 必须等于该窗口的 `bin_count`。

**极低深度（如 0.125×）**：

- 矩阵文件缺失或窗口不在网格上是真正的错误，直接报错退出；不再记成 `FETCH_ERROR` 的 NaN 行。
- 查询窗口 `INSUFFICIENT_VALID` 时，T、p 与 KNN p 为 NaN，行保留，任务正常结束。比例写入日志和 A8。
- 第 1 节的 20% 报错只检查**登记的全深度背景池**，且只数背景行。查询无论多浅都不会触发。
- 若为校准另建了降采样背景，其剔除比例只记录、不报错；行数不足时由第 6.2 节的分级判为 FAIL。

**测试** `test_tw_symmetry.py`

| 测试 | 期望 |
|---|---|
| 随机 A、B 含 0 与 NaN，n=25/50/125 | \|T(A,B) − T(B,A)\| < 1e-8 |
| B = A | T = −2·n^(2/3)，误差 < 1e-9 |
| B = 3.7·A | 与 B = A 相同 |
| A 整体乘常数 | T 不变，误差 < 1e-8 |
| A_ij=0、B_ij>0 与相反情形 | 处理相同 |
| 植入分块变化 | T 高于无变化时 |
| 有效 bin 不足；特征值失败 | T 与 p 均为 NaN |
| 染色体内部与末端（长度不是 4 kb 整数倍） | 切片形状等于 `bin_count`，数值与按 `bin_starts/bin_ends` 掩码取的相同 |
| 60% 查询窗口为 `INSUFFICIENT_VALID`，背景正常 | 对应行 NaN，退出码 0，背景剔除比例不变 |

---

## 5. RAD21 方向异常：诊断与修复

数据：`Human_HCT116_RAD21_UT_vs_IAA`，A = UT，B = IAA。IS 越低，边界越强。

**统计口径**：3,853 个主位点中，1,045 个（27.1%）是 `broad_shift`，没有 summit，一律排除。剩 2,808 个，其中 2,807 个在旧规则下有方向，2,805 个可评估。本节所有位点数字都按此口径重算；v1.0.0 误用 `event_start` 代替 summit，把 `broad_shift` 算了进去，那些数字作废。

### 5.1 四个假设的判定 [实测]

**(a) 样本顺序或 IS 符号颠倒：否。**

- UT 边界（IS 极小，prominence > 0.4，n=4235）处，边界强度中位数由 0.322 降到 0.090，93.7% 减弱。
- IS 极小值数量由 4235 降到 1935；prominence > 0.8 时由 1801 降到 563。

数据本身的方向正确，符合 RAD21 降解的预期。

**(b) `robust_zscore` 以中位数为中心：影响可忽略。**

- 位于 `scripts/is_change_detection.py:610-619`。全局中位数仅 0.005–0.026，相当于 0.04–0.13 个稳健标准差。
- 2,807 个位点中只有 34 个（1.2%）的判定方向与原始 ΔIS 相反。

**(c) 棉花 KNN 背景几乎全放行：属实，但不决定方向。**

| 窗口 | 任一 p<0.05 | 任一 FDR<0.05 |
|---|---|---|
| w25 | 30.4% | 5.2% |
| w50 | 82.0% | 73.0% |
| w75 | 95.9% | 94.8% |
| w100 | 98.3% | 98.1% |
| w125 | 98.8% | 98.7% |

- 候选区只有 354 个，却覆盖 2.663 Gb，中位长度 2.73 Mb，最长 69.9 Mb。门控基本失效。
- 可见原因有三：查询与背景窗口形状不同（第 3.1 节）；SP 中位数 0.933，超出棉花背景的 90% 分位 0.844；跨物种。
- 没有人类零对照，无法估计其中有多少是真实变化。

**(d) `point_state` 与 3DNetMod：是次要原因。**

- 统一边界覆盖有效 bin 的 60.9%（UT）和 53.9%（IAA），随机点也常"在边界上"。
- 两者都有/获得/丢失/都没有：随机期望 .361/.178/.248/.213，观测 .466/.202/.189/.142，相差不大。
- `gained_in_B` 566 个，其中 437 个位于 UT 的 IS 峰，即 TAD 内部。

### 5.2 根因

`scripts/call_is_change_loci.py:35`：

```python
INSULATION_DIRECTION = {"valley": "stronger_in_B", "peak": "weaker_in_B"}
```

"谷"与"峰"是 **ΔIS 曲线**的形状，不是样本 IS 曲线的形状。只有位点本来就在边界上时，ΔIS 的符号才对应边界强弱。按 UT 地形拆分：

| UT 中的位置（按 BS_A） | n | 旧规则判为 weaker |
|---|---|---|
| IS 谷，BS_A > 0.1（边界） | 1329 | 97.5% |
| IS 峰，BS_A < −0.1（TAD 内部） | 1133 | 0.4% |
| 平坦 | 343 | 21.3% |

RAD21 降解使谷变浅、峰变低。两者是同一种信号变平：89.6% 的位点满足 |BS_B| < |BS_A|。旧代码把"谷变浅"记为减弱，把"峰变低"记为增强，于是得到接近一半对一半的 48.9%（1,374/2,807）。

### 5.3 修复 [规定]

**定位**：这是 SNAP-HiC-Diff **v2 的正式下游分类器**，经主人批准。边界状态只由 ΔBS 决定。3DNetMod 重叠降为可选的来源列，不影响状态、排名和调用。论文与评测都按 v2 描述。

对样本 X、位点所在 4 kb bin x，尺度集合 S（10 个 IS 距离）：

```
flank(x) = { x+o : 6 ≤ |o| ≤ 25 }                         # 24–100 kb
BS_X(x)  = median_{u∈flank, s∈S} IS_X(u,s) − median_{s∈S} IS_X(x,s)
ΔBS      = BS_B − BS_A
```

**可评估**：`IS` 是全染色体数组，形状 `(n_bins, 10)`，非有限值为 NaN。A、B 各自都要满足：

```python
def evaluable(IS, x):
    n_bins = IS.shape[0]
    if x - 25 < 0 or x + 25 > n_bins - 1:
        return False
    x_10 = IS[x, :]
    left_20x10 = IS[x - 25:x - 5, :]          # x-25 .. x-6
    right_20x10 = IS[x + 6:x + 26, :]         # x+6 .. x+25
    return bool(np.isfinite(x_10).sum() >= 8
                and np.isfinite(left_20x10).mean() >= 0.80
                and np.isfinite(right_20x10).mean() >= 0.80)
```

比例按每侧 200 个格点计算，不是按 bin 计数；两侧分别达标，不合并。任一样本不满足，则 `direction_evaluable = False`，两样本 BS 与 ΔBS 均为 NaN。中位数用 `np.nanmedian`，侧翼中位数取自两侧合并的 400 个格点。

**判定**，按顺序执行，`τ = 0.1`（**已锁定**，先验物理阈值，见第 5.5 节）、`δ = 0.05` **[待定]**：

| 条件 | `boundary_state`（= `point_state`） | `insulation_direction` |
|---|---|---|
| 不可评估 | `not_at_boundary` | 空 |
| BS_A<τ 且 BS_B<τ | `not_at_boundary` | 空 |
| \|ΔBS\| ≤ δ | `boundary_in_both` | 空 |
| BS_A<τ≤BS_B | `gained_in_B` | `stronger_in_B` |
| BS_B<τ≤BS_A | `lost_in_B` | `weaker_in_B` |
| 两者 ≥τ，ΔBS>0 | `strengthened_in_B` | `stronger_in_B` |
| 两者 ≥τ，ΔBS<0 | `weakened_in_B` | `weaker_in_B` |

δ 判断先于获得/丢失，避免 0.099→0.101 这类抖动被记成获得。契约中的 `direction` 由 `insulation_direction` 映射：`weaker_in_B`→`weakened_in_B`，`stronger_in_B`→`strengthened_in_B`，空→`unresolved`。

**`broad_shift`**：没有 summit，不得用 `event_start` 代替。`bs_a`、`bs_b`、`delta_bs` 为空，`direction_evaluable = False`，状态 `not_at_boundary`。不进入边界调用、Top-K 或 E2，但数量必须报告。

**`mark_shifts`：停用。** ΔBS 在同一个点上比较两样本，邻近的丢失和获得就是两次独立调用，不再合并改名。因此：

- `attach_point_state` 删除 `:252-256` 的调用；`mark_shifts`（`:261-288`）连同其测试一起删除。
- `point_shift_partner` 列保留以维持表结构，值恒为空。
- v2 永不写出 `shifted_in_B`。它只留在 `locus_heatmap_common.py:43-51` 与 `summarize_locus_states.py:21` 的词表里，用于读旧表。契约的 `change_class` 不含它，适配器遇到就报错。

**改动清单**

| 文件 | 改动 |
|---|---|
| 新建 `scripts/boundary_strength_state.py` | 纯函数 `boundary_strength()`、`evaluable()`、`classify_state()`；常量 `BOUNDARY_STATE_COLUMNS = ("bs_a", "bs_b", "delta_bs", "direction_evaluable", "boundary_state")` |
| `call_is_change_loci.py` | 删除 `:35` 的映射。`output_rows`（`:310-312`）改调新函数，侧翼取自**全染色体** IS 轨道，不受候选区截断。`PRIMARY_COLUMNS`（`:36-41`）末尾追加上述 5 列。浮点数按默认全精度写出，不加 `float_format` |
| `is_boundary_point_state.py` | 删除 `classify_point`（`:98-116`）。`attach_point_state` 的 `:233` 改为 `state = locus["boundary_state"]`；缺列抛 `KeyError`，值不在六种状态内抛 `ValueError`。3DNetMod 的 `point_at_boundary_*`、`point_n_*`、`point_edge_*` 照常计算。`POINT_STATE_COLUMNS`（`:22-28`）不变 |
| `annotate_is_change_boundaries.py` | 不需改逻辑。`_read_loci`（`:94-101`）按导入的 `PRIMARY_COLUMNS` 检查，会自动拒绝没有新列的 v1 表。`:278` 的期望列来自 `source.columns`，自动包含新列。需更新测试夹具，并让 v1 表的报错写明"请重跑 call_is_change_loci" |
| `verify_locus_heatmap_provenance.py` | 见下 |
| `plot_aggregate_loci.py`、`scan_locus_heatmap.py`、`filter_locus_heatmap.py` | 仍读 `point_state`，不改；用 v2 表跑通现有测试 |

`refinement_direction` 保留原义（ΔIS 的谷或峰），只作来源记录。`config/config.yaml:284` 的 `drop_lowest_delta_is_percent: 20.0` 在基准运行中必须覆盖为 `0`。

**`verify_locus_heatmap_provenance.py:250-261` 的精确改法**

`_table` 以字符串读入，所以新列要先要求存在，再转类型，然后才能调用 `attach_point_state`：

```python
frame = _table(paths[tier], (*ANNOTATION_KEYS, *BOUNDARY_STATE_COLUMNS, *POINT_STATE_COLUMNS))
# 原有的空键检查、summit 与 event_start/event_end 转换不变
for column in ("bs_a", "bs_b", "delta_bs"):
    frame[column] = [float(v) if v != "" else float("nan") for v in frame[column]]
flags = frame["direction_evaluable"].map({"True": True, "False": False})
if flags.isna().any():
    raise ValueError(f"{tier}: direction_evaluable must be True or False")
frame["direction_evaluable"] = flags.astype(bool)
expected = [classify_state(a, b, ok, tau=TAU, delta=DELTA)[0] for a, b, ok in
            zip(frame["bs_a"], frame["bs_b"], frame["direction_evaluable"])]
if list(frame["boundary_state"]) != expected:
    raise ValueError(f"{tier}: boundary_state disagrees with bs_a/bs_b")
rebuilt, mapping = attach_point_state(...)          # 参数不变
```

- `classify_state(bs_a, bs_b, evaluable, tau, delta)` 返回 `(boundary_state, insulation_direction)`。`TAU`、`DELTA` 与调用脚本取自同一处配置：`is_change.boundary_strength: {tau: 0.1, delta_threshold: 0.05}`，键名与契约 `direction_rule` 一致；τ 不是 0.1 时报错。
- `compare_frames` 的列不变，仍核对 `POINT_STATE_COLUMNS`。
- `SCHEMA_VERSION`（`:35`）由 1 升为 2，`:298` 因此拒绝旧报告。v1 表缺新列，直接报错并提示重跑，不做静默兼容。
- `CODE_FILES`（`:47`）加入 `boundary_strength_state.py` 和 `call_is_change_loci.py`。

### 5.3b 基准运行模式：关闭 3DNetMod [规定]

棉花 12D `.mcool` 只有 2、4、10、20、40、100 kb，没有 8 kb **[实测，301 个文件]**。v2 不需要 3DNetMod，所以基准运行直接关闭它，不补算 8 kb。

**主线同步（主人已批准）**：普通运行也永久去掉 8 kb，3DNetMod 只跑 4 kb 和 20 kb。允许的集合由 `tad_config.TAD_RESOLUTIONS = (4000, 20000)` 一处定义；仍写 8000 的旧配置会报错，而不是静默忽略。`convert.resolutions` 也去掉 8000，改为 `[4000, 10000, 20000, 100000]`。

所有物种都用同一模式：

```yaml
tad: {enabled: false}                    # 其余键保留
is_boundary_annotation:
  enabled: false
  permutation: {enabled: false}
locus_heatmap: {enabled: false}
```

| 文件 | 改动 |
|---|---|
| `scripts/tad_config.py` | `TadSettings`（`:19-30`）加 `enabled: bool`。读取 `section.get("enabled", True)`，非布尔值报错。`enabled` 为假时跳过 `:55` 的分辨率集合检查和 `:57` 的 `convert.resolutions` 检查；为真时分辨率必须恰为 {4000, 20000}，且都在 `convert.resolutions` 中 |
| `is_boundary_unification.py`、`unify_tad_boundaries.py`、`locus_heatmap_tracks.py` | 原先各自写死 {4000, 8000, 20000}，改用 `TAD_RESOLUTIONS` |
| `Snakefile` | `:29` 之后加检查：`TAD.enabled` 为假而 `IS_BOUNDARY.enabled` 为真时抛 `ERROR[TAD_CONFIG_INVALID]`。`TAD_ALL_OUTPUTS`（`:324-338`）整体改为 `(...) if TAD.enabled else []`。`:340-421` 的三组输出已有各自开关，不改。`:224-225` 的 include 保留，规则没有目标就不会运行 |
| `scripts/is_boundary_config.py` | `tad.enabled` 为假时，`:112` 与 `:151` 不再拿 `tad.resolutions` 的最小、最大值来检查；`base_bin_bp` 仍须等于 IS 分辨率 |
| `scripts/tad_from_mcool.py` | 不改。`:117-136` 的缺层检查对启用 3DNetMod 的普通运行仍然正确；基准模式不会调用它 |
| `rules/is_change.smk:85-124` | 不改。注释关闭时已改读 `*_is_change_loci.tsv` |

SNAP 的基准调用读自 `{comparison}_is_change_loci.tsv` 的 `boundary_state` 列，不读 `boundary_annotated.tsv`。

**棉花输入路径**（只读，2026-12-28 核对全部存在）

| 数据 | 路径 |
|---|---|
| 36 对重复，4 kb raw（72 样本 × 26 染色体） | `/share/home/xhhuang24/project/PanTE/background_pool/results/multiscale_4k/raw/{sample}/{sample}__{chrom}.raw.cool` |
| 同上，ICE | `/share/home/xhhuang24/project/PanTE/background_pool/results/multiscale_4k/balanced/{sample}/{sample}__{chrom}_iced.cool` |
| 12D 合并矩阵 | `/share/home/xhhuang24/biodata/pan_3Dgenome/HiC_result/12D/mcool_2k_4k_10k_20k_40k_100k/{accession}.mcool` |

`{sample}` 为 `{accession}_rep1` 或 `{accession}_rep2`。本工作树的 `data/manifest.tsv` 指向已不存在的路径，`background_pool/data/manifest.tsv` 指向只有 10 kb 的文件，两者都不能用。

**测试** `test_benchmark_mode.py`

| 测试 | 期望 |
|---|---|
| `tad.enabled: false`，mcool 无 8 kb | `snakemake -n` 成功；计划中没有 `prepare_tad` 等 3DNetMod 规则，有 `call_is_change_loci` |
| 未写 `tad.enabled` | 等于 true |
| `tad.enabled: true`，分辨率为 {4000, 20000} | 正常解析，计划中没有 8 kb 输出 |
| `tad.enabled: true`，分辨率含 8000 或缺一层 | 报 `TAD_CONFIG_INVALID` |
| `tad.enabled: false`，注释为 true | 报 `TAD_CONFIG_INVALID` |

### 5.4 修复后的结果 [实测，诊断性质]

2,805 个可评估位点，不含 `broad_shift`。末两列的分母不含"未定"（τ=0.1、δ=0.05 时为 1,307/1,594）。CI 为按染色体 bootstrap 的 95% 区间。

| τ | δ | 边界位点 | 获得 | 丢失 | 减弱 | 增强 | 未定 | 减弱+丢失 | CI |
|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.05 | 1960 | 581 | 741 | 592 | 16 | 30 | 69.1% | .654–.722 |
| **0.1** | **0.05** | **1610** | **279** | **1005** | **302** | **8** | **16** | **82.0%** | **.789–.845** |
| 0.1 | 0 | 1610 | 281 | 1008 | 306 | 15 | 0 | 81.6% | .784–.843 |
| 0.2 | 0.05 | 1220 | 40 | 1111 | 63 | 3 | 3 | 96.5% | .950–.976 |
| 0.3 | 0.05 | 902 | 8 | 884 | 7 | 3 | 0 | 98.8% | .979–.994 |

其他比较，τ=0.1、δ=0.05，同样排除 `broad_shift`：

| 比较 | 主位点 | `broad_shift` | 可评估 | 旧规则 | 新规则 | CI |
|---|---|---|---|---|---|---|
| mESC CTCF Hi-C | 3889 | 393 | 3489 | 70.0% | 81.1%（2072/2555） | .783–.834 |
| mESC CTCF Micro-C | 4045 | 691 | 3349 | 77.7% | 90.9%（2431/2673） | .898–.922 |
| H1hESC/HFFc6 Micro-C | 4415 | 1079 | 3323 | 44.8% | 40.2%（1051/2613） | .379–.432 |

最后一个没有预期方向，它没有被推高。

单染色体：chr19 有 73 个主位点，13 个 `broad_shift`，60 个可评估，34 个边界位点且都有方向，减弱+丢失 21 个（61.8%）。chr21 有 49 个主位点，29 个可评估，13 个边界位点，减弱+丢失 7 个（53.8%）。

**解读限制**

- 比例随 τ 上升，部分来自选择：τ 越高，越偏向 UT 的强边界，而这些边界在全局变平时必然减弱。所以主终点 E2 必须减去匹配背景，并报告 τ 敏感性。
- 仍有 18% 为获得或增强。可能是残余 compartment 边界或噪声，尚未区分。
- chr19 只有 34 个边界位点，比例低于全基因组。试点只能描述，不能下结论。

### 5.5 τ 的定值与确认 [规定]

- `τ = 0.1` 是**先验物理阈值**，已锁定。零对照里没有"真边界"标签，无法从中推出 τ，所以不再声称由零对照定值。Gate 2 只定 δ：零对照边界位点 |ΔBS| 的 95% 分位。
- **曝光披露**：锁定前已看过合并 RAD21 在四个 τ 下的结果（上表）。同一规则也已用于合并的 mESC CTCF Hi-C、mESC CTCF Micro-C 和 H1hESC/HFFc6 Micro-C，因此它们**不算未曝光**；其重复级拆分只能算部分独立。
- **确认数据**：GSE178982 的 ΔRAD21 UT 对 IAA（小鼠 mESC，Micro-C），是独立的 cohesin 降解实验，尚未看过。H1hESC/HFFc6 Hi-C 与 NPC/CN 也未曝光，但没有预期方向，只能检查规则行为。
- 只有在 τ=0.1 下于未曝光扰动数据上通过 E2，才可写"已确认"；拿不到数据就写"未确认"。
- 凡展示 E2，必须同时给出 A5 网格 `[0.05, 0.1, 0.2, 0.3]` 的全部四个值。

**测试** `test_boundary_strength_state.py`

| 测试 | 期望 |
|---|---|
| A 为谷、B 平坦 | `lost_in_B` / `weaker_in_B` |
| A 平坦、B 为谷 | `gained_in_B` / `stronger_in_B` |
| **A 为峰、B 平坦（本次的错误情形）** | `not_at_boundary`，方向为空 |
| 两者为谷，B 浅 / B 深 | `weakened_in_B` / `strengthened_in_B` |
| 交换 A、B | 获得↔丢失、减弱↔增强，ΔBS 变号 |
| IS_B 整体加常数 | 状态不变 |
| BS 0.099→0.101 | `boundary_in_both` |
| 7/10 尺度有限；染色体边缘 | 不可评估 |
| 单侧 200 格点中 159 个有限；160 个有限 | 不可评估；可评估 |
| 左侧 79%、右侧 100% | 不可评估（两侧不合并） |
| `broad_shift` | 四列为空或 False，`not_at_boundary`；`event_start` 处有边界也一样 |
| 相邻的丢失与获得，相距 4 kb | 状态不变，`point_shift_partner` 为空 |
| 同一位点，3DNetMod 边界表换成空表 | `point_state` 不变，只有来源列变化 |
| v2 表过 `verify_compatibility`；改动一行 `boundary_state` | 通过；报错 |
| v1 表（无 `bs_a`）；schema 1 的旧报告 | 均明确报错 |
| 位点贴近候选区边界 | 与全染色体计算一致 |

---

## 6. 无泄漏背景

### 6.1 棉花留一法 [规定]

背景池有 36 个品系，每个品系一对重复。背景表已有 `sample_a`、`sample_b` 列，按行剔除即可，不复制 36 份文件。

给 `compute_knn_empirical_pvalue.py` 增加 `--exclude-accessions A,B`：

1. 新增参数 `--sample-units config/benchmark_sample_units.tsv`，列为 `sample_id, exclusion_unit, species, protocol, bio_rep, library_ids`。背景与查询的样本名都在此表中**精确查找** `exclusion_unit`，不解析名称。所以 `HIC008`、`yw1`、`SF2_del`、`H1hESC_MicroC` 与 `H1398_rep1` 走同一条路径。样本缺失或重复登记时报错，并列出样本名。`--exclude-accessions` 的值就是 `exclusion_unit`。
2. 任一侧属于剔除名单的行全部删除，**先删除，再拟合 scaler 与 BallTree**。
3. 名单中的单位若不在映射表中，报错，防止拼写错误造成泄漏。在映射表中但背景里没有它的行，属正常（如 HCT116），记 0 行。
4. 在输出旁写 `*.background.json`：剔除名单及各自行数、剩余单位与对数、行数 N、k、剔除比例、等级、背景文件与映射表校验和、代码哈希。单次比较无法检查留出零对照，所以脚本最高只写 CONDITIONAL；`pass_eligible` 表示除校准外的 PASS 条件都已满足。
5. 查询样本的单位未列入剔除名单时报错；`--allow-overlap` 仅供回归测试。

**`rules/knn_empirical_pvalue.smk` 的改动**（`rule knn_empirical_pvalue`，`:32-69`）：

```python
input:   units=config["knn_empirical_pvalue"]["sample_units"],          # 新增
output:
    enriched=SCALE_ROOT + "/{scale}/knn_empirical_pvalue/{comparison}/{comparison}_knn_enriched.tsv",
    background=SCALE_ROOT + "/{scale}/knn_empirical_pvalue/{comparison}/{comparison}.background.json",  # 新增
params:  exclude=lambda w: exclusion_units(w.comparison),               # 新增
shell:   ... --sample-units "{input.units}" --exclude-accessions "{params.exclude}" \
             --background-json "{output.background}" ...
```

`exclusion_units(comparison)` 从 `data/window_compare_pairs.yaml` 取两侧样本，经映射表得到单位，去重排序后以逗号连接。剔除名单由此自动产生，不手写。

| 运行 | 剔除 | 剩余对数 |
|---|---|---|
| 6 个零对照：L211、L113、H1436、L289、H1406、H1394 | 自身 | 35 |
| `H1398_vs_L134` | 两者 | 34 |

**6 对的选法**：除去 H1398 与 L134，取 `HC04_A01` 上两重复深度比 ≤1.10 的品系，共 15 个；按较浅重复的深度排序后等距取 6 个。没有查看任何差异结果。

**测试 `H1398_vs_L134` 时用重复对重复**：rep1 对 rep1，rep2 对 rep2。不能用合并矩阵去比单重复的零分布，因为深度不同。`L134` 两重复深度比为 1.156，跨品系比较前要降采样到 ≤1.10。

### 6.2 最低数量 [规定]

**`scripts/validate_knn_background.py` 的改动**

- `NUMERIC_COLUMNS`（`:14`）加入 `tw_statistic`，`REQUIRED_COLUMNS` 随之包含它。
- 动态 k 只写一处：新建 `scripts/knn_background.py`，函数 `dynamic_k(n, cap=10000)` 返回 `min(cap, max(1000, floor(0.02*n)))`，校验脚本与 `compute_knn_empirical_pvalue.py`（`:235`）共用。整数算法写 `n // 50`，避免浮点误差。
- `--knn-k`（`:129`）改名 `--knn-k-cap`，值仍取 `config.yaml:88` 的 10000，只作上限。规则文件 `:15`、`:28` 同步改名。
- `:91` 的检查改为 `valid_knn_rows < dynamic_k(valid_knn_rows, cap)` 时报错，即有效行少于 1,000。这一下限只用于 `knn` 模式；`global_null` 只要求有效行大于 0（第 22 节）。N 在 1,000 与 50,000 之间不报错，在审计 JSON 写 `meets_window_minimum: false`。
- 这一步每尺度跑一次，查的是**剔除前**的整个池。剔除后的 N、k 和等级由计算脚本决定，写入 `*.background.json`，以它为准。

**低于下限时**：新增配置 `knn_empirical_pvalue.background_mode`，取 `knn`（默认）或 `global_null`。`knn` 模式下等级为 FAIL 时报 `ERROR[BACKGROUND_FAIL]` 并停止，不写 p 值。`global_null` 时 k 等于全部背景窗口，结果标 `exploratory`，仅供果蝇这类情形。

- `k = min(10000, max(1000, floor(0.02·N)))`，N 为该尺度剔除后的有效窗口数。
- N ≥ 50,000 且 N/k ≥ 50。窗口重叠约 5 倍，有效独立数约为 N/5，不要把 N 当独立样本量。
- 独立重复对 ≥3；≥6 更好。

| 物种 | 每对窗口 w25 / w125 | w125 达到 5 万所需对数 | 结论 |
|---|---|---|---|
| 棉花 | 约 95.6k / 18.8k | 3 | 35 对，约 65.6 万窗口，充足 |
| 人 Hi-C | 约 124.8k / 24.7k | 3 | 已下载并登记 6 对，w125 约 14.8 万窗口（按合并矩阵估计），背景未算 |
| 小鼠 Micro-C | 未测 | 预计 3 | GEO 只有合并矩阵，现有 0 对 |
| 果蝇 | 约 7k / 1.4k | 约 36 | **w125 不可行** |

### 6.3 各物种的池

**人（Hi-C，甲醛交联、GATC 内切酶的 in situ）**：测试 HCT116 时剔除全部 HCT116 文库，仍有 6 对，来自 5 个细胞系。文件登记号于 2026-12-28 从 4DN 查得，完整清单在契约 `background.pools.human_hic`。

| 重复对 | 实验集 | 顺式接触（M） | 深度比 |
|---|---|---|---|
| GM12878 bio3 / bio5 | 4DNES3JX38V5 | 397.1 / 376.5 | 1.05 |
| GM12878 bio6 / bio7 | 4DNES3JX38V5 | 190.4 / 123.1 | **1.55** |
| IMR90 bio1 / bio2 | 4DNES1ZEJNRU | 553.1 / 348.3 | **1.59** |
| K562 bio1 / bio2 | 4DNESI7DEJTM | 548.4 / 154.1 | **3.56** |
| HFFc6 bio1 / bio2 | 4DNES2R6PUEK | 1014.0 / 994.7 | 1.02 |
| HAP1 bio2 / bio3（1.1.1 新增） | 4DNESUTEOMGQ | 112.9 / 114.1 | 1.01 |

接触数取自 `MANIFEST.tsv` 的 `cis-only contacts`。

- GM12878 的两对同属单位 `GM12878`，剔除时一起移除。
- 测 HCT116 有 6 对，达到 PASS 的对数要求；最终等级还取决于降采样后的窗口数和留出零对照校准。测 H1hESC 对 HFFc6 时剩 5 对，上限仍为 **CONDITIONAL**。
- 加粗的三对超过 1.10，要把较深的一侧降采样，再重查窗口数；K562 损失最多。HAP1 最浅，窗口数也要复查。
- H1hESC 与 HFFc6 的 FA+DSG 重复对（4DNESX75DD7R、4DNESNMAAN97）交联方式不同，另列，不与上面 6 对合并。
- **人类零对照：HCT116 RAD21 UT 的 bio1 对 bio2**（4DNES3QAGOZZ，顺式 1,026.6M / 717.9M，比值 1.43，降采样到 ≤1.10）。它用于 E1 和等假阳性校准，以上述 6 对为背景；不得作为任何 HCT116 比较的背景。此前下载的 bio5、bio6 只有 810 万和 880 万接触，不能用。
- RAD21 的 E2、E3 按重复拆分，还需要 IAA 6 h 的 bio1、bio2（4DNESJV9TH8Q）。只下载 UT 不够。
- 人 Micro-C 只有 H1hESC 与 HFF 的重复，H1hESC 对 HFFc6 剔除后剩 0 对，等级 FAIL。

**小鼠**：GSE178982 是 **Micro-C**，不是 Hi-C（v1.0.0 写错）。它有 ΔCTCF、ΔRAD21、ΔWAPL、ΔYY1 四个系，各有 UT 与 IAA 重复。UT rep1/rep2 与 IAA rep1/rep2 共 8 对，剔除被测的系后剩 6 对。但 GEO 只存放合并矩阵，没有单重复矩阵，所以现在**没有可用的小鼠 Micro-C 背景，等级为 FAIL**，除非从原始 reads 重建。小鼠 Hi-C 只登记了 mESC CTCF UT bio1/bio2 一对（227.3M / 197.9M，比值 1.15），它与被测样本同属 `dCTCF`，只能作零对照，所以等级仍为 FAIL；mESC CTCF Hi-C 只跑 `no_knn_gate` 消融，标 `exploratory`。

**果蝇（Micro-C，GSE171396）**：GEO 样本名 `yw1`、`yw2` 的 genotype 为 WT，对应 GSM5224834、GSM5224835。严格零重叠时，WT 与 SF1_del 全部不能进背景。可用 6 对：SF2_del、Dfd_3Ins、Scr_DTE、AntpDTE1、AntpII1、ScrEE。w25 约 4.2 万窗口，低于 5 万下限。处理办法：

- KNN p 值不作正式报告，等级上限为 CONDITIONAL，标 `exploratory`。
- 改用全局零分布（k = 全部背景窗口）与位点级等假阳性阈值。
- 上述 6 对共 12 个矩阵已下载并登记。WT1、WT2、SF1_del1、SF1_del2 也已登记，它们只做重复一致性检查，不做背景。
- 顺式深度比：Scr_DTE 1.09 合格；SF2_del 1.18、AntpDTE1 1.20、ScrEE 1.43、Dfd_3Ins 1.54、AntpII1 2.72，需降采样。

### 6.4 检查与分级 [规定]

1. **样本重叠**：交集为空。
2. **支持域**：每个尺度 ≥95% 的查询窗口，EC、IB、SP 均在背景 1%–99% 分位内。逐协变量判定，结果记为 `in_box`；三者同时在域内的比例记为 `joint_in_box`，附 ≥90% 的参考线，只报告、不改等级。
3. **距离**：查询的 KNN 中位距离与背景自身留一距离之比写入报告。HCT116 用棉花背景时，w25 到 w125 由 0.199 增到 1.418 **[实测]**。JSON 中 `R` 为两组逐窗口中位距离的中位数之比，`R_95` 为其 95% 分位之比；背景取 2,000 个窗口（固定种子）做留一。
4. **均匀性**：留出零对照的 `P(p ≤ 0.05)` 在 0.03–0.07，逐指标、逐尺度检查；同时画 QQ 图。另按尺度报告五指标联合的 `P(任一 p ≤ 0.05)`；超过 0.15 时按 `amendment_policy` 讨论改用 min-P 或 Holm。
5. **深度**：两矩阵顺式接触比 ≤1.10，顺式接触的定义见第 12.3 节。EC、IB 来自 ICE 平衡后的均值，**不反映深度**，不能指望 KNN 自动匹配深度。

等级 PASS、CONDITIONAL、FAIL 的定义见契约 `background.tiers`。FAIL 时 KNN p 不得进入任何图表。

**门控**：初筛只缩小范围，不作显著性声明，规则见第 12.2 节。它的多重检验膨胀由等假阳性校准、`no_knn_gate` 消融和上面第 4 条的联合比例量化。

### 6.5 是否要 20 kb 模式

**不要。** SNAP 在 4 kb 原生运行，结果投影到 20 kb 主比较网格。

- `cworld_is_config.py:64-73` 要求恰好 10 个 IS 距离，且都能被分辨率整除；32、92、152、212、272 kb 不能被 20 kb 整除。
- `window_scale_config.py` 要求每个（分辨率、窗口、步长）有对应背景；20 kb 背景不存在。
- 20 kb 下 100 kb 窗口只有 5×5，SSIM 的 7×7 窗口放不下。

投影规则：`bin = floor(point_bp/20000)*20000`；同一 bin 内只留排名最好的一个；`information_resolution = 4000`。零对照的调用走同样的投影，所以等假阳性阈值已计入"5 选 1"的优势。

**把三种优势拆开**，全部在同一 20 kb 网格上比较：

| 对比 | 说明什么 |
|---|---|
| `cooltools_delta_IS` 4 kb 投影 − 20 kb 原生 | 分辨率 |
| `cooltools_delta_BS` − `cooltools_delta_IS`（均为 4 kb 投影） | ΔBS 排序 |
| SNAP − `cooltools_delta_BS` | KNN + Meltron 管线的净贡献 |

`cooltools_delta_BS` **[规定]**：候选点为 A、B 的 cooltools 边界并集（4 kb，窗口 100 kb）；在与 SNAP 完全相同的 4 kb、10 距离 IS 轨道上，用第 5.3 节的公式、τ、δ 计算；按 |ΔBS| 排序后投影。不经过 KNN、Meltron、候选区或 gap 填充。它是消融基线，不进 Holm 检验族，也不参与 `min_N`。只有第三行为正，才能说管线本身有贡献。

### 6.6 4 kb 轨道 [规定]

- **去重**：同一工具在同一 `(chrom, start)` 有多条时只留一条，依次比较：排名得分高、|ΔBS| 大（NA 最后）、`point_bp` 小、`parent_id` 小。去重后再编排名，保证 `unique_key`。
- **gap**：G1、G2 按碱基 ≥25%；G3、G4 看该 4 kb bin 本身。查询单位宽 4 kb，侧翼仍为 0、20、40 kb。
- **竞争工具压力测试（探索性）**：在 `Mouse_mESC_CTCF_UT_vs_AID_MicroC` 上以 4 kb 运行 DiffDomain、TADCompare、CHESS、`hicDifferentialTAD`，先 chr19，再 chr1。AID 先降采样到 UT 的深度（0.57B）。选它是因为它有预期方向；H1hESC/HFFc6 没有，且没有可用的人 Micro-C 背景。
- 每格上限 24 小时、256 GB、16 核，只试一次。结果记为 `success`、`timeout`、`oom` 或 `error`，并写墙钟时间、CPU 时间、峰值内存、退出码和日志路径。失败照实列出，不当作 0 个调用，也不进主终点。
- 域级工具的输入域固定为 `hicFindTADs` 3.7.6 在 20 kb 的结果，取 A、B 并集，参数见契约 `tool_common_rules.domain_input_caller`。3DNetMod 已关闭，这里需要一个中立的调用器。

### 6.7 软件环境 [实测]

根目录 `/share/home/xhhuang24/biosoft/diff_tad_bench/{py,r}`，版本清单见契约 `environment`。

DiffDomain 会在**输入文件旁**写 `{文件名}_{分辨率}k_{hicnorm}.cool`。因此每个作业新建自己的 scratch 目录，只放输入的符号链接，并只传链接路径；作业之间不共用目录。运行前后比对源目录的文件名、大小和修改时间，有变化即判该格失败。入口为 `py/bin/diffdomain_py3`，`py/bin` 须在 PATH 中。

**测试** `test_background_exclusion.py`

| 测试 | 期望 |
|---|---|
| 3 品系假背景，剔除 1 个 | 该品系 0 行；scaler 与手工子集一致 |
| 改动被剔除品系的数值 | 输出不变 |
| 剔除映射表中没有的单位；查询单位未剔除；样本不在映射表 | 均报错 |
| 样本名 `HIC008`、`yw1`、`SF2_del`、`H1hESC_MicroC` | 按映射表正常剔除 |
| `L13` 与 `L134` | 精确匹配，不误删 |
| 剔除后 N=49,999 / 50,000 / 655,555 | FAIL；k=1000；k=10000 |
| 校验脚本，N=50,000 | 通过，k=1000；缺 `tw_statistic` 报错 |
| `snakemake -n -p` | 命令含 `--exclude-accessions`，输出含 `.background.json` |
| 4 kb 与 20 kb 重复调用 | 各留一条，`unique_key` 唯一 |
| 查询与背景取自同一分布 | P(p≤0.05) 在 0.03–0.07 |

---

## 7. 失效与重算

查询与背景**同时**重算，用同一代码哈希。

| 产物 | 原因 |
|---|---|
| `window_qc`、gap 标记、断点 | Bug 3 |
| 4 个阶段的 HDF5 | Bug 2、3 |
| MSE、SSIM、Spearman、NCC | Bug 2、3 |
| `tw_statistic`、`tw_pvalue` | Bug 4 |
| 协变量 EC/IB/SP | 窗口 QC 变化，须重算确认 |
| KNN p、描述性 BH、候选区 | 上述全部与 Bug 1；初筛规则改变（第 12.2 节） |
| Meltron 区间与得分 | 终点多 1 bin、`Inf`、得分随候选数变化（第 12.1 节） |
| 主位点、`point_state`、聚合图 | 第 5 节 |

不受影响：raw 与 ICE cool、`*_oe.npz`、CWorld IS 轨道、3DNetMod 边界。

`/share/home/xhhuang24/project/PanTE/background_pool/scripts/` 是独立副本。与主仓库不同的有 `compute_gap_qc.py`、`sliding_window.py`、`compute_oe_matrix_batch.py`、`merge_window_pair_metrics.py`、`validate_inputs.py`、`window_scale_config.py`。

**[规定] 单一来源**：背景池改为直接运行主仓库**同一冻结提交**的脚本，不再复制或同步。Gate 1 先逐个看清上述差异，确有用处的先并入主仓库。旧背景和旧脚本改名保留，不覆盖。

## 8. 对任务前提的更正

| 原前提 | 实测 | 处理 |
|---|---|---|
| SSIM 错在 `reshape` | 该分支几乎不触发；错在全局公式 | 第 3.2 节 |
| `:213` 改 NaN 即可 | 会触发对全部缺失像素的插值 | 第 2.2 节 |
| 试点可用 K=100/300/500 | chr19 有 34 个边界位点 | 试点用 25、50、`min_N`，K=50 已触发 `shortage_rule`；全量不变 |
| TW 用 Wishart/GOE | 只有 GOE 适用，且是双边缘 | 第 4.2 节 |
| 棉花 KNN 约 95% 放行 | w25 为 30%，w75 起才 ≥95%；不是方向错误的原因 | 第 5.1 节 |
| SNAP 有可用的全局排名 | 百分位只在候选区内可比 | 主排名改为 \|ΔBS\|，旧排序作敏感性 |
| WT2、SF1_del2 可作果蝇背景 | 与测试基因型重叠 | 另取 6 对 |
| GSE178982 可作小鼠 Hi-C 背景 | 它是 Micro-C | 只用于小鼠 Micro-C |
| mESC CTCF、H1hESC/HFFc6 Micro-C 未曝光 | 合并数据已用过 ΔBS | 改用 ΔRAD21 Micro-C 确认，第 5.5 节 |

## 9. 审计清单（Antigravity）

- [ ] 每个测试在修复前失败、修复后通过，附两次输出。
- [ ] 自写脚本复算 20 个窗口的四个指标和 T，误差 < 1e-6。
- [ ] 交换 A、B，在真实窗口上 T 与 SSIM 不变。
- [ ] 查询与背景代码哈希一致，窗口形状一致。
- [ ] 每个 `*.background.json` 的剔除名单与样本无交集。
- [ ] δ 的定值记录只引用零对照数据；τ 仍为 0.1，且 E2 旁有四个 τ 的结果。
- [ ] 位点统计不含 `broad_shift`，其数量单独列出；输出中没有 `shifted_in_B`。
- [ ] 基准运行计划中没有 3DNetMod 规则；棉花输入来自第 5.3b 节的路径。
- [ ] DiffDomain 运行前后，源目录无变化。
- [ ] 4 kb 压力测试的每一格都有结果状态。
- [ ] E3 有向与无向面板并列。
- [ ] `drop_lowest_delta_is_percent` 在所有基准配置中为 0。
- [ ] 旧测试全部通过；有改动的旧测试逐条说明理由。

## 10. 尚未验证

- 修复代码已实现并有合成数据测试，但未在真实全流程上跑过。
- δ、0.30 门槛和 support 0.5 尚未用独立零对照校准。τ 尚未在未曝光数据上确认。
- 人类 6 对、果蝇 6 对已下载，背景未算；降采样后的窗口数、支持域和均匀性未知。
- 小鼠 Hi-C、小鼠 Micro-C 与人 Micro-C 没有合格背景，这是已知缺口。
- DiffDomain 的 `--hicnorm` 取值与 `hicFindTADs` 参数尚未在本项目数据上试过。
- 人、小鼠的窗口数取自合并矩阵；单重复矩阵的有效窗口可能更少。
- 短 gap 行内的有限像素仍被当作可信值，是否应屏蔽留待 Gate 2 评估。

## 11. Gate 0 审计项对照

| 项 | 决定 | 本文 | 契约键 |
|---|---|---|---|
| B1 | 排除 `broad_shift`；停用 `mark_shifts`；ΔBS 为 v2 分类器；校验脚本改法写明 | 5.1–5.4 | `direction_rule`、`tools.SNAP-HiC-Diff`、`change_class` |
| B2 | τ=0.1 锁定并披露曝光；侧翼按 200 格点判定 | 5.3、5.5 | `direction_rule.tau`、`.evaluable`、`.confirmation` |
| B3 | 基准运行 `tad.enabled: false`；登记棉花路径 | 5.3b | `samples.snap_run_mode`、`samples.authoritative_inputs` |
| B4 | 映射表代替正则；校验脚本与规则文件纳入改动 | 6.1、6.2 | `background.exclusion_map`、`.minimum` |
| B5 | 合并保留 `joint_valid_fraction`；短 gap 上限统一为 2 | 2.2、2.5 | A8 |
| B6 | 全 NaN 查询、显式 0、SSIM 掩膜与短窗、bin 切片与低深度 | 1、2.1、3.2、4.3 | — |
| B7 | 加 `cooltools_delta_BS`；4 kb 压力测试 | 6.5、6.6 | `tools.cooltools_delta_BS`、`native_4kb.competitor_stress_test` |
| B8 | 人类 5 对背景；4 kb 去重与 gap 规则；环境与隔离 | 6.3、6.6、6.7 | `background.pools.human_hic`、`native_4kb`、`gap_bin_rule`、`environment` |

## 12. 1.1.1 的变更

### 12.1 Meltron [规定]

运行的是 `scripts/vendor/meltron/Meltron.R`，由上游 `ad3461e` 原文件加补丁得到，补丁清单见同目录的 `UPSTREAM.md`。`env/Meltron` 子模块只作来源记录，不必初始化。

| 项 | 规定 |
|---|---|
| 线程 | 规则传 `{threads}`，`meltron.cores` 由 20 降为 4。线程数不改变结果 |
| 区间 | 半开。`start_bin = floor(start/r)·r`，`end_bin = ceil(end/r)·r`。`start < 0` 或 `end ≤ start` 时报错。坐标用双精度计算，写出时不含 `e+` |
| 检验数 | `--n-tests` 必填，取自 `*_screen.json`，即该比较、该尺度至少有一个有限 KNN p 的窗口数。检验数或区间数为 0 时只写表头 |
| 得分 | `max(0, 2mn/(m+n)·D²/ln10 − log10(n_tests))`，m、n 为去除 NA 后的数目，D 为单侧 KS 统计量。缺失过多时为 NA，不会出现 `Inf` |
| 终点核对 | Meltron 终点必须等于窗口终点。只有染色体末端窗口可以相差不到 1 个 bin |

统一使用渐近 KS 公式。原脚本在 `m·n < 10000` 时用精确算法，所以小区间的得分会有小差别。

**得分只是描述性过滤指标，不是有效 p 值**：KS 把嵌套尺度和重叠 bin 当成独立样本。列名因此由 `meltron_is_significant` 改为 `meltron_passes_filter`，阈值仍为 5.0。不得写"Meltron 显著"。

### 12.2 KNN 初筛 [规定]

```yaml
candidate_screen: {pvalue_threshold: 0.05, min_metrics: 1}   # 唯一来源
```

- 规则只在 `scripts/knn_screen.py` 的 `screen_mask` 中实现：5 个 KNN p 值里至少 `min_metrics` 个**严格小于** `pvalue_threshold` 即通过。NaN 不计入。列数不是 5 个，或 p 值超出 [0, 1]，都报错。
- `prepare_meltron_intervals.py` 与 `build_is_change_candidates.py` 使用同一函数，参数都由规则从 `candidate_screen` 传入。
- 通过初筛的窗口必须与 Meltron 表完全一致，否则抛 `ValueError`。原来的内连接会静默丢弃差异。
- 旧键 `is_change.raw_knn_pvalue_threshold` 和 `meltron.min_significant` 出现时报错，并指出新键。
- `knn_significant_heatmap.pvalue_threshold` 只控制绘图。

**原因**：窗口级 BH 有断崖。w25 约有 9.2 万个窗口，k=10,000 时，至少要有 184 个窗口同时达到最小 p 值，才会有窗口通过 0.05。301 个样本的 45,150 对比较中，24,061 对在五个尺度上全空 **[审计实测]**。

**代价**：`H1398_vs_L134` 的 w25 通过窗口由 3,101 个增至 22,502 个，占 24.5% **[审计实测]**。Gate 2 须记录合并候选区的基因组覆盖占比和中位长度，防止候选区过宽。位点级确证 FDR 尚未定案，不属于 1.1.1。

### 12.3 深度只用顺式接触 [规定]

**定义**：`cis_contacts` 是 raw 上三角计数之和，含主对角线，只计 `chrom(bin1) == chrom(bin2)` 的像素。

- **禁止**用全基因组 `.cool` 或 `.mcool` 的 `attrs["sum"]`，它包含跨染色体接触。单染色体 `.raw.cool` 只有顺式像素，26 条染色体相加即为全基因组顺式接触数。
- 抽稀时，一个样本的所有染色体用同一个概率 `p = D_target / D_genome`。

按统一口径得到的数值 **[审计实测]**：

| 数据 | 顺式接触（M） |
|---|---|
| 棉花 72 份单重复 | 242.1–548.6，中位 417.3 |
| 棉花 301 份合并样本 | 203.8–1,018.4，中位 369.4 |
| `H1398` / `L134` 合并 | 934.4 / 831.5，约为背景中位的 2.1 倍 |

301 份合并样本中有 231 份（76.7%）**浅于**背景中位。1.1.1 草案曾把合并样本的顺式加跨染色体总数与单重复的顺式数相比，得出相反结论，已更正。

### 12.4 公共深度 D* 与背景重算 [待定]

- 建议棉花 `D* = 300M` 顺式接触：36 个品系保留 32 个，6 个试点全部保留，`H1398_vs_L134` 剩 24 个校准对。
- 这个值**只用于棉花**。其他物种按物种或每 Mb 接触密度另定。
- **Home 确认 D* 之前不重算 `background_pool/`。** 确认后，等影响背景的代码全部冻结在同一提交，再直接在 D* 上重算一次。

### 12.5 外部样本登记

- 来源：`data/benchmark_external/MANIFEST.tsv`，109 行，36 个 `.mcool`，SHA-256 为
  `d18ee641549004381819e34cce90d8fa5a97967c7ad27056bc8395f2c686b0cb`。目录只读。
- `config/benchmark_sample_units.tsv` 新增 38 行：人 18、小鼠 4、果蝇 16。其中 `WT1`（GSM5224834）和 `SF1_del1`（GSM5224836）不在清单中，文件在 `data/benchmarks/12_drosophila_microc_batut2022/`。
- `library_ids` 用分号连接文件登记号，可与清单的 `accession` 列对应。同一登记号不会出现在两行。
- 单位按细胞系或基因型划分，包括全部文库：HCT116 的 UT 与 IAA 共用 `HCT116`；GM12878 的四个重复共用 `GM12878`。
- HCT116 UT 的 bio5、bio6 只有 600 万和 710 万顺式接触，登记只为防止泄漏，仍不可使用。

## 13. 1.1.2 的变更

均在任何工具运行真实数据之前确定。

### 13.1 E4 判定 [规定]

`gap_fails` 只看 `universe == tool_evaluable` 的行。`whole_genome` 是次要口径，不参与主要终点的失败判定。

### 13.2 结构域 ATA 的匹配背景 [规定]

| 项 | 规定 |
|---|---|
| 对照池 | 同染色体、可评估、不在当前调用集内的中性 TAD |
| 分层 | 染色体 × 长度五分位 × **调用矩阵** A 的 DS 五分位；不得用计分矩阵分层 |
| 补充 | 层内中性 TAD 少于 20 个时才补充等长窗口：20 kb 步长，中心距任何被调用的结构域至少 1 个结构域长度；窗口之间、窗口与层内 TAD 之间都不重叠 |
| 抽样 | 100 个；不足 100 个时放回抽样；不同对照少于 20 个时记为 `unmatched` |
| 输出 | `directed_minus_background`、`abs_minus_background`，5 Mb 区块自举 95% CI |

窗口互不重叠，是因为相邻 20 kb 的窗口几乎是同一个区域，不能算作不同对照。

### 13.3 DiffDomain 并列与结构域方向 [规定]

- 并列顺序：得分、原始 p、Tracy-Widom 统计量（降序）、坐标。统计量超过约 13.6 时 p 下溢为 0。
- DiffDomain 与 hicDifferentialTAD 的结构域方向取 `DS_B − DS_A` 的符号，只用调用矩阵。
- 边界轨道仍只取两个端点，各用自己的 `common_direction`，不补加结构域内部的边界。
- **注意**：A 中失去一个边界的 TAD 为 `weakened_in_B`；B 中合并而成的大 TAD 内部对比升高，为 `strengthened_in_B`。

### 13.4 CHESS 阈值 [规定]

阈值只来自外部 null 重复对：同物种、同方案、同深度、同窗口。每对先取分位数（SN 第 90、SSIM 第 10 百分位），再取各对的中位数。null 比较采用留一法。没有参考时该格记为 error。参考表由 `chess_adapter.py --reference-only` 生成。

### 13.5 chr19 单染色体深度比 [实测，只读]

全基因组统一概率抽稀后，chr19 的顺式深度比：

| 比较 | 全基因组原始比 | chr19 抽稀后 | ≤ 1.10 |
|---|---|---|---|
| UT bio1 vs IAA bio1 | 1.403 | 1.065 | 是 |
| UT bio2 vs IAA bio2 | 1.123 | 1.025 | 是 |
| UT bio1 vs UT bio2（null） | 1.430 | 1.315 | **否** |
| GM12878 bio3 vs bio5 | 1.055 | 1.217 | **否** |
| HFFc6 bio1 vs bio2 | 1.019 | 1.070 | 是 |

只跑 chr19 时，`hicDifferentialTAD` 在 HCT116 null 对上会记为 error。1.1.3 已改为逐染色体匹配（第 14 节）。

## 14. 1.1.3 的变更

所有者批准的试点启动设置。锁定时没有任何工具在基准数据上运行过，只读取了接触总数。

### 14.1 深度匹配范围 `depth_match_scope` [规定]

| 范围 | 用于 | 保留概率 | 深度比上限 |
|---|---|---|---|
| `per_chrom` | 只跑一条染色体（人 chr19 试点） | D_target / 该染色体顺式接触数 | 1.05，抽稀后复测，超出即停止 |
| `genome_wide` | 全基因组（果蝇，以及以后的全基因组运行） | D_target / 全基因组顺式接触数 | 1.10 |

`run_pilot.py` 与 `cis_depth.py` 默认自动选择，也可用 `--depth-match-scope` 指定。

### 14.2 共同深度与随机流 [规定]

- 同一试点臂的 `call_rep1`、`call_rep2`、`null` 和 CHESS 参考共用一个目标深度，否则 null 阈值不能转移。
- 人 chr19：12,047,421（UT bio2）。果蝇全基因组：194,401,551（WT1）。
- 随机流由（种子、文件名、染色体）决定。同一文库在每个比较中得到相同的抽稀矩阵。

### 14.3 CHESS 外部 null 参考 [规定]

- 人：`HFFc6 bio1 vs bio2`，抽稀到 HCT116 的共同深度。只有一对，无法估计对间差异。
- 果蝇：`Dfd_3Ins`、`Scr_DTE`、`AntpDTE1`。另外三对达不到共同深度的 1/1.10，不使用。

## 15. 1.1.4 的变更

本次修订发生在查看 1.1.3 试点结果之后。所有工具的判定阈值保持不变，原试点表保留报错记录。按修订规则，受影响的工具要重跑后才能使用其结果。

### 15.1 合入 Home 的三项实现 [规定]

| 项 | 实现 | 要点 |
|---|---|---|
| S7 | `scripts/thin_cool.py`、`rules/thin_extract.smk` | 棉花 D* = 300M 顺式接触。每个样本用一个保留概率，各染色体用独立随机流，抽稀后重新 ICE。默认关闭，启用时须显式给出目标深度 |
| S5-ext | `scripts/knn_background.py` 的 `depth_tier`、`support_tier` | 深度比 ρ 在 0.90–1.10 为 PASS，超出该区间但在 0.80–1.25 内为 CONDITIONAL。R 与 R_95 ≤ 1.5 为 PASS，超过 1.5 但 ≤ 2.5 为 CONDITIONAL。上述指标再越界为 FAIL。两样本深度比 > 1.10、joint_in_box < 0.90 或缺少深度表时至多为 CONDITIONAL。各项取最差等级 |
| S6 | `scripts/locus_fdr.py` | 每个可评估的 20 kb bin 按方向检验，未检出的单元取 p = 1 并保留在分母中。单折用 BH，双折由 `calibrate` 在读取查询前选定方法 |

棉花的 36 对原始重复中有 32 对达到 D*。`config/confirmatory_null_pairs.tsv` 列出 6 对调参样本和 26 对校准样本。排除 H1398 与 L134 后，该比较有 24 对可用于校准。背景池仍未重建，S5-ext 的界限在留出 null 评分前为暂定值。

S6 双折默认用 [adaFilter](https://doi.org/10.1214/21-AOS2139)。S6 中的 ρ 表示跨 null 对的相关性，取各对密集 |ΔBS| 轨道在共同 bin 上的 Spearman 相关系数中位数。伪双折遍历 B 个 null 对的全部 B × (B − 1) 个有序组合，每次用其余对校准，统计至少检出一个位点的组合比例 `f_pseudo`。只有第二折和它的零分布会在同方向上扩展到相邻一个 bin，因此交换顺序也要检验。

当 `ρ >= 0.25` 或 `f_pseudo > 0.10`，或任一诊断值未定义时，改对 max(p1, p2) 做 BH。校准对不足 21 对、留一检查未通过或缺少应有的校准对时，结果仅标为 provisional。S6 尚未完成实际校准，未用于试点结果。

### 15.2 DiffDomain 空对角线 [规定]

`diffdomain_py3` 0.2.2 的 `normDiffbyMeanSD` 对副对角线过滤后留下的空数组取最大值时会报错，导致 `dvsd multiple` 整批失败。

- 沿用独立临时目录、输入软链和源目录前后快照。对 A/B 并集内至少 10 个 bin 的区间去重，给 BED 补表头以保留首个区间，指定 `--hicnorm weight`。
- 先运行 `dvsd multiple`。只有本次调用的回溯包含上游 `normDiffbyMeanSD`，且最终异常为 `ValueError: zero-size array to reduction operation maximum which has no identity` 时，才由 `diffdomain_isolate.py` 用原上游函数逐域检验。
- 只有再次触发该错误的域记为 `pvalue = NaN`、`status = empty_subdiagonal_error`。上游原生缺失值单列为 `no_pvalue`，其他异常仍使该格失败。
- 对所有合法 p 值统一做一次 BH。p = 0 并列时按原始 Tracy–Widom 统计量降序排列。
- `parameters.json` 用 `total_domains` 记录达到长度要求的域数，用 `failed_domains` 和 `failed_domain_ids` 记录空副对角线异常的数量和编号。原生缺失值单独计入 `domains_without_p`。逐域状态写入 `*.domain_status.tsv`。
- 该格的耗时包含失败的第一次运行。

### 15.3 hicDifferentialTAD 单线程 [规定]

HiCExplorer 3.7.6 在 TAD 数少于线程数的染色体上降为单线程，却保留上一条染色体的结果缓冲区，可能重复输出旧行并丢掉其他行。适配器固定使用 `-t 1`，在 A、B 两个方向分别核对行数和区间坐标，再对两个方向合并做一次 BH。`parameters.json` 记录 `threads: 1` 和原因 `thread_workaround`。

## 16. 1.1.5 的变更

登记候选找峰器 `v3_ebmg_gls`，算法见 [EBMG-GLS v3 找峰器规格](ebmg_gls_peak_caller_spec.md)。默认仍为 v2；v2 和其他工具的检出、阈值与分数都没有改变，已有结果继续有效。

| 项 | 内容 |
|---|---|
| 主轨道 | `SNAP-HiC-Diff`，v3 位点表按 `locus_score` 排序，保留 `delta_bs` 作敏感性排序 |
| 强制消融 | `SNAP-HiC-Diff_1D`，ψ ≡ 1，按 `z_1d` 排序，不进入 Holm 家族和 min_N |
| 零参数 | 只来自外部调参对；查询自身重复和 S6 校准对都不能用 |
| S6 | v3 使用 `--score-column locus_score` 和 `dense-ebmg` |
| 曝光 | v3 在读过人 chr19 试点结果后设计，chr19 数值只作诊断 |
| 确认 | 棉花 D* = 300M 校准对和小鼠 dRAD21 Micro-C，都尚未运行 |

小鼠 dRAD21 这一关目前受阻：GSE178982 没有重复矩阵，v3 因此没有零参数。判定规则须由负责人在首次运行前确认。

## 17. 1.1.6 的变更

v2 和其他工具的默认设置、检出、阈值与分数都没有改变。本版没有运行真实数据。

### 17.1 v3 确认方案 [规定]

第 16 节的确认草案作废，以契约 `v3_confirmation` 和 [找峰器规格第 12 节](ebmg_gls_peak_caller_spec.md) 为准：

- 关口 A 用棉花（$D^*$ = 300M，全基因组），关口 B 用人 HCT116 RAD21 的 21 条常染色体，排除 chr19。
- 替换 v2 和保留 ψ 各有一条事先锁定的判定规则。
- 小鼠 dRAD21 改为投稿前的外部重复，不阻塞 v3 的确认。

### 17.2 缺陷修复 [规定]

| 位置 | 问题 | 现在的做法 |
|---|---|---|
| `ebmg_gls_caller.py` | ICE 剔除 bin 的 IS 值进入邻近 bin 的侧翼 | 拟合和打分前设为缺失，剔除区间写入运行记录 |
| `locus_fdr.py` | 不核对校准与查询的门控和零参数 | 写入校准 JSON，不一致时拒绝 |
| `verify_locus_heatmap_provenance.py` | v3 报告缺少代码哈希也能通过 | 必须与当前代码一致，并核对原始表、注释表和运行记录 |
| `benchmark/runner.py` | 工具退出后可能留下子进程 | 命令结束后终止整个进程组 |

`run_pilot.py` 改用 `code_provenance.py` 记录提交号，因此可在没有 git 的计算节点上运行。

## 18. 1.1.7 的变更

在 v3 首次运行于关口 A、B 数据之前写定。代码、检出和分数都没有改变。

- 双折合并方式 [规定]：替换 v2 的条件 1 和 B2 逐折判定；保留 ψ 的条件 2 取双折平均，并要求单折不退步；E3 取双折平均并联合重抽区块。细则见契约 `v3_confirmation.fold_aggregation` 和找峰器规格第 12 节。
- B2 的 `A1_auprc` 条件由“高于 v2”收紧为“≥ v2 + 0.03”。
- 登记人的 3 个调参零对照：`config/human_tuning_null_pairs.tsv`。棉花的 `config/confirmatory_null_pairs.tsv` 不变。

## 19. 1.2.0 的变更

在 v3.1 首次运行于真实数据之前写定。v2、v3 和其他工具的代码、检出和分数都没有改变，默认仍为 v2。

- 登记找峰器 `v3_1_1d`：沿用 v3 `1d_only` 的峰和分数，删除 ICE 缺口旁的峰，默认调用门槛由外部 tuning 零对照定标。细则见 `v3_1_1d_spec.md`。
- 锁定 `v3_1_validation`：门 R（HCT116，已曝光，仅回归）、U1（K562 和 HAP1 的 null）、U2（mESC CTCF-AID，只用 chr2）。
- 棉花的校准对、调参对和 `H1398_vs_L134` 标为 `pending_mainline_qc`；S6 推迟到 v3.2。
- 所有工具的 top_K 仍从 `called_default` 取，`operating_sets()` 不变；`locus_fdr.py` 从不读取 `called_default`。

## 20. 1.2.1 的变更

在任何 v3.1 的 `null_params.v3_1.json`、差异调用表或 `verdict.tsv` 出现之前批准。门 R 作业 `43881009` 停在样本对准入，小鼠作业 `43880545` 只构建了矩阵。找峰器的常数没有改变，v2、v3 和其他工具的检出、阈值与分数也没有改变，默认仍为 v2。

- 样本对 QC 改用 ICE 均衡接触计算 $P(s)$，`max_decay_log2` 由 0.50 改为 0.65；null 重复对与 tuning 对同样要通过。公式、审计数值和曝光说明见 `v3_1_1d_spec.md` 6.2 节。
- 门 U2 在 chr2 上分两臂：`primary_deep`（13,537,913 个顺式接触）决定结果，`aux_lowdepth`（4,239,281）只作低深度辅助验证。
- 登记跨方法豁免 `U2_G1E_INSITU_TO_NORA_DILUTION_V1_2_1`，只用于门 U2。没有豁免编号时，方法不同仍会报错。
- `config/benchmark_sample_units.tsv` 新增 8 个小鼠文库，小鼠共 12 个；G1E-ER4 按细胞周期时相分为 3 个单元。
- 人类门的默认输出目录改为 `outputs/v3_1_human_v1_2_1/`，`outputs/v3_1_human/` 原样保留。

## 21. 1.2.2 的变更

在任何 v3.1 的零参数、差异调用表或 `verdict.tsv` 出现之前批准，此前也没有按 1.2.1 提交过门作业。找峰器的常数、通过条件和各工具的检出都没有改变，默认仍为 v2。

- A1_auprc 对全部同分组整组计分，包括没有候选峰的 $-\infty$ 组；旧公式以 `A1_auprc_legacy` 并列报告，不参与判定。公式见 `v3_1_1d_spec.md` 5.1 节。v1.1.6 归档中的 A1 都是旧公式的值。
- 门 U2 的 CHESS 参考对改为登记的 `G1E-ER4_midG1`。
- `cis_depth.py` 先查深度比再均衡，`depth.json` 最后写入，失败时不留矩阵；留出矩阵使用前必须通过核对。
- 跨方法豁免只接受已登记的编号、物种和方向。
- 门作业的并行进程数与线程数之积不超过申请核数；两个 shell 驱动脚本提交的作业都按每核 5000 MB 申请内存。

## 22. 1.2.3 的变更

三个门按 1.2.2 首次提交后因技术错误中止，本次修订在任何 v3.1 的零参数、差异调用表或 `verdict.tsv` 出现之前批准。找峰器的常数、通过条件和 QC 上限都没有改变，默认仍为 v2。

- `pair_id` 为 `null` 时是样本对名称；读取样本名或样本对名时不得把 `null`、`NA` 转成缺失值。
- `validate_knn_background.py` 增加 `--background-mode`。`knn` 模式仍要求有效行不少于 1,000；`global_null` 模式要求有效行大于 0。审计 JSON 增加 `background_mode`、`valid_rows`、`below_knn_floor` 和 `empirical_p_resolution`。
- 门 U1 的 ICE 上限为 5,000 次；预检仍不收敛时，全部 10 个样本统一排除 chr9 和 chr22。
- 门 U2 只运行 `primary_deep`；`aux_lowdepth` 因 `NAN_WEIGHT_GROWTH` 维持 `qc_blocked`，不重跑。
- 门 U1 和 U2 提交前要有同一 commit 的预检记录。新输出目录为 `outputs/v3_1_human_v1_2_3/` 和 `outputs/v3_1_u2_mouse_v1_2_3/`。

## 23. 1.2.4 的变更

门 U1 在 KNN 步骤中止后，主人在三个门都未解盲时批准本次修订。找峰器的常数、通过条件和 QC 上限都没有改变，默认仍为 v2。登记全文见 `DECISIONS.md`。

- `rules/knn_empirical_pvalue.smk` 在 `depth_matching.enabled` 为真时传入 `--downsampled-background`。此时不完整背景行超过 20% 只记录比例，不中止；标准运行仍按 20% 上限报 `BACKGROUND_FAIL`。`knn_empirical_pvalue.downsampled_background` 可以显式指定开或关。
- `knn` 模式的行数和样本对数下限不变；`global_null` 模式仍只要求至少一行完整背景（第 22 节）。
- 门 U1 只补跑 `U1_meltron` 和 `U1_gate`，写入 `outputs/v3_1_human_v1_2_4/`。其余上游结果取自 1.2.3 的两个目录，这两个目录只读，沿用的文件以 SHA-256 绑定。

## 24. 1.3.0 的变更

本次修订在任何 v3.2 的零参数、$\tau$、阈值或调用出现之前锁定。门 R、U1 和 U2 `chr2` 此时已经解盲，因此只作开发集。默认仍为 v2，已冻结的结果不改。全文见 `v3_2_adaptive_spec.md`，主人的决定见 `DECISIONS.md`。

- 新增 `--caller-mode v3_2_adaptive`：双侧有效 bin 掩膜的 IS，加上每个通道一个噪声倍率 $\tau$。
- `convert_cool_to_cworld.py` 增加 `--mask-mode`，默认 `legacy_zero_nan`，输出逐字节不变。v3.2 只接受 `bilateral_valid_mask`，由 `pair_masked_is.py` 按样本对生成。
- 结果状态增加 `qc_blocked`。被拦截的样本对没有调用表，不能当作零调用，也不能从分母中去掉。
- R5 中期望数小于 5 的格子改用精确泊松检验，Holm 族固定为该门全部此类格子，包括零命中的格子。
- CHESS 和 `hictkpy` 启动前检查 `TMPDIR`；计算节点作业使用自己的临时目录。

## 25. 1.4.0 的变更

本次修订在看过 1.3.0 的开发集结果（M0–M3）之后提出，在任何 M4–M6 的结果出现之前锁定。门 R、U1 和 U2 `chr2` 都是已曝光的开发集，在这些数据上通过不算确认。全部通过条件不变，默认仍为 v2。公式和理由见 `v3_2_adaptive_spec.md` 第 9 节，主人的决定见 `DECISIONS.md`。

- $\tau$ 可改由二阶差分估计，查询和参考的处理相同。
- 静默差分的下限按参与评估的基因组比例折算，最低 500 个；全基因组仍为 2,000 个。没有登记基因组长度的物种报 `ERROR[GENOME_SIZE]`。
- 每个绝缘菱形按有效像素做方差校正；有效像素占比低于 0.64 的菱形被屏蔽。
- `ebmg_v32_caller.py fit-null` 必须写明 `--variant`；参数文件的格式版本改为 2，旧文件不能读取。
- 开发运行增加 M4、M5 和 M6，输出到 `outputs/v3_2_dev_v1_4_0/`。`outputs/v3_2_dev_v1_3_0/` 封存。
- `v32_dev.py` 只从最后一条异常信息读取拦截原因，不再误收回溯中的源代码行。

## 26. 1.5.0 的变更

提交 `3f451a1` 的独立审计发现两处 P0 和两处 P1 缺陷。本次修复在任何 M4–M6 的结果出现之前锁定，全部通过条件不变，默认仍为 v2。细节见 `v3_2_adaptive_spec.md` 第 10 节。

- 低有效占比的菱形先从两个样本的 IS 中去掉，再计算 BS、占比和峰顶状态。
- 定标、查询和评估适配器使用同一个保护函数；失去分数的 bin 及其平滑半径内的 bin 不可调用，原因为 `LOW_VALID_FRACTION`。
- 参数文件的格式版本改为 3，旧文件不能读取。
- 零调用率同时报告可调用分母和基线分母；各组的真值集合必须相同，否则报 `ERROR[TRUTH_SET]`。
- 增加两项只报告、不判定的诊断：噪声自相关和缺口富集的来源。
- M1–M3 从 `outputs/v3_2_dev_v1_3_0` 只读复用，任何哈希不符都报 `ERROR[ARCHIVE]`。只运行 M4–M6，输出到 `outputs/v3_2_dev_v1_5_0/`。
