# Locus heatmap redesign: example approval followed by full batch

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 更新 H1398_vs_L134 的全部 locus figure；先展示图 2 区间的一张真实样例，经用户看图认可后，再批量生成其余 figure。

**Architecture:** 单区间入口与现有 Snakemake 批次入口共用数据读取、gap 分类、轨道选择及渲染器。样例入口只选择真实 locus 并提供显式 viewport；批量保持原 locus 身份、区间和分批方式。沿用已修复的计算节点隔离、每染色体缓存、来源校验、manifest 和恢复机制。

**Tech Stack:** Python、NumPy、Pandas、SciPy、Cooler、Matplotlib、Snakemake、Donau；使用现有环境，禁止安装或升级共享环境。

**Status:** 出图、验收和说明文档完成。最终样式 `1b05353` 已应用到全部1572 loci/32批，1572PNG+1572PDF逐文件解码及全量来源/布局核对通过。旧两处长方形输出的6288张PNG/PDF已按核实清单删除，科学输入和来源记录保留。Wiki记录已保存并推送、待服务器汇总；Hindsight服务写入失败，摘要已保留待写回，不影响绘图交付。

**2026-10-29 用户最终修订（优先于下文历史步骤）：** IS(H1398/L134)用虚线 `#66D3C0` / `#3C4252`，ΔIS用实线 `#fb8500`；边界对应配色，仅样本名，轨道高度0.3→0.225英寸（8:1）；上边界行不显示坐标，下边界行和IS的基因组横轴仅显示起点、中点、终点。科学计算不变。旧长方形热图按核实清单删除PNG/PDF，保留科学输入、来源表、manifest与日志。批准原文和样例绑定见 `evidence/visual-approval.md`。

## Global Constraints

- 规范：`docs/superpowers/specs/2026-10-29-locus-heatmap-redesign.md`。
- 分支 `feat/rearrangement-locus-heatmap`，工作树 `/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.claude/worktrees/determined-rosalind-d44a46`。
- 所有 Python、测试、数值诊断、Snakemake DAG、绘图及图像解码通过 Donau 计算节点执行。
- 样例 `HC04_A05:[71040000,71340000)`、4 kb、75×75，原 point_bp=71136000；原 region_id=343、rank_within_region=2。原事件 71136000–71140000 不改写。
- 批量仍为 H1398_vs_L134 的完整 primary 清单；最后已验收为 1572 loci / 32 batches，执行前核实实际清单，不能硬编码文件数代替清单核对。
- 正常批量沿用各事件两侧 300000 bp 的 context 和完整 bin 裁剪；样例固定 viewport 不进入生产配置。
- 原样本 H1398/L134；前三列保留真实缺失，Fill 起填补 <=3 连续 gap，>3 保留；按完整样本染色体先判长度后裁剪。主滑窗默认阈值仍为 2。
- Raw 保持全基因组 CPM 分母，样例也传全部 26 条染色体 raw Coolers；Ln(O/E)、robust Z-score、Gaussian、Diff 的既有定义保留，Diff=filled_L134−filled_H1398。
- 真实有限 Ln(O/E)=0 是有效来源；缺失占位零不是来源；无有效来源则保留 NaN。最近邻加权距离不变。
- 12 个处理热图及 1 个 Diff 均为 1:1；Diff 上排，IS 下排；12 个边界小面板按最终用户修订为 8:1。
- 每样本 raw/balanced × 4/8/20 kb 全纳入；完整包含时保留细分辨率中心，相同中心只画一次；同分辨率不同中心及仅部分重叠保留。
- IS 窗口 32000 bp；原数值和 bin 起点坐标，ΔIS=L134−H1398；NA 断线。
- SOURCE 与旧 `tmp/locus-heatmap-repair-20261028` 的科学输入、表格与来源记录只读；用户授权删除的旧长方形 PNG/PDF 单独清单核实后删除并记录。新输出按 example/production 隔离，样例不得放进生产 prune 根目录。
- 用户看图确认之前，仅生成指定真实单样例；允许合成数据测试，不运行真实多位点/全量绘图。
- 单 worker 1 CPU、数值线程均为 1、驱动 2 CPU、最多 2 workers；运行前查队列和节点，依据实测峰值调整，不能靠盲增内存解决输入展开问题。
- 提交只包括代码、测试、文档；图片、PDF、临时数据和原始结果不进入 Git。

## 已核实的依据与纠偏

1. `scripts/sliding_window.py::_build_2d_gap_masks` 当前 <=2 可填、>=3 保留；plotter 的 HARD_GAP_BINS 未使用。
2. `_gap_bin_mask` 先裁窗口，存在把跨边缘长 gap 误判为短段的可能；A/B 独立，只有 Diff 用长 gap 并集。
3. `_draw` 的 aspect=auto 及 Diff 跨两行是现有矩形布局的直接原因；白色边界十字线不是 gap。
4. 十二个 per-resolution 边界 BED 均非空，均包含全部 26 条染色体。balanced 已有边界结果；较早上游域文件为空仅作为历史追溯限制记录，不据此移除 balanced 或重跑鉴定。
5. 两样本各 26 个 CWorld manifest 的 32000 条目均指向非空 bedGraph；A05 每份约 1.28 MB。复用 converter 的 manifest_bedgraph 和 convert_bedgraph_to_meltron。执行时验证与合并 IS TSV 的 32 kb 值一致。
6. 现有代码保证 stable locus_id、Raw 全基因组分母、上游隔离、失败批次诊断和 owner-only 修复；本轮必须保留。
7. CodeGraph 本会话多次有界请求超时，已使用直接源码回退，不重建索引。

## 文件和职责

所有相对路径均相对于上述工作树。

| 文件 | 职责 |
|---|---|
| `scripts/sliding_window.py` | 提取一维 gap run 分类，保留旧调用默认阈值 |
| `scripts/plot_locus_heatmap.py` | 共用装配、真实来源填补、显式 viewport、共用渲染及批次入口 |
| 新 `scripts/locus_heatmap_tracks.py` | 边界读取/细分辨率优先、IS manifest 读取/对齐、轨道输入指纹 |
| `scripts/locus_heatmap_config.py` | 绘图阈值、IS 窗口、固定布局版本的类型校验 |
| `scripts/locus_heatmap_workflow.py` | 有效配置中的来源映射和 CLI 类型转换 |
| `rules/locus_heatmap.smk` | 声明新增输入及 helper，保持专用下游 DAG |
| `scripts/locus_heatmap_common.py`、`scripts/audit_locus_heatmaps.py` | 记录并校验新轨道内容及布局合同，拒绝旧图冒充新版 |
| 新 `scripts/render_locus_heatmap_example.py` | 薄样例入口：选真实行、指定 viewport、调用同一 plotter |
| `test/locus_heatmap/test_plot_locus_heatmap.py`、新 `test_locus_heatmap_tracks.py`、新 `test_locus_heatmap_redesign.py` | 数值、轨道、布局与入口一致性测试 |
| 现有 config/workflow/isolation/audit/repair 测试 | 新输入失效、增量恢复和源目录保护回归 |
| `config/config.yaml`、`docs/locus-heatmaps.md` | 显式参数及用户运行说明 |

不另写样例专用填补算法或渲染器。无需改变正常 scanner 的分批和 primary 选择。

## 执行环境与统一测试命令

执行阶段先在登录节点设置并查资源，以下变量只用于本任务：

```bash
REPO=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.claude/worktrees/determined-rosalind-d44a46
SOURCE=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.worktrees/is-tad-boundary-annotation/results
STAGE="$REPO/tmp/locus-heatmap-layout-v2-20261029"
cd "$REPO"
dnode | head -n 20
dqueue
mkdir -p "$STAGE/jobs" "$STAGE/logs" "$STAGE/evidence"
```

在执行阶段创建 `STAGE/jobs/tests.sh`，不是在登录节点直接运行 pytest：

```bash
#!/bin/bash
set -euo pipefail
export PATH=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.snakemake/conda/59271960b794774df1c934b1e7affef8_/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd /share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.claude/worktrees/determined-rosalind-d44a46
hostname
/usr/bin/time -v python -m pytest -q -p no:cacheprovider "$@"
```

每次测试提交不同日志名；运行期间冻结被测源文件，不边跑边改：

```bash
chmod +x "$STAGE/jobs/tests.sh"
dsub -q arm -aa -R 'cpu=1' -n heatmap_v2_tests \
  -o "$STAGE/logs/tests_%J.out" bash "$STAGE/jobs/tests.sh" \
  test/locus_heatmap/test_locus_heatmap_redesign.py
```

提交返回的真实 job ID 写入任务记录，再用 `djob` 查询；pytest 退出码和调度器 SUCCEEDED 分别确认。各任务红/绿循环均使用上述提交方法，替换末尾测试文件/用例名。

---

### Task 1: 全染色体 gap 分类与绘图填补

**Files:** Modify `scripts/sliding_window.py`, `scripts/plot_locus_heatmap.py`; Create `test/locus_heatmap/test_locus_heatmap_redesign.py`; extend `test/locus_heatmap/test_plot_locus_heatmap.py`.

**Interfaces:**
- `classify_gap_bins(gap_bin_mask, *, max_fill_bins=2) -> (short_1d, hard_1d)`，两条等长 bool ndarray。
- `BatchCache.gap_classes(path, chrom, chrom_size, resolution, max_fill_bins) -> (short_1d, hard_1d)`，缓存完整样本染色体分类，再由 caller 裁切。
- `fill_gaps_classified(ln_oe, short_bins, hard_bins) -> ndarray`，仅新绘图路径使用；旧 `fill_gaps_vectorized` 默认参考兼容路径不变。
- `build_panels(ln_oe, gap_mask, sigma, *, gap_classes=None)`，有分类时调用新填补；返回原有 filled/zscore/gaussian 三元组。

- [x] **Step 1: 写失败测试并在计算节点确认失败。** 核心测试内容：

```python
import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import sliding_window as sliding
import plot_locus_heatmap as plot


def test_three_bins_fill_but_clipped_four_bins_stay_hard():
    full = np.zeros(16, dtype=bool)
    full[1:4] = True
    full[8:12] = True
    short, hard = sliding.classify_gap_bins(full, max_fill_bins=3)
    assert short[1:4].all() and not hard[1:4].any()
    assert hard[8:12].all() and not short[8:12].any()
    old_short, old_hard = sliding.classify_gap_bins(full)
    assert old_hard[1:4].all() and not old_short[1:4].any()
    for lo, hi in ((9, 16), (0, 10)):
        matrix = np.full((hi-lo, hi-lo), 0.5)
        filled = plot.fill_gaps_classified(matrix, short[lo:hi], hard[lo:hi])
        assert np.isnan(filled[hard[lo:hi], :]).all()
        assert np.isnan(filled[:, hard[lo:hi]]).all()


def test_real_zero_source_is_valid_but_missing_is_not_zero():
    empty = np.full((8, 8), np.nan)
    off = np.zeros(8, dtype=bool)
    assert np.isnan(plot.fill_gaps_classified(empty, off, off)).all()
    empty[0, 7] = 0.0
    actual = plot.fill_gaps_classified(empty, off, off)
    assert actual[0, 4] == 0.0
    assert np.isnan(np.diag(actual)).all()
```

追加 parametrized 用例：1/2/3/4 bins；短长交叉；左右截断；不同样本相邻短 gap 不被 union 成长 gap；±inf/负值/真实零；唯一来源在对角带；乱序重复 TSV；非法/off-grid 坐标；较短共同视窗之外仍延续的该样本 gap。

- [x] **Step 2: 提取一维分类，旧二维 helper 复用默认 2。** 核心实现：

```python
def classify_gap_bins(gap_bin_mask, *, max_fill_bins=2):
    mask = np.asarray(gap_bin_mask, dtype=bool)
    if mask.ndim != 1 or isinstance(max_fill_bins, bool) or not isinstance(max_fill_bins, int) or max_fill_bins < 0:
        raise ValueError('invalid gap mask or max_fill_bins')
    short = np.zeros(mask.size, dtype=bool)
    hard = np.zeros(mask.size, dtype=bool)
    edges = np.diff(np.r_[False, mask, False].astype(np.int8))
    for start, end in zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)):
        (short if end - start <= max_fill_bins else hard)[start:end] = True
    return short, hard


def _build_2d_gap_masks(gap_bin_mask, n):
    if len(gap_bin_mask) != n:
        raise ValueError('gap mask length mismatch')
    short, hard = classify_gap_bins(gap_bin_mask)
    return short[:, None] | short[None, :], hard[:, None] | hard[None, :]
```

`BatchCache.gap_classes` 读取该样本整条染色体的 gap TSV：验证 chrom/bin_start/bin_end、去重、按 resolution 建一维 bool mask；长度为该样本 chrom_size 的 ceil bins，不能用两样本共同最短长度。缺文件报错，合法空表返回全 False。缓存跟随 `_release_chromosomes_other_than` 释放；不创建整染色体二维矩阵。

- [x] **Step 3: 实现显式来源掩码的绘图填补，保持原距离函数。** 核心实现：

```python
def fill_gaps_classified(ln_oe, short_bins, hard_bins):
    values = np.asarray(ln_oe, dtype=float)
    n = len(short_bins)
    if values.shape != (n, n) or len(hard_bins) != n:
        raise ValueError('classified gap grid mismatch')
    short_bins = np.asarray(short_bins, dtype=bool)
    hard_bins = np.asarray(hard_bins, dtype=bool)
    if np.any(short_bins & hard_bins):
        raise ValueError('short and hard gap bins overlap')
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
```

`build_panels` 的 Z/Gaussian 代码保持既有公式，只替换 filled 的来源分支。删除未使用的 HARD_GAP_BINS。新装配用同一份 clipped classification 做 Fill 及缺失诊断；Delta 直接对双方 finite filled 值相减，不能再局部重判 gap。

- [x] **Step 4: 绿测。** 用统一 Donau 测试脚本运行 `test/locus_heatmap/test_locus_heatmap_redesign.py test/locus_heatmap/test_plot_locus_heatmap.py`；当前共享 helper 的既有回归也在后者。原默认路径和非平局加权距离回归须通过。记录实际结果，不能把计划测试数量当作通过数量。
- [x] **Step 5: 提交。** `git add scripts/sliding_window.py scripts/plot_locus_heatmap.py test/locus_heatmap/test_locus_heatmap_redesign.py test/locus_heatmap/test_plot_locus_heatmap.py`；`git commit -m 'fix: classify plotting gaps before viewport clipping'`。

### Task 2: 全分辨率边界轨道、IS 对齐和输入指纹

**Files:** Create `scripts/locus_heatmap_tracks.py`, `test/locus_heatmap/test_locus_heatmap_tracks.py`.

**Interfaces:**
- `read_boundary_files(paths_by_signal_resolution, sample) -> DataFrame`，列为 sample/chrom/start/end/resolution/signal/row_key/input_path/line_number。
- `select_boundary_centers(records) -> (centers, audit)`，输入单样本单染色体；centers 包含 center_bp、resolution、source_keys；audit 每输入行有 retained、reason、replaced_by。
- `read_is(manifest, chrom, window_bp, resolution) -> Series`，index 为 bin-start，值为原 IS。
- `align_is(a, b, starts) -> DataFrame`，index 为完整 starts，列 a/b/delta。
- `track_source_paths(source, sample_a, sample_b, chroms, window_bp) -> dict[str, str]`，键包括样本、分辨率、signal、chrom 和来源种类；包括12 BED、52 manifest、52个选中 bedGraph。
- `track_inputs_sha256(paths) -> str`，对排序后的 `(key, canonical path, content sha256)` 做 canonical JSON sha256；plotter 与 auditor 共用。
- `TrackCache.for_locus(chrom, start, end) -> dict`，返回 `boundaries_a/b`（centers 表）、`is`（align 后表）、边界 audit。每批实例化一次；边界只读一次并按 chrom 索引，IS 只缓存当前染色体。

- [x] **Step 1: 写失败测试，在计算节点确认失败。**

```python
def test_boundary_containment_keeps_all_fine_centers():
    import pandas as pd
    from locus_heatmap_tracks import select_boundary_centers
    records = pd.DataFrame([
        ('coarse', 0, 40, 20, 'raw'),
        ('fine1', 8, 16, 4, 'raw'),
        ('fine1_bal', 8, 16, 4, 'balanced'),
        ('fine2', 24, 32, 4, 'raw'),
        ('partial', 28, 44, 8, 'balanced'),
    ], columns=['row_key', 'start', 'end', 'resolution', 'signal'])
    records['chrom'] = 'chr1'
    records['sample'] = 'sample1'
    centers, audit = select_boundary_centers(records)
    assert centers.center_bp.tolist() == [12, 28, 36]
    assert not audit.set_index('row_key').loc['coarse', 'retained']


def test_is_alignment_keeps_holes_and_difference_direction():
    import numpy as np
    import pandas as pd
    from locus_heatmap_tracks import align_is
    a = pd.Series([1.0, 3.0], index=[0, 8000])
    b = pd.Series([4.0, 5.0], index=[0, 4000])
    actual = align_is(a, b, np.arange(0, 12000, 4000))
    assert actual.loc[0, 'delta'] == 3.0
    assert np.isnan(actual.loc[4000, 'a'])
    assert np.isnan(actual.loc[4000, 'delta'])
    assert np.isnan(actual.loc[8000, 'delta'])
```

补充同分辨率近邻不同中心、同中心不同 signal、三级包含、端点刚好接触、同位置来自另一染色体/样本不得互相抑制、右端中心恰等于 end 不显示、合法空边界/缺文件/非法行区分。

- [x] **Step 2: 按原始区间实现边界选择。** 每条 coarse 仅与 resolution 更小的原始 records 比较；使用按 start 排序的 numpy 数组及 searchsorted 取 `[coarse.start, coarse.end)` 候选，然后筛 `fine.end <= coarse.end`。有候选则记录 `reason='contains_finer'` 和所有细 row_key；没有则保留。选择完成后对 center 分组去重，代表 resolution 取最细、source_keys 排序聚合，audit 仍保留所有原始行。不要先按显示窗口裁边界端点，不做 overlap connected-component 合并。所有选择都在样本与染色体内完成。

边界解析逐行使用六列 BED 合同：三坐标列、boundary_id、resolution、n_source_boundaries。验证整数、start>=0、end>start、resolution 与所声明文件一致，sample/signal 通过显式路径映射绑定；row_key 使用 signal/resolution/真实文件行号，避免不同文件中重复 boundary_id 冲突。

- [x] **Step 3: 复用 converter、严格对齐 IS、构建轻量缓存。**

```python
from pathlib import Path
import numpy as np
import pandas as pd
from convert_cworld_IS_to_meltron_IS import manifest_bedgraph, convert_bedgraph_to_meltron


def read_is(manifest, chrom, window_bp, resolution):
    path = manifest_bedgraph(Path(manifest), window_bp)
    frame = convert_bedgraph_to_meltron(path, window_bp, resolution)
    if frame.empty or not frame['chrom'].eq(chrom).all() or frame['viewpoint'].duplicated().any():
        raise ValueError(f'invalid IS grid: {path}')
    result = pd.to_numeric(frame.set_index('viewpoint')['IS'], errors='raise').astype(float)
    return result.where(np.isfinite(result)).sort_index()


def align_is(a, b, starts):
    frame = pd.DataFrame({'a': a.reindex(starts), 'b': b.reindex(starts)}, index=starts)
    frame = frame.where(np.isfinite(frame))
    frame['delta'] = frame['b'] - frame['a']
    return frame
```

`TrackCache` 按 `(sample, chrom, window, resolution)` 缓存；切换 chrom 释放旧 IS，保留轻量边界索引。不要重新计算 IS，不加载其他九个窗口。`track_source_paths` 用既有 manifest 解析真实文件名，不根据 `is32001` 文件名猜测窗口。

- [x] **Step 4: 实现共同指纹并绿测。** 文件内容哈希流式读取；缺文件失败；同内容不同命名映射不混淆。测试改变一个 boundary、manifest 或 bedGraph 的内容均改变 fingerprint，相同内容顺序变化不改变。完成全部 tracks tests。
- [x] **Step 5: 提交。** `git add scripts/locus_heatmap_tracks.py test/locus_heatmap/test_locus_heatmap_tracks.py`；`git commit -m 'feat: add multiresolution boundary and insulation tracks'`。

### Task 3: 一套渲染器实现用户草图

**Files:** Modify `scripts/plot_locus_heatmap.py`, `test/locus_heatmap/test_plot_locus_heatmap.py`, `test/locus_heatmap/test_locus_heatmap_redesign.py`.

**Interfaces:**
- `render_locus` 保持现有参数位置，新增 keyword-only `tracks=None`；v2 必须提供轨道，缺失报错而不是悄悄画旧版。
- `layout_axes(figure) -> dict`，heatmaps 为 2×6，delta/is 各1，boundaries 为2×6，colorbars 为7。
- `geometry_report(figure, axes) -> dict`，实际 canvas.draw 后输出 axes 的物理宽高比和上下/左右范围，用于内置断言及样例报告。
- `_draw` 使用 equal aspect、正方形 box，只画 point 的竖线；不在热图内画 TAD 区间端点。

- [x] **Step 1: 写布局失败测试。** 更新旧“point spans both axes”要求为只有真实 point 的竖线；替换旧 Diff 跨行断言。用 `_save` 截获真实 figure，并执行下列实际几何检查，不能只检查 aspect 属性：

```python
def assert_geometry(figure, axes):
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    heatmaps = [ax for row in axes['heatmaps'] for ax in row] + [axes['delta']]
    boundaries = [ax for row in axes['boundaries'] for ax in row]
    assert len(heatmaps) == 13 and len(boundaries) == 12
    for ax in heatmaps:
        box = ax.get_window_extent(renderer)
        assert box.width / box.height == pytest.approx(1.0, abs=1e-3)
    for ax in boundaries:
        box = ax.get_window_extent(renderer)
        assert box.width / box.height == pytest.approx(8.0, abs=1e-3)
    assert axes['delta'].get_position().y0 > axes['is'].get_position().y1
    for column in range(6):
        for row in range(2):
            assert axes['boundaries'][row][column].get_position().x0 == pytest.approx(
                axes['heatmaps'][row][column].get_position().x0)
```

- [x] **Step 2: 使用固定物理尺寸分配各轴。** 避免 constrained_layout 或 colorbar 自动挤压轴；版面以英寸定义，转换为 figure fraction。可用以下完整布局内核，render_locus 使用返回的轴：

```python
def layout_axes(figure):
    width, height = figure.get_size_inches()
    panel, gutter = 1.8, 0.18
    def axis(column, y, h):
        return figure.add_axes([(0.85 + column * (panel + gutter)) / width,
                                y / height, panel / width, h / height])
    return {
        'heatmaps': [[axis(c, y, panel) for c in range(6)] for y in (3.55, 1.45)],
        'delta': axis(6, 3.55, panel),
        'is': axis(6, 1.45, panel),
        'boundaries': [[axis(c, y, panel / 8) for c in range(6)] for y in (0.91, 0.43)],
        'colorbars': [axis(c, 5.52, 0.08) for c in range(7)],
    }
```

figure 大小采用 `(15.10, 6.35)` 英寸（初版为 14.75 英寸宽，真实样例复核后增加右侧留白）；各面板物理位置、尺寸及上述比值不变。IS 纵轴刻度置于右侧，标签完全在数据面板之外且位于画布之内；标题位于色条上方、总标题在顶部；正文、图例和样本名不覆盖数据面板。若目视发现间距问题可调整布局常数，但保留全部比值和对齐断言。

- [x] **Step 3: 接入列循环、边界轨道和三条 IS 曲线。** 继续复用 shared_norm，使每列 H1398/L134 使用同一 norm；Diff 使用原 delta_percentiles。`_draw` 只需如下点线/几何逻辑替换，矩阵 extent 和 cmap 保留：

```python
axis.set_aspect('equal', adjustable='box')
axis.set_box_aspect(1)
if point_bp is not None:
    axis.axvline(point_bp, color=POINT_COLOUR, linestyle='--', linewidth=0.8)
```

两边界轨道分别绘制所属样本 `center_bp` 竖线；六列重复同一套 centers；所有轴 xlim 一致，仅最下面边界行显示kb坐标，起点、中点、终点三个刻度。最终IS样式为 a/b 虚线 `#66D3C0` / `#3C4252`，delta 实线 `#fb8500`，原数组不变；边界使用对应样本色，仅样本名标签。零基线浅灰，图例使用真实样本名。标题 `IS (32 kb)`、`Diff: L134 − H1398`，Diff 阶段在图注写 `filled Ln(O/E)`；空 IS 显示“no finite IS”并在诊断中标记，空边界显示空轨道。点线在 IS 也保留。不能把 `tracks=None` 当合法空数据。

保存前执行 geometry_report 和断言；`_save` 原子写入与异常关闭图对象的保证保留。把旧无边界交叉线测试调整为点线+轨道分别检查；验证所有图对象在成功/失败后关闭。

- [x] **Step 4: 绿测。** 同时验证共享 norm、signed 零中心、实际样本名、IS 方向、只有点竖线、全部坐标一致和缺失数据标签。使用合成输入完成 PNG/PDF，不生成额外真实 locus 图。
- [x] **Step 5: 提交。** 只提交上述 renderer 和测试，message `feat: render square heatmaps with boundary and IS tracks`。

### Task 4: 样例和生产接入同一装配与审计合同

**Files:** Modify config/workflow/common/plotter/auditor/rules；Create `scripts/render_locus_heatmap_example.py`；extend config/workflow/isolation/audit/repair tests；update `docs/locus-heatmaps.md`.

**Interfaces:**
- `assemble_panels(..., cache=None, *, viewport=None)`，viewport 为 `(start, end)`；None 继续调用 locus_interval。
- `LocusHeatmapSettings` 添加 `max_fill_gap_bins=3`、`is_window_bp=32000`、`layout_version='tracks_v2'`；配置中显式给出同值，严格验证 int 非 bool、IS 窗口为 resolution 整数倍、支持 layout 版本。
- effective config 添加 `track_source_paths` 映射、`gap_run_scope='chromosome'`、`fill_source_policy='finite_observed'`、`boundary_selection='full_containment_finest_center'`；所有 rendering 参数进入 config hash。
- manifest 添加 `track_inputs_sha256`、`layout_version`；auditor 用相同模块计算预期值，旧表缺这些列按缺失/待修复处理，不放行。
- plotter CLI 增加 `--viewport START END`，仅在所选 batch 恰好一行时接受，校验数值、bin 对齐、共同染色体范围及 point 在内；生产 rule 不传此参数。
- 样例 CLI：`--config --source-outdir --output-outdir --comparison --chrom --start --end --region-id --rank`，只允许唯一真实 primary 行，输出路径限定在 example 根。

- [x] **Step 1: 写失败集成测试。** 使用原真实 Cooler 合成 fixture，增加三染色体轨道数据，其中至少一个 locus 在 chr2；检查显式 viewport 与默认批次复用后的同区间逐数组一致、cached/uncached 相同、全 genome Raw 分母不因 locus 选择变化。用缺 BED/manifest/IS 失败、合法无边界成功、旧 manifest 拒收作为不同用例。

- [x] **Step 2: 接入 viewport 和完整分类。** 在 assemble_panels 的原 interval 行替换为：

```python
if viewport is None:
    start, end = locus_interval(pd.Series(locus), settings, {chrom: size})
else:
    start, end = viewport
    if not (isinstance(start, int) and isinstance(end, int)
            and 0 <= start < end <= size
            and start % settings.resolution == end % settings.resolution == 0):
        raise ValueError('invalid explicit viewport')
```

保留 max_bins、point、grid 及 coverage 现有校验。main 的 `sample_sizes` 传入 `inputs['sample_sizes']`；两样本分别按自身 chrom_size 取完整分类，然后切 `[start//resolution:end//resolution]`；把分类传给 build_panels。Delta 直接 `np.where(np.isfinite(filled_a) & np.isfinite(filled_b), filled_b-filled_a, np.nan)`。返回 diagnostics 包含 gap runs、stage nonfinite counts、原始稀疏缺失及对角排除数量，类别可能重叠，不宣称简单相加等于总数。

为避免丢失缺失来源，给 `_raw_block`、`_iced_block`、`_densify_ln_oe` 增加 keyword-only `diagnostics=None` 可选字典，在屏蔽前记录 nonpositive/nonfinite/稀疏未存储数量；iced 同时记录该视窗非有限 weight bins。维持原 ndarray 返回类型，不重复读取整块矩阵。assembled 返回的 diagnostics 用普通 Python int/list，避免 JSON 写入 numpy 类型失败。

- [x] **Step 3: 新增依赖、缓存和 manifest 指纹。** `effective_heatmap_config` 根据 SOURCE/sample/chrom/window 构造固定来源映射；不可从只含 unified 的恢复目录拿 per-resolution BED。`normalize_heatmap_cli` 添加两个整数键，layout 字符串保持原样。

`plot_locus_heatmap_batch` 的 input 添加全部 `track_source_paths.values()` 及 tracks/converter helper。保留 unified/provenance 用于既有点分类来源校验；新 per-resolution tracks 的显示选择不改变原 point_state。main 每批只计算一次新轨道指纹并创建 TrackCache，每 locus 取视窗轨道交给同一 render_locus。auditor 每次运行只计算一次预期轨道指纹，逐行比较；content 被替换但 mtime 没变也不能通过。

- [x] **Step 4: 实现薄样例入口。** 先用现有 load_primary 读取真实表，按 comparison/chrom/region_id/rank 唯一选择；调用 build_batches 给该行生成 example 根下的路径。保留所有科学列，不能改 event_start/end 来得到目标视窗。使用全 chroms 构建 raw/iced/oe/gaps 参数，复用 plotter.main，唯一差异为一行 batches.tsv 和 `--viewport 71040000 71340000`。样例 script 不调用批量 driver，也不运行生产 prune。使用该次 render 返回诊断保存 example evidence。

- [x] **Step 5: 计算节点做隔离 DAG/恢复绿测。** 验证新增 BED/IS、阈值或布局版本变化会使 owning batches 重绘；旧 manifest 被拒收；相同配置 no-op；删除单图仅修复所属 batch；无任何上游 gap/TAD/IS 规则或 80-thread 子任务被展开。合成三染色体 fixture 运行实际 Snakemake；真实数据只允许 read-only preflight/DAG，此时还不启动任何真实多位点绘图。
- [x] **Step 6: 提交。** 对照任务文件表逐个 git add，只提交本任务改动；message `feat: share redesigned rendering across example and batch workflows`。

### Task 5: 真实单样例、诊断、展示与用户验收

**Files:** 运行产物位于 `tmp/locus-heatmap-layout-v2-20261029/example/`、`evidence/`、`jobs/`；代码只用 Tasks 1–4 的共同实现。`docs/locus-heatmaps.md` 记入真实调用方式。

**Interfaces:** 消费原 task6-postfix-real-config.yaml、只读 SOURCE 与原兼容性报告；产出一对 PNG/PDF、真实诊断、源映射与内容指纹、几何报告、作业日志。不会启动生产批次。

- [x] **Step 1: 计算节点预检并生成本轮配置。** 从 `tmp/locus-heatmap-repair-20261028/evidence/task6-postfix-real-config.yaml` 深拷贝；保留 SOURCE、26 chroms、原 unified 恢复表及 provenance report；只更新本轮 output root 和绘图参数。输出 `STAGE/evidence/config.yaml`。preflight 校验全部新来源，并把选中 32 kb bedGraph 用现有 converter 转换后，与合并 IS TSV 的 32 kb 子集按 `(chrom, viewpoint)` 完整排序比较，NA 相等；总表采用 chunksize 分块，只用于这次来源比对。若不一致，报告具体坐标，先解决来源，不能静默选一个继续。

配置修改的完整内核如下（只能在提交的计算作业内执行）：

```python
from pathlib import Path
import yaml
repo = Path('/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.claude/worktrees/determined-rosalind-d44a46')
stage = repo / 'tmp/locus-heatmap-layout-v2-20261029'
config = yaml.safe_load((repo / 'tmp/locus-heatmap-repair-20261028/evidence/task6-postfix-real-config.yaml').read_text())
config['outdir'] = str(stage / 'production/results')
config['locus_heatmap'].update(max_fill_gap_bins=3, is_window_bp=32000, layout_version='tracks_v2')
(stage / 'evidence/config.yaml').write_text(yaml.safe_dump(config, sort_keys=False))
```

- [x] **Step 2: 跑相关回归再提交唯一真实样例作业。** Tasks 1–4 变更冻结后跑 `test/locus_heatmap` 及受影响 shared gap 测试；此前 387 passed 属于旧版本，不作为本轮验证。样例脚本使用统一 science 环境与线程设置，其真正执行的命令：

```bash
python scripts/render_locus_heatmap_example.py \
  --config tmp/locus-heatmap-layout-v2-20261029/evidence/config.yaml \
  --source-outdir /share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.worktrees/is-tad-boundary-annotation/results \
  --output-outdir tmp/locus-heatmap-layout-v2-20261029/example/results \
  --comparison H1398_vs_L134 --chrom HC04_A05 \
  --start 71040000 --end 71340000 --region-id 343 --rank 2
```

记录真实 dsub ID、node、exit、MEM_MAX 和耗时；不将提交成功写成出图成功。

- [x] **Step 3: 解码及科学验收。** 在计算节点用现有 Pillow `.load()` 及 PyMuPDF 打开并栅格化 PDF。检查 75×75、13 个相同 extents 的方形热图、12 个最终8:1轨道、点线71136000、全部新来源指纹、真实样本名及三条 IS。输出 H1398/L134 的完整原始 gap runs 和填补前后缺失分类，回答本区间到底有多少长 gap；比较 max_fill=2 与3的数组差异只作数值诊断，不额外渲染真实图。

- [x] **Step 4: 展示实际 PNG，附 PDF 与简短诊断。** 控制代理打开 PNG 和 PDF 栅格检查文字/图例/对齐；必要时修布局并重新测试、重出同一区间。给用户的验收对象必须是实际图片，不是计划、mockup 或测试截图。

- [x] **Step 5: 用户看图认可后记录批准。** `STAGE/evidence/visual-approval.md` 已记录真实用户批准、已检阅 v3 的 PNG/PDF 哈希、最终样式 commit1b05353 及重绘后的哈希、科学参数和轨道指纹。用户明确授权完成列出的细节后直接批量；最终样式已内部核验，无需再次请求批准。

### Task 6: 获准后完整批量重绘和验收

**Prerequisite:** 已满足。Task5 的实际图片获用户认可，用户明确授权完成最终细节后直接批量；最终细节已通过验证。

**Files:** `STAGE/production/results/` 全新输出；`STAGE/evidence/` 验收记录；现有 cluster driver、auditor 与修复入口复用。

**Interfaces:** 输入已批准 renderer/params/track fingerprint 及完整 primary 清单；输出每 locus PNG/PDF、批次 manifests、audit/decode/资源报告和最终文档。

- [x] **Step 1: 批量预览与清单核对。** 40741584 preview、40741611 来源身份核对通过；实际1572 loci/32 batches/26 chromosomes，原始12项身份和事件字段逐行一致，实际生产 batches.tsv 与独立生成清单逐字节相等。仅下游绘图链；example固定viewport不进入生产，旧图、样例图和生产新图为独立根。

- [x] **Step 2: 首批资源验收。** 40741645的50个locus通过来源审计40741706和逐文件解码40741657；1CPU、169秒、1604MB。使用正常事件context，未使用样例固定viewport或复制样例图片。

该计算节点脚本使用与 Task 6 Step 3 相同的环境设置、cwd，再执行如下命令；共享环境已在 Task 5 验证，不创建环境：

```bash
export CONDA_OFFLINE=true
snakemake --snakefile Snakefile.locus_heatmap \
  --executor cluster-generic --use-conda \
  --conda-prefix /share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.snakemake/conda \
  --local-cores 1 --cores 1 --jobs 2 --latency-wait 180 --keep-going \
  --configfile tmp/locus-heatmap-layout-v2-20261029/evidence/config.yaml \
  --config outdir=tmp/locus-heatmap-layout-v2-20261029/production/results \
    locus_heatmap_source_outdir=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.worktrees/is-tad-boundary-annotation/results \
  --cluster-generic-submit-cmd 'bash config/dsub_submit.sh {threads} {rulename}' \
  --cluster-generic-status-cmd 'bash config/dsub_status.sh' \
  --cluster-generic-cancel-cmd dkill --cluster-generic-cancel-nargs 1 \
  -- tmp/locus-heatmap-layout-v2-20261029/production/results/multiscale/r4000/H1398_vs_L134/is_change/locus_heatmaps/batch_b0000.manifest.tsv
```

- [x] **Step 3: 增量完成全量。** 驱动40741728成功（agent-ARM-04，退出0，3282秒），增量完成剩余31批，保留首批。全部32个绘图worker均退出0，1CPU，峰值1046–1660MB。实际使用的生产dsub入口如下：

```bash
#!/bin/bash
set -euo pipefail
export PATH=/share/home/xhhuang24/biosoft/miniconda3/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd /share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.claude/worktrees/determined-rosalind-d44a46
hostname
/usr/bin/time -v bash scripts/cluster/run_locus_heatmaps.dsub \
  H1398_vs_L134 \
  /share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.worktrees/is-tad-boundary-annotation/results \
  tmp/locus-heatmap-layout-v2-20261029/production/results \
  tmp/locus-heatmap-layout-v2-20261029/evidence/config.yaml render
```

用 `dsub -q arm -aa -R 'cpu=2'` 提交该驱动，日志用 %J；worker 最多2并行。失败定位真实日志再修复，重试仅影响所属 batch；不得因为看见内存报错就展开上游或无依据增核。

- [x] **Step 4: 全量验收。** 实际1572唯一loci/32批/26染色体，全量审计1572ok，无失败/缺失/异常路径。40742050完整读取1572PNG并栅格化1572PDF，零错误。40742048核对全部1572条诊断：13个1:1热图、12个8:1轨道、原点和显示区间；每批Raw全基因组总量一致。控制代理实际检查10张生产PNG（五类状态、多个染色体、长gap、最长788kb及染色体末端裁剪）和生产PDF栅格，均正常。

- [x] **Step 5: 增量机制复核与交付。** Task4已通过合成fixture的所属批次修复/no-op/清理范围回归；本轮真实全量只读审计通过，prune保留3144张新图、删除0。40741732按预先完整哈希清单删除两处旧长方形PNG/PDF共6288张、7608297508字节，保留manifest及科学来源；原保护基线只出现这些删除和64个直接父目录元数据变化。40742047对删除后的544项保护基线复核unchanged=true、differences={}。大文件采用元数据观察，选定小文本采用内容哈希；不宣称全量大文件重新哈希。balanced现有边界全部使用，历史上游追溯限制仍单独保留。
- [x] **Step 6: 收尾文档及记忆写回状态。** docs/locus-heatmaps.md、规范、计划和运行记录已更新。Wiki客户端record返回saved，sync返回pushed（95a57ca36df96181e2f5c005f19198df5778afea），对应输入仍在unapplied_handoffs，明确为待服务器汇总。Hindsight MCP返回isError，未声称入队或保存成功；库外摘要保留于 `.superpowers/sdd/wiki-redesign-production-payload.json`。未修复或绕过此前损坏的共享记忆数据库。只提交说明文件，图片和临时数据不进入Git。

## 计划自检和执行方式

- [x] 覆盖最终全量目标；单样例只作为验收阶段。
- [x] 所有科学计算在 Donau；没有登录节点 Python/测试命令。
- [x] gap 边缘、真实零来源、样本独立、边界多来源、IS 对齐与缺失都有具体验证。
- [x] 显式 viewport 与生产 interval 分离，Raw 分母保持全基因组。
- [x] 新轨道进入输入依赖与内容指纹；新旧结果隔离，包含 owner-only repair/no-op 回归。
- [x] balanced 已有结果纳入；历史上游缺口不被当作“未鉴定”。
- [x] Task 5 后的用户实际看图批准是 Task 6 的必要条件。

推荐沿用前轮的子代理执行：每次一个实现任务，分别做规范符合性与代码质量审查；依赖未完成前不并行修改同一文件。若用户选择当前会话串行执行，则按 executing-plans 执行相同任务和验收门槛。无论执行方式如何，不绕过 Task 5 的看图批准。

## 2026-10-29 执行证据（持续更新）

- Task 1：`3e5c71d`，122 项测试通过（Donau 40739169）；独立规范/质量审查通过。
- Task 2：`784f740`，6 个包含多项边缘情况的测试通过（40739298）；独立规范/质量审查通过。
- Task 3：`88f566f`、`c45a351`，修复审查发现的全缺失面板坐标/点线问题后，126 项相关测试通过（40739391），独立复审通过。
- SOURCE 数值核查：40739146，两样本各 574282 个 32 kb IS bin 与合并表逐坐标、含 NA 精确相等；12 份边界 BED 均覆盖全部 26 染色体。
- 目标区间矩阵核查：40739266，H1398 有两个单 bin QC gap，L134 无；Fill/Z/Gaussian/Diff 在对角排除带外无剩余缺失。尚未以此声称新版图片正确。
- 原有输入/结果观察基线：40739410，记录 6832 个选定文件/目录项；图像和大文件按元数据观察，小文本按内容哈希观察。
- 按需轨道缓存实测：40739442，真实区间准备从约 116 秒降至约 8 秒；中心、完整选择明细、IS、来源指纹与优化前相等。该优化已随 Task 4 集成并通过审查。
- 全部 52 份 gap 输入的完整染色体坐标/末端校验通过（40739438）。
- Task 4：`99ebc5c` 完整相关测试 301 项通过（40739712，586 MB）；审查发现的相对路径依赖匹配问题由 `fe63239` 修复，38 项覆盖测试通过（40739908，550 MB）。最终代码复审通过。完整测试属于修复前集成版本，最终路径修复由上述定向验证覆盖，未声称重复运行了完整套件。
- Task 5 初版：40739990 绘图成功（agent-ARM-39，退出 0，43 秒，1120 MB）；40740004 解码成功，40740003 受保护数据比较通过。控制代理实际查看 PNG/PDF 栅格后发现 IS 刻度标签压到相邻 Gaussian 热图，未交用户验收。
- Task 5 第二版：`95c7413` 标签右移通过 19 项测试（40740051）及独立复审；40740080 实际重绘成功（44 秒，1120 MB），40740084 解码、40740083 受保护数据比较通过。实际图片复核发现刻度与 IS 右边框相交，继续增加画布右侧留白，不改变面板位置或科学数据。旧版图片及验收记录分别归档于 `evidence/v1`、`evidence/v2`。
- Task 5 最终样例：`1931706` 增加右侧留白，19 项测试（40740112）及独立复审通过。40740122 实际绘图成功（agent-ARM-39，38 秒，1127 MB，退出 0）；40740127 PNG/PDF 解码成功，40740126 6832 项受保护数据比较通过。实际输出为 4530×1905 PNG 和单页 PDF；控制代理查看两种输出后，已展示给用户并发出看图验收问题。
- v3样例PNG SHA256 `9b305c855cde352d6278eb3760ab179ae66e795d9a0627ab52d9fd3765247ada`；PDF SHA256 `4ac65b266f77e7ed8687089d0010756957429e15705f7306e0bc1ac43a2e6cea`。科学数据及来源指纹与前两版一致。用户随后认可整体布局并授权完成最后细节后直接批量；v3已归档到 `evidence/v3/`。
- 最终样式 `1b05353`：25项定向测试通过40741569，独立审查无发现；实际样例重绘40741612成功（39秒，1127MB），解码40741623通过，控制代理检查PNG及PDF栅格。当前样例仍在 `tmp/locus-heatmap-layout-v2-20261029/example/results/b0000/H1398_vs_L134_region_343_locus_2.png`（PDF同名）；PNG SHA256 `b0b5a8a49cfa971aa356ab9b0778af18b42b0989128afaf95dea06d5c8f58718`，PDF SHA256 `04047fa78f56464693f102ea44c14becfc44967be1ddf29595758a8d9cc929d9`。
- Task6首批：40741624驱动、40741645绘图worker均成功；worker1CPU、169秒、MEM_MAX1604MB。40741657逐文件解码50对PNG/PDF通过；40741706来源审计50ok、无缺失/错误。全量增量驱动40741728已提交，完成与全量验收仍待核实。
- Task6最终验收：40741728成功，完整32批/1572loci。40742050完整解码1572PNG+1572PDF（357秒，1254MB），40742048全量几何/坐标/归一化诊断、40742047输入保护、40742049资源汇总均成功；全部worker退出0，峰值1046–1660MB。全量audit1572ok、prune保留3144删除0；控制代理已检查代表PNG及PDF。科学输入与保留来源记录未发现异常变化。
- 旧图清理：40741732成功，按完整哈希清单删除两处旧PNG/PDF共6288个、7608297508字节；仅预期删除和64个父目录元数据变化，无额外删除或输入变化。详情见本轮 `evidence/old-rectangular-cleanup-receipt.json` 和 `old-rectangular-cleanup-verification.json`。
