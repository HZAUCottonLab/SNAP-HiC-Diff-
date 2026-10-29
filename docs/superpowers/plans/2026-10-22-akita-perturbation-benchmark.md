# Akita 扰动基准（300 位点）实施计划

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 在 chr1 上用 Akita 模拟 300 个位点、4 类 TAD 重排，用现有 SNAP-HiC-Diff 流程检测，产出每类每尺度的 precision/recall/F1 与效应量分层曲线。

**Architecture:** 全部新增代码只存在于 `akita_perturb/`，`rules/` 与 `Snakefile` 不引入任何 Akita 分支。Akita 输出的是 log2(O/E)，本计划把它还原成**整数计数**再交给流程：`count = C · E(d) · 2^log2OE`，`E(d)=1/d`。流水线随后自行 ICE、自行求期望，得到 `ln(O/E) = ln C + ln2 · log2(O/E)`——只差常数，而下游 robust z-score 会消掉它。已实测：还原后流水线的 ln(O/E) 与 Akita 原始值的 Pearson 为 **+0.914**，拟合斜率 **0.657**（理论 ln2 = 0.693）。

**Tech Stack:** Python 3.11（numpy / pandas / cooler / pysam）、TensorFlow 2.15 + basenji（隔离 venv）、Snakemake 8.30、hictk v2.2.0。

**Spec:** 本文件即设计文档；模型与几何事实见 `akita_perturb/README.md`。

## 执行状态（2026-10-30，按实际证据更新）

| 任务 | 状态 | 已核验证据 |
|---|---|---|
| 1：计数还原 | 修复与验收完成 | 203项Akita测试及独立复审通过；40749020原指定pilot的raw Pearson 0.914186、detrended 0.938937、delta 0.969267，均通过原门槛 |
| 2：300位点模拟 | 新版本计数已生成并验收 | 40749020成功：2452文件全部hictk/覆盖/坐标/hash检查通过，300identity矩阵对一致，未预测像素非零计数为0；旧来源保留不变 |
| 3：配置生成 | 新版本完成 | support_v2的2452样本、1226比较与五尺度配置已生成；40749026在计算节点预检通过，使用私有manifest与工作流状态 |
| 4：20位点试跑 | 修正版完成并验收 | 40749036与40751786均成功；166样本、83比较、五尺度415份指标及实际输入hash通过；含共享全量转换的总耗时2h49m10s，不能乘15外推 |
| 5：300位点窗口指标 | 前240位点上游完成，其余60位点运行中 | 已完成的pilot与40751850合计产出批次0–11的4910份非空指标；批次11于06:53:29完成，用时53m53s，随后进入批次12提取。数值与来源独立验收仍只覆盖首20位点，40751856随后核验全6130份指标及2452个实际输入矩阵来源 |
| 6：金标与背景 | 新金标验收完成，背景待重建 | 40750154成功：626份金标、1572区域、21份为空；来源hash/坐标/阈值检查通过，五尺度背景等待全量窗口指标。额外只读来源一致性核查已通过40761218的28项验证与独立复核，尚未对正式背景执行 |
| 7：最终检测与评测 | 前240位点绝缘信号已验收，最终评分待依赖 | 40755980、40756364、40756662、40756871、40757138、40761095均成功：六组互不重叠，合计1484个样本、十个IS距离共3799040行通过来源/几何/数值与NA一致性审计；40755996已确认首80位点独立目录可复用。最终40751874保留全量验收40751856与六个IS作业的成功依赖；全量检测与评分仍待生成 |
| 8：文档与收尾 | 部分完成 | 命令、限制与证据已补充；最终下游结果、耗时与解读待验收后写入 |

详细证据与运行记录见 [续跑记录](2026-10-29-akita-continuation-progress.md)。
40761095于06:30:32成功完成第201–240位点的IS（124组比较、248样本）；
预检40761009及独立复核通过，最终作业的七项成功依赖已核验。该组634880行与
205840个NA值通过计算节点审计，父代理核验当前产物hash。
全量IS证据汇总器已通过40761331的28项验证与独立复核，将在最终作业后核对七组回执、
1852样本和当前文件hash；正式汇总尚未执行，实际流程是否复用仍须另查最终日志。
模型来源检查确认1226份原始sidecar均为HFF，
且与恢复回执hash一致；原始推理未保存权重digest，当前权重hash不倒推为历史证明。
下文保留原设计步骤和预计数量；实际CTCF motif掩蔽（机器键`ctcf_delete`，等长N替换）只在26个位点有合格motif，
因此实际计分类比较为626组，而非预计900组。原四张表保留，另加两张独立的
最终候选区域评分表。P值与命中率曲线解释为受影响窗口富集，不作为后验FDR校准证明。
原步骤中的历史测试编写顺序不根据现有绿灯倒推补记；完成状态以当前产物和明确验收证据为准。

## Global Constraints

- **不得修改** `Snakefile`、`rules/*.smk`、`scripts/` 下任何文件来实现 Akita 支持。`akita_perturb/` 只能通过配置文件与 manifest 驱动现有流程。
- Akita 权重固定为 `akita_perturb/weights/model_best_v1.h5`（v1, 2019），细胞系固定 `HFF`（索引 0）。
- 分辨率固定 **4096 bp**：Akita 原生 2048 bp，2×2 块**取均值**粗化；求和的会把场放大四倍。
- `tad.resolutions` 固定 `[4096, 8192, 20480]`，`convert.resolutions` 必须包含 4096。
  **Task 4 实测修正**：粗层级必须是 4096 的整数倍，因为 `cooler zoomify` 由基础矩阵逐级 coarsen，无法整除的层级会被拒绝
  （`Resolution 20000 cannot be derived from the base resolutions: {4096}`）。原计划的 20000/100000 是 4000 基准下的 5×/25×，
  移植到 4096 后即 20480/102400。`convert.resolutions` 因此是 `[4096, 8192, 20480, 102400]`。
- 计数还原常数 `C = 1e6`；距离期望 `E(d) = 1/d`（d 以 bin 计，diagonal offset 2 以内不定义）。
- 还原后的计数必须是**整数**（`np.rint(...).astype(np.int64)`），因为 `hictk load` 默认拒绝浮点。
- 300 个位点全部位于 chr1，间隔 822,434 bp，窗口 1,048,576 bp，起始位置 `2,000,000 + k·822,434`；相邻位点重叠 226,142 bp，覆盖不留空隙。
- 正常运行保留 `.snakemake/locks`，由 Snakemake 拒绝冲突的运行。只有确认持锁进程及其调度作业均已终止后，才可按明确的陈旧锁恢复步骤处理；不得自动删除锁。`hictk --threads` 最小为 2，因此 `snakemake -j 1` 会让所有 extract 作业失败。
- 登录节点只做检查与编排；全部科学计算、测试和工作流运行通过 Donau 提交到计算节点，依据实时资源选择并发数。
- 提交信息结尾固定 `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`。

## Review Focus

1. **还原后的计数在 ICE 后被过度平滑** — 使用者会以为流水线看到的就是 Akita 的图。必须有一条测试钉住"还原再平衡后的 ln(O/E) 与原始 log2(O/E) 的 Pearson ≥ 0.85"，低于此值说明重建公式坏了。
2. **`E(d)=1/d` 在长距离处产生 0 计数** — d 很大时 `1/d` 下溢取整成 0，这些像素会被 ICE 当作缺失。必须测试断言"除对角带外不存在整行为 0 的 bin"。
3. **恒等对照被误当作正例** — 恒等对照的 MSE 恒为 0，若混进正例统计会把 recall 拉低。评测脚本必须按 `perturbation` 列分组，identity 只进假阳性统计。
4. **pseudo-coordinate 与真实坐标混用** — 不同位点的窗口网格必须一致才能比较；位点若用绝对坐标，窗口 ID 会错位。必须测试"两个不同位点写出的 cool 的 bins 表完全相同"。
5. **`-j 1` 触发 hictk 线程下限** — 使用者会看到全部 extract 失败并以为是数据问题。计划中所有 pipeline 调用固定 `-j 2` 以上，并在 README 写明原因。

---

## 任务依赖概览

```
Task 1 (计数还原 + 测试)
    ├─> Task 2 (位点选择与批量模拟)
    │        └─> Task 3 (manifest / pairs / config 生成)
    │                    └─> Task 4 (20 位点试运行，测吞吐)
    │                                ├─> Task 5 (300 位点正式运行)
    │                                └─> Task 6 (金标推导)
    │                                            └─> Task 7 (评测与四张表)
    └─> Task 8 (文档与清理)
```

Task 1 独立；Task 2 依赖 1；Task 3 依赖 2；Task 4 依赖 3；Task 5、6 依赖 4；Task 7 依赖 5 与 6；Task 8 依赖全部。

---

### Task 1: 计数还原模块

**Files:**
- Create: `akita_perturb/scripts/reconstruct_counts.py`
- Create: `akita_perturb/scripts/check_roundtrip.py`
- Modify: `akita_perturb/scripts/write_cool.py`
- Test: `akita_perturb/tests/test_reconstruct_counts.py`

**Interfaces:**
- Consumes: `write_cool(mat, chrom, chrom_offset, out_path, bin_size=4096)` 已有实现。
- Produces:
  - `reconstruct_counts(log2_oe: np.ndarray, c: float = 1e6) -> np.ndarray` — 返回 int64 对称矩阵，对角线为 0。
  - `write_counts_cool(counts: np.ndarray, out_path: str, bin_size: int = 4096) -> str`

- [ ] **Step 1: 写失败测试**

```python
import numpy as np
from akita_perturb.scripts.reconstruct_counts import reconstruct_counts

def test_reconstruct_counts_roundtrip():
    n = 40
    rng = np.random.default_rng(0)
    log2oe = rng.uniform(-1.0, 1.0, size=(n, n))
    log2oe = (log2oe + log2oe.T) / 2
    counts = reconstruct_counts(log2oe)
    assert counts.dtype == np.int64
    assert np.array_equal(counts, counts.T)
    assert (counts >= 0).all()
    assert (np.diag(counts) == 0).all()

def test_every_offdiag_bin_has_data():
    n = 400
    log2oe = np.zeros((n, n))
    counts = reconstruct_counts(log2oe)
    row_sums = counts.sum(axis=1)
    assert (row_sums > 0).all(), "a bin with no pixels breaks ICE"
```

- [ ] **Step 2: 运行确认失败**

Run: `akita_perturb/.venv/bin/python -m pytest akita_perturb/tests/test_reconstruct_counts.py -v`
Expected: FAIL `ModuleNotFoundError`

- [ ] **Step 3: 实现**

`reconstruct_counts` 按 `count = C · (1/d) · 2^log2oe` 计算，`np.rint` 取整、`np.int64` 存；对角线带 `d <= 1` 置 0。行和为 0 的 bin 用最小非零值回填，保证 ICE 不会看到空 bin。

- [ ] **Step 4: 运行确认通过**

Run: `akita_perturb/.venv/bin/python -m pytest akita_perturb/tests/test_reconstruct_counts.py -v`
Expected: 2 passed

- [ ] **Step 5: 端到端验证（回归巡检）**

对已存在的 `akita_perturb/results/pilot/ctcf_insert.ctrl.cool` 做还原、写 cool、`hictk balance ice`，再算与原始 log2(O/E) 的 Pearson。
Run: `akita_perturb/.venv/bin/python akita_perturb/scripts/check_roundtrip.py --cool akita_perturb/results/pilot/ctcf_insert.ctrl.cool`
Expected: `pearson >= 0.85`（实测基线 0.914）

- [ ] **Step 6: Commit**

```bash
git add akita_perturb/scripts/reconstruct_counts.py akita_perturb/scripts/check_roundtrip.py akita_perturb/tests/test_reconstruct_counts.py
git commit -m "feat(akita): reconstruct integer counts from predicted log2(O/E)"
```

---

### Task 2: 300 位点批量模拟

**Files:**
- Create: `akita_perturb/scripts/select_loci.py`
- Create: `akita_perturb/scripts/batch_simulate.py`
- Test: `akita_perturb/tests/test_select_loci.py`

**Interfaces:**
- Consumes: `simulate.simulate_region(chrom, start, length, perturb, out, ..., model=None, fa=None, motif=None)`；`Akita`、`read_meme`。
- Produces:
  - `select_loci(n: int = 300, chrom: str = "chr1", length: int = 1_048_576, start: int = 2_000_000) -> pd.DataFrame`，列 `locus_id, chrom, start, end, spacing`
  - `batch_simulate(loci: pd.DataFrame, classes: list[str], out_dir: str, balance_correct: int = 3) -> pd.DataFrame`，列 `locus_id, perturbation, arm, cool_uri`
  - **`cool_uri` 必须指向计数域 cool**：`simulate_region` 产出的是 log2(O/E)，`batch_simulate` 在写盘前必须调用 Task 1 的 `reconstruct_counts` 与 `write_counts_cool` 转换。流水线没有 Akita 分支，拿到 log2 值会直接坏掉。

- [ ] **Step 1: 写失败测试**

```python
from akita_perturb.scripts.select_loci import select_loci

def test_loci_cover_chr1_without_overrun():
    df = select_loci(n=300)
    assert len(df) == 300
    assert df["start"].is_monotonic_increasing
    assert df["end"].max() <= 248_956_422

def test_consecutive_loci_are_contiguous_or_overlapping():
    # 300 loci of 1,048,576 bp cannot tile 249 Mb without overlapping:
    # spacing is 822,434 bp, so neighbours overlap by 226,142 bp.
    # What must hold is NO GAP -- every base of chr1 is covered at least once.
    df = select_loci(n=300)
    gaps = df["start"].iloc[1:].to_numpy() - df["end"].iloc[:-1].to_numpy()
    assert (gaps <= 0).all(), "a positive gap leaves chr1 uncovered"

def test_no_locus_overruns_chr1():
    df = select_loci(n=300)
    assert (df["end"] <= 248_956_422).all()
```

- [ ] **Step 2: 运行确认失败**

Run: `akita_perturb/.venv/bin/python -m pytest akita_perturb/tests/test_select_loci.py -v`
Expected: FAIL `ModuleNotFoundError`

- [ ] **Step 3: 实现**

`spacing = (chr1_len - length) // (n - 1)`，起始 `2_000_000 + k·spacing`。`batch_simulate` 在**单进程内**加载一次模型、一次 FASTA、一次 motif，然后按位点 × 类别循环，控制图每个位点只算一次并复用于所有类别（同一序列、同一窗口切分）。

- [ ] **Step 4: 运行确认通过**

Run: `akita_perturb/.venv/bin/python -m pytest akita_perturb/tests/test_select_loci.py -v`
Expected: 4 passed

- [ ] **Step 4b: 断言输出在计数域**

```python
def test_batch_output_is_counts_not_log_ratio(tmp_path):
    # A log2(O/E) map has negative pixels by definition; integer counts never do.
    for cool in batch_simulate(select_loci(n=1), ["ctcf_insert"], str(tmp_path)).cool_uri:
        px = cooler.Cooler(cool).pixels()[:]["count"]
        assert px.dtype.kind in "iu", f"{cool} holds {px.dtype}, not integer counts"
        assert (px >= 0).all()
```

- [ ] **Step 5: 小样本实跑**

Run: `akita_perturb/.venv/bin/python akita_perturb/scripts/batch_simulate.py --n-loci 3 --classes identity,ctcf_insert`
Expected: 6 个 `.cool`（3 位点 × 2 类 × ctrl/pert），每个 `hictk validate` 通过

- [ ] **Step 6: Commit**

```bash
git add akita_perturb/scripts/select_loci.py akita_perturb/scripts/batch_simulate.py akita_perturb/tests/test_select_loci.py
git commit -m "feat(akita): select 300 chr1 loci and batch-simulate four perturbation classes"
```

---

### Task 3: manifest、pairs 与配置生成

**Files:**
- Create: `akita_perturb/scripts/make_bench_configs.py`
- Create: `akita_perturb/config/bench.yaml`（由脚本生成）
- Create: `akita_perturb/config/bench_pairs.yaml`（由脚本生成）
- Create: `akita_perturb/manifest_bench.tsv`（由脚本生成）
- Test: `akita_perturb/tests/test_make_configs.py`

**Interfaces:**
- Consumes: `batch_simulate` 的返回表。
- Produces:
  - `write_bench_artifacts(index: pd.DataFrame, out_dir: str) -> dict`，返回 `{"manifest": path, "pairs": path, "config": path}`
  - config 中 `outdir = akita_perturb/runs`，`manifest` 指向 `akita_perturb/manifest_bench.tsv`，`pairs_file` 指向 `bench_pairs.yaml`

- [ ] **Step 1: 写失败测试**

```python
import yaml
from akita_perturb.scripts.make_bench_configs import write_bench_artifacts
import pandas as pd

def test_pair_names_match_manifest(tmp_path):
    idx = pd.DataFrame([
        {"locus_id": "L00000", "perturbation": "ctcf_insert", "arm": "ctrl", "cool_uri": "/x/a.cool"},
        {"locus_id": "L00000", "perturbation": "ctcf_insert", "arm": "pert", "cool_uri": "/x/b.cool"},
    ])
    out = write_bench_artifacts(idx, str(tmp_path))
    pairs = yaml.safe_load(open(out["pairs"]))["comparisons"]
    samples = set(pd.read_csv(out["manifest"], sep="\t")["sample_id"])
    assert pairs[0]["sample_a"] in samples and pairs[0]["sample_b"] in samples
    assert pairs[0]["sample_a"].endswith("_ctrl")
```

- [ ] **Step 2: 运行确认失败**

Run: `akita_perturb/.venv/bin/python -m pytest akita_perturb/tests/test_make_configs.py -v`
Expected: FAIL `ModuleNotFoundError`

- [ ] **Step 3: 实现**

以 `config/config.yaml` 为基底，改写 `manifest`、`pairs_file`、`outdir`、`resolution: 4096`、`convert.resolutions`、`tad.resolutions`、`knn_empirical_pvalue.background_presets`（指向 Task 6 的产物路径）与 `threads_per_job: 4`。样本命名 `<locus_id>__<class>__<arm>`。

- [ ] **Step 4: 运行确认通过**

Run: `akita_perturb/.venv/bin/python -m pytest akita_perturb/tests/test_make_configs.py -v`
Expected: 1 passed

- [ ] **Step 5: Commit**

```bash
git add akita_perturb/scripts/make_bench_configs.py akita_perturb/tests/test_make_configs.py
git commit -m "feat(akita): generate bench manifest, pairs and pipeline config"
```

---

### Task 4: 20 位点试运行与吞吐标定

**Files:**
- Create: `akita_perturb/scripts/run_bench.py`
- Modify: `akita_perturb/README.md`

**Interfaces:**
- Consumes: Task 3 的三个产物路径。
- Produces: `run_bench(config: str, targets: list[str], jobs: int = 2) -> int`（返回 snakemake 退出码，运行前删除 `.snakemake/locks`）

- [ ] **Step 1: 实现 `run_bench`**

封装 `snakemake TARGETS -j {jobs} --rerun-incomplete --configfile {config} --config chroms="['chr1']"`；目标以参数传入而非 `--force`，避免把上游整条重跑（`--force` 曾在 `-j 1` 下把所有 extract 打挂）。

- [ ] **Step 2: 20 位点试跑**

Run: `akita_perturb/.venv/bin/python akita_perturb/scripts/run_bench.py --n-loci 20 --scales w25 --jobs 2`
Expected: 20 个比较全部产出 `*_window_pair_metrics.tsv`

- [ ] **Step 3: 记录吞吐**

从 `benchmark/` 目录汇总每个 rule 的实际秒数，写入 `akita_perturb/results/bench_throughput.tsv`，列 `rule, n_jobs, wall_s, s_per_job`。

- [ ] **Step 4: Commit**

```bash
git add akita_perturb/scripts/run_bench.py akita_perturb/results/bench_throughput.tsv akita_perturb/README.md
git commit -m "feat(akita): add bench runner and record throughput on 20 loci"
```

---

### Task 5: 300 位点正式运行

**Files:**
- Modify: `akita_perturb/README.md`（写入实际耗时与命令）

**Interfaces:**
- Consumes: Task 4 的 `run_bench` 与实测吞吐。
- Produces: `akita_perturb/runs/window_scales/r4096/w25/window_compare/*/` 下 1200 个 `*_window_pair_metrics.tsv`。

- [ ] **Step 1: 生成 300 位点全部模拟**

五类：三个计分类 `ctcf_insert, ctcf_delete, random_delete`，一个假阳性对照 `identity`，一个**不计分**的零效应池 `random_insert`。

`random_insert` 的产物只流向 Task 6 的背景池，绝不进入 Task 7 的 precision/recall。

Run: `akita_perturb/.venv/bin/python akita_perturb/scripts/batch_simulate.py --n-loci 300 --classes identity,ctcf_insert,ctcf_delete,random_delete,random_insert`
Expected: 300 × 5 × 2 = 3000 个 `.cool`，全部 `hictk validate` 通过

- [ ] **Step 2: 按 Task 4 实测吞吐选择并发与尺度**

若 w25 的单比较耗时 ≤ 30 s，则 1200 比较在 `-j 6` 下约 1.7 h，五个尺度全跑；否则先只跑 w25，其余尺度留待后续。

- [ ] **Step 3: 后台串行执行**

Run: `nohup akita_perturb/.venv/bin/python akita_perturb/scripts/run_bench.py --all --scales w25 --jobs 6 > akita_perturb/results/run_w25.log 2>&1 &`
Expected: 日志出现 `1200 of 1200 steps done`

- [ ] **Step 4: 抽样健全性检查**

Run: 统计 `identity` 类中 MSE > 0 的行数
Expected: 0（恒等对照必须严格为零）

- [ ] **Step 5: Commit**

```bash
git add akita_perturb/README.md
git commit -m "docs(akita): record 300-locus run parameters and observed runtime"
```

---

### Task 6: 金标与零效应背景

**Files:**
- Modify: `akita_perturb/scripts/groundtruth.py`（接受 ctrl/pert 路径对与输出目录）
- Create: `akita_perturb/scripts/build_bench_background.py`

**Interfaces:**
- Consumes: Task 1 的计数还原（背景必须在**计数域**构造，与流水线同域）。
- Produces:
  - `akita_perturb/results/truth/<locus>__<class>.tsv`，列 `chrom, start, end, row_effect_max`
  - `akita_perturb/results/background/background_w{25,50,75,100,125}.tsv`，列与生产背景池一致

- [ ] **Step 1: 扩展 `groundtruth.build`**

接受 cool 路径对，内部先还原为计数域再算 `row_effect`（与流水线看到的一致），阈值 `min_effect=0.02`、`rel_quantile=0.90`，`pad_bins=2`。

- [ ] **Step 2: 生成 300 个位点的金标**

Run: `akita_perturb/.venv/bin/python akita_perturb/scripts/groundtruth.py --index akita_perturb/manifest_bench.tsv --out akita_perturb/results/truth`
Expected: 900 个文件（identity 类跳过）

- [ ] **Step 3: 用 `random_insert` 类构造零效应背景**

零效应背景必须取自**不计分**的类别，否则同一个比较既当背景又当被测对象，p 值会被系统性抬高。`random_insert` 专用于此（先导实测：同位点随机 100 bp 插入的 MSE 中位数 0.022，与真实扰动 0.025 同量级；而跨位点背景是 2.75，差两个数量级会淹没信号）。从这 300 个比较中抽取窗口指标，按尺度写成 `background_wNN.tsv`。

- [ ] **Step 3b: 断言背景与被测类别不相交**

```python
import pandas as pd
bg = pd.read_csv("akita_perturb/results/background/background_w25.tsv", sep="\t")
assert set(bg["comparison"]) == set(...)  # 全部含 random_insert
```

- [ ] **Step 4: 校验背景行数**

Run: `awk 'END{print NR-1}' akita_perturb/results/background/background_w25.tsv`
Expected: ≥ 3000（`knn_k` 设为 2000 时的最低要求）

- [ ] **Step 5: Commit**

```bash
git add akita_perturb/scripts/groundtruth.py akita_perturb/scripts/build_bench_background.py
git commit -m "feat(akita): derive affected-region truth and same-locus null background"
```

---

### Task 7: 评测与四张表

**Files:**
- Create: `akita_perturb/scripts/evaluate.py`
- Test: `akita_perturb/tests/test_evaluate.py`

**Interfaces:**
- Consumes: `candidate_union.bed`（流水线输出）、Task 6 的金标、`*_window_pair_metrics.tsv`。
- Produces:
  - `score_detections(candidates: pd.DataFrame, truth: pd.DataFrame, pad_bp: int = 50000) -> dict`，返回 `{"tp","fp","fn","precision","recall","f1"}`
  - 四张表：`table1_class_scale.csv`、`table2_effect_auroc.csv`、`table3_calibration.csv`、`table4_null_fpr.csv`

- [ ] **Step 1: 写失败测试**

```python
from akita_perturb.scripts.evaluate import score_detections
import pandas as pd

def test_exact_hit():
    cand = pd.DataFrame([{"chrom":"chr1","start":100,"end":200}])
    truth = pd.DataFrame([{"chrom":"chr1","start":120,"end":180}])
    r = score_detections(cand, truth)
    assert r["tp"] == 1 and r["fp"] == 0 and r["fn"] == 0

def test_empty_truth_counts_as_false_positive():
    cand = pd.DataFrame([{"chrom":"chr1","start":100,"end":200}])
    truth = pd.DataFrame(columns=["chrom","start","end"])
    r = score_detections(cand, truth)
    assert r["fp"] == 1 and r["precision"] == 0.0
```

- [ ] **Step 2: 运行确认失败**

Run: `akita_perturb/.venv/bin/python -m pytest akita_perturb/tests/test_evaluate.py -v`
Expected: FAIL `ModuleNotFoundError`

- [ ] **Step 3: 实现四张表**

表 1 按 `perturbation × scale` 报 precision/recall/F1（`identity` 只进表 4）；表 2 按 `row_effect_max` 分箱算 AUROC；表 3 画 `MSE_empirical_pvalue` 与实际命中频率的校准曲线；表 4 报 `identity` 类的假阳性率。

- [ ] **Step 4: 运行确认通过**

Run: `akita_perturb/.venv/bin/python -m pytest akita_perturb/tests/test_evaluate.py -v`
Expected: 2 passed

- [ ] **Step 5: 出表**

Run: `akita_perturb/.venv/bin/python akita_perturb/scripts/evaluate.py --run akita_perturb/runs --truth akita_perturb/results/truth --out akita_perturb/results/scores`
Expected: 4 个 CSV；表 4 的假阳性率为 0

- [ ] **Step 6: Commit**

```bash
git add akita_perturb/scripts/evaluate.py akita_perturb/tests/test_evaluate.py
git commit -m "feat(akita): score detections and produce class/scale/effect/calibration tables"
```

---

### Task 8: 文档与清理

**Files:**
- Modify: `akita_perturb/README.md`

- [ ] **Step 1: 更新 README**

写入：最终命令、实测耗时、四张表的位置与解读、已知限制（单细胞系 HFF、仅 chr1、`E(d)=1/d` 的近似）。

- [ ] **Step 2: 确认未污染主流程**

Run: `git diff master --stat -- Snakefile rules/ scripts/ | wc -l`
Expected: `0`（本计划不新增主流程改动；此前已合入的通用修复不计入）

- [ ] **Step 3: Commit**

```bash
git add akita_perturb/README.md
git commit -m "docs(akita): finalise benchmark documentation"
```
