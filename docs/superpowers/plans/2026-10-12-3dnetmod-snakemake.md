# 3DNetMod Snakemake 重构 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. 本会话已由用户指定代理实施与独立审查，执行时使用对应的本机 subagent-driven-development 技能，无须重新询问执行方式。

**Goal:** 在不改变原始 3DNetMod 科学结果的前提下，将当前优化实现改造成分阶段申请资源、按原窗口组和染色体并行的 Snakemake 流程，并量化时间与资源收益。

**Architecture:** 保留科学内核和原窗口组，提取少量阶段入口；Snakemake 负责依赖、批次调度与恢复，每个作业只在其 CPU 额度内并行。先用同一份 H1394 A06/A07 各前 10 Mb 的小型 mcool 验证原始参考 R 与新流程 N，再补完整 mcool 的 balanced 和生产兼容性。

**Tech Stack:** 现有 Python、NumPy、SciPy、Cooler/HDF5、Snakemake、Donau；标准库处理清单、路径、哈希和子进程。沿用已验证科学环境，不为本重构增加科学算法依赖。

用户确认的核心决定：重构只改变数据读取、任务组织和资源调度，不能靠减少
原始计算工作量提速。保留已有区域并行，增加染色体间并行；20 核是整个
流程的共同上限，不是每条染色体或每个 rule 各自可用 20 核。
先在 A06、A07 各前 10 Mb 的同一份测试输入上与原始版比较，科学验收
通过后才给出正式性能结论；完整 mcool 与 balanced 的生产验收另有明确门槛。

## 执行概要（2026-10-13 补充）

设计依据：[已确认的设计](../specs/2026-10-12-3dnetmod-snakemake-design.md)。
实际进度与验证证据：[任务台账](../../../.superpowers/3dnetmod-staged/progress.md)。
以下是实施安排，不是已经取得的性能结论。

| 里程碑 | 对应任务 | 具体交付与放行条件 |
|---|---|---|
| 固定公平对照 | 1–2 | 冻结原始参考 R、当前优化开发基底 N、参数和环境；计算节点仅抽取一次 A06/A07 各前 10 Mb，共用同一份 4 kb raw 测试 mcool |
| 保持科学行为并拆分流程 | 3–5 | 按原窗口组构建输入，拆分染色体 QC、最大 gamma、GPS/MMCP、原全局 HSVM 装载顺序、染色体 HSVM 和最终汇总；逐层比较输入及产物 |
| 落实资源申请与恢复 | 6 | 每个阶段申请所需 CPU；控制器 1 核、全部子作业合计最多 19 核；校验真实提交额度、缺失产物恢复和重复提交防护 |
| 证明一致性及收益 | 7 | 完整科学对照通过后，分别完成三对同节点控制计时和三对真实 Donau 分阶段计时；报告耗时、申请/分配核时、实际 CPU、内存及排队 |
| 按热点决定后续优化 | 8 | 仅在实测 QC 或其他串行步骤占主要时间时进一步拆分；新的并行归约仍保持原统计范围、顺序和阈值，复验后才保留 |
| 验收正式生产入口 | 9 | 使用完整原 mcool，对完整 A06/A07 的 raw/balanced × 4/8/20 kb 六种配置完成原始版对照、主 DAG 与恢复验收，再决定正式采用 |

**结果判定先于速度判定。** 微小连续数值波动按下文预先登记的窄容差单列；
随机差异必须有同版本重复与种子调用证据。最终 TAD/边界、节点归属及
阈值决策的未归因变化不能被“有随机性”或“数量相同”掩盖。

**节省核时必须实测真实资源释放。** 同一固定 20 核作业内的 rule 拆分
用于隔离计算和调度开销；它的集群占用仍按整个 20 核分配计算。
真正分阶段作业才按每个作业的 CPU 和存活时间计算核时，包含控制器成本。
两条染色体共享可用额度，不固定各 10 核；在原始版中已经跨染色体进入同一
区域进程池的 GPS/MMCP，也不重复宣称获得了一层新的并行收益。

**不预先承诺加速倍率或并行占比。** 先由真实阶段时间线回答哪些阶段成为
瓶颈，再用三轮完成时间与核时判断收益；共同输入抽取、科学追踪验收和
正式非追踪运行的成本分别报告。时间与核时均改善可直接推荐；有折中时
给出实际分布，不能为“单样本不能明显增加”自行编造百分比门槛。

## Global Constraints

- 用户 2026-10-12 最新要求：科学结果与原始 3DNetMod 一致不可动摇；可忽略的微小浮点波动及有证据的随机影响单列，不能借此接受算法改变。
- 开发基底是当前已优化工作区；正式性能对照为原始参考 `7c4dd8a5f785b75bd7844c12c0eeaa2f2b146dcc`。只设 R/N 两臂，不增加“当前优化版”正式计时臂。
- 测试范围为 H1394 的 `HC04_A06:[0,10000000)`、`HC04_A07:[0,10000000)`；每条 10 Mb，总计 20 Mb；第一轮 4 kb raw。
- 正式生产保持完整原始 mcool 入口、原 weight 和原全局缩放语义；不对裁剪区域重新 balancing。
- 不改变 gamma 序列、num_part=20、种子表及其调用映射、窗口/末端规则、数值精度、停止条件、QC/HSVM 阈值、raw/balanced 分离和边界定义。
- 全流程并发申请 CPU 上限 20；分阶段集群模式为 1 核控制器加最多 19 核子作业。数值库线程为 1；一个 CPU 额度只能在一层计数，禁止嵌套扩张。
- 仅在新分支 `codex/3dnetmod-snakemake` 实施；保留迁移来的无关未提交改动、原数据、历史结果和 skip-worktree 设置。
- 登录节点只做文本编辑、语法和小型静态检查。矩阵提取、科学测试、Snakemake 运行和基准全部到计算节点。
- 按最新授权，Codex 报告任务名、命令、arm 架构/队列、CPU/内存、预计时长、输入/输出/日志后自行审核并提交；核查重复排队/运行，不再等待普通资源申请的单独用户批准。
- `legacy`、旧环境及原 mcool 只读；所有新缓存、临时文件、结果和日志写入新账户。不得自动下载、安装或修改旧环境。
- 本文规定实施顺序和验收条件，复选框不因代码存在而自动完成；执行证据单独保存。文档更新不改变任何冻结试验的源码、输入或参数；后续计算仍逐次执行上述提交审核。

---

## 1. 首先固定验收标准

结果一致性优先于性能。一致性未通过的候选只能保留诊断记录，不得成为默认方法。

| 内容 | 比较标准 | 失败处理 |
|---|---|---|
| bin、像素 count、窗口坐标/分组、有效区域集合、gamma 候选/顺序、种子映射 | 精确一致，包括集合完整性及有科学意义的顺序 | 定位最早分歧，退回相关改动 |
| 窗口矩阵、Louvain 输入、阈值与分支决策 | 默认精确；不以浮点容差掩盖阈值跨越 | 比较输入及转换链，保留原归约/舍入 |
| 连续型诊断值，例如 Q、ARI、方差 | 先报告精确比较；额外报告 `atol=1e-12, rtol=1e-12` 的窄容差比较 | 不因容差检查通过就放行不同的分区或域 |
| 社区归属、共识选择、候选域、最终 TAD/BEDPE/边界 | 默认逐项一致；社区纯标签重编号可按首次出现规范化后检查，节点归属不得变化 | 不用“数量一样”“大部分重叠”作为通过标准 |
| 文件路径、时间戳、日志进程交错 | 可变；通过稳定的科学任务 ID 对齐产物 | 文件缺失、重复、覆盖属于失败 |

容差在查看候选差异前登记。上述窄容差不是任何数组统一 `allclose` 的许可：
NaN 位置必须相同、正负无穷必须相同、shape/dtype 必须相同；整数数据不适用容差。
若浮点差异传导成不同的 TAD/边界，则不再只是可忽略的诊断值波动。

**随机性处理：**保持当前固定种子设计，不改成“每个进程随机生成一个 seed”。
如果仍出现差异，先比较同一参考版的 R/R 重复和同一候选的 N/N 重复，检查
任务键、seed、输入矩阵、gamma 和随机状态。只有能重现并定位原始实现自身
随机波动时，才单列 `STOCHASTIC_VARIATION` 证据；三次计时或一句“有随机数”
不构成豁免。未归因的离散差异状态为 `FAIL`，不能自动改容差或挑最好的一次。
用户允许的随机影响不等于允许换随机模型或遗漏原始重复。

验收状态分为 `EXACT_PASS`、`NUMERIC_TOLERANCE_PASS`、`STOCHASTIC_VARIATION`
和 `FAIL`。前两者要求最终域/边界相同；第三种单独审查证据，不能静默当成
精确通过。报告必须披露采用的标准，历史 ADR-0002 的逐位验证事实保持原文。

### 实施顺序与放行条件

| 阶段 | 必须交付 | 进入下一阶段的条件 |
|---|---|---|
| 任务 1–2：冻结参考、参数与共同输入 | R/N 源码及环境身份、共同 mcool、科学比较器 | 原始参考确为原始内核；提取内容逐项正确，双方工作量相同 |
| 任务 3–5：拆分输入和科学阶段 | 原窗口计划、独立阶段入口、参数与候选装载顺序 | 窗口、QC、gamma、分区和最终产物完整；不改变科学循环 |
| 任务 6：调度与恢复 | 独立 DAG、总 CPU 配额、提交元数据、产物修复路径 | 实际提交 CPU 与配额相同；缺失产物可重建，不重复提交同一输出 |
| 任务 7：科学与性能实测 | 完整科学对照、三对控制计时和三对真实调度计时 | 一致性先通过；逐项披露时间、核时、队列与内存，不能只报倍率 |
| 任务 8：可选热点改造 | 实测热点及新增并行的独立验证 | 只有确有收益且科学结果通过的改动保留 |
| 任务 9：生产兼容与采用 | 完整输入、balanced、三分辨率、恢复、主流程对照 | 所有必要范围通过后才切换正式默认入口 |

每阶段发现首个科学分歧时，保留失败试验目录，定位到上游输入、参数、
顺序或内核调用；修复后使用新的试验身份重新验收。不能缩小比较集合、
减少随机重复、删除慢窗口或移动计时起点来达到性能目标。

## 2. 文件边界、接口及任务依赖

优先重用现有模块，不复制一套算法，不建立通用任务框架。

| 文件 | 职责 |
|---|---|
| 新 `scripts/run_3dnetmod_staged.py` | 单一阶段 CLI、参数快照、批次 worker、独立工作目录、成功产物清单 |
| 新 `scripts/tad_window_inputs.py` | 索引读 cis、原窗口计划、MatrixMake 输入适配与每组文件生成 |
| 新 `scripts/benchmark_3dnetmod_staged.py` | 冻结 R/N、生成共同测试 mcool、两臂运行/科学比较/性能报告；仅试验工具 |
| 新 `rules/tad_staged.smk` | 可独立执行的 TAD 工作流，阶段依赖、threads、全局 CPU 配额、benchmark |
| 任务 9 新 `rules/tad_staged_core.smk` | 多 sample/signal/resolution 的共享阶段规则；主流程与独立入口复用，没有自己的 all 或单 run 全局变量 |
| 新 `config/tad-staged-10mb.yaml` | 试点样本、区域、固定参数、批次资源与本账户路径 |
| 新 `config/dsub_submit_tad.sh` | TAD 专用 Donau 提交，明确 cwd/CPU/日志/环境；复用现有状态查询 |
| 新 `scripts/submit_tad_job.py`、`scripts/tad_staged_cluster.py` | 原子提交登记、同输出去重、集群控制与资源时间线；保持 wrapper 元数据 |
| 新 `scripts/run_tad_staged_benchmark.sh` | 计算节点入口，选择预检、控制实验或集群实验，缓存隔离 |
| 任务 9 新 `scripts/prepare_tad_staged.py` | 独立生产 scale/manifest 生成器；复用现有科学设置和全局因子算法，不依赖 Git 或基准工具 |
| 有限修改 vendored 阶段入口及窗口读取模块 | 提取可复用函数；默认旧入口继续工作，科学循环不重写 |
| 新 `test/tad/test_tad_staged.py`、`test/tad/test_tad_window_inputs.py`、`test/tad/test_tad_staged_comparison.py` | 阶段/恢复、数值输入、比较器与调度验证 |
| 新 `test/tad/test_tad_staged_workflow_recovery.py` | 实际 Snakemake 重启的产物发现与最小依赖链修复，补足直接调用阶段测试 |
| 后续 `docs/performance/3dnetmod-staged-performance.md`、`docs/adr/0003-3dnetmod-staged-workflow.md` | 真实证据和采用决定；通过前 ADR 状态只能是 Proposed |

`run_3dnetmod_staged.py` 的 CLI 固定为：

```text
--stage {prepare,build-windows,qc,max-gamma,gps-mmcp,hsvm-order,hsvm,collect}
--manifest PATH --output-dir PATH --threads INT
[--chrom CHROM] [--batch-id ID]
```

任务 6 另增加 `--stage resume-check`，使用相同 manifest、output-dir、threads
参数；它执行只读恢复检查并原子保存本次预检凭证，不启动科学内核。
launcher 用科学解释器在其 1 核计算节点控制器内调用此入口，读取具体
`force_targets` 后才构造正常 Snakemake 命令；不要求工作流解释器安装
第二套数值依赖。

同一阶段每次启动独立 Python 进程；设置 `PY3_OUTDIR/PY3_RUNDIR/PY3_CODEDIR`
和 cwd 后再导入 vendored 模块。不要在控制器先导入固定 OUTDIR 后传到子作业。

固定的函数接口：

- `tad_window_inputs.plan_windows(chrom: str, n_bins: int, settings: dict) -> list[dict]`。
- `tad_window_inputs.read_cis_pixels(uri: str, chrom: str, signal: str, scale: float | None) -> tuple`：返回局部 1-based bin1、bin2、float64 value 三数组，按原存储顺序。
- `tad_window_inputs.build_superregion(item: dict, input_manifest: dict, output_dir: Path) -> dict`：返回该原 superregion 的 paired counts/BED 清单。
- `run_3dnetmod_staged.run_stage(stage: str, manifest: Path, output_dir: Path, threads: int, chrom: str | None, batch_id: str | None) -> Path`：返回成功产物清单路径；失败抛异常且不发布成功标记。
- `benchmark_3dnetmod_staged.compare_runs(reference: Path, candidate: Path) -> dict`：产出上述验收状态、首个分歧任务、完整性统计及数值误差分布。

不加入新的继承层或适配器注册机制；字典与少量普通函数足够。

持久清单使用 JSON，最少包含：

```json
{
  "schema_version": 1,
  "sample": "H1394",
  "signal": "raw",
  "resolution": 4000,
  "regions": [["HC04_A06", 0, 10000000], ["HC04_A07", 0, 10000000]],
  "reference_commit": "7c4dd8a5f785b75bd7844c12c0eeaa2f2b146dcc",
  "total_cpus": 20,
  "controller_cpus": 1,
  "numeric_atol": 1e-12,
  "numeric_rtol": 1e-12
}
```

prepare 完成后追加实测得到的 `source_hashes`、`environment`、`input_uri`、
`input_hashes`、`settings_path`、`tags`、`chrom_order`、`superregions`、`batches`
和 `seed_file_hash`，禁止留空占位后当成可运行清单。
每个 superregion 保存原 ID、窗口顺序以及 MatrixMake 所需的 start/stop/first/
last/number/region/stride/overlap/qnorm/final_start；每个 batch 仅列原 ID 与 CPU 数。
后续阶段清单引用上游清单和实际文件哈希，不能只写一个空 `.done`。

依赖顺序：任务 1 → 任务 2 → 任务 3 → 任务 4 → 任务 5 → 任务 6 → 任务 7。
任务 8 是实测后的可选热点改造；任务 9 是生产推广前的必需验收。
任务 1 完成后，输入代理可做任务 2/3，调度代理可按固定接口准备任务 6；
同一文件仅由一个代理写入。每项合并前由独立代理审查科学语义和实现质量。

### 规则粒度与 20 CPU 的实际含义

| 规则 | 初始申请 CPU | 可并行范围及必要依赖 |
|---|---:|---|
| prepare；生产 balanced 的 global-scale | 各 1，内存另核实 | 固定元数据、原窗口与全局系数；不是用单核配置覆盖后续 processors |
| build-windows | 每批 4；尾批 1–3 | 并行处理完整原窗口组，A06/A07 共同调度；同染色体数据每批只读一次 |
| qc | 每染色体 1 | A06/A07 可并行；各自仍汇集其全部原统计对象 |
| max-gamma | 每染色体至多 5 | 保留原候选并行和选择顺序，CPU 不超过真实候选数 |
| gps-mmcp | 每批 4；尾批 1–3 | 每个 worker 完整执行一个原区域组；内部 gamma/seed 顺序不动 |
| hsvm-order | 1 | 等待必要 MMCP 元数据，先恢复原全局装载顺序 |
| hsvm | 每染色体 1 | 在该染色体全部候选和正确装载顺序齐备后运行，染色体间并行 |
| collect、边界提取、同信号多分辨率合并 | 各 1 | 保持原输出集合、坐标、排序及合并规则 |

正式分阶段调度为控制器 1 核、所有子作业合计不超过 19 核。两条染色体
不固定各分 10 核；哪个阶段的数据就绪，就从同一预算提交对应批次。
例如 A06 两批各 4 核、A07 两批各 4 核、另一个合法尾批 3 核，加控制器
共 20 核。若当时只有 4 核批次可运行，则四批加控制器共 17 核，剩余
3 核不申请；不能为填满预算改变科学区域组。运行中的作业不自动扩容。
内存、上游依赖和原装载顺序也限制并发数，CPU 额度不保证始终被用满。

首轮 raw 流程的依赖如下；箭头表示必要输入，不表示必须占用同一作业。
生产 balanced 在窗口构建前还依赖一次完整 mcool 的 global-scale。

```mermaid
flowchart TD
    P[共同输入与原窗口计划] --> W6[A06 窗口组构建]
    P --> W7[A07 窗口组构建]
    W6 --> Q6[A06 QC]
    W7 --> Q7[A07 QC]
    Q6 --> G6[A06 最大 gamma]
    Q7 --> G7[A07 最大 gamma]
    G6 --> M6[A06 区域组 GPS 与 MMCP]
    G7 --> M7[A07 区域组 GPS 与 MMCP]
    M6 --> O[恢复原候选装载顺序]
    M7 --> O
    O --> H6[A06 HSVM]
    O --> H7[A07 HSVM]
    H6 --> C[TAD 汇总]
    H7 --> C
    C --> B[边界提取]
```

固定 20 核的单作业控制实验用于量化真实计算速度；它始终占用 20 核。
只有阶段结束后真正释放不同 Donau 作业的资源，才能据实报告集群核时
节省。这两类实验的记账方式必须分开。

## Task 1: 冻结开发基底、原始参考及比较器

**Files:** Create `scripts/benchmark_3dnetmod_staged.py`、`test/tad/test_tad_staged_comparison.py`；Read `test/tad/test_3dnetmod_exactness.py`、`docs/adr/0002-3dnetmod-exact-performance.md`。

**Consumes:** 当前实际工作区和 Git 原始参考；**Produces:** `experiment.json`、R/N 源码清单、比较器和验证环境清单。

- [ ] 检查目标分支是否存在。未存在时 `git switch -c codex/3dnetmod-snakemake`；存在时核对归属再续用。保留所有无关未提交改动，不做 reset/clean，不取消 skip-worktree。若使用隔离 worktree，按 using-git-worktrees 技能创建并仅物化所需源码，不能完整检出历史数据树。
- [ ] 用 `git ls-tree`/`git show` 仅导出参考提交中 `scripts/python3_3dnetmod` 的科学源码与 seed 文本；将当前实际工作区对应文件冻结为 N 开发基底。记录小型代码文件的逐文件 SHA-256、共同 wrapper 版本和所有运行兼容补丁；禁止 R 从 N 的 PYTHONPATH 导入优化内核。
- [ ] 对旧数值环境只做只读执行，所有写缓存指向新账户。候选解释器是已经过存在/可执行权限检查的 `/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/tmp/3dnetmod-exact-performance-20260929/validation-env/bin/python`；在计算节点实际检查依赖、ARM、Python、NumPy/BLAS、Cooler、Snakemake 和 executor。权限检查不等于已验证可运行。若不可用，在新账户建立统一替代环境并重新做 R/N 数值基线，不改旧环境。
- [ ] 写先失败的比较器测试：一条边界移动 1 bin 必须失败；少一个原窗口组必须失败；两个相同数组通过；仅诊断标量极小变化返回容差通过；NaN 位置变化失败；相同社区的纯标签重编号只在指定社区字段允许。

连续诊断值的比较核心可以直接采用下面的完整函数，**不用于结构域坐标、gamma 网格或种子**：

```python
import numpy as np

def compare_diagnostic(reference, candidate, *, atol=1e-12, rtol=1e-12):
    a, b = np.asarray(reference), np.asarray(candidate)
    if a.shape != b.shape or a.dtype != b.dtype:
        return "FAIL"
    if not np.issubdtype(a.dtype, np.floating):
        return "EXACT_PASS" if np.array_equal(a, b) else "FAIL"
    if not np.array_equal(np.isnan(a), np.isnan(b)):
        return "FAIL"
    valid = ~np.isnan(a)
    if a[valid].tobytes() == b[valid].tobytes():
        return "EXACT_PASS"
    if not np.array_equal(np.isposinf(a), np.isposinf(b)):
        return "FAIL"
    if not np.array_equal(np.isneginf(a), np.isneginf(b)):
        return "FAIL"
    finite = np.isfinite(a) & np.isfinite(b)
    close = np.all(np.abs(a[finite] - b[finite]) <= atol + rtol * np.abs(a[finite]))
    return "NUMERIC_TOLERANCE_PASS" if close else "FAIL"
```

```python
def test_small_diagnostic_change_does_not_authorize_domain_change():
    import numpy as np
    from benchmark_3dnetmod_staged import compare_diagnostic
    assert compare_diagnostic(np.array([1.0]), np.array([1.0 + 1e-13])) == "NUMERIC_TOLERANCE_PASS"
    assert compare_diagnostic(np.array([4000]), np.array([8000])) == "FAIL"
    assert compare_diagnostic(np.array([np.nan, 1.0]), np.array([1.0, np.nan])) == "FAIL"
```

- [ ] 在计算节点运行 `python -m pytest test/tad/test_tad_staged_comparison.py -q`，先确认未实现时失败，再补齐最小实现并通过。比较器按任务键验证文件集合、重复键和数据，而不是只比较两个文件的共有部分。
- [ ] 原有精确内核测试保持不变并运行；缺少迁移排除的 fixture 时只从明确的旧 fixture 文件恢复到独立试验快照，不递归复制结果目录。
- [ ] 独立审查冻结参考是否真正为原始内核；只提交本任务新增文件和明确选择的修改。

**Done:** R/N 来源可追溯，比较器能抓住离散结果变化，原有精确检查没有被放宽。

## Task 2: 一次性生成双方共同的双染色体测试 mcool

**Files:** Modify `scripts/benchmark_3dnetmod_staged.py`；Create `config/tad-staged-10mb.yaml`；Test `test/tad/test_tad_window_inputs.py`。

**Consumes:** 原 mcool 与任务 1 的清单；**Produces:** `inputs/H1394.A06-A07.10mb.mcool`、完整 bin 映射与输入校验清单。

- [ ] 配置保留 `config/config-yjwang25.yaml` 的原 D 参数定义。独立试点选择 4000/raw，不修改 `tad_config.py` 中正式三分辨率、双信号的验证约束；重用 `effective_d_config` 和 `render_settings` 得到相同科学设置。
- [ ] 测试构造两个短染色体，含零接触 bin、一个范围外像素、一个 A06/A07 trans 和一个对角像素；断言所有所选 bin 都保留、范围外像素删除、trans 保留且不镜像重复、整数 count 不变、ID 单调重映射。
- [ ] 科学提取在计算节点执行。读取 `H1394.mcool::/resolutions/4000` 的两段 bins，分别查询 A06×A06、A06×A07、A07×A07 的显式存储 pixels；筛选两端都在保留范围。保留原存储三角语义，稳定按新 bin1/bin2 排序后写入新文件 `/resolutions/4000`。不做 `balance_cooler`，不稠密化整段矩阵，不改变两段内的 start/end 坐标。
- [ ] 用下面的调用模式读取原 count；依据源 chromosome 顺序决定唯一的 trans 查询方向，不额外再写其镜像。

```python
selector = clr.matrix(balance=False, as_pixels=True, join=False)
cis_a06 = selector.fetch("HC04_A06:0-10000000")
cis_a07 = selector.fetch("HC04_A07:0-10000000")
trans_a06_a07 = selector.fetch("HC04_A06:0-10000000", "HC04_A07:0-10000000")
```

- [ ] 检查源长度不短于 10 Mb、分辨率存在、所选 bin 总数为 5000（每条 2500）、同一原像素没有重复，源/目标各 block 的 count 和映射逐项相同。任何输出已存在时拒绝覆盖，除非哈希与冻结清单完全一致并复用。
- [ ] R/N 都从这一个文件读取。抽取耗时、大小和校验独立记录；不能把一边使用完整源、一边使用小文件作为提速对照。
- [ ] 在计算节点运行 `python -m pytest test/tad/test_tad_window_inputs.py -q -k crop`；预期通过且 trans/空 bin 不丢失。独立审查后仅提交配置、工具及测试。

**Done:** 一个可追溯且只生成一次的共同输入；没有创建或声称局部 balanced 科学结果。

## Task 3: 原窗口计划与窗口组并行构建

**Files:** Create `scripts/tad_window_inputs.py`；Modify `scripts/python3_3dnetmod/slice_genomic_coordinates_genomewide_majregv.py`；Test `test/tad/test_tad_window_inputs.py`。

**Consumes:** 固定输入、effective settings；**Produces:** 原 superregion ID/窗口顺序清单及 paired counts/BED。

- [ ] 用原 `process4` 的 MatrixMake 调用记录作为窗口计划 oracle；先写 `plan_windows` 测试，覆盖短染色体、整除/余数、末端窗口、默认 region_size=150/overlap=100。逐项比较所有构造参数，不用另写的“理想滑窗公式”当期望值。
- [ ] 从原 `process4` 提取计划生成器，原调用路径也复用它，保持 copies/extension、三窗口分组、last/number/name 和末端特殊逻辑。不把原 superregion 改成任意新分组；批次只组合完整原 superregion。
- [ ] 按 chromosome 索引读稀疏像素。raw 保留原 count；balanced 接口接受预先固定的全局 scale，缺少 scale 直接报错，不回退到 cis 自算。保留原 `%f` 转换结果再送入窗口逻辑。
- [ ] 保留原文本读取游标语义：原 `process4` 的扩展窗口可能回退起点，游标推进还受该 chromosome 的 trans 行影响。科学矩阵仍用 cis，但索引适配必须保留完整 bin1 行序及对应虚拟偏移；不能先删 trans 再套用常规滑窗。测试同时覆盖起点回退、trans、稀疏行和最后空组。
- [ ] 为 `MatrixMake` 增加可选内存输入，保留默认文件输入兼容。复用 `test`、`test2`、`fillemptydiags`、`pCountMake` 的原顺序，不能遗漏空对角填充或改成新的向量化归约。新路径读一次 chromosome 数据，按有序 bin1 索引取窗口所需段，不重复 `readlines` 剩余文本。
- [ ] 给 `save` 提取写 counts/BED 的小函数，直接按原窗口编号顺序合成每个 superregion 的最终 paired 文件；测试逐项对照原预处理的最终文件。允许不生成马上会被清理的 heatmap/散落文本，但验证模式保留矩阵快照。
- [ ] 在计算节点执行 `python -m pytest test/tad/test_tad_window_inputs.py -q`。实际双染色体输入检查每个窗口矩阵及最终 paired 文件，测试不同批次完成顺序仍生成相同结果；有空窗也必须留下明确状态，不能遗漏后变成“更快”。
- [ ] 独立审查输入转换、空对角、窗口末端和浮点舍入；提交本项函数与测试。

**Done:** 两条染色体内都可按原窗口组并行构建，输入与原预处理科学等价。

## Task 4: 可重入阶段入口、QC 与最大 gamma

**Files:** Create `scripts/run_3dnetmod_staged.py`、`test/tad/test_tad_staged.py`；Modify `scripts/python3_3dnetmod/find_max_gamma.py`（仅候选记录输出定位，必要时）；Read `find_bad_regions.py`、`heatmap_removal.py`、`3DNetMod_GPS_MMCP.py`。

**Consumes:** 任务 3 的清单及每个 chromosome 全部原 superregion；**Produces:** 染色体 QC、chaos、good/bad-region、max-gamma 产物清单和有效参数快照。

- [ ] 写阶段测试：无 paired 文件失败、缺一个上游产物失败、任务报错不写成功标记、相同输入成功重跑可复用、输入/参数/源码改变不能复用旧产物。
- [ ] 实现上述 `run_stage` CLI，拒绝未知 stage、threads<1、清单外 chromosome/batch。每个任务在新账户专属目录运行。旧输入模块使用 `r+` 打开文件的路径，必须改为纯读取或生成本任务副本；不能把只读上游直接当可写软链接传入。
- [ ] `qc` 收集该染色体全部原窗口组，调用现有 `find_bad_regions`，第一版保持其内部顺序。记录 QC 前/后的 settings 副作用（如 badregionfilter 和阈值默认值），原 GPS/MMCP 进程内的后续计算读取该有效快照；原文件标签仍按原始 settings 生成。HSVM 原来是重新读取 settings 的独立进程，继续使用原始快照，不继承 QC 的进程内副作用。
- [ ] `max-gamma` 调用现有 `find_max_gamma`，processors 只等于本作业申请 CPU，至多五候选并行。保持原候选选择顺序；配置 max_gamma=3.2 时也保留原先会执行的估计工作。缺候选时输出可验证的空状态并按原规则跳过，不假装成功计算。
- [ ] 共享名称 `regions_for_determining_max_gamma_<tag>` 在独立 chromosome 工作目录内隔离；以任务 ID 对齐验证，不需要让两条染色体互相覆盖同名文件。
- [ ] 成功标记采用以下发布顺序；`artifacts` 必须是具体的必需产物记录，不能仅为目录存在：

```python
import json
from pathlib import Path

def publish_manifest(path, payload):
    path = Path(path)
    artifacts = payload["artifacts"]
    if not artifacts or any(not Path(item["path"]).is_file() for item in artifacts):
        raise ValueError("required stage artifacts are missing")
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)
```

- [ ] 运行 `python -m pytest test/tad/test_tad_staged.py -q -k 'qc or gamma or manifest'`，并在真实试点对照 R 的 good/bad/chaos、max-gamma 及参数状态。独立审查后提交。

**Done:** A06/A07 可独立完成 QC 与 gamma，结果和状态传递不依赖同一个长寿命父进程。

## Task 5: 区域批次主计算、染色体 HSVM 与结果汇总

**Files:** Modify `scripts/run_3dnetmod_staged.py`、`scripts/python3_3dnetmod/3DNetMod_HSVM.py`、`scripts/python3_3dnetmod/remove_chaos_communities.py`（增加显式文件选择的兼容参数）；Test `test/tad/test_tad_staged.py`。

**Consumes:** 原 superregion 清单、有效 settings、QC/max-gamma；**Produces:** GPS/MMCP 分组产物、HSVM 产物、最终 BED/BEDPE。

- [ ] `gps-mmcp` 直接调用 `ThreeDNetMod_GPS_MMCP_per_chr.collective` 的原参数元组；每个原 superregion 的 GPS→MMCP 在同一个 worker 内完成。保持 MMCP 的 seed_count 在原组内传递，每组独立初始化；不跨组共享一个计数器。
- [ ] 一个 batch 的进程数为 `min(threads, len(items))`；只有这一层进程池。每个 worker 在自己拥有的子目录写结果，避免共享 `output/gen_louvain_seed.txt` 和中间文件。不让 Pool worker 再调用会新开整套 Pool 的顶层 GPS/MMCP 脚本。
- [ ] 从原 HSVM driver 提取原有文件排序/末尾空文件旋转逻辑到可调用函数；旧 main 也复用它。新增轻量 `hsvm-order` 规则等待全部必需 MMCP 元数据，生成和原版一致的全局加载序列，再给 A06/A07 各自的 HSVM。这个汇总依赖是保留结果顺序的必要边界，第一版不冒险取消。
- [ ] 每个 `hsvm` 按清单读取该 chromosome 全部候选，调用现有 `HSVM`；方差百分位仍在原染色体/大小组内计算。chaos 筛选改为显式输入清单，原不传参调用保持原行为，避免独立工作目录中 glob 意外漏掉上游。
- [ ] `collect` 汇集所有应有染色体的 master 结果，复用 `collect_final_calls` 及现有 `tad_boundaries.py`，保持 bin 坐标、排序、相邻不合并和同信号合并语义。合法空结果与缺失任务必须可区分。
- [ ] 验证模式按 `(sample, signal, resolution, chrom, superregion, window, gamma_index, repeat_index)` 对齐记录 input-matrix hash、seed、Ci/Q 和共识选择；日志行的并发顺序不参加科学比较。追踪不改变算法随机调用，正式计时关闭额外追踪并保持相同科学产物。
- [ ] 运行 `python -m pytest test/tad/test_tad_staged.py -q -k 'partition or hsvm or collect or seed'`。改变批次完成顺序与并发数 1/2/4 后结果一致；空候选、末尾空文件和 HC04_A06/A07 下划线名称均覆盖。原内核精确测试继续通过。
- [ ] 审查代理检查 seed、gamma 和 HSVM 加载顺序；提交阶段入口及兼容提取，不改 Louvain/共识/方差科学内核。

**Done:** 独立规则组合能重建与 R 一致的关键分区和最终域，跨 chromosome 并行不会改变顺序语义。

## Task 6: Snakemake DAG 与真实 Donau 资源约束

**Files:** Create `rules/tad_staged.smk`、`config/dsub_submit_tad.sh`、`scripts/submit_tad_job.py`、`scripts/tad_staged_cluster.py`、`scripts/run_tad_staged_benchmark.sh`；Modify `scripts/run_3dnetmod_staged.py`、`config/tad-staged-10mb.yaml`；Test `test/tad/test_tad_staged.py`、`test/tad/test_tad_staged_submit.py`、`test/tad/test_tad_staged_cluster.py`；Create `test/tad/test_tad_staged_workflow_recovery.py`。

**Consumes:** 固定 manifest、任务 3–5 的 CLI；**Produces:** 独立可运行 DAG、可审查提交脚本、规则 benchmark 和作业 ID 记录。

规则及依赖固定如下，动态列表仅从已验证 manifest 获取：

```text
prepare
  -> build_windows[chrom,batch]
  -> qc[chrom] -> max_gamma[chrom]
  -> gps_mmcp[chrom,batch]
  -> hsvm_order[所有必需 MMCP 元数据]
  -> hsvm[chrom]
  -> collect -> extract_boundaries
完整多分辨率验收时：extract_boundaries[resolution,signal] -> merge_boundaries[signal]
```

- [ ] 独立工作流通过 `snakemake -s rules/tad_staged.smk` 运行，不调用会启动项目其他分析的默认 `all`。窗口/batch 清单由 prepare checkpoint 生成；dry-run 阶段只读小型配置/清单，不读取整块 mcool。已有清单可直接构建完整 DAG。
- [ ] 使用全局资源 `tad_cpu`，值等于该作业实际向 Donau 请求的 CPU。controller 在单独 1 核作业内执行 Snakemake，子任务 `--resources tad_cpu=19`。每个运行科学代码的 rule 都声明此资源，包括短的收尾，不能漏掉 `localrules` 中的科学计算。
- [ ] 主计算 CPU 初始按 4 核批次，末尾不足时 1–3 核；QC、HSVM、汇总为 1，max-gamma 为实际候选数上限 5。`threads` 同时传入 CLI `--threads`，不再继承 prepare 阶段写入的 processors。核实当前安装的 Snakemake/executor 支持的语法再冻结版本。

全局资源声明及主要 rule 的连接模式：

```snakemake
resource_scopes:
    tad_cpu="global"

# 每个科学规则采用相同关系；线程数取自冻结 batch/阶段配置。
# threads: 本作业 CPU
# resources: tad_cpu=lambda wildcards, threads: threads
# shell: 对应阶段 CLI，显式 --threads {threads}
```

- [ ] TAD 专用提交器接收 `CPU RULENAME JOBSCRIPT`，验证正整数 CPU；显式使用项目根作为 cwd，生成唯一 wrapper，内部导出 `PYTHONDONTWRITEBYTECODE=1`、`OMP_NUM_THREADS=1`、`MKL_NUM_THREADS=1`、`OPENBLAS_NUM_THREADS=1`、`NUMEXPR_NUM_THREADS=1`。不要仅在提交端 export 后假定计算节点一定继承。
- [ ] 提交前记录文件内真实命令；wrapper 可执行，使用 `dsub -q arm -aa -R 'cpu=N' -o '<unique>_%J.out' -s <wrapper>`，不指定节点。内存与运行时长根据预检、队列真实限制和阶段记录确定；如果内存需要提高 CPU，则同时提高 `threads/tad_cpu` 并保持总预算，而不是绕过配额。现有未传 mem_mb 的适配器不能当作已落实内存请求。
- [ ] 实现假 dsub 记录器测试，不实际提交：捕获 CPU、cwd、输入脚本和日志，拒绝重复任务身份和输出冲突；验证区分返回的作业 ID 与工具日志。状态查询复用 `config/dsub_status.sh`，遇到未知状态不可擅自判成功。
- [ ] 集群环境 wrapper 必须保留已经检查的 Snakemake properties。`submit_worker -> config/dsub_submit_tad.sh -> submit_tad_job.submit` 整条链使用相同的非空输出集合和资源身份；不能因 wrapper 丢掉元数据而退回“脚本内容哈希就是任务 ID”。同一次字节读取用于元数据解析和脚本哈希，创建独占、只读的 `jobscript_<sha256>.sh` 快照；wrapper 只执行该快照，不能指向提交后可能修改的原文件。在 `submit_worker` 已验证 `properties`、安全路径并固定 `frozen_source` 后，构造 wrapper 的具体方式如下：

```python
outputs = properties.get("output")
if not isinstance(outputs, list) or not outputs:
    raise ValueError("worker requires a nonempty declared output list")
content = shell_script(["bash", str(frozen_source)], env)
header, body = content.split("\n", 1)
metadata = json.dumps(properties, sort_keys=True, separators=(",", ":"))
content = header + "\n# properties = " + metadata + "\n" + body
```

- [ ] 用假调度器测试上述实际调用链：同输出的新生成脚本不能产生第二次 live 提交；同输出不同 CPU/命令应拒绝冲突；缺输出、旧账户输出、通过软链接越出新账户的输出须在提交前拒绝。提交回复不明时保留 intent 并停止，不能盲目重试；提交子进程不继承锁文件描述符。
- [ ] 在计算节点对固定小型清单 dry-run；检查两个 chromosome 的 QC/gamma/HSVM 可并行、HSVM 必需汇总依赖存在、所有 batch 只执行一次。测试控制器及任务的并发申请之和不超过 20；`jobs=20` 不能替代这个断言。
- [ ] 必需科学产物必须参与调度恢复。`all` 除完成清单外，还要求稳定的 `collect/tads.bed`、`collect/tads.bedpe`、`collect/boundaries.bed`；collect 原子发布这些小型结果，规则显式声明三个输出。prepare 显式依赖科学 settings、seed 和对应源码身份，不能只依赖一个未变化的外层 JSON。
- [ ] 批次中动态产物在计算节点执行恢复预检，使用现有 `verify_manifest` 及当前输入/参数/源码身份检查，记录损坏产物的所属阶段。新增 `run_3dnetmod_staged.plan_resume(manifest: Path, run_root: Path) -> dict`，只读返回 `force_targets: list[str]`、`reasons: list[dict]` 和本次检查身份；每个 target 是具体的生产者清单路径，不是整个 rule 名称。launcher 在启动 Snakemake 前执行它，并用 `--forcerun` 传入这些路径；由 DAG 重跑必要的下游。每次启动只检查一次，重用已检查上游，避免对每个下游递归重算所有哈希。不删除输入、旧 attempts 或成功的无关批次。
- [ ] 所有支持的执行入口都必须执行上述恢复预检；直接执行 Snakefile 而没有本次匹配的预检凭证，应明确失败并提示使用阶段 launcher，不能报告“无需运行”后留下缺失 TAD。允许全新普通 dry-run 只展示 DAG，不启动科学工作；历史产物及 `--no-hooks` 路径不能绕过预检。阶段 CLI、worker CLI 和直接阶段函数在读取科学输入前拒绝登录节点。登录节点 dry-run 不读取或哈希大科学文件；只显示必要的计算节点预检。预检花费单列，首次运行的正常输入读取仍计入实际流程。
- [ ] 在计算节点对真实小型 Snakemake DAG 做恢复集成测试：分别删除最终边界、一个 batch 的 paired 文件、一个完成清单，以及修改 settings。普通重启须重建准确的生产者与受影响下游，并确认无关成功 batch 的内容、完成清单身份与修改时间均不变；完整结果重新通过科学比较。再用无变化的重启验证科学步骤不重算。仅测 `run_stage` 直接调用能够检测文件缺失，不算通过此项。
- [ ] 单独改变 CPU 数不得改变科学任务身份；改变科学参数必须使有关任务失效。验证完成后运行 `python -m pytest test/tad/test_tad_staged_submit.py test/tad/test_tad_staged_cluster.py test/tad/test_tad_staged_workflow_recovery.py -q`，并保留实际 DAG、假调度提交次数和真实恢复记录。
- [ ] 独立审查资源与路径后提交；不在此时替换现有生产入口。

**Done:** 规则能真正独立申请/释放资源，全局预算可验证，计算不落在登录节点。

## Task 7: 科学验收后执行两类性能实验

**Files:** Modify `scripts/benchmark_3dnetmod_staged.py`、`scripts/run_tad_staged_benchmark.sh`、`scripts/run_3dnetmod_staged.py`（校验事务复用）；Create `scripts/observe_tad_resources.py`、`scripts/report_tad_resources.py`、`test/tad/test_tad_resource_observer.py`、`docs/performance/3dnetmod-staged-performance.md`（仅填真实测量）。独立观测/补充报告优先不修改已冻结的科学入口；必须修改执行 wrapper 时建立新试验身份并重新科学验证。

**Consumes:** 冻结 R/N、共同小型 mcool、通过检查的 DAG；**Produces:** 科学对照报告、三轮原始计时、CPU/内存/队列时间线、正式性能报告。

试验工具 CLI 使用以下子命令，全部支持 `--experiment PATH`：
`prepare`（冻结输入/代码/环境）、`verify`（运行一对含科学追踪的检查）、
`paired`（已通过验证后的三轮控制计时）、`cluster`（分阶段真实作业对照）、
`report`（整理已有清单，不触发计算）。prepare 另接收 `--config PATH`。
其输出根从配置和唯一 run-id 构造，拒绝向 `legacy`、源 mcool 或旧环境写入。

- [ ] 完整科学预检按 20 核以内审核。初始 30–120 分钟估计已被实际完整追踪试验约 4 小时的记录修正；同规模新版预检暂按 2–5 小时估计，逐次核实。这是额外科学验收耗时，不是正常生产运行或性能结论，不得因此缩减原始工作量。报告实际脚本、输入及唯一输出/日志，核查 djob 中同名/同输入工作，再由 Codex 审核并 dsub。所有 XDG_CACHE_HOME、MPLCONFIGDIR、TMPDIR 指向本次新账户目录；优先使用本账户已验证的共同科学环境。
- [ ] `verify` 从共同输入完整运行 R/N，先比较预处理，随后 good/bad/chaos、gamma、seed/分区、HSVM、TAD/BEDPE/边界。任何缺失或未归因差异立即停止进入正式计时，定位最早分歧；保存失败证据，不覆盖后“重试直到成功”。
- [ ] 运行完整 `python -m pytest test/tad -q`，由计算节点执行；旧测试的精确要求保留，新测试按第 1 节独立分类。报告真实通过/失败/跳过数量，不能照搬历史 196 项。
- [ ] 修复受控资源报告的准入凭证覆盖问题：`build_report` 中完整科学/三对计时准入凭证与逐个 N 恢复检查凭证使用独立变量。回归必须同时提供三条有效 N 凭证和完整科学/三对计时证据，确认报告保留 N 的预检耗时，且下游 `require_controlled_receipt` 仍接受完整准入。缺 N 凭证仍失败，不删索引或降低门槛来绕过覆盖问题。
- [ ] 修复 `observe_tad_resources.py` 的受控 `run` 子进程回收：采样、读取或输出异常后也等待并回收自己启动的科学子进程，保留原异常和不完整计量状态；不改 argv、cwd、继承环境，不重试科学计算，不回收 `watch` 观察的外部进程。异常路径与正常退出均有实际回归。已有 `cluster-run` 的监督逻辑可复用，但不能改变受控 schema 或伪造完整资源证据。
- [ ] 上述修复先保存在独立草稿，由审查代理检查；正在运行的科学版本保持冻结。原作业终止后才将通过审查的最小补丁合入候选，执行受影响回归及必要完整检查，建立新的执行身份并完成匹配的科学验收，再提交正式控制计时。旧版精确通过不能充当修改后执行版本的准入凭证。
- [ ] 冻结解除后，针对已由源码确认的共享上游重复递归校验，复用现有 `_checks`：阶段入口内共用一次检查上下文，发布时建立全新的上下文；不得跨科学执行、独立重启或写入复用旧哈希。逐条核对期望哈希，保留循环、缺失、冲突、变更和路径替换检测；无法保证事务内无写入的对象保留新鲜检查。科学参数、具体恢复 target 和产物覆盖不变，不引入持久通用缓存。
- [ ] 用小型共享祖先 DAG 在计算节点记录普通非追踪路径的实际哈希调用/字节及清单访问次数；注入入口与发布之间及两次重启之间的变更，确认仍拒绝不一致产物。重跑受影响的恢复与科学对照后，再测普通运行的开销。详细追踪验收的耗时不能代替生产瓶颈证据；每条规则重算整个原 mcool 哈希的说法须以实际调用链核实。
- [ ] 通过后同一节点同一 20 核分配，按 `R1,N1,N2,R2,R3,N3` 顺序运行三对；每次独立空输出目录，R/N 同期不争抢 CPU。记录节点、启动结束、各阶段、CPU 秒、进程树内存和文件读写；计时工具与科学输出规则对两臂一致。
- [ ] cold 仅指没有该次算法缓存；不清共享系统页缓存。额外追踪、哈希、共同 mcool 抽取和报告生成单列，不计入某一臂独有开销；从共同输入读取到最终 4 kb 边界的完整工作路径都计时。
- [ ] 区分共有的额外实验检查和正常工作流完整性检查。N 的必要 `resume-check` 保留在主要端到端时间内，同时报告 `preflight_seconds`；不能静默减去它后宣称整条流程变快。修改计时边界或执行 wrapper 属于新试验身份，不能编辑旧清单哈希跳过重新验证。
- [ ] 固定分配控制实验中，不管内部用几核，真实成本始终按 `20 × 运行时长` 记录。按阶段估计的核时只能另标模型值。
- [ ] 控制实验一致性通过后，`cluster` 对 N 使用真实分阶段作业，R 使用原单作业调度。仍做三次交替对照，R/N 不同时占用同一 20 核试验额度；controller 1 核计入 N。检查计算节点是否具备调用 dsub/djob 的可用性；若不具备，采用仅轻量调度的获准控制位置并明确改变控制器记账，不能默认实验已完成。
- [ ] R 的 20 核作业运行期间不得另保留一个占资源的总控制作业；登录节点只用标准库作轻量提交/状态查询。各臂的预检、验后比较和报告放在单独的计算节点任务，与计时臂串行，计时外成本另外记录；全实验时间线也须满足 20 核总上限。
- [ ] 从真实作业记录计算下面两项，不把所有并行任务 wall 相加当成完成时间：

```python
def allocated_core_hours(jobs):
    return sum(job["allocated_cpus"] * (job["end"] - job["start"]) for job in jobs) / 3600.0

def elapsed_seconds(run):
    return run["all_targets_finished"] - run["first_submission"]
```

- [ ] 同时报告申请与实际分配 CPU；两者不同则分别计算，不混用。提交至启动属于排队，启动至完成属于资源占用；控制器等待子任务仍占用其 1 核。每臂保留全部三轮值，再给中位数比值和分布，不能选最快一次。
- [ ] 报告用户关心的并行占比时，给出每阶段 wall、CPU 秒、真实 worker 数和关键路径。固定节点控制实验按互不重叠的阶段区间计算多 worker 运行的 wall 占比；真实集群实验按时间线区间的并集统计，不能把不同染色体重叠时间累加。另列可并行阶段占比和 CPU 利用率，避免将“代码可并行”直接当成“20 核已用满”。测量前不虚构百分比或保证速度倍率。
- [ ] 使用独立、只读的计算节点进程树观测记录 PID+启动 ticks、所属 arm/stage/worker、单进程 CPU、同时 RSS/PSS、读写计数、epoch/monotonic 时间和采样缺口。观测进程计入现有分配并单列开销，不能在 R20 旁另申请 CPU；不读取环境凭据或其他任务。退出进程保留最后计数，缺失和采样损失保持 unknown/下界；GNU time 的 `%M` 不是同时全树峰值、`%I/%O` 不是字节，Snakemake TSV 也不能充当完整 CPU/IO 生命周期统计。
- [ ] 追加资源报告核对实际 Donau 分配、节点和外层作业排队，独立判断科学通过、三对计时有效及资源证据完整；不覆盖原报告。给并行时间并集及采样误差范围，不把分配核数当作活跃 worker。远端每个 cluster worker 必须有同分配内观测或等价现场计量；只有控制节点的观测无法补齐远端数据。未建立远端观测时保持此验收项未完成；若需要更改冻结 wrapper，版本化并重验，而非缩小验收范围。
- [ ] 报告最终科学状态、窗口/域覆盖、原始→最终总倍率、核时、实际 CPU 秒、峰值内存、队列延迟和恢复行为。若时间与核时存在折中，列出实测值，不替用户发明“明显增加”的百分比；不宣称累计倍率全来自 Snakemake。
- [ ] 审查代理从原始记录复算指标并核对输出覆盖后提交报告。

**Done:** 可重现的双染色体科学对照与真实资源报告；无结果一致性通过就无“优化成功”结论。

## Task 8: 仅对实测仍占主导的串行阶段追加并行

**Files:** Conditional Modify `scripts/python3_3dnetmod/heatmap_removal.py`、`scripts/run_3dnetmod_staged.py`、`rules/tad_staged.smk`；Test `test/tad/test_tad_staged.py`。

**Consumes:** 任务 7 各阶段真实计时；**Produces:** 保留或撤回的额外热点改动及独立对照证据。

- [ ] 对剩余热点列出其 wall、CPU 时间和关键路径占比。若 QC 不是关键瓶颈，保持每染色体单核，不为了“全部并行”增加任务。
- [ ] 若 QC 值得改，提取 `collect_qc_metrics`、`reduce_qc_metrics`、`apply_qc_thresholds` 三个普通函数，接口均为输入/输出清单路径。收集阶段按 batch 输出原每窗口的有序统计列表；归约阶段按原 chromosome/superregion/window 顺序恢复原列表并执行原 NumPy 均值，不能对批次均值再平均；应用阶段共享同一归约结果。
- [ ] 新规则为 `qc_metrics[batch] -> qc_reduce[chrom] -> qc_apply[batch] -> qc_collect[chrom]`，good/bad/chaos 输出和有效 settings 与旧 QC 对照。若额外排队/读写抵消收益，恢复 task 4 的简单路径。
- [ ] 不把 gamma/seed 或 Louvain 节点更新拆成大量集群作业；历史细粒度调度并未获得稳定收益。其他热点只有新增计时证据时才列入具体改动。
- [ ] 修改后重新执行受到影响的科学对照及 R/N 配对计时；不能把局部阶段倍率乘到旧总体倍率上。

**Done:** 保留的每一项追加并行都有科学与性能证据；不必要改造明确不进入生产。

## Task 9: 完整 mcool、balanced 与正式接入

**Files:** Create `scripts/prepare_tad_staged.py`、`rules/tad_staged_core.smk`、`test/tad/test_prepare_tad_staged.py`、`test/tad/test_tad_staged_main.py`、`docs/adr/0003-3dnetmod-staged-workflow.md`；Modify `scripts/tad_from_mcool.py`（复用精确全局 scale，不改原行为）、`scripts/run_3dnetmod_staged.py`、`scripts/tad_staged_cluster.py`、`scripts/tad_config.py`、`rules/tad_staged.smk`、`Snakefile`、`rules/tad.smk`、`README.md`；Tests 同时复用上述恢复测试及现有 raw/balanced 测试。

**Consumes:** 通过试点验收的新流程；**Produces:** 完整输入兼容证据、采用决定和可恢复生产入口。

生产准备接口与基准实验分开。新增生成器提供两个计算节点子命令，入口固定如下：

```text
prepare_tad_staged.py scale --mcool ORIGINAL.mcool --sample SAMPLE
    --resolution 4000|8000|20000 --output SCALE.json
prepare_tad_staged.py manifest --config config/config-yjwang25.yaml
    --mcool ORIGINAL.mcool --sample SAMPLE --signal raw|balanced
    --resolution 4000|8000|20000 [--scale-artifact SCALE.json]
    --run-root UNIQUE_ROOT --output INPUT.json --settings-output SETTINGS.txt
```

`manifest` 输出的 `purpose="production"` 明确区别于科学验证清单；生产不需要
参考源码目录、Git 导出、裁剪文件或计时工具。验证模式继续要求完整参考身份，
不能用“没有参考目录”静默跳过科学比较。生产 collect 调用原收集器，不设置
`TAD_BENCHMARK_TIMING` 来规避基准依赖。沿用单一阶段入口，不复制科学算法。

- [ ] 先写生产生成器失败测试：raw 在没有 weight 时仍可准备且不读全局 scale；balanced 缺 factor、错分辨率、错源文件、改过的 scale receipt 都失败；默认 chromosome 顺序等于源顺序去掉配置 exclusions；没有参考目录的 production 可运行，verification 缺参考仍失败。使用原导出代码快照作为 oracle，不以新 helper 校验自己。
- [ ] 用 `effective_d_config`、`render_settings` 和现有 tag 生成函数发布科学设置；绑定实际 seed/bad-region 文件及源码身份。生产支持完整染色体或显式的整染色体子集；未经实现的部分坐标要拒绝，不能仅写入 `regions` 元数据后声称已裁剪。校验 URI 内分辨率与请求一致。所有产物先原子发布，再写成功清单；无变化重启复用，失败的旧 attempts 保留。

- [ ] 正式 balanced 从完整 mcool 计算原 keep 集合及全局 `sum(count)/sum(count*w1*w2)`，包含有效 trans，然后各 chromosome 只读 cis。第一版保持原 NumPy 归约方式；只计算一次并固定因子，不把各 chromosome 的部分和重新求和冒充逐位一致。
- [ ] scale 的独立规则记录输入分辨率、weight、keep 规则与源码身份，CPU/内存按实际需要申请。索引读取改变数据范围前，先应用原全局 scale；保持六位文本舍入和 log2 guard。缺 weight 必须报错，不隐式 rebalance。
- [ ] 每个完整源文件身份及分辨率只有一个全局因子，所有 chromosome/batch 共用；先验证 `scale_artifact` 的路径/哈希、源身份、分辨率、`bins/weight`、factor 的 float/hex 一致性，再把数值交给读入模块。排除染色体发生在原导出之后，不能把 exclusions 从全局求和中删掉。scale receipt 和生成器源码须进入 prepare/resume 依赖。
- [ ] 在计算节点准备/预检中建立可信的源内容凭证，绑定完整 mcool 的 SHA256、实际文件身份、URI/weight 和 scale 来源。只按大小/mtime 判断不能覆盖同大小且恢复 mtime 的内容变更；没有可核验的不可变生命周期时，独立重启必须重新检查内容。不能仅凭含旧哈希的 JSON 宣称原文件不可变，也不能为补足来源合同而在每个 worker 重读全文件。保留 raw 无 weight 的行为，增加同元数据内容变更及 scale 凭证篡改的实际回归。
- [ ] 用带 trans 且 cis/全局缩放明显不同的小型测试证明不会意外改成局部 scale；再验证完整原 mcool 中 A06/A07 的中间数值和结果。明确全基因组 scale 阶段仍可能有内存/读取成本。
- [ ] 先在计算节点读取完整源的 bins/nnz 等元数据，按原全数组归约估算内存并审核资源；不能为降低内存改成分块求和。分别计算 4/8/20 kb 三个全局 factor，记录实际内存及耗时，再进入完整 A06/A07 对照。
- [ ] 使用完整 H1394 mcool，在 R/N 相同 settings 中选择整条 A06/A07；扩展 4/8/20 kb × raw/balanced 共六种配置，即十二次双染色体科学执行。先完成一种，再依次扩展；中间数值、分区、最终 TAD/BEDPE/边界及覆盖均验收。按实际进度逐次审核，不一次启动全样本生产。
- [ ] 分别以原始版检查全空互作、零 bin、极短染色体、首/中/末空染色体、末端空组、QC 全部拒绝、header-only 社区、坏区域和排除染色体。原导出全空时的 `TAD_EMPTY_INTERACTIONS` 失败不能改成成功空文件；scale 为零或非有限的病例先比较原始完整链，未经验证不得标成支持或等价，也不能替换成 1 或局部因子。NaN/Inf/极小值不在缩放后增加原算法没有的过滤。
- [ ] 在有效真实结果及小型 DAG 上验证部分 scale/settings 写入、缺失 batch/最终文件、seed/weight/source 改变的恢复。公共输出损坏也必须触发其生产者；正常重启不重复生成合法 scale 或 settings，不使所有上游无故失效。
- [ ] 完整验收前独立入口保持显式选择；现有生产方法默认不变。通过后才更新主 Snakefile 的规则选择和配置，最终产物路径/格式兼容，避免两套规则同时争抢相同输出。
- [ ] 主入口增加显式 `tad.method` 选择，每次只启用一种 TAD 生产者。当前单 manifest Snakefile 有自己的 `all` 和全局路径，不能直接 include 后声称已支持多样本。固定 20 核内部运行阶段 DAG 仅为兼容/控制模式，不作为按阶段释放集群资源的完成证据；正式路径须直接调度每个阶段，不能由已占 20 核的规则再启动独立集群。
- [ ] 将阶段规则提取到 `rules/tad_staged_core.smk`，不包含自己的 `all` 或 singleton JSON 加载。每个 run 路径和 checkpoint 具有 `{sample}/{signal}/{resolution_label}`，另加 chromosome/batch；将 `prepared()` 改为 `prepared(wc)`，`batch_info(batch)` 改为 `batch_info(wc)`，所有展开只读取该 run 的已验证清单。原全局 `hsvm-order` 仍汇集该 run 的所有区域组，不在 signal/resolution 之间混用候选。
- [ ] 主 Snakefile 条件加载上述共享规则，新增只包含既有 `TAD_ALL_OUTPUTS` 的 `tads_all` 目标。用专用 1 核 TAD 控制器启动原生阶段 DAG，统一 `tad_cpu=19` 和已审查提交链；不使用历史通用启动器的 10 核控制器、`-j1000` 或其他分析默认资源。scale/settings/prepare/各科学阶段/public publication/boundary/multires 都声明实际 CPU，并真正由 Donau 申请和结束后释放。独立入口复用同一核心规则和资源政策。
- [ ] 在提交控制器前获得本账户本项目单个活跃 TAD 控制器租约，区别于每个 run 的同输出去重锁。重复启动不能再分配一个等待的控制器或建立第二套 19 核预算。控制器失效后先核对持久提交登记中的仍存活 workers、未知提交 intent 和实际配额；不能把父任务退出当作所有子任务已结束，也不能在未核实资源释放前接管。
- [ ] 保持公共路径 `tads/{sample}.{4kb|8kb|20kb}.{raw|balanced}.3dnetmod.bed/.bedpe`、`tad_boundaries/{sample}.{resolution_label}.{signal}.boundaries.bed` 及同信号 multires 文件，复用现有 boundary/merge 规则。实际主 DAG 测试已经完成的 legacy 输出能正常复用，不能仅为了补新账本重算或伪造 staged 来源；不完整输出按明确恢复规则处理。
- [ ] 多 run 资源集成测试使用至少两个 sample、两个 signal/resolution 及相同 chromosome/batch 名，证明不串结果且共享一个 19 核任务预算。覆盖重复启动、控制器失败后仍有 worker、未知提交回复、正常恢复及已有 legacy 输出。真实调度时间线应显示串行尾部仅占控制器 1 + 科学任务 1 核；只有科学和真实资源释放均通过才算正式接入完成。
- [ ] ADR-0003 记录采用范围、证据、最终容差/随机处理政策、资源默认值与回退入口。ADR-0002 的历史测试结果不重写；若新方案使用了数值容差，明确区别于旧方案的逐位声明。
- [ ] 独立审查整个范围并运行必要集成检查；只提交本重构相关文件，生产推广报告真实限制。

生成器测试在经审核的计算节点执行：

```bash
python -m pytest test/tad/test_prepare_tad_staged.py test/tad/test_tad_staged_scale.py test/tad/test_tad_staged_workflow_recovery.py -q
```

预期：上述具体 source-oracle、factor 来源、无参考生产、空输入和恢复检查均通过；
仍需另外完成六种真实配置及主 DAG 科学对照，测试通过不能替代它们。

**Done:** 完整 mcool 的 balanced 语义、原始版科学结果、原生阶段调度/资源释放和公共输出兼容均有直接证据，才将新流程设为正式方法；固定 20 核的兼容桥接不能替代资源目标。

## 3. 首批作业的审核与交付清单

实施代理完成脚本后，主代理在提交前逐项检查并向用户报告：

- [ ] 任务名含阶段与唯一 run-id；准确命令/可执行脚本、arm 队列与 `-aa`。
- [ ] CPU、内存限制和预计时长足以完成对应阶段，所有并发任务预算不超过 20。
- [ ] 源输入可读，R/N 环境相同，原始内核导入路径没有串到优化版。
- [ ] 新输出位于 `results/3dnetmod-snakemake-10mb/<run-id>/`；日志位于 `logs/3dnetmod-snakemake-10mb/<run-id>/`；缓存与临时数据在本账户对应 tmp 中。
- [ ] djob 核查没有同一工作已经排队/运行；唯一 append 日志包含 `%J`；不指定节点，不覆盖原始数据。
- [ ] 对照清单、成功条件和失败恢复可审查；审核通过后直接提交，无须普通资源再确认。

以上是所需交付和验收条件，不以“已有源码”代替完成证明；各任务状态按计算日志、科学比较和独立审查逐项登记。
任务 7 的交付物为：`comparison.json`、逐规则 benchmark、Donau 作业资源表、
R/N 三轮时间线、失败/恢复记录和简明性能报告。任务 9 才交付正式采用决定。

## 4. 计划自检与依据

- 输入/窗口精确性：任务 2/3；固定 seed、QC/HSVM 统计范围与排序：任务 4/5。
- 全局 20 核、不同 CPU 下结果相同、计算节点与路径安全：任务 6/7。
- 原始参考 R、当前优化开发基底、两臂共同输入：任务 1/2/7。
- 数值/随机例外不掩盖结果差异：第 1 节、任务 1/5/7；正式 balanced：任务 9。
- 用户此前已选择代理实施与审查，本计划不重复询问执行模式。
- 科学定义见 `CONTEXT.md`、`docs/adr/0001-3dnetmod-raw-and-balanced-signals.md`、`docs/adr/0002-3dnetmod-exact-performance.md`；架构决定见对应设计文档。
- [Cooler 官方索引读取 API](https://cooler.readthedocs.io/en/latest/api.html#cooler.Cooler.matrix)。
- [Snakemake 官方规则、资源作用域及 benchmark](https://snakemake.readthedocs.io/en/stable/snakefiles/rules.html)。实际安装版本须在计算节点核实；文档版本不是当前环境已经验证的版本。
- [Snakemake 指定生产者重跑与默认失效条件](https://snakemake.readthedocs.io/en/stable/executing/cli.html#execution)：`--forcerun` 可指定文件；不能把 `--rerun-incomplete` 当成已删除隐藏产物的自动发现机制。
- 本次补强依据：[独立集成审查](../../../.superpowers/3dnetmod-staged/reviews/integration-review.md)。该报告确认提交链元数据丢失与 manifest-only DAG 两项问题；它不构成实际科学一致性或性能通过证据。任务 6 必须修复并验收这些问题后才进入真实分阶段集群实验。
- 任务 9 的具体边界依据：[生产路径只读审计](../../../.superpowers/3dnetmod-staged/task9-production-path-audit.md)。该审计是源码证据与待实施范围，不是完整输入/科学/性能的通过记录；执行状态以[任务台账](../../../.superpowers/3dnetmod-staged/progress.md)为准。
- 任务 7 的计量补强依据：[性能测量只读审计](../../../.superpowers/3dnetmod-staged/task7-measurement-audit.md)。其结论区分已采集指标和采样/归因缺口，不包含速度或并行占比的实测结论。
- 2026-10-13 受控计量修复的源码依据：[准备包审查报告](../../../.superpowers/3dnetmod-staged/task7-controlled-launch-report.md)。报告定位准入凭证变量覆盖与受控观测异常绕过子进程回收；静态准备包不是可提交或运行通过的证据。
