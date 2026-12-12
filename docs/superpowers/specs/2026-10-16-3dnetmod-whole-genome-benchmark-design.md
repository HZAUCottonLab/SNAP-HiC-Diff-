# 3DNetMod 全基因组性能基准设计（L128，4kb，raw）

状态：需求已通过逐轮问答澄清，待用户批准本文后可进入实施计划。
实施计划：[2026-10-16-3dnetmod-whole-genome-benchmark.md](../plans/2026-10-16-3dnetmod-whole-genome-benchmark.md)（尚未编写）。

## 1. 目的与范围

### 1.1 要回答的问题

在**全基因组规模**上，把 3DNetMod 的两个版本放在**相同的输入、相同的数值环境、相同的节点上**跑，
量化比较它们的计算效能：

- 端到端完成时间（wall time）
- 核效率（申请多少核、实际用满多少核、平均活跃核数）
- 核时消耗（集群计费口径）
- 内存占用
- I/O 强度与中间产物规模
- 调度与排队成本

### 1.2 范围（已确认）

| 项 | 值 |
|---|---|
| 样本 | L128 |
| 输入 | `/share/home/xhhuang24/project/PanTE/compare_mtx_v2/rawdata/All_samples/L128.mcool`（软链到 `SV/result/L128.mcool`） |
| 分辨率 | 4 kb |
| 信号 | raw |
| 染色体 | 全部 26 条（HC04_A01–A13，HC04_D01–D13） |
| 基因组规模 | 2297.2 Mb，4 kb 下 574,308 bins |
| 超区域总数 | **3825**（按代码 `plan_windows` 逻辑逐染色体计算，见 §3.2） |

### 1.3 非目标

- **不包括 8 kb / 20 kb**，不包括 balanced 信号。本次只覆盖 4 kb + raw。
- **不包括 V1 归因臂**。用户明确选择 2 臂（R + N），只拿总加速比，不做"算法优化 vs 流程重构"的分解。
- 不覆盖除 L128 外的其他样本。单样本结论不外推到"本方法普遍加速 X 倍"。
- 不改动科学算法、参数、种子、精度或输出覆盖。

### 1.4 反目标（什么情况算失败）

- 为了跑得快而减少 gamma、随机重复次数或中间产物覆盖。
- 用配置的线程数冒充实际并行度（软著材料里明确禁止，见 `2026-09-30-patent-software-copyright-design.md`）。
- 两臂用了不同的输入、数值环境或节点型号，导致数字不可比。
  （**注**：两臂线程数不相等是**有意为之**，见 D12——本项目比较的是「原始方法与重构方法各自按其设计运行时」的效能，
  而不是「同核数下的纯算法效率」。因此评估时必须同时报告 wall、CPU 秒、核时与平均活跃核数。）
- 只报 wall time 不报核时，掩盖"用更多机器换更短时间"。
- 科学结果与原始版不一致却未定位原因。
- **为省时间而丢弃或跳过任何阶段的中间产物**（见 D13）。

## 2. 两个待比较的版本

| 代号 | 名称 | 代码来源 | 执行方式 |
|---|---|---|---|
| **R** | 原始参考版 | git commit `7c4dd8a5f785b75bd7844c12c0eeaa2f2b146dcc`，运行时用 `git show <commit>:scripts/python3_3dnetmod/<file>` 抽取到冻结目录 | 单次 `run_3dnetmod.py` 调用，3 个阶段，`settings.processors` 控制进程池 |
| **N** | staged Snakemake 版 | 当前 `scripts/python3_3dnetmod`（即 ADR-0002 采纳的 `f87ce8a` 优化代码）+ `rules/tad_staged.smk` / `rules/tad_staged_core.smk` | Snakemake `cluster-generic` 执行器，每个 rule 提交一个 Donau 作业 |

**已核实**：20 Mb 试点的 R 臂确实运行了 `7c4dd8a5` 的原始代码（`benchmark_3dnetmod_staged.py:30` 定义 `REFERENCE_COMMIT`，`export_sources` 在 241–253 行从 git 抽取），不是当前优化代码。这个机制直接复用。

**N 臂代码必须固定到工作树快照，不能依赖 HEAD**（已实测）：

| 文件 | HEAD blob | `7c4dd8a5` blob | 工作树 blob |
|---|---|---|---|
| `genlouvain.py` | `b36ebff5` | `b36ebff5`（相同） | `ad07e03e` |
| `get_variance.py` | `eb6c4fdf` | `eb6c4fdf`（相同） | `62a25d02` |
| `get_similarity_consensus.py` | `259e3330` | `259e3330`（相同） | `4de2c994` |

**HEAD 的这三个 blob 与原始版 `7c4dd8a5` 完全相同**——ADR-0002 的优化当前**尚未提交**，
只存在于工作树。因此任何从干净 checkout 出发的构建都会静默地跑未优化的 N 臂。
实施必须用 `export_sources(current_root=REPO)` 冻结工作树并记录哈希清单。

**重要说明**：N 臂内含 `f87ce8a` 的算法优化，因此 R→N 的比值是**端到端总加速**，同时包含算法优化与流程重构两块贡献。用户已确认只要这个总数，不做归因；报告中必须逐字说明这一点，不得把全部收益归功于 Snakemake 重构。

## 3. 已核实的执行模型

### 3.1 R 臂：单作业 + 扁平队列 + 动态进程池

`run_3dnetmod.py:19-23` 定义三个阶段，顺序执行；`rules/tad.smk:77-134` 一个
`(sample, resolution, signal)` 组合一次调用。

| 阶段 | 并行方式 | 实际用核 |
|---|---|---|
| preprocess 阶段一（按样本切分） | `Pool(min(20, 1))` | 1 |
| preprocess 阶段二（按染色体切窗口） | `Pool(min(20, 26))`，工作单元 = 一条染色体 | 20 |
| bad-region 检测 | **`for chr in ...` 串行循环**，无进程池 | 1 |
| max-gamma 估计 | 每条染色体内部 `Pool(min(20, ≤5))` | 5 |
| **GPS/MMCP 主计算** | `Pool(min(20, 全部 3825 个超区域))`，工作单元 = 一个超区域 | **20** |
| HSVM | **`for chr in master_community_dict:` 串行循环** | 1 |

依据：`scripts/python3_3dnetmod/processor_limits.py:11-23`（`worker_count` = `min(processors, work_items)`）、
`scripts/python3_3dnetmod/3DNetMod_GPS_MMCP.py:198-204`、`scripts/python3_3dnetmod/3DNetMod_HSVM.py:120`、
`scripts/python3_3dnetmod/find_bad_regions.py`（全为 for 循环，无 Pool）。

**推论**：R 臂在 **preprocess 阶段二** 与 **GPS/MMCP 主计算** 两处能吃满 20 核；
bad-region 与 HSVM 两个串行阶段只用 1 核，其余 19 个核空闲。
这是 R 臂在全基因组下的固有结构浪费，也是 N 臂可能受益的地方——
但这属于「观察到的现象」，不是本次要断言的结论。

（更正：本文早先版本称「R 臂只在 GPS/MMCP 吃满 20 核」，与上表第 2 行自相矛盾。
`7c4dd8a5:3DNetMod_preprocess.py:113` 对 `complete` = 样本 × 染色体 = 1 × 26 建池，
`worker_count` 取 `min(20, 26)` = 20，故 preprocess 阶段二同样饱和。）

### 3.2 N 臂：8 个阶段，每个 rule 一个作业

`rules/tad_staged_core.smk` 的规则与当前线程设定：

| # | rule | 触发单位 | 当前线程 | 并行能力 |
|---|---|---|---|---|
| 1 | `tad_staged_prepare` | 全局 1 次 | 1 | 本质串行 |
| 2 | `tad_build_windows` | 每个 batch | `batch_info["cpus"]` | **真并行**：`map_workers` 起 `min(threads, 任务数)` 个进程 |
| 3 | `tad_qc` | 每条染色体 | 1 | **串行**（代码内无 Pool） |
| 4 | `tad_max_gamma` | 每条染色体 | `TAD_STAGED_GAMMA_CPUS`（默认 5） | 上限 5（科学参数） |
| 5 | `tad_gps_mmcp` | 每个 batch | `batch_info["cpus"]` | **真并行**：同 build-windows |
| 6 | `tad_hsvm_order` | 全局 1 次 | 1 | 本质串行 |
| 7 | `tad_hsvm` | 每条染色体 | 1 | **串行**（代码内无 Pool） |
| 8 | `tad_collect` | 全局 1 次 | 1 | 本质串行 |

超区域数按染色体分布（4 kb，stride = 150 − 100 = 50，每 3 个窗口一组）：

| 染色体 | Mb | bins | 超区域 | 染色体 | Mb | bins | 超区域 |
|---|---:|---:|---:|---|---:|---:|---:|
| HC04_A01 | 119.5 | 29877 | 199 | HC04_D01 | 65.9 | 16480 | 110 |
| HC04_A02 | 108.5 | 27113 | 181 | HC04_D02 | 73.1 | 18276 | 122 |
| HC04_A03 | 113.4 | 28353 | 189 | HC04_D03 | 54.9 | 13722 | 91 |
| HC04_A04 | 89.2 | 22306 | 149 | HC04_D04 | 59.5 | 14872 | 99 |
| HC04_A05 | 113.1 | 28269 | 188 | HC04_D05 | 67.2 | 16800 | 112 |
| HC04_A06 | 128.2 | 32056 | 214 | HC04_D06 | 66.9 | 16731 | 111 |
| HC04_A07 | 98.9 | 24725 | 165 | HC04_D07 | 60.7 | 15174 | 101 |
| HC04_A08 | 126.4 | 31597 | 210 | HC04_D08 | 71.7 | 17935 | 119 |
| HC04_A09 | 87.6 | 21899 | 146 | HC04_D09 | 56.0 | 13992 | 93 |
| HC04_A10 | 118.2 | 29543 | 197 | HC04_D10 | 68.9 | 17225 | 115 |
| HC04_A11 | 124.3 | 31088 | 207 | HC04_D11 | 73.4 | 18352 | 122 |
| HC04_A12 | 109.2 | 27290 | 182 | HC04_D12 | 64.8 | 16211 | 108 |
| HC04_A13 | 112.6 | 28148 | 187 | HC04_D13 | 65.1 | 16274 | 108 |
| | | | | **合计** | **2297.2** | **574308** | **3825** |

### 3.3 N 臂当前的 batch 机制（本次要取消）

`scripts/run_3dnetmod_staged.py:471-484` 按 `batch_size` 把每条染色体的超区域切成若干块：

```python
for chrom in run["chrom_order"]:
    names = [item["id"] for item in actual if item["chrom"] == chrom]
    for index in range(0, len(names), size):
        chunk = names[index:index + size]
        batches.append({"id": ..., "superregions": chunk, "cpus": min(cpus, len(chunk))})
```

实际 batch 数（逐染色体切分，尾部零头单独成块）：

| batch_size | batch 数 |
|---:|---:|
| 4（试点遗留） | 967 |
| 20 | 205 |
| 50 | 89 |
| 214（整条染色体） | 26 |

**每个 batch 变成一次独立的 `build-windows` 触发和一次 `gps-mmcp` 触发，即两个 Donau 作业。**

I/O 放大：`tad_window_inputs.py:113-114` 的 `_chromosome_input` 带
`@lru_cache(maxsize=1)`，一个进程内只能缓存一条染色体；`run_3dnetmod_staged.py:337-342`
因此在 fork 前预加载该染色体像素，且强制「一个窗口批次只能含一条染色体」。

于是**每条染色体被切成几个 batch，它的 mcool 像素就被重读几遍**：

| batch_size | build-windows 作业数 | mcool 读取总量（相对全基因组一遍） |
|---:|---:|---:|
| 4 | 967 | ≈ 37 倍 |
| 20 | 205 | ≈ 9 倍 |
| 50 | 89 | ≈ 3.5 倍 |
| 整条染色体 | 26 | ≈ 1 倍 |

**好消息**：`tad_gps_mmcp` **完全不读 mcool**。`task_inputs`（`run_3dnetmod_staged.py:374-378`）
只筛出本超区域的 `*final.bed` 和 `*finalpvalues.counts` 加染色体 QC 产物，
`collective()` 全程不碰 mcool。I/O 放大只发生在 `tad_build_windows` 这一层。

### 3.4 硬编码的 19 核预算（必须先解除）

| 位置 | 内容 |
|---|---|
| `scripts/tad_staged_cluster.py:312` | `--cores 20 if mode != "cluster" else 19` |
| `scripts/tad_staged_cluster.py:313` | `--resources tad_cpu=19` |
| `scripts/tad_staged_cluster.py:316` | `--jobs 19` |
| `scripts/tad_staged_cluster.py:517` | `not 1 <= args.cpus <= 19`（**每个 worker 的硬上限**） |
| `scripts/tad_staged_cluster.py:661` | `if record["allocated_cpus"] > 19` |
| `scripts/tad_staged_config.py:62` | lease 校验 `controller_cpus == 1 or worker_cpus != 19` |
| `scripts/tad_staged_config.py:86` | `production DAG requires --resources tad_cpu=19` |
| `scripts/tad_staged_config.py:92-93` | DAG token 校验：必须含 `tad_cpu=19`，且任何其它 `tad_cpu=` 值都报错 |
| `rules/tad_staged.smk:23-24` | `if not 1 <= TAD_STAGED_GAMMA_CPUS <= 19` |
| `scripts/benchmark_3dnetmod_staged.py:1274` | `--resources tad_cpu=19`（候选命令模板） |
| `rules/tad_staged_core.smk` | `resources: tad_cpu=lambda wildcards, threads: threads`（声明 N 线程即消耗 N 个配额） |

**共 11 处、跨 4 个文件**（早先版本误记为 5 处，且 `:310` 引用有误，实为 `:313`）。

**后果**：任何 `threads > 19` 的 rule 申请超过池子配额，Snakemake 直接拒绝调度，流程卡死。
用户要求「指定 36 线程就必须用满 36」，因此这 11 处必须全部参数化为一个全局预算变量。
**只改其中几处会留下仍然生效的拒绝点**——特别是 `tad_staged_config.py:92-93`
（拒绝任何 `tad_cpu != 19`）与 `tad_staged_cluster.py:517`（拒绝任何 `cpus > 19`），
两者任一未改，36 线程仍然跑不起来。

### 3.5 集群约束（已核实）

来源：`~/.claude/skills/hpc-donau/references/node-states.md`

| 队列 | 节点 | 核数 | 内存 | 每核内存 |
|---|---|---:|---:|---:|
| `arm` | agent-ARM-{01-43} | 128 | 512 GB | 5 GB |

- 36 线程 → 内存上限 180 GB，容量充足。
- `dsub` 提交时必须同时给 `-q arm` 和 `-aa`。
- 计算节点离线，conda 环境必须在登录节点预建。

## 4. 已确认的设计决策

| # | 决策 | 用户选择 |
|---|---|---|
| D1 | 比较臂数 | **2 臂（R + N）**，只要总加速比。R = 原始 3DNetMod（`7c4dd8a5`），N = 本次重构的分染色体 Snakemake 流程 |
| D2 | 输入规模 | L128，4 kb，raw，26 条染色体全部 |
| D3 | 机器预算 | 充足；集群为共享资源，其他用户也在使用，不要求独占 |
| D4 | benchmark 框架 | **改造 `benchmark_3dnetmod_staged.py`**，不绕过 |
| D5 | N 臂执行模式 | **`cluster` 模式**：每个 rule 提交一个 Donau 作业 |
| D6 | **N 臂并行粒度** | **按染色体拆分**：一条染色体一个计算任务。`batch_size` 取 ≥ 单条染色体最大超区域数（214），切分自然退化为「一染色体一批」 |
| D7 | 线程设定 | **每个 rule 按自己的设定值；给了 36 就必须跑满 36**（结构上做不到的阶段见 §4.1） |
| D8 | 不能并行的部分 | **保持串行**，不新写并行层 |
| D9 | 全局核预算 | 参数化（具体值待定，见 §8） |
| D10 | controller | 不参与 3DNetMod 计算，**不计入主指标**，单独记录其 CPU 开销 |
| D11 | `hsvm-order` 全局 barrier | **保留，不拆分**。`tad_hsvm` 继续等全部染色体 gps-mmcp 完成 |
| D12 | 两臂线程数不相等 | **不做对齐处理**。两臂按各自设计运行，评估时并列报告 wall、CPU 秒、核时、平均活跃核数，由读者判断差异来源 |
| D13 | 中间结果保留 | **所有阶段产物必须保留**，重跑时复用，不得因重算而重新生成昂贵步骤 |

### 4.1 D7 的现实边界（必须在报告中如实说明）

「给了 36 就必须跑满」对以下阶段成立或部分成立：

| 阶段 | 任务数 | 设定线程 | 能否跑满 | 说明 |
|---|---|---:|---|---|
| `tad_build_windows` | 26 | 36 | ✅ 可（多数染色体） | 单条染色体 91–214 个超区域，≥36 时可吃满；D06/D03 等小染色体（91–99 个）也够。**一任务一染色体，`maxsize=1` 缓存无需改动** |
| `tad_gps_mmcp` | 26 | 36 | ✅ 可 | 同上，独立超区域天然可并行 |
| `tad_max_gamma` | 26 | 5 | ⚠️ 单任务上限 5 | `consideration_size = 5` 是科学参数不可改；26 个任务并发时全局可达 130 核 |
| `tad_qc` | 26 | 1 | ❌ 否 | 代码内是串行 for 循环，D8 决定不改 |
| `tad_hsvm` | 26 | 1 | ❌ 否 | 同上 |
| `prepare` / `hsvm-order` / `collect` | 各 1 | 1 | ❌ 否 | 本质是全局串行步骤 |

**D6 生效后的实际切分**（`batch_size` ≥ 214，逐染色体切分自然退化）：

| batch_size | batch 数 | 每批超区域数 | 每批 CPU |
|---:|---:|---|---|
| 20（旧） | 205 | 1–20 | 1–20 |
| **≥ 214（采纳）** | **26** | **91–214** | **36** |

**作业总数**：26（build-windows）+ 26（qc）+ 26（max-gamma）+ 26（gps-mmcp）+ 26（hsvm）
+ 1（prepare）+ 1（hsvm-order）+ 1（collect）= **133**，另加 1 个 controller。

**因此**：报告中必须区分「设定线程」与「实测活跃核数」。对串行阶段，
如实记录其实际只用 1 核，不得声称跑满。

### 4.2 mcool 重复读取问题（已量化并解决）

**先前判断的修正**：§3.3 把 I/O 放大归因于 `_chromosome_input` 的 `@lru_cache(maxsize=1)`。
**这是错的。** 放大真正来自**作业数**——957 个 batch 是 957 个独立进程，每个进程都要读它那条染色体；
缓存大小从 1 调到 26 并不能解决，只要进程数不变，每个进程照样重读。
反过来说，在 D6「每 rule 一个任务」的设计下，`maxsize=1` 已经足够。

**实测内存量级**（从 L128 4kb 的 `indexes/bin1_offset` 与 `bins/chrom` 计算）：

| 项 | 值 |
|---|---|
| 全基因组存储像素总数 | 932,636,580 |
| 单条染色体像素常驻（bin1 + bin2 + value） | 最大 1.75 GB（HC04_A01），平均 861 MB |
| 26 条全部常驻 | 22.38 GB |
| arm 队列 36 线程的内存上限 | 180 GB（36 × 5 GB/核） |

26 条全常驻只占内存上限的 12%，不构成约束。

**采用的解法（方案 B，改动最小）**：保持 `maxsize=1`，只解除单染色体限制。

依据：单个任务内 worker 的 chunk 是连续切分（`run_3dnetmod_staged.py:344-346`），
超区域按染色体顺序排列，因此每个 worker 只触及 1–2 条染色体；
26 条由 36 个 worker 分摊，每条只被 1–2 个 worker 读到，
**总读取量 ≈ 一遍全基因组（约 22 GB）**，与原始版持平，无任何放大。

需要改动的两处：

1. `scripts/run_3dnetmod_staged.py:337` 的 `if len(chroms) != 1: raise ValueError("window batch must contain one chromosome")`
   → 解除，允许一个任务跨染色体
2. `scripts/run_3dnetmod_staged.py:339` 的父进程预加载目前只预载 `next(iter(chroms))`
   → 跨染色体时改为预载首条、由子进程按需加载（fork 后子进程经 COW 共享父进程缓存页，不会 ×36）

**注意**：`build_superregion` 调用 `_read_pixels(..., include_trans=True)`
（`scripts/tad_window_inputs.py:117`），上述 22.38 GB 已含 trans 像素。
单次读取期间的临时副本峰值约为单条染色体的 2–3 倍（≤5 GB），远低于内存上限。

### 4.3 中间产物保留与重跑复用（D13）

**要求**：3DNetMod 的若干阶段耗时很长，其产物**必须保留**，重跑时复用，不得重新生成。

**现有机制（已核实可用）**：`run_3dnetmod_staged.py` 已实现基于**科学指纹**的跳过：

- `stage_fingerprint()`（`:706`）把阶段名、上游指纹与其全部产物哈希合成一个指纹
- 每次运行前计算当前指纹，若与记录的 `success` 指纹一致则**直接返回已成功结果**（`:839-843`）
- 指纹不一致时才创建新的 `attempts/<fingerprint>` 目录重算（`:848`）

**因此保留策略是**：

1. **绝不删除阶段目录**：`prepare/`、`build/`、`qc/`、`max-gamma/`、`gps-mmcp/`、`hsvm-order/`、`hsvm/`、`collect/` 全部保留
2. **绝不手工清理 `attempts/`**：里面是各次尝试的产物，贵在可追溯
3. 重跑时依赖指纹机制自动跳过，**不强制重算**（只有确实需要时才用 `--forcerun` 指定具体目标）
4. 磁盘容量必须在开跑前评估：全基因组 4kb 的中间产物规模是主要运维风险（§5-E）
5. 第 2 对实验应**复用第 1 对的 R 臂与 N 臂产物中可复用的部分**（若指纹一致），
   但**正式计时必须来自独立的冷启动**，不得把复用导致的加速计入指标

**注意**：`success.unlink()` 出现在 `:832/:847/:943` 三处，作用是**失效的旧成功标记**（防止过期结果被误采信），
不是删除产物。实施时不要误改这三处。

### 4.4 逐染色体流水线与 `hsvm-order` 全局 barrier（**保留，不拆分**）

**已按染色体流水线的阶段**：`tad_qc`、`tad_max_gamma`、`tad_gps_mmcp` 的依赖均按染色体过滤
（`rules/tad_staged_core.smk:31-35` 的 `builds()` 含 `item["chrom"] == wc.chrom`），
所以「某条染色体跑完即进入下一环节」在这三处**已是现状**，无需改动。

**`tad_hsvm_order` 保留为全局 barrier（决策 D11）**：其输入 `computations()` 收集全部 26 条染色体
的所有 batch（`rules/tad_staged_core.smk:33-35`，无染色体过滤），`tad_hsvm` 必须等全部 gps-mmcp 完成。
这是本次**有意保留**的行为，不是遗漏。

**保留的理由（已核实）**：拆分该 barrier 会改变科学结果。

- 方差阈值化与顺序**无关**：`get_variance_distribution_and_threshold.py:34` 用 `np.percentile`（内部排序）
- 但 `merge_communities()` 与顺序**强相关**：`merge_communities.py:26-27` 以「剩余列表第一个元素」为贪心种子，
  种子不同则合并簇的成员与数量都可能不同（实测同一组 5 个社区，三种顺序得到 2 / 1 / 1 个合并结果）
- 该差异会传到 `Merged_Communities_*.txt` → master domain → `tads.bed`，**改变内容而非仅行序**
  （`run_3dnetmod.py:124` 的 `calls.sort()` 只归一化行序，无法消除合并差异）
- `ordered_community_files`（`3DNetMod_HSVM.py:26-40`）先全局排序、再把队尾元素提到队首；
  字母序最末的染色体（L128 为 `HC04_D13`，因超区域 id 形如 `HC04_A06.105`）内部顺序会被改变

**结论**：保留全局排序即可保证与原始版逐字节一致。代价是 hsvm 阶段存在一个全局同步点，
在报告中作为已知串行尾部如实记录。

## 5. 可比较指标

分七层。**A 层不通过，B–G 层的数字不采信。**

### A. 正确性门（放行条件，非指标）

R 与 N 臂在同一输入下必须产出相同的科学结果。

| 指标 | 口径 |
|---|---|
| 逐任务比对通过率 | 沿用现有 `compare_runs`；容差 1e-12（绝对 + 相对） |
| `missing_tasks` / `extra_tasks` / `duplicate_tasks` | 必须为空 |
| `first_divergence` | 必须为 `None` |
| 最终 TAD BED / BEDPE | 行集合、坐标、边界数逐项一致 |
| 中间产物文件集合 | 文件数与字节内容一致 |

**分片要求**：20 Mb 试点产生 346,258 个任务、`comparison.json` 已 231 MB。
全基因组约 115 倍（≈ 4000 万任务），单体 JSON 不可行。
**必须按染色体分片**，每染色体独立比对文件，最后只汇总通过/失败统计。

### B. 时间

| 指标 | 定义 |
|---|---|
| **端到端 wall time** | **主指标**。进程树整体墙钟 |
| 阶段耗时分解 | prepare / build-windows / qc / max-gamma / gps-mmcp / hsvm-order+collect + hsvm 各自耗时 |
| 关键路径长度 | 最长依赖链耗时，与总 wall 对比，判断瓶颈在计算还是在等待 |
| 每染色体耗时分布 | 中位数、P90、最长尾；全基因组下尾部决定总 wall |
| 预处理时间 | **单独成行**：R 的 `tad_from_mcool.py` 与 N 的 `prepare` 都要显式测量，不得混入总 wall 掩盖差异 |
| 队列等待时间 | 从 wall time 中拆出，避免排队噪声污染结论 |
| 加速比 | R / N，取中位数 |

### C. 并行与核效率

| 指标 | 公式 | 说明 |
|---|---|---|
| **CPU 秒** | `user + system`（`/usr/bin/time` 进程树求和） | 总计算量 |
| **平均活跃核数** | `CPU 秒 / wall 秒` | **核效率核心指标** |
| **核利用率** | `平均活跃核数 / 申请的核数` | 越接近 1 越好 |
| **峰值并发核数** | 从进程树采样时间线求最大 | 揭示并行上限 |
| **串行尾部占比** | 收尾阶段 wall / 总 wall | 揭示无法并行的部分占比 |
| 核时（allocated 口径） | `allocated_cpus × wall / 3600` | 集群计费口径 |
| 核时（requested 口径） | `requested_cpus × wall / 3600` | 与上者并列报告 |
| 并行效率 | 加速比 / 核数倍率 | 判断扩核是否划算 |

**试点已暴露的现象（待全基因组验证）**：20 Mb 试点中

| 臂 | 第 1 对 wall | 第 1 对 CPU-s | 第 1 对平均活跃核 | 三次重复中位数 |
|---|---:|---:|---:|---:|
| R | 553.10 s | 5896.95 | 10.66（53%） | 583.75 s |
| N | 408.24 s | 2227.62 | 5.46（27%） | 431.93 s |

（上表前四列是**第 1 对**的原始值，来自 `timings/R1.json` 与 `timings/N1.json`；
最后一列是三次重复的中位数。两者不可混用——本文档早先版本把单次值
与「取中位数」的规则并列陈述，属不一致。）

N 的 wall 更短但平均只用了 5.46 核——因为 `batch_cpus=4` 截断了并行度。
**这正是本次改造要修正的**，也是 D6/D7 的由来。

### D. 内存

| 指标 | 口径 |
|---|---|
| 峰值进程树 RSS | GNU time `%M`；语义是进程树最大值，**不是**并发 worker 之和 |
| 峰值采样 PSS | `observe_tad_resources.py`，记录 incomplete frame 数 |
| 各阶段峰值 | 定位内存热点 |
| 每核内存占用 | 对照 arm 队列 5 GB/核 限制 |
| 是否触发 mem limit | 门槛检查 |

### E. I/O 与存储

| 指标 | 口径 |
|---|---|
| `read_bytes` / `write_bytes` | `/proc/<pid>/io`，注明 `io_raw` 语义边界 |
| **中间产物文件数** | N 臂拆分后通常上升，必须量出 |
| **中间产物总字节** | 同上 |
| mcool 读取次数与总量 | 直接回答「是否重复读原始文件」 |
| 工作目录峰值占用 | 全基因组 4 kb 中间产物的运维风险 |

### F. 调度与成本

| 指标 | 口径 |
|---|---|
| 作业数 | R = 1（+ 少量辅助）；N = 1 controller + 各 rule 作业 |
| 每作业 requested / allocated CPU 与 mem | 调度器原始字段 |
| `queue_seconds` | `startTime − createTime` |
| 总核时 | requested 与 allocated 两个口径并列 |
| 失败与重试次数 | 含 Donau 记录的原始字段 |
| 时间线单调性 | `submitted ≤ start ≤ end` 校验 |

### G. 可恢复性（N 臂的宣称能力，必须实测）

| 指标 | 口径 |
|---|---|
| 中断后 resume 跳过率 | 已完成任务被跳过的比例 |
| 恢复段耗时 | 重启到继续计算的墙钟 |
| 产物不变性 | resume 后文件字节与纳秒时间戳不变 |
| 单区域重算爆炸半径 | 强制重算一个超区域，实际被牵连的任务数 |

## 6. 约束

1. **科学等价优先**。不允许用效率换算法、结构域或边界定义改变。
2. **输入冻结且同一份**。两臂必须用同一个 mcool、同一份 settings、同样的种子与参数。
3. **数值环境必须同一套**，并在报告中记录包版本与解释器二进制哈希。
   `env/tad.yaml` 有开放版本约束，新解析的环境必须重新验证，不能假定复现。
4. **节点型号固定并逐次记录 hostname**。此前已出现 ARM36 与 ARM30 设备号不同
   导致输入身份预检查失败的先例；不得跨型号混跑两臂。
5. **计算节点离线**，conda 环境在登录节点预建；登录节点不做科学计算。
6. **不触发生产结果重算**，不在生产目录上做实验。

## 7. 需要改造的清单（待实施计划展开）

| # | 改造项 | 位置 |
|---|---|---|
| C1 | 解除 19 核硬编码，参数化全局预算 | `tad_staged_cluster.py`（310/316/662）、`tad_staged_config.py`（62-63）、`tad_staged_core.smk` |
| C2 | 取消失用 batch 切分，改为「每 rule 一任务」 | `run_3dnetmod_staged.py:471-484`、`rules/tad_staged_core.smk` |
| C3 | 每 rule 线程数从 config 读取并真实吃满 | `rules/tad_staged_core.smk`、`map_workers` |
| C4 | 解除 `benchmark_3dnetmod_staged.py` 的 5000-bin / H1394 / raw-4000 / 20-CPU 断言 | `benchmark_3dnetmod_staged.py:412-425` |
| C5 | 比对结果按染色体分片，避免单体巨型 JSON | `compare_runs` / `publish_scientific_inventory` |
| C6 | controller CPU 开销与队列等待单独记录、不计入主指标 | 资源记录路径 |
| C7 | `max_gamma` 跨染色体并行（若决定吃满 36 核） | `run_3dnetmod_staged.py:559-568`、`find_max_gamma.py:48` |
| C8 | 解除「一个窗口任务只能含一条染色体」的限制，并改父进程预加载策略（`maxsize=1` 保持不变，见 §4.2） | `run_3dnetmod_staged.py:337,339` |
| ~~C9~~ | ~~解除 `hsvm-order` 全局 barrier~~ | **已撤销**（D11：保留全局，理由见 §4.4） |

## 8. 已决事项（原未决项，现全部落定）

**U1 — 全局核预算。** 参数化为可配置值，主实验按**每任务 36 线程**设定。
集群为共享资源，其他用户同时在用，**不做独占假设**；并发度由调度器根据当时的空闲情况决定，
报告中记录每次实际获得的 `allocated_cpus` 与 `queue_seconds`，不把排队时间算作算法开销。

**U2 — 单节点 vs 多节点。** **不做强制约束**。集群是共享的，实际落到几个节点由调度器决定。
报告中如实记录每次运行的节点分配（hostname 列表）与时间线，
不把「多节点并发」当作 N 臂的宣称优势，也不把它当作不公平来源——
评估时以核时和实际 wall 为准。

**U3 — 重复次数：各 2 次**，共 2 对（R1/N1、R2/N2）。
全基因组单次外推：R 臂约 18–21 h（20 Mb 试点线性外推 553 s × 115 ≈ 17.7 h；
ADR-0002 的 A06 单染色体原始版 4221.65 s × 17.9 ≈ 21 h，后者为 balanced 信号，仅供参考）。
**先用第 1 对验证可跑通并校准外推，再执行第 2 对。**

**U4 — `max_gamma` 不做跨染色体并行（C7 撤销）。** 每条染色体一个任务、5 核，
26 个任务并发时全局可达 130 核。不引入与原始版行为不同的调度方式。

**U5 — 两臂线程数不相等。** 接受（D12）。评估口径见 §5：同时报告 wall、CPU 秒、核时、
平均活跃核数、峰值并发核数。**不得只报 wall time 就下"更快"的结论。**

**U6 — `hsvm-order` 全局 barrier 保留。** 见 §4.4。这是有意保留，不是遗漏。

## 9. 待 Builder 决定的技术细节

以下不影响「建什么」，由实施者按常规做法决定，在计划中标注为实施者选择：

- 分片比对文件的具体命名与存放路径
- 全局预算参数在 config 中的键名
- 阶段耗时时间戳的采集方式（Snakemake `benchmark:` 指令 vs 进程树采样）
- 两臂运行的调度顺序（交替配对 vs 分组），需保证不受缓存与节点差异影响

## 10. 参考

- ADR-0002：[`docs/adr/0002-3dnetmod-exact-performance.md`](../../adr/0002-3dnetmod-exact-performance.md)
- 已采纳的优化实测：[`docs/performance/3dnetmod-exact-performance.md`](../../performance/3dnetmod-exact-performance.md)
- 上一轮 staged 设计：[`2026-10-12-3dnetmod-snakemake-design.md`](2026-10-12-3dnetmod-snakemake-design.md)
- 软著性能章节约束：[`2026-09-30-patent-software-copyright-design.md`](2026-09-30-patent-software-copyright-design.md)
- 20 Mb 试点结果：`results/3dnetmod-snakemake-10mb/20261014-v7/`
- 集群约束：`~/.claude/skills/hpc-donau/references/node-states.md`
