# Locus Heatmap Repair Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 在计算节点可靠地生成与既有点分类一致的 locus 热图，消除意外启动上游造成的内存失败，并让配置、坐标、缺图和清理结果可验证。

**Architecture:** 新增只包含热图规则的下游 Snakefile，主流程和专用入口复用同一份 scan checkpoint、batch plot、prune 规则。绘图消费经过来源核对的独立边界表和有效配置快照；每次完成以图片完整性审计为准。先在独立输出目录修复与验收，再交付新结果目录。

**Tech Stack:** 当前共享环境 Snakemake 8.30.0、cluster-generic / Donau、Python、pandas、NumPy、SciPy、cooler、Matplotlib、pytest；本轮不升级共享环境。

**Execution status:** 用户已批准按子代理执行。Task 1–5及最终科学修正已完成并通过独立审查（最新科学代码 `e8b76f3`）。最终计算节点回归387项通过；32批、1572位点 PNG／PDF各1572已全部解码，逐位点科学字段匹配。真实单批补图、再次运行不重绘、精确孤儿图清理与原来源保护均已通过，补图后最终审计及100份图片再次解码通过。最终独立审查 Spec Approved／Quality Approved，无剩余修正项；两份运行说明已提交 `b424e4b`，本计划记录全部已验收事项。详证见本文最终验收表及 `.superpowers/sdd/progress.md`。

## Global Constraints

- 用户要求：**先检测清楚，再制定计划；所有计算、测试、DAG 构建和预览均通过 dsub 在计算节点执行。** 登录节点只做代码/日志读取、编辑、提交和查询作业。
- 本文制定时仅增加计划与隔离诊断文件；用户随后批准执行。执行状态与复选框只按实际测试和独立审查证据更新。
- 原设计：`docs/superpowers/specs/2026-10-26-rearrangement-locus-heatmap-design.md`。保留七列面板、Raw 全基因组 CPM、共享 A/B 色标、结构缺失灰色、1–2 bin 填补、≥3 bin 硬缺口、Δ = Fill gap B−A、point_bp / point_source / point_state。
- 原设计区间：`[event_start − 300 kb, event_end + 300 kb]`，向内对齐 4 kb 网格，裁至两样本较短染色体。保留 50 loci/batch 及原有稳定 locus_id、状态轮转分批算法。
- 不重新定义点分类，不将复杂事件外包区间当作独立边界，不用另一目录的旧表冒充原始来源。
- 保留当前未提交修改；不重置、不清空原结果、不让两个 driver 同时维护同一输出目录。

## 1. 已确认的证据与尚未证明的事项

检查基线：分支 `feat/rearrangement-locus-heatmap`，HEAD `53720488ae6dc1a3a365b767a030c860f1ab8da9`。下文相对代码路径均相对于该分支工作树。

| 事项 | 已验证事实 | 修复含义 |
|---|---|---|
| 内存失败 | 40708851、40708901 的 worker 日志在 prune shell 前执行 `compute_gap_qc`（80 threads）及 `unify_tad_boundaries`；旧 plot 作业 40706987 也执行额外上游 | 不仅是 prune 问题；提高绘图内存不能防止执行错误 DAG |
| 成功绘图成本 | 32 个 batch benchmark 峰值 660.09–1504.18 MB，单批 77.8648–213.1759 秒 | 起步每批 1 CPU / arm 配额约 5 GB，先验证实际范围和峰值，再决定是否加资源 |
| 版本路径 | 本机 executor `real.py:82–98` 在 `job.is_updated` 且 Snakemake <9.6.2 时省略 `--allowed-rules`；remote executor 的无限 cores 可展开成节点全核 | `--allowed-rules` 不能作为当前版本的唯一隔离措施；并非所有 checkpoint 路径都必然触发 |
| 已有结果 | 1572 loci、32 manifests、3144 PNG/PDF，原审计时所有 manifest status 为 ok，未发现声明图片缺失 | “有图”和“科学表达正确”分开验收 |
| 旧测试 | 计算作业 40711255，agent-ARM-35，100 tests passed | 旧测试没有覆盖本计划列出的多项故障；不能据此判定已修复 |
| 边界画错对象 | `_boundaries_for` 读取 event 的 a/b_start/end；复杂事件这些字段是多个边界的 min/max | 需要读取单个 unified 边界区间 |
| 真实例子 | HC04_A01，point=1120000，gained_in_B；B 边界 [1112000,1136000)，而所属事件外包区间 [396000,2120000)，图窗 [820000,1424000) | 外包区间两端均在图外，实际近点边界线被遗漏 |
| 影响范围 | 33989 events 中 1305 为多边界事件，1398/1572 图窗与它们相交 | 这是潜在受影响图窗数，**不是 1398 个分类错误** |
| 来源缺口 | 实际结果目录缺 H1398/L134 unified TSV；主目录另一套表缺 `tie_resolution`，且中间 BED 与点分类文件时间不一致 | 恢复与一致性核对必须先于真实重绘 |
| 配置错位 | scan 用合并配置，plot 固定读 `config/config.yaml`；仅跟踪 sigma；wrapper 强制 mtime-only | 覆盖配置可能被忽略，改设置也可能不重绘 |
| PNG-only | 隔离复现：空 PDF 字段经 pandas 变 NaN 后转为字符串，实际生成名为 `nan` 的 PDF | 同时修配置传递和空路径处理，不能只修一个 |
| 末端坐标 | 18 kb 染色体 /4 kb bin：Cooler 5×5，当前 OE slice 4×4；尺寸字典被后读的 B 覆盖 | 所有面板使用同一完整 bin 网格和两样本交集长度 |
| 完整性 | 删除声明图片不会使 manifest/.done 自动失效；prune 只遍历现存文件；异常可写 failed 行却返回 0 | 需要显式 audit 和按缺图批次重跑，异常批次不能报告成功 |
| 预览开关 | wrapper 用 `DRY_RUN=()` 覆盖环境 `DRY_RUN=1` | 必须先修，并用替身执行器验证绝不真正提交/清理 |
| 清理符号链接 | 隔离 probe 中 orphan.png 指向 root 外的临时文件，prune 计划包含外部目标真实路径 | 不得 resolve 后 unlink 外部目标；有链接时拒绝清理并报告 |
| 调度传参 | 本机 `dsub --help` 明确 `-a` 是 affinity；旧 wrapper Usage 将其写作脚本参数 | 修正文档与提交命令，不能沿用 `dsub -s ... -a 参数` |

证据目录：`tmp/locus-heatmap-review-20261028/{audit.json,tests.log,probes.log,job_40711255.out}`；本次补查：`tmp/locus-heatmap-plancheck-20261028/{check.py,evidence.json,wrapper.log,snakemake.args,job_40711909.out}`。40711909 在 agent-ARM-28 成功，6 秒、峰值 148 MB，wrapper 使用假 snakemake/dsub，清理 probe 只生成计划、没有删除。

**审计纠正记录：** 40711255 曾调用旧 wrapper 的 `DRY_RUN=1`，实际执行了生产 prune；报告为 keep=3144、delete=0。不能称该次清理是只读预览。本次 40711909 在复制脚本和隔离目录中复现了开关丢失，未调用真实工作流。旧 audit.json 的 `prune_report_exists=false` 是执行前观察，后续已有报告。

**未证明：** unified 表消失的具体原因；恢复表与历史原始文件是否逐字节相同；新下游入口三种 checkpoint 路径能否全部通过；修复后真实图形和内存表现。这些是执行阶段验收，不写成现有结论。

## 2. 方案选择与执行边界

| 方案 | 判断 |
|---|---|
| 只增加内存，或只将 prune 设为 local | 不采用。已观察到 plot 也触发上游；local prune 只覆盖一个入口 |
| **专用下游入口，复用现有三阶段规则** | **采用。** 缺上游输入即报错；可见规则里没有大型 QC/TAD producer，限制失效也无法启动它们 |
| 先 scan，再用完全无 checkpoint 的冻结 batch 工作流 | 备用。隔离更强，但引入两套扫描调度与阶段状态；只有专用入口验收发现 worker 重扫/改写 batches 时再切换 |
| 升级共享 Snakemake，或修改 site-packages | 本轮不采用。升级需独立环境验证完整流程兼容性；不把源码中的版本注释当作本项目升级已验证的证据 |

专用入口用于现有结果的重绘、补图、清理。原主 Snakefile 仍支持完整分析，**不宣称完整分析入口在 8.30 下自动获得相同的执行隔离保证**。文档和旧 prune wrapper 都指向新入口，避免误用主工作流。

固定路径（执行者先核对，不能因工作树 `results` 链接存在就替换 SOURCE）：

```bash
REPO=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.claude/worktrees/determined-rosalind-d44a46
SOURCE=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.worktrees/is-tad-boundary-annotation/results
STAGE="$REPO/tmp/locus-heatmap-repair-20261028"
COMPARISON=H1398_vs_L134
```

`SOURCE` 只读；`STAGE/results` 存新图，`STAGE/boundaries` 存恢复表，`STAGE/evidence` 存对照与验收。最终交付新目录，不自动覆盖旧结果。验收通过前不在 SOURCE 执行 prune。

## 3. 文件和接口边界

| 文件 | 责任 |
|---|---|
| 新增 `Snakefile.locus_heatmap` | 加载默认/覆盖配置及共享上下文，只 include 热图规则 |
| 新增 `scripts/locus_heatmap_workflow.py` | 共享路径、样本对、输入集合与有效配置序列化；不启动作业，不在 import 时写文件 |
| 修改 `rules/locus_heatmap.smk` | 共享配置快照、scan、plot、audit/prune 依赖，所有上游路径可来自 source_outdir |
| 修改 `scripts/cluster/prune_locus_heatmaps.dsub`；新增 `scripts/cluster/run_locus_heatmaps.dsub` | 保留旧入口兼容；修预览；compute driver 调度专用入口，显式 cores 和默认重跑触发 |
| 新增 `scripts/verify_locus_heatmap_provenance.py` | 恢复缺失 unified 表并对照既有 point/event 证据；独立显式命令，不作为绘图隐式前置 producer |
| 修改 `scripts/plot_locus_heatmap.py`、`scripts/locus_heatmap_common.py` | 单边界绘制、配置/路径、共同网格、异常状态与 provenance manifest 字段 |
| 新增 `scripts/audit_locus_heatmaps.py`；修改 `scripts/prune_locus_heatmaps.py` | 预期与实物逐项核对、缺失批次列表、安全清理 |
| 修改 `test/locus_heatmap/run_locus_heatmap_tests.dsub` 及现有测试；新增 provenance/audit/driver 回归测试 | 所有回归通过计算节点运行，不用字符串断言代替执行行为验证 |
| 修改原设计、相关运行说明 | 记录正式入口、来源限制、配置/坐标契约、验收证据 |

有效配置接口约定：`effective_heatmap_config(config: dict, comparison: str) -> dict`，输出 `resolution`、完整规范化 `locus_heatmap`、`smoothing.sigma`、`comparison`、`sample_a`、`sample_b`、`source_outdir`、`output_outdir`、`boundaries_a/b`、`provenance_report`。样本映射以 pairs_file 为准，不靠 comparison 字符串拆分。

配置新增顶层键：`locus_heatmap_source_outdir`（缺省等于 outdir）、`locus_heatmap_boundaries_dir`（缺省 source_outdir/tad_boundaries）、`locus_heatmap_provenance_report`（专用真实数据重绘要求存在）。输出继续遵守 outdir/multiscale/r4000/comparison/is_change/locus_heatmaps。

## 4. 通用计算节点测试入口

每个任务均先新增能复现该问题的行为测试，再运行得到预期失败，实施修复后只重跑该组；最后统一回归。不要在登录节点直接执行下面脚本内部的 Python/Snakemake 命令。

- [x] 将测试入口改为可接受 pytest 参数，明确 base 环境 PATH、限制数值库线程、禁写 pycache；默认运行热图和 point-state 测试。核心内容：

```bash
#!/bin/bash
#DSUB -n locus_heatmap_repair_tests
#DSUB -q arm
#DSUB -aa
#DSUB -R 'cpu=2'
#DSUB -o logs/cluster/locus_heatmap_repair_tests_%J.out
#DSUB -e logs/cluster/locus_heatmap_repair_tests_%J.err
set -euo pipefail
export PATH=/share/home/xhhuang24/biosoft/miniconda3/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
WORKDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$WORKDIR"
read -r -a PYTEST_ARGS <<< "${PYTEST_TARGETS:-test/locus_heatmap test/is_boundary/test_point_state.py}"
python -m pytest -q -p no:cacheprovider "${PYTEST_ARGS[@]}"
```

提交范式（登录节点允许）：

```bash
mkdir -p logs/cluster
chmod +x test/locus_heatmap/run_locus_heatmap_tests.dsub
dsub --env 'PYTEST_TARGETS=test/locus_heatmap/test_locus_heatmap_workflow.py' -s test/locus_heatmap/run_locus_heatmap_tests.dsub
```

每次保存实际 job ID、节点、退出码、测试数和峰值。任务尚未运行时不得提前勾选通过。`--env` 使用单个赋值；不使用 dsub 的 `-a` 传脚本参数（该选项是 affinity）。带位置参数的 driver 使用显式队列/资源的 `dsub ... bash script args` 形式。

## Task 1：修预览，并建立下游执行隔离

**Files:** 新建 `Snakefile.locus_heatmap`、`scripts/locus_heatmap_workflow.py`、`scripts/cluster/run_locus_heatmaps.dsub`、`test/locus_heatmap/test_locus_heatmap_driver.py`；修改旧 prune wrapper、共享规则及 workflow 测试。

**Interfaces:** `heatmap_context(config, repo_root) -> dict` 返回 OUTDIR、SOURCE_OUTDIR、MULTISCALE_ROOT、源 SCALE_ROOT、CHROMS 和比较样本映射；主/专用入口的热图规则均通过此模块取路径。`run_locus_heatmaps.dsub <comparison> <source_outdir> <output_outdir> <config_yaml> <mode>`，mode 为 render / repair / prune / preview；preview 等价 DRY_RUN=1。

- [x] **先写失败测试：** 复用本次 `check.py` 的复制 wrapper + 假 snakemake/dsub 布置，DRY_RUN=1 时断言捕获 argv 含 `-n`，没有提交调用、图片改动、配置快照或 prune_report。覆盖不设置、0、1、非法值，非法值退出 2。
- [x] **在计算节点运行：** `dsub --env 'PYTEST_TARGETS=test/locus_heatmap/test_locus_heatmap_driver.py' -s test/locus_heatmap/run_locus_heatmap_tests.dsub`。旧 wrapper 的 `DRY_RUN=1` 用例应失败于缺少 `-n`，不是依赖/环境错误。
- [x] **最小修复开关：** 保留字符串开关，单独命名参数数组；日志区分 preview finished / execution finished。

```bash
SNAKEMAKE_DRY_ARGS=()
case "${DRY_RUN:-0}" in
    0|"") ;;
    1) SNAKEMAKE_DRY_ARGS=(-n -p) ;;
    *) echo 'ERROR: DRY_RUN must be 0 or 1' >&2; exit 2 ;;
esac
```

- [x] **实现专用入口与 driver：** 专用入口只 include `rules/locus_heatmap.smk`，不 include 主 Snakefile；路径组装迁到共享模块，原入口热图部分调用同一模块。driver 仍由 dsub 启动，明确 `--local-cores 1 --cores 1`，`--jobs 2` 起步、批次 threads=1；现有 local prune 保留。移除 `--rerun-triggers mtime`，共享 conda-prefix 使用现有已建环境，不在 worker 安装依赖。旧 wrapper 转调新入口的 prune/preview 模式，不再使用主 Snakefile。
- [x] **三条真实执行路径测试：** 小型 Cooler/NPZ/注释 fixture 在 scratch 下分别执行冷启动、保留 scan 后强制一个 batch、更新 scan 输入后再次执行。cluster-generic 的测试提交器在同一已分配计算节点执行子 Snakemake，并保存 worker argv/rules；不用 `--allowed-rules` 掩盖隔离效果。source 缺文件时应 MissingInput，不运行任何 producer。外部完整工作流的模拟 QC producer 写 `UPSTREAM_SENTINEL` 并退出失败，专用入口不得加载它；断言标记不存在，执行规则集合只含本计划的热图规则。
- [x] **验收：** 检查父/子日志均无 compute_gap_qc、unify_tad_boundaries、80-thread 作业执行；检查子进程没有重写未变的 batches.tsv。原配置同跑第二次不重绘。若 worker 仍重复扫描或改变批次，停止本方案集成，切换两阶段冻结 batches 的备用设计并重新审查。
- [x] **独立提交：** 仅提交以上代码和行为测试，建议 `fix: isolate locus heatmap execution and honor preview mode`。不夹带原有未提交修改中不属于本任务的内容。

## Task 2：恢复边界来源，再修正白线对象

**Files:** 新建 `scripts/verify_locus_heatmap_provenance.py`、`test/locus_heatmap/test_locus_heatmap_provenance.py`；修改 plotter、规则输入、绘图测试。

**Interfaces:** CLI `--config --source-outdir --comparison --output-dir --report`；只向 output-dir/report 写。报告字段：`schema_version, source_hashes, code_commit, dirty_diff_sha256, sample_a, sample_b, unified_paths, unified_sha256, point_state_equal, point_map_equal, event_members_equal, compatible, historical_byte_identity`，最后一项没有旧哈希时必须为 `unknown`。`boundary_spans(frame, chrom, start, end) -> list[tuple[int,int]]` 读取单个 unified 区间。

- [x] **先写失败测试：** 多边界 fixture 的两个真实区间均保留，不返回合并外包区间；[start,end) 在右端不算包含 point；缺表、缺列、重复 ID、点分类不一致均阻止真实重绘。几何核心测试：

```python
def test_individual_boundaries_are_not_event_envelopes():
    frame = pd.DataFrame({
        "chrom": ["HC04_A01", "HC04_A01"],
        "start": [1112000, 1200000],
        "end": [1136000, 1216000],
    })
    assert plotter.boundary_spans(frame, "HC04_A01", 820000, 1424000) == [
        (1112000, 1136000), (1200000, 1216000)
    ]
```

- [x] **运行失败测试：** 通过通用 dsub 测试入口运行 provenance 和 plotter 测试，记录新增函数缺失/旧几何断言失败。
- [x] **恢复到独立目录：** 复用 `unify_tad_boundaries._settings`、`_mcool_metadata`、`_sort_for_chromosomes`、`_attach_eligibility`、`_read_bad_regions` 以及 `is_boundary_unification.unify_boundaries`。读取 SOURCE/tad_boundaries/{sample}.multires.{raw,balanced}.boundaries.bed。mcool 查找遵守当前 `Snakefile.get_sample_mcool`：优先 REPO/data/manifest_mcool.tsv，否则读取 config["manifest"]，按 sample_id 取 cool_uri；要求样本唯一，并记录实际 manifest、文件路径与分辨率。保留 eligibility 和 chromosome order，不为加速省略。只生成 unified TSV，不运行全工作流、jitter/views 或上游 QC。

```python
inputs = {}
for signal in ("raw", "balanced"):
    path = source / "tad_boundaries" / f"{sample}.multires.{signal}.boundaries.bed"
    frame = read_multires_boundaries(path, signal)
    frame = _sort_for_chromosomes(frame, chrom_order)
    frame = _attach_eligibility(frame, chrom_sizes, bins, bad_regions, settings.base_bin_bp)
    inputs[signal] = frame.assign(sample=sample)
unified = unify_boundaries(inputs["raw"], inputs["balanced"],
                          settings.match_tie_tolerance_bp, chrom_order=chrom_order)
atomic_write_tsv(unified, output_dir / f"{sample}.multires.unified.boundaries.tsv",
                 UNIFIED_BOUNDARY_COLUMNS)
```

- [x] **逐字段验证兼容性：** 对 primary 和 preliminary 两表，用恢复表构造 BoundaryIndex，调用现有 `attach_point_state`；tolerance 从既有 matching_qc 的 jitter_threshold_bp 读取，与原注释调用一致。按稳定 locus key 比较全部 POINT_STATE_COLUMNS；合并两份新 point map，按稳定键排序、规范整数/布尔/空值后比较全部 POINT_BOUNDARY_COLUMNS；逐 event 拆开 boundary_a_id/b_id，确认全部能解析到正确样本 ID，并用其区间重算 a/b min/max。输出每项差异，不只比状态计数。
- [x] **验收门槛：** 全部相符才能 `compatible=true`。任一不符，停止真实重绘，交付差异表；保留现有分类文件，后续若需重新注释须单独确定数据版本。即使全相符，也只称“与现存点/事件记录兼容”，不声称证明历史全量表逐字节相同。保存本次恢复表及输入/代码哈希作为新来源基线。
- [x] **改画单边界：** plot 改接 `--boundaries-a/--boundaries-b/--provenance-report`，严格读取 unified schema；缺失不静默画无边界图。每个 batch 启动时验证 report.compatible 为 true，comparison/sample 对应正确，当前 unified、原注释、point map、events 等来源哈希仍匹配报告；旧报告不得为新输入背书。报告保留恢复时配置文件全哈希，但用于有效性判定的配置指纹只含边界恢复/点分类实际使用的参数；dpi/formats/context 等绘图配置由 Task 3 独立追踪，不因此要求重建边界。增加“报告生成后替换边界表或原注释文件必须拒绝渲染/审计”的回归。按染色体索引并筛选实际相交区间；不额外过滤原分类使用过的 component_state。标题仍读取现有 point_state，不重新分类。核心筛选：

```python
def boundary_spans(frame, chrom, start, end):
    hits = frame[(frame["chrom"] == chrom) & (frame["start"] < end) & (frame["end"] > start)]
    return sorted(set(zip(hits["start"].astype(int), hits["end"].astype(int))))
```

- [x] **通过后独立提交：** `fix: draw validated individual boundary intervals`；恢复数据和大附件不提交 Git。

## Task 3：有效配置只有一个来源，变更能触发重绘

**Files:** 修改共享 workflow 模块、规则、scan、plotter、common；扩展 config/driver/integration 测试。

**Interfaces:** `effective_heatmap_config(config, comparison)` 按第 3 节定义；`write_json_if_changed(path: Path, payload: dict) -> bool`；manifest 新增 `config_sha256, boundaries_a_sha256, boundaries_b_sha256, provenance_sha256, status_detail`，前四项用于审计比较当前输入，最后一项解释占位/失败。

- [x] **先写失败测试：** PNG-only 不创建 PDF 或 `nan`；默认配置、额外 configfile、命令行覆盖的 dpi/context/formats/sigma 各自到达实际渲染调用；相同配置不重写 snapshot；A→B→A 均触发相应重绘。空输出路径测试：

```python
@pytest.mark.parametrize("value", [None, float("nan"), "", "  "])
def test_requested_output_path_must_be_real(value):
    with pytest.raises(ValueError, match="output path"):
        plotter.output_paths({"locus_id": "x", "png": value}, ("png",))
```

- [x] **运行失败测试：** 通过 dsub 运行 config、plotter 和 integration 测试；应确认旧代码的覆盖/NaN 行为失败。
- [x] **实现配置快照规则：** 合并后的 Snakemake `config` 转为规范 JSON 字符串放 `params`，规则执行时原子写 `<heatmap_root>/effective_config.json`，内容相同不更新时间。禁止在解析 Snakefile 或 preview 时写快照。scan 和 plot 均以快照为 input，读取同一份 formats/loci_per_batch/分辨率等设置；plot 删除硬编码默认 YAML 和独立 sigma 默认覆盖。纯序列化实现：

```python
def write_json_if_changed(path, payload):
    text = json.dumps(payload, sort_keys=True, ensure_ascii=False, indent=2) + "\n"
    path = Path(path)
    if path.exists() and path.read_text() == text:
        return False
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name("." + path.name + ".tmp")
    temporary.write_text(text)
    temporary.replace(path)
    return True
```

- [x] **实现严格路径：** 只检查请求格式；空值先用 pd.isna 判定，再转字符串；路径必须在当前输出 root 内且后缀匹配格式，非请求列保留空串。样本名从快照读取；不再据 comparison 拆样本。scan/plot 的 helper 源文件列入规则 input，保留默认 mtime/input/params/code 重跑机制。

```python
def output_paths(locus, formats):
    result = {}
    for fmt in formats:
        value = locus.get(fmt)
        if value is None or pd.isna(value) or not str(value).strip():
            raise ValueError(f"locus {locus['locus_id']} missing {fmt} output path")
        result[fmt] = str(value).strip()
    return result
```

- [x] **验证后独立提交：** 配置回退、preview 零快照写入和 PNG-only 三类行为必须通过；建议 `fix: propagate and track effective heatmap settings`。

## Task 4：统一所有面板的完整 4 kb 坐标网格

**Files:** 修改 plotter；扩展 `test_plot_locus_heatmap.py` 及现有 integration fixture。

**Interfaces:** `locus_interval` 签名不变；`common_chrom_sizes(a: dict, b: dict) -> dict` 只返回共同染色体的较短长度；`validate_panel_grids` 核验 Raw/ICE A/B bins 和 OE shape 与目标网格一致，不能静默截成最小矩阵掩盖错位。

- [x] **先写失败测试：** 18/20 kb 染色体最终均 4×4、坐标 [0,16000]；非整格事件向内取整；裁后空区间；A 缺染色体；不同 resolution/bin start；OE 缺尾 bin。现有 SETTINGS.context_bp=8000 下：

```python
def test_terminal_partial_bin_is_excluded():
    locus = pd.Series({"chrom": "chr1", "event_start": 8000, "event_end": 12000})
    assert plotter.locus_interval(locus, SETTINGS, {"chr1": 18000}) == (0, 16000)

def test_non_aligned_event_snaps_inward():
    locus = pd.Series({"chrom": "chr1", "event_start": 100001, "event_end": 108001})
    assert plotter.locus_interval(locus, SETTINGS, {"chr1": 1000000}) == (96000, 116000)
```

- [x] **运行失败测试：** 通过 dsub 运行 plotter/integration 回归；旧代码应返回 18000 或向外取整，触发失败。
- [x] **最小实现：** 不引入新的非均匀网格绘图，保留 imshow；先按两样本较短长度裁剪，再完整 bin 对齐。OE 不再用 `min(..., n_bins)` 隐藏缺数据，超界报明确 grid 错误。矩阵进入 Δ 运算前全部 shape==(n,n)，Raw/ICE fetch 的 bin start/end 序列逐项一致。

```python
def common_chrom_sizes(a, b):
    return {chrom: min(int(a[chrom]), int(b[chrom])) for chrom in a.keys() & b.keys()}

def locus_interval(locus, settings, chrom_sizes):
    resolution = settings.resolution
    lo = max(0, int(locus.event_start) - settings.context_bp)
    hi = min(int(chrom_sizes[locus.chrom]), int(locus.event_end) + settings.context_bp)
    return ((lo + resolution - 1) // resolution * resolution,
            hi // resolution * resolution)
```

- [x] **边界验收：** end<=start 为 no_coverage；point 不在 [start,end) 时也输出 no_coverage，并写 `status_detail=point_outside_full_bin_window`，不能显示 ok 却没有点。仅排除共同末端不满一格的区段，不改变内部缺口、平滑、robust Z 和 Δ 数学定义。
- [x] **通过后独立提交：** `fix: align heatmap panels to a shared complete-bin window`。

## Task 5：把“完成”定义为预期图片通过审计

**Files:** 新增 `scripts/audit_locus_heatmaps.py`、`test/locus_heatmap/test_audit_locus_heatmaps.py`；修改 common、plotter、pruner、driver 和规则。

**Interfaces:** `audit(batches, manifests, effective_config, root) -> dict` 返回 `complete, repairable, fatal_errors, missing_batch_ids, failed_locus_ids, missing_paths, unexpected_locus_ids, invalid_paths, status_counts`；CLI `--batches --manifests --config --root --report`，complete 退出0，完成审计但不完整退出2，脚本本身出错退出1。`repairable=true` 仅表示输入/来源有效且不完整项可由重跑所列 batch 处理；越界路径、来源错误等写 fatal_errors，不允许自动修复。`--repair` 行为由 driver 的 repair mode 调用，不由审计脚本修改图片。

- [x] **先写失败测试：** 缺 PNG、零字节 PDF、重复/遗漏 locus、未知格式路径、status=failed、配置/边界哈希过期都不得 complete；PNG-only 只要求 PNG。删除一个 PNG，只返回所属 batch。符号链接清理用隔离目录验证：

```python
def test_prune_never_targets_external_symlink(tmp_path):
    root = tmp_path / "figures"
    root.mkdir()
    external = tmp_path / "outside.png"
    external.write_bytes(b"external")
    (root / "orphan.png").symlink_to(external)
    with pytest.raises(ValueError, match="symlink"):
        pruner.plan(root, [])
    assert external.read_bytes() == b"external"
```

- [x] **运行失败测试：** 通过 dsub 运行 audit/prune/integration 测试；旧代码应漏报缺图或返回外部删除路径。
- [x] **实现审计：** batches 是期望 locus 集合，不能以实际 manifests 为唯一基准。逐 batch/locus/请求格式比较路径、非空文件、manifest 状态和快照/来源哈希，验证无重复和漏项；PNG/PDF 文件头校验放每次审计，小样本与全量终验再使用真实解码检查。允许已有明确占位状态，但单列统计；failed 和未知状态永远失败。
- [x] **实现异常传播：** plotter 捕获异常后仍写诊断，但最终有 failed 行就返回非0，不 touch done。成功 manifest 原子发布；失败诊断写 `batch_<id>.failed.tsv`，避免 Snakemake 删除失败输出后失去证据。
- [x] **实现定向补图：** repair mode 先核对 batches/配置来源；配置或 scan 输入已变化时转正常更新，不能按旧 batch 修图。用条件分支接住 audit 的退出码2，不能让 `set -e` 在预期缺图时直接退出；校验报告存在、有效且 repairable=true 才继续，退出1或 fatal_errors 立即停止。未变化时 audit 得到缺失批次，仅以对应 manifest 路径作为强制目标运行专用入口，结束后重新 audit；一次定向修复后仍不完整就报告失败，不无限重试。不要 force 整条 plot rule。若首次 audit 完整，则不重绘，但仍产生本次审计记录。
- [x] **清理必须在审计之后：** driver 每次显式调用审计，不能仅靠旧 audit receipt 的 mtime 判定成功。render/repair/prune 收尾在本次 audit 成功后，显式强制当前 comparison 的 `prune_report.tsv` 文件目标，使“已有报告、仅新出现 orphan”也实际重新清理；不强制整条绘图规则。prune 也独立检查完整性；声明缺图或 failed 时不删除。root 内出现符号链接目录/文件或声明越界路径时拒绝清理并列出原因，不对 resolve 后的外部对象 unlink；非空结果遇空声明继续保留现有拒绝策略。真正删除前验证候选是 root 内普通文件，再按未解析的目录项路径 unlink。
- [x] **验收：** fixture 删除一个 PNG 后首次 audit 退出2，driver 仍完成一次定向修复并复验；仅该 batch 更新，其他 batch 图片/manifest mtime 不变；已有 prune_report 后新增 orphan，入口仍删除该 orphan 并刷新报告、不重绘图片；失败 batch 无 done，prune 未执行；PNG-only 无 PDF 和 nan；符号链接目标保留。通过后提交 `fix: audit heatmap artifacts before repair completion and pruning`。

## Task 6：分级真实验收与交付

**Files:** 测试 fixture、运行文档、原设计状态描述；产物与证据写 STAGE，禁止写原 SOURCE 图目录。

- [x] **回归：** dsub 运行全部热图及 point-state 测试；已有 100 项加新增项全部通过。记录实际总数，不预设未来总数为100。
- [x] **来源门槛：** 通过独立 dsub 作业运行 Task 2 CLI，report.compatible=true 才继续；不符合时交付差异和停止原因，不重绘旧标签图。新配置 YAML 指定 SOURCE、STAGE/results、STAGE/boundaries、provenance report；保留默认 scientific 参数。
- [x] **预览门槛：** dsub 执行新 driver preview；审查 planned rules 仅热图配置/scan/plot/audit/prune；确认 STAGE/results 无新图/快照/report，SOURCE 无改动。preview 可以写自身日志和临时 Snakemake 元数据，但不能发布业务产物。
- [x] **小样本：** 用完整原注释先生成 STAGE 的 batches，再从中确定性抽取真实存在的5种 point_state 各至少1例，加 event_start 来源、HC04_A01:1120000 复杂事件实例、染色体起止和最长窗口。测试 harness 只从已核验 batches 复制这些行，重设到独立 smoke 图片目录、传给 plotter；逐行确认科学字段未变。来源报告仍校验完整原注释，不用抽样注释替换报告绑定的原文件。仍用全染色体 raw totals 作 CPM 分母。shifted/boundary_in_both 当前为0，仅在合成测试覆盖，不能伪造真实例子。
- [x] **可视验收：** 打开 PNG 及 PDF，核对点位置、单边界线、state/source 标签、两行同色标、Δ 定义、硬缺口及裁剪。对 HC04_A01:1120000 明确检查 B 的 [1112000,1136000) 边界；同时检查 A 的真实区间，而不是假定两者同界。记录实际图片路径和检查结果。
- [x] **一个完整50位点批次：** 仍在计算节点执行，收集耗时、MaxRSS、规则执行集合；1 CPU arm 起步，driver 2 CPU，最多2个 plot 同时运行。若出现非热图规则或内存逼近配额，停止扩量并定位实际进程/输入，不能直接盲加核数重试。
- [x] **全量32批：** 前述门槛通过后在 STAGE/results 生成1572位点。运行全量 audit，应1572个唯一 loci、PNG/PDF各1572且可解码；正常预期 status 全ok。任何占位状态必须逐项解释和复核，不能以总文件数代替成功。验证 point_state 计数与既有表一致，point_source 1477 summit /95 event_start 不变。
- [x] **恢复与幂等验收：** 仅在 STAGE 删除1个 PNG，repair 应只重跑其 batch；再执行一次应不重绘。修改一次 dpi 并恢复，均应按配置依赖重绘受影响批次；该配置测试先在小样本目录完成，不为测触发而重复全量。清理只删 STAGE 中预先放入的已知 orphan 测试图，输出计划/执行数量一致。
- [x] **交付：** 提交代码与说明，附新结果绝对路径、配置/边界来源、实际 job ID、测试数、资源峰值、审计/可视检查证据。原结果保留。若要替换默认结果目录或清理历史文件，先展示已验收的新目录和具体替换差异，再单独确定操作。

## 5. 阶段顺序与停止条件

1. Task 1 修可靠预览和执行隔离；小型回归通过后才开始真实恢复。
2. Task 2 边界来源核对和几何修正；兼容性失败时可以继续合成测试开发，但不得进入真实重绘。
3. Task 3 有效配置、Task 4 网格可在边界恢复等待时独立实现；修改 plotter 时避免并行覆盖同一区块。
4. Task 5 完整性与清理；最后 Task 6 分级验收。

停止条件：来源不相符、worker 出现上游执行、preview 发布产物、图片网格不一致、缺图被报告成功、清理路径越界。每项返回对应最小复现，不用“增加内存”掩盖未定位的问题。

## 6. 计划自检映射

| 原要求/已确认问题 | 对应任务 |
|---|---|
| 计算节点执行与内存失败 | 1、6 |
| point_state/source 与真实边界一致 | 2、6 |
| 配置覆盖、PNG/PDF、参数更新 | 3、5 |
| 4kb /短染色体/共同坐标 | 4 |
| 分批、断点恢复、缺图、清理 | 1、5、6 |
| CPM、lnOE、填补、Z、Gaussian、Δ、色标 | 保持现有公式；6 回归与可视验收 |
| 不覆盖现有未提交工作和旧数据 | Global Constraints、6 |

执行前复核 HEAD/工作树差异、SOURCE 输入元数据和调度队列；若 Claude 同时修改了相关文件，先合并理解变更再按测试推进。执行复选框须有测试和独立审查证据才能完成，不以诊断成功代替修复成功。

独立复查已核对执行隔离、来源恢复调用、网格契约与完成条件；采纳了“旧报告不能配新输入”“已有 prune_report 也须重新处理 orphan”“repair 接住 audit 退出码2”等修订。大型 mcool 在恢复/来源门槛核验一次，每个 batch 只复核直接消费的小表及配置/报告，避免32批重复全量哈希。

### Task 6 实际覆盖说明（执行后补充）

计算节点40722762检查全部1572原始位点：起点裁剪窗口0个、终点裁剪3个。真实小样本使用未改变科学字段的最近起点窗口（HC04_D06，[256000,860000)）及实际终点裁剪窗口（HC04_D01，[65340000,65916000)，排除2158bp末端残bin）；不声称真实零起点裁剪覆盖，零起点/短染色体网格另有实际Cooler合成测试。此数据覆盖补充已由独立审查认可。真实硬缺口H1398/HC04_A01 [956000,972000)在复杂位点窗口的bins34–37被数值检查并目视检查，Fill/Z/Gaussian及Delta保留灰色缺失。

### Task 6 实际全量验收证据

全部科学计算、测试、预览、绘图和解码均在 Donau ARM 计算节点执行；生产代码与测试固定在 `e8b76f3`，收尾再次核对测试消费文件哈希全部一致。

| 作业 | 实际结果 | 资源与耗时 |
|---|---|---|
| 40722160 | 最终热图及全部 is_boundary 回归387 passed，13项已有依赖警告 | 1 CPU，1772 s，521 MB，退出0 |
| 40722162 | 当前 nearest 约定拒绝1188条历史有符号距离；显式历史重放严格通过，另保存当前正确距离 sidecar；原分类不变 | 1 CPU，90 s，269 MB，退出0 |
| 40722953 | 复用已验收首批，完成其余31批；全32批1572 loci，PNG／PDF各1572，全部 ok | driver 2 CPU，3698 s，292 MB；每个 worker 1 CPU，最多2个并行，峰值1603 MB，全部退出0 |
| 40722972 | 逐原 locus 身份核对12个科学字段，状态与来源计数不变；全部1572 PNG完整加载、1572 PDF栅格化 | 1 CPU，458 s，888 MB，退出0；解码431.2965 s |
| 40722973 | 删一张 STAGE PNG 后仅 b0000 重绘；其他批图像大小／修改时间不变；再次运行不重绘；清理计划与执行精确删除已知2个孤儿图、保留3144；原来源观察 diff={} | driver 2 CPU，658 s，357 MB，退出0；修复 worker 40723076 为197 s、1558 MB、退出0 |
| 40722974 | 最终审计 complete=true／1572 ok；修复批50 PNG＋50 PDF再次解码，最终1572 loci／3144份图片完整可读 | 1 CPU，44 s，259 MB，退出0；再次解码13.1167 s |

完整生产目录为本工作树 `tmp/locus-heatmap-repair-20261028/results/multiscale/r4000/H1398_vs_L134/is_change/locus_heatmaps/`。来源、配置、审计及验收回执位于同一 STAGE 的 `evidence/`；使用 `task6-postfix-real-config.yaml` 与 `H1398_vs_L134.postfix-legacy-replay.json`，不能误用早期失败的同名 provenance 草稿。

最终3144份图片的可读性由首次全量解码，加修复批100份再次解码组成。其余3044份图片由已知单写者、大小／修改时间不变的生命周期记录承接首次解码证据，不宣称重新做了字节哈希。原 SOURCE 的3243项热图目录条目、217个直接输入、22个相关父目录枚举及证书绑定小文件摘要均无差异；不把这个范围说成整棵 SOURCE 的全盘扫描。

配置依赖也已在独立且明确不完整的小目录实际验证：40722489 以300→150→300 dpi自动重绘所请求单个manifest，无外层force；尺寸4410×1920→2205×960→4410×1920，恢复后配置及PNG摘要一致。小目录未冒充全量结果、未执行清理。原有结果和当前未提交的无关文件均保留。
