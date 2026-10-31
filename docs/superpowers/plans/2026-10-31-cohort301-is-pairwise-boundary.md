# 301 份材料 IS 补齐与两两比较 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 补齐剩余 265 份材料的 IS，复用并补齐单材料基础结果，完成 45,150 对比较，得到 IS 变化位点、TAD 边界事件、边界重排分类和最终批量热图。

**Architecture:** 使用主分支现有分析规则，按“IS → 单材料基础准备 → 小规模完整比较 → 全量分批比较”推进。单材料产物共享，比较对按每批 100 对组织，由一个控制器依次处理批次；各批次内部仍由 Snakemake 调度多个 dsub 作业。补充材料清单、配置传递、验收和热图来源报告等衔接，不重写统计方法。

**Tech Stack:** Snakemake 8、cluster-generic、Donau dsub、Python、pandas、NumPy、PyYAML、cooler/hictk、cooltools、CWorld、Meltron、3DNetMod、pytest、现有离线 Conda 环境。

**Spec:** `docs/superpowers/specs/2026-10-31-cohort301-is-pairwise-boundary-design.md`。

## Global Constraints

- 输入为 `/share/home/xhhuang24/project/PanTE/compare_mtx_v2/rawdata/All_samples` 下 301 个 mcool，保持只读。
- 共享产物根目录固定为 `/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/results`；临时数据为同一项目根目录的 `tmp`。
- 4,000 bp；窗口 bins `[25, 50, 75, 100, 125]`；步长比例 `0.2`；TAD 4/8/20 kb × raw/balanced。
- IS 距离 `[32000, 60000, 92000, 120000, 152000, 180000, 212000, 240000, 272000, 300000]` bp。
- 材料 ID 字典序固定 A/B，45,150 对不重复比较；方向 A → B，ΔIS 为 B−A。
- primary 与 preliminary 分开；沿用现有分类和缺测规则，不推断完整 TAD 拓扑或 DNA 重排。
- 旧 KNN 染色体绘图默认关闭，KNN 数值分析保留；最终热图每批最多 50 个位点，PNG/PDF，沿用最弱 20% 排除规则。
- 使用 xhhuang24、arm 队列、既有离线环境；禁止在计算节点联网建环境。
- 不从当前有大量修改的迁移分支启动生产；不批量提交该目录的历史改动。
- 大文件校验按材料复用；不在 45,150 对比较中反复完整哈希双方 mcool。
- 不全局删除结果，不伪造完成标记，不自动清空工作流锁，不使用 `--nolock` 绕过并发冲突。
- 试跑后按实际配额限流；当前已验证调度器正常，不修改其系统配置权限。
- 本文中的新增脚本、CLI 和规则是待实现接口，不是本轮已经可执行的程序。

## Review Focus

1. 旧 36 份 manifest 意外遮蔽 301 份清单：Task 1/2 测试旧索引同时存在时仍使用本轮权威索引。
2. 清单扩容或配置路径变化导致已有材料无谓重跑：Task 2/3 用已有产物、真实变更和清单新增三种情况验证复用边界。
3. 空结果与坏文件混淆：Task 3/6 验证合法表头空结果通过，截断、坏 schema、缺染色体不通过。
4. 两个控制器写同一输出或反向重复比较：Task 1/2/7 验证唯一比较方向、单写者和批次失败续跑。
5. 来源报告缺失，以及 IS 字节改变但 mtime 不变：Task 5/6 用小文件和替身提交器验证报告依赖、内容校验和重选；真实计算节点试跑再验证运输链。

## 用户可见的运行顺序

| 阶段 | 得到什么 | 完成后才进入下一阶段 |
| --- | --- | --- |
| A：补齐 IS | 301 份 `S_IS.tsv` | 每材料 26 条染色体 × 十尺度齐全 |
| B：补齐基础信息 | 301 份 O/E、五尺度 GAP/QC/窗口、统一边界 | 基础结果实际文件与参数通过审计 |
| C：完整试跑 | H1398–L134 及两对新增材料的最终分类和图片 | 数值回归、资源测量、50 位点批次检查通过 |
| D：全量比较 | 45,150 对 IS-change、边界分类及图片 | 每对产物和批次清单均验收 |
| E：汇总交付 | 材料状态、比较状态、分类统计、图片索引 | 无漏材料、漏对和未解释的失败 |

## 文件分工

以下代码路径均相对于执行 checkout。运行目录固定如下，文中 RUN 是这个目录的简称；执行命令使用同一个环境变量，避免在不同 checkout 中写入不同位置。实际科学产物仍写入上面固定的共享 results。

```bash
export COHORT_RUN_DIR=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/outputs/cohort301-20261031
export CONDA_PREFIX_DIR=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.snakemake/conda
export XDG_CACHE_HOME="$COHORT_RUN_DIR/cache"
export MPLCONFIGDIR="$COHORT_RUN_DIR/matplotlib"
```

| 文件 | 职责 |
| --- | --- |
| 新增 `scripts/cohort_catalog.py` | 权威材料索引、比较对唯一化、确定性分批 |
| 新增 `scripts/prepare_cohort.py` | 将输入目录整理成 RUN 下的 manifest、比较清单及参数快照 |
| 新增 `scripts/cohort_targets.py` | 按阶段产生现有规则的目标路径，不实现科学计算 |
| 新增 `scripts/audit_cohort.py` | 核验基础/比较产物，发布状态和全队列汇总 |
| 新增 `scripts/cluster/run_cohort301.dsub` | 计算节点控制器：阶段门槛、顺序批次、限流、作业回执 |
| 修改 `Snakefile` | 索引只读一次、比较查找使用字典、权威 mcool manifest、有效配置路径 |
| 修改 `rules/extract_chrom.smk`、`rules/validate_inputs.smk`、`rules/tad.smk` | 使用权威 mcool manifest；清单扩容不等于已有样本内容变更 |
| 修改 `rules/knn_empirical_pvalue.smk`、`rules/is_change.smk`、`rules/is_boundary_annotation.smk` | 子脚本使用同一有效配置快照 |
| 修改 `scripts/verify_locus_heatmap_provenance.py`、`rules/locus_heatmap.smk` | 复用单材料来源基线，为每对比较声明来源报告生产者 |
| 新增 `test/cohort/` | 只验证新增的索引、阶段、缓存和验收行为，使用小数据与替身调度器 |
| 修改 `README.md` | 写明入口、阶段、结果位置和续跑方法 |

## Task 1：冻结主分支版本并生成 301 份材料及全部比较清单

**Files:** Create `scripts/cohort_catalog.py`、`scripts/prepare_cohort.py`、`test/cohort/test_catalog.py`；生成 RUN 下的 `manifest.tsv`、`manifest_mcool.tsv`、`pairs/all.yaml`、`pairs/batches/b0001.yaml` 至 `b0452.yaml`、`run_receipt.json`。

**Interfaces:**
- `discover_samples(source_dir: Path) -> pd.DataFrame`，列为 `sample_id,cool_uri,assembly`，ID 使用文件 stem，assembly 沿用 `cotton`。
- `build_pairs(sample_ids: list[str]) -> list[dict[str, str]]`，每行 `name,sample_a,sample_b`。
- `split_pairs(pairs: list[dict[str, str]], batch_size: int = 100) -> list[list[dict[str, str]]]`。
- `python scripts/prepare_cohort.py --source-dir PATH --run-dir PATH --batch-size 100`，生成文件并以非零状态拒绝重复 ID、坏 URI 或参考不一致。

- [ ] **先保护工作现场。** 在 master 工作目录只审阅并提交已授权的旧 KNN 开关及本计划；不暂存迁移分支文件。记录实际提交 SHA，使用 `superpowers:using-git-worktrees` 在执行时建立 master 派生工作分支。
- [ ] **写索引失败测试。** `test_pairs_are_complete_and_unique` 断言 301 个 ID 产生 45,150 对，A < B，名称等于 `A_vs_B`，无自比较；分批数 452、前 451 批各 100 对、末批 50 对。`test_duplicate_ids_and_reference_mismatch_fail` 覆盖重复 ID 和染色体长度冲突。

```python
def test_pairs_are_complete_and_unique():
    pairs = build_pairs([f"S{i:03d}" for i in range(301)])
    assert len(pairs) == len({p["name"] for p in pairs}) == 45150
    assert all(p["sample_a"] < p["sample_b"] for p in pairs)
    assert all(p["name"] == p["sample_a"] + "_vs_" + p["sample_b"] for p in pairs)
    batches = split_pairs(pairs, 100)
    assert [len(b) for b in batches] == [100] * 451 + [50]
```

- [ ] **运行失败测试。** `python -m pytest -q test/cohort/test_catalog.py`；预期新增模块缺失导致失败。
- [ ] **实现上述接口及准备 CLI。** 排序后原子写文件；两个 manifest 同为 301 行，现有 mcool 直接进入就绪索引，避免为已经是 mcool 的材料提交转换空作业。登记代码 SHA、配置与五背景路径/哈希、源文件元数据。
- [ ] **验收清单。** 同一命令重跑的清单内容不变；H1398_vs_L134 恰好出现一次；301 个 mcool 均有 4/8/20 kb 和一致参考；运行记录中的 results 路径指向项目主结果目录。

实际准备命令为 `python scripts/prepare_cohort.py --source-dir /share/home/xhhuang24/project/PanTE/compare_mtx_v2/rawdata/All_samples --run-dir "$COHORT_RUN_DIR" --batch-size 100`；本轮不执行尚未实现的命令。
- [ ] **提交本任务代码及测试。** 提交信息：`feat: catalog 301 samples and all pairwise comparisons`；大批生成清单和结果保留为运行产物。

## Task 2：让既有流程可靠读取全队列索引和阶段配置

**Files:** Modify `Snakefile`、`rules/extract_chrom.smk`、`rules/validate_inputs.smk`、`rules/tad.smk`、`rules/knn_empirical_pvalue.smk`、`rules/is_change.smk`、`rules/is_boundary_annotation.smk`；Create `scripts/cohort_targets.py`、`scripts/cluster/run_cohort301.dsub`、`test/cohort/test_workflow.py`。

**Interfaces:**
- 配置新增 `mcool_manifest`、`effective_config_path`，默认分别为原有 `data/manifest_mcool.tsv`、checkout 的 `config/config.yaml`；本轮都传绝对路径。
- 配置 `manifest` 指向 RUN 的 301 份清单；每批 `window_compare.pairs_file` 指向相应 100 对清单。
- `stage_targets(stage: str, samples: list[str], comparisons: list[str], config: dict) -> list[str]`；stage 为 `is,prepare,compare`，返回绝对路径。
- `bash scripts/cluster/run_cohort301.dsub "$COHORT_RUN_DIR" STAGE`；STAGE 为 `is,prepare,pilot,compare,audit`，所有生产阶段默认真实执行；`DRY_RUN=1` 只打印/模拟而不调用 dsub 提交器。

- [ ] **写阶段及复用失败测试。** `test_cohort_manifest_wins_over_legacy_36` 验证旧索引存在仍读取 301 份权威索引；`test_is_stage_has_no_pairwise_or_oe_jobs` 验证 IS 目标仅依赖必要矩阵；`test_prepare_stage_has_no_pairwise_jobs`；`test_manifest_growth_does_not_recompute_unchanged_sample`。

```python
def test_is_targets_are_shared():
    targets = stage_targets("is", ["H1387", "L001"], [], {"outdir": "/results"})
    assert targets == ["/results/IS/H1387/H1387_IS.tsv", "/results/IS/L001/L001_IS.tsv"]
```

- [ ] **运行失败测试。** `python -m pytest -q test/cohort/test_workflow.py`，记录缺失接口或错误 DAG 的失败。
- [ ] **实现配置与索引传递。** 材料和比较表每个 Snakemake 进程只解析一次；`get_pair_samples` 用字典定位；解析生产前拒绝未知样本。权威 mcool 索引路径与旧转换规则输出分离，所有消费者改用同一路径；其生成由准备步骤负责。不要继续优先打开旧 `data/manifest_mcool.tsv`。
- [ ] **隔离有效配置。** 每阶段/每批生成完整、不可变快照，并通过 `--configfile` 传给控制器/worker；原来硬编码 `--config config/config.yaml` 的子命令改读 `effective_config_path`。`outdir`、`tmpdir`、`tad.run_root`、背景路径均明确指向共享位置，离线 Conda 前缀显式传入。
- [ ] **保护已验收缓存。** 对已审核的 cohort 索引依赖使用 Snakemake `ancient(...)` 避免索引时间戳扩容触发所有材料；实际 mcool 仍作为普通输入，源码、科学参数变化必须使来源审计失效。不能用全局关闭 rerun triggers 或伪造 mtime 掩盖真实变更。比较前检查计划 DAG，若仅因路径迁移要重算全部既有结果，先完成来源与元数据适配。
- [ ] **实现单写者控制器。** 一个 RUN、一个共享结果目录只允许一个生产控制器；用控制器持有的非阻塞 `flock` 拒绝第二写者。控制器顺序运行阶段/批次；子作业并发由 `--jobs` 控制。保存不可变快照、dsub 作业 ID、阶段退出码；失败批次不发布成功状态，独立批次可继续。
- [ ] **验证真实 Snakefile 的 dry-run。** 关闭旧 KNN 后不得出现 `plot_knn_chrom`/旧扫描；KNN 数值、Meltron、IS-change、边界注释、最终热图目标仍存在。用替身提交器验证 `DRY_RUN=1` 提交次数为零、第二控制器拒绝、worker 读取同一快照。
- [ ] **提交本任务。** `feat: add staged cohort execution with immutable configs`。

## Task 3：按实际内容验收缓存，生成阶段状态表

**Files:** Create `scripts/audit_cohort.py`、`test/cohort/test_audit.py`。

**Interfaces:**
- `audit_samples(manifest: Path, outdir: Path, stage: str, config: dict) -> pd.DataFrame`。
- `audit_comparisons(pairs_file: Path, outdir: Path, config: dict) -> pd.DataFrame`。
- CLI：`python scripts/audit_cohort.py --run-dir "$COHORT_RUN_DIR" --stage inventory`；`--stage` 还接受 `is,prepare,compare,final`。发布 RUN 下 `status/samples.tsv`、`status/comparisons.tsv`、`status/batches.tsv` 及 `summary.json`。阶段必需产物不齐时返回非零；inventory 允许记录待补齐状态。
- 状态值固定为 `ready,missing,invalid,blocked,failed`；样本表含 `sample_id,stage,status,reason`，比较表含 `comparison,sample_a,sample_b,status,reason,n_primary,n_preliminary`。

- [ ] **写审计失败测试。** `test_done_marker_cannot_hide_missing_h5`、`test_is_requires_26_chroms_and_10_scales`、`test_header_only_pair_result_is_valid`、`test_truncated_result_is_invalid`、`test_changed_science_config_invalidates_reuse`，用微型 TSV/H5/BED 固定断言。
- [ ] **运行失败测试。** `python -m pytest -q test/cohort/test_audit.py`。
- [ ] **实现审计接口。** 检查 schema、相应染色体/尺度覆盖、H5 可打开、矩阵尺寸/参考、来源与参数；IS 允许按原方法缺测，不把“存在 NaN”误判为失败。合法无事件表保留表头并标为 ready。
- [ ] **执行只读库存审计。** 把对话核实的 36/265、301 份 TAD、2/299 unified 边界作为核对基线；出现差异记录实际文件及原因。无法证明来源一致的缓存标为 invalid，不擅自覆盖或删除。
- [ ] **冻结材料来源基线。** 每份 mcool 的内容哈希在计算节点只算一次，保存于 RUN 的 `provenance/samples/S.json`；记录文件路径、大小、mtime、参考、参数/代码指纹及相关小表校验值。后续使用期间源文件变化则停止该样本相关任务，不能仅凭路径相同继续复用。
- [ ] **提交本任务。** `feat: audit reusable cohort inputs and stage outputs`。

## Task 4：在计算节点补齐 265 份材料 IS

**Files:** Reuse `rules/extract_chrom.smk`、`rules/compute_IS.smk`；Use Task 2 控制器、Task 3 审计器；生成 RUN 的 `config/is.yaml` 和阶段回执。

**Interfaces:** 消费 301 份就绪 mcool 索引；目标为 301 个绝对路径 `results/IS/S/S_IS.tsv`；只有未通过审计的目标及其必要上游进入补算。

- [ ] **模拟 IS 阶段。** `DRY_RUN=1 bash scripts/cluster/run_cohort301.dsub "$COHORT_RUN_DIR" is`；确认材料集合为缺失的 265 份及明确记录的坏缓存，比较对任务数为零，旧 36 份未无谓重算。
- [ ] **验证主机身份与离线前缀。** 在主机环境运行 `id`、`djob -u xhhuang24 -ps 5`、`dqueue`；用固定前缀执行 `bash scripts/conda_envs.sh verify`。隔离环境失败时换主机执行通道，不 chmod 集群配置。
- [ ] **全部缺失材料并行入图（2026-10-31 用户修正）。** 将审计后缺失的全部 265 份材料一次交给同一个 Snakemake 任务图，最多并行 64 个作业。每个材料的矩阵准备完成后，立即放行其 26 个染色体 IS 作业；每个作业内复用矩阵计算 10 种距离，最后独立合并。取消“先等 H1387 全部 IS 完成”的前置门槛，记录资源与耗时但不阻塞其他材料。已有 36 份合格 IS 复用；后续 3 对比较试跑保持原安排。
- [ ] **批量补齐缺失材料。** 使用 `dsub -q arm -aa -R 'cpu=4,mem=16000MB' bash scripts/cluster/run_cohort301.dsub "$COHORT_RUN_DIR" is` 提交控制器。IS 阶段最多并行 64 个作业，总 CPU 预算为 640；矩阵准备每作业 10 CPU，染色体 IS 每作业 4 CPU。计算节点按队列资源安排运行，不要求独占节点。
- [ ] **验收。** `python scripts/audit_cohort.py --run-dir "$COHORT_RUN_DIR" --stage is` 返回零；301 份汇总、7,826 份染色体清单、78,260 个清单所指十尺度 bedGraph 齐全。剩余 265 份对应 6,890 个 IS 染色体作业和 265 个汇总作业，另加缺失矩阵上游；这些是累计数量。

## Task 5：补齐 O/E、GAP、窗口和统一边界，接通最终热图来源报告

**Files:** Reuse `rules/extract_expected.smk`、`rules/compute_oe_matrix.smk`、`rules/compute_gap_qc.smk`、`rules/sliding_window.smk`、`rules/is_boundary_annotation.smk`；Modify `scripts/verify_locus_heatmap_provenance.py`、`rules/locus_heatmap.smk`；Create `test/cohort/test_provenance.py`。

**Interfaces:**
- prepare 目标：每材料 O/E、五尺度 GAP/QC/四类 H5、unified 边界及其 offsets/views/unevaluable 四表。
- 为既有来源校验 CLI 增加可选 `--sample-baselines RUN/provenance/samples`；默认旧用法保持兼容。
- 新规则 `verify_locus_heatmap_provenance` 消费双方统一边界、来源基线、IS-change 注释、point map、配置；产生 `results/tad_boundary_events/C.locus_heatmap_provenance.json`，报告格式与当前绘图读取器兼容。

- [ ] **写来源衔接失败测试。** `test_plot_has_provenance_producer` 验证新比较的报告有生产规则；`test_two_pairs_reuse_one_sample_hash` 用替身哈希器断言同一材料的大文件只校验一次；`test_baseline_or_code_mismatch_blocks_report` 验证变更被拒绝。
- [ ] **运行失败测试。** `python -m pytest -q test/cohort/test_provenance.py`。
- [ ] **实现来源基线复用。** 先确认现有校验器的单样本恢复逻辑与 schema，再复用 Task 3 基线；每对继续核对直接小表的兼容性与分类，不重复恢复共享边界或完整读取双方 mcool。报告成功前不允许绘图；损坏、旧版本或不兼容报告不能当作 ready。
- [ ] **模拟基础准备。** `DRY_RUN=1 bash scripts/cluster/run_cohort301.dsub "$COHORT_RUN_DIR" prepare`；确认缺失 O/E、GAP、窗口和 299 份统一边界进入 DAG，已验收的 301 份 TAD 调用不重跑。
- [ ] **提交并验收基础准备。** 控制器用与 Task 4 相同的 dsub 方式、STAGE 改为 prepare。完成后 `python scripts/audit_cohort.py --run-dir "$COHORT_RUN_DIR" --stage prepare` 返回零；五尺度 GAP/QC 和窗口各覆盖 301 份材料。
- [ ] **提交本任务代码。** `feat: reuse sample provenance for final cohort heatmaps`。

## Task 6：用三对比较走完位点、分类、热图并确定运行资源

**Files:** Reuse `rules/window_compare.smk`、`rules/knn_empirical_pvalue.smk`、`rules/meltron.smk`、`rules/is_change.smk`、`rules/is_boundary_annotation.smk`、`rules/locus_heatmap.smk`；Modify `scripts/cluster/run_cohort301.dsub`；Create `test/cohort/test_acceptance.py`；生成 RUN 的 `pairs/pilot.yaml`、`pilot_report.json`、`resource_policy.json`。

**Interfaces:** 试跑固定为 H1398_vs_L134、H1387_vs_H1398、H1387_vs_L134；全部使用同一科学参数。

- [ ] **写小数据验收测试。** `test_empty_pair_finishes_with_empty_manifest`；`test_51_loci_create_two_plot_jobs` 断言批次大小为 50 和 1；`test_missing_coverage_is_not_gain_or_loss`；`test_a_to_b_labels_are_preserved` 验证 point_state 与双方 ID；`test_is_bytes_change_reselects_with_same_mtime` 调用小数据筛选/审计接口验证内容变化，无需在登录节点跑漫长集群集成测试。

```python
def test_a_to_b_point_labels_are_preserved():
    assert classify_point(True, False, "") == "lost_in_B"
    assert classify_point(False, True, "") == "gained_in_B"
    assert classify_point(True, True, "stronger_in_B") == "strengthened_in_B"
```

其中 `classify_point` 从现有 `scripts/is_boundary_point_state.py` 导入。资源保护另用替身队列测试 `test_insufficient_cpu_or_storage_blocks_submission`，断言额度不足时提交次数为零。
- [ ] **运行新增验收测试和必要的现有规则测试。** `python -m pytest -q test/cohort/test_acceptance.py test/multiscale/test_multiscale_workflow.py test/is_change/test_is_change_workflow.py test/is_boundary/test_workflow.py test/locus_heatmap/test_locus_heatmap_workflow.py`。缓存变量指向 RUN/cache；新测试不使用真实 dsub。
- [ ] **在计算节点运行 pilot。** 使用同一控制器，STAGE 为 pilot；先完成 Task 4/5 阶段验收。先把 H1398_vs_L134 的科学结果表和来源记录冻结到 RUN/regression/H1398_vs_L134/original，再在共享结果目录重算该对的比较阶段，禁止强制重算其单材料基础结果；冻结的参照不随运行更新。其余两对写共享结果目录并纳入最终完成状态。
- [ ] **核对结果一致性。** 同一输入/配置下，H1398_vs_L134 的位点 key、分类和事件数一致；数值列 `rtol=1e-10, atol=1e-12, equal_nan=True`；只排除时间戳、绝对路径等非科学元数据。浮点差异超限必须解释，不能直接放宽阈值。
- [ ] **验证最终热图。** 按主分支筛选后每批最多 50 位点，PNG/PDF、批次清单、来源报告和 prune 报告一致；无位点时零绘图批次正常完成。验证真实 worker 和同一配置快照的读取、失败续跑，给每次运输链检查设置 30 分钟上限，停滞时保存日志后单独定位。
- [ ] **确定资源策略。** 用试跑 benchmark 给出每规则墙钟时间、实际 CPU 利用、峰值内存、表格/图片字节数与文件数。可用 CPU 预算根据真实用户/组配额减去已占用量取得，不把队列总空闲量当成账户配额。并发上限按 `min(32, floor(本次可用 CPU 预算 / 80))` 保守起步；预算不足 80 时先制定一致的线程配置再提交，不能仍申请 80 核。提交频率最多 2 jobs/s、状态查询最多 5 次/s。剩余存储和文件数预算需分别覆盖 `2 × 三对试跑中最大单对用量 × 未完成比较数`，另计尚缺基础数据；不满足时暂停新增批次并保留已完成结果。
- [ ] **提交验收代码与文档。** `test: validate complete cohort comparison and batched plots`。

## Task 7：分批完成全部 45,150 对比较

**Files:** Use RUN 的 `pairs/batches/`、`config/compare-bNNNN.yaml`、`status/`、`resource_policy.json`；Modify 控制器并补充 `test/cohort/test_resume.py`。

**Interfaces:** 每批最多 100 对，452 批；同一个控制器顺序推进批次，每批内按 Task 6 策略并行。compare 阶段以最终位点、边界表、IS 诊断图和最终热图 prune 报告为目标，旧 KNN 图不在目标集合内。

- [ ] **写断点测试。** `test_failed_pair_does_not_mark_batch_complete`、`test_resume_skips_audited_ready_pairs`、`test_batch_snapshots_are_immutable`；替身作业模拟一次失败后恢复，断言已完成基础步骤执行次数不增加。
- [ ] **实现续跑索引。** 每批开始前审计该批已完成比较，只提交待完成目标；`--keep-going --rerun-incomplete --latency-wait 180`，worker 仍由现有 submit/status/cancel wrapper 管理。不在仍有子作业运行时替换配置快照或切换 checkout。
- [ ] **提交全量阶段。** 按 Task 6 的资源策略提交 STAGE=compare 控制器。生产结果包括：窗口指标 → KNN → Meltron 双方向 → 五尺度候选合并 → IS-change → 边界匹配与联合注释 → IS 诊断图 → 最终 50 位点批量热图。
- [ ] **每批发布回执。** 比较状态、失败原因、作业 ID、耗时和输出位置写入 RUN/status；合法零位点比较同样计入完成。只重试失败作业/比较，不重启全队列计算。
- [ ] **完成批次验收。** 452 个批次的比较集合恰好等于 all.yaml 的 45,150 对；已有 pilot 产物通过审计后跳过；图的完成状态与数值分析完成状态分开记录。
- [ ] **提交控制器及续跑测试。** `feat: resume all-pairs cohort runs by audited batch`。

## Task 8：发布最终位点、边界类型及全队列索引

**Files:** Extend `scripts/audit_cohort.py`；Create `test/cohort/test_summary.py`；Update `README.md`；生成 RUN 的最终状态和结果索引。

**Interfaces:** 输出 `summary/comparison_summary.tsv`、`summary/boundary_class_counts.tsv`、`summary/figures_index.tsv`、`summary/final_report.md`。汇总表必须带 `comparison,sample_a,sample_b`，逐对流式处理，避免把全部窗口表读入一台机器的内存。

- [ ] **写汇总测试。** `test_primary_and_preliminary_counts_are_separate`、`test_summary_keeps_a_to_b_direction`、`test_no_missing_or_duplicate_pair`、`test_figures_match_batch_manifests`，固定分类计数与文件集合断言。
- [ ] **生成每对摘要。** 保留 position/strength/point_state 和可评估性各自的计数；把 `not_at_boundary`、ambiguous、unevaluable 明确列出，不能为了绘图过滤而从数值摘要删除。
- [ ] **完成全队列验收。** `python scripts/audit_cohort.py --run-dir "$COHORT_RUN_DIR" --stage final` 返回零；301 份 IS、301 份基础结果、45,150 对分析结果、全部筛选后图像均 ready。若图像尚未齐全，明确报告“数值完成、绘图未完成”，不能发布整个项目完成。
- [ ] **交付索引。** README 写明入口、固定结果根目录、比较方向、主/初步位点区别、图的筛选、每 50 位点一个作业、旧 KNN 图关闭及失败续跑命令；记录源码 SHA 和配置快照。
- [ ] **提交汇总代码与文档。** `docs: document cohort results and completion criteria`。

## 每一步的主要产物位置

S 为材料名，C 为比较名，W 为 w25/w50/w75/w100/w125；以下均位于共享 results 内。

| 步骤 | 位置与文件 |
| --- | --- |
| 原始/平衡染色体矩阵 | `raw/S/S__CHR.raw.cool`；`balanced/S/S__CHR_iced.cool` |
| expected / O/E | `expected/S/` 的 `_cooltools.tsv`、`_expected.npz`；`oe/S/` 的 `_oe.npz` |
| GAP/QC 与窗口 | `window_scales/r4000/W/windows/S/` 的 `_gaps.tsv`、`_window_qc.tsv` 及四类 H5 |
| IS 染色体与汇总 | `cworld_insulation/S/` 的十尺度 bedGraph 与 `.is_manifest.tsv`；`IS/S/S_IS.tsv` |
| 单材料边界整理 | `tad_boundaries/S.multires.unified.boundaries.tsv`、`.boundary_jitter_offsets.tsv`、`.annotation_views.tsv`、`.tad_unevaluable.tsv` |
| 窗口比较 | `window_scales/r4000/W/window_compare/C/` 的 covariates、gaussian_metrics、tw、window_pair_metrics TSV |
| KNN / Meltron | 相应尺度的 `knn_empirical_pvalue/C/`；`meltron/C/` 的 intervals、interval_map、condensation、decondensation、merged TSV |
| 五尺度候选合并 | `multiscale/r4000/C/` 的 `all_scale_candidates.tsv`、`candidate_union.tsv/.bed` |
| IS 位点 | `multiscale/r4000/C/is_change/` 的 `_is_change_loci.tsv`、`_is_change_loci_preliminary.tsv`、`_is_change_masked.bed` |
| 边界事件/分类 | `tad_boundary_events/C.*` 的 boundary_events、boundary_event_stability、matching_qc、boundary_strength_by_scale、boundary_strength_summary、annotation_qc、annotation_summary、boundary_point_map TSV |
| 最终带分类位点表 | `multiscale/r4000/C/is_change/C_is_change_loci.boundary_annotated.tsv`，另有 preliminary 表 |
| 来源与图片 | `tad_boundary_events/C.locus_heatmap_provenance.json`；IS 诊断图 `figures/manifest.tsv`；最终图 `locus_heatmaps/` 的 filtered/excluded 清单、batches、batch manifest/done、PNG/PDF、prune 报告 |

日志、benchmark、完成标记和集群 stdout/stderr 分别保留；临时 CWorld matrix 位于共享 tmp/cworld_matrix。阶段结束不自动删除仍被绘图或续跑使用的输入。

## 自审与执行交接

- [x] 已覆盖 265 份 IS 补齐、单材料结果复用、45,150 对比较、最终分类、50 位点绘图与旧 KNN 关闭。
- [x] 已区分文件存在、数值结果有效、绘图完成三种状态。
- [x] 已为旧索引遮蔽、配置路径、缓存误用、空结果、并发写入、来源报告和内容变化安排对应检查。
- [x] 既有算法与列定义沿用主分支；本轮不实现新科学方法。
- [x] 本计划只保存设计与执行步骤，没有执行新增 CLI，也没有提交生产作业。

执行时先读取配套 Spec，再逐任务完成与审阅。现有 Snakemake+dsub 执行方式已确定；计划审阅确认后才进入实现及计算提交。
