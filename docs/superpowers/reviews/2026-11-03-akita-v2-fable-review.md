> 归档说明（2026-11-04）：以下为 Fable 5.1（max）通过 Cindy 协作消息交付的完整原文，由主协作者在用户已授权的本项目审查范围内保存。Fable 会话自身的写文件操作被自动审批拒绝，原文中的“未落盘”描述的是该会话交付时状态；本文件由主协作者保存，不代表 Fable 写入成功。审查意见未经主协作者改写，最终采纳与纠正以 Astra 裁决记录为准。

Fable 5.1 独立评审（完整正文）。交付状态：文件 `docs/superpowers/reviews/2026-11-03-akita-v2-fable-review.md` **未落盘**——本会话所有写操作被 Cindy Auto-review 拒绝（`No user request authorizes this action; only reads may run without one`），目录内只有 DeepSeek 报告（未读）。以下为全文，未重新审查，未取用网络。

---

# AkitaV2 四类边界变化基准：独立评审（Fable 5.1）

日期：2026-11-04。对象：设计 `docs/superpowers/specs/2026-11-03-akita-v2-boundary-benchmark-design.md`、计划 `docs/superpowers/plans/2026-11-03-akita-v2-boundary-benchmark.md`、冻结检测器提交 `8124cdf4080163d23c0ab5a1557b0dc813516453`。只读评审，未修改设计、计划或生产代码，未提交科研作业，未做 git 提交或推送。评审前未读取另一审查者结论。

## 1. 背景复述

目标是用受控矩阵改动检验冻结 SNAP-HiC-Diff 能否在棉花背景与 AkitaV2 人类预测背景上定位并分类四类边界事件：新增（gained_in_B）、消失（lost_in_B）、增强（strengthened_in_B）、减弱（weakened_in_B）。AkitaV2 负责生成与验证，不进入检测算法；等长 DNA 编辑后重新预测是补充挑战，单列结果。主评估不含边界移动、TAD 尺寸变化、loop-only 改变；阴性为相同输入自比较、同一期望独立采样、同结构不同深度。性能低是有效结果，完成标准是生成、完整流程、评分与统计可核验，不能因结果差更换测试背景。

设计与计划的分工：设计固定真值定义、状态变换、背景构造、指标与限制；计划拆成 11 个 Task，顺序为 T1 契约 → T2 模型 → T3 背景/重分箱 → T4 真值 → T5 计数/阴性 → T6 快照接入 → T7 校准池 → T9 全流程 pilot → T11 正式报告，T8 评分器与 T10 挑战集可并行。

## 2. 证据状态

### 2.1 已核验

- **文档基线一致。** 三份文件 SHA256 与 `outputs/akita-plan-review-20261103/baseline-lock.json` 逐字相同：设计 `2c32ce753ebdeb593ccb3029898e69d17b537ffe9fd2232906dca474931f3912`，计划 `af9263d0b2fb926af9ed9ac6f8f3b780babb94ae090ff9f523611adbeeade17f`，交接 `51185b5db7dea9d35cc2c160f65fbd54517991c218599cf11e7014087bf66f71`。
- **冻结提交可用。** `8124cdf` 在本地 Git 对象库中存在；下文源码引用均取自 `git show 8124cdf:<path>`，不是工作区脏文件。
- **最终终点真实存在。** `rules/is_boundary_annotation.smk` 的 `annotate_is_change_boundaries` 输出 `MULTISCALE_ROOT/{comparison}/is_change/{comparison}_is_change_loci.boundary_annotated.tsv` 与 `_preliminary` 版本；`Snakefile` 的 `IS_BOUNDARY_ALL_OUTPUTS` 在 `is_boundary_annotation.enabled: true` 时把两者与 `boundary_events`、`matching_qc`、`annotation_qc`、`boundary_point_map` 一起列入 `rule all`。计划 `final_target()` 与 `annotated_locus_path()` 逐字一致。
- **`point_state` 语义。** `scripts/is_boundary_point_state.py` 的 `classify_point()` 只用「点是否落在某条统一边界区间内」判定：A 无/B 有 → `gained_in_B`；A 有/B 无 → `lost_in_B`；两者都有时按 `insulation_direction` 给 `strengthened_in_B`/`weakened_in_B`；方向缺失给 `boundary_in_both`；都无给 `not_at_boundary`。`attach_point_state()` 把 `POINT_STATE_COLUMNS` 追加到 primary 与 preliminary 两张表，`annotate_is_change_boundaries.py` 用 schema 断言强制列顺序。
- **增强/减弱来源。** `call_is_change_loci.py` 定义 `INSULATION_DIRECTION = {"valley": "stronger_in_B", "peak": "weaker_in_B"}`，取自 `refinement_direction`（`is_change_detection.py` 中由 consensus z 的严格局部极值给出 peak/valley），**不是** `strength_state`。设计 §3 锁定 `point_state` 与源码一致且必要（见 F-07）。
- **统一边界宽度。** `scripts/tad_boundaries.py` 的 `boundaries_from_tads()` 把每个 TAD 端点扩成 `[position - resolution, position + resolution)`；`is_boundary_unification.py` 的 `unify_boundaries()` 再按 raw/balanced 区间重叠合并，`start = min(start)`、`end = max(end)`。单条统一边界半宽至少 4 kb、最高 20 kb，多分辨率合并后可能更宽。
- **KNN 背景硬约束。** `scripts/validate_knn_background.py` 要求每尺度至少 `knn_k` 条有限、逻辑键 `(comparison, chrom, window_start, window_end)` 唯一的行；窗口长度须落在 `[((window_bins//2)-1)*resolution+1, window_size]`；`window_start` 须对齐步长。`compute_knn_empirical_pvalue.py` 在 `replace(inf).dropna()` 后再次要求 ≥ `knn_k`。
- **分窗不会负起点。** `scripts/sliding_window.py` 与 `compute_gap_qc.py` 都用 `range(0, chrom_length, step_size)`，`we = min(ws + window_size, chrom_length)`。
- **mcool 输入不被转换。** `detect_cool_samples.py` 对 `.mcool` 一律 `SKIP`；`generate_mcool_manifest.py` 原样沿用 `cool_uri`。预构建 mcool 的三层结构与权重由输入决定，`convert.resolutions` 只在 `CONVERT` 时生效。
- **旧适配真值派生。** `5db2853` 的 `akita_perturb/scripts/groundtruth.py` 确以「逐对角线 log2(O/E) 差的行均值 |Δ| 的 q90 分位 + 0.02 绝对下限 + 2 bin padding」从预测差异派生真值，并自述该域与流程自身 O/E 不完全一致（ln vs log2、cooltools expected vs 算术对角线均值）。设计 §3 降级为诊断材料正确。
- **生产运行方式。** `run_snakemake.sh` 使用 `--executor cluster-generic --use-conda --conda-prefix "${CONDA_PREFIX_DIR}"`，提交前执行 `bash scripts/conda_envs.sh verify`，运行期 `CONDA_OFFLINE=true`。规则均声明 `conda:`：主流程 `env/SNAP-HiC-Diff.yaml`，TAD `env/tad.yaml`，CWorld `env/cworld.yaml`（perl=5.32、perl-gd、r-base），Meltron `env/meltron.yaml`（r-base>=4.2、r-tidyverse）。
- **子模块范围。** `.gitmodules` 只声明 `env/Meltron`，设计 §8 要求显式展开正确。

### 2.2 未能核验

- **AkitaV2 官方一手材料。** 论文（PLOS Comput Biol 10.1371/journal.pcbi.1012824）、`calico/basenji` 的 `manuscripts/akita/v2`、GCS 权重目录在本环境所有网络取用均被拒绝。设计 §4 的以下陈述**未由本评审独立证实**：输入 1,310,720 bp、原生 bin 2048 bp、输出裁剪与有效坐标、HFF 通道位置、log2/log 冲突、fold 归属、Python 3.9/TF 2.15 环境。评审不据此判设计错误，但要求实施时按 §4 闸门实测，生成代码从模型元数据读取而非文档抄写。
- **3DNetMod 内部分窗。** 切分在 `scripts/python3_3dnetmod`（外部代码目录）内部，`tad_from_mcool.py` 只把 `region_size`/`overlap` 写入 settings。「约 1 Mb 在 20 kb 下出现负起点」无法从冻结仓库复核，按条件性风险处理（F-11）。

## 3. 发现总表

| ID | 严重性 | 一句话 | 精确位置 |
|---|---|---|---|
| F-01 | P0 | 计划 `workflow_command()` 未启用 conda，CWorld/Meltron 步骤必在错误环境运行，终点不可达 | 计划 T6 `workflow_command()`；`run_snakemake.sh` |
| F-02 | P0 | 匹配容差 16 kb 小于统一边界半宽（最高 20 kb），定位与联合指标几何标准不一致 | 设计 §9；`is_boundary_point_state.py` `BoundaryIndex.query`；`tad_boundaries.py` |
| F-03 | P1 | `exp(-alpha*K)` 同时改变跨边界强度与全库总量，标签与深度系统性耦合 | 设计 §5.3、§6 |
| F-04 | P1 | IS 影响域（最大尺度 300 kb + context 300 kb）大于 200 kb 掩码，定位误差被误归因检测器 | 设计 §5–§6；`config.yaml` `is_change.context_bp` |
| F-05 | P1 | 校准 null 与阳性同源，未量化与真实棉花背景池的 p 值偏移 | 设计 §7；`compute_knn_empirical_pvalue.py` |
| F-06 | P1 | 从未测量植入边界能否被冻结 TAD caller 看见，四类可测性无诊断覆盖 | 设计 §6；`tad_from_mcool.py`；`config.yaml` `variance_thresholds` |
| F-07 | P1 | `strength_state` 需每尺度 ≥50 条 conserved 参考边界，6.4 Mb 载体必然不满足 | `is_boundary_strength.py` `_standardize_strength_long()`；`min_reference_boundaries: 50` |
| F-08 | P1 | `locus_heatmap.enabled: true` 在快照内要求已完成环境哈希，否则规则失败 | 冻结 `config.yaml`；`locus_heatmap_workflow.py` `prebuilt_heatmap_environment()` |
| F-09 | P1 | 必须用实际 mcool 的染色体集合生成 `chroms.yaml`；冻结版 26 条会立即 `exit 1` | `config/chroms.yaml`；`rules/extract_chrom.smk` |
| F-10 | P1 | 动态 P10 QC 无条件剔除约 10% 窗口，`eval_bp` 必须定义为双样本 PASS 交集 | `config.yaml` `dynamic_raw_sum_cpm_pct`；`compute_gap_qc.py` |
| F-11 | P1（条件性） | 「1 Mb 负起点」未经源码复核，计划把它写成测试而非实测 | 设计 §3；计划 T6 |
| F-12 | P2 | `mark_shifts` 把 jitter 容差内成对 lost/gained 重标为 `shifted_in_B`，可能吞掉类别错误 | `is_boundary_point_state.py` `mark_shifts()` |
| F-13 | P2 | 绘图脚本硬编码样本名 `H1398`/`L134`，快照图注必错 | `plot_is_change_loci.py` `main()` |
| F-14 | P2 | `--cores 16` 低于规则 `threads:`（20/80），Meltron 仍按 20 核自调度 | 计划 T6；`config.yaml` |
| F-15 | P2 | w125 校准池名义约 1.6 万行，余量仅约 1.6 倍 | 设计 §7 |
| F-16 | P2 | `raw_balanced_overlap_only` 只被校验为 `True`，与统一边界实际语义不符 | `is_boundary_config.py`；`is_boundary_unification.py` |

## 4. P0 详述

### F-01 计划命令缺 conda，冻结 DAG 无法跑到终点

**确认级别：确认（静态）。**

证据：计划 Task 6 的 `workflow_command()` 为

```python
command = ["snakemake", "--snakefile", "Snakefile", "--cores", "16",
           "--rerun-incomplete"]
```

生产入口 `run_snakemake.sh` 为

```
snakemake --executor cluster-generic --use-conda \
  --conda-prefix "${CONDA_PREFIX_DIR}" -j 1000 ...
```

并在提交前执行 `bash scripts/conda_envs.sh verify`。Snakemake 缺少 `--use-conda` 时完全忽略规则的 `conda:` 指令，规则回落到调用者当前解释器。

失败场景：在基准环境（Python 3.11 + NumPy/SciPy/cooler）直接运行该命令，`compute_IS_chrom` 调用 `perl matrix2insulation.pl`、`meltron_per_comparison` 调用 R 脚本，二者都不存在，任务在 `compute_IS` 或 `meltron` 失败。更隐蔽的是纯 Python 规则仍能运行，产生「部分产物正常」的假象，把「IS 缺失导致候选区为空」误读为「检测器没检出」。

修复：`workflow_command()` 复刻生产语义，加入 `--use-conda --conda-prefix <snapshot>/.snakemake/conda`；快照内先执行 `scripts/conda_envs.sh verify`，运行期设 `CONDA_OFFLINE=true`。若保留本机执行器，`--cores` 必须与最大 `threads:` 对齐（F-14）。

影响任务：T6、T9。

验收：`dry-run` 输出中每条规则显示 conda 环境解析路径；14 例跑完后 `audit_run` 证明每样本每染色体 `cworld_insulation/{sample}__{chrom}.is_manifest.tsv` 为 10 行、`IS/{sample}/{sample}_IS.tsv` 非空、`final_endpoint_verified=true`。只检查 Snakemake 退出码不算通过。

### F-02 匹配容差与边界区间宽度不一致，联合指标自相矛盾

**确认级别：确认（静态）。**

证据：设计 §9 规定主匹配容差 16000 bp，预测用 summit，真值用锚点。但 `point_state` 判定是点是否落在 `[start, end)` 内（`BoundaryIndex.query`），而统一边界是每端点 ±1 个当前分辨率、再按 raw/balanced 与三分辨率重叠合并（`boundaries_from_tads()`、`unify_boundaries()`）。以真实边界为中心的统一边界，半宽至少 4 kb、最高 20 kb，合并后可能更宽。

失败场景：检测器在距锚点 18 kb 处给出 summit。按 §9 超出 16 kb 容差计 FP；但它仍可能落在该锚点的统一边界区间内，`point_state` 给出 `gained_in_B` 等类别。反过来，距锚点 10 kb 的 summit 若落在窄边界外，位置匹配成立而类别必然失败。联合 P/R 的下降无法区分位置误差与区间宽度，而设计把它列为主成绩之一。

修复：二选一并预注册：(a) 分类评估只在位置匹配子集上做，另报以边界半宽为容差的第二套匹配；或 (b) 容差定义为 `max(16000, 预测所在统一边界半宽)`，逐例记录。无论哪种，必须输出「位置匹配 × point_state 类别」的 2×2 交叉表。

影响任务：T8、T9、T11。

验收：构造案例（一条真值、一个距锚点 18 kb 且落在 20 kb 边界区间内的预测）给出确定且预注册的判定，`matches.tsv` 记录所用容差与边界半宽。

## 5. P1 详述

### F-03 `exp(-alpha*K)` 使强度与深度系统性耦合

**确认级别：确认（由定义推出，量化待测）。**

证据：设计 §6 定义 `mu(alpha) = U * exp(-alpha*K)`，`K` 在跨边界像素为 1。该变换压低跨边界期望计数，同一期望的总接触数随 alpha 单调下降。设计 §5.3 规定主阳性 `s_A = s_B = 1` 且「不分别把 A/B 重新归一到相同总量」。因此 `gained_in_B` 的 B 臂总量必低于 A 臂。

失败场景：若掩码跨边界像素占全矩阵 5%–8%，alpha=1.2 时全库总量降约 4%–6%。后果：`window_compare` 的 `IB = |log2(cpm_a/cpm_b)|` 在事件窗口附近系统偏离 0；`compute_gap_qc` 的 `raw_sum_cpm`（ICE 上三角均值）可能把事件窗口推到动态 P10 之下而被剔除（F-10）；现有深度阴性 `s_B = 0.5/0.25` 量级远大于此，只能证明「大幅深度差不误报」，不能证明「强度变化可被识别」。

修复：保留现有主设置，另加**深度配平阳性臂**：生成 mu 后缩放 `s_A/s_B` 使两臂总期望相等再抽样，两套结果分别报告，用差值量化可分性。这不是把 A/B 归一，而是新增受控对照。

影响任务：T4、T5、T9、T11。

验收：每案例记录 `sum(mu_A)`、`sum(mu_B)` 与比值；配平臂比值 ≈1（容差 1e-6）；非配平臂比值与 `(1 - e^{-alpha}) × K 面积占比` 的预测一致。

### F-04 IS 影响域大于掩码宽度

**确认级别：确认（参数层面）；实际影响半径待测。**

证据：`config.yaml` 的 `is_change.context_bp: 300000`，`meltron.cworld_is.is_distances_bp` 最大 300000。`tad_from_mcool.py` 与 `compute_IS_chrom` 按全染色体运行，不做窗口裁剪。CWorld IS 在距离 D 的统计量由以该位点为中心、随 D 增长的方形窗口决定。

失败场景：掩码仅覆盖锚点 ±200 kb，但最大 IS 尺度 300 kb，锚点外 200–300 kb 的 IS 仍因窗口包含被修改像素而偏移，而那里没有植入任何状态。检测器若把 locus 放在锚点外 200 kb 附近，按 16 kb 容差是 FN；这部分偏移在独立 QC（q 只在 80/120/160 kb 的跨/同侧对比上评估）里完全看不见，因为 QC 与 IS 统计量不同源。

修复：development 阶段在 alpha=1.8 下扫描锚点 ±400 kb 的 `ΔIS` 衰减，报告 90% 影响半径；若显著大于 200 kb，扩掩码或按「到锚点距离」分层报告定位误差。

影响任务：T4、T8、T9。

验收：每来源至少一个背景的 `ΔIS` 衰减表，含 50/90/95 百分位影响半径；主指标同时给「≤16 kb」「≤影响半径」「全部距离」三档定位召回。

### F-05 校准 null 与生成器同源

**确认级别：确认（设计选择）；偏移幅度待测。**

证据：设计 §7 用 64 个 calibration 背景 × 4 对独立同结构抽样构造五尺度背景，与阳性来自同一生成器、同一 U 估计、同一 1/d 距离模型、同一 Poisson 抽样。设计已声明「允许使用来源匹配的模拟 null 校准池」，并保留原棉花背景池作诊断比较，但未规定该比较必须报告什么量。

失败场景：模拟零分布比真实 Hi-C 窄（无过度离散、无批次效应、无逐 bin 覆盖度漂移），于是 KNN 经验 p 阈值在模拟背景上「刚好合适」，换到真实样本时同一 0.05 阈值给出完全不同的 FP 率。本基准的 p 值语义因此只对模拟噪声模型成立。

修复：把「模拟 null vs 原棉花背景池」升级为强制交付项：每尺度报告两套背景的 EC/IB/SP 分位数，以及同一批阳性窗口在两套背景下的 p 值分布与偏移。

影响任务：T7、T11。

验收：`calibration/` 下每尺度一份 `null_vs_production.tsv`，缺失视为未完成；报告结论写明「本基准的 p 值阈值对该模拟噪声模型有效」。

### F-06 从未测量「植入边界是否可被冻结 TAD caller 看见」

**确认级别：确认（缺少覆盖）；可实现率待测。**

证据：生成侧 QC（设计 §6）用 `q_r`（跨/同侧接触比）标记边界是否存在；检测侧四类判定完全依赖 `point_state`，后者依赖 `unified_boundaries`，即 3DNetMod 在 4/8/20 kb 的信号。两条链路之间没有任何桥接测量。`config.yaml` 在 4 kb 把 `variance_thresholds` 覆盖为 `[20,20,30,20,20]`，严于默认 `[45,45,60,45,45]`。

失败场景：若 alpha=1.2 的植入不足以让 3DNetMod 报出 TAD 端点，「gained_in_B」在 A 臂无边界、B 臂也未必有边界，`point_state` 给出 `not_at_boundary`。此时低召回不是「检测器不行」，而是「信号没被主流程的锚定层承接」，两者对科学结论的含义完全不同，现有输出无法区分。

修复：development 阶段增加**非门禁诊断**：按 alpha 与分辨率统计锚点 ±1 bin 内 3DNetMod 是否报出边界（raw/balanced 分开）。它不进真值、不改标签、不用于筛样本，只用于解释四类召回上限，并按 alpha 分层展示。

影响任务：T6、T9、T11。

验收：`case_status.tsv` 增加 `tad_realized_a`、`tad_realized_b`（0/1/NA），审计确认这两列不参与任何标签或筛选。

### F-07 `strength_state` 在小载体上不可用，必须锁死不用

**确认级别：确认（阈值与规模推算）。**

证据：`is_boundary_strength.py` 的 `_standardize_strength_long()` 用每个尺度上 `position_state == "conserved"` 且 `coordinate_role == "shared"` 的 `delta_strength` 作参考集，`count < min_reference_boundaries` 时直接 `continue`，`robust_z` 保持 NaN；配置为 50。6.4 Mb 载体按 200–500 kb/TAD 估计只有约 13–32 个 TAD，跨三分辨率与 raw/balanced 去重后 conserved 边界通常远少于 50。

失败场景：若后续实现或「改进」把 `strength_state == "strengthened_in_B"` 当作分类依据，在这些载体上它会几乎恒为 `discordant_or_unevaluable`，四类中的增强/减弱全部落空且无任何报错。设计 §3 锁定 `point_state` 是正确的，但计划没有把「禁止用 `strength_state` 作标签」写成显式约束，也没有在 `audit_run` 中检查。

修复：`benchmark.yaml` 与 `contracts.py` 写死标签来源为 `point_state`；`audit_run` 断言评分器只读该列；报告把 `strength_state` 与 `evidence_tier` 标注为「本基准下预期多为 not_applicable/low，仅作诊断」。

影响任务：T1、T8、T11。

验收：评分器单元测试——构造 `strength_state` 全为 `strengthened_in_B`、`point_state` 全为 `not_at_boundary` 的假表，评分结果必须与 `point_state` 一致。

### F-08 绘图开关是快照内的硬依赖

**确认级别：确认（静态）。**

证据：冻结 `config.yaml` 的 `locus_heatmap.enabled: true`；`Snakefile` 在启用时 `include: "rules/locus_heatmap.smk"` 并把 `locus_heatmap/prune_report.tsv` 列入 `rule all`。`locus_heatmap_workflow.py` 的 `prebuilt_heatmap_environment()` 要求 `CONDA_PREFIX` 下存在与 `env/SNAP-HiC-Diff.yaml` 内容哈希匹配且带 `.env_setup_done` 的已完成环境，否则抛 `FileNotFoundError`。

失败场景：快照内 conda-prefix 为新建空目录时，即使加了 `--use-conda`，该函数在环境校验阶段找不到已完成哈希目录，`locus_heatmap` 规则失败，`rule all` 无法完成。这不是科学问题，但会让 Task 9 的「完整流程跑通」卡在绘图上，且容易被误读为流程不可用。

修复：把 `locus_heatmap.enabled` 明确列入快照允许差异并默认 `false`；或先在登录节点用 `scripts/conda_envs.sh` 预构建环境。注意 `MULTISCALE_ALL_OUTPUTS` 中的 `figures/manifest.tsv` 来自 `plot_is_change_loci`，与 `locus_heatmap` 无关。

影响任务：T6、T9。

验收：快照 `config.yaml` 的该字段有显式值并记入允许差异清单；`dry-run` 不出现 `locus_heatmap` 规则。

### F-09 染色体清单必须收缩到载体单条染色体

**确认级别：确认（静态）。**

证据：冻结 `config/chroms.yaml` 列出 `HC04_A01…HC04_A13`、`HC04_D01…HC04_D13` 共 26 条。`rules/extract_chrom.smk` 的 `extract_and_balance_sample` 对 `CHROMS` 逐个 `hictk dump "$URI" --range "$CHR"`，找不到即打印 `[ERROR] Chromosome $CHR not found` 并 `exit 1`；`merge_IS` 需要每条 `CHROMS` 的 manifest 齐全。

失败场景：快照沿用冻结 `chroms.yaml` 而输入 mcool 只含载体那一条染色体时，第一条缺失的 `HC04_A01` 就让每个样本的 `extract_and_balance_sample` 失败，`rule all` 全线中断。

修复：设计 §8 已要求「显式生成 chroms 文件」，计划 T6 也已列出；这里升级为硬验收——`prepare_snapshot()` 用 `hictk dump --table chroms` 的实际集合生成 `config/chroms.yaml`，不一致时抛 `CHROM_MISMATCH`。

影响任务：T6。

验收：快照 `chroms.yaml` 与 mcool 染色体集合逐项相等。

### F-10 动态 P10 QC 无条件削减分母

**确认级别：确认（静态）。**

证据：`config.yaml` 的 `qc.dynamic_raw_sum_cpm_pct: 10`；`compute_gap_qc.py` 对每条染色体计算 `raw_sum_cpm` 与 `nz_frac` 的 P10，低于阈值标 `FAIL_RAW_SUM`/`FAIL_NZ_FRAC`；`compute_window_pair_covariates.py` 只保留 `status == "PASS"` 的窗口做合并。

失败场景：每条染色体恒有约 10% 窗口被剔除，与是否发生事件无关。若 `eval_bp` 用整段评分域长度，FP/Mb 被低估；若用 PASS 窗口长度，必须与检测器实际评估的窗口一致。更麻烦的是 `raw_sum_cpm` 是 ICE 上三角均值，真实跨边界接触下降可能把窗口推到 P10 之下，使「被剔除」与「强度」相关。

修复：`eval_bp` 定义为「双样本均 PASS 的窗口覆盖长度」；逐案例记录被剔除窗口是否与真值锚点重叠，重叠时标 `qc_excluded` 并进入失败分母，而不是静默消失。

影响任务：T8、T9、T11。

验收：`case_status.tsv` 的 `eval_bp` 可由窗口表复算，误差为 0；至少一个开发案例的人工检查证明锚点重叠状态被正确记录。

### F-11 「1 Mb 负起点」是未复核论断

**确认级别：条件性风险。**

证据：`sliding_window.py` 的分窗用 `range(0, chrom_length, step_size)`，不会负起点；设计 §3 所指的负起点只能来自 3DNetMod 内部 region 切分，属外部代码目录。`tad_from_mcool.py` 只把 `region_size`/`overlap` 写入 settings。

失败场景：这不是错误，而是证据等级问题。计划把 6.4 Mb 载体建立在一条未复核的实现细节上；若真实限制不是负起点（例如过短染色体被直接跳过），工程通路的失败模式会与预期不同，排查方向跑偏。

修复：保留 6.4 Mb 决定（对 4000 bp 网格的 1600 bin 与六路 TAD 都自洽），但把 Task 6 的「预先核验无负坐标」从写测试改为实测：1 Mb 与 6.4 Mb 两个载体各跑一次 20 kb TAD，记录退出码与产物行数，写入资源报告。

影响任务：T3、T6。

验收：资源报告含两个载体尺寸在 20 kb TAD 下的实际结果。

## 6. P2 简项

- **F-12 `mark_shifts` 吞并类别错误。** `attach_point_state()` 在 `shift_tolerance_bp` 内把成对 lost/gained 重标为 `shifted_in_B`；该容差来自 `matching_qc` 的经验 q95，样本不足时回退 `jitter_fallback_bp = 20000`。主评估没有真实边界移动，任何在 20 kb 内同时出现的 lost 与 gained 都会被归入「非四类」，既不记对也不显式记为类别错误。修复：混淆表单列，报告 `point_shift_partner` 非空行数与位置。验收：至少一个构造案例证明该重标可见。
- **F-13 图注硬编码。** `plot_is_change_loci.py` 的 `main()` 中 `sample_a, sample_b = "H1398", "L134"`。快照用任意样本名时图例与标题仍写 H1398/L134。修复：从 `comparison` 或 `window_compare_pairs.yaml` 解析。验收：`A_vs_B` 快照的图注出现 `A`/`B`。
- **F-14 核数与线程不匹配。** 计划 `--cores 16`，而 `tad.threads: 20`、`parallel.threads_per_job: 80`、`meltron.cores: 20`；`run_meltron.py --cores 20` 仍按 20 自调度。修复：`--cores` 与最大 `threads:` 对齐或按 Task 9 测量设定，并在资源报告记录实际分配。
- **F-15 w125 校准池余量过小。** 64 背景 × 4 对 = 256 个 comparison；6.4 Mb 在 w125（step 100 kb）下约 64 个窗口，名义 16384 行，`dropna` 后仍须 ≥ 10000，余量约 1.6 倍。修复：w125 背景数提高到 80，或把「不足则 +16」写成硬失败。
- **F-16 `raw_balanced_overlap_only` 名实不符。** `is_boundary_config.py` 只校验其为 `True`；`unify_boundaries()` 实际按区间重叠与 balanced 优先规则配对，并不限制「仅 raw/balanced 重叠」。修复：改名为契约标记，或在文档中说明它只声明「不使用其他信号」。

## 7. 已确认且应保留的保护

1. 真值先于检测写出并锁 SHA256（设计 §6 末），生成尝试表保留全部失败（§6、§11）。
2. 四类只用 `point_state`，`boundary_in_both`、`not_at_boundary`、`shifted_in_B`、缺失类型全部保留（§8）。
3. 不降 `knn_k`、不复制背景行、不复用测试案例（§7），与 `validate_knn_background.py` 的硬约束一致。
4. 阳性掩码外期望严格相同，并在抽样前验证（§6 末），保证非局部差异有可比基线。
5. 按 `split_group_id` 做 2000 次 bootstrap，同组衍生案例一起抽（§9）。
6. 阴性用 FP/Mb 而非「无调用 F1=1」，零分母记 NA（§9）。
7. 不承诺 ROC/AP，因为最终表无统一置信分且自由位点 TN 无自然定义（§9）。
8. 序列挑战与主真值分文件，annotation 范围不足时只报目标位点（§10）。
9. 显式生成独立 `config/`、`data/manifest.tsv`、`data/window_compare_pairs.yaml`，不依赖外部 `--configfile`（§8），与 `get_sample_mcool()` 读 `data/manifest_mcool.tsv` 的真实行为一致。
10. 检测器不可修改，必要修复另建分支并重新声明比较对象（计划「停止与恢复规则」）。

## 8. 需要测量而非争论的问题

- **Q1** alpha ∈ {0.6, 1.2, 1.8} 在 4 kb 计数下是否足以让 3DNetMod 改变 TAD 端点，以及发生在哪个分辨率（F-06）。
- **Q2** `ΔIS` 的实际影响半径，决定掩码宽度是否要扩到 ≥300 kb（F-04）。
- **Q3** 模拟 null 与原棉花背景池的经验 p 值偏移（F-05）。
- **Q4** 动态 P10 与真值锚点的重叠率（F-10）。
- **Q5** w125 校准池在 `dropna` 后的真实可用行数（F-15）。
- **Q6** 深度配平臂与原臂的类别可分性差异（F-03）。
- **Q7** 1 Mb 与 6.4 Mb 在 20 kb TAD 下的真实行为（F-11）。

这些问题不得用测试集结果反推，答案写入 development 报告后再冻结正式清单。

## 9. 结论

设计与计划在**结构与工程约束**上扎实：终点真实存在，真值独立性有明确设计，失败分母、分组 CI、校准池规模与 KNN 硬约束都能与冻结源码对上，且已有大量正确的保护性决定。主要问题集中在三处：

1. **执行层**（F-01、F-08、F-09、F-14）：计划的运行命令与冻结 DAG 的真实运行条件不一致，按字面执行到不了终点，属于可立即修好的实现问题。
2. **度量一致性**（F-02、F-10、F-12）：定位容差、边界区间宽度与分母定义没有对齐，联合指标会随几何约定漂移。
3. **因果可解释性**（F-03、F-04、F-06）：强度、深度、影响域与锚定层可实现率四者纠缠，当前设计没有把它们分开测量，低召回可能被归因给检测器，而实际原因在生成端或锚定端。

**实施前的最小修订清单：**

1. `workflow_command()` 补 `--use-conda --conda-prefix`，并在快照内先跑 `scripts/conda_envs.sh verify`（F-01）。
2. 预注册「分类只在位置匹配子集评估」或「容差取边界半宽」，并强制输出位置 × 类别 2×2 表（F-02）。
3. 增加深度配平阳性臂并双报（F-03）。
4. development 阶段测量 `ΔIS` 影响半径，据此定掩码宽度或分层报告定位误差（F-04）。
5. 把 `point_state` 锁为唯一标签来源，评分器加断言（F-07）。
6. 快照显式 `locus_heatmap.enabled: false` 或预构建环境，并写入允许差异清单（F-08）。
7. 用实际 mcool 染色体集合生成 `chroms.yaml`，不一致即失败（F-09）。
8. `eval_bp` 定义为双样本 PASS 交集，并记录锚点是否被 QC 剔除（F-10）。

F-05、F-06 的测量必须在正式 768 例之前完成，否则报告无法解释召回上限。其余 P1/P2 项按任务归属处理，不阻塞实施开工，但需在正式运行前闭合。

**本评审未运行任何代码、模型或科学流程；所有「确认」仅指静态源码与文档层面的一致，不代表运行兼容性、性能或检测表现已被验证。AkitaV2 官方事实待实施阶段按设计 §4 的单位/几何闸门实测。**

---
（正文结束。文件未落盘，仅以本消息交付；如需要落盘，请由有写权限的一方保存至 `docs/superpowers/reviews/2026-11-03-akita-v2-fable-review.md`。）

