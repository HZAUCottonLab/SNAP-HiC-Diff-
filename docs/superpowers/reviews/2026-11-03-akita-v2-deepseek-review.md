# AkitaV2 四类边界基准 —— 独立审查（DeepSeek V4 Pro 视角）

审查对象：`docs/superpowers/specs/2026-11-03-akita-v2-boundary-benchmark-design.md`（下称 **D§n**）与 `docs/superpowers/plans/2026-11-03-akita-v2-boundary-benchmark.md`（下称 **P-Tn**）。
冻结被评源码：`git show 8124cdf4080163d23c0ab5a1557b0dc813516453:<path>`（主分支），Meltron gitlink `ad3461e8c1c7c9baeb0df48bf33121aabfbf7e0c`，工作区 HEAD `8bda1126…`。审查者只读冻结提交，未把 dirty 工作文件当目标；未读另一审查者结论（`docs/superpowers/reviews/` 尚为空）。本审查只评设计与计划，不实施、不提交、不改设计。

---

## 1. 背景准确复述

目标是把**已冻结的 SNAP-HiC-Diff** 当作一个“定位 + 分类器”来测试：在棉花真实计数背景与人类 AkitaV2 预测背景上，向期望矩阵植入**受控的跨边界接触抑制**（`mu = U·exp(-alpha·K)`），在四个类（新增 `gained_in_B`、消失 `lost_in_B`、增强 `strengthened_in_B`、减弱 `weakened_in_B`）之间制造 A/B 差异，再让完整冻结 DAG 跑出最终 `point_state` 注释，与**独立生成的真值**（锚点 + 类型）做一对一匹配打分。Akita 只是生成/验证工具，不进入检测器；棉花与人类结果分开；序列编辑是单列补充挑战。检测性能低是合法结果。

冻结 DAG 的最终打分端点是 `results/multiscale/r4000/<comparison>/is_change/<comparison>_is_change_loci.boundary_annotated.tsv`，其四类主标签来自 `scripts/is_boundary_point_state.py::classify_point`：`point_at_boundary`（TAD 边界在锚点是否存在）×`insulation_direction`（IS 方向的 valley/peak）联合决定。我已沿 `Snakefile → extract_chrom → expected → oe → gap → sliding_window → window_compare → knn_empirical_pvalue → meltron → build_is_change_candidates → call_is_change_loci → tad(×6) → unify_tad_boundaries → call_tad_boundary_events → annotate_is_change_boundaries` 逐条追踪，确认**端点路径在冻结源码中真实存在且可表达**，但附有若干下面列出的前提条件与偏倚风险。

---

## 2. 发现优先级总表

| ID | 严重级 | 位置 | 核心问题 |
|---|---|---|---|
| F1 | **P1** | D§5.3 / P-T6、T9 | 冻结流程存在**两套独立平衡**：TAD balanced 读生成器写入 mcool 的 `bins/weight`，而窗口/IS/expected 路径用 `hictk balance ice` 在流程内重新平衡。设计未声明并核对二者一致性，可能让 `point_state` 的两条证据（TAD 存在 + IS 方向）在“可平衡 bin 集/强度”上不一致。 |
| F2 | **P1** | D§6、D§9 / P-T8 | 四类的证据路径不对称：gained/lost 只需“边界存在”，strengthened/weakened 还需“IS 方向正确”。弱侧 alpha=0.6 是否被 3DNetMod 视作“有边界”未经校准；若检不出，strengthened/weakened 会坍缩成 gained/lost，且 macro-F1 混入了两种不同检测难度。 |
| F3 | **P1(条件)** | D§6 / P-T4 | 固定测试用的**余弦核**会削弱有效 alpha：q_r ≈ alpha·⟨K⟩_cross（余弦核 ⟨K⟩_cross 估计 ≈0.4），alpha=0.6 时 q_r≈0.24 视 0.25 为界。可能把固定测试集中 strengthened/weakened 的弱侧大量判为“不确定/生成失败”。需实测核，不能先验假定通过。 |
| F4 | P2 | D§3、D§8 / P-T6 | “6.4 Mb 载体避免 20 kb TAD 分窗负起点”是静态结论；必须在真实 20 kb 路径上复核（d.region_size_bins=150、overlap=100 → 20 kb 分窗覆盖不到末段 0.4 Mb）。计划已有门禁，保留。 |
| F5 | P2 | D§5.1、D§9 / P-T3、T8 | 打分用 4 kb 级 summit ±16000 bp 匹配，而 `point_state` 的“在边界上”用多分辨率边界区（20 kb 端点 ±1 分辨率，区宽可达 ~40 kb）。二者的几何定义不同，需实测 summit→锚点偏差，避免“point_state 正确但位置失配”的假阴。 |
| F6 | P2(需测量) | D§5.1 / P-T5 | 5M 归一化 + `E(d)=1/max(d/4000,1)`：长程 200–512 kb 带与 20 kb TAD 的实际计数密度未量化，可能影响 IS 长距离尺度和 TAD 方差阈值；但短程 8–32 kb 密度充足。属待测，非已证缺陷。 |
| F7 | P2 | `Snakefile::get_sample_mcool` | 若快照未写 `data/manifest_mcool.tsv`，`get_sample_mcool` 会静默回退到冻结 `data/manifest.tsv`（36 个棉花样本），把生成器样本名解析到错误 mcool。契约校验需显式断言活动 manifest = 本次生成样本。 |
| F8 | P2 | `scripts/call_is_change_loci.py::main` | IS 变更结果的 `comparison` 由文件名拼成 `A_IS__vs__B_IS`，与基准的 `A_vs_B` 单下划线不一致，靠 `annotate_is_change_boundaries.py::_canonicalize_current_locus_comparison` 的 legacy 映射兜底。sample_id 不得含下划线/`__vs__`，且该兜底应在契约测试中被锁定。 |

未发现可与执行层直接对证的 **P0**（即“DAG 无法到达端点”或“真值测错了构造”类硬伤）。端点可到达的前提条件清单见 §4。

---

## 3. 逐项发现（失败场景 / 修订 / 影响任务 / 验收）

### F1 —两套平衡路径未进入输入契约（P1）

**证据（冻结源码）**
- `rules/extract_chrom.smk`（checkpoint `extract_and_balance_sample`）：对每个染色体执行 `hictk balance ice --name weight --ignore-diags 2`，产出 `results/balanced/<sample>/<sample>__<chrom>_iced.cool`。
- `scripts/tad_from_mcool.py::iter_pixels_as_triples`：`signal == "balanced"` 时读 mcool `resolutions/<r>/bins/weight`，`value = count*w1*w2` 再按 `count.sum()/value.sum()` 回放到 raw 深度。
- `scripts/call_is_change_loci.py::read_balanced_bins`：IS 变更 call 用 `_iced.cool` 的 `weight` 列构造可用性掩码（`available=np.isfinite(weight)`）。

也就是说：**TAD balanced 边界**用“生成器写入 mcool 的权重”，**IS 方向/窗口 TW/expected** 用“hictk 在流程内重新平横的权重”。D§5.3 只写“对各层运行正式平衡并检查权重”，没有声明这条被评流程内部还会二次平衡，也没有要求二者一致。

**失败场景**：稀疏尾部（>512 kb，每像素 ~1–2 计数）存在全零行/列时，两个平衡器可能对同一 bin 给出不同的 NaN/有限判定或不同强度；于是“TAD 边界存在（by mcool 权重）”与“IS 方向（by hictk 权重）”在可评估 bin 集上不一致，把 strengthened/weakened 的方向翻转或把 gained/lost 的边界存在性判错——这是两套“balanced”定义混合造成的，而非检测器本身的能力。

**修订**：在 P-T6 `write_case_config`/快照契约中显式加入一条“双平衡一致性条款”：声明被评流程会以 `hictk ice`（ignore_diags=2）二次平衡；要求每个工程载体记录“生成器 mcool 权重可用的 bin 集 vs hictk `_iced.cool` 权重有限 bin 集”的交并差，以及评估域内两者的差异 sidecar。TAD balanced 信号是否使用 mcool 权重与 IS 可用性是否使用 hictk 权重，必须在 `model_lock.json`/`pipeline_lock.json` 中写死而非隐含。

**影响任务**：P-T5（写 mcool 权重）、P-T6（快照契约）、P-T9（audit 增加 `balance_paths_consistent=true/false`）。

**验收**：工程载体上，评估域内两套权重对同一 bin 的“有限/NaN”判定重合率≥99%，且差异 bin 全部落在 mask 或已有 sidecar 中；不满足则报 `balance_divergence`，不进入扩大阶段。

---

### F2 —四类证据路径不对称 + 弱 alpha 侧可检测性未校准（P1）

**证据（冻结源码）**
- `scripts/is_boundary_point_state.py::classify_point`：`at_a and at_b` 时按 `insulation_direction` 分 strengthened/weakened，否则 `BOTH`；`at_a` 单侧为 `LOST`，`at_b` 单侧为 `GAINED`。
- `scripts/call_is_change_loci.py`：`INSULATION_DIRECTION = {"valley": "stronger_in_B", "peak": "weaker_in_B"}`，方向来自 `refinement_direction`（共识 z 符号）。
- D§6 状态表：strengthened/weakened 的弱侧为 alpha=0.6（pilot 另有 0.6↔0.9）。

gained/lost 只依赖“锚点是否落在任意分辨率/信号的 TAD 边界内”；strengthened/weakened 额外依赖“IS 变更点带有一致的方向 valley/peak”。这是**两条不同难度的证据链**，而 D§9 的 macro-F1 与“四类联合”把四类放在同一分母。

**失败场景**：alpha=0.6 的期望边界（q_r 独立 QC 已达 0.25 之上）在 Poisson 抽样后仍可能不被 3DNetMod（20 kb、d.var 阈值）判定为边界；或 IS 变更点未产生 `refinement_direction`（`refinement_direction=np.nan` 分支）→ `classify_point` 落入 `BOTH`。于是“strengthened_in_B”真值被检测器报成 `gained_in_B` 或 `boundary_in_both`，按联合指标记作错类/漏检——这是检测器能力问题而非真值 mismatch，但度量却把它和“只需要存在性”的 gained/lost 等价加权。

**修订（不调检测器阈值，只调度量与预注册）**：
1. 在 P-T8 输出中**显式分层**：存在性类（gained/lost）与方向性类（strengthened/weakened）分别给出 P/R/F1，主表中注明两类的证据先决条件不同；不要只给一个未标注的 macro-F1。
2. 预注册一个“弱侧可检测性”量（例如开发集中 alpha=0.6 单侧被 TAD 检出的比例），并把“`boundary_in_both`/`shifted_in_B`/`not_at_boundary` 在 strengthened/weakened 真值上的落到率”列为必须报告的失败模式。

**影响任务**：P-T8（评分器）、P-T9（pilot 先验）、P-T11（报告分层）。

**验收**：`metrics_joint.tsv` 之外新增 `metrics_by_evidence_path.tsv`（presence vs directional 分列）；开发集测量 alpha=0.6 单侧 TAD 检出率并写进资源/协议记录；正式报告必须披露 `boundary_in_both` 在 strengthened/weakened 案例中的数量。

---

### F3 —余弦核 ×（alpha=0.6、呈现阈值 0.25）可能互相冲突（P1，条件）

**证据（文档）**
- D§6：固定测试用“两侧余弦权重乘积”的平滑 K；呈现判据为 `present_min: 0.25`、`absent_abs_max: 0.10`。
- D§6：`q_r = median_d(log(mean_same_d/mean_cross_d))`。

对矩形核，`mean_cross/mean_same = exp(-alpha·1)`，故 `q_r = alpha`。对余弦核，K<1 遍布跨侧区，`q_r ≈ alpha · ⟨K⟩_cross`。若余弦定义取 `cos(πx/400kb)` 型权重，每侧均值 ≈ 2/π≈0.637，两侧乘积核的跨侧平均 ⟨K⟩≈0.41；则 alpha=0.6 → q_r≈0.24，**落在 0.25 之下**；alpha=0.9 → ≈0.37；alpha=1.2 → ≈0.49。固定测试的 strengthened/weakened 用 0.6↔1.2，其弱侧（0.6）在余弦核下可能被独立 QC 判为“不确定/生成失败”。

**失败场景**：锁定测试后才发现 cosine 弱侧案例成批 `unevaluable_generation` 或“中间状态”，要么被迫事后放宽阈值（违反预注册），要么 strengthened/weakened 的弱侧样本不足 → 该两类的最小幅度估计偏置、样本量缩水。

**修订**：P-T4 在任何一个 cosine 案例进入检测前，先对**实际核**数值计算 q_r（不依赖 alpha 直觉），把 `q_r(alpha=0.6, cosine)` 的实测值写进 `benchmark.yaml` 的配置 hash；若 <0.25，必须在锁定测试前决定：阈值在盲法 development 复核下修订（生成新 hash），或弱侧 alpha 上调，二者都不允许事后临场改。

**影响任务**：P-T4（独立 QC）、P-T1/T11（配置 hash 冻结）。

**验收**：`generation_attempts.tsv` 在冻结前显示 cosine×0.6 案例的 q_r 实测值；若触发阈值冲突，修订动作发生在 test 锁定之前且有完整记录。

---

### F4 —6.4 Mb 载体 vs 20 kb TAD 负起点（P2，静态结论需实测）

`config/config.yaml` 的 `tad.d`：`region_size_bins: 150, overlap_bins: 100`；`tad_from_mcool.py` 把 region/overlap 写进 3DNetMod settings。20 kb 下 150 bins=3 Mb、overlap=2 Mb → 步进 50 bins=1 Mb；6.4 Mb=320 bins，窗口为 [0,150)、[50,200)、[100,250)、[150,300)，**末段 300–320 号 bin（0.4 Mb）无窗口覆盖**。评估域 [600 kb, 5800 kb) 与锚点域 [2800 kb, 3600 kb) 均在覆盖内，故不是执行阻断项，但 D§3“负起点”结论是静态断言。P-T6 已有“空边界可接受、崩溃/负坐标不可接受”的门禁——保留并强化为：对每个来源首个载体验证 20 kb D 路径时，同时记录“被覆盖 bin 区间”与评估域的交集，确认锚点/评分域不落在未覆盖尾段。

**验收**：P-T9 `audit_run` 输出 `chrom20kb_window_coverage<eval_region> = true`。

---

### F5 —匹配容差 vs 多分辨率边界区的几何不一致（P2）

`scripts/is_boundary_point_state.py::BoundaryIndex.query` 用半开区间 `[start,end)` 判“点是否在边界”，而边界区是“TAD 端点 ± 一个激活分辨率”（`CONTEXT.md` / `tad_boundaries.py`），20 kb 时区宽可达 ~40 kb。D§9 打分的“位置匹配”却按 4 kb summit 的 16000 bp 容差。二者对“正确”的定义不同：20 kb 边界含住锚点时 `point_state` 正确，但若 IS summit（4 kb 网格）偏差 >16 kb，仍是“位置失配”。需在开发集测量 summit→anchor 的中位/P90 偏差，确认 16000 bp 主容差是否覆盖 20 kb 边界的系统性偏移；必要时在 D§9 补充“按分辨率分层的定位误差”而不是只给总中位数。

**影响任务**：P-T8（匹配）、P-T9（pilot 定位误差）、P-T11（报告分层）。

**验收**：`matches.tsv` 附带每条的匹配 hub 分辨率；报告定位误差按 4/8/20 kb 分层。

---

### F6 —长程计数密度未量化（P2，需测量）

D§5.1 的 `E(d)=1/max(d/4000,1)` + 8–512 kb 带总计数 5M：短程（8 kb，k=2）期望≈数百计数/pixel，充足；但 512 kb（k=128）≈5/pixel，20 kb TAD 与 CWorld IS 的 212–300 kb 尺度处于低密度段。是需要实测的下限问题，不是已证缺陷。修订：P-T5 在工程载体上输出“距离带平均计数 / 空 bin 占比 / 平衡后权重 NaN 比例”的逐年衰减表；若 200 kb 以上带过稀使 CWorld IS 或 20 kb TAD 波动，按停止规则表回报（不缩小标准）。

**验收**：工程载体产出 `depth_profile.tsv` 且 20 kb TAD、10 尺度 IS 在该深度下成功产出（允许空边界）。

---

### F7 —manifest 静默回退（P2）

`Snakefile::get_sample_mcool` 在 `data/manifest_mcool.tsv` 缺失时回退到 `config["manifest"]`（冻结为 `data/manifest.tsv`，36 个棉花样本，含真实绝对路径）。若快照未写 `manifest_mcool.tsv`，生成器样本会解析到错误 mcool 而不报错。修订：P-T1 `contracts.py` 的 `inspect`/`lock_inputs` 断言活动 manifest（manifest_mcool.tsv 或 manifest.tsv）的 `sample_id` 集合 == 本次 case/family 需要的集合，且 `cool_uri` 均指向 run 快照内的生成物；不满足报 `INPUT_MISSING`/`SPLIT_LEAKAGE` 之外新增 `MANIFEST_MISMATCH`。

**验收**：契约测试覆盖“缺 manifest_mcool.tsv 时不得静默采用棉花 manifest”。

---

### F8 —comparison 命名分隔符（P2）

`call_is_change_loci.py::main` 用 `f"{Path(args.is_a).stem}__vs__{Path(args.is_b).stem}"` 命名，而基准用 `A_vs_B`。`annotate_is_change_boundaries.py::_canonicalize_current_locus_comparison` 做 legacy 映射，但 `_pair_samples` 里 `comparison.split("_vs_",1)` 要求样本名不含下划线。D§8 已写“名称不包含歧义分隔符”，P-T1 应把“sample_id / family_id 正则 `^[A-Za-z0-9][A-Za-z0-9.-]*$`（禁下划线与 `__vs__`）”写进 `contracts.py` 并测试。

**验收**：契约测试拒绝含下划线样本名；快照端到端 contract 测试锁定 legacy 映射行为。

---

## 4. 已核实的好防线（保留，勿破坏）

1. **真值与 `point_state` 构造语义对齐**：生成器 alpha↑ = 更大接触抑制 = 更深 IS 谷 = 更强边界；`classify_point` 与 `INSULATION_DIRECTION` 的“valley→stronger_in_B”方向一致，gained/lost 与 strengthened/weakened 的 alpha 表语义正确。不存在“真值测错构造”的 mismatch（F2 是检测难度问题，不是 mismatch）。
2. **质量守恒的 2048→4000 重分箱**：P-T3 的 `rebin_unique_contacts` 把上三角 unique-contact 转成“非对角各放 U/2、对角放 U”的对称阵，`W@S@W.T` 后“非对角×2、对角不乘”，全程总和守恒；`overlap_weights` 列归一 + 校验递增 bin。数学自洽，测试 `test_contact_mass_…` 可证。保留。
3. **来源匹配 null 校准池**：D§7/P-T7 只对 calibration families、同结构独立 Poisson 抽样、cotton/human 分目录、不降 K、不复制行、不复用 test；`validate_knn_background.py` 强制 12 列、有限值、步长网格、逻辑键唯一、valid≥knn_k。这是正确的经验 null，无循环（背景只用窗口指标上游 DAG）。
4. **jitter 回退 + 保守分母**：`is_boundary_matching.py::estimate_jitter` 不足 `jitter_min_pairs=100` 时回退 `jitter_fallback_bp=20000`（config 校验其 == max TAD resolution）；D§9 零分母 `ratio_or_nan`、负性集报 FP/Mb 而不是虚设 F1=1、CI 以 `split_group_id` 为单位 bootstrap。保留。
5. **停止/恢复门与资源门**：模型单位 `blocked_units`、失真即停、K=10000 不降、正式规模在资源报告通过前不提交、`--rerun-incomplete` 恢复、禁止 `clean`、最多并行两对完整比较。保留。
6. **primary/preliminary 隔离 + 未支持标签不删除**：D§8 要求 `boundary_in_both/not_at_boundary/shifted_in_B` 与缺失类型一律保留，评分只读 primary；`annotate_is_change_boundaries.py` 断言输出 schema。保留。

---

## 5. 待测量（标为“需实测”，不计已证缺陷）

- 模型单位/裁剪/HFF 通道（D§4 单位闸门，P-T2 未跑真实推理只能标 unit-tested）。
- 6.4 Mb 载体 20 kb TAD 实际窗覆盖与负坐标（F4）。
- 生成器 mcool 权重 vs hictk ICE 权重的 bin 级一致性（F1）。
- alpha=0.6 单侧被 TAD/IS 检出的真实比例（F2）；cosine×0.6 的实测 q_r（F3）。
- summit→anchor 定位误差按分辨率分布（F5）；200–512 kb 带计数密度与 CWorld IS 可用性（F6）。
- 单样本 vs 单比较的 core-hours/磁盘（P-T9 资源报告；ADR-0002 的 1769–4221 s 是全长染色体，不能外推到 6.4 Mb 载体，也不能假设一定秒级）。
- 兼容性：CWorld perl 矩阵管线与 hictk ICE 在合成稀疏矩阵上的运行性（P-T9 工程通路实测）。

---

## 6. 裁决与实施前最小修订

**裁决**：设计与计划在冻结 DAG 已可证明的范围内**结构上自洽，端点可达**；核心风险不在“测错了构造”，而在 (a) 两套平衡的未声明散度、(b) 四类证据路径不对称导致的度量偏倚、(c) 余弦核与弱 alpha 与固定阈值的潜在冲突。三者都应在进入锁定测试前，用**开发集 + 工程载体**的测量闭合，而不是靠静态阅读关闭。

**实施前最小修订（只改两份权威文档/计划，由 adjudicator 统一执行）**：
1. D§5.3 或 P-T6 新增“被评流程二次平衡（hictk ice, ignore_diags=2）声明 + 双权重一致性审计”条款（F1）。
2. D§9/P-T8 把存在性类与方向性类分层报告，预注册 `boundary_in_both` 在 strengthened/weakened 案例上的落到率（F2）。
3. P-T4 在锁测试前实测 cosine×alpha=0.6 的 q_r，冲突则盲法修订阈值并生成新 hash（F3）。
4. P-T1 `contracts.py` 增加 `MANIFEST_MISMATCH` 与样本名正则（禁下划线/`__vs__`）（F7、F8）。
5. P-T9 `audit_run` 增加 `balance_paths_consistent`、`chrom20kb_window_coverage`、按分辨率分层的定位误差（F1、F4、F5）。

以上修订均不触碰生产算法、不调检测阈值、不改 α 表格；F3 若需动阈值也仅限盲法 development 复核 + 新配置 hash 的预注册路径。

（审查者：DeepSeek V4 Pro 视角；结论、路径与最重要 3–5 项见回报消息。）