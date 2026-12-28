# AkitaV2 四类边界基准：逐项裁决与协议修订

修订日期：2026-11-04（Asia/Shanghai）；沿用2026-11-03文件名保持入口。结论：保留受控矩阵主基准与11项任务，补齐执行和可复现契约；**尚未实施、安装模型、运行推理或科研流程**。文档/数学检查不等于模型加载、工程pilot或科学性能验收。

本次统一修改[设计](../specs/2026-11-03-akita-v2-boundary-benchmark-design.md)和[实施计划](../plans/2026-11-03-akita-v2-boundary-benchmark.md)，协议改为 `boundary_v2_20261104`、schema_version=2。检测器仍为 `8124cdf4080163d23c0ab5a1557b0dc813516453`，Meltron为 `ad3461e8c1c7c9baeb0df48bf33121aabfbf7e0c`；没有修改生产源码、原审查报告或Git历史。

## 1. 输入、证据等级与不可改变的评分约定

阅读顺序为brief→AGENTS/领域与ADR→当前handoff→原spec/plan→冻结源码→可访问官方来源。独立预审和暂拟修订先于两报告总裁决。输入包括[Fable原稿](2026-11-03-akita-v2-fable-review.md)、[DeepSeek原稿](2026-11-03-akita-v2-deepseek-review.md)、[暂拟修订](../../../outputs/akita-plan-review-20261103/astra-provisional-revisions.md)及[lead静态核查](../../../outputs/akita-plan-review-20261103/lead-verification-notes.md)。Fable自身写入/网络未成功与lead随后归档是两件事；本次不改写原报告的状态说明。

原稿锁位于[baseline-lock.json](../../../outputs/akita-plan-review-20261103/baseline-lock.json)：设计SHA256 `2c32ce753ebdeb593ccb3029898e69d17b537ffe9fd2232906dca474931f3912`；计划 `af9263d0b2fb926af9ed9ac6f8f3b780babb94ae090ff9f523611adbeeade17f`。本次只编辑两文档和本裁决记录；其余大量既有工作区改动保留。

“采纳”指落实该建议；“部分采纳”指保留有依据部分并明确拒绝其外推/修法；“驳回”指核心主张不成立或会改变主估计对象；“已有保护”指原协议已处理，补契约而不重复计缺陷；“待实测”指不能静态确定，不冒充已证问题。每项唯一主状态，共24项：**采纳2、部分采纳14、驳回2、已有保护5、待实测1**。

以下保持不变：主匹配容差16000 bp，8000/32000仅敏感性；最大基数后最小距离且类别不参与匹配；联合评分包括全部truth/预测；未知/shift类型不删除；预注册E不由检测后PASS缩减；q真值不由TAD/IS反调；阳性掩码外期望相同，不分别配平总量；低性能是有效结果。

## 2. 冻结源码证据索引

以下路径均指 `git show 8124cdf:<path>`，不是当前dirty工作文件。行号/函数为本次读取版本定位。

| 证据 | 源码与直接事实 |
|---|---|
| S1 | `run_snakemake.sh`、`scripts/conda_envs.sh`：生产入口使用cluster-generic、use-conda、prefix、verify、offline及Donau状态/取消；环境YAML不是resolved版本锁。`config/dsub_submit.sh`从jobscript目录推导cwd。 |
| S2 | `scripts/is_boundary_point_state.py::classify_point/attach_point_state/mark_shifts`：summit落入区间决定两端存在性，两端都有时用IS方向；成对lost/gained还须满足valley等条件才重标shift。 |
| S3 | `rules/extract_chrom.smk:100–105`重新hictk ICE，实际命令没有ignore-diags参数；`scripts/tad_from_mcool.py:139–164`读输入weights并按保留raw/weighted总量缩放。配置字段不等于已传命令参数。 |
| S4 | `scripts/compute_gap_qc.py:272–287`对两项指标取分位数后严格小于阈值置FAIL；ties、NaN和两指标重叠使淘汰率不必恰好10%。这些是检测器选择，不是预注册E的定义。 |
| S5 | `scripts/is_boundary_strength.py:147–165`：参考数不足50、MAD非有限或零均不产生robust_z；无法仅用载体长度证明必不足。主point_state不取这项结果。 |
| S6 | `scripts/plot_is_change_loci.py:541–543`确有H1398/L134；`rules/is_change.smk:85起`图是注释下游。`prebuilt_heatmap_environment`的实际调用者是 `scripts/cluster/run_locus_heatmaps.dsub`，并非仅启用开关就在主Snakefile调用。 |
| S7 | `Snakefile:137–149,166–169`：mcool派生表存在则优先，否则回退活动config manifest；先按sample过滤再iloc[0]，新ID不存在会报错；旧同名ID/重复ID才可能静默选错。 |
| S8 | `scripts/annotate_is_change_boundaries.py:150–174`先读events唯一pair，必要时按整个`_vs_`拆分；只映射与canonical精确对应的legacy值。`call_is_change_loci.py:346`生成legacy。`compute_oe_matrix.py:23–28`按`__`解析文件名。 |
| S9 | `scripts/python3_3dnetmod/3DNetMod_preprocess.py:27–31,104–113`真实调用process4且qnorm=False；`slice_genomic_coordinates_genomewide_majregv.py:220–221,243–274,280–307`含特殊起点与extension尾窗。源码在冻结仓库内。 |
| S10 | `scripts/sliding_window.py:229–245`：w125/step25、6.4Mb有64起点，末两个不足62bins被排除，几何窗62。`validate_knn_background.py`检查有限数、键唯一及几何；不证明生物独立。 |
| S11 | `scripts/is_boundary_unification.py:176–199,215–259`：重叠边内balanced优先配对，保留未配对单信号条目；`tad_boundaries.py::boundaries_from_tads`端点扩±resolution。统一区间可更宽，但不改变独立anchor定位要求。 |
| S12 | `rules/meltron.smk`以params直传config的cores；单改Snakemake cores未必约束该子进程。`rules/compute_IS.smk`是sample/chrom任务。`detect_cool_samples.py`/`generate_mcool_manifest.py`对预建mcool走SKIP，不替输入补分辨率层。 |

## 3. Fable：16项逐条裁决

位置使用设计§号与计划T号；验收均为未来实施要求，除第6节明确写出的文档检查外，未在本次执行。

| ID | 裁决 | 依据、保留/拒绝内容 | 实际修改位置与验收 |
|---|---|---|---|
| F-01 | 部分采纳 | S1证实命令缺环境/集群契约；但“任何调用环境必失败”过强，可能有全依赖环境。作为实施前执行契约阻断处理，不宣称已观察到运行失败。 | §8；T6改为显式cluster/env/verify/offline及回执，T9逐产物验证IS/Meltron/TAD/primary，不能仅看退出码。 |
| F-02 | 驳回 | S2/S11中的TAD区间包含与独立anchor定位是两个合法指标，边界宽不是主容差。扩大到预测半宽或只匹配子集分类会改变/抬高主成绩；不构成P0逻辑矛盾。 | §9、T8明确保持16kb及全部联合分母；增加18kb仍FP+FN、10kb错类定位TP但联合非TP的确定答案，原8/32kb敏感性保留。 |
| F-03 | 部分采纳 | 局部抑制降低总量属定义事实；5–8%等占比未经实际U量化。配平s_A/s_B仍是全局缩放，会破坏掩码外期望相同，不接受新增配平臂。 | §5.3；T4/T5记录unique总量、精确加权损失及比值，不用无权面积估计；原深度阴性和单轴阳性稳健性保留。 |
| F-04 | 部分采纳 | 大尺度IS/归一化可产生远端响应，但context是取上下文参数，不能直接相加证明影响半径；远端调用仍是定位误差。拒绝据ΔIS扩truth核宽或替换主容差/评分域。 | §6/12；T9以现有产物画ΔIS距anchor变化与阶段损失，仅解释、不门禁；T8主16kb不变。 |
| F-05 | 部分采纳 | 同生成模型null只支持该模拟噪声模型下的证据，不等于跨split泄漏。原池比较可诊断，但强制全阳性重复及缺失即不完成会扩规模。 | §7；T7在原池可访问时，对预注册development子集报协变量分位数/p值差，缺失列明；不换主池、不作主完成门禁。 |
| F-06 | 采纳 | S2支持拆开TAD存在与IS方向诊断；按建议严格非门禁。弱侧漏检本身仍是端到端检测失败，不能据此否定合格独立truth。 | §6/12；T1状态列、T8/T9记录两条件anchor/summit各分辨率raw/balanced支持及方向，验证这些列不进入标签/筛选。 |
| F-07 | 已有保护 | 原§3/8及T8已指定point_state。S5不支持“6.4Mb必然不足50”，但锁列和冲突测试有用。 | §3；T1配置prediction_label_column，T8/T11加入strength_state与point_state冲突仍只读后者；旧参考数仅诊断。 |
| F-08 | 部分采纳 | S6不支持把独立绘图环境检查当主DAG解析的必然硬依赖；默认禁用locus heatmap与显式目标能避免无关绘图成本。 | §8；T6设locus_heatmap.enabled=false、不请求all/图目标；绘图不是主完成条件，T11使用独立report。 |
| F-09 | 已有保护 | 原§8/T6已有生成chroms；S12证实错误染色体会失败，预建mcool还须自身三层齐全。 | §8；T1错误码CHROM_MISMATCH、T6核对实际mcool集合相等；转换清单不冒充层级验收。 |
| F-10 | 驳回 | S4不保证恰淘汰10%；用检测后双PASS重算eval_bp会将检测选择写入主分母，尤其排掉难事件。不能用这种缩域修复失败输出的暴露问题。 | §5.4/9；T3固定E，T8失败阴性只用完成例的预注册E作FP/Mb，另报覆盖率；T9追踪内部QC/anchor损失，不改E。 |
| F-11 | 部分采纳 | S9源码可访问，静态负起点可核算；不接受“不可核验”，也无需另跑1Mb科学对照。6.4Mb运行兼容性仍未知。 | §3/12；T6静态枚举size50/320和6.4Mb实际20kb通路，记录所有分辨率足迹及锚点；不强制20kb单路覆盖整个E。 |
| F-12 | 已有保护 | 原§8/9已保留shift及非四类并计全部预测，错类不会被静默免罚。S2的重标还依赖valley等条件，并非所有近邻lost/gained均变shift。 | §8/12；T8增加point_shift_partner与混淆/匹配交叉表，T11检验unsupported不消失；不重写shift算法。 |
| F-13 | 部分采纳 | S6硬编码属实，但该图是最终注释下游，不阻断明确primary目标。不能在冻结脚本中改解析来掩盖版本变化。 | §3/8；T6绕过旧图目标，T11由benchmark report使用samples画图并核对标签，生产源码不改。 |
| F-14 | 采纳 | S12证实Meltron直接使用params cores；只改--cores不是可靠资源控制。 | §8/11；T6显式cluster和每项实际资源锁，T9以分配CPU/进程/RSS核算两个活跃比较的总量。 |
| F-15 | 已有保护 | 原§7/T7已有不足则+16、不得降K；S10修正名义16384为15872。有限记录数仍须测，无理由预先固定升到80。 | §7/11；T7明确62窗、可用行审计及+16，T9预算含校准/扩批；不将记录数当独立组数。 |
| F-16 | 部分采纳 | S11的true约束不是“只留双信号交集”，但也不是“只声明不用其他信号”；实际含义是跨信号匹配只建重叠边、单信号条目保留。 | §3据真实算法说明，冻结字段/名称和值不改。报告保留raw_only/balanced_only支持，不按误读过滤。 |

## 4. DeepSeek：8项逐条裁决

表中DS-F1..DS-F8对应原报告F1..F8。

| ID | 裁决 | 依据、保留/拒绝内容 | 实际修改位置与验收 |
|---|---|---|---|
| DS-F1 | 部分采纳 | S3双平衡属实；报告误引显式ignore-diags=2，99%一致阈值也无验证依据。冻结内部差异是待测流程行为，不能自动归咎外部混杂或据此删例。 | §5.3；T5/T9锁两套参数、finite集合/weights差异及归一化影响；不强制相同、不设99%门禁。 |
| DS-F2 | 部分采纳 | S2证据链不同，但类别难度不同不使macro-F1无效。弱侧TAD支持可解释，不能据其召回率反调alpha真值。 | §6/9；T8/T9/T11保留每类、macro及存在/方向诊断，unsupported错分全保留；不替换主指标。 |
| DS-F3 | 部分采纳 | 原核/q定义不精确需修；全200kb方形mean(K)≈.41不等于距离匹配q_r，.6→.24不能证明冲突。有限和反例见§5；不据此升alpha/降阈值。 | §6；T1/T4明确raised-cosine、距离带/同侧集/数值手算，保留实际development生成QC、失败尝试及锁定后不修改。 |
| DS-F4 | 部分采纳 | 保留6.4Mb运行闸门；S9显式extension tail推翻“末0.4Mb未覆盖”，不能要求整个E落在单条20kb覆盖中。静态坐标不等于实际有效产物。 | §3/12；T6按实际process4核算，T9报告每分辨率足迹/锚点而不缩E；无需增加1Mb运行。 |
| DS-F5 | 已有保护 | 原§9已有定位误差及8/16/32kb敏感性。S11宽区间与独立16kb定位不矛盾，不能按development偏移重新调主容差；统一边界可能多尺度，没有唯一“hub分辨率”。 | §9；T8确定答案、T9保留支持分辨率集合/区间宽作诊断，不捏造唯一分辨率、不依宽放宽匹配。 |
| DS-F6 | 待实测 | 曝光对应的真实长程密度、平衡稳定和TAD方差不可从1/d和粗略每pixel计数断言；20kb聚合还改变计数尺度。无已证缺陷。 | §5.3；T5距离带均值/零比例/NaN/零行，T9真实通路成本与产物。低检出不是调参或删例理由。 |
| DS-F7 | 部分采纳 | S7支持旧派生表/同名碰撞风险，不支持“缺派生表就静默映射新ID至旧棉花”。正确配置manifest回退合法。 | §8；T1/T6核对身份、重复ID、URI/hash与允许根；测试正确回退、缺ID失败、旧同名路径拒绝，不一律拒绝派生缺失。 |
| DS-F8 | 部分采纳 | S8 legacy映射确实需canonical及空events测试；普通下划线能正常保留，无依据全面禁family/sample下划线。双下划线另有文件名解析风险。 | §8；T1/T6允许普通下划线、禁止`__`/`_vs_`、固定sample_a_vs_sample_b和真实sample表；增加legacy/canonical/自比较/空events契约。 |

## 5. 争议的定量与官方来源核查

### q与余弦核

报告的quarter-cosine在全宽方形的连续均值确为(2/pi)^2≈.405285，但本q在L=[b-r,b)、R=[b,b+r)、精确d带、每侧至少10 pixels后取带中位数。对U仅随距离、alpha=.6，文档有限和结果：

| r(bp) | 合格带数 | quarter-cosine q | 本次选定raised-cosine q |
|---:|---:|---:|---:|
| 80000 | 6 | .569491815 | .540582132 |
| 120000 | 16 | .540823340 | .487668004 |
| 160000 | 26 | .503530908 | .423121386 |

准确每带增量为负log加权平均exp，而非alpha乘全域mean(K)。这反驳0.24推断适用性，不证明真实棉花/Akita载体或任意mask必通过。raised-cosine是本次明确选择；不声称原稿已唯一指定它。保留0.10/0.25判据及全部生成失败记录。

### 3DNetMod分窗

冻结参数region150、overlap100给stride50，qnorm=False。size320时copies=4、extension=19；实际1-based闭区间顺序为 `[101,151]、[51,201]、[101,251]、[151,301]`，另tail `[201,320]`。size50时copies=-2、extension=49，tail起点=-99。它既不是简单常规滑窗，也不是没有尾窗。这里只追踪预处理坐标；文件seek、有效计数、后续good-region筛选等仍影响实际足迹，不能由这些区间宣称已验证完整覆盖或科学可用性。4/8/20kb均参与最终统一边界，主E不因20kb某一分支覆盖缩小。

### 官方模型证据

本次可读取[PLOS论文](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1012824)：Methods说明1,310,720 bp输入、2048 bp分箱和natural log预处理，Results却称log2，冲突实际存在。论文还包含clip/平滑等预处理，反变换不等于恢复实验raw计数；主生成器的counts仍是显式模拟假设。

[官方v2 README](https://raw.githubusercontent.com/calico/basenji/master/manuscripts/akita/v2/README.md)确认GCS前缀、8 folds、模型i对应test i/validation i+1模8，以及human后缀0/mouse后缀1。本次未下载权重/训练数据，未核验选定实例的crop、target表HFF位置或运行数值；这些保留T2闸门。核心holdout不能外推整个6.4Mb及输入侧翼都holdout。

[akita_utils主页](https://github.com/Fudenberg-Research-Group/akita_utils)可访问，但本次raw main/master README获取返回Cache miss；因此未独立核实原稿Python3.9/TF2.15组合对选定资源及aarch64适用，已在§4降为待锁定。后续PyTorch、Semifreddo和外部比较论文不是本轮依赖，未以它们关闭任何闸门。

## 6. 本次新增协议选择与验证记录

新增而非原已知事实：schema2/协议版本；完整native贡献覆盖推导共同D、固定源bin缺口G、拒绝残余pixel孔洞；G的300kb预注册缓冲形成E；raised-cosine与精确q；校准四对latent=[0,0,.6,.6]及原数量内的阴性latent/曝光分层；固定同深度主null池的迁移解释；失败阴性的完成暴露分母；真实samples身份/环境/资源锁。全部在设计原章节与计划对应Task/config/interface中落地，不只保留建议清单。

D未解析时config中的null是明确未就绪占位，sampler必须接收整数D>=2；不能把演示D=3冒充已核实Akita几何。两来源统一规则但开发依赖并行；cotton、环境与评分器不等待整个人类支线。总比较规模保留14/104/768，挑战24另列，不新增总量配平臂或全矩阵参数笛卡尔积。

已做与未做严格区分：本次读取冻结源码、文档差异与官方网页，运行文档中数学公式的有限和核算；不执行文档里的pytest、Snakemake、模型worker、Donau命令或实现测试。原计划11个Task仍未勾选；文档中的未来“提交”步骤没有在本次执行。

### 6.1 最终静态/文档数学检查回执

命令：`python -`（标准库AST/链接/契约/有限和检查）及只读 `git diff --check -- <三个本文档路径>`。以下是完整检查日志；公式检查仅验证文档确定答案，不验证科研实现。

```text
PASS Python fenced examples AST syntax: 10 blocks; no imports/tests/examples executed
PASS local Markdown link docs/superpowers/specs/../reviews/2026-11-03-akita-v2-adjudication.md
PASS local Markdown link docs/superpowers/plans/../reviews/2026-11-03-akita-v2-adjudication.md
PASS local Markdown link docs/superpowers/plans/../specs/2026-11-03-akita-v2-boundary-benchmark-design.md
PASS local Markdown link docs/superpowers/reviews/../specs/2026-11-03-akita-v2-boundary-benchmark-design.md
PASS local Markdown link docs/superpowers/reviews/../plans/2026-11-03-akita-v2-boundary-benchmark.md
PASS local Markdown link docs/superpowers/reviews/2026-11-03-akita-v2-fable-review.md
PASS local Markdown link docs/superpowers/reviews/2026-11-03-akita-v2-deepseek-review.md
PASS local Markdown link docs/superpowers/reviews/../../../outputs/akita-plan-review-20261103/astra-provisional-revisions.md
PASS local Markdown link docs/superpowers/reviews/../../../outputs/akita-plan-review-20261103/lead-verification-notes.md
PASS local Markdown link docs/superpowers/reviews/../../../outputs/akita-plan-review-20261103/baseline-lock.json
INFO Markdown links: 10 local targets exist; 9 HTTP links syntax retained, no blanket remote availability claim
PASS Original unchecked steps retained: 70; checked steps=0
PASS No implementation task marked complete
PASS All 11 tasks retained in order
PASS Shared contract token boundary_v2_20261104
PASS Shared contract token point_state
PASS Shared contract token excluded_target_diagonals
PASS Shared contract token 300000
PASS Shared contract token 16000
PASS Shared contract token 10000
PASS Shared contract token 768
PASS Shared contract token 15872
PASS Shared contract token 9216
PASS Sampler uses explicit D, not stale fixed diagonal
PASS Runtime example includes --executor
PASS Runtime example includes cluster-generic
PASS Runtime example includes --use-conda
PASS Runtime example includes --conda-prefix
PASS Runtime example includes --cluster-generic-submit-cmd
PASS Runtime example includes --cluster-generic-status-cmd
PASS Unresolved D is explicit not-ready state
PASS All 24 review findings adjudicated exactly once
PASS Disposition counts {"采纳": 2, "部分采纳": 14, "驳回": 2, "已有保护": 5, "待实测": 1}
PASS Document finite sums quarter: [(6, 0.569491815115857), (16, 0.5408233404069637), (26, 0.5035309080441822)]
PASS Document finite sums raised: [(6, 0.540582131660029), (16, 0.487668004155727), (26, 0.42312138572703706)]
PASS Frozen process4 coordinate algebra for size320: [(101, 151), (51, 201), (101, 251), (151, 301), (201, 320)]
PASS Frozen process4 coordinate algebra for size50: [(-99, 50)]
PASS w125 geometry: 62 windows, 62*256=15872 before filtering
PASS Workload arithmetic 14/104/768 comparisons and 9216 no-reuse TAD calls
PASS Failed-negative illustrative denominator: 2/5.2 vs completed-zero 2/10.4
PASS Baseline remains intact: docs/superpowers/specs/2026-11-03-akita-v2-boundary-benchmark-design.md
PASS Baseline remains intact: docs/superpowers/plans/2026-11-03-akita-v2-boundary-benchmark.md
PASS Baseline remains intact: handoff-1CSNt6.md
PASS git diff --check -- three owned documents: clean
INFO No pytest, model loading, inference, Snakemake, dsub or implementation tests executed
```



### 6.2 最后补充条款后的复核

命令：`python -`（AST/链接/YAML/任务状态与一致性）及 `git diff --check -- <三个本文档路径>`。未执行示例。

```text
PASS final three files: Python AST, local Markdown links, balanced fences, no trailing whitespace
PASS final shared contracts: schema2, per-source parallel CLI, CI<2 groups=NA, 11 tasks/70 unchecked
PASS embedded YAML parses; scientific config agrees with prose and explicit unresolved D
PASS final git diff --check on owned paths; new adjudication separately checked for whitespace
SHA256 docs/superpowers/specs/2026-11-03-akita-v2-boundary-benchmark-design.md 6c96037074e3417ef5c6b723c619fdc3789abfb6db0a2eef16e55703a498f148
SHA256 docs/superpowers/plans/2026-11-03-akita-v2-boundary-benchmark.md df4d0364b91af81fe894d3170951322ec3a8a5d607a638fc0a5ef2e446bafab2
```

## 7. 实施时仍须验证

- 选定模型单位/crop/对角/HFF、权重完整性和aarch64实际加载，D的几何解析、真实侧翼/tiling及近远连接；不通过就保持blocked状态。
- 来源库存、同源/上下文分组及真实独立组数；真实U的矩形/平滑生成QC与mask可用率。生成不足不能用检测成功背景补齐。
- 四环境和cluster-generic实际版本、Donau cwd/申请与实际资源、动态checkpoint DAG、三层mcool及两套平衡、20kb实际TAD足迹和最终primary产物。
- 每来源每尺度>=10000有限唯一校准记录，真实内存/时间/存储和全部失败状态；不由静态15872上限保证通过。
- 匹配/失败分母/锁定顺序、组bootstrap、图件身份与全量结果审计的实现测试。所有检测性能、真实生物可迁移性、优于其他方法或机制结论仍未建立。

裁决完成只表示协议与执行计划可进入实施准备；不表示以上任何模型、工程或科学门禁已通过。
