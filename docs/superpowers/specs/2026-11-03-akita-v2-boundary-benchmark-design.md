# AkitaV2 与棉花背景的四类边界变化基准设计

日期：2026-11-03；审查修订：2026-11-04（Asia/Shanghai）。状态：尚未实施、安装模型或运行实验。用户已同意总体方案及采用 AkitaV2；本次将协议版本定为 `boundary_v2_20261104`、schema_version=2，补齐执行、mask、独立q及阴性/分母契约，不改变冻结检测器、四类范围和主匹配容差。新增协议选择不是科学验证结果。原稿见 `outputs/akita-plan-review-20261103/baseline/` 与 `baseline-lock.json`；24项逐条决定见[裁决记录](../reviews/2026-11-03-akita-v2-adjudication.md)。

## 1. 目标与已确认范围

评价 SNAP-HiC-Diff 能否定位发生变化的边界，并正确判断新增、消失、增强、减弱。AkitaV2 只用于模拟与验证，不成为检测算法中的学习模块。

| 层次 | 输入与变化来源 | 标签性质 | 结果用途 |
|---|---|---|---|
| cotton_controlled | 棉花真实计数背景估计的期望矩阵，植入预定义边界状态 | 独立生成真值 | 主定位、分类、误报指标 |
| human_akita_controlled | 人类序列经 AkitaV2 预测的背景，植入相同四类状态 | 独立生成真值 | 主指标，和棉花分别报告 |
| human_sequence_challenge | 等长 DNA 编辑后重新预测 | 模型内参考标签，不是实验真值 | 补充挑战，单列结果 |

主评估不包含边界移动、TAD 尺寸变化、loop-only 改变。它们不算阴性。TAD 拆分／合并仅作为内部边界新增／消失的模拟解释，不声称验证任意完整 TAD 拓扑。

阴性包含：相同输入自比较、同一期望独立采样、同结构不同深度。自比较是工程检查，不作为主要特异性证据。随机 DNA 编辑不能自动充当阴性。

该基准支持指定生成/采样模型下的定位、四类恢复和误报证据；不能单独证明真实棉花生物学特异性、棉花CTCF机制、临床效用或优于其他方法。真实生物验证及比较方法仍属后续独立证据，不在本轮扩充。

不承诺 F1 达到某数值；性能低也是有效结果。完成标准是生成、完整流程、评分与统计可核验，不能因结果差重新选择测试背景。

## 2. 固定版本与修改边界

- 被评估主分支提交：`8124cdf4080163d23c0ab5a1557b0dc813516453`。
- Meltron gitlink：`ad3461e8c1c7c9baeb0df48bf33121aabfbf7e0c`。
- 新实现集中在 `boundary_benchmark/`；文档位于 `docs/superpowers/specs/` 与 `docs/superpowers/plans/`。
- 不修改仓库根 `Snakefile`、`rules/`、`scripts/`、生产配置或旧 `akita_perturb/` 实验结果。
- 实际执行从固定提交导出独立运行快照；记录源码逐文件 SHA256，允许差异仅限独立快照内的输入、输出、背景路径和资源配置。
- 主评估保持检测阈值、五尺度窗口、十尺度 IS、TAD 参数、`knn_k=10000` 与分类规则不变。背景数据属于输入；主校准按来源独立、固定同深度null条件，深度改变仍使用该主池，具体见§7。
- 原始科学结果和模型权重不提交 Git；保存来源、校验和、配置、种子、清单与小型验收产物。

当前工作目录是其他开发分支且存在大量未提交修改；不能直接使用当前工作文件代表上述 master。执行阶段在独立工作树实现，不能覆盖现有修改。

## 3. 源码审计发现与相应决定

| 已核实事实 | 设计决定 |
|---|---|
| `scripts/tad_config.py` 固定 TAD 分辨率为 4000/8000/20000；边界参数也约束基准网格 | 两个主评估来源最终均使用真正的 4000 bp 计数网格 |
| 冻结3DNetMod预处理在 `region_size=150, overlap=100` 下取stride=50；1 Mb/20 kb的size=50可使tail起点=-99（1-based） | 保留6.4 Mb载体，静态枚举其分窗并实测20 kb路径。不能用常规滑窗公式替代该代码，也不假定每分辨率覆盖整个评分域 |
| 多个规则直接读取 `config/config.yaml`、相对 `scripts/`、`data/manifest_mcool.tsv` | 每次运行有独立完整快照，工作目录也是快照根；不只依赖外部 `--configfile` |
| TAD balanced 信号读取输入 mcool 各分辨率的 `bins/weight` | 输入 mcool 必须有 4000/8000/20000 三层及有效平衡权重 |
| KNN 每尺度至少要求 10000 条有限、逻辑键唯一的背景记录 | 单独建设足量校准池；不复制记录凑数，也不静默降低 K |
| 最终 `point_state` 与旧位置／强度字段是不同规则 | 四类主标签固定使用 `point_state` |
| 热图过滤了部分结果；旧IS绘图脚本硬编码H1398/L134，且是最终注释的下游 | 只请求最终primary注释；关闭locus heatmap，基准报告自行按真实样本清单作图，不修冻结绘图源码 |
| 旧 Akita 下游只到 candidate union，旧 truth 从预测差异行分位数生成 | 旧结果只能作诊断材料，不沿用为四类成绩 |

`raw_balanced_overlap_only=true` 保持不变：统一器仅在实际重叠的raw/balanced区间间配对，balanced优先，未配对的raw_only/balanced_only仍输出；不是只保留双信号交集。point_state使用这些区间的点包含关系。旧strength_state可能因每尺度conserved参考不足50或MAD为零而不可评；不是6.4 Mb必然不足，也不影响主标签来源。

这些是静态源码核验，不代表已验证运行兼容性或性能。

## 4. AkitaV2 后端契约

首轮采用原作者 TensorFlow AkitaV2、人类输出端、HFF 通道。模型参数、目标表和权重一起锁定 SHA256；HFF 通道由目标表解析，禁止猜测数组下标。

已知输入长度为 1,310,720 bp，原生 bin 为 2048 bp。实际输出裁剪、有效坐标、对角线排除和目标顺序必须读取选定模型配置并用官方示例验证。不能把输入范围全部当作有效输出范围。

官方来源：`gs://basenji_hic/3-2021/models` 和配套 `data`；首次只获取一个选定模型及必需元数据，不默认下载全部训练数据。使用独立推理环境。原稿的Python 3.9／TF 2.15组合本次未核实为选定资源的可用环境，不能直接作为验收依据；实施时锁定作者环境来源、实际依赖和aarch64加载结果。

**单位闸门：**论文 Results 写 log2，Methods 写 natural log。`model_lock.json` 必须记录 `log_base`、训练预处理来源、参数／权重校验和与官方示例比较证据。若不能确定，状态为 `blocked_units`，不进行计数转换。只有内部 round-trip 一致或相关性很高不足以证明单位。

优先采用官方测试区域作为评分核心区，并记录该核心序列相对于选定模型的 fold 状态；不能将载体其他部分或其他模型也称为完全留出。检测器的 calibration/development/test 划分和生成模型 fold 是两个字段。其他折模型仅用于补充稳定性检查，不能因为模型训练过某区域却仍宣称该预测完全留出。

作者 PyTorch 微调版及 Semifreddo 暂不进入首轮。后续采用时建立独立模型版本，不与原 TF 权重预测混算。

## 5. 连续背景、计数与真实重分箱

### 5.1 背景载体

每个 `family_id` 对应一个原基因组上连续的 6,400,000 bp 区域，局部坐标从 0 开始，另存原染色体、起止和 assembly。所有派生强度、类型、反向比较和采样重复属于同一 family。重叠区域、棉花同一坐标的不同材料、已有可靠映射的同源区域应归入同一 `split_group_id`，避免跨数据划分泄漏。没有同源映射时须标明未控制该项，不能声称已完成全基因组同源隔离。

主评分域基区固定为 `[600000,5800000)`；在抽样前按§5.4的固定缺口G及300 kb缓冲得到E，不使用检测后PASS或weights重算。锚点取4 kb bin边界，在 `[2800000,3600000)` 内且属于E，距独立审查的明显原生边界/缺口至少240 kb。一个案例最多植入一个目标边界，首版宽w=200 kb固定，强度另行分层。评分域外结果另存诊断。

先清点可用family及去重split_group数量，64个family不自动是64个独立组。模型输入侧翼也加入重叠/同源分组；来源库存不足按预定候选流报告生成不足，不从检测成功案例补数。 项目总体的30份匹配材料及双生物学重复已确认，本轮H1398/L134只是初始背景子集。

棉花背景从固定 master 的 `data/manifest.tsv` 读取可访问的 mcool，记录原文件校验信息；从原始计数估计非负潜在期望。首版估计器是在同一精确距离带沿对角方向、连续可用段内最多五点有效值均值；有限零也是有效值，保存支撑点数，不跨缺口G插值；保留原覆盖度纹理。它是半合成估计，不是无噪声实验真相。

人类背景采用 hg38 连续序列，以 262144 bp 步长生成重叠 AkitaV2 预测；按模型有效坐标及像素覆盖权重融合，不对 log 值进行计数聚合。取 `R=exp(M)` 或 `2**M`，以已经确认的单位为准。在最大 512 kb 接触距离内使用预测 R，较远接触用 `R=1` 的共同背景延展，并明确标记其为载体模型假设。tile输入取足量真实基因组侧翼以覆盖载体端部；输入原点保持同一2048 bp网格，禁止末窗随意挪到另一相位。像素按有效贡献者等权平均ratio，保存贡献数；512 kb内/外按native bin中心距离硬切换，边界跳变作为载体假设审计，不用检测结果调接缝。没有有效预测的近距离像素按§5.4处理，不用零值冒充预测。

首版人类距离衰减采用显式模拟假设 `E(d)=1/max(d/4000,1)`。基础曝光在重分箱与共同D/G处理后，统一缩放到载体上三角标称8–512 kb带内实际保留接触的期望总数5,000,000；报告D及实际最小距离。这个尺度只从未扰动U计算一次，A/B共用。棉花同样记录原生深度和该模拟曝光因子。结果描述为该采样模型下的性能，不宣称恢复了真实人类测序计数。另在测试子集使用衰减指数 1.3 检查依赖性，不与主设置混合。

### 5.2 2048 bp → 4000 bp

在非负期望计数上按实际基因组区间重叠重分箱。`W[a,i]` 是 native bin i 分配到 target bin a 的长度比例，完整覆盖列和为 1。不得把 4096 bp 重标成 4000 bp，也不得平均 log 值后称为接触计数聚合。

为正确处理对角线与无序接触，把源上三角 unique-contact 期望 U 转为对称有序矩阵 S：非对角的两格各放 U/2，对角放 U。计算 `S_new=W @ S @ W.T`，还原目标上三角时非对角乘 2，对角不乘。这样完整覆盖时 unique-contact 总质量守恒；裁剪、掩码和排除对角线造成的损失分别记录。

重分箱的质量审计先在完整期望上执行，再单独扣除共同对角带与缺口损失；不得把已排除质量算入守恒误差。保留 native 与 4 kb 期望、实际边界坐标和重分箱审计。锚点不得因转换偏移超过一个目标 bin；跨边界对比方向必须一致。若失真审计不通过，停止扩展，不调整标签使之通过。

### 5.3 抽样与 mcool

只采样上三角：`C_A ~ Poisson(s_A*mu_A)`，`C_B ~ Poisson(s_B*mu_B)`，独立随机流。主阳性 `s_A=s_B=1`。不分别把 A/B 重新归一到相同总量，不预先分别 Sinkhorn 后再称原始计数。局部抑制引起总期望下降是本干预定义的一部分；记录unique-contact总量及比例、损失 `sum(U*(1-exp(-alpha*K)))`，而非用无权面积比例近似。主版不增加总量配平阳性臂，因为全局缩放会改变掩码外期望。

技术阴性包括 `(s_A,s_B)=(1,0.5)`、`(1,0.25)`；阳性子集也覆盖相同条件。首版不加入未经估计的负二项参数。所有生成数组记录 seed 与实际均值／方差。

先按锁定D采样真正4000 bp整数上三角，再聚合8000/20000 bp；每层平衡参数、工具版本和收敛状态锁定。冻结流程的4k提取会再次hictk ICE，TAD balanced则读取输入mcool权重并按raw总量缩放。分别记录两套权重有限bin集合及差异、实际参数和归一化后非局部变化；不强制99%一致，不据差异淘汰有效案例。冻结提取shell未传ignore-diags，实际默认须从锁定hictk核验，不能把配置中的2视为已传参数。

记录各距离带期望/观测计数与零比例、零行和weights NaN比例。不补count=1；抽样后低覆盖、平衡失败及流程QC淘汰保留在预注册truth/失败分母。

### 5.4 共同mask的输入表示与预注册评分域

本次新增版本化规则：冻结流程不消费任意pixel sidecar，因此主分析采用共同对角带D、明确整行缺口G，拒绝剩余孤立未知pixel。

- `excluded_target_diagonals=D` 是不小于2的最小整数，仅由选定模型native对角排除与W几何决定：所有保留target pixels的正面积贡献须避开native排除带。在完整网格相位周期及实际端点验证；native offset=2时D=3只是可能结果，不能当作已确认。D先写入mask锁，两来源统一；未解析不生成科学counts。`j-i<D`为明确共同不建模带，其零不冒充预测值。
- G由源参考的缺口/明确不可用bin映射到有正长度交叠的4k bins，生成前冻结；有限零不产生G。涉及G的全部接触不采样，在mcool表现为零行；sidecar记录其来源，冻结流程按自身gap/QC处理。未知near pixels若在排除D/G后仍存在，返回 `unsupported_pixel_mask`，不作插值或用99%覆盖门槛掩盖未知部分。用整数区间面积审计完整覆盖。
- `E=[600000,5800000) \ union([gap_start-300000,gap_end+300000))`，gap为G的合并区间，裁剪到载体。300 kb是固定局部缓冲，不保证隔绝全局平衡/TAD影响。同family所有案例共用E，`eval_bp=sum(end-start)`；summit落在半开E内才计主预测。
- counts前固定D/G/E，检测前锁truth、E与cases哈希。抽样后零行、双样本PASS、平衡NaN和检测后TAD覆盖均不改E或truth；只作分阶段损失诊断。生成不足报告实际数量，不按检测表现放松mask。

## 6. 四类状态与独立真值

以独立检查后没有明显内部边界的 U 为起点。锚点 b 两侧宽 w=200000 bp；跨边界对称掩码 K∈[0,1]，同侧与局部范围之外为 0。

`mu(alpha) = U * exp(-alpha*K)`。

首版开发用矩形K，稳健性测试使用明确的raised-cosine核。跨侧两bin中心为x<b<y，仅当0<b-x<w、0<y-b<w时，矩形K=1；平滑 `K=g((b-x)/w)*g((y-b)/w)`，`g(t)=(1+cos(pi*t))/2`，范围外0；同侧0并镜像。两种形状分别报告，四类共享形状族。该公式是本次协议选择，不能与quarter-cosine或全宽矩形平均混算。

| 类型 | A 状态 | B 状态 |
|---|---|---|
| gained_in_B | alpha=0 | alpha=0.6/1.2/1.8 |
| lost_in_B | alpha=0.6/1.2/1.8 | alpha=0 |
| strengthened_in_B | alpha=0.6 | alpha=0.9/1.2/1.8 |
| weakened_in_B | alpha=0.9/1.2/1.8 | alpha=0.6 |

中等幅度定义为新增／消失的 1.2，以及增强／减弱的 0.6↔1.2。alpha 是模拟参数，不是通用生物学强度。反向比较重新抽样，不计作独立背景。

独立生成QC仅用采样前4k期望：Δ=4000，r=80000/120000/160000，n=r/Δ；L为[b-r,b)，R为[b,b+r)的bins。距离带是精确bin separation d，D<=d<=n-1。C_d为i∈L、j∈R、j-i=d的跨侧上三角pixels；S_d为两端都在L或都在R、i<j、j-i=d的同侧pixels，左右合并、pixel等权。排除固定D/G；A/B用共同有效集合。每带需至少十个跨侧、十个同侧，均值有限且>0，计算 `q_d=ln(mean_same_d/mean_cross_d)`；每r至少三个合格带，取距离带等权中位数q_r，否则不可评，不当作absent，不加伪计数。

共同可评半径上，至少两个r满足abs(q_r)<=0.10定义absent，至少两个r满足q_r>=0.25定义present，其余uncertain。增强/减弱两端present，所有共同可评r的差值同向且绝对差>1e-12；新增/消失分别absent/present。阈值是操作定义，不是自然界通用分界。不得导入目标IS/TAD caller定义或校准truth。

手算验收：无缺口、U仅随距离为λ_d>0，r=80kb时n=20，跨侧数d、同侧数2(20-d)，合格d=10..15；r=120/160kb分别d=10..25/35。矩形核q_r=alpha，故0→.6与.6→1.2类别不同。raised-cosine在同背景alpha=.6时q_r约.540582/.487668/.423121（文档有限和核对，非实际背景验证）。准确每带增量是 `-ln(sum(p_ij*exp(-alpha*K_ij)))`，p为U跨侧归一权重；不能用全200kb方形mean(K)≈.41替代本q_r，也不据此自动调alpha/阈值。实际背景仍可能生成失败。

技术 pilot 可以依据盲法结构审查修订这套定义，但只能使用 development 背景，不能使用检测器召回率优化。修订须产生新配置 hash；测试锁定后不得修改。每个请求保存所有尝试、QC 失败和原因；最多尝试预定目标数量的十倍背景，仍不足时报告生成不足，不挑选检测成功案例补数。

point_state按summit落入TAD区间的两端存在性及IS方向分类，与独立q不是同一个统计量。报告anchor/summit的TAD存在、各raw/balanced分辨率支持、IS方向及shift重标，仅诊断，不作为truth或筛样依据；弱侧被TAD漏检是端到端错分的一种。不同类别难度不取消等类macro-F1。

采样前必须验证：A/B 目标掩码外期望严格相同；矩阵非负对称；坐标与有效掩码相同；预期接触对比方向正确。将 truth、mask 和 case manifest 在检测前写出并锁定 SHA256。

## 7. 阴性、校准池与数据拆分

calibration、development、test 三个集合按 `split_group_id` 分开。相邻不足 1 Mb 或相互重叠的载体合为同组；同一组所有材料和编辑版本不得跨集合。人类两个来源层若使用相同区域，也保持同一划分。

校准池按 cotton/human 分开，每来源先准备64个calibration family，每背景四对独立同结构Poisson抽样，曝光均(1,1)。前两对alpha_A=alpha_B=0，后两对均0.6且独立present QC合格；不变弱边界也是null。只运行五尺度窗口指标的上游 DAG，再生成背景表；建设背景不依赖 KNN 本身，避免循环依赖。

背景模式必须精确匹配 `(resolution,window_bins,step_bins)`：`(4000,25,5)`、`(4000,50,10)`、`(4000,75,15)`、`(4000,100,20)`、`(4000,125,25)`。列为 `comparison,chrom,window_start,window_end,EC,IB,SP,MSE,SSIM,Spearman,tw_pvalue,NCC`。

每尺度通过官方背景验证器，至少 10000 条 finite unique rows。若不足，按固定 seed 从同一 calibration 候选流增加 16 个背景一批；不复用测试案例、不复制行、不改 K。重复抽样增加的是校准记录，不是独立生物背景数量。记录每family/latent状态行数和邻居组成；冻结KNN无family-weight接口，审计不伪称实际加权。不得为凑数伪造比较ID。w125在6.4 Mb上有62个几何窗口，256对最多15872行，过滤后余量未知。

基准主设置允许使用来源匹配的模拟 null 校准池，这属于输入校准，不称“所有生产输入都原封不动”。该主池用于不同深度和稳健性输入，衡量固定同深度校准下的迁移，不按结果换池。保留原棉花池的有限诊断：若源池可访问，在预定development子集报告EC/IB/SP分位数及同批窗口p值差异；不可访问列明未做，不作为主完成门禁，不扩大为全测试重复计算。模拟null是该Poisson模型下的校准，不证明真实Hi-C特异性。

主测试每family仍两种阴性。每来源按排序family序号奇偶交替令独立阴性的latent alpha为0或0.6，深度阴性取另一值；每来源/latent层内按seed均衡分配B曝光0.5/0.25，A=1。development每family两个独立阴性分别latent0/.6，两个深度阴性也分别latent0/.6，按family奇偶交换它们的B曝光.5/.25；自比较latent0。工程每来源自比较latent0、独立阴性latent.6、深度阴性latent0且曝光(1,.5)。不增加比较总数。

## 8. 完整冻结流程接入

运行快照内保存独立 `config/config.yaml`、`config/chroms.yaml`、`data/manifest.tsv` 和 `data/window_compare_pairs.yaml`。从固定源码建立快照时显式展开 Meltron 子模块，不把 gitlink 空目录当安装完成。

manifest 列固定为 `sample_id,cool_uri,assembly`（TSV）；比较配置为 `comparisons: [{name: A_vs_B, sample_a: A, sample_b: B}]`。sample_id与载体chrom别名使用路径安全字符，禁止`__`和`_vs_`，允许普通单下划线；family_id独立校验。comparison严格为`sample_a + "_vs_" + sample_b`，含自比较，以覆盖冻结legacy IS名称映射及空events回退。预构建的 mcool 带三层有效权重，转换分辨率清单设为 4000/8000/20000，删除无关的 10 kb 转换请求。输入层级准备和资源变化全部记入允许配置差异。

配置manifest先写本次样本；派生manifest不存在时冻结函数回退到活动config manifest，这是合法路径。若旧派生表存在则优先，须拒绝重复ID、同名不同URI/hash和样本集合不一致。新ID不存在会报错，不会自动随机映射到旧棉花。实际三层mcool的染色体集合须与快照chroms相等；预建mcool走SKIP，convert.resolutions不会替它建层。

环境/启动契约：锁定Snakemake及cluster-generic、四份conda环境的resolved版本/prefix与源码；先verify，计算节点离线，显式`--executor cluster-generic --use-conda --conda-prefix`及Donau submit/status/cancel、latency参数。只运行明确目标，不运行all/clean，不回退登录节点本地科研任务。核查jobscript目录推导的cwd、实际资源回执、Meltron等params直传进程数。最多两个完整比较活跃，规则作业并发另有界；不照搬-j1000。首次dry-run的checkpoint DAG可能不完整，必须实际验证动态路径。

快照默认`locus_heatmap.enabled=false`且不请求旧IS绘图目标。`prebuilt_heatmap_environment`在独立绘图提交脚本调用，不能说仅启用开关必在DAG解析时失败。代表图由benchmark report按正确samples绘制，冻结绘图源码不改。

主评分终点：

`results/multiscale/r4000/<comparison>/is_change/<comparison>_is_change_loci.boundary_annotated.tsv`

必须具备：五尺度 KNN/Meltron 候选、十尺度 CWorld IS、primary 位点、两条件 raw/balanced 三分辨率 TAD、多分辨率边界、jitter/matching QC、最终 point_state。preliminary 单列，不与 primary 混用。

输出 `boundary_in_both`、`not_at_boundary`、`shifted_in_B`、缺失类型均保留，不能因不属于四类而删除。记录 jitter 样本不足所用的 fallback 等 QC。绘图筛选不参与评分。

诊断追踪每个真值是否通过：生成 QC → 候选覆盖 → primary 定位 → 正确类型。后处理产生的非局部差异不能事后从固定评分域中排除。

## 9. 匹配、指标与置信区间

真值使用锚点，预测使用 summit（半开坐标体系）。主匹配容差 16000 bp，另报告 8000/32000 bp 敏感性分析。16kb容差与TAD区间宽度是不同定义，不能按预测边界宽度放宽，也不能只在匹配子集报告分类替代联合评分。距anchor18kb的正确类型调用在主16kb下仍为定位FP+FN，32kb敏感性分析另计；10kb位置命中但类型错则定位TP、联合非TP。每个 comparison/chrom 独立匹配，先最大化匹配数量，再最小化总距离；类别不参与匹配。重复调用计额外预测，宽区间不能多次命中。

- 定位：P=匹配数/全部预测数，R=匹配数/全部真值数，F1=2PR/(P+R)。
- 联合：只有位置匹配且 point_state 正确才算联合 TP；整体联合 P 的分母仍是全部预测，联合 R 分母仍是全部真值。
- 分类：每类联合 P/R/F1 与 macro-F1；错误类型计真实类 FN、预测类 FP。另报不属于四类的输出数量，不能靠 macro-F1 隐藏它们。
- 补充：已匹配中的类型正确率、定位误差中位数与 P90、阴性 FP/Mb、分阶段召回、覆盖度／QC 失败率。
- 零分母：单案例无真值 recall 为 NA，无预测 precision 为 NA；总体先合并计数再计算。阴性集主报告 FP/Mb，不把无调用的阴性 F1 设为 1。
- 95% CI：以独立 `split_group_id` 为单位bootstrap 2000次，同组全部派生案例一起抽取；某来源/分析层不足两个有效独立组时CI为NA并报告原因，不能把同组重复当独立组。
- 每Mb用完成例预注册E的暴露长度之和；不取检测后PASS交集。报告窗口QC覆盖、锚点淘汰及各尺度损失；P10用严格小于阈值，含ties/NaN等时不必恰剔除10%。同时报告独立背景/group数量和独立基因组长度。
- 缺失输出不等于成功零调用。阴性主FP/Mb=sum(FP_completed)/(sum(eval_bp_completed)/1e6)，另报完成暴露/全预注册暴露。失败阴性FP未知，不贡献零FP完整Mb。阳性失败保留truth给保守恢复召回；另报完成例条件P/R/F1。未全部完成时，不把观测precision与全truth召回包装成完整总体无条件F1。bootstrap保留失败状态，逐次重算分母。

不承诺 ROC/PR 主成绩：当前最终输出无统一全局置信分，且自由位点的 TN 无自然定义。先提供固定参数下的上述指标及强度—召回、深度—误报曲线。以后添加分数时另行预注册事件 PR/AP，所有真值（包括前端未检出）仍在召回分母中。

## 10. 序列编辑挑战集

首轮另取 12 个人类背景，每背景两种等长编辑，共 24 个编辑比较：核心 motif 保持长度的打乱、核心加侧翼的等长替换。使用实际 hg38 坐标，记录编辑序列、长度、方向、CTCF 注释来源和随机种子；禁止将长度删除的模型索引直接当同源坐标。

在运行检测器前，按固定结构判据和盲法地图审查标记 `realized_class`、`no_clear_change`、`complex` 或 `uncertain`；同时保留 `intended_edit`。模型参考标签与人工植入真值分文件保存。

若未完成整个评分域的结构注释，该层只报告目标位点检出率和类型一致性，不报告完整 precision/FP。远离编辑点的预测变化不能仅因远离编辑点被记成误报。报告所有编辑的目标变化实现率，不只展示成功案例。

## 11. 分阶段规模与资源门禁

1. 静态／模型闸门：锁定源码、输入、模型单位和几何；不运行大批任务。
2. 工程通路：每来源一个载体，四类各一例、三类阴性各一例，共 14 个比较。首个 6.4 Mb 载体先证明 20 kb TAD 分窗无负坐标。正式参数通路需已有足量校准池；降低 K 的临时单元测试不能记作科学结果。
3. 科学 pilot：每来源四个development family；每背景四类×两个幅度、一个自比较、两个独立采样阴性、两个深度阴性，共104个比较。新增/消失alpha取0.6、1.2，增强/减弱取0.6↔0.9、0.6↔1.2；深度阴性B曝光0.5和0.25，latent分配按§7。仅用于设计/成本，共八个family，去重独立组数可能更少。
4. 正式首版：每来源目标64个test family，每背景四类中等幅度各一例，以及一个独立采样阴性和一个深度阴性，共768个比较。独立split_group数量单列；不能将64 family或重复比较直接当独立样本数。
5. 稳健性子集：预先按seed选每来源16个test family，另跑弱/强幅度、平滑K、共同低深度及§5.3的不等深度阳性；每个额外案例只改变一个分析轴，不默认全因子笛卡尔积。人类衰减指数1.3也仅在该预定子集单轴检查；准确比较数由锁定manifest给出。
6. 序列挑战：独立的 24 个比较，后于受控主流程通路验收。

各来源、环境快照和评分器可按依赖并行，棉花不等待人类完整推理。D仅需先由几何契约确定；未确定时棉花技术样例不混入主表。单条20kb工程路径不依赖校准池，完整KNN路径才依赖。

先实测模型tile、样本上游、比较指标和TAD等分层成本。六路TAD是每个唯一采样map，两不同样本比较通常十二路；768例无跨案例复用时为1536 map/9216路TAD。512对初始calibration只跑指标上游，最多1024 map，不跑无关IS/TAD；预算含校准扩批、重试、scratch和缓存。samples清单以期望/核/mask/曝光/随机流/seed/内容hash标识，样本上游仅按不可变输入+源码/环境/配置复用，不能把相同U的独立抽样当相同map。正式规模在资源报告通过前不提交；使用现有调度体系，执行时遵守 hpc-donau 技能，不建立新的通用调度器。首轮最多并行两对完整比较，推理并行一份模型，随后按测量调整资源而不改科学参数。

## 12. 交付与完成定义

交付目录包括 `model_lock.json`、`pipeline_lock.json`、`inputs.lock.json`、`cases.tsv`、`truth.tsv`、`generation_attempts.tsv`、`eval_regions.bed`、`mask_policy.json`、`samples.tsv`、运行环境/资源锁、五尺度校准审计、完整结果清单、匹配表、指标表、分阶段损失表、资源报告、独立背景 bootstrap CI 和代表图。

附带非门禁诊断：原生/归一化总量损失、双平衡差异、TAD各分辨率实际覆盖与anchor支持、旧strength参考数、shift partner、ΔIS随锚点距离的变化；不据这些诊断重调truth/容差/评分域。6.4 Mb的20kb预处理静态1-based窗为[101,151]、[51,201]、[101,251]、[151,301]及tail[201,320]，不是末0.4Mb无覆盖；实际下游还会筛区，需工程审计，不能强制所有20kb窗覆盖整个E。

代表图按预注册 strata 与 seed 选择，并展示成功、漏检、错分和阴性误报；不能仅展示最好案例。保留生成期望差异与流程归一化后的差异两种图，以定位非局部变化来源。

可宣告完成必须满足：所有预注册案例都有成功／失败状态；没有静默漏掉失败样本；原生到4k转换审计通过；完整最终分类路径确实执行；匹配和分母测试通过；主结果与挑战结果分开；所有源码／配置／数据来源可追溯。低性能不构成更换测试集的理由。

## 13. 来源

- 当前主分支源码：`8124cdf` 的 `Snakefile`、`config/config.yaml`、`scripts/tad_config.py`、`scripts/is_boundary_config.py`、`scripts/validate_knn_background.py`、`scripts/is_boundary_point_state.py`、`rules/is_boundary_annotation.smk`。
- 旧适配只读审计：feature 工作树提交 `5db28533376e87d1453b4771061962ce5d01dd8d` 的 `akita_perturb/scripts/predict.py`、`reconstruct_counts.py`、`groundtruth.py` 与 `Snakefile.downstream`；不将旧配置作为新真值协议。
- [AkitaV2 论文](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1012824)。
- [官方 TF 权重与 fold 说明](https://github.com/calico/basenji/tree/master/manuscripts/akita/v2)。
- [作者工具和环境](https://github.com/Fudenberg-Research-Group/akita_utils)。
- [接触图比较基准](https://www.nature.com/articles/s41592-025-02630-5)。
- [作者 PyTorch 权重](https://zenodo.org/records/19599537)，[Semifreddo](https://doi.org/10.1186/s13059-026-04313-6)：后续扩展，不属于首轮依赖。
