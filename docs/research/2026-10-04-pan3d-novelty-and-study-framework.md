# 从 TAD 重构位点到泛三维基因组：创新性评估与研究框架

日期：2026-10-04  
对象：SNAP-HiC-Diff 项目  
性质：文献研究、创新性评估与候选研究设计；尚未执行新分析或实验。  
已确认条件：已有 Hi-C 和基因组数据，可以增加多组学及少量定点扰动实验。主要物种、材料组合、现有生物学重复数及实验周期尚未确认。

## 摘要

本报告评估五个目标能否整合为一项研究：跨物种 TAD 重构检测、结构保守性比较、图形泛三维图谱、多倍体亚基因组比较，以及序列和表观等因素的作用。文献已覆盖差异绝缘位点、TAD 内部重组、跨物种接触图转换、泛三维图谱及部分遗传—表观机制。因此，创新性不能建立在任务名称、多尺度指标或图表示本身。更有希望的方向，是把可重复的局部结构重构作为定量表型，在明确同源关系、样本路径和测量不确定性的条件下比较，再用一个主要实验体系检验特定顺式变异与局部调控状态的作用。目标1与5可组成方法和机制主线；目标2、4提供外部检验与有信息量的比较；目标3形成保留拷贝、路径和证据状态的图谱。建议继续推进，但需先完成最近方法对照和少量可辨别机制的实验设计。

## 1. 研究问题、检索范围与证据标准

本次研究围绕三个问题展开：

1. 已有差异接触、差异边界和 TAD 重组方法之后，重构位点检测还剩下什么明确的方法缺口？
2. 什么定义和验证能够支持动物、植物及多倍体之间的适用性，同时允许“无明确域结构”和“无法比较”的结果？
3. 如何把序列、表观与细胞环境的影响转化为可检验命题，并在少量定点实验的条件下形成完整研究？

检索采用四个互补视角：差异检测方法及其批评；跨物种、泛基因组与多倍体比较；序列及表观扰动的机制证据；当前项目与研究整合。通过公开学术搜索检索出版社、PubMed/PMC、作者公开原文及代码文档，进行多轮关键词、引文链和反例核查；重点检查截至上述日期已正式发表的工作。本报告属于针对研究决策的深入综述，不是具备完整筛选计数的系统综述。

关键查询包含 differential insulation / TAD reorganization / HiCDB / FAN-C / DiffDomain；cross-species Hi-C / Coolsecture / Chimaera；pan-3D / graph genome Hi-C / polyploid chromatin；sequence epigenetic interplay / local epigenome editing / perturbation rescue。

| 证据类型 | 能支持什么 | 不能直接支持什么 |
|---|---|---|
| 正文方法与重复实验 | 方法实际输入、适用条件、可重复效果 | 超出实验体系的普遍规律 |
| 原始摘要、出版信息、图注 | 工作存在、研究范围、作者报告的主要结论 | 未读到的实验细节或因果强度 |
| 算法模拟与基准 | 指定生成机制下的性能、特定数据上的比较 | 所有真实生物机制的正确性 |
| 多组学观察与预测 | 关联、候选机制、样本外预测增益 | 序列/表观的独立因果百分比 |
| 定点干预与恢复 | 被干预因素对指定读出的作用 | 自动证明全部中介路径、全基因组比例 |

Huang 等 Cell 2026、Shi 等 Nature Ecology & Evolution 2026 的全文方法未核读，只使用已核验的摘要及出版页信息。Coolsecture 的详细统计实现未完成全文审计。部分原文通过作者公开稿或出版社索引出的正文段落阅读，不能视为整篇精读。无全文支持的内容没有用于具体实验优劣的定论。

## 2. 当前项目已经具备什么

**2026-10-04 代码核查修正：初版报告主要核读了 IS-change 主流程与早期设计，遗漏了已经实现的 3DNetMod 下游边界事件注释分支。因此，不能把整个项目描述成只有 IS 差异定位，也不能把边界事件解释、定位误差校准和敏感性分析全部列作尚待开发。以下以实际代码及本地分支为准。**

现有框架包含多窗口接触图比较、背景匹配的 KNN 经验分数、Meltron 筛选、多尺度 IS 差值，以及局部幅度、转折和脉冲的定位与分类。在此之外，项目已经接入多分辨率 raw/balanced 3DNetMod，并在专门分支实现边界事件解释。它保留缺失区间和尺度证据，并明确不把多个尺度当成独立生物学重复。

### 2.1 功能所在位置与同步状态

本次核查时当前分支为 `codex/multiscale-background-rule-all`（`dc63713`），本地 `master` 为 `4a80314`。未刷新远端引用，因此以下结论不代表 GitHub 上最新主分支状态。

| 功能 | 当前工作目录 | 本地 master | 已核验的实现位置 |
|---|---|---|---|
| 3DNetMod TAD 调用、4/8/20 kb 边界提取与多分辨率合并 | 已有，已接入 Snakefile | 未包含对应规则 | `codex/3dnetmod-multires-tad-boundaries` 已被当前分支包含 |
| 跨样本边界位置、强度及证据等级注释 | 尚未接入；相关脚本和规则缺失 | 未包含 | `codex/is-tad-boundary-annotation`，`4762fc0` |
| 3DNetMod 保持结果不变的性能优化 | 三个核心源码已有未提交改动 | 尚不能视为已同步 | 当前三个文件逐字节等同 `codex/3dnetmod-adopt-exact-method` 的对应源码 |

边界注释分支的实际代码已包括：

- raw/balanced 来源标记与复杂匹配保留；
- 先建立全基因组边界事件表，再关联 IS-change 候选；
- 边界位置保守、获得、丢失、位移、复杂及歧义分类；
- 对位置保守边界另判增强、减弱、稳定或无法一致评估；
- 技术定位误差校准、位移半径和强度阈值敏感性、留一分辨率稳定性；
- 缺失覆盖保护：不能评估的一侧不会被直接解释为边界丢失；
- 可选的集合级空间关联置换，默认关闭，不作为逐位点差异显著性。

本次在该工作树重跑配置、边界统一、匹配、强度、注释、置换和合成边界真值七组已有测试：**103 passed in 32.25s**。这支持这些模块已经实现并通过上述测试；不代表本次运行过生产 Hi-C 全流程，也不等于已有跨物种生物学验证。合成边界列表测试也不替代从模拟接触矩阵开始的整流程基准。

复核工作目录为 `.worktrees/is-tad-boundary-annotation`；命令如下，仅运行已有模块测试：

```bash
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
python -m pytest -q -p no:cacheprovider \
  test/is_boundary/test_config.py test/is_boundary/test_unification.py \
  test/is_boundary/test_matching.py test/is_boundary/test_strength.py \
  test/is_boundary/test_annotation.py test/is_boundary/test_permutation.py \
  test/is_boundary/test_synthetic_benchmark.py
```

另已核读[精确优化实现与历史验证记录](/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/docs/performance/3dnetmod-optimization-implementation.md)：指定整染色体、相同资源的三轮配对冷启动中，原版/优化版中位数比约 2.386×。这是已有工程成果；本次没有重跑该性能实验，不将它外推为所有数据上的速度或准确性收益。

核查入口：[当前流程](/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/Snakefile:175)、[注释分支规则](/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.worktrees/is-tad-boundary-annotation/rules/is_boundary_annotation.smk)、[边界匹配](/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.worktrees/is-tad-boundary-annotation/scripts/is_boundary_matching.py:559)、[边界强度](/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.worktrees/is-tad-boundary-annotation/scripts/is_boundary_strength.py:300)。本次只修订研究报告，未合并分支或修改分析算法。

### 2.2 已解决到哪一层

**“IS 变化如何获得 TAD 边界层面的解释”已有明确实现。** 正确的整体描述是“多尺度局部差异定位 + 3DNetMod 边界结构注释”，并且位置变化与强度变化是分开的。两个模块来自同一 Hi-C 实验，其一致性属于跨方法证据，不能算独立重复。

但边界注释设计明确排除了完整 TAD 区间比较、分裂、融合与嵌套拓扑重构，并假定两个样本处于同一参考坐标。`conserved` 在这里表示边界位置相容，不表示整个域内部接触组织均保守。3DNetMod 原论文确实能检测跨尺度、嵌套及部分重叠的域；尚缺的是本项目下游对这些域关系的比较，不能把缺口归咎于 3DNetMod 完全没有层级信息。[3DNetMod 原论文与图注](https://pubmed.ncbi.nlm.nih.gov/29334377/)

因此，若“第一、第二个问题”指定位和边界结构解释，项目已解决相当大一部分；若指原目标1的跨谱系可靠性和目标2的跨物种同源结构比较，则还需要尺度迁移验证与同源坐标/路径层。IS-change 本身仍不是 SV 调用，当前结果也没有自动获得群体水平显著性。

关键项目依据：

- [IS-change 原始设计](/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/docs/superpowers/specs/2026-08-15-is-change-locus-design.md)
- [多窗口整合设计](/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/docs/superpowers/specs/2026-08-21-multiscale-window-knn-meltron-is-change-design.md)
- [多尺度背景与候选并集设计](/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/docs/superpowers/specs/2026-08-27-multiscale-background-rule-all-design.md)
- [已批准的边界注释设计及范围](/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/docs/superpowers/specs/2026-09-03-is-change-tad-boundary-annotation-design.md:7)

原始设计按每个材料一个生物学重复处理。**如果当前数据仍如此，方法首先提供样本对之间的候选定位，不能仅靠经验 P 值升级为材料总体的差异推断。** 文档可能早于新增数据，后续应以实际样本清单确认。

此外，多指标任一通过、跨窗口并集、Meltron 过滤和后续 IS 判定共同构成一个选择过程。评估时必须检查完整流程的假候选负担，而非只检查某一个阶段的分数。已有明确的探索性定位可以继续使用；只有在提出 FDR 主张时，才需要相应的统计保证。

## 3. 已有研究如何限制创新性

### 3.1 从差异绝缘到域内部重组：检测任务已有多个直接先例

HiCDB 已整合多窗口绝缘信息，FAN-C 可以在绝缘差值轨迹上定位变化；TADCompare 则提供连续边界分数和变化类别。因此，“不先比较两个 TAD 列表，而直接分析 IS 变化”也不足以单独成立为创新。DiffDomain 与 DiffGR 又把比较推进到域内接触组织，不能再把现有方法概括成“只能识别边界移动”。[HiCDB](https://academic.oup.com/nar/article/46/21/11239/5090284)、[FAN-C](https://link.springer.com/article/10.1186/s13059-020-02215-9)、[DiffDomain](https://pmc.ncbi.nlm.nih.gov/articles/PMC10787792/)

| 最近方法 | 已有能力 | 本项目应实际检验的增量 |
|---|---|---|
| Chen 等，HiCDB，2018 | 多窗口相对绝缘、背景处理、差异边界 | 定位与尺度形状是否更稳定；动物/植物下的阈值是否可靠 |
| Kruse 等，FAN-C，2020 | 多尺度 IS、差值轨迹、差值峰定位 | 相比简单 ΔIS 峰，新增筛选和分类是否带来可靠发现 |
| Cresswell 与 Dozmorov，TADCompare，2020 | 连续边界分数、差异分类和共识边界 | 非边界 IS-change 是否具有额外、可验证的解释价值 |
| Mourad，TADreg，2022 | 回归建模绝缘及条件差异，重排后接触预测 | 非线性/复杂局部变化、定位及跨谱系稳健性 |
| Hua 等，DiffDomain，2024 | 在输入 TAD 内检测重组，包括边界不变的内部变化 | 从固定域检验到自适应局部定位的实质增益 |
| Liu 与 Ma，DiffGR，2024 | 域级差异区域、相关性与非参数检验 | 跨尺度变化范围、未知状态及外部复现表现 |
| Gjoni 等，2025 | 系统比较多种联系图差异指标 | 采用多指标本身并非新颖；必须证明组合优于各组成部分 |

对应原文：[TADCompare](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2020.00158/full)、[TADreg](https://link.springer.com/article/10.1186/s12859-022-04614-0)、[DiffGR](https://academic.oup.com/gpb/article/22/2/qzae028/7634293)、[Gjoni 等正式论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11978506/)。

当前框架采用的 MELTRON 也有明确前作：Winick-Ng 等的研究用多尺度绝缘分析长基因相关的结构变化。与 HiCDB 和 FAN-C 一起，这说明新增贡献必须落在定位、整合和适用性上，而不能归于沿用的组成模块。[MELTRON 原始研究](https://www.nature.com/articles/s41586-021-04081-2)

CHESS 的 SSIM 比较与后续批评、回复进一步说明，局部覆盖、信号特征及参数会影响结构相似度。对此应做针对性控制，而不是认定 SSIM 总是可靠或总是无效。[CHESS](https://www.nature.com/articles/s41588-020-00712-y)、[批评](https://www.nature.com/articles/s41588-023-01594-6)、[回复](https://www.nature.com/articles/s41588-023-01595-5)

这里仍值得检验的方法假说是：

> 在相同输入、相同可比较区域和相近假候选负担下，当前框架能否比简单 ΔIS 和现有差异方法，更准确地定位可重复的局部绝缘变化，并区分其发生尺度和变化形态？

这比“开发第一个通用 TAD 重构工具”更可检验。它尚未被本项目当前提供的结果证实。

### 3.2 跨物种比较已经存在；检测通用性不等于机制通用性

C-InterSecture 已处理同源转换及距离背景，Phylo-HMRF 将连续联系图与系统发育结合，2026 年的 Coolsecture 又提供双向转换与多分辨率比较。Chimaera 则跨多类真核生物学习结构表示并联系到序列。因而“可以跨物种运行”以及“建立跨物种结构表示”均有直接先例。[C-InterSecture](https://academic.oup.com/bioinformatics/article/35/23/4912/5497251)、[Phylo-HMRF](https://pmc.ncbi.nlm.nih.gov/articles/PMC6706282/)、[Coolsecture](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag683/8812263)、[Chimaera](https://academic.oup.com/nar/article/doi/10.1093/nar/gkaf1516/8431141)

Chimaera 的结果也强调谱系和尺度差异；植物 Micro-C-XL 与拟南芥 PDS5 扰动进一步显示，细尺度基因域、TAD-like 域及不同蛋白依赖不能直接套用哺乳动物 CTCF 环域的解释。统一观察语言是合理的，统一分子机制则需要另行证明。[Sun 等，2024](https://www.nature.com/articles/s41467-023-44347-z)、[Göbel 等，2024](https://www.nature.com/articles/s41467-024-53760-x)

建议把“全物种”拆成三层：

1. **输入可运行**：软件接受相同格式，不依赖物种专有注释。
2. **统计可迁移**：在预先留出的谱系中，保持可接受的误报、定位和检测能力。
3. **生物学可解释**：识别的事件有相应结构和实验依据。

第一层是工程能力；第二层可以成为方法贡献；第三层必须限定到已经验证的结构与机制。不能由第一层推出后两层。

动物与植物之间可以比较结构描述和规律，但并不是所有位置都存在可信的一一同源关系。跨远缘物种的“同形结构”可以是功能或形态类比，不能直接称为同源保守结构。

### 3.3 泛三维图谱、边界图和序列图已分别出现

Ni 等的大豆工作建立了 pan-3D 分析；Tcbf 已明确将同源 TAD 边界构图并聚类；Shen 等将基因组图用于 Hi-C 支持的基因组推断。它们分别占据“泛图谱”“同源边界图”和“图上的 Hi-C 处理”三个方向。因此，只把其中两个名词组合起来，很难构成稳定的新颖性主张。[Ni 等，2023](https://link.springer.com/article/10.1186/s13059-023-02854-8)、[Tcbf](https://academic.oup.com/bioinformatics/article/39/9/btad576/7277199)、[Shen 等，RECOMB 2024](https://link.springer.com/chapter/10.1007/978-1-0716-3989-4_8)

Zhou 等的鸡研究更直接地在同一工作中整合了图泛基因组与 pan-3D；其方法将三维特征转换到共同参考，序列图主要用于 SV 分型。这里仍可能存在的差异，是在保留样本路径和重复拷贝的表示中进行重构比较，而不是简单并置两类资源。[Zhou 等，2026](https://advanced.onlinelibrary.wiley.com/doi/10.1002/advs.202520068)

最新植物工作也提高了生物学深度要求：Huang 等 Cell 2026 的摘要已经涉及棉花群体 pan-3D、亚基因组表达、性状关联和候选序列机制；Shi 等 2026 的杨属研究涉及跨物种结构、SV、多组学和功能变异。这两篇不论来自本团队还是其他团队，都应进入前作定位。本次未核读其全文方法，不能据此断言其已解决全部因果问题。[棉花 Cell 论文](https://pubmed.ncbi.nlm.nih.gov/42748920/)、[杨属论文](https://www.nature.com/articles/s41559-026-03069-3)

### 3.4 多倍体是有用的比较体系，但不是天然随机实验

从棉花多倍化的域变化，到小麦的亚基因组领地及开放染色质互作，多倍体三维比较已有连续研究。Jiao 等甚至比较了自然六倍体、抽提四倍体、DD 及重建六倍体，说明“把亚基因组分开再合并”本身也已有机制导向先例。[Wang 等，2018](https://doi.org/10.1038/s41477-017-0096-3)、[Concia 等，2020](https://doi.org/10.1186/s13059-020-01998-1)、[Yuan 等，2022](https://doi.org/10.1186/s13059-022-02611-3)、[Jiao 等，2024](https://doi.org/10.1111/tpj.16932)

Jia 等对小麦同源联系和读段分配的检查，与 Huang 等对棉花发育及亚基因组不对称的多组学描述共同提示：空间差异、重复映射和组织状态必须同时考虑。尤其不能把共处一个细胞核理解为所有局部调控条件已被控制。[Jia 等，2021](https://doi.org/10.1186/s13059-020-02225-7)、[Huang 等，2024](https://www.nature.com/articles/s41467-024-55309-4)

对本项目而言，多倍体的优势是提供成对或多拷贝的同源比较单位，并让某些全局环境更接近；局限是序列、剂量、TE、核内位置、历史表观状态和映射难度仍不同。cis/trans 与 sequence/epigenome 也不是同一种分类：序列可通过表观状态发挥 cis 效应，遗传变异也可通过蛋白表达发挥 trans 效应。

### 3.5 “序列还是表观”需要改写为可识别的问题

序列编辑与局部表观编辑均能改变特定三维结构：Lupiáñez 等提供了 SV 与边界对照，Liu 等实现靶向甲基化并检查接触变化。与此同时，Nora 等和 Rao 等的急性蛋白耗竭显示，局部绝缘、环域、区室及表达并不总是同步变化。这些证据支持多条机制，不支持一个普遍的二选一答案。[Lupiáñez 等，2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4791538/)、[Liu 等，2016](https://doi.org/10.1016/j.cell.2016.08.056)、[Nora 等，2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5538188/)、[Rao 等，2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5846482/)

植物中，He 等已直接研究遗传—表观对三维组织的共同影响，An 等已研究 KRYPTONITE 与 TAD-like 边界；而 Feng 等的突变体和 Sun 等的聚合酶扰动说明，某种标记的富集不能自动证明相应接触依赖该标记。目标5若停留在“加入甲基化、组蛋白和 RNA 做解释”，创新性有限。[He 等，2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11417408/)、[An 等，2024，摘要核验](https://pubmed.ncbi.nlm.nih.gov/38968127/)、[Feng 等，2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4347903/)、[Sun 等，2024](https://www.nature.com/articles/s41467-023-44347-z)

序列预测方法可以帮助排序候选，但 Akita、Orca 与 Chimaera 的预测误差同时受训练分布、输入质量和物种差异影响，不能把“实测减去序列预测”直接命名为表观效应。Kit 位点的组织差异与番茄遗传—表观工作也意味着“效应依赖环境”是已有科学背景；真正需要新增的是某个指定变异、指定过程的前瞻预测与受控检验。[Akita](https://pmc.ncbi.nlm.nih.gov/articles/PMC8211359/)、[Orca](https://www.nature.com/articles/s41588-022-01065-4)、[Kit 位点研究](https://www.nature.com/articles/s41467-024-48523-7)

## 4. 五个目标的创新性与角色

| 目标 | 按当前宽泛表述的创新性 | 能够形成贡献的条件 | 建议角色 |
|---|---|---|---|
| 1. 全物种 TAD 重构位点识别 | 任务本身已有；方法增量尚待证明 | 定义可比较表型，完成最近基线、整流程校准与留出谱系验证 | 方法核心 |
| 2. 跨物种保守与重构比较 | 应用方向较成熟 | 解决同源歧义和功效差异，得到稳健的新规律 | 外部验证与生物学发现 |
| 3. 图形泛三维图谱 | 图谱、边界图和序列图结合均有先例 | 在 SV、多拷贝或参考缺失区域改善可检验性与推断 | 统一表示；有增益时升级为方法贡献 |
| 4. 多倍体亚基因组比较 | 单纯观察差异的新颖性有限 | 利用拷贝关系或受控材料，检验明确机制假说 | 主要发现体系或强检验场景 |
| 5. 序列、表观等决定因素 | “共同作用”不是新结论 | 定义具体因果问题，并以独立干预、交叉条件和恢复检验 | 生物学核心 |

重点并非要求五项都各自“首次”。一篇研究可以在既有场景中，依靠新的可靠测量和新的机制结果产生贡献。但至少需要一项可独立成立的实质增量，不能仅靠五个已知任务的拼接。

## 5. 两个必须先处理的主要风险

| 风险 | 为什么影响研究成立 | 可执行的修正 |
|---|---|---|
| 把软件可运行、IS 变化和真实 TAD 重构合并成“全物种通用” | 观察对象、统计保证和机制层级混在一起，主张无法被单一实验验证 | 分层输出；明确 TAD 子集；用冻结规则的外部谱系测试；允许无结构及不可评估 |
| 把多组学解释度当成序列/表观因果贡献 | 序列可经表观中介起作用，结构与转录又有反馈；观察变量高度相关 | 分开报告预测贡献与干预效应；一个主体系内做少量明确的交叉干预与恢复 |

两项目前都是可修正的设计风险，没有用户提供的数据证明核心机制已经被否定。因而不应因尚未验证而否决整个方向，也不能据此给出已成立的高创新性评价。

## 6. 三条整合路线

| 路线 | 主张 | 优点 | 代价与局限 |
|---|---|---|---|
| **A. 方法支持机制发现（推荐）** | 可靠定位结构变化，跨数据检验，再解释并验证少数位点 | 符合目标1、5优先；利用已有数据及少量实验 | 需要同时保证方法增量与机制辨别力 |
| B. 方法论文优先 | 专注跨谱系、多尺度差异定位与校准 | 较容易形成清楚的技术边界 | 若不胜过 FAN-C/HiCDB 等简单强基线，独立方法价值不足 |
| C. 图形泛三维资源优先 | 建立大规模可查询资源并展示关联 | 容纳2、3、4，长期可扩展 | 与近期图谱工作重叠大；工程负担高，难自动解决目标5 |

推荐 A。先让一个主要生物体系承担机制研究，其他物种用于方法适用范围和规则迁移检验。图谱按研究真正需要的能力建立，不预先承诺完整的图比对器、图归一化、全物种数据库与浏览器。

## 7. 推荐形成的一项研究

### 7.1 中心问题与候选题目

**中心问题：在可比的同源背景下，哪些局部三维重构可以可靠检测；其中指定顺式变异的效应，是否依赖某种局部表观或结构蛋白状态？**

候选中文题目：

> 跨基因组局部三维结构重构的多尺度识别及其序列—调控状态依赖性

如果实际图方法带来独立增益，可在后期调整为：

> 基于同源路径图的泛三维结构重构识别及其遗传—表观调控机制

题目暂不写“全物种”“首次”“决定性因素”或已被证实的具体机制。最终题目应服从结果。

### 7.2 方法的观察单位

建议把最底层单位定义为 **局部三维结构变化事件**，至少记录：

- 对应的序列/同源单元及样本中的实际拷贝；
- 位置或区间及定位不确定性；
- IS 差异的方向、幅度、形态和涉及尺度；
- 支持该解释的二维接触变化；
- 可用深度、映射与质量状态；
- 重复间效应和不确定性。

随后再分层解释：

| 层级 | 例子 | 所需证据 |
|---|---|---|
| 直接观察 | 绝缘增强、减弱、局部转折、广泛变化 | 联系图及连续指标 |
| 边界解释：专门分支已实现 | 边界保守/获得/丢失/移动，以及保守位置的强弱变化 | 3DNetMod 边界、多尺度 IS 与定位/阈值稳定性 |
| 完整域解释：尚待扩展 | 域分裂/融合、层级变化、内部重分配 | 成对端点、域区间对应、二维接触证据及稳健性 |
| 分子机制 | 变异改变结合、甲基化依赖、蛋白作用 | 多组学候选加独立干预 |

IS 不应被当作完整三维图的充分统计量：不同接触图可能产生相近的 IS。若方法只能可靠覆盖绝缘相关重构，应据实限定范围。要覆盖内部重分配，需要保留相应二维特征。

### 7.3 目标1：把物种通用性变成可证伪的实验

第一轮测试建议覆盖哺乳动物、昆虫、大基因组植物及拟南芥等差异较大的结构背景。公共数据足以承担相当一部分方法验证。这里是在各体系内部做匹配比较，再比较方法性能，不把人细胞与植物叶片直接当成纯粹物种效应。

必须检验：

1. 相同条件的真实生物学重复能否避免大量候选；
2. 技术性下采样、分辨率及缺失区间改变时，候选是否稳定；生物学距离衰减 P(s) 的变化另作响应测试，按总体结构效应或距离背景校正后的效应分别评价；
3. 在真实扰动及恢复数据中，能否检测已知结构响应；
4. 面对 SV、多拷贝与方向变化时，能否区分坐标问题和接触变化；
5. 冻结参数或透明的尺度选择规则后，能否迁移到未参与调参的物种；
6. 何时主动输出“无法评估”，其覆盖率代价是什么。

拆分同一文库可以测试抽样噪声，但不能替代独立生物学重复。相同总读数也不能保证不同大小基因组具有相同的局部有效分辨率。

最低基线包括简单稳健 ΔIS、FAN-C 差值峰、简化 MELTRON/多尺度 IS、HiCDB、TADCompare/TADreg，以及域级的 DiffDomain/DiffGR；跨物种步骤加入 C-InterSecture/Coolsecture。不同方法的输出单位不同，应分别评价点定位、区间覆盖、域变化和未知状态，不强迫所有方法在同一不适合的指标上竞争。

消融应隔离 KNN 背景、Meltron、指标组合、尺度整合、极值定位与 3DNetMod 边界注释的贡献。特别比较 IS-only、3DNetMod 边界列表比较、当前联合方法，才能检验整合的增益。不能把更好的输入组装或更高深度带来的增益归因于新检测器。

### 7.3a 基于现有实现的增强顺序

以下是设计建议，尚未修改算法或实施新基准。

**第一步：统一已有功能与研究表述。** 以当前多尺度流程为基底，评估并整合已完成的边界注释分支及精确优化；整合后才形成可复现的完整版本。当前工作目录有其他未提交改动，应在独立集成分支中处理。保留 raw/balanced 输入深度标定、IS 绘图改动和原科学参数，检查重叠文件及 ADR 编号冲突。不能仅因某分支较新，就用其全部文件覆盖其他分支。

**第二步：增加完整域对应层，充分使用现有 3DNetMod 结果。** 目前边界提取把每个域两端分别扩展、合并，边界表保留支持数量而不保留“哪两端属于同一个域”。原始 TAD BED/BEDPE 仍在，因此无需重新发明域检测器。新增表应保留域 ID、成对端点、分辨率、信号来源及包含/重叠关系；部分重叠不能被强制塞入单一树。

域比较先在共同可评估区间及相容尺度内建立一对一、一对多和多对一候选，再检查域内/域间接触支持。例如 A 中 `[a,c]` 对应 B 中 `[a,b]` 与 `[b,c]`，只有外边界相容、新内边界和二维接触分隔均获支持时才判为 split；单一边界获得只能叫边界获得。反向对应可成为 fusion 候选。外边界稳定但域内接触重分配应单列，不要求先通过显著 ΔIS 门槛。初版可只覆盖简单一对一、split/fusion，其他保留 complex，之后再扩展层级变化。

**第三步：从固定配置走向可验证的尺度迁移。** 当前 `tad_config.py` 强制分辨率为 4000/8000/20000 bp；注释分支强制主要位移上限为 100000 bp，敏感性网格为 60000/80000/100000 bp。这是当前实验的复现合同，不是程序错误，但尚不能代表不同大小基因组和测序深度下均已校准。[TAD 配置](/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/scripts/tad_config.py:55)、[边界配置](/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.worktrees/is-tad-boundary-annotation/scripts/is_boundary_config.py:104)

保留现配置作为可复现模式；另设计按局部可用深度和有效 bin 分辨率选择尺度的模式，预先规定窗口、定位容差与位移半径的选择规则及上限。自适应不等于为每个物种手动调到最好：选择规则本身必须在留出物种上冻结检验，不能因检测不到事件而不断扩大匹配距离。首要评价误报、定位误差、事件召回及不可评估比例，而非所有物种调用数量相同。

**第四步：验证完整决策流程，并严格定义“保守”。** 已有 raw/balanced、跨分辨率和参数稳定性分析无需重写。新增证据应来自独立生物学重复、原始接触数据层的下采样/空对照，以及包含边界不变内部重组的矩阵级真值测试。3DNetMod 随机种子、技术视图和多个 IS 尺度均不增加生物学重复数。针对位置、强度、域内部结构分别定义容许变化；可评估且差异界限足够小才能支持相应层面的保守。不能用边界位置 `conserved` 替代完整结构保守，也不能把未检出变化与低功效混合。

**第五步：补充同源与样本路径接口，服务目标2、3、4。** 每个样本在自身坐标中保留域与接触，借助可信同源区块建立关系，记录方向、拷贝、实际路径距离和不可比较区间。倒位区块须处理方向反转；重复不能强制一对一；跨染色体 SV 不能沿用单染色体有序匹配直接解释。先实现一对一共线区块，再扩展多拷贝及 SV，能降低一次实现整个图分析系统的负担。

这里有三种不同的图：3DNetMod 的单样本接触网络；序列泛基因组的变异路径图；连接跨样本同源单元、域实例和接触证据的泛三维图。前者提供第三者的结构观测，但不自动提供跨样本同源关系。弱序列约束的形态匹配可以另作结构类比，不能直接标记为进化保守。目标5则使用这些有不确定性、可定位的事件选择位点，继续按第7.5节区分观察关联与干预效应。

### 7.4 目标2、4：用同源比较寻找有辨别力的位点

优先在一个有高质量实际材料组装、可比组织和实验条件的体系内发现。多倍体可采用 homoeolog 对或家族，但必须保留亚基因组和拷贝身份。

候选筛选应主动覆盖四种组合：

| 局部序列状态 | 三维状态 | 研究用途 |
|---|---|---|
| 有明确变异 | 有可靠重构 | 候选序列效应 |
| 有明确变异 | 在足够功效下近似稳定 | 缓冲、冗余或不敏感对照 |
| 未检出可解释变异 | 有可靠重构 | 候选状态/反式效应，也可能有未测遗传差异 |
| 未检出可解释变异 | 在足够功效下近似稳定 | 稳定背景与匹配对照 |

“未检出变异”不能改写成“序列完全相同”；“差异不显著”不能改写成“结构保守”。保守性最好通过预先定义的生物学容许差异及置信区间判断，并把功效不足另列。

比较时还需要分别报告两种效应：

- **总体结构后果**：包含 SV 引起的邻接和线性距离变化。
- **超出指定距离背景的接触变化**：在样本实际路径和距离模型下，检查额外差异。

线性距离改变本身可能就是 SV 的真实生物效应，不能全部当作伪差异消除。距离校正改变了问题的定义；两类结果应并列，避免只留下校正后残差。

如有真实亲本、F1 或新合成多倍体，可进一步区分基因组合并与倍增阶段；如果只有天然多倍体及现存二倍体近缘种，则把它视为进化比较。无需为满足框架而从零建立一整套长期材料。

### 7.5 目标5：先估计预测增益，再检验干预效应

观察阶段可比较四类模型：

| 模型 | 输入 | 输出的正确含义 |
|---|---|---|
| 技术与结构背景 | 深度、可比性、距离、局部结构基线等 | 必要背景预测 |
| 序列模型 | 背景加 SNV/SV、TE、序列方向、相关 motif 等 | 序列特征的样本外预测增益 |
| 状态模型 | 背景加所测甲基化、修饰、开放性、蛋白占据等 | 所测状态的样本外预测增益 |
| 联合模型 | 背景、序列、状态及预指定交互 | 联合预测与候选状态依赖关系 |

按染色体、同源块、个体或物种分组划分训练和验证，避免同一同源家族或重叠窗口泄漏。比较增益时提供不确定性；随机打散窗口通常不足。序列和状态相关时，“独有”“共享”解释量依赖模型和变量集合，不能转成普遍因果份额。不要把全部多组学都作为必需输入，以免在跨物种缺失模态时使目标1失效。

之后挑选少量最能区分备选解释的位点。优先选择精确可编辑、局部状态可干预、具有匹配阴性对照的自然变异，不仅挑选图最漂亮或表达变化最大的位点。

一个较强的核心设计是同一遗传背景中的 2×2：

|  | 对照处理 E0 | 指定的局部表观干预 E1 |
|---|---|---|
| 原始序列 S0 | S0E0 | S0E1 |
| 原位精确变异 S1 | S1E0 | S1E1 |

再配置必要的恢复、空载/催化失活和独立编辑株系对照。这是四个实验条件，不是只做四个样本。

交互效应可定义为：

`[Y(S1,E1) − Y(S0,E1)] − [Y(S1,E0) − Y(S0,E0)]`

这里 Y 是预先定义的局部结构读出。首先得到的是**序列编辑与表观干预的交互响应**。只有确认两种序列下干预达到可比的实际状态，并控制效应器其他作用后，才能进一步解释成特定表观状态对序列效应的调节。

关键控制包括：

- 序列编辑尽可能不同时改变大片距离和多个调控元件；研究大型 SV 时则保留并分析这些效应。
- 检查变异是否改变导向结合位点、甲基化底物或编辑效率；否则交互项可能只是不同干预剂量。
- 验证实际序列、局部修饰与候选蛋白占据，而非仅确认处理已经施加。
- 检测早期结构和转录，并控制细胞组成、细胞周期及发育状态。
- 用局部区域接触图判断域重构；单个 3C/4C 接触不能单独证明整个 TAD 变化。
- 条件允许时加入不同偏差来源的成像或其他验证。可及性变化可能同时影响捕获效率。
- 在序列不变时逆转状态并检查结构恢复，或回改序列；恢复哪一环节，只增强对应环节的证据。

本设计不要求预先得到显著交互。可能结果包括序列主效应、状态主效应、交互效应或证据不足。低功效下没有显著交互，不能解释为没有交互。少量位点的机制结果也不能估计全基因组因果比例。

如果无法实现局部状态独立操纵，可研究候选蛋白的扰动响应，但结论应写为该蛋白/干预的作用，不冒称某一种表观标记的纯效应。

### 7.6 目标3：图谱如何真正服务这项研究

建议明确四类对象，避免把所有边都称作“互作”：

| 层 | 保存内容 | 解决的问题 |
|---|---|---|
| 同源身份 | 序列同源块、基因家族或可验证对应关系 | 不同基因组之间比较的是谁 |
| 样本路径与出现实例 | 单倍型、亚基因组、拷贝、方向、顺序 | 同一个同源家族在样本中如何实际排列 |
| 三维观测 | 组织/时期/重复对应的联系及局部变化表型 | 什么状态发生什么结构变化 |
| 证据注释 | 可比较性、置信度、序列/表观候选与实验支持 | 每个解释依据是什么 |

序列邻接边、同源边和接触边必须区分。距离沿真实样本染色体路径计算，不能用图最短路径替代。若同一序列块在样本中出现两次，必须有两个拷贝实例；接触落在共享抽象节点上会丢失真正需要研究的信息。

图的接触层保存的是对应样本和条件下的观测分布。来自 bulk Hi-C 的多条边不保证在同一个细胞中同时存在，网络布局也不等于染色体的真实三维坐标。图谱应表述为泛三维结构证据的表示，不能据此声称已经重建所有个体的唯一空间构象。

图中至少分开表示：真实序列不存在；对应关系不确定；测量不足；有数据但未检出；通过适当检验支持保守；支持重构。把这些状态都编码为零，会人为制造保守性或特异性。

近缘材料可以建立序列泛基因组图；远缘谱系更适合先各自建图，再用可靠同源家族或结构描述连接。无需预设一个贯通人类与所有植物的核苷酸图。脱离单一线性参考是合理目标，完全放弃同源证据后只能讨论结构相似性，不能据此认定位置同源。

图模块应与“个体组装＋全基因组比对＋同一检测器”公平比较，并加入 Tcbf 式同源边界表示作为参照。输入数据、同源关系和检测器尽量一致，比较：

1. 多拷贝和 SV 邻域中的错误匹配；
2. 新增可靠可比较区域；
3. 更换参考后结论的一致性；
4. 下游候选预测或实验复现率；
5. 增加的计算与人工成本。

如果没有独立增益，将其定位为可查询的证据图谱即可。真正从原始 Hi-C 读段开始完成图上比对和归一化，是额外的方法任务，不宜在当前范围中默认承诺。

## 8. 执行顺序与决定是否继续的证据

| 阶段 | 具体交付 | 继续推进的判断 |
|---|---|---|
| 方法成立性 | 最近基线、简单 ΔIS 对照、完整流程空对照及消融 | 在匹配误报/候选负担下有可复现定位或解释增益 |
| 同源与路径比较 | 高可信一对一集合，再扩展复制、倒位和亚基因组 | 参考交换、映射和距离敏感性分析不改变主要结论 |
| 机制候选选择 | 联合模型、独立验证集、四类候选及备选解释 | 候选能区分至少两个具体机制，而非仅共定位 |
| 小规模实验 | 干预效率预检；关键位点交叉干预和恢复 | 处理确实命中目标，结构效应可重复且有适当对照 |
| 外部泛化与图谱 | 留出谱系、证据图和完整可复现记录 | 方法声明与实际覆盖范围一致；图的新增价值有单独评估 |

首先建立生物学重复方差和预实验效应，再确定样本量。预算可先按少量重点条件的独立重复规划，不能把任意固定重复数当成所有体系的功效保证。当前物种、再生周期、实验可及性、团队投入和算力配额未确定，不据此承诺固定几个月完成。

最先做的三件事：

1. 用现有方法与 FAN-C/简单 ΔIS、HiCDB、DiffDomain 等进行同输入小规模对照，确认主增量。
2. 整理实际样本、重复、组织、组装与可编辑材料，确定唯一主要机制体系。
3. 选择一对有相反机制预测的候选位点，先验证编辑和结构检测可行性，再扩大组学或图谱。

若新算法未优于简单基线，应把方法作为辅助分析并依靠真正新的机制结果；若机制实验不能区分备选解释，应收缩为关联或方法论文；若图无增益，则降为数据组织层。各路线的成立仍需其自身证据，不能靠更换标题掩盖失败。

## 9. 按 idea-evaluator 框架评估

### 研究类型与资源匹配

当前最合适的定位是 **Novel Method 的候选方向，结合机制驱动的生物学研究**。场景本身不是全新问题。类别属于数据密集与跨学科研究，是否成为真正的新方法取决于基准和消融。

已知优势是用户有现成分析框架、Hi-C/基因组数据，并能增加多组学和少量扰动。未知项包括主要材料、重复、可实施的编辑种类、独立研究时间及具体计算预算。因此资源匹配暂为黄色：可以形成聚焦研究，但不能据此判断完整五目标工程的工期。

### 五维评分

以下评估的是本报告建议的收敛框架，采用 5 分为中性起点；不是性能测量，也不是录用概率。

| 维度 | 分数/10 | 依据 | 首要验证 |
|---|---:|---|---|
| Higher：检测有效性 | 6 | 可解释定位与缺失处理有改进机制；近邻方法很强，无实测增益 | 对简单 ΔIS 和最近方法的独立基准 |
| Faster：速度 | 5 | 后续代码核查找到精确优化记录：指定整染色体冷启动原版/优化版约 2.386×；尚非对同类方法的普遍速度优势 | 固定资源和数据报告已测范围，不外推到跨物种性能或生物学创新 |
| Stronger：稳健与泛化 | 7 | 用户目标1及保留未知状态的设计提供明确方向；尚未跨谱系证实 | 完整空对照、扰动和留出谱系 |
| Cheaper：数据成本 | 5 | 尚无相同质量下减少测序或实验成本的证据 | 不把少做实验误称为低成本创新 |
| Broader：统一范围 | 8 | 用户目标2–4可在同源实例与结构表型下衔接，机制论证成立但未经数据确认 | 多拷贝/SV/跨物种场景是否确实共享方法并受益 |

最值得强调的是可迁移性和统一比较能力，准确性提升必须实测。无需为了“全能”同时追求五个维度。

### 概念突破潜力

- 第一性原理：部分成立。把结构当连续、多尺度且有不确定性的表型有价值，但该思想并非本研究首次提出。
- 长期难题：成立。比较可比性与机制归因是实际困难，但已有研究正在处理，不能描述成无人关注。
- 技术时机：部分成立。高质量组装、多组学和定点干预使更严格设计可行，但这些能力不是刚刚出现。
- 科学影响：部分成立。若证明可跨谱系迁移的定量规律，并前瞻验证特定作用条件，影响力可明显超出图谱；目前尚无该结果。

因此是有概念深化潜力的研究，尚不足以称为范式转变。

### 可行性风险

| 风险 | 当前判断 | 控制方式 |
|---|---|---|
| 数据 | 中到高，具体重复和可比组织未确认 | 先做样本清单与生物重复，再补最相关模态 |
| 计算 | 总量未知；全面图比对和建模可显著扩张 | 首期使用个体组装及有限范围，记录成本 |
| 工程 | 现有框架有基础；完整图原生处理是新工作 | 保持检测、对应关系、表示层可分别验证 |
| 实验 | 少量定点实验可行范围尚待材料确认 | 优先一个体系、一种局部过程，先验证干预效率 |
| 周期 | 无法可靠量化 | 按证据关口推进，不以预设大图谱规模锁定工期 |

**评估结论：Accept with Revisions——建议继续，先收敛研究主张，并以方法对照和定点干预预实验验证。**

## 10. 可以形成的论文证据链

建议最后围绕三个贡献组织：

1. 一个经过校准、能定位并表征局部三维变化的方法，明确适用范围和失败条件。
2. 一套保留同源、路径和拷贝身份的比较，发现值得解释的保守与重构模式。
3. 对指定变异和调控过程进行前瞻选择及干预验证，给出范围明确的机制结论。

相应主图可以是：

- 图1：观察对象、方法和输出，清楚区分 IS-change 与结构解释。
- 图2：强基线、空对照、消融和跨谱系外部验证。
- 图3：主要体系的同源/亚基因组结构状态及序列—结构四类组合。
- 图4：模型提出的具体预测与图表示带来的新增可比较证据。
- 图5：原位序列×状态干预、恢复及局部结构读出。

这只是研究组织方案，不预设这些图一定得到正结果。若主要结论只需四幅图，不应为了容纳五个目标增加无信息量的模块。

## 11. 回答三个研究问题

**RQ1：方法空间仍存在，但需要用结果证明。** 可能的增量在局部定位、尺度形态、整流程稳健性及困难区域的可靠比较；多尺度 IS、差异 TAD 和跨物种转换均已有直接先例。

**RQ2：通用性可以建立在统一测量和经检验的统计适用性上。** 它不要求所有物种都有同一种 TAD，也不意味着所有位置都能对齐。应报告已验证谱系、有效分辨率和可比较区域，并允许无结构、未知和失败。

**RQ3：五目标可以整合，但机制需要独立的证据链。** 目标1提供可信表型，目标2和4形成比较与验证，目标3组织同源和状态证据，目标5用特定干预回答有限、明确的问题。最终研究最有价值的产物，应是一种可以被外部数据和实验检验的解释，而不只是更大的差异位点清单。

## 12. 主要参考文献与阅读入口

以下为正文采用的主要原始研究及方法学讨论。链接指向核验来源；正文注明摘要级使用的论文，不应当作全文机制审计已完成。

1. Chen F. et al. “HiCDB: a sensitive and robust method for detecting contact domain boundaries.” Nucleic Acids Research, 2018. [原文](https://academic.oup.com/nar/article/46/21/11239/5090284)
2. Kruse K., Hug C. B., Vaquerizas J. M. “FAN-C: a feature-rich framework for the analysis and visualisation of chromosome conformation capture data.” Genome Biology, 2020. [原文](https://link.springer.com/article/10.1186/s13059-020-02215-9)
3. Cresswell K. G., Dozmorov M. G. “TADCompare: An R Package for Differential and Temporal Analysis of Topologically Associated Domains.” Frontiers in Genetics, 2020. [原文](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2020.00158/full)
4. Mourad R. “TADreg: a versatile regression framework for TAD identification, differential analysis and rearranged 3D genome prediction.” BMC Bioinformatics, 2022. [原文](https://link.springer.com/article/10.1186/s12859-022-04614-0)
5. Hua D. et al. “DiffDomain enables identification of structurally reorganized topologically associating domains.” Nature Communications, 2024. [原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10787792/)
6. Liu H., Ma W. “DiffGR: Detecting Differentially Interacting Genomic Regions from Hi-C Contact Maps.” Genomics, Proteomics & Bioinformatics, 2024. [原文](https://academic.oup.com/gpb/article/22/2/qzae028/7634293)
7. Gjoni K. et al. “Comparing chromatin contact maps at scale: methods and insights.” Nature Methods, 2025. [正式论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11978506/)
8. Galan S. et al. “CHESS enables quantitative comparison of chromatin contact data and automatic feature extraction.” Nature Genetics, 2020. [原文](https://www.nature.com/articles/s41588-020-00712-y)
9. Lee 等与 Ing-Simmons 等关于 CHESS 的方法讨论及回复。Nature Genetics, 2023. [讨论](https://www.nature.com/articles/s41588-023-01594-6)、[回复](https://www.nature.com/articles/s41588-023-01595-5)
10. Nuriddinov M., Fishman V. “C-InterSecture—a computational tool for interspecies comparison of genome architecture.” Bioinformatics, 2019. [原文](https://academic.oup.com/bioinformatics/article/35/23/4912/5497251)
11. Yang Y. et al. “Comparing 3D Genome Organization in Multiple Species Using Phylo-HMRF.” Cell Systems, 2019. [原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6706282/)
12. Zhu 等. “Coolsecture: an easy-to-use and improved framework for cross-species Hi-C contact map comparison.” Bioinformatics, 2026. [正式在线论文](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag683/8812263)
13. Shkolikov A., Galitsyna A., Gelfand M. S. “Deciphering the 3D genome organization across species from Hi-C data.” Nucleic Acids Research, 2026. [原文](https://academic.oup.com/nar/article/doi/10.1093/nar/gkaf1516/8431141)
14. Sun L. et al. “Mapping nucleosome-resolution chromatin organization and enhancer-promoter loops in plants using Micro-C-XL.” Nature Communications, 2024. [原文](https://www.nature.com/articles/s41467-023-44347-z)
15. Göbel U. et al. “Mutations of PDS5 genes enhance TAD-like domain formation in Arabidopsis thaliana.” Nature Communications, 2024. [原文](https://www.nature.com/articles/s41467-024-53760-x)
16. Ni L. et al. “Pan-3D genome analysis reveals structural and functional differentiation of soybean genomes.” Genome Biology, 2023. [原文](https://link.springer.com/article/10.1186/s13059-023-02854-8)
17. He X. et al. “Tcbf: a novel user-friendly tool for pan-3D genome analysis of topologically associating domain in eukaryotic organisms.” Bioinformatics, 2023. [原文](https://academic.oup.com/bioinformatics/article/39/9/btad576/7277199)
18. Shen Y. et al. “Graph-Based Genome Inference from Hi-C Data.” RECOMB, 2024. [正式出版](https://link.springer.com/chapter/10.1007/978-1-0716-3989-4_8)
19. Zhou 等. “Pan-3D Genome Analysis Reveals the Roles of Structural Variation in Chicken Chromatin Architectures, Domestication and Production Traits.” Advanced Science, 2026. [原文](https://advanced.onlinelibrary.wiley.com/doi/10.1002/advs.202520068)
20. Huang X. et al. “3D chromatin remodeling during domestication defines novel targets for crop improvement.” Cell, 2026. [摘要与出版信息](https://pubmed.ncbi.nlm.nih.gov/42748920/)
21. Shi T. et al. “Dynamic reorganization of three-dimensional genome architecture during Populus diversification.” Nature Ecology & Evolution, 2026. [摘要、图注及出版信息](https://www.nature.com/articles/s41559-026-03069-3)
22. Wang M. et al. “Evolutionary dynamics of 3D genome architecture following polyploidization in cotton.” Nature Plants, 2018. [原文入口](https://doi.org/10.1038/s41477-017-0096-3)
23. Concia L. et al. “Wheat chromatin architecture is organized in genome territories and transcription factories.” Genome Biology, 2020. [原文](https://doi.org/10.1186/s13059-020-01998-1)
24. Yuan J. et al. “Open chromatin interaction maps reveal functional regulatory elements and chromatin architecture variations during wheat evolution.” Genome Biology, 2022. [原文](https://doi.org/10.1186/s13059-022-02611-3)
25. Jiao 等. “Ploidy variation induces butterfly effect on chromatin topology in wheat.” The Plant Journal, 2024. [原文](https://doi.org/10.1111/tpj.16932)
26. Jia J. et al. “Homology-mediated inter-chromosomal interactions in hexaploid wheat lead to specific subgenome territories following polyploidization and introgression.” Genome Biology, 2021. [原文](https://doi.org/10.1186/s13059-020-02225-7)
27. Huang 等. “Epigenomic and 3D genomic mapping reveals developmental dynamics and subgenomic asymmetry of transcriptional regulatory architecture in allotetraploid cotton.” Nature Communications, 2024. [原文](https://www.nature.com/articles/s41467-024-55309-4)
28. Lupiáñez D. G. et al. “Disruptions of topological chromatin domains cause pathogenic rewiring of gene-enhancer interactions.” Cell, 2015. [原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4791538/)
29. Liu X. S. et al. “Editing DNA methylation in the mammalian genome.” Cell, 2016. [原文入口](https://doi.org/10.1016/j.cell.2016.08.056)
30. Nora E. P. et al. “Targeted Degradation of CTCF Decouples Local Insulation of Chromosome Domains from Genomic Compartmentalization.” Cell, 2017. [原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC5538188/)
31. Rao S. S. P. et al. “Cohesin Loss Eliminates All Loop Domains.” Cell, 2017. [原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC5846482/)
32. He X. et al. “Genetic–epigenetic interplay in the determination of plant 3D genome organization.” Nucleic Acids Research, 2024. [原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11417408/)
33. An J. et al. “An atlas of the tomato epigenome reveals that KRYPTONITE shapes TAD-like boundaries through the control of H3K9ac distribution.” PNAS, 2024. [摘要与出版信息](https://pubmed.ncbi.nlm.nih.gov/38968127/)
34. Feng S. et al. “Genome-wide Hi-C analyses in wild-type and mutants reveal high-resolution chromatin interactions in Arabidopsis.” Molecular Cell, 2014. [原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4347903/)
35. Fudenberg G., Kelley D. R., Pollard K. S. “Predicting 3D genome folding from DNA sequence with Akita.” Nature Methods, 2020. [原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8211359/)
36. Zhou J. “Sequence-based modeling of three-dimensional genome architecture from kilobase to chromosome scale.” Nature Genetics, 2022. [原文](https://www.nature.com/articles/s41588-022-01065-4)
37. Kabirova E. et al. “TAD border deletion at the Kit locus causes tissue-specific ectopic activation of a neighboring gene.” Nature Communications, 2024. [原文](https://www.nature.com/articles/s41467-024-48523-7)
38. Winick-Ng W. et al. “Cell-type specialization is encoded by specific chromatin topologies.” Nature, 2021. [原文](https://www.nature.com/articles/s41586-021-04081-2)
39. Norton H. K. et al. “Detecting hierarchical genome folding with network modularity.” Nature Methods, 2018, 15:119–122. DOI: 10.1038/nmeth.4560. [原论文摘要与图注](https://pubmed.ncbi.nlm.nih.gov/29334377/)。本次用于核验跨尺度、嵌套及部分重叠域的检测范围，未声称重新全文审计原算法。
