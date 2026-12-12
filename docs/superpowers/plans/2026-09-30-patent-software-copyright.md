# SNAP-HiC-Diff Patent and Software Copyright Implementation Plan

> **For agentic workers:** Use subagent-driven drafting for independent documents, with the root agent integrating and reviewing all artifacts. Steps use checkbox syntax for tracking.

**Goal:** 按用户已审阅的书面方案交付专利技术交底书、软件著作权申请表和软件设计说明书三个可编辑 DOCX。

**Architecture:** 专利和说明书分别形成有源码依据的完整 Markdown 正文；申请表保留原模板。共享实际统计、图件与统一软件身份，使用 OfficeCLI 写入和校验 DOCX。

**Tech Stack:** OfficeCLI 1.0.152、Markdown、Python 数据审计与命令编排、标准绘图工具、HTML/浏览器预览。

## Global Constraints

- 用户已确认书面方案并要求“按书面方案继续”；执行方式由代理安排，无需再确认已批准的方向、名称、版本或交付范围。
- 软件全称：染色质互作多尺度差异分析软件；简称 SNAP-HiC-Diff；版本 V1.0。
- 三个正式文件位于 `/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/outputs/ip_materials/`；辅助内容分入 working、figures、audit。
- 只编辑本次材料与执行计划，不更改业务源码、用户未提交修改、原始模板或生产结果。
- OfficeCLI 写 DOCX；设置 OFFICECLI_SKIP_UPDATE=1 和 OFFICECLI_NO_AUTO_RESIDENT=1。原表格式及领域标红要求优先于技能默认黑字及重建空文档建议。
- 已批准规格决定交付文件名、目录、设计说明书结构与待填字段处理，优先于通用技能的默认目录、操作手册/代码材料范围及重复确认流程。
- 不冒充用户确认未见过的草稿；记录真实的方案审阅与继续制作授权，不伪造草稿内容指纹确认。
- 缺失事实按已批准方案明确留待填写；软件完成日期、原创/修改属性及开发工具已异步询问，答案未到时继续不依赖这些值的工作。
- 科学链、80项模块说明、真实案例、第三方算法边界及未实现规划均遵循 `docs/superpowers/specs/2026-09-30-patent-software-copyright-design.md`。
- 全部数据统计为已有产物复核，不冒充全流程重跑或性能实验。文档校验不触发 HPC 分析任务。

## Task 1: 固定材料基线与制作环境

**Files:** `outputs/ip_materials/audit/authorization.json`、`environment.json`、`progress.md`、`source_manifest.json`。

**Interfaces:** 消费已审阅设计、实际工具版本和当前源码；供各作者及最终核查使用。

- [ ] 记录用户两次方向/书面确认及本轮继续制作指令，注明缺失事实处理。
- [ ] 核查 OfficeCLI=1.0.152、中文字体、绘图及浏览器能力；加载 Word 规则。
- [ ] 记录源码/关键数据路径、Git 基线与文件指纹；审计只写辅助目录。
- [ ] 保留进度记录以便任务跨上下文持续执行。

## Task 2: 专利技术交底书正文

**Files:** `outputs/ip_materials/working/patent.md`、`audit/prior_art.md`、`audit/patent_review.md`。

**Interfaces:** 消费书面方案 S1–S8、源码和实例；产出完整可排版 Markdown。图件引用统一使用 `../figures/workflow.png`、`mechanism.png`、`case_example.png`。

- [ ] 读取专利技能对应 prompts，核对已有公开方法并做针对性检索，记录可验证来源及局限。
- [ ] 形成背景、目的、问题—手段—效果表、S1–S8、系统单元、公式符号表、接口、异常处理、关键保护内容和完整实施例。
- [ ] 逐个检查方法与系统单元一致；必须含 BH 预筛选、原始P联合阈值、两种尺度支持的区别和精修来源。
- [ ] 把检索过程、技能或制作痕迹放入 audit，不放入交底书正文；正文不出现自检章节。

## Task 3: 软件设计说明书正文

**Files:** `outputs/ip_materials/working/software_design.md`、`audit/design_review.md`。

**Interfaces:** 消费书面方案 M1–M8、源码、实际统计；图引用 `../figures/architecture.png`、`workflow.png`、`case_example.png`、`scale_summary.png`。

- [ ] 写完引言、总体设计、八模块程序描述；每模块十项，共80项。
- [ ] 总体设计明确配置、字段、坐标、文件、依赖、第三方接口和部署方式；采用可读连续说明与必要的表格。
- [ ] 展开真实五尺度到位点的实例，并解释统计单位和旧产物的适用范围。
- [ ] 自查无虚构界面、SNP输入、TAD事件关联、独立重复验证或提速结论。

## Task 4: 申请表与共用统计

**Files:** `outputs/ip_materials/working/application_fields.json`、`working/application.md`、`audit/source_count.json`、`audit/data_summary.json`、`3.11附件最新（申请表）软件著作权登记-更新版.docx`。

**Interfaces:** 消费原申请表、已确认身份、实际环境和源码清单；产出填表字段、字数检查、源程序量可复核明细、案例统计及申请表DOCX。

- [ ] 只使用模板原有填写栏；分别记录自编与第三方文件范围、物理行/非空行，明确表中采用的计数口径。
- [ ] 填写500–1300字符主要功能，技术特点≤100字符，八项短栏各≤50字符；未知历史事实明确留待填写。
- [ ] 以已转换且核实保留结构的模板为工作基线，OfficeCLI定位填写栏；必要时仅修正固定行高截字。
- [ ] 校验结构、字段内容、模板表格关系和可见文本；记录当前机器只能证明运行现状。

## Task 5: 共用图表与Word排版

**Files:** `outputs/ip_materials/figures/`、`working/render_documents.py`、`working/build_figures.py`、另外两份目标DOCX。

**Interfaces:** 消费两个正文Markdown和统计；产出可编辑Word、标准PNG/SVG图件及DOCX操作批次。

- [ ] 建立总体流程、核心机制和软件架构三张图；将真实现存诊断图和五尺度统计加入实例展示。
- [ ] 实际查看每张图，修正字体、文字重叠、箭头和单位；不将缺失数据变造成实测结果。
- [ ] 用OfficeCLI设置A4、标题层级、正文、表格、插图、页眉、页码、目录和黑色正文；主题字体统一宋体/Times New Roman。
- [ ] 逐个生成两个DOCX，保持图表编号、引用和名称一致；主要内容使用原子批处理。

## Task 6: 交叉复核与交付

**Files:** `outputs/ip_materials/audit/final_validation.json`、`audit/交付核查说明.md`、`audit/previews/`。

- [ ] 对三DOCX执行 `officecli validate 文件 --json`，要求OpenXML错误为零。
- [ ] 提取最终Word正文核对章节、80项模块、公式、主要功能完整字符、字段长度、软件名和版本。
- [ ] 渲染完整HTML并制作全页联系表；查看所有页面，修正截字、挤压、空白页和表格越界，按实际渲染方式说明分页局限。
- [ ] 独立审阅专利事实与说明书一致性；修正全部实质问题，记录未确定登记事实。
- [ ] 最终仅突出三个Word下载链接，简述检查结果及待填事项。

## 执行说明

本任务是经批准的材料制作，不对业务代码实施功能或重构；不添加镜像实现的测试。正文作者可并行写各自文件，最终DOCX集成与结构验证顺序执行，避免同文件并发修改。批准规格与模板要求已逐项覆盖于六个任务，无额外交付类别。
