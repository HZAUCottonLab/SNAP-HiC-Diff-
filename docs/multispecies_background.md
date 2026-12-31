# 多物种窗口背景：用法与取舍

2026-12-31 写成。程序是 `scripts/multispecies_background.py`，运行计划是 `config/multispecies_background.yaml`，数据清单是 `config/multispecies_pairs.tsv`。真实任务还没有提交。

## 加一个数据集

在清单里加一行，一行是一对重复。新基因组还要加一个 `config/chrom_sizes/名称.sizes`，不需要改代码。

| 列 | 含义 |
|---|---|
| `pair_id` | 配对名，不能重复 |
| `species`、`assembly` | 物种和基因组版本；同一版本的各行，物种、`chrom_sizes`、`chroms` 必须相同 |
| `chrom_sizes` | 两列：染色体名和长度。**正好**列出计入全基因组深度的染色体，不要放细胞器和未定位片段；名字与输入文件一致 |
| `chroms` | 要计算的染色体，用逗号隔开；`all` 表示全部 |
| `enzyme` | 限制酶，只作记录 |
| `independence_group` | 材料或来源。相同的配对算同一单元，打分时一起去掉 |
| `sample_a`、`input_a`、`format_a`，以及 `_b` | 重复名、文件和格式 |

格式有 `cool`、`mcool`、`hic`、`pairs`（4DN）、`validpairs`（HiC-Pro）和 `finished`。`cool` 和 `mcool` 的路径可以写 `{chrom}`，表示每条染色体一个文件。`pairs` 和 `validpairs` 可以写几个文件，用逗号隔开，依次过滤后合成一个矩阵。`finished` 只用于棉花：直接链接已完成的 A 阶段和 B 阶段结果，不重算。

文本格式（`pairs`、`validpairs`）导入时先过滤：两端 MAPQ 都不低于 10，与棉花相同；`validpairs` 还按 HiC-Pro 的规则去重：两端的染色体和位置都相同的行只留第一行，**不比较链方向**，HiC-Pro 也不比较。HiC-Pro 先按两端排序再比较相邻行；这里只要求第一端排好序，同一个第一端出现过的第二端都记在内存里，所以重复行不相邻也能去掉。已经过滤或去重的文件不受影响。没有 MAPQ 列或第一端没有排序的文件会报错。读入、因 MAPQ 去掉和去重的行数按文件写在 `import/重复.json` 的 `text_filter` 里。`cool`、`mcool`、`hic` 里没有这些信息，不能补做。

一个重复有几个文件时，**文件之间不去重**：它们是不同的文库，位置相同的两条不是 PCR 重复。4DN 的 `.mcool` 也是这样合并的。任何一个文件出错，整个导入失败，报错写明是哪个文件。

每个文本文件的完整字节数要写进 `config/multispecies_input_sizes.tsv`（取自下载清单）。`prepare` 和导入都先核对大小，不符就报错。只靠 `gzip` 不够：4DN 的文件由很多压缩块组成，正好断在两块之间时 `gzip` 不报错。

纯数字的染色体名在本流程写出的文件里加 `chr` 前缀，因为后面的步骤会把 `1` 读成整数。

以下情况直接报错：没有能整除 4 kb 的分辨率（例如只有 5 kb 和 10 kb；不插值）；染色体长度与 `chrom_sizes` 不符；深度低于目标；两行对同一重复的说法不一致；重复是合并样本。

## 运行

```bash
python scripts/multispecies_background.py check first_scope                 # 只看计划
config/dsub_submit_multispecies_background.sh --dry-run first_scope         # 全部命令和最坏核时
config/dsub_submit_multispecies_background.sh --submit first_scope          # 审查通过以后
```

提交前要先把改动提交到 git，输出目录不能已经存在。每个重复一个作业，每一对一个作业，然后是 `final` 和 `report`；前面的作业成功，后面的才开始。

## 第二批

`second_scope` 的清单是 `config/multispecies_pairs_second.tsv`：第一批的全部行，加 6 对新数据。

| 配对 | 基因组版本 | 计算的染色体 | 长度（Mb） | `independence_group` |
|---|---|---|---|---|
| `Arabidopsis_WT_bio1_vs_bio2` | TAIR10 | 全部 5 条 | 119.1 | `Arabidopsis_WT_GSE160412` |
| `mESC_Bonev_bio1_vs_bio2` | mm10 | chr12 | 120.1 | `mouse_ES_NPC_Bonev` |
| `NPC_Bonev_bio1_vs_bio3` | mm10 | chr12 | 120.1 | `mouse_ES_NPC_Bonev` |
| `mESC_F123_Kubo_bio1_vs_bio2` | mm10 | chr12 | 120.1 | `mouse_F123` |
| `mouse_P0_heart_bio2_vs_bio3` | mm10 | chr12 | 120.1 | `mouse_P0_heart` |
| `H1_DE_bio1_vs_bio2` | hg38 | chr12 | 133.3 | `H1` |

- 染色体按长度选，接近 HC04_A01 的 119.5 Mb。人类沿用第一批的 chr12。
- `independence_group` 按材料定：同一细胞系或同一来源的材料算一组，实验室不同但细胞系也不同的不合并。Bonev 的干细胞和神经前体细胞来自同一研究，是否同一细胞系没有核实，所以保守地合成一组。
- 第一批的两对人类数据也在里面，这样最后的背景池含全部物种，能与第一批比较。`finished` 只支持棉花，所以它们要重算。
- HFFc6 和 HCT116 改用原始的 `.pairs.gz`，过滤规则与其他数据相同，所以它们的结果会与第一批略有不同。HCT116 的 bio1 由 3 个文库的文件合成，bio2 由 4 个。
- `leave_out` 列出这次不算的配对，现在只有 F123：它的一个重复每 Mb 只有 138.0 K 个 cis 接触，MAPQ 过滤后可能低于目标 130.6 K。

拟南芥每个尺度的窗口总数与 HC04_A01 接近（w25 为 5,949 比 5,974，w125 为 1,182 比 1,193），但分在 5 条染色体上，最短的 4 号染色体在 w125 只有 184 个。染色体末端被截短的窗口（不短于半个窗口）因此从 2 到 3 个增加到 10 到 15 个，在 w125 占 1.2%。窗口过滤的百分位在每条染色体内部计算，所以每条染色体各去掉约 10%，短染色体的阈值由较少的窗口决定。

先用一个重复检验真实导入，两个文件都下载完以后运行：

```bash
config/dsub_submit_multispecies_background.sh --sample import_test Arabidopsis_WT_bio1
```

`--sample` 只接受计划里写了 `test: true` 的运行，同一个重复只能提交一次；失败后用 `--resubmit`。测试的输出目录与正式运行分开，所以不会挡住 `--submit second_scope`，也不会混进去。

全部下载完以后，用一个作业核对 MD5：

```bash
config/dsub_submit_multispecies_background.sh --md5 second_scope
```

它在单独的目录 `outputs/multispecies_bg_second_scope_md5` 里运行，8 个文件同时算，结果在 `md5.tsv`，每个文件一行：`OK`、`FAILED` 或 `NO_EXPECTED_MD5`。期望值取自两份下载清单。GEO 没有给拟南芥两个文件的 MD5，所以它们只能是 `NO_EXPECTED_MD5`，也就是只核对了大小。大小不符的文件不再读，直接记 `FAILED`。有 `FAILED` 时作业也失败；重查前把这个目录改名移开。导入本身只核对大小。

## 时间上限、环境和重投

| 作业 | 核 | 上限（秒） | 依据 |
|---|---|---|---|
| 每个重复 `sample_*`，`cool` 或 `mcool` | 2 | 1200 | 第一批实测 404 到 435 秒，内存 3.2 GB |
| 每个重复 `sample_*`，`pairs` 或 `validpairs` | 2 | 每 GB 240，至少 1800 | **没有测过**；30 GB 是 7200 秒 |
| 每个重复 `sample_*`，`hic` | 2 | 2700 | 没有测过 |
| 每一对 `pair_*` | 4 | 900 | 第一批实测 234 和 266 秒 |
| `final` | 8 | 3600 | 没有在真实规模上测过 |
| `report` | 8 | 1800 | 同上 |
| `md5` | 8 | 3600 | 没有测过；共 270 GB |

最坏情况：第一批 16.7 核时，第二批 56.0 核时，`--dry-run` 的最后一行会打印。GB 指 10⁹ 字节的压缩文件，一个重复有几个文件时取总和。每 GB 的秒数是 `config/multispecies_background.yaml` 里的 `sample_seconds.text_per_gb`，`import_test` 跑完后按实测速度改。每核 5 GB 内存，所以 `sample` 的内存上限是 10 GB；`.hic` 和 pairs 的真实大文件没有测过。

每个作业用 `env -i` 开始，只保留脚本里列出的变量，所以 `hictk` 和 joblib 的工作进程也不受登录环境影响。

作业失败或超时后，调度系统会把等它的作业也标为 FAILED，其他作业照常运行。用 `djob 作业号` 确认已经结束，看日志，再从输出目录里的代码副本重投：

```bash
cd /share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/outputs/multispecies_bg_first_scope
cat logs/dsub/submitted.tsv         # 作业号、作业名、依赖
bash code/config/dsub_submit_multispecies_background.sh --resubmit first_scope 5400 sample_HFFc6_bio1
```

5400 是所列作业的新上限（秒）。等它们的作业会自动一起重投，用原来的上限；其他作业不动。

- 有几个作业失败时，一次写全作业名；否则新作业会依赖一个已经失败的旧作业，马上又失败。
- 做完的步骤保留：深度记录已写好的重复不再导入，Snakemake 只补没完成的文件。
- 如果日志写 `output already exists`，说明上次恰好在发布抽稀结果时被杀。把 `groups/版本/raw/重复` 和 `groups/版本/balanced/重复` 改名移开，再重投。
- 如果原因是代码错误，不能重投：代码副本固定在提交时的版本。改好并提交 git 后，换一个输出目录重新 `--submit`。
- 旧作业号太久以后可能被调度系统清掉，那时依赖会不会被接受没有测过。

## 处理步骤和选择

**深度。** 目标是每 Mb 130,594.8 个 cis 接触，等于棉花全基因组 300M。每个基因组的目标是这个密度乘以 `chrom_sizes` 的总长，人类是 403,312,127。先数全基因组的 cis 接触，算出保留概率，再对要计算的染色体抽稀。目标数、实际数和来源文件的大小与时间记录在 `groups/版本/import/重复.json`。

**窗口。** 尺度、步长、过滤和指标代码与棉花相同：4 kb，25、50、75、100、125 个 bin。

**后端。** 新物种用快速缺口质控、快速滑动窗口和 banded 绝缘分数（`docs/perf-accel/usage.md`）。原来的 CWorld 对一个 120 Mb 的样本要 19 小时，不可行。该文档要求换染色体后重新比较，所以测试用人类 12 号染色体着丝粒旁的 5.5 Mb 比较两种后端：窗口表逐字节相同，绝缘分数相对误差不超过 1e-6。棉花直接链接已完成的结果，保持原来的后端；两种后端分在不同目录，不混放。

**缺口和不可比对区。** 每个样本从自己的平衡矩阵里找缺口，百分位在每条染色体内部计算；不用 L128 的缺口文件，也不需要外部注释。理由是同一规则能用于任何基因组，而且与棉花背景的处理一致。代价是这样找到的是“没有接触的区域”，不是“组装缺口”；重复序列造成的低覆盖区仍按原有的窗口过滤处理。

**留一法。** 共用一个重复、`independence_group` 相同，或在 `config/benchmark_sample_units.tsv` 里属于同一材料的配对，都合成一个单元。给一对打分时，去掉整个单元。

**物种平衡。** 规则只有一条：棉花全部进入；其他物种的每一对，在每个尺度上最多贡献 W × min(1, 棉花对数 / 该物种对数) 个完整窗口，W 是棉花每对完整窗口数的中位数。超出时沿基因组等间隔取。理由：

- 每一对提供的序列量相当，长染色体或大基因组不占便宜；
- 任何一个物种的总量不超过棉花，对数多也不行；
- 棉花部分一行不变，只用棉花时与 `drop10_h1410` 完全相同；
- 只限制背景，被打分的窗口从不抽取。

它限制的是单个物种，不限制所有外来物种的合计。物种多了以后，合计可以超过棉花。近邻的实际组成在 `summary/neighbour_composition.tsv` 里，要看这张表，不能只看池子的比例。

**位点水平的 FDR。** 与窗口背景分开。每个棉花对输出两份：`locus/cotton_only` 只用其他棉花对作零分布，`locus/all_species` 用所有其他对。两份的候选位点相同，都来自多物种窗口背景，只有零分布不同。程序不作选择。没有方向的位点（`delta_bs` 缺失）不进入位点统计。

## 结果

都在输出目录的 `summary/` 下，位点结果在 `locus/`。

| 文件 | 内容 |
|---|---|
| `comparison.tsv` | 21 对棉花：p<=0.05、p<=0.001 的比例和覆盖率的中位数、标准差、最大值，与 `hc04_a01_d300m_drop10_h1410_r2` 并列 |
| `reference_pair_shares.tsv`、`reference_pair_coverage.tsv` | 同上，逐对 |
| `hg38_shares.tsv`、`hg38_coverage.tsv` | 其他物种自己的配对 |
| `background_windows.tsv` | 每对、每个尺度的背景窗口数；不到 50,000 的标为 `diagnostic only` |
| `pool_composition.tsv` | 每对进入背景池前后的窗口数 |
| `neighbour_composition.tsv` | K 个近邻里各物种的比例，以及它与池中比例之比 |

近邻由 KNN 步骤的同一组函数重新找出，并用它们重算第一个指标的 p 值；与流程的 p 值不同就报错。

## 预计会看到的限制

- **第一批数据不会让大尺度达到 50,000 个窗口。** 21 对棉花的背景池在 w25、w50、w75、w100、w125 有 104,326、51,844、34,234、25,316、19,528 行。打分时去掉自己这一对，w50 只剩约 49,400 行，还不到标准。加 2 对人类后，按每对的平均数估计，w50 约 54,000 行，刚过标准；后三个尺度约 36,000、26,500 和 20,500 行，仍只能作诊断。
- 2 对人类只占背景池约 9%。它们对结果影响小，不等于跨物种背景合适；合适与否要看近邻组成和人类配对自己的比例。
- 人类 12 号染色体不能代表整个人类基因组，两对都是培养细胞系。

## 全基因组

其他物种把 `chroms` 改成 `all` 即可。棉花的已完成结果只有 HC04_A01；全基因组时，棉花的行要改成 `cool` 格式，用 `{chrom}` 指向每条染色体的原始文件，此时也改用快速后端，不再有 `comparison.tsv`。这条路径没有用真实数据跑过，时间上限也要重新定。
