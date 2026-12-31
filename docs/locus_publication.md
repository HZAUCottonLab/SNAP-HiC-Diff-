# 位点热图与分类占比

常规工作流和 `Snakefile.locus_heatmap` 共用设置。样本 A、B 分别按以下顺序取显示名。

1. 比较对中的 `short_name_a`、`short_name_b`，可单独指定一侧。
2. `locus_heatmap.labels` 下以比较名为键的双元素列表，顺序为 A、B。
3. 配置项 `manifest` 指向的 TSV 中，按 `sample_id` 查找，优先采用 `short_name`，为空则用 `name`。
4. 如果没有短名，使用原始样本 ID 并打印警告。

显示名必须为非空单行文本，去除首尾空格后两侧不可同名。比较对的 `name` 仍用于标识比较。文件名、样本 ID 和 B − A 方向保持不变。IS 横轴中间显示染色体名，两端以 kb 标注坐标。虚线指向实际位点。

位点图默认只输出 PDF，批次表的 `png` 列留空。旧配置显式指定 `formats: [png]` 或 `formats: [png, pdf]` 时仍按原配置输出位点图。汇总图固定为 PDF。重跑请指定新的输出目录，避免原有清理规则移除旧图。

工作流将位点图存放在 `locus_heatmaps/<point_state>/<batch_id>/`，仅为实际出现的 `gained_in_B`、`lost_in_B`、`strengthened_in_B`、`weakened_in_B`、`shifted_in_B` 建立目录；`shifted_in_B` 只见于 v1 旧表。`boundary_in_both` 表示两侧均有边界但未归类，保留在两个汇总分母中，不进入五类出图批次。`not_at_boundary` 只进入全量统计。

单独运行 `render_locus_heatmap_example.py` 时，可按坐标和编号明确指定一个原始 primary 位点进行检查。此时沿用独立示例目录下的 `b0000/` 路径，保留原始分类，不创建新的分类目录。

locus_summary/point_state_donuts.pdf 和 point_state_counts.tsv 在绘图筛选前统计 primary 行。all_primary 包括不在边界处的差异位点。boundary_primary 只剔除 not_at_boundary。两个分母都不包括 preliminary，也都不代表全基因组 TAD 总量。分母为零时比例为空。同一边界可对应多个位点。gained_in_B 与 lost_in_B 仅代表 B 相对 A 的边界新增和丢失，不能单独证明 TAD 分裂或融合。

## 边界新增与丢失的聚合图

`locus_summary/split_fusion_aggregate.pdf` 按 `filtered_loci.tsv` 的 `gained_in_B` 和 `lost_in_B` 两组作图。每个保留的 primary 位点贡献一次，不抽样、不按边界去重。新增与丢失是分裂与融合的候选信号，仅凭边界变化不能断定发生了完整 TAD 分裂或融合。该图以点为中心，不对整个域做拉伸或缩放。

`locus_heatmap.aggregate_half_width_bp` 默认 200000，须为分辨率的正整数倍。以 `point_bp` 所在 bin 为偏移零，4 kb 分辨率下左右各 50 个 bin，中心计入后边长 101。图中 A、B 使用同一对称色标，B − A 使用独立对称色标。IS 窗口沿用 `is_window_bp`，默认 32000。建议安装 Noto Sans CJK SC 以显示中英文说明，无中文字体时保留英文说明。

对每个样本使用原始 ln(O/E) 中实际存储的有限值，保留显式零值。没有存储的像素、非有限值、短缺口和长缺口涉及的行列、染色体外和末端不足一个 bin 的部分均不计入均值。没有做缺口插值，也没有额外套用单个位点热图的对角线显示遮罩。IS 曲线同样跳过缺口和越界的 bin。A、B 分别按像素或位置求有效位点均值。差值只对同一个位点同一个像素的双方有效值先相减再平均，覆盖不一致时可能与两幅均值图相减不同。

`locus_summary/split_fusion_aggregate_stats.tsv` 每组一行。各字段含义如下。

| 字段 | 定义 |
| --- | --- |
| `boundary_primary_n`、`n`、`filtered_out_n` | 同一方向筛选前的 primary 数、筛选后数和两者之差 |
| `truncated_n`、`truncated_a/b` | 任一样本或指定样本因染色体端点造成窗口截断的位点数。截断位点仍可贡献有效部分 |
| `valid_loci_*`、`all_nan_loci_*` | 至少一个有限像素的位点数和无有限像素的位点数 |
| `finite_observations_*`、`covered_pixels_*` | 跨位点的有限观测总数和聚合后有覆盖的像素数 |
| `center_3x3_valid_loci_*`、`center_3x3_pixels_*`、`center_3x3_mean_*` | 中心有贡献的位点数、中心有效像素数及聚合图中心 3 × 3 中有效像素的等权平均。无有效值时均值留空 |
| `is_valid_loci_*`、`is_finite_observations_*` | 至少贡献一个 IS 值的位点数和有效 IS 观测总数 |

每个比较的 `logs/locus_heatmap/aggregate.log` 记录两组位点数和耗时。若筛选依据包含 IS 差异，筛选后均值不能当作独立验证。
