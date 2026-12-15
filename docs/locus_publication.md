# 位点热图与分类占比

常规工作流和 `Snakefile.locus_heatmap` 共用设置。样本 A、B 分别按以下顺序取显示名。

1. 比较对中的 `short_name_a`、`short_name_b`，可单独指定一侧。
2. `locus_heatmap.labels` 下以比较名为键的双元素列表，顺序为 A、B。
3. 配置项 `manifest` 指向的 TSV 中，按 `sample_id` 查找，优先采用 `short_name`，为空则用 `name`。
4. 如果没有短名，使用原始样本 ID 并打印警告。

显示名必须为非空单行文本，去除首尾空格后两侧不可同名。比较对的 `name` 仍用于标识比较。文件名、样本 ID 和 B − A 方向保持不变。IS 横轴中间显示染色体名，两端以 kb 标注坐标。虚线指向实际位点。

位点图默认只输出 PDF，批次表的 `png` 列留空。旧配置显式指定 `formats: [png]` 或 `formats: [png, pdf]` 时仍按原配置输出位点图。汇总图固定为 PDF。重跑请指定新的输出目录，避免原有清理规则移除旧图。

工作流将位点图存放在 `locus_heatmaps/<point_state>/<batch_id>/`，仅为实际出现的 `gained_in_B`、`lost_in_B`、`strengthened_in_B`、`weakened_in_B`、`shifted_in_B` 建立目录。`boundary_in_both` 表示两侧均有边界但未归类，保留在两个汇总分母中，不进入五类出图批次。`not_at_boundary` 只进入全量统计。

单独运行 `render_locus_heatmap_example.py` 时，可按坐标和编号明确指定一个原始 primary 位点进行检查。此时沿用独立示例目录下的 `b0000/` 路径，保留原始分类，不创建新的分类目录。

locus_summary/point_state_donuts.pdf 和 point_state_counts.tsv 在绘图筛选前统计 primary 行。all_primary 包括不在边界处的差异位点。boundary_primary 只剔除 not_at_boundary。两个分母都不包括 preliminary，也都不代表全基因组 TAD 总量。分母为零时比例为空。同一边界可对应多个位点。gained_in_B 与 lost_in_B 仅代表 B 相对 A 的边界新增和丢失，不能单独证明 TAD 分裂或融合。
