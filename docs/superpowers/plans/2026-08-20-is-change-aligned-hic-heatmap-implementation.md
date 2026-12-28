# IS-change Aligned Hi-C Heatmap Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 在每张 IS-change 诊断图顶部添加样本 A、样本 B 的 Hi-C 接触热图，使两个热图与现有十条多尺度 IS 曲线严格共享同一段基因组 x 坐标，并保留候选 IS-change 事件的点状/区段状标记。

**Architecture:** 将“区域展示坐标”“按染色体定位 cooler”“局部平衡接触矩阵读取与掩码”“共享色标计算”拆为可直接测试的绘图数据辅助函数。主程序在进入逐区域绘图前只打开一次两个样本的 cooler 映射；每个区域随后构建包含 2 个热图面板和 10 个 IS 面板的单一 Matplotlib Figure，并继续沿用原子的临时 PNG 替换方式写出结果。

**Tech Stack:** Python 3、cooler、NumPy、Pandas、Matplotlib、pytest、Snakemake、Donau `dsub`。

## Global Constraints

- 只读取每条染色体的 `*_iced.cool`；接触矩阵必须使用 `balance=True` 后的值并做 `log1p` 变换。
- 每个区域展示范围继续使用现有逻辑：候选区域两侧各扩展配置中的 300 kb context，并按 4 kb resolution 向外取整。
- 顶部两个面板均为该范围的完整、对称 cis 接触矩阵；不添加差异热图，也不改变 IS-change 调用、排名、候选表或 manifest 的列结构。
- 两个热图的颜色归一化必须相同：`vmin=0`，`vmax` 为两个矩阵全部有限 `log1p` 值合并后的第 99.5 百分位数；使用同一个顺序色图和一个共享色条。
- 平衡后产生的 `NaN`、`Inf` 或与不可用 bin 相连的矩阵单元必须保留为掩码，并在热图中显示为浅灰色；绝不能把它们填为 0。
- 点状事件在热图上画红色纵线和横线；区段状事件在热图上画半透明红色纵带和横带。现有 IS 面板的事件标记保持不变。
- 两个热图和全部十个 IS 面板的 `xlim` 必须完全一致；只有最下方 IS 面板显示 x 轴刻度标签。
- 缺少目标染色体 cooler、区域越界、矩阵全为空或存在有限负接触值时，应在写文件前以清晰错误终止，且不得覆盖已有 PNG。
- 所有测试、真实数据回放和图像生成都通过 Donau `dsub` 计算节点执行；不得在登录节点运行 pytest 或真实数据绘图。
- 工作树存在用户未提交的更改时，只暂存本计划涉及的文件，绝不清理或覆盖无关改动。

---

## File Structure

```text
scripts/
└── plot_is_change_loci.py              # 新增 cooler 映射、矩阵读取、共享色标和 12 面板图构建

test/is_change/
├── test_plot_is_change_loci.py         # 合成 cooler 单元/渲染/原子失败测试
├── run_is_change_tests.dsub            # 继续作为 pytest 的 Donau 提交入口（无需改动）
└── run_is_change_a05_heatmap.dsub      # 新增：H1398/L134 的 A05 参考区域计算节点回放

docs/superpowers/
├── specs/2026-08-20-is-change-aligned-hic-heatmap-design.md
└── plans/2026-08-20-is-change-aligned-hic-heatmap-implementation.md
```

## Task 1: 建立可测试的区域、cooler 与接触矩阵数据层

**Files:**

- Modify: `scripts/plot_is_change_loci.py`
- Modify: `test/is_change/test_plot_is_change_loci.py`

- [ ] **Step 1: 先为尚不存在的接口写失败测试。**

  在 `test/is_change/test_plot_is_change_loci.py` 的现有 fixture 旁补充一个带非对角 contacts 的 4 kb synthetic cooler 写入辅助函数。两个样本应在相同 bin 网格上写入不同的近对角信号，并在样本 A 的一个 bin 写入 `weight=np.nan`，以便平衡矩阵自然产生不可用行/列。

  在测试模块顶部加入 `sys.path.insert(0, str(REPO / "scripts"))`、`import matplotlib.pyplot as plt` 和 `import plot_is_change_loci as plotter`，使测试直接调用绘图数据层而不是复制其逻辑。再加入两个仅供测试使用的确定性 helper：

  ```python
  def settings_from_config(path):
      config = yaml.safe_load(path.read_text())
      return plotter.parse_is_change_settings(
          config, plotter.parse_cworld_is_settings(config)
      )


  def region_row(start=320_000, end=324_000):
      return pd.Series(
          {"region_id": 1, "chrom": "chr1", "region_start": start, "region_end": end}
      )
  ```

  将现有 `write_tracks(root)` 扩展为 `write_tracks(root, nan_weight_bin=None)`：保留当前两份十尺度 IS TSV；创建 bins 后，若 `nan_weight_bin` 非空，则将对应 `weight` 设为 `np.nan`；将当前只含对角线的 `pixels` 改成每个 bin 的对角线 `count=20` 和相邻 bin 对 `count=10`。该函数应返回：

  ```python
  return {
      "is_a": root / "is_a.tsv", "is_b": root / "is_b.tsv",
      "cool_a": root / "a.cool", "cool_b": root / "b.cool",
  }
  ```

  添加以下三个测试：

  ```python
  def test_plot_interval_is_4kb_aligned_and_shared_by_all_panels(tmp_path):
      settings = settings_from_config(write_config(tmp_path))
      region = region_row()

      start, end = plotter.plot_interval(region, settings)

      assert start == 20_000
      assert end == 624_000
      assert (start % 4_000, end % 4_000) == (0, 0)


  def test_balanced_contact_matrix_masks_unavailable_bins_and_uses_log1p(tmp_path):
      paths = write_tracks(tmp_path, nan_weight_bin=10)
      coolers = plotter.open_coolers_by_chrom([str(paths["cool_a"])], "sample A")

      matrix = plotter.load_log_contact_matrix(coolers, "chr1", 0, 640_000, "sample A")

      assert np.ma.isMaskedArray(matrix)
      assert np.ma.getmaskarray(matrix)[10].all()
      assert float(matrix.max()) == pytest.approx(np.log1p(20.0))


  def test_shared_contact_norm_uses_pooled_finite_995_percentile():
      matrix_a = np.ma.masked_array([[0.0, 1.0], [2.0, np.nan]], mask=[[False, False], [False, True]])
      matrix_b = np.ma.masked_array([[3.0, 4.0], [5.0, 6.0]])

      norm = plotter.shared_contact_norm(matrix_a, matrix_b)

      assert norm.vmin == 0.0
      assert norm.vmax == pytest.approx(np.percentile([0, 1, 2, 3, 4, 5, 6], 99.5))


  def test_balanced_contact_matrix_rejects_interval_beyond_chromosome(tmp_path):
      paths = write_tracks(tmp_path)
      coolers = plotter.open_coolers_by_chrom([str(paths["cool_a"])], "sample A")

      with pytest.raises(ValueError, match="invalid plotting interval"):
          plotter.load_log_contact_matrix(coolers, "chr1", 0, 644_000, "sample A")
  ```

  `region_row` 直接模拟主程序从 candidate TSV 选出的 `pandas.Series`，因为生产代码当前以 `region.region_start`、`region.region_end` 和 `region.chrom` 访问该对象；不新增 `Region` 类。

- [ ] **Step 2: 在计算节点提交红灯测试。**

  提交完整 IS-change pytest 集合：

  ```bash
  dsub -s test/is_change/run_is_change_tests.dsub
  ```

  从 `dsub` 输出记录 job ID，并使用 `djob -ll JOB_ID` 等待结束。预期该作业失败，失败信息应指向尚未定义的 `plot_interval`、`open_coolers_by_chrom`、`load_log_contact_matrix` 或 `shared_contact_norm`，而不是环境、导入路径或调度资源问题。

- [ ] **Step 3: 在生产脚本中实现小而独立的数据接口。**

  在 `scripts/plot_is_change_loci.py` 的现有 settings/数据读取辅助函数之后新增以下接口；不要在逐区域循环内打开 cooler。

  ```python
  CONTACT_VMAX_PERCENTILE = 99.5


  def plot_interval(region: pd.Series, settings: ISChangeSettings) -> tuple[int, int]:
      """Return the common, resolution-aligned genomic extent for one region."""
      resolution = settings.resolution_bp
      context = settings.context_bp
      start = max(0, ((int(region.region_start) - context) // resolution) * resolution)
      end = ((int(region.region_end) + context + resolution - 1) // resolution) * resolution
      return start, end


  def open_coolers_by_chrom(paths: Sequence[str], sample_label: str) -> dict[str, cooler.Cooler]:
      """Open each supplied iced cooler once and index it by the chromosomes it contains."""
      by_chrom: dict[str, cooler.Cooler] = {}
      for path in paths:
          handle = cooler.Cooler(path)
          for chrom in handle.chromnames:
              if chrom in by_chrom:
                  raise ValueError(f"{sample_label}: duplicate cooler for chromosome {chrom}")
              by_chrom[chrom] = handle
      if not by_chrom:
          raise ValueError(f"{sample_label}: no chromosomes found in supplied coolers")
      return by_chrom


  def load_log_contact_matrix(
      coolers_by_chrom: Mapping[str, cooler.Cooler],
      chrom: str,
      start: int,
      end: int,
      sample_label: str,
  ) -> np.ma.MaskedArray:
      """Fetch one balanced cis matrix, retaining unavailable values as a mask."""
      if chrom not in coolers_by_chrom:
          raise ValueError(f"{sample_label}: no iced cooler is available for {chrom}")
      handle = coolers_by_chrom[chrom]
      if start < 0 or end <= start or end > int(handle.chromsizes[chrom]):
          raise ValueError(f"{sample_label}: invalid plotting interval {chrom}:{start}-{end}")
      raw = np.asarray(handle.matrix(balance=True).fetch(f"{chrom}:{start}-{end}"))
      finite = np.isfinite(raw)
      if np.any(raw[finite] < 0):
          raise ValueError(f"{sample_label}: balanced contacts contain finite negative values in {chrom}:{start}-{end}")
      if not finite.any():
          raise ValueError(f"{sample_label}: no finite balanced contacts in {chrom}:{start}-{end}")
      transformed = np.zeros(raw.shape, dtype=float)
      transformed[finite] = np.log1p(raw[finite])
      return np.ma.masked_array(transformed, mask=~finite)


  def shared_contact_norm(matrix_a: np.ma.MaskedArray, matrix_b: np.ma.MaskedArray) -> Normalize:
      """Create the single linear colour normalisation used by both heatmaps."""
      values = np.concatenate((matrix_a.compressed(), matrix_b.compressed()))
      if values.size == 0:
          raise ValueError("No finite balanced contacts are available for either sample")
      vmax = float(np.percentile(values, CONTACT_VMAX_PERCENTILE))
      if not np.isfinite(vmax) or vmax <= 0.0:
          raise ValueError("Shared Hi-C colour scale has no positive finite range")
      return Normalize(vmin=0.0, vmax=vmax, clip=True)
  ```

  Import `Mapping` and `Sequence` from `typing`, import `Normalize` from `matplotlib.colors`, import `Axes`, `Figure`, and `AxesImage` from their Matplotlib modules, and import `cooler`. Keep the existing `ISChangeSettings` type; regions remain the `pandas.Series` rows already selected by `main`.

- [ ] **Step 4: Remove duplicated display-range arithmetic.**

  Replace the local `start`/`end` calculation inside `scale_plot_frame` (or its immediate plotting caller) with `plot_interval(region, settings)`. This makes the existing IS traces and the future contact matrices depend on exactly one coordinate calculation.

- [ ] **Step 5: Run the green test set through Donau and inspect the concrete success result.**

  ```bash
  dsub -s test/is_change/run_is_change_tests.dsub
  ```

  Wait for the returned job with `djob -ll JOB_ID`. Expected result: the job exits successfully and its log ends in a pytest summary reporting all tests passed, including the four new contact-data tests.

- [ ] **Step 6: Commit the completed data-layer change only.**

  ```bash
  git add scripts/plot_is_change_loci.py test/is_change/test_plot_is_change_loci.py
  git commit -m "test: cover aligned contact heatmap data"
  ```

## Task 2: 渲染 2 个共享坐标热图与 10 条 IS 曲线，并保护原子输出

**Files:**

- Modify: `scripts/plot_is_change_loci.py`
- Modify: `test/is_change/test_plot_is_change_loci.py`

- [ ] **Step 1: 写热图布局、注释和失败保护的失败测试。**

  用 Task 1 的 synthetic coolers 和现有 tracks/primary-region fixture 增加以下测试。把 Figure 构建与写 PNG 分离后，测试可以直接检查 Matplotlib 对象，而不用读取像素。

  ```python
  def plot_inputs(tmp_path, events):
      config = write_config(tmp_path)
      paths = write_tracks(tmp_path, nan_weight_bin=10)
      settings = settings_from_config(config)
      return {
          "region": region_row(),
          "events": events,
          "track_a": plotter.read_track(paths["is_a"], settings),
          "track_b": plotter.read_track(paths["is_b"], settings),
          "bins_a": plotter.read_balanced_bins([str(paths["cool_a"])], settings.resolution_bp),
          "bins_b": plotter.read_balanced_bins([str(paths["cool_b"])], settings.resolution_bp),
          "coolers_a": plotter.open_coolers_by_chrom([str(paths["cool_a"])], "H1398"),
          "coolers_b": plotter.open_coolers_by_chrom([str(paths["cool_b"])], "L134"),
          "settings": settings,
      }


  def test_region_figure_places_two_aligned_contact_heatmaps_above_is_tracks(tmp_path):
      events = pd.DataFrame([{
          "event_start": 320_000, "event_end": 324_000, "summit": 320_000,
          "is_change_type": "transition",
      }])
      inputs = plot_inputs(tmp_path, events)
      figure, heatmap_axes, is_axes = plotter.build_region_figure(
          **inputs, sample_a="H1398", sample_b="L134"
      )

      start, end = plotter.plot_interval(inputs["region"], inputs["settings"])
      assert len(heatmap_axes) == 2
      assert len(is_axes) == 10
      assert all(axis.get_xlim() == (start, end) for axis in (*heatmap_axes, *is_axes))
      assert all(tuple(axis.images[0].get_extent()) == (start, end, end, start) for axis in heatmap_axes)
      assert heatmap_axes[0].images[0].norm.vmax == heatmap_axes[1].images[0].norm.vmax
      assert "H1398" in heatmap_axes[0].get_ylabel()
      assert "L134" in heatmap_axes[1].get_ylabel()
      assert any(np.allclose(line.get_xdata(), [320_000, 320_000]) for line in heatmap_axes[0].lines)
      assert any(np.allclose(line.get_ydata(), [320_000, 320_000]) for line in heatmap_axes[1].lines)
      plt.close(figure)


  def test_broad_event_has_vertical_and_horizontal_heatmap_bands(tmp_path):
      events = pd.DataFrame([{
          "event_start": 320_000, "event_end": 324_000, "summit": np.nan,
          "is_change_type": "broad_shift",
      }])
      inputs = plot_inputs(tmp_path, events)
      figure, heatmap_axes, _ = plotter.build_region_figure(
          **inputs, sample_a="H1398", sample_b="L134"
      )

      assert any(patch.get_alpha() == pytest.approx(0.22) for patch in heatmap_axes[0].patches)
      assert any(patch.get_alpha() == pytest.approx(0.22) for patch in heatmap_axes[1].patches)
      plt.close(figure)


  def test_plotter_keeps_existing_png_when_target_chromosome_cooler_is_missing(tmp_path):
      events = pd.DataFrame([{
          "event_start": 320_000, "event_end": 324_000, "summit": 320_000,
          "is_change_type": "transition",
      }])
      inputs = plot_inputs(tmp_path, events)
      output = tmp_path / "plots" / "chr1_region.png"
      output.parent.mkdir()
      output.write_bytes(b"previous-valid-png")

      with pytest.raises(ValueError, match="no iced cooler is available for chr1"):
          plotter.plot_region(
              inputs["region"], inputs["events"], inputs["track_a"], inputs["track_b"],
              inputs["bins_a"], inputs["bins_b"], {}, inputs["coolers_b"], "H1398", "L134",
              inputs["settings"], output,
          )

      assert output.read_bytes() == b"previous-valid-png"
  ```

  `events` 必须保持 caller 输出当前使用的 `pandas.DataFrame` schema：`is_change_type == "broad_shift"` 为区段事件，非 broad 且 `summit` 非空为点状事件。热图 y 带通过 `axhspan` 产生，因此 broad 测试要求两个热图轴均含 `alpha=0.22` 的 band patch。若 Matplotlib 将 alpha 存在 facecolor，则断言 facecolor 的 alpha 通道为 `0.22`。

- [ ] **Step 2: 在计算节点运行红灯测试。**

  ```bash
  dsub -s test/is_change/run_is_change_tests.dsub
  ```

  等待 Donau job 完成。预期失败应来自缺少 `build_region_figure` 或当前 `plot_region` 不接受 cooler 映射，不得修改现有测试预期来掩盖失败。

- [ ] **Step 3: 添加单一 Figure 构建函数和热图绘制函数。**

  新增 `build_region_figure`，由它创建并返回 Figure、两个热图轴和十个 IS 轴；`plot_region` 只负责调用它、原子保存 PNG、关闭 Figure。采用 `GridSpec`，避免以 `tight_layout()` 挤压 colorbar：

  ```python
  CONTACT_CMAP = "magma"
  HEATMAP_HEIGHT_RATIO = 2.8
  EVENT_COLOR = "red"
  EVENT_ALPHA = 0.22


  def draw_contact_heatmap(
      axis: Axes,
      matrix: np.ma.MaskedArray,
      start: int,
      end: int,
      sample_label: str,
      norm: Normalize,
      events: pd.DataFrame,
  ) -> AxesImage:
      cmap = plt.get_cmap(CONTACT_CMAP).copy()
      cmap.set_bad("0.85")
      image = axis.imshow(
          matrix,
          extent=(start, end, end, start),
          origin="upper",
          aspect="auto",
          cmap=cmap,
          norm=norm,
          interpolation="nearest",
      )
      axis.set_ylabel(f"{sample_label}\\ncontact coordinate (bp)")
      for event in events.itertuples(index=False):
          if event.is_change_type == "broad_shift":
              axis.axvspan(event.event_start, event.event_end, color=EVENT_COLOR, alpha=EVENT_ALPHA, linewidth=0)
              axis.axhspan(event.event_start, event.event_end, color=EVENT_COLOR, alpha=EVENT_ALPHA, linewidth=0)
          elif pd.notna(event.summit):
              axis.axvline(event.summit, color=EVENT_COLOR, linewidth=1.0)
              axis.axhline(event.summit, color=EVENT_COLOR, linewidth=1.0)
      axis.set_xlim(start, end)
      axis.set_ylim(end, start)
      return image


  def build_region_figure(
      region: pd.Series,
      events: pd.DataFrame,
      track_a: pd.DataFrame,
      track_b: pd.DataFrame,
      bins_a: pd.DataFrame,
      bins_b: pd.DataFrame,
      coolers_a: Mapping[str, cooler.Cooler],
      coolers_b: Mapping[str, cooler.Cooler],
      sample_a: str,
      sample_b: str,
      settings: ISChangeSettings,
  ) -> tuple[Figure, tuple[Axes, Axes], tuple]:
      start, end = plot_interval(region, settings)
      matrix_a = load_log_contact_matrix(coolers_a, region.chrom, start, end, sample_a)
      matrix_b = load_log_contact_matrix(coolers_b, region.chrom, start, end, sample_b)
      norm = shared_contact_norm(matrix_a, matrix_b)
      figure = plt.figure(
          figsize=(13, 2.1 * len(settings.scales_bp) + 2 * HEATMAP_HEIGHT_RATIO),
          constrained_layout=True,
      )
      grid = figure.add_gridspec(
          nrows=len(settings.scales_bp) + 2,
          ncols=1,
          height_ratios=[HEATMAP_HEIGHT_RATIO, HEATMAP_HEIGHT_RATIO, *([1.0] * len(settings.scales_bp))],
      )
      heatmap_a = figure.add_subplot(grid[0, 0])
      heatmap_b = figure.add_subplot(grid[1, 0], sharex=heatmap_a)
      is_axes = tuple(figure.add_subplot(grid[index + 2, 0], sharex=heatmap_a) for index in range(len(settings.scales_bp)))
      image = draw_contact_heatmap(heatmap_a, matrix_a, start, end, sample_a, norm, events)
      draw_contact_heatmap(heatmap_b, matrix_b, start, end, sample_b, norm, events)
      figure.colorbar(image, ax=(heatmap_a, heatmap_b), label="log1p(balanced contact)")
      for axis in (heatmap_a, heatmap_b, *is_axes[:-1]):
          axis.tick_params(axis="x", labelbottom=False)
      return figure, (heatmap_a, heatmap_b), is_axes
  ```

  `draw_contact_heatmap` 与现有 IS 循环都遍历 `events.itertuples(index=False)`；事件字段固定使用 `is_change_type`、`event_start`、`event_end`、`summit`。实现时必须把当前 IS 面板的 unavailable-bin `axvspan`、候选蓝色 region span、三条曲线和事件标记原样移到 `is_axes` 循环，而不重写视觉逻辑。

- [ ] **Step 4: 将 cooler 映射和样本标签接入 `main`，但不改变 CLI 或 Snakemake 规则。**

  在 `main` 解析完既有 `--cool-a`、`--cool-b` 列表后，一次性调用：

  ```python
  coolers_a = open_coolers_by_chrom(args.cool_a, "sample A")
  coolers_b = open_coolers_by_chrom(args.cool_b, "sample B")
  sample_a = Path(args.is_a).stem.removesuffix("_IS")
  sample_b = Path(args.is_b).stem.removesuffix("_IS")
  ```

  然后把 `coolers_a`、`coolers_b`、`sample_a`、`sample_b` 传给每一次 `plot_region`。`rules/is_change.smk` 已传递同一批 iced cool 输入，因此本任务不改 Snakemake 规则、不新增 config 键、不增加命令行参数。

  在现有原子写入临时文件逻辑之前调用 `build_region_figure`。只有 Figure 完整构建成功才创建并替换临时 PNG；不论保存成功或异常，都在 `finally` 中关闭 Figure。这样缺 cooler、非法矩阵或绘图错误都不会触碰已有输出文件。

- [ ] **Step 5: 在 Donau 上运行完整测试集，确认渲染和原子失败行为。**

  ```bash
  dsub -s test/is_change/run_is_change_tests.dsub
  ```

  等待 job 完成。预期结果：pytest 全部通过；日志中没有 `UserWarning` 导致失败；新增测试确认 2 个 heatmap、10 个 IS 轴、相同 `xlim`、相同 extent、相同 `norm.vmax`、红色点状交叉标记、红色区段横纵带，以及缺 cooler 时保留原 PNG 字节。

- [ ] **Step 6: 提交绘图功能。**

  ```bash
  git add scripts/plot_is_change_loci.py test/is_change/test_plot_is_change_loci.py
  git commit -m "feat: add aligned Hi-C panels to IS plots"
  ```

## Task 3: 添加 A05 真实数据计算节点回放并完成验收

**Files:**

- Create: `test/is_change/run_is_change_a05_heatmap.dsub`

- [ ] **Step 1: 添加单区域真实数据回放脚本。**

  新建可执行文件 `test/is_change/run_is_change_a05_heatmap.dsub`，沿用 `run_is_change_realdata.dsub` 已验证的 Python、config、H1398/L134 输入和 Donau 队列设置。该脚本必须：

  1. 在共享项目目录 `tmp/is_change_a05_heatmap/` 下创建 `mktemp -d` 运行目录并生成候选和调用结果；
  2. 从候选表筛出 `HC04_A05:71,040,000-71,340,000` 与其相交的一条或多条 region，并保留表头；
  3. 对这些 A05 regions 调用现有 caller，筛出相交 primary 事件并保留表头；
  4. 调用 `scripts/plot_is_change_loci.py`，传入同一批 H1398/L134 `*_iced.cool`、A05 candidate/primary 表以及单独 `plots` 输出目录；
  5. 断言 `plots/manifest.tsv` 至少有一条数据行，且 manifest 指向的每张 PNG 均非空；
  6. 将候选数、primary 数、manifest 内容和工作目录打印到 dsub `.out`，以便人工打开 A05 图核查热图和 IS 峰/谷变化的共同坐标。

  脚本使用与现有 `run_is_change_realdata.dsub` 相同的资源和输入，并将可人工查看的图保留在共享项目目录 `tmp/is_change_a05_heatmap/`。脚本主体如下：

  ```bash
  #!/bin/bash
  #DSUB -n is_change_a05_heatmap
  #DSUB -q arm
  #DSUB -aa
  #DSUB -R 'cpu=2'
  #DSUB -o logs/cluster/is_change_a05_heatmap_%J.out
  set -euo pipefail
  export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
  ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
  MAIN_WORKTREE=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff
  PYTHON="$MAIN_WORKTREE/.snakemake/conda/59271960b794774df1c934b1e7affef8_/bin/python"
  mkdir -p "$MAIN_WORKTREE/tmp/is_change_a05_heatmap"
  OUTDIR="$(mktemp -d "$MAIN_WORKTREE/tmp/is_change_a05_heatmap/run.XXXXXX")"
  cd "$ROOT"

  "$PYTHON" scripts/build_is_change_candidates.py \
    --knn-enriched "$MAIN_WORKTREE/results/knn_empirical_pvalue/H1398_vs_L134/H1398_vs_L134_knn_enriched.tsv" \
    --meltron-merged "$MAIN_WORKTREE/results/meltron/H1398_vs_L134/H1398_vs_L134_meltron_merged.tsv" \
    --config config/config.yaml --out "$OUTDIR/candidate_regions.tsv" --log "$OUTDIR/candidates.log"

  # candidate: region_id, chrom, region_start, region_end
  awk -F '\t' 'BEGIN {OFS="\t"} NR == 1 {print; next} $2 == "HC04_A05" && $3 < 71340000 && $4 > 71040000 {print}' \
    "$OUTDIR/candidate_regions.tsv" > "$OUTDIR/a05_candidates.tsv"
  test "$(awk 'END {print NR - 1}' "$OUTDIR/a05_candidates.tsv")" -gt 0

  "$PYTHON" scripts/call_is_change_loci.py \
    --candidate-regions "$OUTDIR/a05_candidates.tsv" \
    --is-a "$MAIN_WORKTREE/results/IS/H1398/H1398_IS.tsv" \
    --is-b "$MAIN_WORKTREE/results/IS/L134/L134_IS.tsv" \
    --cool-a "$MAIN_WORKTREE"/results/balanced/H1398/*_iced.cool \
    --cool-b "$MAIN_WORKTREE"/results/balanced/L134/*_iced.cool \
    --config config/config.yaml \
    --out-primary "$OUTDIR/a05_primary.tsv" \
    --out-preliminary "$OUTDIR/a05_preliminary.tsv" \
    --out-masked "$OUTDIR/a05_masked.bed" \
    --log "$OUTDIR/a05_caller.log"
  test "$(awk 'END {print NR - 1}' "$OUTDIR/a05_primary.tsv")" -gt 0

  "$PYTHON" scripts/plot_is_change_loci.py \
    --primary "$OUTDIR/a05_primary.tsv" \
    --candidate-regions "$OUTDIR/a05_candidates.tsv" \
    --is-a "$MAIN_WORKTREE/results/IS/H1398/H1398_IS.tsv" \
    --is-b "$MAIN_WORKTREE/results/IS/L134/L134_IS.tsv" \
    --cool-a "$MAIN_WORKTREE"/results/balanced/H1398/*_iced.cool \
    --cool-b "$MAIN_WORKTREE"/results/balanced/L134/*_iced.cool \
    --config config/config.yaml --outdir "$OUTDIR/plots" --manifest "$OUTDIR/plots/manifest.tsv"

  test "$(awk 'END {print NR - 1}' "$OUTDIR/plots/manifest.tsv")" -gt 0
  awk -F '\t' 'NR > 1 {print $3}' "$OUTDIR/plots/manifest.tsv" | while read -r png; do test -s "$png"; done
  printf 'A05 candidate rows: '; awk 'END {print NR - 1}' "$OUTDIR/a05_candidates.tsv"
  printf 'A05 primary rows: '; awk 'END {print NR - 1}' "$OUTDIR/a05_primary.tsv"
  cat "$OUTDIR/plots/manifest.tsv"
  printf 'A05 output directory: %s\n' "$OUTDIR"
  ```

  半开区间筛选为 `$2 == "HC04_A05" && $3 < 71340000 && $4 > 71040000`：candidate 的列为 `region_id, chrom, region_start, region_end`；caller 对这些 A05 candidates 直接产生 `a05_primary.tsv`，其前四列为 `region_id, chrom, event_start, event_end`。若未来生产 schema 改变，应先改 caller 与绘图器的 schema 测试，再更新此回放脚本。

- [ ] **Step 2: 在 Donau 执行真实 A05 回放。**

  ```bash
  chmod +x test/is_change/run_is_change_a05_heatmap.dsub
  dsub -s test/is_change/run_is_change_a05_heatmap.dsub
  ```

  等待 job 结束。预期结果：job 成功；`.out` 含有至少一个 A05 candidate、至少一个 A05 primary event 和非空 manifest；每个 manifest PNG 路径存在。若没有 primary event，停止并先根据输出的 candidates/primary 表检查范围筛选和 caller 参数，不能把“没有 A05 primary”静默视为通过。

- [ ] **Step 3: 对 A05 图进行人工坐标验收。**

  用 job 输出的 manifest 路径查看生成图，确认以下所有项目：

  - 两个热图都位于最上方，并且显示完整对称接触矩阵；
  - H1398 与 L134 两张热图使用同一个色条范围；
  - 横轴区域覆盖参考区间 `HC04_A05:71.040–71.340 Mb`，且热图 x 坐标、十条 IS 曲线 x 坐标与候选/事件标记对齐；
  - IS 峰和谷的异常变化位置能够与上下对应接触图的局部结构差异进行并行判断；
  - 灰色单元只出现在不可用 contact bin，而不是被误画成低接触的 0 值。

  这一步仅验收视觉和坐标一致性，不以 A05 的事件类型、TAD 边界注释或显著性作为通过条件。

- [ ] **Step 4: 提交真实数据回放入口。**

  ```bash
  git add test/is_change/run_is_change_a05_heatmap.dsub
  git commit -m "test: add A05 heatmap replay"
  ```

## Final Verification Checklist

- [ ] `git diff --check` 没有空白错误。
- [ ] `dsub -s test/is_change/run_is_change_tests.dsub` 在 Donau 计算节点通过，日志显示全部 pytest 通过。
- [ ] `dsub -s test/is_change/run_is_change_a05_heatmap.dsub` 在 Donau 计算节点通过，并在输出中给出非空 A05 manifest。
- [ ] A05 图中两个顶层热图与十条 IS 曲线共享完全相同的基因组 x 范围，两个热图共享 `vmin=0` 和 pooled P99.5 `vmax`。
- [ ] 所有失败路径在替换临时 PNG 前发生，不会覆盖已有诊断图。
- [ ] `git status --short` 只包含计划之外用户原有的未提交文件；本功能的三个提交均只包含本计划列出的文件。
