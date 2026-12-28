# 3DNetMod 全基因组双臂性能基准 实施计划

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 在 L128 全基因组 4 kb raw 上，用同一输入、同一数值环境、同一执行框架，测出原始 3DNetMod（R）与分染色体 Snakemake 版（N）的完成时间、核效率、内存与 I/O 成本。

**Architecture:** 两臂共用现有 `benchmark_3dnetmod_staged.py` 的冻结源码抽取、GNU time 计时与逐任务比对机制。R 臂为单作业单进程池；N 臂经 Snakemake `cluster-generic` 把每个 rule 按染色体拆成独立 Donau 作业。改造集中在三处：解除写死的 20/19 核预算、让基准框架接受全基因组输入、把逐任务比对按染色体分片。

**Tech Stack:** Python 3.11（cooler / numpy / scipy / pandas）、Snakemake + cluster-generic 执行器、Donau `dsub` 调度、pytest。

**Spec:** [docs/superpowers/specs/2026-10-16-3dnetmod-whole-genome-benchmark-design.md](../specs/2026-10-16-3dnetmod-whole-genome-benchmark-design.md)

## Global Constraints

- 输入固定为 `/share/home/xhhuang24/project/PanTE/compare_mtx_v2/rawdata/All_samples/L128.mcool::/resolutions/4000`，26 条染色体全部，signal = `raw`，resolution = `4000`。
- 科学参数一律不动：`num_part=20`、`max_gamma=3.2`、`region_size_bins=150`、`overlap_bins=100`、`chaos_pct=0.9`、种子表 `gen_louvain_100_seeds.txt`。
- 两臂必须使用同一份冻结输入、同一解释器二进制、同一组线程环境变量（`OMP_NUM_THREADS=1` 等五个）。
- 逐任务比对容差 `atol=rtol=1e-12`；`missing_tasks` / `extra_tasks` / `digit_duplicate_tasks` 必须为空，`first_divergence` 必须为 `None`。
- N 臂代码必须冻结**工作树快照**（`export_sources(current_root=REPO)`），不得依赖 HEAD——HEAD 的三个优化 blob 与原始版相同。
- 每个阶段的中间产物一律保留；重跑靠指纹自动跳过，不得手工清理 `attempts/`，不得用 `--forcerun` 批量强制重算。
- 登录节点只做文件与提交管理，所有科学计算必须在 ARM 计算节点执行。
- 提交必须同时给 `-q arm` 与 `-aa`。
- **框架必须适配任意基因组**：染色体数量、染色体长度、超区域数一律在运行时从输入 mcool 推导，
  不得在代码中出现 `26`、`214`、`574308` 等本实验专属常量。这些值只能作为**本实验配置**出现，
  且缺省时由输入自动推导。新增测试必须证明换一个只有 2 条染色体的合成 mcool 也能正确规划与提交。

## Review Focus

以下五类输入/条件在 spec 里没有逐条展开，但最可能让使用者踩坑。每一项都在其所归属任务的测试中固定：

1. **`batch_size` 小于最大染色体超区域数（214）** — 使用者会以为仍是一染色体一任务，实际退化成 205+ 个作业并重复读 mcool。必须在配置校验处报错而非静默切碎。
2. **`threads` 大于集群单节点可分配核数** — 作业会永久排队而非失败，表现为"卡住"。必须在提交前拒绝并给出可用上限。
3. **重跑时指纹失效但用户以为会复用** — 会静默重算十几小时。必须在计划中明确哪些改动会使指纹失效，并在预检里打印将要复用的阶段。
4. **`max_gamma` 单染色体上限 5 被当成 bug 去"修复"** — 改了就是改科学结论。必须由测试固定住 `consideration_size = 5` 的行为。
5. **比对分片后汇总漏掉某个染色体** — 会得到"全部通过"的假绿。必须有测试证明分片数等于染色体数且各片键集合互不重叠。

---

## 任务依赖概览

```
Task 1 (配置与预算参数化)  ─┬─> Task 3 (基准框架接受全基因组)
                            ├─> Task 2 (线程预算校验收紧)
                            └─> Task 5 (比对分片)
Task 3 ──> Task 4 (R 臂全基因组执行路径) ──> Task 7 (预检与冷启动)
Task 5 ──> Task 6 (控制器与排队开销单列) ──> Task 7
Task 2 ──> Task 7
```

Task 1、Task 3、Task 5 可并行；Task 4 依赖 Task 3；Task 7 依赖全部。

---

### Task 1: 参数化核预算与全基因组配置

**Files:**
- Modify: `scripts/tad_staged_cluster.py`（`:312`、`:313`、`:316`、`:517`、`:661`）
- Modify: `scripts/tad_staged_config.py`（`:62`、`:86`、`:92-93`）
- Modify: `rules/tad_staged.smk:23-24`
- Modify: `scripts/benchmark_3dnetmod_staged.py:1274`
- Create: `config/tad-whole-genome-l128.yaml`
- Test: `test/tad/test_tad_staged_budget.py`

**Interfaces:**
- Produces: `tad_staged_cluster.worker_budget(mode: str) -> int` —— 返回该模式下的全局 worker 核数上限，取代所有字面量 `19`。
- Produces: 配置键 `total_cpus`（含 controller）、`controller_cpus`、`batch_cpus`、`batch_size`，供 Task 3/4/7 读取。
- Produces: `config/tad-whole-genome-l128.yaml`，含 `sample: L128`、`batch_cpus: 36`、`total_cpus: 37`、`controller_cpus: 1`，
  **`regions` 留空或省略**——染色体集合由输入 mcool 在运行时决定，本实验不在配置里写死 26 条。
  `batch_size` 写成一个足够大的值（本实验用 `1000000`），使切分自然退化为「一染色体一批」，换基因组同样成立。

- [ ] **Step 1: 写失败的测试**

```python
# test/tad/test_tad_staged_budget.py
from pathlib import Path
import sys
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import tad_staged_cluster as cluster


def test_worker_budget_follows_configured_total_minus_controller(monkeypatch):
    monkeypatch.setattr(cluster, "TOTAL_CPU_BUDGET", 37)
    monkeypatch.setattr(cluster, "CONTROLLER_CPUS", 1)
    assert cluster.worker_budget("cluster") == 36


def test_worker_cpu_cap_is_budget_not_literal_19(monkeypatch):
    monkeypatch.setattr(cluster, "TOTAL_CPU_BUDGET", 37)
    monkeypatch.setattr(cluster, "CONTROLLER_CPUS", 1)
    assert cluster.accepts_worker_cpus(36) is True
    assert cluster.accepts_worker_cpus(37) is False
```

- [ ] **Step 2: 运行测试确认失败**

Run: `python -m pytest test/tad/test_tad_staged_budget.py -v`
Expected: FAIL，`module 'tad_staged_cluster' has no attribute 'worker_budget'`

- [ ] **Step 3: 实现预算参数**

在 `scripts/tad_staged_cluster.py` 顶部新增模块级常量与两个函数，并从配置读取默认值（缺省保持 20/1，使现有试点行为不变）：

```python
TOTAL_CPU_BUDGET = int(os.environ.get("TAD_TOTAL_CPU_BUDGET", "20"))
CONTROLLER_CPUS = int(os.environ.get("TAD_CONTROLLER_CPUS", "1"))


def worker_budget(mode):
    """Worker-core ceiling for a launch mode; cluster reserves the controller."""
    if mode == "cluster":
        return TOTAL_CPU_BUDGET - CONTROLLER_CPUS
    return TOTAL_CPU_BUDGET


def accepts_worker_cpus(cpus):
    return 1 <= int(cpus) <= worker_budget("cluster")
```

然后把 `:312` 的 `"20" if mode != "cluster" else "19"` 改为 `str(worker_budget(mode))`，
`:313` 的 `tad_cpu=19` 改为 `f"tad_cpu={worker_budget('cluster')}"`，
`:316` 的 `--jobs 19` 改为 `str(worker_budget("cluster"))`，
`:517` 的 `not 1 <= args.cpus <= 19` 改为 `not accepts_worker_cpus(args.cpus)`，
`:661` 的 `> 19` 改为 `> worker_budget("cluster")`。

`scripts/tad_staged_config.py:62` 的 `worker_cpus != 19` 改为 `worker_cpus != cluster.worker_budget("cluster")`；
`:86` 与 `:92-93` 中写死的 `tad_cpu=19` 改为从 `worker_budget("cluster")` 渲染出的字符串比较。

`rules/tad_staged.smk:23-24` 的 `<= 19` 改为 `<= TAD_STAGED_WORKER_BUDGET`（从 `config` 读取）。

- [ ] **Step 4: 运行测试确认通过**

Run: `python -m pytest test/tad/test_tad_staged_budget.py test/tad/test_tad_staged_cluster.py test/tad/test_tad_staged_submit.py -v`
Expected: 全部 PASS，既有试点测试不回归

- [ ] **Step 5: 写全基因组配置并加校验测试**

```python
def test_whole_genome_config_is_genome_agnostic():
    import yaml
    cfg = yaml.safe_load(Path("config/tad-whole-genome-l128.yaml").read_text())
    # 不得在配置里写死染色体集合或超区域上限
    assert "regions" not in cfg or not cfg["regions"]
    assert "max_superregions_per_chromosome" not in cfg
    # batch_size 足够大，使任意基因组下都退化为「一染色体一批」
    assert cfg["batch_size"] >= 10**6
    assert cfg["batch_cpus"] <= cluster.worker_budget("cluster")


def test_batch_size_gives_one_batch_per_chromosome_for_any_chromosome_count():
    # 合成任意规模：2 条、26 条、200 条染色体都应各得一个 batch
    for n_chrom, sizes in ((2, [10, 5]), (26, [200] * 26), (200, [3] * 200)):
        batches = run_3dnetmod_staged.plan_batches(
            {f"chr{i}": [f"c{i}.{j}" for j in range(sizes[i])] for i in range(n_chrom)},
            batch_cpus=36, batch_size=1000000)
        assert len(batches) == n_chrom
        assert all(b["cpus"] == 36 for b in batches)
```

`config/tad-whole-genome-l128.yaml` 只写实验级参数：`sample: L128`、`source_uri`、`signal: raw`、
`resolution: 4000`、`whole_genome: true`、`batch_cpus: 36`、`total_cpus: 37`、`controller_cpus: 1`、
`batch_size: 1000000`。**不写 `regions`，不写 `expected_bins`，不写任何染色体数或超区域数。**

- [ ] **Step 6: 运行并提交**

Run: `python -m pytest test/tad/test_tad_staged_budget.py -v`
Expected: 5 个测试全部 PASS

```bash
git add scripts/tad_staged_cluster.py scripts/tad_staged_config.py rules/tad_staged.smk \
  scripts/benchmark_3dnetmod_staged.py config/tad-whole-genome-l128.yaml test/tad/test_tad_staged_budget.py
git commit -m "feat: parameterize staged CPU budget and add genome-agnostic whole-genome config"
```

---

### Task 2: 提交前拒绝超预算与过碎切换

**Files:**
- Modify: `scripts/run_3dnetmod_staged.py`（`validate_plan`，`:124-149`）
- Test: `test/tad/test_tad_staged_budget.py`（追加）

**Interfaces:**
- Consumes: Task 1 的 `batch_size` 配置键与 `plan_batches(chrom_superregions, batch_cpus, batch_size)`。
- Produces: `plan_batches(chrom_superregions: dict[str, list[str]], batch_cpus: int, batch_size: int) -> list[dict]`
  —— 纯函数，按染色体切分，返回每项含 `id`/`chrom`/`superregions`/`cpus`；
  染色体数量与每条染色体的超区域数完全由入参决定，不含任何本实验专属常量。
- Produces: `validate_plan` 在任一条染色体被切成多个 batch 时抛 `ValueError`，
  消息含该染色体名、实际批次数与所需 `batch_size` 最小值。

- [ ] **Step 1: 写失败的测试**

```python
def test_plan_batches_returns_one_batch_per_chromosome_for_any_input():
    for n_chrom, per in ((1, 5), (2, [10, 5]), (26, [200] * 26), (200, [3] * 200)):
        sizes = [per] * n_chrom if isinstance(per, int) else per
        chroms = {f"chr{i}": [f"c{i}.{j}" for j in range(sizes[i])] for i in range(n_chrom)}
        batches = run_3dnetmod_staged.plan_batches(chroms, batch_cpus=36, batch_size=10**6)
        assert len(batches) == n_chrom
        assert [b["chrom"] for b in batches] == list(chroms)


def test_plan_validation_rejects_chromosome_split_into_two_batches():
    run = {"batches": [{"id": "A-0000", "chrom": "HC04_A06", "superregions": ["a"], "cpus": 36},
                       {"id": "A-0001", "chrom": "HC04_A06", "superregions": ["b"], "cpus": 36}],
           "chrom_order": ["HC04_A06"], "batch_size": 4}
    with pytest.raises(ValueError, match="HC04_A06"):
        run_3dnetmod_staged.validate_plan(run)


def test_plan_validation_accepts_single_batch_per_chromosome():
    run = {"batches": [{"id": "A-0000", "chrom": "HC04_A06", "superregions": ["a", "b"], "cpus": 36}],
           "chrom_order": ["HC04_A06"], "batch_size": 10**6}
    run_3dnetmod_staged.validate_plan(run)  # 不抛异常
```

- [ ] **Step 2: 运行测试确认失败**

Run: `python -m pytest test/tad/test_tad_staged_budget.py::test_plan_rejects_batch_size_that_splits_a_chromosome -v`
Expected: FAIL，未抛出 `ValueError`

- [ ] **Step 3: 在 `validate_plan` 中实现校验**

读取 `run.get("batch_size")` 与 `run.get("max_superregions_per_chromosome")`；
仅当两者都存在且 `batch_size < max_superregions_per_chromosome` 时才报错，
错误消息写明 `batch_size=%d < max_superregions_per_chromosome=%d`。
两者任一缺失时跳过（保持试点配置兼容）。

- [ ] **Step 4: 运行并提交**

Run: `python -m pytest test/tad/test_tad_staged_budget.py -v`
Expected: 全部 PASS

```bash
git add scripts/run_3dnetmod_staged.py test/tad/test_tad_staged_budget.py
git commit -m "feat: reject batch_size that splits a chromosome"
```

---

### Task 3: 基准框架接受全基因组输入

**Files:**
- Modify: `scripts/benchmark_3dnetmod_staged.py`（`prepare()`，`:399-480`；`crop_mcool`，`:263-332`）
- Test: `test/tad/test_tad_staged_benchmark.py`（追加）

**Interfaces:**
- Consumes: Task 1 的 `config/tad-whole-genome-l128.yaml`。
- Produces: `prepare()` 在配置含 `whole_genome: true` 时**跳过裁剪**，直接把 `source_uri` 作为两臂输入，并在 manifest 写入 `input_identity`（`size`、`mtime_ns`、`n_chroms`、`chrom_sizes_sha256`）。
- Produces: `prepare()` 不再断言 `n_bins == 5000`。改为：若配置给了 `expected_bins` 则比对（防止误用错分辨率），否则**不检查**——染色体数与 bin 数由输入决定，不在代码里假设。

- [ ] **Step 1: 写失败的测试**

```python
def test_prepare_accepts_whole_genome_without_crop(tmp_path):
    import yaml
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text(yaml.safe_dump({
        "base_config": "config/config-yjwang25.yaml",
        "sample": "L128", "signal": "raw", "resolution": 4000,
        "whole_genome": True,
        "source_uri": "PLACEHOLDER::/resolutions/4000",
        "total_cpus": 37, "controller_cpus": 1,
        "batch_cpus": 36, "batch_size": 10**6,
    }))
    manifest = benchmark_3dnetmod_staged.prepare_manifest_only(cfg)
    assert manifest["input_uri"] == "PLACEHOLDER::/resolutions/4000"
    assert "input_provenance" not in manifest or manifest["input_provenance"] is None


def test_prepare_does_not_assume_a_genome_size(tmp_path):
    # 不给 regions、不给 expected_bins 也必须能构造 manifest
    import yaml
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text(yaml.safe_dump({
        "sample": "X", "signal": "raw", "resolution": 4000, "whole_genome": True,
        "base_config": "config/config-yjwang25.yaml",
        "source_uri": "PLACEHOLDER::/resolutions/4000",
        "total_cpus": 37, "controller_cpus": 1, "batch_cpus": 36, "batch_size": 10**6,
    }))
    manifest = benchmark_3dnetmod_staged.prepare_manifest_only(cfg)
    assert "regions" not in manifest or manifest.get("regions") is None
```

（`prepare_manifest_only` 是本任务新增的纯函数：把 `prepare()` 中构造 manifest 的部分抽出，
不做任何写盘、裁剪或计算节点断言，便于在登录节点单测。）

- [ ] **Step 2: 运行测试确认失败**

Run: `python -m pytest test/tad/test_tad_staged_benchmark.py::test_prepare_accepts_whole_genome_without_crop -v`
Expected: FAIL，`module has no attribute 'prepare_manifest_only'`

- [ ] **Step 3: 抽出 `prepare_manifest_only` 并接入整基因组分支**

把 `prepare()` 中 `:406-450` 的配置校验与 manifest 组装移入 `prepare_manifest_only(config_path)`，
返回 manifest dict，不写文件。`prepare()` 改为调用它，再执行原有的落盘与冻结逻辑。

在 `prepare_manifest_only` 内：

- 删除 `cfg["total_cpus"] != 20` 与 `cfg["controller_cpus"] != 1` 的硬断言，改为读取配置。
- 保留 `signal != "raw"` 与 `resolution != 4000` 的断言（本次范围固定）。
- 删除 `n_bins != 5000`；仅当配置提供 `expected_bins` 时才比对，否则跳过。
- 当 `cfg.get("whole_genome")` 为真时，`input_uri = cfg["source_uri"]`，不调用 `crop_mcool`，
  并写入 `input_identity`：对 mcool 文件做 `stat()` 取 `st_size` 与 `st_mtime_ns`，
  读取 `chroms/length` 后对规范化字符串做 sha256（不读 17 GB 内容，沿用既有实践）。
- 文件名不再写死 `H1394.A06-A07.10mb.mcool` 与 `settings_H1394.raw.txt`，
  改为 `f"settings_{cfg['sample']}.{cfg['signal']}.txt"`。

- [ ] **Step 4: 运行测试确认通过**

Run: `python -m pytest test/tad/test_tad_staged_benchmark.py -v`
Expected: 新测试 PASS，既有 33 个测试不回归

- [ ] **Step 5: 提交**

```bash
git add scripts/benchmark_3dnetmod_staged.py test/tad/test_tad_staged_benchmark.py
git commit -m "feat: accept whole-genome input without cropping in benchmark prepare"
```

---

### Task 4: R 臂全基因组执行路径

**Files:**
- Modify: `scripts/benchmark_3dnetmod_staged.py`（`run_reference` 及其调用点）
- Test: `test/tad/test_tad_staged_benchmark.py`（追加）

**Interfaces:**
- Consumes: Task 3 的 manifest `input_uri`、`input_identity`、`settings_path`。
- Produces: `run_reference(manifest, output_dir)` 在 `manifest["whole_genome"]` 为真时，
  以 `manifest["code_dir"]` 之外的 `manifest["reference_code_dir"]` 依次执行三个阶段脚本，
  不经过 `crop_mcool`，`processors` 取 `manifest["batch_cpus"]`。

- [ ] **Step 1: 写失败的测试**

```python
def test_reference_runs_frozen_original_with_configured_processors(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(benchmark_3dnetmod_staged, "_run_command",
                        lambda command, cwd, env, **kw: calls.append(command))
    manifest = {"whole_genome": True, "code_dir": str(tmp_path / "cand"),
                "reference_code_dir": str(tmp_path / "ref"),
                "settings_path": str(tmp_path / "s.txt"),
                "science_python": "/usr/bin/python3", "batch_cpus": 36}
    benchmark_3dnetmod_staged.run_reference(manifest, tmp_path / "out")
    stages = [Path(call[1]).name for call in calls]
    assert stages == ["3DNetMod_preprocess.py", "3DNetMod_GPS_MMCP.py", "3DNetMod_HSVM.py"]
    assert all(call[1].startswith(str(tmp_path / "ref")) for call in calls)
```

- [ ] **Step 2: 运行测试确认失败**

Run: `python -m pytest test/tad/test_tad_staged_benchmark.py::test_reference_runs_frozen_original_with_configured_processors -v`
Expected: FAIL，`reference_code_dir` 未被使用或阶段列表不符

- [ ] **Step 3: 让 `run_reference` 使用冻结原始源码**

确保 `run_reference` 从 `manifest["reference_code_dir"]` 取阶段脚本路径（而非 `code_dir`），
按 `STAGES` 顺序执行，并在 `execution_env` 中把 `processors` 设为 `manifest["batch_cpus"]`。
整基因组分支不调用 `crop_mcool`。

- [ ] **Step 4: 运行并提交**

Run: `python -m pytest test/tad/test_tad_staged_benchmark.py -v`
Expected: 全部 PASS

```bash
git add scripts/benchmark_3dnetmod_staged.py test/tad/test_tad_staged_benchmark.py
git commit -m "feat: run reference arm on whole-genome input with configured processors"
```

---

### Task 5: 逐任务比对按染色体分片

**Files:**
- Modify: `scripts/benchmark_3dnetmod_staged.py`（`compare_runs`，`:173`；写盘点，`:1454`）
- Test: `test/tad/test_tad_staged_comparison.py`（追加）

**Interfaces:**
- Consumes: `compare_runs(reference: Path, candidate: Path) -> dict` 的既有返回结构。
- Produces: `compare_sharded(reference: Path, candidate: Path, shard_dir: Path, shards: list[str]) -> dict`，
  写出 `shard_dir/comparison-<chrom>.json` 与汇总 `shard_dir/comparison-summary.json`；
  汇总含 `status`、`shards`（每片的 `reference_tasks`/`candidate_tasks`/`status`）、
  `total_reference_tasks`、`total_candidate_tasks`。

- [ ] **Step 1: 写失败的测试**

```python
def test_sharded_comparison_writes_one_file_per_chromosome_and_sums(tmp_path):
    ref, cand = tmp_path / "ref", tmp_path / "cand"
    ref.mkdir(); cand.mkdir()
    records_a = [{"task": ["HC04_D01", "x", 1], "kind": "exact", "status": "EXACT_PASS"}]
    records_b = [{"task": ["HC04_D02", "y", 2], "kind": "exact", "status": "EXACT_PASS"}]
    for base in (ref, cand):
        (base / "scientific.json").write_text(json.dumps(
            {"schema_version": 2, "records": records_a + records_b}))
    summary = benchmark_3dnetmod_staged.compare_sharded(
        ref, cand, tmp_path / "shards", ["HC04_D01", "HC04_D02"])
    assert summary["status"] == "EXACT_PASS"
    assert summary["total_reference_tasks"] == 2
    assert summary["total_candidate_tasks"] == 2
    assert (tmp_path / "shards" / "comparison-HC04_D01.json").is_file()
    assert (tmp_path / "shards" / "comparison-HC04_D02.json").is_file()


def test_shard_keys_are_disjoint_and_cover_every_record(tmp_path):
    # 每个任务必须且只能落在一个分片里；漏片会造成假绿
    ...
```

- [ ] **Step 2: 运行测试确认失败**

Run: `python -m pytest test/tad/test_tad_staged_comparison.py -k sharded -v`
Expected: FAIL，`module has no attribute 'compare_sharded'`

- [ ] **Step 3: 实现 `compare_sharded`**

按 `record["task"][0]`（染色体名）把两侧记录分组，对每组调用既有 `compare_runs` 逻辑
（把分组后的记录写成临时 `scientific.json` 再复用原函数，避免复制比对算法），
逐片写文件并汇总。若某条染色体在一侧缺失，该片 `status` 记为 `MISSING` 且汇总为失败。

- [ ] **Step 4: 运行并提交**

Run: `python -m pytest test/tad/test_tad_staged_comparison.py -v`
Expected: 全部 PASS

```bash
git add scripts/benchmark_3dnetmod_staged.py test/tad/test_tad_staged_comparison.py
git commit -m "feat: shard whole-genome task comparison per chromosome"
```

---

### Task 6: 控制器与排队开销单列

**Files:**
- Modify: `scripts/tad_staged_cluster.py`（资源记录汇总）
- Test: `test/tad/test_tad_staged_cluster.py`（追加）

**Interfaces:**
- Produces: 资源汇总新增 `controller_cpu_seconds`、`controller_wall_seconds`、
  `worker_cpu_seconds`、`queue_seconds_total`，且 `cpu_seconds` 仅含 worker。

- [ ] **Step 1: 写失败的测试**

```python
def test_controller_cpu_is_reported_separately_from_worker_cpu():
    jobs = [
        {"role": "controller", "cpu_seconds": 12.0, "wall_seconds": 100.0, "queue_seconds": 5.0},
        {"role": "gps-mmcp", "cpu_seconds": 300.0, "wall_seconds": 50.0, "queue_seconds": 1.0},
    ]
    summary = cluster.summarize_costs(jobs)
    assert summary["controller_cpu_seconds"] == 12.0
    assert summary["worker_cpu_seconds"] == 300.0
    assert summary["cpu_seconds"] == 300.0
    assert summary["queue_seconds_total"] == 6.0
```

- [ ] **Step 2: 运行测试确认失败**

Run: `python -m pytest test/tad/test_tad_staged_cluster.py::test_controller_cpu_is_reported_separately_from_worker_cpu -v`
Expected: FAIL，`module has no attribute 'summarize_costs'`

- [ ] **Step 3: 实现 `summarize_costs(jobs)` 并接入汇总**

按 `role == "controller"` 分流；`cpu_seconds` 保持 worker 之和，新增四个字段。

- [ ] **Step 4: 运行并提交**

Run: `python -m pytest test/tad/test_tad_staged_cluster.py -v`

```bash
git add scripts/tad_staged_cluster.py test/tad/test_tad_staged_cluster.py
git commit -m "feat: report controller and queue cost separately from worker cost"
```

---

### Task 7: 预检、冷启动与三对实验

> **裁决 D1（2026-10-19）**：本任务按 **3 对**执行（R1/N1、R2/N2、R3/N3）。
> 依据：`benchmark_3dnetmod_staged.py:1796` 的 `sequence` 与
> `report_tad_resources.py:166` 的 `scientific_gate` 都要求 `repeat={1,2,3}` 三对齐全，
> 两对永远无法通过科学门，M 档的 `require_controlled_pairs` 也无法放行。
> 下文的「第 2 对」「两对」一律按三对理解。

**Files:**
- Create: `docs/performance/3dnetmod-whole-genome-benchmark-results.md`
- Test: 无（本任务是执行与取证）

**Interfaces:**
- Consumes: Task 1–6 的全部产物。

- [ ] **Step 1: 登录节点静态预检**

Run: `python -m pytest test/tad -q -p no:cacheprovider`
Expected: 全部 PASS，零失败

- [ ] **Step 2: 磁盘与时间预检（计算节点）**

对 L128 4 kb 全基因组估算中间产物规模：`build` 每超区域一对文件（3825 对）、
`gps-mmcp` 每超区域若干社区文件、`hsvm` 每染色体合并文件。
用 `du` 实测一个试点染色体后按 26 倍外推，确认工作目录余量 ≥ 外推值的 2 倍。
预期 R 臂单次 18–21 h、N 臂单次 10–15 h（外推值，需实测校准）。

- [ ] **Step 3: 跑第 1 对（R1 / N1）**

先跑 R1，记录 GNU time 输出；再跑 N1，记录资源汇总。
任一臂失败时保留现场，不重试、不删除产物。

- [ ] **Step 4: 比对并复核**

Run: R 与 N 的 `compare_sharded`，检查 `status == "EXACT_PASS"` 且 26 个分片齐全。
同时核对 R 臂 `input_identity` 与 N 臂 manifest 指向同一份 mcool。

- [ ] **Step 5: 跑第 2、3 对（N2/R2、R3/N3）**

仅在 Step 4 通过后执行。`run_experiment` 的实测顺序是
`R1 → N1 → N2 → R2 → R3 → N3`（交替配对，抵消缓存与节点漂移）。
每一对都必须独立冷启动，不得复用上一对的产物计入计时。

- [ ] **Step 6: 汇总并写入结果文档**

`docs/performance/3dnetmod-whole-genome-benchmark-results.md` 至少包含：

| 臂 | 对次 | wall (s) | CPU 秒 | 平均活跃核 | 峰值并发核 | 核时 (allocated) | 峰值 RSS | 峰值 PSS | 队列等待 |
|---|---|---|---|---|---|---|---|---|---|

并另列控制器 CPU、中间产物文件数与字节数、mcool 读取量；三对取中位数与区间。

- [ ] **Step 7: 提交结果**

```bash
git add docs/performance/3dnetmod-whole-genome-benchmark-results.md
git commit -m "docs: record L128 whole-genome R/N benchmark results"
```

---

## 自检记录

- **Spec 覆盖**：C1→Task 1/2；C2→Task 1（配置）+Task 2（校验）；C3→Task 1；C4→Task 3/4；
  C5→Task 5；C6→Task 6；C7 已撤销（U4）；C8 无需代码改动——D6 使一 batch 恰为一条染色体，
  [`run_3dnetmod_staged.py:337`](../../scripts/run_3dnetmod_staged.py) 的单染色体断言自然满足，
  `maxsize=1` 缓存保持不变。D13（产物保留）由 Task 7 Step 3/5 的执行纪律保证。
- **接口一致性**：`worker_budget(mode)`、`accepts_worker_cpus(cpus)`、`prepare_manifest_only(cfg)`、
  `compare_sharded(ref, cand, shard_dir, shards)`、`summarize_costs(jobs)` 在定义处与使用处同名同参。
- **比例**：计划约 1.5 倍于 spec 长度，主要为任务级测试代码；无逐行转写实现体的段落。

---

# 补充（2026-10-19）：N 臂多作业提交与内存比较策略

> 本节是对上面 Task 1–7 的增补，不是替代。Task 1–7 的时间/科学门口径不变；
> 本节补的是「N 臂应当提交多个作业」与「内存也要成为结论，而不只是附注」两件事。

## 补充 A：当前实现把 N 臂当单作业跑（与计划 Architecture 不符）

**核实结论（2026-10-19，代码级）：**

| 路径 | 是否带 `--executor` | 实际作业数 |
|---|---|---|
| `benchmark_3dnetmod_staged.py:command_template()` → `verify` / `paired` | **否** | N 臂 = **1 个 dsub 作业**（36 核本地调度） |
| `tad_staged_cluster.py:candidate_argv(mode="cluster")` | 是，`--executor cluster-generic --jobs 36` | N 臂 = **1 controller + 各 rule 作业** |

`command_template()` 只产出
`snakemake --snakefile rules/tad_staged.smk --scheduler greedy --cores {threads} --resources tad_cpu=36`，
没有 `--executor`。因此 **Task 7 Step 3/5 的计时跑法，N 臂事实上仍是一个作业**，
与计划第 7 行 Architecture 所写「经 Snakemake `cluster-generic` 把每个 rule 按染色体拆成独立 Donau 作业」不一致。

全基因组 8 kb 下 `plan_batches` 每染色体恰一批，cluster 模式的实际作业规模：

| rule | 触发单位 | 作业数（8 kb / 26 染色体） | 每作业 `threads` |
|---|---|---:|---:|
| `tad_staged_prepare` | 全局 | 1 | 1 |
| `tad_build_windows` | 每染色体 | 26 | 36 |
| `tad_qc` | 每染色体 | 26 | 1 |
| `tad_max_gamma` | 每染色体 | 26 | 5 |
| `tad_gps_mmcp` | 每染色体 | 26 | 36 |
| `tad_hsvm_order` | 全局 | 1 | 1 |
| `tad_hsvm` | 每染色体 | 26 | 1 |
| `tad_collect` | 全局 | 1 | 1 |
| **合计** | | **133 + 1 controller** | |

并发上限由 `--resources tad_cpu=36`（`resource_scopes: tad_cpu="global"`）约束：
同一时刻在飞的总核数不超过 36。因此 36 核的 build/gps 作业会彼此串行，
而 1 核的 qc/hsvm 作业可以 36 个同时跑——**这正是 N 臂相对 R 臂的结构性差异**。

### 补充 Task 8：多作业档走既有 `cluster` 子命令，不新增 executor 开关

> **实施中修正（2026-10-19）**：本节最初写的是「给 `command_template` 加 `executor` 关键字」。
> 核实后确认该设计不可行：`tad_staged_cluster.py:launch()` 在 `mode="cluster"` 时
> 只设置 `TAD_CLUSTER_LOG_DIR`，**不创建** `root-descriptor.json`；
> 而 `submit_worker` → `worker_observation`（`:447-451`）一进来就
> `read_json(logs/"root-descriptor.json")`，会直接 `FileNotFoundError`。
> 根描述符只有 `_orchestrate_locked` 里的 `prepare_root_observation`（`:418-444`）才写。
> 也就是说 **多作业档只能走编排器 `tad_staged_cluster.py run`**，不能靠给计时路径加参数实现。
> 这也解释了为什么 `benchmark_3dnetmod_staged.py cluster` 是独立子命令。

**Files:**
- Modify: `scripts/run_whole_genome_benchmark.py`（`STAGES` 增加 `report`、`cluster` 两个阶段；
  该文件**不在** `execution_hashes`/`wrapper_hashes` 内，改它不会让已 prepare 的实验失效）
- 不改 `scripts/benchmark_3dnetmod_staged.py`、`scripts/tad_staged_cluster.py`、
  `scripts/report_tad_resources.py` —— 多作业档复用既有实现

**Interfaces:**
- Consumes: `tad_staged_cluster.py run --experiment <experiment.json> --controlled-report <report.json>`，
  由 `benchmark_3dnetmod_staged.py cluster` 转发；
  `report_tad_resources.py`（非 cluster 模式）产出 `--controlled-report` 所需的 `controlled_admission_receipt`。
- Produces: `results/.../<root>/cluster/{R1,N1,N2,R2,R3,N3}/resources.json` 与
  `<root>/cluster/comparison-{1,2,3}.json`。

**关键约束（来自代码，不是选择）：**

1. `orchestrate` 要求**登录节点**（`:913-915`），并持有
   `logs/3dnetmod-snakemake-10mb/control/orchestration.lock` 非阻塞锁。
   因此 `cluster` 阶段**不是 dsub 作业**，必须在登录节点同步执行。
2. `orchestrate` 要求 `--controlled-report` 通过
   `require_controlled_receipt`（`report_tad_resources.py:73-96`），该回执只在
   S 档 3 对全部 PASS 后才会带 `controlled_admission_receipt`。
   所以 M 档必须排在 `paired` + `report` 之后（D3）。
3. `cluster` 阶段的 R1/N1…N3 顺序由 `tad_staged_cluster.SEQUENCE`
   固定为 `R1 N1 N2 R2 R3 N3`，与 S 档一致。
4. 每对之间要跑一次 `preflight`（1 核）与 `finalize-arm`（1 核），
   这些是编排器内部提交的，不归驱动管。

- [ ] **Step 1: 在驱动里加两个阶段**

`STAGES = ("prepare", "disk", "verify", "paired", "report", "cluster", "summary")`。

`report` 阶段：提交一个 1 核作业跑
`report_tad_resources.py --experiment ... --base-report <root>/report-base.json
--observations ... --scheduler-records ... --timings ... --output <root>/controlled-report.json`。
`--observations`/`--scheduler-records`/`--timings` 的具体索引文件由
`tad_staged_cluster` 在 S 档结束时写出的 `*-index.json` 决定，实施时以实际产物为准。

`cluster` 阶段：**登录节点**直接执行
`tad_staged_cluster.py run --experiment <experiment.json> --controlled-report <controlled-report.json>
--poll-seconds <p> --timeout-seconds <t>`，不包进 `submit()`。

- [ ] **Step 2: 验证阶段顺序会拒绝跳档**

在没有 `controlled-report.json` 时直接跑 `cluster` 阶段，必须报错退出而不是空跑。
期望：`ValueError: missing/conflicting compute full-science/controlled-pair receipt`。

- [ ] **Step 3: 运行已有测试**

Run: `python -m pytest test/tad/test_tad_staged_benchmark.py test/tad/test_tad_staged_cluster.py -q`
Expected: PASS（`test_public_cluster_rejects_allocated_compute_controller` 为既有失败，见账本）

- [ ] **Step 4: 冻结边界**

`run_whole_genome_benchmark.py` 不在冻结清单内，改它不影响 S 档已 prepare 的实验。
但若在 S 档**运行期间**改动 `benchmark_3dnetmod_staged.py`、`tad_staged_cluster.py`
或 `report_tad_resources.py`，`verify_frozen_sources` 会在下一次冻结检查时报错。
M 档实施必须在 S 档全部结束后进行。

---

## 补充 B：N 臂还能在哪几处降低内存

以下按「已量到的证据 → 可实施的改动 → 预期收益」排列。**只有前两项属于本轮必做**，
其余标为可选，且必须在 report 里说明是否实施。

### B1. 已有结构优势（不改代码，只需量出来）

| 机制 | 代码位置 | 对内存的作用 |
|---|---|---|
| 阶段隔离 | `rules/tad_staged_core.smk` 每个 rule 一个独立进程 | 峰值是**单阶段峰值**，不是三阶段累积 |
| fork 预加载 + COW | `run_3dnetmod_staged.py:354-384` `batch_worker` 父进程预加载 `_chromosome_input` 再 `fork` Pool | 每条染色体的像素数组在 worker 间**共享物理页**，不按 worker 数倍增 |
| 每任务独立工作目录 | `run_3dnetmod_staged.py:308-352` `os.chdir(work)` | `gen_louvain_seed.txt` 变成每任务一个，而不是 R 臂那个所有 worker 争抢的单一文件 |
| 单染色体批次 | `prepare_dependencies` + `plan_batches` | `@lru_cache(maxsize=1)` 恰好够用，缓存不跨染色体累积 |

**这几项是本次基准要证明的「内存降低」来源**，不需要新代码。
R 臂的对照事实：`genlouvain.py:127` 用 `open(..., 'a+')` 抢同一个 `output/gen_louvain_seed.txt`，
4 kb 下该文件长到 250 万行，实测有效并行度只有 **4.3 核 / 37 核**。

### B2. 修复项：`publish_scientific_inventory` 的 `unique` 字典（必做）

**问题**：`:1335-1425` 一边把记录 append 进 `records` 列表，一边把每条记录的
`json.dumps(task)` 作为键存进 `unique` 字典。8 kb 每臂约 **1,410 万条记录**
（1,909 超区域 × 约 7,400），键字符串本身就要再占一份内存。
`require_scientific_inventory`（`:1746-1761`）又构造
`keys = [json.dumps(row["task"]) for row in records]` 加一个 `set`，等于第三、第四份。

**改法**：`unique` 改为只存 `sha256(task_json)` 的 64 字节十六进制串而不是整串；
`require_scientific_inventory` 改为流式校验，不构造完整 `keys` 列表。

**预期**：8 kb 下每臂省约 **1.5–2 GB**；4 kb 下翻倍。属于常数级收益，但改动小、无科学风险。

### B3. 可选：`scientific.json` 去掉 `indent=2`（需先评估可读性代价）

试点实测 `indent=2` 使文件膨胀 **1.98×**（231.9 MB vs 117.3 MB）。
8 kb 下 `scientific.json` 约 23 GB（14.1 M × 1,644 B），紧凑后约 11.6 GB。
但这是**证据文件**，缩进便于人工核查，是否去掉属于取舍，不是缺陷。

### B4. 可选：`gps-mmcp` 也做父进程预加载

当前只有 `build-windows` 走 fork-COW 预加载；`gps-mmcp`（`:601-640`）每个 task 自己
`copy_artifacts` 再读 counts。若改成同样预加载，可省掉每 worker 一份的重复读。
**风险**：`gps-mmcp` 的输入是按超区域切分的，预加载粒度不同，需要先测量再决定。

### B5. 明确不做

- 不改 `maxsize=1`（C8/D6 已裁决，一个批次恰一条染色体）
- 不改 `num_part=20`、`max_gamma`、窗口参数——这些是科学参数
- 不改 R 臂任何代码——R 必须按 `7c4dd8a5` 原样运行，它的内存特征是要测量的对象，不是要修的 bug

---

## 补充 C：内存比较策略（除效率外单独成节）

当前 `report` 里内存只是若干字段（`peak_sampled_tree_rss_bytes`、`mem_max_mb`、
GNU time `peak_rss_kb`）。要在软著/专利材料里把「内存也降低」作为独立结论，
需要换成下面这组**可比较、可复现**的口径。

### C1. 指标定义（每个都要说清语义边界）

| 指标 | 口径 | 为什么需要 |
|---|---|---|
| **申请内存** `allocated_gb` | `requested_cpus × 5 GB`（队列固定比例） | 这是**实际可调度资源**。作业申请不到就排队或 OOM，与算法无关但对使用者最真实 |
| **峰值实际 RSS** `peak_rss_gb` | GNU time `%M`（进程树最大值，非并发之和） | 与申请内存比，得到利用率 |
| **采样树 PSS** `peak_pss_gb` | `observe_tad_resources.py`，PSS 分摊共享页 | COW 共享只有 PSS 能如实反映；RSS 会重复计数 |
| **内存×时间积分** `gb_seconds` | `∫ RSS(t) dt`，按采样间隔累加 | 回答「谁占着内存更久」。N 的阶段进程退出即释放，这一项应显著低于 R |
| **内存利用率** `peak_rss_gb / allocated_gb` | 两者相除 | R 实测 72.7 / 185 = **39%**；利用率越低说明浪费越大 |
| **单核内存** `peak_rss_gb / actual_cores` | 除以实际并发核 | 对照队列 5 GB/核 限制 |
| **单位工作量内存** `peak_pss_gb / superregions` | 除以超区域数（运行时推导，不写死） | **跨分辨率可比**。4 kb 与 8 kb 的绝对内存不可直接比，这个可以 |
| **OOM 余量** `mem_limit_mb − peak_rss_mb` | 调度器 `memMax` 与限额 | 余量越小越说明「差一点就跑不起来」 |
| **最小可行核数** | 逐档下调 `-R cpu=N` 直到该臂失败前的最后一档 | **最有说服力的一项**：直接回答「这个软件最少要多少核/内存才能跑完」 |

### C2. 三档对比实验

单作业口径下，N 臂与 R 臂申请的内存完全一样（都 185 GB），看不出差异。
内存优势只在**多作业口径**下成立，所以必须两者都跑：

| 档 | R 臂 | N 臂 | 比较的是 |
|---|---|---|---|
| **S（单作业）** | 1 作业 × 37 核 | 1 作业 × 36 核（本地调度） | 纯算法/实现效率，内存口径相同 |
| **M（多作业）** | 1 作业 × 37 核 | 1 controller + 133 worker 作业 | N 臂的阶段隔离与按需申请 |
| **L（最小可行）** | 逐档下调核数 | 逐档下调核数 | 「能不能在小机器上跑」 |

`pair-comparison` 在 S 档做科学门；M 档沿用同一份冻结输入与同一份 `comparison.json` 的科学放行，
但**单独计时、单独记录内存**，不改变 Task 7 的科学门结论。

### C3. 报告呈现（写入 `docs/performance/3dnetmod-whole-genome-benchmark-results.md`）

新增两张表，与现有时间表并列，不合并：

**表 A：内存总量与利用率**

| 臂 | 档 | 申请 (GB) | 峰值 RSS (GB) | 峰值 PSS (GB) | GB·s | 利用率 | 单核 GB | 单位超区域 GB | OOM 余量 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|

**表 B：最小可行核数**

| 臂 | 失败档位 | 最小成功核数 | 对应申请内存 (GB) | 该档 wall (s) | 备注 |
|---|---:|---:|---:|---:|---|

**写法约束**（与 spec §5 一致）：

1. 不得只报峰值 RSS 就下「内存更低」的结论——必须同时给申请内存与利用率。
2. R 的值来自 GNU time 进程树口径，N 多作业档来自各作业 `memMax` 之和，
   两者口径不同，**必须并列注明**，不得直接相除。
3. 跨分辨率（4 kb vs 8 kb）只比「单位超区域内存」，不比绝对值。
4. 所有结论标注实测/外推；外推必须给依据。

---

## 补充 D：执行本节前必须先裁决的三处不一致

这三处是核实时发现的，**不是本节引入的**，但不裁决就跑不通 M 档。

| # | 不一致 | 证据 | 建议裁决 |
|---|---|---|---|
| D1 | 计划写「各 2 次共 2 对」，代码写 3 对 | `benchmark_3dnetmod_staged.py:1796` `sequence` 有 R1/N1/N2/R2/R3/N3；`report_tad_resources.py:166` 要求 `len(comparisons)==3` 且 repeat={1,2,3} | **按代码的 3 对执行**。2 对无法通过 `scientific_gate`，M 档的 `require_controlled_pairs` 也要求 3 对。计划文本需同步改正 |
| D2 | `cluster` 模式需要 `--controlled-report` 回执，全基因组驱动没有该阶段 | `run_whole_genome_benchmark.py:32` `STAGES` 无 `cluster` | 补充 Task 8 增加 `cluster` 阶段；或 M 档走独立脚本，不进 driver |
| D3 | `require_controlled_pairs` 要求 `base["paired_valid"] is True`，即 3 对全部通过后才允许 cluster | `tad_staged_cluster.py:944` + `report_tad_resources.py:179-180` | 即：M 档必须在 S 档 3 对全部 `PASS` 之后才能跑。顺序不可颠倒 |

---

## 补充自检

- **与 Task 1–7 冲突？** 无。补充 A 只改 argv 构造，不改任何科学参数；补充 B2 只改记账结构，不改 `records` 内容；
  补充 C 只改报告口径，不改测量。`verify`/`paired` 的既有断言全部保留。
- **基因组无关性？** 补充 A 的作业数由 `plan_batches` 运行时推导；补充 C 的「单位超区域内存」分母
  来自 `manifest["superregions"]`；`tad_cpu` 上限来自 `worker_budget("cluster")`。代码中无 `26`/`1909`/`133` 字面量。
- **冻结边界？** 补充 A/B2 修改 `benchmark_3dnetmod_staged.py`，该文件在 `wrapper_hashes` 内，
  改后必须重新 `prepare`。旧实验根保留，不覆盖。
- **失败即失败？** M 档任一 worker 作业失败时保留现场、不重试、不删除产物——与 Task 7 Step 3 同一纪律。
