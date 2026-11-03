# AkitaV2 四类边界变化基准 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 建立棉花与人类 AkitaV2 背景的受控四类边界变化基准，完整评价冻结 SNAP-HiC-Diff 的定位、分类和误报表现，并单列序列扰动挑战结果。

**Architecture:** 独立 `boundary_benchmark/` 生成数据、真值和校准背景，调用固定提交的完整流程快照，最后读取全部 primary 位点注释评分。两个主来源采用真实 4000 bp 计数网格、独立生成真值和三类阴性；序列挑战的模型参考标签与主真值隔离。

**Tech Stack:** Python 3.11（基准工具）、NumPy/Pandas/SciPy/PyYAML/h5py/cooler/pytest、原作者 TensorFlow AkitaV2 独立环境、固定版本 Snakemake/CWorld/Meltron/3DNetMod 与现有 Donau 调度体系。

## Global Constraints

- 被评估主分支提交：`8124cdf4080163d23c0ab5a1557b0dc813516453`。
- Meltron gitlink：`ad3461e8c1c7c9baeb0df48bf33121aabfbf7e0c`。
- 新实现集中在 `boundary_benchmark/`；文档位于 `docs/superpowers/specs/` 与 `docs/superpowers/plans/`。
- 不修改仓库根 `Snakefile`、`rules/`、`scripts/`、生产配置或旧 `akita_perturb/` 实验结果。
- 主评估保持检测阈值、五尺度窗口、十尺度 IS、TAD 参数、`knn_k=10000` 与分类规则不变。背景数据属于输入，按来源及采样条件独立准备。
- 原始科学结果和模型权重不提交 Git；保存来源、校验和、配置、种子、清单与小型验收产物。

设计依据：[完整设计](../specs/2026-11-03-akita-v2-boundary-benchmark-design.md)。本文件只记录计划；所有任务初始未执行。用户已同意总体路线及直接采用 AkitaV2，本轮交付限计划，不提交科研作业。

---

## 执行顺序与关键依赖

`T1 冻结与契约 → T2 模型 → T3 背景/重分箱 → T4 四类真值 → T5 计数/阴性 → T6 快照接入 → T7 校准池 → T9 全流程 pilot → T11 正式报告`。

`T8 评分器` 在 T1 后可独立开发，T9 前完成。`T10 序列挑战` 在 T9 通路验收后开始，单列报告。T2–T5 的数值测试可先用小矩阵，但实际模型与 mcool 的集成验收不能由小矩阵代替。

先完成一个可运行的受控主基准，再加入挑战集；不同时开发新检测算法、重训模型或泛化调度系统。

## 文件结构与接口约定

| 拟新增路径 | 唯一主要职责 |
|---|---|
| `boundary_benchmark/config/benchmark.yaml` | 科学参数、seed、固定源码版本与规模 |
| `boundary_benchmark/config/environment.yml` | 基准工具环境；推理环境独立锁定 |
| `boundary_benchmark/__init__.py` | 包标识 |
| `boundary_benchmark/__main__.py` | 文中 CLI 子命令与退出码 |
| `boundary_benchmark/contracts.py` | 数据契约、身份、划分和参数校验 |
| `boundary_benchmark/model.py` | TFv2 资源清单、单位/几何闸门、预测 |
| `boundary_benchmark/backgrounds.py` | 数据选择、连续载体和期望估计 |
| `boundary_benchmark/rebin.py` | 坐标重分箱及质量/掩码审计 |
| `boundary_benchmark/generate.py` | 四类状态、独立 QC 与真值 |
| `boundary_benchmark/counts.py` | 独立计数抽样和三层 mcool |
| `boundary_benchmark/workflow.py` | 固定源码快照、配置与 DAG 目标 |
| `boundary_benchmark/calibration.py` | 校准池五尺度合并和审计 |
| `boundary_benchmark/evaluate.py` | 一对一匹配、指标和失败分母 |
| `boundary_benchmark/challenge.py` | 等长编辑与模型参考标签 |
| `boundary_benchmark/report.py` | 分组 CI、阶段损失、图表、资源记录 |
| `boundary_benchmark/tests/test_*.py` | 各任务下明确列出的验收 |
| `boundary_benchmark/README.md` | 使用说明、证据边界与复现入口 |
| `boundary_benchmark/.gitignore` | 排除 assets、runs、cache、local、环境与大型图件 |

运行数据均位于 `boundary_benchmark/runs/<run_id>/`；默认 run_id 为 `pilot_v1` 或 `test_v1`。命令示例从仓库根执行，`python` 指已激活的基准环境；模型 worker 使用 `model_lock.json` 中的独立解释器。不得修改 shell 默认 Python。

核心文件契约：

```text
families.tsv:
family_id,split_group_id,source,assembly,chrom,start,end,split,model_fold_status

cases.tsv:
case_id,family_id,split_group_id,source,split,truth_kind,comparison,
event_class,anchor_bp,width_bp,alpha_a,alpha_b,kernel,
exposure_a,exposure_b,seed_a,seed_b,generation_status

truth.tsv:
case_id,truth_id,chrom,anchor_bp,event_class,eval_region_id,generation_hash

generation_attempts.tsv:
attempt_id,family_id,requested_class,realized_state,status,reason,qc_hash

predictions.tsv:
case_id,prediction_id,chrom,summit_bp,point_state,tier,source_table

case_status.tsv:
case_id,generation_status,pipeline_status,failed_stage,prediction_count,
truth_count,eval_bp,config_sha256,pipeline_sha
```

CSV 文本示意实际使用 TSV；坐标 0-based、半开区间，锚点和 summit 是单点。仅 `truth_kind=controlled` 进入主要成绩。完整生成审计与锁文件用 JSON，所有矩阵用 NPZ/HDF5，避免写进 TSV。

## Task 1: 固定版本、输入身份和运行契约

**Files:** Create `boundary_benchmark/contracts.py`, `__init__.py`, `__main__.py`, `config/benchmark.yaml`, `config/environment.yml`, `.gitignore`, `tests/test_contracts.py`, `README.md`。

**Interfaces:**
- `validate_config(config: dict) -> None`
- `validate_cases(cases: pandas.DataFrame, families: pandas.DataFrame) -> None`
- `lock_inputs(config_path: pathlib.Path, outdir: pathlib.Path) -> dict`
- CLI `python -m boundary_benchmark inspect --config boundary_benchmark/config/benchmark.yaml --run pilot_v1`

- [ ] 写出以下科学配置；设备路径写入忽略的 `boundary_benchmark/local/inputs.json`，不进入规范配置。棉花源从固定提交 manifest 的 H1398、L134 两个现有样本开始核实；两者仅作为不同背景，不能把它们互相比当作结构阴性。人类优先复用已核实 hg38 FASTA，否则实施时从 UCSC hg38 官方来源获取并记录实际 SHA256。

```yaml
schema_version: 1
pipeline_commit: 8124cdf4080163d23c0ab5a1557b0dc813516453
meltron_commit: ad3461e8c1c7c9baeb0df48bf33121aabfbf7e0c
seed: 20261103
model_backend: akitav2_tensorflow
model_target: HFF
resolution_bp: 4000
mcool_resolutions: [4000, 8000, 20000]
carrier_bp: 6400000
eval_interval: [600000, 5800000]
anchor_interval: [2800000, 3600000]
width_bp: 200000
class_labels: [gained_in_B, lost_in_B, strengthened_in_B, weakened_in_B]
alpha_presence: [0.6, 1.2, 1.8]
alpha_weak: 0.6
alpha_stronger: [0.9, 1.2, 1.8]
independent_qc:
  radii_bp: [80000, 120000, 160000]
  absent_abs_max: 0.10
  present_min: 0.25
  supporting_radii: 2
sampling: poisson
baseline_contacts_8_512kb: 5000000
knn_k: 10000
calibration_families_per_source: 64
calibration_pairs_per_family: 4
pilot_families_per_source: 4
test_families_per_source: 64
matching_tolerance_bp: 16000
matching_sensitivity_bp: [8000, 32000]
bootstrap_repetitions: 2000
sequence_challenge_families: 12
sequence_challenge_edits_per_family: 2
max_full_comparisons_in_parallel: 2
```

- [ ] 写先失败的契约测试，至少覆盖：未知版本、重复 case ID、同组跨集合、4096 冒充主流程网格、truth_kind 混入、相同 seed 被用于 A/B 独立抽样。

```python
import pytest
from boundary_benchmark.contracts import validate_config

def test_frozen_pipeline_rejects_4096():
    config = {"resolution_bp": 4096,
              "mcool_resolutions": [4096, 8192, 20480]}
    with pytest.raises(ValueError, match="4000"):
        validate_config(config)
```

- [ ] 实现类型检查与显式错误码：`INPUT_MISSING`、`SPLIT_LEAKAGE`、`GRID_UNSUPPORTED`、`DUPLICATE_ID`。`inspect` 只检查文件/元数据，不安装、不启动预测；输出 `inputs.lock.json`、`pipeline_lock.json` 和缺失项。
- [ ] 运行 `python -m pytest boundary_benchmark/tests/test_contracts.py -q`；期望所有断言通过。再运行上述 inspect 命令；缺失模型时报告未就绪，不能给出 ready=true。
- [ ] 提交本任务新增文件，提交信息 `feat(benchmark): define frozen boundary benchmark contracts`；不提交任何生产文件。

## Task 2: 接入一个官方 TF AkitaV2 模型并通过单位/几何闸门

**Files:** Create `boundary_benchmark/model.py`, `tests/test_model_contract.py`；扩展 `__main__.py` 的 `model-inspect`、`model-smoke`。

**Interfaces:**
- `resolve_model_assets(asset_dir: Path, target: str) -> dict`
- `predict_native(sequence: str, model_lock: dict) -> tuple[numpy.ndarray, numpy.ndarray, dict]`，返回 log-map、有效像素 mask、绝对坐标/裁剪/单位 metadata。
- `to_ratio(log_map: numpy.ndarray, log_base: str) -> numpy.ndarray`

- [ ] 从官方 v2 README 对应 GCS 前缀列出模型、参数、目标表、fold 文件，先保存资源清单，再获取一个人类模型及必需元数据。固定源码提交与文件 SHA256；不默认下载全部模型或 tfrecords。
- [ ] 在独立环境验证官方加载路径，读取而非猜测输入长度、native bin、crop、diagonal offset、human head 与 HFF target index。安装/worker日志写入 run evidence；不要把旧 v1 Keras 兼容补丁直接复制到 V2。
- [ ] 写单位换算的先失败测试与完整核心函数：

```python
import numpy as np

def to_ratio(log_map, log_base):
    values = np.asarray(log_map, dtype=np.float64)
    if log_base == "e":
        return np.exp(values)
    if log_base == "2":
        return np.exp2(values)
    raise ValueError("MODEL_UNITS_UNRESOLVED")

def test_bases_produce_the_same_ratio():
    ratio = np.array([0.5, 1.0, 2.0])
    np.testing.assert_allclose(to_ratio(np.log(ratio), "e"), ratio)
    np.testing.assert_allclose(to_ratio(np.log2(ratio), "2"), ratio)
```

- [ ] 用选定训练预处理、配套参数和官方示例建立 `log_base_evidence`。若自然对数/二底数冲突无法解决，输出 `blocked_units` 并停止本任务，不按图形好看或往返相关性选择底数。
- [ ] 运行 `python -m boundary_benchmark model-smoke --run pilot_v1`：同一有效序列预测两次，最大差异容差 `1e-5`；用模型元数据重建矩阵，检查对称性、有效坐标和 HFF 通道；保存官方示例与新适配同输入的数值比较。未跑真实推理只能标 unit-tested，不能标模型验收通过。
- [ ] 运行 `python -m pytest boundary_benchmark/tests/test_model_contract.py -q`；提交 `feat(benchmark): add verified AkitaV2 prediction backend`。

## Task 3: 连续背景与质量守恒的 4 kb 转换

**Files:** Create `boundary_benchmark/backgrounds.py`, `rebin.py`, `tests/test_backgrounds.py`, `tests/test_rebin.py`；扩展 CLI `backgrounds`。

**Interfaces:**
- `select_families(inputs_lock: dict, config: dict) -> pandas.DataFrame`
- `build_expectation(family: dict, model_lock: dict, config: dict) -> tuple[numpy.ndarray, numpy.ndarray, dict]`
- `overlap_weights(source_edges: numpy.ndarray, target_edges: numpy.ndarray) -> numpy.ndarray`
- `rebin_unique_contacts(upper: numpy.ndarray, weights: numpy.ndarray) -> numpy.ndarray`

- [ ] 按规范选择连续 6.4 Mb 区域。重叠/邻近/同源组整组分配 calibration/development/test；保存候选拒绝原因，禁止依据目标检测器是否报出边界选背景。
- [ ] 棉花用同距离带五点均值拟合非负期望；人类以 262144 bp stride 调用 T2，先转 ratio 再按有效像素融合，距离 512 kb 外用共同解析背景。存储每个像素的模型覆盖数及背景来源掩码。未知近距离像素不能填成预测零。
- [ ] 建立坐标重叠矩阵并实现以下接触质量核心；对未完整覆盖的边界 bin，单独记录裁剪质量，不能强行归一恢复丢失部分。

```python
import numpy as np

def overlap_weights(source_edges, target_edges):
    s = np.asarray(source_edges, dtype=float)
    t = np.asarray(target_edges, dtype=float)
    if np.any(np.diff(s) <= 0) or np.any(np.diff(t) <= 0):
        raise ValueError("BIN_EDGES_NOT_INCREASING")
    overlap = np.maximum(0.0, np.minimum(t[1:, None], s[None, 1:])
                         - np.maximum(t[:-1, None], s[None, :-1]))
    return overlap / np.diff(s)[None, :]

def rebin_unique_contacts(upper, weights):
    upper = np.asarray(upper, dtype=float)
    symmetric = (upper + upper.T) / 2.0
    out = weights @ symmetric @ weights.T
    return 2.0 * np.triu(out, 1) + np.diag(np.diag(out))

def test_contact_mass_including_new_diagonal_is_conserved():
    upper = np.array([[0., 4., 6.], [0., 0., 2.], [0., 0., 0.]])
    w = overlap_weights([0, 2048, 4096, 6144], [0, 4000, 6144])
    result = rebin_unique_contacts(upper, w)
    np.testing.assert_allclose(result.sum(), upper.sum())
```

- [ ] 增加非零源对角线、部分覆盖损失、单个接触手算、对称性、mask 传播与锚点定位测试。可用度按区间面积加权；目标近距离 pixel 有效覆盖低于 99% 则标不可用，不能当零用于独立 QC。
- [ ] 运行 `python -m pytest boundary_benchmark/tests/test_backgrounds.py boundary_benchmark/tests/test_rebin.py -q`。
- [ ] 运行 `python -m boundary_benchmark backgrounds --run pilot_v1 --stage engineering`；输出两个来源各一份载体及转换审计。质量守恒相对误差≤`1e-10`（排除已记录裁剪），锚点误差≤4000 bp，对比变化方向不反转。
- [ ] 提交 `feat(benchmark): build continuous backgrounds and coordinate-aware rebinning`。

## Task 4: 四类生成与检测前冻结真值

**Files:** Create `boundary_benchmark/generate.py`, `tests/test_generation.py`；扩展 CLI `generate`。

**Interfaces:**
- `boundary_kernel(bin_centres: numpy.ndarray, anchor_bp: int, width_bp: int, shape: str) -> numpy.ndarray`
- `boundary_state(base: numpy.ndarray, kernel: numpy.ndarray, alpha: float) -> numpy.ndarray`
- `independent_boundary_qc(expectation: numpy.ndarray, valid: numpy.ndarray, anchor_bp: int, config: dict) -> dict`
- `generate_cases(families: pandas.DataFrame, config: dict, stage: str) -> pandas.DataFrame`

- [ ] 写局部性、对称性与强度方向的先失败测试，使用完整的状态变换核心：

```python
import numpy as np

def boundary_state(base, kernel, alpha):
    if alpha < 0 or np.any(kernel < 0) or np.any(kernel > 1):
        raise ValueError("INVALID_BOUNDARY_STATE")
    return np.asarray(base, dtype=float) * np.exp(-alpha * kernel)

def test_changes_are_confined_to_cross_boundary_pixels():
    base = np.ones((4, 4))
    kernel = np.zeros((4, 4))
    kernel[:2, 2:] = 1
    kernel[2:, :2] = 1
    weak = boundary_state(base, kernel, 0.6)
    strong = boundary_state(base, kernel, 1.2)
    np.testing.assert_array_equal(strong[kernel == 0], base[kernel == 0])
    assert np.all(strong[kernel > 0] < weak[kernel > 0])
    np.testing.assert_array_equal(strong, strong.T)
```

- [ ] 构造矩形和两侧余弦乘积 K；采用设计文档状态表形成四类。先生成期望状态、运行独立 q 判据，再抽样；不能用目标流程的边界结果给状态命名。
- [ ] 独立 q 每个距离带需要至少十个跨侧和十个同侧有效 pixel；三个半径中至少两个满足状态条件。缺少足量距离带时返回 `unevaluable_generation`，不当作无边界。可用性规则与 q 阈值写入配置 hash。
- [ ] 添加三类关键测试：0→present 与 weak→strong 标签不同；未达到存在标准不自动命名 gained；生成 QC 失败保留尝试记录且不计结构阴性。
- [ ] 运行 `python -m pytest boundary_benchmark/tests/test_generation.py -q`，再运行 `python -m boundary_benchmark generate --run pilot_v1 --stage engineering`；校验 truth 写出先于 pipeline 清单，目标掩码外期望精确相同，所有尝试均有状态。
- [ ] 提交 `feat(benchmark): generate four boundary states with independent truth`。

## Task 5: 独立抽样、三类阴性与三层 mcool

**Files:** Create `boundary_benchmark/counts.py`, `tests/test_counts.py`；扩展 CLI `counts`。

**Interfaces:**
- `sample_unique_contacts(expectation: numpy.ndarray, exposure: float, seed: int) -> numpy.ndarray`
- `write_multires_counts(upper: numpy.ndarray, valid: numpy.ndarray, family: dict, output: Path) -> dict`
- `validate_mcool(path: Path, resolutions: list[int]) -> dict`

- [ ] 实现上三角独立 Poisson 抽样；共用 U 推导的曝光因子，不分别归一 A/B。自比较复用同一个输出文件；独立阴性必须生成两个不同 seed 的样本。

```python
import numpy as np

def sample_unique_contacts(expectation, exposure, seed):
    lam = np.asarray(expectation, dtype=float)
    if exposure <= 0 or not np.isfinite(lam).all() or (lam < 0).any():
        raise ValueError("INVALID_POISSON_EXPECTATION")
    upper = np.triu(lam, 2)
    return np.random.default_rng(seed).poisson(exposure * upper).astype(np.int64)

def test_sampling_is_reproducible_and_excludes_diagonals():
    expected = np.full((6, 6), 100.)
    a = sample_unique_contacts(expected, 1., 123)
    b = sample_unique_contacts(expected, 1., 123)
    np.testing.assert_array_equal(a, b)
    assert not np.tril(a, 1).any()
```

- [ ] 不可用像素在调用 sampler 前填零仅用于存储，不丢失独立 mask；真实零和不可用保持不同元数据。两端 mask 相同，采样后出现全零行不加伪计数。
- [ ] 用 cooler 写 4000 bp 整数上三角，聚合 8000/20000 bp；每层独立平衡并验证 weight、长度、坐标、总接触数与 NaN 比例。禁止4k→10k非整数倍率聚合请求。
- [ ] 增加曝光比例统计、阴性同一期望、阳性掩码外同期期望、无负数、最后不完整 bin、全零行无伪造修复的测试。真实 mcool 验收需读取文件内容，不只判断路径存在。
- [ ] 运行 `python -m pytest boundary_benchmark/tests/test_counts.py -q`；运行 `python -m boundary_benchmark counts --run pilot_v1 --stage engineering`，产出两条件三层 mcool 和 mask sidecar。
- [ ] 提交 `feat(benchmark): sample contact counts and technical controls`。

## Task 6: 冻结主流程快照与最终注释目标

**Files:** Create `boundary_benchmark/workflow.py`, `tests/test_workflow_contract.py`；扩展 CLI `prepare-workflow`, `dry-run`, `run-case`。

**Interfaces:**
- `prepare_snapshot(repo: Path, run_dir: Path, config: dict) -> dict`
- `write_case_config(snapshot: Path, case: dict, background_files: dict) -> dict`
- `final_target(comparison: str) -> str`
- `workflow_command(snapshot: Path, targets: list[str], dry_run: bool) -> list[str]`

- [ ] 从固定提交导出工作流并展开固定 Meltron gitlink，复制本次输入和配置；源码文件必须逐一与固定提交 blob 对比。配置只允许输入/输出/背景路径、三层输入分辨率清单、染色体、线程、绘图开关差异。科学阈值白名单为空。
- [ ] 固定最终目标函数与测试：

```python
def final_target(comparison):
    return (f"results/multiscale/r4000/{comparison}/is_change/"
            f"{comparison}_is_change_loci.boundary_annotated.tsv")

def test_target_is_final_annotation_not_candidate_union():
    assert final_target("A_vs_B") == (
        "results/multiscale/r4000/A_vs_B/is_change/"
        "A_vs_B_is_change_loci.boundary_annotated.tsv")
```

- [ ] manifest 用 `sample_id,cool_uri,assembly`，比较 YAML 用 `name,sample_a,sample_b`；显式生成 chroms 文件。检测残留 `data/manifest_mcool.tsv` 来源，不覆盖其他运行快照。
- [ ] `workflow_command` 使用下面的参数数组；执行端调用 `subprocess.run(command, cwd=snapshot, check=True)`，保留退出状态和日志。禁止调用 `clean`，禁止输出写到原生产目录。

```python
def workflow_command(snapshot, targets, dry_run):
    if not targets or any(target == "clean" for target in targets):
        raise ValueError("EXPLICIT_SAFE_TARGETS_REQUIRED")
    command = ["snakemake", "--snakefile", "Snakefile", "--cores", "16",
               "--rerun-incomplete"]
    if dry_run:
        command.append("--dry-run")
    return command + list(targets)
```
- [ ] 测试科学配置变化会被拒绝，manifest override不串样，源码 hash 不符停止；预先针对 6.4 Mb 的20kb TAD 分窗核验无负坐标。再以真实数据运行该分辨率的一条 TAD 路径，空边界结果可接受，崩溃或负坐标不可接受。
- [ ] 运行 `python -m pytest boundary_benchmark/tests/test_workflow_contract.py -q`；`python -m boundary_benchmark prepare-workflow --run pilot_v1`；校准池就绪后运行 `python -m boundary_benchmark dry-run --run pilot_v1 --stage engineering`，核查 raw/balanced×三层TAD、IS、matching和最终point_state均在依赖路径中。
- [ ] 提交 `feat(benchmark): run the frozen full boundary workflow in isolation`。

## Task 7: 独立建设五尺度 null 校准池

**Files:** Create `boundary_benchmark/calibration.py`, `tests/test_calibration.py`；扩展 CLI `calibrate`。

**Interfaces:**
- `metric_targets(comparison: str) -> list[str]`
- `assemble_background(metric_files: list[Path], families: pandas.DataFrame, scale: int) -> pandas.DataFrame`
- `audit_background(path: Path, scale: int, snapshot: Path) -> dict`

- [ ] 只对 calibration families 生成同结构独立抽样。每来源64背景×四对样本为初始池，cotton/human 分目录；模型、曝光和处理与对应测试来源一致。
- [ ] 通过固定主流程的明确上游文件目标运行到窗口指标，不能调用 KNN 建自己的背景：

```python
def metric_targets(comparison):
    return [
        f"results/window_scales/r4000/w{n}/window_compare/{comparison}/"
        f"{comparison}_window_pair_metrics.tsv"
        for n in (25, 50, 75, 100, 125)
    ]
```

- [ ] 合并后保留真实 comparison/chrom/start/end，不复制行或重命名重复行凑 K；检查所需12列、有限数值、合法步长、来源和拆分组。若任何尺度不足10000条，增加16背景一批，仍只从 calibration 候选流获取。
- [ ] 用固定源码验证器验收各尺度；例如在快照工作目录执行：

```bash
python scripts/validate_knn_background.py --background calibration/human/w125.tsv --resolution-bp 4000 --window-bins 125 --step-bins 25 --knn-k 10000 --out calibration/human/w125.audit.json
```

- [ ] 测试9999 finite rows拒绝、重复逻辑键拒绝、test family泄漏拒绝、错误步长拒绝；输出各来源每尺度记录数和独立背景数。
- [ ] 运行 `python -m pytest boundary_benchmark/tests/test_calibration.py -q`；真实校准建设由 `python -m boundary_benchmark calibrate --run pilot_v1` 生成/执行任务清单，调度遵守现有 HPC 规范。
- [ ] 提交 `feat(benchmark): calibrate source-matched null backgrounds`。

## Task 8: 一对一定位与四类联合评分

**Files:** Create `boundary_benchmark/evaluate.py`, `tests/test_evaluate.py`；扩展 CLI `evaluate`。

**Interfaces:**
- `match_positions(truth: pandas.DataFrame, predictions: pandas.DataFrame, tolerance_bp: int) -> pandas.DataFrame`
- `score_cases(cases: pandas.DataFrame, truth: pandas.DataFrame, predictions: pandas.DataFrame, statuses: pandas.DataFrame, tolerance_bp: int) -> dict[str, pandas.DataFrame]`
- `ratio_or_nan(numerator: int, denominator: int) -> float`

- [ ] 对每comparison/chrom建立合法距离≤tol的二分图，最大匹配数量优先，再最小总距离。可用 SciPy assignment 加 dummy：未匹配罚分须大于全部合法边代价之和，非法边代价更大；同距离按ID排序保证稳定。类型不能进入匹配代价。
- [ ] 先写下面能揭露贪心错误的测试，再实现匹配：

```python
import pandas as pd
from boundary_benchmark.evaluate import match_positions

def test_maximum_cardinality_precedes_nearest_individual_match():
    truth = pd.DataFrame({"truth_id": ["t0", "t1"],
                          "chrom": ["c", "c"], "anchor_bp": [0, 10]})
    pred = pd.DataFrame({"prediction_id": ["p0", "p1"],
                         "chrom": ["c", "c"], "summit_bp": [6, 14]})
    matched = match_positions(truth, pred, tolerance_bp=6)
    assert set(zip(matched.truth_id, matched.prediction_id)) == {
        ("t0", "p0"), ("t1", "p1")}
```

- [ ] 再写确定答案测试：100真值、90预测、80位置匹配、65类型正确，应得到定位 P=80/90、R=.8，联合P=65/90、R=.65。覆盖重复调用FP、错类同时计真实类FN与预测类FP、所有not_at_boundary仍计预测总数、空truth阴性FP、pipeline失败不静默删truth。
- [ ] pipeline基础设施失败要保留失败状态并补跑；补跑后仍无法完成则报告覆盖率与保守召回（该例真值计未恢复），并给出完成样本条件指标，不能把缺失输出当“成功报零”。
- [ ] 导出 `matches.tsv`、`unmatched_truth.tsv`、`unmatched_predictions.tsv`、`metrics_detection.tsv`、`metrics_joint.tsv`、`confusion.tsv`、`negative_fp.tsv`、`case_status.tsv`。仅主表primary；preliminary另列文件。
- [ ] 运行 `python -m pytest boundary_benchmark/tests/test_evaluate.py -q`；小型确定答案验收不需要Akita或HPC。提交 `feat(benchmark): score localization and boundary types without hidden misses`。

## Task 9: 14例通路与104例科学 pilot

**Files:** 扩展 `boundary_benchmark/report.py`, `tests/test_end_to_end_contract.py`, `README.md`；扩展 CLI `pilot`, `resource-report`。

**Interfaces:**
- `audit_run(run_dir: Path) -> dict`
- `resource_report(statuses: pandas.DataFrame, benchmarks: list[Path]) -> dict`
- `pilot_manifest(families: pandas.DataFrame, config: dict, stage: str) -> pandas.DataFrame`

- [ ] 先生成每来源一个载体×四类+三阴性=14例，冻结清单和truth hash。按T6明确最终目标运行，记录退出码及每层产物；不以Snakemake日志出现success代替最终表内容检查。
- [ ] 独立验证20kb分窗、mcool weight、CWorld尺度、最终point_state来源、全truth分母和生成mask。自比较出现非零差异或结构调用必须先追查，不能直接进入扩大阶段。
- [ ] 再生成每来源4个development背景×13例=104例：新增/消失使用alpha=0.6、1.2；增强/减弱使用0.6↔0.9、0.6↔1.2；阴性为一个自比较、两对独立同深度抽样、B深度为0.5和0.25的两例。允许检查生成协议是否合理，但禁止按检测成绩挑测试阈值或删难例。所有协议修改生成新版本和清单，旧结果保留。
- [ ] 在资源表记录模型推理时间、每尺度窗口指标时间、六路TAD时间、峰值RSS、磁盘量和成功率；按正式清单推算总 core-hours 与磁盘。任务提交数量由清单驱动，最大同时两对完整比较；不预估固定几分钟完成。
- [ ] 运行顺序：

```bash
python -m boundary_benchmark pilot --run pilot_v1 --stage engineering
python -m boundary_benchmark pilot --run pilot_v1 --stage development
python -m boundary_benchmark evaluate --run pilot_v1
python -m boundary_benchmark resource-report --run pilot_v1
```

- [ ] `audit_run` 必须输出 `counts_match_manifest=true`、`truth_frozen_before_detection=true`、`full_endpoint_verified=true` 和各未完成案例的显式列表；integration测试若跳过，不可标整体验收成功。
- [ ] 提交工具/小型验收清单与资源摘要，信息 `feat(benchmark): validate the full controlled pilot`；大矩阵与模型留在忽略目录。

## Task 10: 等长序列挑战与模型参考标签

**Files:** Create `boundary_benchmark/challenge.py`, `tests/test_challenge.py`；扩展 CLI `challenge-generate`, `challenge-review`, `challenge-run`。

**Interfaces:**
- `edit_equal_length(sequence: str, start: int, replacement: str, end: int) -> str`
- `make_challenge_manifest(families: pandas.DataFrame, config: dict) -> pandas.DataFrame`
- `validate_reference_labels(labels: pandas.DataFrame) -> None`

- [ ] 只在受控主通路完成后建立12背景×2编辑的24例挑战。使用可信motif注释与实际原基因组坐标；不把预测差异最大的一行自动标成四类真值。
- [ ] 编写并测试完整等长编辑核心：

```python
def edit_equal_length(sequence, start, replacement, end):
    if not 0 <= start < end <= len(sequence):
        raise ValueError("EDIT_OUT_OF_RANGE")
    if len(replacement) != end - start:
        raise ValueError("EDIT_MUST_PRESERVE_LENGTH")
    return sequence[:start] + replacement + sequence[end:]

def test_edit_preserves_unedited_coordinates():
    original = "AACCGGTT"
    edited = edit_equal_length(original, 2, "TT", 4)
    assert edited == "AATTGGTT"
    assert len(edited) == len(original)
    assert edited[4:] == original[4:]
```

- [ ] 在检测前导出盲法审查图及表，填写 `intended_edit,realized_class,reference_label_status,reviewer,review_time,annotation_scope`。允许no_clear_change/complex/uncertain，保持全部编辑分母。不能让待测检测器提供参考标签。
- [ ] 若annotation_scope仅目标位点，报告目标召回/类型一致性，禁止产生该层完整precision；只有全评分域注释完成才允许完整定位评分。增加该门禁的失败测试。
- [ ] 运行 `python -m pytest boundary_benchmark/tests/test_challenge.py -q`；执行 `challenge-generate`、`challenge-review` 后才能 `challenge-run`。无需将模型无效编辑改标技术阴性。
- [ ] 提交 `feat(benchmark): add independently annotated sequence challenges`。

## Task 11: 锁定测试、统计报告与验收

**Files:** 扩展 `boundary_benchmark/report.py`, `tests/test_report.py`, `README.md`；扩展 CLI `freeze-test`, `run-test`, `report`, `audit`。

**Interfaces:**
- `freeze_test_manifest(cases: pandas.DataFrame, output: Path) -> dict`
- `bootstrap_by_group(matches: pandas.DataFrame, cases: pandas.DataFrame, repetitions: int, seed: int) -> pandas.DataFrame`
- `write_report(run_dir: Path) -> dict`

- [ ] 在看测试检测结果前锁定每来源64独立背景、四类中等幅度和两种阴性的768例主清单；另固定16背景/来源的稳健性子集。给每个额外比较明确分析轴，避免无意展开全因子组合。
- [ ] 以split_group_id做2000次bootstrap，整组采样全部派生例；棉花/人类、受控/挑战、主要/稳健性结果分别出表。以group数核对独立样本量，不能按像素、重叠窗口或技术重复计算过窄CI。
- [ ] 至少输出：定位P/R/F1、联合P/R/F1、四类macro-F1、类型表含miss/unsupported、定位误差、阴性FP/Mb、强度/深度曲线、生成成功率、候选/定位/类型阶段损失、未完成率和资源报告。
- [ ] 固定seed从预定义strata取图，包含成功、漏检、错分及阴性误报；同时展示生成期望差异和归一化后差异。不得用热图保留集合代替完整评分集合。
- [ ] 写报告测试：复制同一family技术重复不会增加独立背景数；空预测不丢truth；未知类型不消失；相同group重复抽样保持组内所有案例；无完整标注的挑战不输出precision。
- [ ] 执行：

```bash
python -m boundary_benchmark freeze-test --run test_v1
python -m boundary_benchmark run-test --run test_v1
python -m boundary_benchmark report --run test_v1
python -m boundary_benchmark audit --run test_v1
```

- [ ] 最终提交 `docs(benchmark): publish reproducible boundary benchmark protocol and evidence`。完成声明必须区分实现验收、模型加载、pilot和正式结果；当前文档写完不表示其中任何实验已运行。

## 停止与恢复规则

| 条件 | 行为 |
|---|---|
| 模型单位/裁剪/通道未核实 | 停在T2，不做counts |
| 4k转换失真或载体20kb TAD无效 | 停在T3/T6，不缩小标准掩盖问题 |
| 校准背景不足10000/尺度 | 增加独立校准背景，不降K、不复用test |
| 生成结构不满足固定状态定义 | 记录生成失败，不计阴性；不运行检测选成功样本 |
| 抽样后QC淘汰或检测漏检 | 留在预注册分母，并追踪失败阶段 |
| 基础设施失败 | 可恢复重跑，保留状态/日志；缺失结果不得当作成功无调用 |
| 发现需修改生产算法 | 另建适配/修复分支，重新明确比较对象；本基准不得悄悄替换冻结master |
| 资源预测无法支持正式规模 | 保留已验证pilot与预算，报告正式评估未执行；不把小pilot称正式成绩 |

## 计划覆盖自检

| 设计要求 | 实施任务 |
|---|---|
| 版本/隔离/输入/分组 | T1、T6 |
| AkitaV2预训练、单位、fold、HFF与几何 | T2、T3 |
| 连续载体、真正4k与模拟计数 | T3、T5 |
| 四类状态与独立真值、阴性 | T4、T5 |
| 来源匹配校准与冻结主参数 | T7 |
| 最终定位与point_state、失败分母 | T6、T8、T9 |
| 独立序列挑战 | T10 |
| 分组CI、图件、资源、完整验收 | T9、T11 |

本计划优先实现受控主基准，之后实施补充挑战；不用新ROC分数、Semifreddo或模型重训扩大首轮范围。
