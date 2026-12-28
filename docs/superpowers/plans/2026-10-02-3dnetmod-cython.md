# 3DNetMod Cython Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 将一轮 Louvain 节点移动编译为可选 Cython 内核，在科学结果严格一致、20 CPU 和原内存额度内，验证整染色体的实际增量收益。

**Architecture:** Python 保留随机排列、初始化、外层循环、社区聚合和输出；一个小型适配器在修改状态前判断输入适用域，并调用单线程 Cython sweep 或原 Python sweep。冻结原始科学参照 O、增量基线 P、候选 C，分别证明 O↔P 和 P↔C；正式性能只衡量 P↔C。

**Tech Stack:** CPython 3.11.16、NumPy 1.26.4、既有 SciPy/pandas/scikit-learn/Cooler；Cython 3.0.12、setuptools 75.8.0、wheel 0.45.1；GCC 10.3.1、ARM aarch64、pytest、Donau。

## Global Constraints

- 最终 TAD、关键中间结果和随机状态严格一致；先以 Cython 编译 Louvain 节点移动循环，完成完整验收，再决定是否单独设计社区聚合优化。
- 本阶段保留原社区聚合求和、初始化、重标号、RNG、日志、GPS/MMCP/HSVM、collector 和边界处理；不同时调整任务调度、gamma、种子数量、窗口、分辨率或精度。
- 不加入 GPU、OpenMP、嵌套进程池、通用缓存框架或全函数自动编译。
- 数组 shape 和 dtype 相同；NaN 位置相同；所有非 NaN 数据的字节相同，包括正负零及无穷符号。NaN 的内部 payload 位不属于比较契约。
- 整数标签和序列原样比较，不先重编号或排序，不使用 allclose。科学文件必须集合和字节一致，保留行序及重复记录。
- 每作业最多 20 CPU，内核单线程，沿用原内存申请和数值库线程限制。记录原始 reqMem/allocMem=128、limitMem=102400；不猜测字段单位、不提高申请。
- OMP_NUM_THREADS=1、MKL_NUM_THREADS=1、OPENBLAS_NUM_THREADS=1、OMP_MAX_ACTIVE_LEVELS=1、NUMEXPR_MAX_THREADS=256。
- `PY3_LOUVAIN_BACKEND=python|cython`，未设置时默认为 python。缺失扩展、ABI 不匹配或非法选项立即明确报错，不能因导入失败悄悄退回 Python。
- 数值守卫必须在任何数组修改前完成。不支持域使用同一 permutation 回退；实际内核错误须抛出，不能部分修改后重跑 Python。
- 对本轮 B、Hnm、H、Hm 的所有元素，要求绝对值不超过 `float64_max / (8 * (n + 1))`；非有限输入、自定义 NumPy 错误策略和不受支持浮点环境回退。
- 不为每个节点或每轮建立新的 O(n²) 数据副本。守卫、统计及普通扩展导入成本计入正式计时。
- GCC 显式使用 `-fno-fast-math`、`-ffp-contract=off`，无重关联、`-Ofast`、`-march=native`、FTZ；编译选项不能替代实际等价测试。
- 固定已有数值库，不升级原 Conda/验证环境。构建依赖独立；计算节点离线构建，下载在登录节点，科学计算经 Donau。
- 验证进程须记录 `sys.flags.optimize == 0` 和 `__debug__`；关键验收比较使用显式异常，不能仅依赖裸 assert。
- 完整冷启动和缓存上下文重算分别至少三次配对，顺序 P→C、C→P、P→C；每组有效配对均更快，且各自候选最慢值低于对照最快值，才可声明稳定整体收益。
- 一旦出现科学差异，停止该候选的性能验收。无法严格一致或稳定提速则撤回候选、保留证据；不扩大到社区聚合以补救本阶段。
- 不自动改变现有生产默认值、合并、推送、发布安装包或批量重跑样本。

---

## 状态、路径与交付边界

用户于 2026-10-02 确认书面设计并要求编写计划。设计来源：`docs/superpowers/specs/2026-10-02-3dnetmod-cython-design.md`。以下均为待执行步骤；编写本计划不代表安装、构建、代码改动或作业已经执行。

本计划路径相对 **未来隔离工作树**，实验路径用下列变量。执行时先用 using-git-worktrees 技能创建工作树；已有名称不得覆盖，使用新的后缀并统一更新保存的 env.sh。

```bash
PROJECT=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff
CYWORK=$PROJECT/.worktrees/3dnetmod-cython
CYEXP=$PROJECT/tmp/3dnetmod-cython-20261002
P1=$PROJECT/tmp/3dnetmod-exact-performance-20260929
P2=$PROJECT/tmp/3dnetmod-phase2-performance-20261001
FROZEN_PY=$P1/validation-env/bin/python
ORIGINAL=7c4dd8a5f785b75bd7844c12c0eeaa2f2b146dcc
BASELINE=bec8f4e1146531f9b564fef8ec74e1af7829470d
```

分支为 `codex/3dnetmod-cython`，起点严格为 BASELINE；不能直接从另一个优化分支的移动 HEAD 开始。`.worktrees` 若不适合当前仓库，按工作树技能选择允许的隔离位置，记录实际 CYWORK。原实验、现有优化工作树和生产输出只读。计划/设计在当前文档分支，实施时将这两份文档复制到新分支；不能为取得文档而合并当前分支全部改动。

| 文件 | 唯一职责 |
| --- | --- |
| `scripts/python3_3dnetmod/genlouvain.py` | 唯一算法接入点：将原节点循环替换为一次 sweep 调用 |
| 新 `scripts/python3_3dnetmod/_genlouvain_backend.py` | 原 Python sweep、类型/布局守卫、后端加载与选择 |
| 新 `scripts/python3_3dnetmod/_genlouvain_sweep.pyx` | 数值/索引预检、单线程原位移动；不使用 NumPy C API |
| 新 `scripts/python3_3dnetmod/_genlouvain_stats.py` | 每进程少量诊断计数；不改科学结果或池生命周期 |
| 新 `scripts/python3_3dnetmod/setup_cython.py` | 单一提前构建入口；扩展输出到指定隔离目录 |
| 新 `env/3dnetmod-cython-build.txt` | 固定三个构建包版本 |
| 新 `test/tad/test_3dnetmod_cython.py` | Python 抽取、sweep、全函数、守卫、错误及真实路径测试 |
| 新 `test/tad/cython_exact.py` | 不依赖 assert 的递归严格比较及科学文件比较 |
| 新 `test/tad/test_3dnetmod_cython_diagnostics.py` | worker 计数完整性、fork/退出及负例 |
| 新 `docs/performance/3dnetmod-cython-performance.md` | 最终 accept/reject、原始重复、构建和启用/切回说明 |
| `$CYEXP/{snapshots,build,wheelhouse,reports,jobs,diagnostics}` | 冻结快照、构建产物、作业及全部实验原始证据，不提交大文件 |

**依赖顺序：** Task 1 → Task 2 → Task 3 → Task 4 → Task 5 → Task 6 → Task 7。Task 3 构建准备与 Task 4 独立统计模块可由不同实施者并行；同一文件只有一个负责人。正式配对由一个负责人顺序执行，避免相互争用。每个代码任务完成后先规格审查再代码审查；审查者不同时担任该任务实施者。

## Task 1：固定基线、隔离环境和会拒绝错误的比较器

**Files:** Create `test/tad/cython_exact.py`；Create `$CYEXP/env.sh`、`reports/inputs.json`、`reports/sources.json`、`reports/build-lock.json`；只读原 P1/P2 材料。

**Interfaces:** 后续统一使用 `exact(left, right, path='root') -> None`、`science_files(left: Path, right: Path, sections: tuple[str, ...]) -> int`；失败抛 AssertionError。冻结快照位于 `$CYEXP/snapshots/{original,python,candidate}/scripts/`；candidate 只能在提交并记录 SHA 后创建。

- [ ] **1. 创建隔离空间并保存 env.sh。** 先确认新目录不存在，按技能创建工作树；以下脚本在工作树创建之后执行，不覆盖旧目录。

```bash
mkdir "$CYEXP"
mkdir "$CYEXP/reports" "$CYEXP/snapshots" "$CYEXP/build" "$CYEXP/wheelhouse" "$CYEXP/jobs" "$CYEXP/diagnostics"
mkdir "$CYEXP/snapshots/original" "$CYEXP/snapshots/python"
git -C "$CYWORK" archive "$ORIGINAL" scripts test/tad | tar -x -C "$CYEXP/snapshots/original"
git -C "$CYWORK" archive "$BASELINE" scripts test/tad | tar -x -C "$CYEXP/snapshots/python"
cp "$P1/reports/five-mb-selection.json" "$CYEXP/reports/"
cp "$P1/reports/existing-result-provenance.json" "$CYEXP/reports/"
ln -s "$P1/reference" "$CYEXP/reference"
ln -s "$P1/existing" "$CYEXP/existing"
ln -s "$P1/existing-results" "$CYEXP/existing-results"
```

env.sh 除上述绝对变量外写入以下内容。科学命令只在计算作业内执行；准备和验证用 PY，不依赖登录环境默认 python。

```bash
export TAD_EXP="$CYEXP" TAD_BASE="$P1/existing/4kb/D"
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 CONDA_OFFLINE=true
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_MAX_ACTIVE_LEVELS=1 NUMEXPR_MAX_THREADS=256
export PATH="$P1/benchmark-tools/bin:/usr/bin:/bin:$PATH"
unset PYTHONOPTIMIZE
PY=$FROZEN_PY
```

- [ ] **2. 添加严格比较器。** 不修改或弱化旧测试。新增文件全文：

```python
from pathlib import Path
import numpy as np


def exact(left, right, path="root"):
    if isinstance(left, np.ndarray) or isinstance(right, np.ndarray):
        a, b = np.asarray(left), np.asarray(right)
        if a.dtype != b.dtype or a.shape != b.shape:
            raise AssertionError(f"{path}: dtype/shape")
        if np.issubdtype(a.dtype, np.inexact):
            if not np.array_equal(np.isnan(a), np.isnan(b)):
                raise AssertionError(f"{path}: NaN positions")
            mask = ~np.isnan(a)
            a, b = a[mask], b[mask]
        if a.tobytes() != b.tobytes():
            raise AssertionError(f"{path}: bytes")
    elif isinstance(left, (tuple, list)):
        if type(left) is not type(right) or len(left) != len(right):
            raise AssertionError(f"{path}: sequence")
        for i, (a, b) in enumerate(zip(left, right)):
            exact(a, b, f"{path}[{i}]")
    elif isinstance(left, (float, np.floating)):
        exact(np.asarray(left), np.asarray(right), path)
    elif type(left) is not type(right) or left != right:
        raise AssertionError(f"{path}: value")


def science_files(left, right, sections):
    count = 0
    for section in sections:
        a, b = Path(left) / section, Path(right) / section
        if not a.is_dir() or not b.is_dir():
            raise AssertionError(f"missing section: {section}")
        af = {p.relative_to(a): p for p in a.rglob("*") if p.is_file()}
        bf = {p.relative_to(b): p for p in b.rglob("*") if p.is_file()}
        if af.keys() != bf.keys():
            raise AssertionError((section, af.keys() - bf.keys(), bf.keys() - af.keys()))
        for name, p in af.items():
            if p.read_bytes() != bf[name].read_bytes():
                raise AssertionError(f"{section}/{name}: bytes")
        count += len(af)
    return count
```

- [ ] **3. 添加并运行比较器负例。** 保存到 `test/tad/test_3dnetmod_cython.py`；后续步骤继续扩充该文件。

```python
import sys
import numpy as np
import pytest
from cython_exact import exact, science_files


def test_acceptance_runtime_and_negative_controls(tmp_path):
    if sys.flags.optimize != 0 or not __debug__:
        raise RuntimeError("acceptance requires assertions enabled")
    for a, b in ((np.array([1.]), np.nextafter(np.array([1.]), np.inf)),
                 (np.array([0.]), np.array([-0.]))):
        with pytest.raises(AssertionError):
            exact(a, b)
    for side in ("left", "right"):
        (tmp_path / side / "GPS").mkdir(parents=True)
    (tmp_path / "left/GPS/value.csv").write_bytes(b"1\n")
    with pytest.raises(AssertionError):
        science_files(tmp_path / "left", tmp_path / "right", ("GPS",))
```

在 Donau 验证作业中运行：

```bash
cd "$CYWORK"
"$PY" -m pytest test/tad/test_3dnetmod_cython.py -q -p no:cacheprovider --basetemp="$CYEXP/pytest-comparator-01"
"$PY" -m pytest test/tad/test_3dnetmod_exactness.py test/tad/test_genlouvain_output_dir.py -q -p no:cacheprovider --basetemp="$CYEXP/pytest-baseline-01"
```

预期新负例被正确拒绝、现有基线测试全部通过；保留解释器 flags、版本、数值包位置和日志。旧测试中的 assert 只有在已证明 optimize=0 时才可作为辅助证据；正式验收使用新比较器。负例测试本身不需要人为制造红灯。

- [ ] **4. 固定材料清单。** 在 `reports/sources.json` 记录 O/P 提交、所有脚本/fixture/settings 的 SHA-256、实际分支、未提交差异；在 `reports/inputs.json` 记录九对文件名、完整 214 对文件名、预处理输入字节哈希、冻结全样本上下文、balanced 原缩放来源、8/20 kb 冻结输入。记录现有环境包版本/路径，固定 NumPy 1.26.4、SciPy 1.17.1、pandas 2.3.3、scikit-learn 1.9.0、Cooler 0.10.4。

对每个源目录生成哈希的完整命令：

```bash
"$PY" - "$CYEXP/snapshots/python" "$CYEXP/reports/python-source-sha256.json" <<'PY'
import hashlib, json, pathlib, sys
root, target = map(pathlib.Path, sys.argv[1:])
data = {str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(root.rglob('*')) if p.is_file()}
target.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')
PY
```

O、fixture、输入和候选快照分别运行此命令的同一明确接口，输出独立文件；这些文件路径写入 sources.json。已有报告只有源码、环境、输入、完整比较范围和断言状态都匹配才可复用，否则补跑本任务的 O↔P 科学检查。

- [ ] **5. 提交独立测试基础。**

```bash
git -C "$CYWORK" add test/tad/cython_exact.py test/tad/test_3dnetmod_cython.py
git -C "$CYWORK" diff --cached --check
git -C "$CYWORK" commit -m "test: add explicit exactness checks for Cython Louvain"
```

## Task 2：仅抽取 Python sweep，并证明与冻结 P 一致

**Files:** Create `_genlouvain_backend.py`；Modify `genlouvain.py` 原 `while flag` 内节点循环；Extend `test/tad/test_3dnetmod_cython.py`。以上模块均在 `scripts/python3_3dnetmod/`。

**Interfaces:** `python_sweep(B, Hnm, H, Hm, Mb, permutation) -> bool`；`move_sweep` 此阶段是该函数别名。参数不转换，不多消耗随机数；只有 Hnm/Hm/Mb 原位修改。

- [ ] **1. 添加冻结 P 全函数对照，先运行确认缺少模块的红灯。** 新测试添加以下 imports/helper/test，测试中的 log 读取发生在函数返回以后。

```python
from pathlib import Path
import random
import subprocess

REPO = Path(__file__).resolve().parents[2]
CODE = REPO / "scripts/python3_3dnetmod"
sys.path.insert(0, str(CODE))
BASE = "bec8f4e1146531f9b564fef8ec74e1af7829470d"


def frozen_genlouvain():
    source = subprocess.check_output(
        ["git", "show", f"{BASE}:scripts/python3_3dnetmod/genlouvain.py"],
        cwd=REPO, text=True)
    scope = {"__name__": "frozen_genlouvain"}
    exec(compile(source, "frozen_genlouvain.py", "exec"), scope)
    return scope["genlouvain"]


@pytest.mark.parametrize("signal", ["raw", "balanced"])
@pytest.mark.parametrize("resolution", [4, 8, 20])
@pytest.mark.parametrize("category", ["sparse", "dense"])
def test_extracted_python_matches_frozen(signal, resolution, category, tmp_path, monkeypatch):
    import _genlouvain_backend as backend
    import genlouvain
    monkeypatch.setattr(genlouvain, "move_sweep", backend.python_sweep)
    with np.load(Path(__file__).parent / "fixtures/3dnetmod_real_windows.npz") as f:
        matrix = f[f"matrix_{signal}_{resolution}_{category}"].copy()
        seeds = [int(f["seeds"][0]), int(f["seeds"][-1])]
    for seed in seeds:
        results = []
        for label, fn in (("old", frozen_genlouvain()), ("new", genlouvain.genlouvain)):
            directory = tmp_path / f"{label}-{seed}"
            directory.mkdir(exist_ok=True)
            monkeypatch.chdir(directory)
            random.seed(123)
            np.random.seed(123)
            value = matrix.copy()
            result = fn(value, seed)
            results.append((result, value, random.getstate(), np.random.get_state(),
                            (directory / "output/gen_louvain_seed.txt").read_bytes()))
        exact(results[0], results[1])
```

运行 `"$PY" -m pytest test/tad/test_3dnetmod_cython.py -k extracted -q`；预期初次因 `_genlouvain_backend` 不存在失败。该测试固定 Python 调用，接入后端选择器后也必须继续执行。

- [ ] **2. 逐行移动原循环。** `_genlouvain_backend.py` 此阶段完整内容：

```python
import numpy as np


def python_sweep(B, Hnm, H, Hm, Mb, permutation):
    moved = False
    for u in permutation:
        ma = Mb[u] - 1
        dQ = Hnm[u, :] - Hnm[u, ma] + B[u, u]
        dQ[ma] = 0
        max_dq = np.max(dQ)
        if max_dq > 1e-10:
            moved = True
            mb = np.argmax(dQ)
            Hnm[:, mb] += B[:, u]
            Hnm[:, ma] -= B[:, u]
            Hm[mb] += H[u]
            Hm[ma] -= H[u]
            Mb[u] = mb + 1
    return moved


move_sweep = python_sweep
```

`genlouvain.py` 添加 import，并用下列两行替换 `flag=False` 和整个 `for u` 循环；外层保护及其余源码完全保留：

```python
from _genlouvain_backend import move_sweep
```

```python
permutation = np.random.permutation(n)
flag = move_sweep(B, Hnm, H, Hm, Mb, permutation)
```

- [ ] **3. 运行抽取与原有回归，确认日志和 RNG。**

```bash
cd "$CYWORK"
PY3_LOUVAIN_BACKEND=python "$PY" -m pytest test/tad/test_3dnetmod_cython.py test/tad/test_3dnetmod_exactness.py test/tad/test_genlouvain_output_dir.py -q -p no:cacheprovider --basetemp="$CYEXP/pytest-extraction-01"
git diff "$BASELINE" -- scripts/python3_3dnetmod/genlouvain.py
```

预期全部通过；diff 仅 import 和循环抽取。非法输入/原循环异常的既有行为不顺手修复。冻结参考、输出目录竞争测试均保持有效。

- [ ] **4. 提交可独立验收的抽取。**

```bash
git add scripts/python3_3dnetmod/genlouvain.py scripts/python3_3dnetmod/_genlouvain_backend.py test/tad/test_3dnetmod_cython.py
git diff --cached --check
git commit -m "refactor: isolate exact Python Louvain move sweep"
```

## Task 3：构建有修改前守卫的 Cython 内核

**Files:** Create `scripts/python3_3dnetmod/_genlouvain_sweep.pyx`、`scripts/python3_3dnetmod/setup_cython.py`、`env/3dnetmod-cython-build.txt`；Extend `_genlouvain_backend.py` 和 `test/tad/test_3dnetmod_cython.py`。

**Interfaces:** 扩展私有 `value_reason(B,Hnm,H,Hm,Mb,permutation) -> str|None`、`sweep(B,Hnm,H,Hm,Mb,permutation) -> bool`。必须先通过 Python 结构守卫再调用 value_reason；全部通过后才调用 sweep。测试专用 `_trace_sweep` 返回 `(moved, [(u,dQ,Hnm,Hm,Mb), ...])`。公开 genlouvain 接口不变。

- [ ] **1. 固定构建版本、下载离线材料。** `env/3dnetmod-cython-build.txt` 全文：

```text
Cython==3.0.12
setuptools==75.8.0
wheel==0.45.1
```

已核实官方 PyPI 提供 Cython 3.0.12 的 CPython 3.11 manylinux aarch64 wheel；这只是可用性证据，不是本项目兼容性验收。[Cython](https://pypi.org/project/Cython/3.0.12/)、[setuptools](https://pypi.org/project/setuptools/75.8.0/)、[wheel](https://pypi.org/project/wheel/0.45.1/)。

登录节点下载；不修改既有环境：

```bash
"$FROZEN_PY" -m pip download --only-binary=:all: --no-deps -r "$CYWORK/env/3dnetmod-cython-build.txt" -d "$CYEXP/wheelhouse"
sha256sum "$CYEXP"/wheelhouse/*.whl > "$CYEXP/reports/build-wheels.sha256"
```

实施者在首次构建前保存 build-lock.json：三包版本/文件 SHA、解释器真实路径和 SOABI、aarch64、编译器 `/usr/bin/gcc` 10.3.1 的真实路径/版本/文件 SHA、链接器版本、平台 glibc、固定数值包清单。先查集群 compiler module；若需 module 提供指定版本，记录 module 名和解析后路径。计算节点找不到该版本/头文件时停止构建，先更新可审查的构建锁及理由，不能静默换编译器。

在计算节点离线创建专用 build-env；运行时仍用只读 FROZEN_PY 和新的扩展目录，不安装进原环境。

```bash
"$FROZEN_PY" -m venv "$CYEXP/build-env"
"$CYEXP/build-env/bin/python" -m pip install --no-index --no-deps --find-links="$CYEXP/wheelhouse" -r "$CYWORK/env/3dnetmod-cython-build.txt"
/usr/bin/gcc -dumpfullversion -dumpversion
```

预期编译器版本为 10.3.1；无数值依赖升级。保存安装耗时和完整日志。

- [ ] **2. 添加单轮红灯测试。** 新增测试先导入不存在的扩展，预期失败；构建后不得用 importorskip 绕过。

```python
def state_for_sweep():
    b = np.array([[0., 0., 0.], [2., 0., 0.], [2., 0., 0.]])
    hnm = np.array([[0., 2., 2.], [0., 0., 0.], [0., 0., 0.]])
    return [b, hnm, np.array([4., 2., 2.]), np.array([4., 2., 2.]),
            np.array([1, 2, 3], dtype=np.intp), np.arange(3, dtype=np.intp)]


def test_native_sweep_exact_first_positive_tie():
    import _genlouvain_sweep as native
    from _genlouvain_backend import python_sweep
    a, b = state_for_sweep(), state_for_sweep()
    before = [a[i].copy() for i in (0, 2, 5)]
    exact(python_sweep(*a), native.sweep(*b))
    exact(a, b)
    exact([b[i] for i in (0, 2, 5)], before)
    if b[4][0] != 2:
        raise AssertionError("positive tie must choose first community")
```

- [ ] **3. 编写原位核心与数值预检。** `_genlouvain_sweep.pyx` 内容如下。有限域内，最大正收益的第一次出现等价于原 max 后 argmax；全为非正值时均不移动，因此零平局的 max 符号不影响状态。dQ 仍完整存储，先全减后全加，避免代数重写。

```cython
# cython: language_level=3
import numpy as np
from libc.float cimport DBL_MAX
from libc.math cimport fabs, isfinite

cdef extern from *:
    """
    #include <fenv.h>
    #include <stdint.h>
    #include <string.h>
    static int louvain_fp_ok(void) {
        #if defined(__aarch64__)
        uint64_t control;
        __asm__ volatile("mrs %0, fpcr" : "=r" (control));
        if (control != 0) return 0;
        #else
        return 0;
        #endif
        fenv_t saved;
        if (fegetenv(&saved) != 0) return 0;
        int round_ok = fegetround() == FE_TONEAREST;
        volatile double tiny = 0x0.0000000000001p-1022;
        volatile double zero = 0.0;
        double observed = tiny + zero;
        uint64_t bits = 0;
        memcpy(&bits, &observed, sizeof(bits));
        int restored = fesetenv(&saved) == 0;
        return round_ok && restored && bits == 1;
    }
    """
    int louvain_fp_ok()


def value_reason(const double[:, ::1] B, const double[:, ::1] Hnm,
                 const double[::1] H, const double[::1] Hm,
                 const Py_ssize_t[::1] Mb, const Py_ssize_t[::1] permutation):
    cdef Py_ssize_t n = B.shape[0]
    cdef Py_ssize_t i, j, u
    cdef double limit = DBL_MAX / (8.0 * (n + 1.0))
    cdef unsigned char[::1] seen = bytearray(n)
    if not louvain_fp_ok():
        return "fp_environment"
    for i in range(n):
        if Mb[i] < 1 or Mb[i] > n:
            return "indices"
        u = permutation[i]
        if u < 0 or u >= n or seen[u]:
            return "indices"
        seen[u] = 1
        if not isfinite(H[i]) or not isfinite(Hm[i]):
            return "nonfinite"
        if fabs(H[i]) > limit or fabs(Hm[i]) > limit:
            return "magnitude"
        for j in range(n):
            if not isfinite(B[i, j]) or not isfinite(Hnm[i, j]):
                return "nonfinite"
            if fabs(B[i, j]) > limit or fabs(Hnm[i, j]) > limit:
                return "magnitude"
    return None


cdef bint _node(const double[:, ::1] B, double[:, ::1] Hnm,
                const double[::1] H, double[::1] Hm,
                Py_ssize_t[::1] Mb, Py_ssize_t u, double[::1] dq):
    cdef Py_ssize_t n = B.shape[0]
    cdef Py_ssize_t ma = Mb[u] - 1
    cdef Py_ssize_t mb = 0
    cdef Py_ssize_t j
    cdef double best
    for j in range(n):
        dq[j] = Hnm[u, j] - Hnm[u, ma]
    for j in range(n):
        dq[j] = dq[j] + B[u, u]
    dq[ma] = 0.0
    best = dq[0]
    for j in range(1, n):
        if dq[j] > best:
            best = dq[j]
            mb = j
    if best <= 1e-10:
        return False
    for j in range(n):
        Hnm[j, mb] = Hnm[j, mb] + B[j, u]
    for j in range(n):
        Hnm[j, ma] = Hnm[j, ma] - B[j, u]
    Hm[mb] = Hm[mb] + H[u]
    Hm[ma] = Hm[ma] - H[u]
    Mb[u] = mb + 1
    return True


def sweep(const double[:, ::1] B, double[:, ::1] Hnm,
          const double[::1] H, double[::1] Hm,
          Py_ssize_t[::1] Mb, const Py_ssize_t[::1] permutation):
    cdef double[::1] dq = np.empty(B.shape[0], dtype=np.float64)
    cdef Py_ssize_t k
    cdef bint moved = False
    for k in range(permutation.shape[0]):
        if _node(B, Hnm, H, Hm, Mb, permutation[k], dq):
            moved = True
    return bool(moved)


def _trace_sweep(const double[:, ::1] B, double[:, ::1] Hnm,
                 const double[::1] H, double[::1] Hm,
                 Py_ssize_t[::1] Mb, const Py_ssize_t[::1] permutation):
    cdef double[::1] dq = np.empty(B.shape[0], dtype=np.float64)
    cdef Py_ssize_t k, u
    cdef bint moved = False
    trace = []
    for k in range(permutation.shape[0]):
        u = permutation[k]
        if _node(B, Hnm, H, Hm, Mb, u, dq):
            moved = True
        trace.append((int(u), np.asarray(dq).copy(), np.asarray(Hnm).copy(),
                      np.asarray(Hm).copy(), np.asarray(Mb).copy()))
    return bool(moved), trace
```

这里的 trace 只被小规模诊断测试调用；生产 sweep 不分配轨迹。保留边界检查作为第一版；若其成本值得优化，必须在同一任务审查中证明所有入口的形状/索引检查，再针对必要函数关闭，不能全文件盲目关闭。不释放 GIL 不妨碍编译循环的单线程收益，也避免引入共享数组并发问题。

幅度证明：每个 Hnm/Hm 元素最多 n 次加减，初始及每次增量均不超过 L，故绝对值不超过 (n+1)L；dQ 的两项差加对角不超过 (2n+3)L，取 L=max/(8(n+1)) 有余量。所有 B/Hnm/H/Hm 均需检查，不能只检查 B。预检仅 O(n) seen，无 n² bool/abs 临时数组。

浮点环境预检先读取 ARM FPCR，仅接受已冻结的全零控制状态，其他值保守回退；先检查控制状态再做数值探针，避免在开启异常陷阱的环境中执行探针。它不修改 FPCR。首次构建必须证实目标节点实际默认值满足该合同，否则停止并审查环境边界，不强行清零用户的控制寄存器。

- [ ] **4. 编写唯一构建入口并离线构建。** `setup_cython.py`：

```python
from pathlib import Path
from setuptools import Extension, setup
from Cython.Build import cythonize

root = Path(__file__).resolve().parent
extension = Extension(
    "_genlouvain_sweep", [str(root / "_genlouvain_sweep.pyx")],
    libraries=["m"],
    extra_compile_args=["-O2", "-fno-fast-math", "-fno-associative-math",
                        "-ffp-contract=off", "-march=armv8-a"],
    extra_link_args=["-fno-fast-math", "-ffp-contract=off"],
)
setup(name="3dnetmod-louvain-sweep", version="0.1.0",
      ext_modules=cythonize([extension], build_dir="generated",
                            compiler_directives={"language_level": 3}))
```

```bash
mkdir "$CYEXP/build/release"
cd "$CYEXP/build/release"
env -u CFLAGS -u CPPFLAGS -u LDFLAGS -u CXXFLAGS CC=/usr/bin/gcc \
  "$CYEXP/build-env/bin/python" "$CYWORK/scripts/python3_3dnetmod/setup_cython.py" \
  build_ext --build-lib "$CYEXP/build/release/lib" --build-temp "$CYEXP/build/release/temp" \
  > "$CYEXP/reports/build-release.log" 2>&1
```

检查完整有效 compile/link 命令、生成 C 的 dQ 两次运算和状态更新次序；确认无后置 unsafe 标志、FTZ 初始化对象或节点专用 ISA。记录 `.so` SHA、SOABI、CPython/NumPy/架构、源码和 build-lock SHA 到同目录 `build-info.json`。该 JSON 必须在 import 前写完，schema 为 `extension_sha256, cache_tag, machine, numpy_version, source_sha256, build_lock_sha256`，所有值来自本次真实材料。复验计算节点浮点环境、次正规数和正负零；不凭成功 import 判定等价。

生成实际 artifact 身份（build-lock.json 已在第 1 步创建）：

```bash
"$FROZEN_PY" - "$CYEXP/build/release/lib" "$CYWORK/scripts/python3_3dnetmod/_genlouvain_sweep.pyx" "$CYEXP/reports/build-lock.json" <<'PY'
import hashlib, importlib.machinery, json, pathlib, platform, sys, sysconfig
import numpy as np
root, source, lock = map(pathlib.Path, sys.argv[1:])
files = [p for p in root.iterdir() if any(p.name.endswith(s) for s in importlib.machinery.EXTENSION_SUFFIXES)]
if len(files) != 1:
    raise RuntimeError('expected exactly one native extension')
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
info = dict(extension_sha256=sha(files[0]), source_sha256=sha(source),
            build_lock_sha256=sha(lock), cache_tag=sys.implementation.cache_tag,
            machine=platform.machine(), numpy_version=np.__version__,
            soabi=sysconfig.get_config_var('SOABI'))
with (root / 'build-info.json').open('x') as stream:
    json.dump(info, stream, indent=2, sort_keys=True)
PY
```

- [ ] **5. 添加 Python 结构守卫和显式加载。** 保留 Task 2 的 python_sweep，删除 move_sweep 别名，追加以下内容：

```python
import hashlib
import importlib
import importlib.machinery
import json
import os
from pathlib import Path
import platform
import sys

MODE = os.environ.get("PY3_LOUVAIN_BACKEND", "python")
if MODE not in ("python", "cython"):
    raise ValueError("PY3_LOUVAIN_BACKEND must be python or cython")

NATIVE = None
BUILD_INFO = None
if MODE == "cython":
    NATIVE = importlib.import_module("_genlouvain_sweep")
    artifact = Path(NATIVE.__file__).resolve()
    if not isinstance(NATIVE.__spec__.loader, importlib.machinery.ExtensionFileLoader):
        raise RuntimeError("Cython backend did not load a native extension")
    BUILD_INFO = json.loads((artifact.parent / "build-info.json").read_text())
    observed = {"extension_sha256": hashlib.sha256(artifact.read_bytes()).hexdigest(),
                "cache_tag": sys.implementation.cache_tag,
                "machine": platform.machine(), "numpy_version": np.__version__}
    for key, value in observed.items():
        if BUILD_INFO.get(key) != value:
            raise RuntimeError(f"Cython build identity mismatch: {key}")
    BUILD_INFO = dict(BUILD_INFO, extension_path=str(artifact))


def structural_reason(B, Hnm, H, Hm, Mb, permutation):
    arrays = (B, Hnm, H, Hm, Mb, permutation)
    if any(type(a) is not np.ndarray for a in arrays):
        return "type"
    if B.ndim != 2 or B.shape[0] == 0:
        return "shape"
    n = B.shape[0]
    if B.shape != (n, n) or Hnm.shape != (n, n):
        return "shape"
    if any(a.shape != (n,) for a in (H, Hm, Mb, permutation)):
        return "shape"
    if any(a.dtype != np.dtype(np.float64) for a in arrays[:4]):
        return "dtype"
    if any(a.dtype != np.dtype(np.intp) for a in arrays[4:]):
        return "dtype"
    if any(not a.flags.c_contiguous or not a.flags.aligned for a in arrays):
        return "layout"
    if any(not a.flags.writeable for a in (Hnm, Hm, Mb)):
        return "readonly"
    for i, a in enumerate(arrays):
        for b in arrays[i + 1:]:
            if np.shares_memory(a, b):
                return "alias"
    if np.geterr() != dict(divide="warn", over="warn", under="ignore", invalid="warn"):
        return "numpy_error_policy"
    return None


def move_sweep(B, Hnm, H, Hm, Mb, permutation):
    args = B, Hnm, H, Hm, Mb, permutation
    if MODE == "python":
        return python_sweep(*args)
    reason = structural_reason(*args)
    if reason is None:
        reason = NATIVE.value_reason(*args)
    if reason is not None:
        return python_sweep(*args)
    return NATIVE.sweep(*args)
```

加载失败允许保留原 ImportError/OSError 堆栈，必须非零退出；不 catch 后退回。读取 build-info 只影响 cython 模式，python 不要求扩展存在。`source_sha256/build_lock_sha256` 还需由实验 manifest 对照预期值，不能只与同目录自我声明互证。

- [ ] **6. 执行 release 二进制测试并提交。**

```bash
cd "$CYWORK"
export PYTHONPATH="$CYEXP/build/release/lib:$CYWORK/scripts/python3_3dnetmod"
PY3_LOUVAIN_BACKEND=cython "$PY" -m pytest test/tad/test_3dnetmod_cython.py test/tad/test_3dnetmod_exactness.py test/tad/test_genlouvain_output_dir.py -q -p no:cacheprovider --basetemp="$CYEXP/pytest-native-01"
git add scripts/python3_3dnetmod/_genlouvain_sweep.pyx scripts/python3_3dnetmod/setup_cython.py scripts/python3_3dnetmod/_genlouvain_backend.py env/3dnetmod-cython-build.txt test/tad/test_3dnetmod_cython.py
git diff --cached --check
git commit -m "feat: add guarded Cython Louvain move kernel"
```

此步通过只说明初步实现可用，尚不代表达到科学/性能验收。`.so`、生成 C、build-env、wheelhouse 不提交。

## Task 4：记录所有 worker 的实际执行，保持原池生命周期

**Files:** Create `scripts/python3_3dnetmod/_genlouvain_stats.py`、`test/tad/test_3dnetmod_cython_diagnostics.py`；Modify `_genlouvain_backend.py` 的 move_sweep；Create `$CYEXP/summarize_backend.py`。

**Interfaces:** `count(name: str, mode: str, build_info: dict|None) -> None`，计数键固定。每进程一个 metadata JSON 加固定长度 uint64 计数文件；报告在任务完成后读取。`PY3_LOUVAIN_DIAGNOSTICS` 可指定普通诊断目录，实验总是显式设置；不设置时写 `output/louvain_backend/`，不属于科学结果目录。

冻结 P 的主 GPS/MMCP pool 在 map 返回后未显式 close/join，max-gamma pool 只 close 不 join。因此不能只依赖 atexit/Finalize。使用每进程独占的小型文件映射，计数直接写入映射页，进程退出不会丢掉已经记录的 sweep；不增加队列、后台线程或逐节点日志。它不是数据缓存。诊断写入失败明确报错，不能给出缺失覆盖证据的成功报告。

- [ ] **1. 先添加退出负例测试。** 新测试文件：

```python
import json
import os
from pathlib import Path
import struct
import subprocess
import sys


def test_counts_survive_worker_exit_without_finalizer(tmp_path):
    code = Path(__file__).resolve().parents[2] / "scripts/python3_3dnetmod"
    env = dict(os.environ, PYTHONPATH=str(code), PY3_LOUVAIN_DIAGNOSTICS=str(tmp_path))
    subprocess.run([sys.executable, "-c",
        "import os; from _genlouvain_stats import count; "
        "count('started','python',None); count('python','python',None); os._exit(0)"],
        env=env, check=True)
    metadata = list(tmp_path.glob("*.json"))
    if len(metadata) != 1:
        raise AssertionError("missing worker metadata")
    item = json.loads(metadata[0].read_text())
    raw = metadata[0].with_suffix(".counts").read_bytes()
    values = dict(zip(item["keys"], struct.unpack(f"={len(item['keys'])}Q", raw)))
    if values["started"] != 1 or values["python"] != 1:
        raise AssertionError(values)
```

运行 `"$PY" -m pytest test/tad/test_3dnetmod_cython_diagnostics.py -q`，预期先因模块不存在失败。

- [ ] **2. 实现小型计数模块。** `_genlouvain_stats.py`：

```python
import json
import mmap
import os
from pathlib import Path
import sys
import time

KEYS = ("started", "python", "native", "error", "type", "shape", "dtype",
        "layout", "readonly", "alias", "numpy_error_policy", "fp_environment",
        "indices", "nonfinite", "magnitude")
_pid = None
_mapping = None
_counts = None


def count(name, mode, build_info):
    global _pid, _mapping, _counts
    pid = os.getpid()
    if _pid != pid:
        if _counts is not None:
            _counts.release()
            _mapping.close()
        root = Path(os.environ.get("PY3_LOUVAIN_DIAGNOSTICS", "output/louvain_backend"))
        root.mkdir(parents=True, exist_ok=True)
        stem = root / f"{pid}-{time.time_ns()}"
        with stem.with_suffix(".counts").open("xb+") as stream:
            stream.truncate(8 * len(KEYS))
            _mapping = mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_WRITE)
        _counts = memoryview(_mapping).cast("Q")
        item = dict(pid=pid, ppid=os.getppid(), mode=mode, build=build_info,
                    keys=KEYS, byteorder=sys.byteorder, counter_format="native uint64")
        with stem.with_suffix(".json").open("x") as stream:
            json.dump(item, stream, sort_keys=True)
        _pid = pid
    index = KEYS.index(name)
    _counts[index] += 1
```

测试/报告须核验目标平台 uint64 大小为 8、格式和字节序匹配。每个进程只写自己的文件；fork 后第一次 count 重新建文件，不继承父进程累计数。正式报告只在计算结束后汇总，不宣称采样时跨字段原子快照。

- [ ] **3. 将 move_sweep 完整替换为带计数的入口。**

```python
from _genlouvain_stats import count


def move_sweep(B, Hnm, H, Hm, Mb, permutation):
    args = B, Hnm, H, Hm, Mb, permutation
    count("started", MODE, BUILD_INFO)
    try:
        if MODE == "python":
            result = python_sweep(*args)
            count("python", MODE, BUILD_INFO)
            return result
        reason = structural_reason(*args)
        if reason is None:
            reason = NATIVE.value_reason(*args)
        if reason is not None:
            result = python_sweep(*args)
            count(reason, MODE, BUILD_INFO)
            return result
        result = NATIVE.sweep(*args)
        count("native", MODE, BUILD_INFO)
        return result
    except BaseException:
        count("error", MODE, BUILD_INFO)
        raise
```

这里只记录失败后重新抛出，不重跑 Python。守卫回退后 Python 也可能按原行为抛错，记为 error，不能将它计作成功回退。

- [ ] **4. 保存汇总入口并验证负例。** `$CYEXP/summarize_backend.py`：

```python
import argparse
import json
from pathlib import Path
import struct
import sys

p = argparse.ArgumentParser()
p.add_argument("directory", type=Path)
p.add_argument("--require-all-native", action="store_true")
a = p.parse_args()
workers = []
totals = {}
for path in sorted(a.directory.glob("*.json")):
    item = json.loads(path.read_text())
    if item["byteorder"] != sys.byteorder:
        raise RuntimeError("counter byteorder mismatch")
    values = struct.unpack(f"={len(item['keys'])}Q", path.with_suffix(".counts").read_bytes())
    counts = dict(zip(item["keys"], values))
    if counts["started"] != sum(v for k, v in counts.items() if k != "started"):
        raise AssertionError((path, "incomplete sweep accounting", counts))
    if counts["error"]:
        raise AssertionError((path, "worker error", counts))
    if a.require_all_native and (item["mode"] != "cython" or counts["started"] != counts["native"]):
        raise AssertionError((path, "native coverage", counts))
    for key, value in counts.items():
        totals[key] = totals.get(key, 0) + value
    workers.append(dict(metadata=item, counts=counts))
if not workers or totals.get("started", 0) == 0:
    raise AssertionError("no executed sweeps")
if len(list(a.directory.glob("*.counts"))) != len(workers):
    raise AssertionError("worker metadata missing")
print(json.dumps(dict(workers=workers, totals=totals), indent=2, sort_keys=True))
```

用第 1 步产生的纯 Python 计数运行 `--require-all-native`，必须非零退出；把一个 metadata 文件移走，在**负例副本**上必须失败；额外验证 fork 父子 PID 分离、同 worker 多任务累计、不依赖 finally 的退出、内核错误累计，并核对全部元数据 artifact hash 等于本批 manifest。无 sweep 的完成态恢复单独允许空目录，不调用“必须有工作”的普通汇总规则。

fork 测试子进程使用以下程序作为第 1 步 subprocess 的 `-c` 参数，父子应生成两份 metadata，started 总计为 3、python 总计为 3；子进程计数不能含父进程第一轮。仍使用独立 tmp_path 和显式异常检查结果。

```python
fork_program = """
import os
from _genlouvain_stats import count
count('started', 'python', None)
count('python', 'python', None)
pid = os.fork()
if pid == 0:
    count('started', 'python', None)
    count('python', 'python', None)
    os._exit(0)
os.waitpid(pid, 0)
count('started', 'python', None)
count('python', 'python', None)
"""
```

- [ ] **5. 运行并提交。**

```bash
cd "$CYWORK"
PY3_LOUVAIN_BACKEND=cython PY3_LOUVAIN_DIAGNOSTICS="$CYEXP/diagnostics/unit-04" "$PY" -m pytest test/tad/test_3dnetmod_cython.py test/tad/test_3dnetmod_cython_diagnostics.py -q -p no:cacheprovider --basetemp="$CYEXP/pytest-stats-01"
git add scripts/python3_3dnetmod/_genlouvain_stats.py scripts/python3_3dnetmod/_genlouvain_backend.py test/tad/test_3dnetmod_cython_diagnostics.py
git diff --cached --check
git commit -m "feat: record actual Louvain backend coverage per process"
```

## Task 5：覆盖逐节点、完整 Louvain、回退与异常契约

**Files:** Extend `test/tad/test_3dnetmod_cython.py`、`test/tad/test_3dnetmod_cython_diagnostics.py`；Create `$CYEXP/trace_full_precision.py`（仅实验诊断）、`reports/equivalence.json`。

**Interfaces:** 单轮比较最终 moved/Hnm/Hm/Mb 和只读状态；逐节点轨迹比较 dQ/决策/状态；完整函数比较轮数、层数、Ci/Q、RNG、输入、seed 日志。GPS/MMCP 全精度诊断使用冻结源的独立插桩副本，不修改发布模块或计时快照。

- [ ] **1. 添加原 Python 逐节点 oracle 和 release 内核对照。**

```python
def reference_trace(B, Hnm, H, Hm, Mb, permutation):
    moved, trace = False, []
    for u in permutation:
        ma = Mb[u] - 1
        dq = Hnm[u, :] - Hnm[u, ma] + B[u, u]
        dq[ma] = 0
        if np.max(dq) > 1e-10:
            moved = True
            mb = np.argmax(dq)
            Hnm[:, mb] += B[:, u]
            Hnm[:, ma] -= B[:, u]
            Hm[mb] += H[u]
            Hm[ma] -= H[u]
            Mb[u] = mb + 1
        trace.append((int(u), dq.copy(), Hnm.copy(), Hm.copy(), Mb.copy()))
    return moved, trace


@pytest.mark.parametrize("weight", [np.nextafter(1e-10, 0.), 1e-10,
                                    np.nextafter(1e-10, np.inf), -0.,
                                    np.nextafter(0., 1.), 0.25])
def test_release_trace_and_whole_sweep(weight):
    import _genlouvain_sweep as native
    args = state_for_sweep()
    args[1][0, 1:] = weight
    a, b, c = ([x.copy() for x in args] for _ in range(3))
    expected = reference_trace(*a)
    exact(expected, native._trace_sweep(*b))
    exact(expected[0], native.sweep(*c))
    exact(a, b)
    exact(a, c)
```

真实 fixture 的每种 signal/resolution/category、既有 seeds 首尾及回绕也使用同一 oracle。用实际 genlouvain 每轮状态作为 sweep 输入；不能只用手工初态便声称覆盖多层算法。

- [ ] **2. 添加回退先于修改的故障注入测试。** 以下是非有限、幅度、错误策略和布局用例的完整模式；每次工厂独立创建参数，避免测试本身打断别名关系。

```python
@pytest.mark.parametrize("kind", ["nonfinite", "magnitude", "layout", "alias", "readonly"])
def test_unsupported_domain_never_enters_native(kind, monkeypatch):
    import warnings
    import _genlouvain_backend as backend
    def factory():
        values = state_for_sweep()
        if kind == "nonfinite":
            values[0][0, 0] = np.nan
        elif kind == "magnitude":
            values[0][0, 0] = np.finfo(np.float64).max
        elif kind == "layout":
            values[1] = np.asfortranarray(values[1])
        elif kind == "alias":
            values[1] = values[0]
        elif kind == "readonly":
            values[1].flags.writeable = False
        return values
    def forbidden(*args):
        raise AssertionError("native called outside supported domain")
    monkeypatch.setattr(backend.NATIVE, "sweep", forbidden)
    results = []
    for fn in (backend.python_sweep, backend.move_sweep):
        args = factory()
        random.seed(991)
        np.random.seed(991)
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            try:
                result, error = fn(*args), None
            except (ValueError, FloatingPointError) as exc:
                result, error = None, (type(exc).__name__, str(exc))
        results.append((result, error, args, np.random.get_state(), random.getstate(),
                        [(type(w.message).__name__, str(w.message)) for w in seen]))
    exact(results[0], results[1])


def test_native_failure_propagates_without_python_retry(monkeypatch):
    import _genlouvain_backend as backend
    args = state_for_sweep()
    before = args[1].copy()
    def fail(*values):
        values[1][0, 0] = 123.
        raise RuntimeError("injected native failure")
    def forbidden(*values):
        raise AssertionError("partial native state was rerun")
    monkeypatch.setattr(backend.NATIVE, "sweep", fail)
    monkeypatch.setattr(backend, "python_sweep", forbidden)
    with pytest.raises(RuntimeError, match="injected native failure"):
        backend.move_sweep(*args)
    if args[1][0, 0] != 123. or before[0, 0] == 123.:
        raise AssertionError("failure injection was not exercised")
```

这些测试要求 cython 已加载。Python-only 作业用下面第 5 步的明确 test-name 选择表达式，仅运行比较器和 Python 抽取；正式 cython 作业运行全部。不用 importorskip 或条件 skip 隐藏扩展加载失败。

继续按同一工厂接口增加以下输入，明确验证 reason，并比较回退状态/异常；这里的每一项都有可直接使用的构造式：

| 用例 | 构造操作 | 预期 |
| --- | --- | --- |
| 精确幅度界限 | `L=np.finfo(float).max/(8*(n+1)); B.fill(L)`，再 `B.fill(np.nextafter(L,np.inf))` | 前者允许预检，后者 magnitude；不能直接假设极大值完整 Louvain 会收敛 |
| 切片/F 布局 | `Hnm=np.zeros((n,2*n))[:,::2]`；`np.asfortranarray(Hnm)` | layout，无隐式复制 |
| 未对齐 | `np.ndarray((n,n),dtype='f8',buffer=bytearray(8*n*n+1),offset=1)` | layout |
| 异字节序/float32 | `B.astype('>f8')`、`B.astype('f4')` | dtype（当前小端 aarch64） |
| 子类 | `B.view(type('ArraySubclass',(np.ndarray,),{}))` | type |
| 非法索引/重复排列 | `Mb[0]=n+1`、`permutation[:]=0` | indices，随后原 Python 行为 |
| 只读输入/只读状态 | B/H/permutation 设置 writeable=False；另设 Hnm/Hm/Mb 只读 | 前组允许，后组 readonly |
| 自定义错误策略 | `with np.errstate(over='raise'):` 或 `under='warn'` | numpy_error_policy，原异常/告警 |
| Inf/NaN/±0/次正规数 | 分别写入 B、Hnm、H、Hm | 非有限回退；有限小值逐字节比较 |
| 非默认舍入/FTZ | 专用测试子进程保存/恢复 fenv，改变舍入模式；用本任务 C helper 在诊断构建切换 ARM FPCR FZ 后恢复 | fp_environment，不污染其他测试进程 |

最后一项仅写入实验诊断构建，不给生产扩展增加修改浮点环境 API；测试前后记录环境，测试进程退出隔离状态。平台 helper 用系统头文件/编译器提供的定义，不猜魔数；不支持某个模式时必须记录未验证范围并禁止该构建宣称支持该环境。

- [ ] **3. 验证加载与后端身份。** 使用全新 Python 子进程分别设置 python/cython/非法值；以相同工作树和复制到新目录的扩展构造“无扩展”“损坏扩展”“build-info hash 不匹配”。python 三者都可运行，cython 必须失败。故障只作用于实验副本，不能移动正式 `.so`。脚本骨架：

```python
def run_import(python, code, extension, mode):
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(code), str(extension)]),
               PY3_LOUVAIN_BACKEND=mode)
    return subprocess.run([str(python), "-c", "import genlouvain"], env=env,
                          text=True, capture_output=True)
```

为每个 mode/材料组合显式检查 returncode 和错误信息，cython 无扩展不得成功；identity 负例必须被拒绝。正式输入需检查 `started=native>0`，非有限边界测试需 `native=0` 且指定回退计数增加，不能只断言输出正确。

- [ ] **4. 完整 Louvain 与全精度链诊断。** 以 Task 2 的冻结 P 为独立 oracle；给其 `np.random.permutation` 只包一层记录返回值的 wrapper，不改变次数/顺序；给候选 `move_sweep` 包一层记录前后状态的 wrapper，按相同 seed 比较每轮/每层。原版轨迹在冻结源的诊断副本中于循环末尾记录，插入位置通过唯一代码锚点/count=1 校验。记录 `B,Hnm,H,Hm,Mb,permutation,flag,ci,q,q0,it`，不得只保留摘要或格式化 CSV。

GPS/MMCP 诊断复用 P2 的 `instrumentation/profile_stages.py` 中已识别的调用边界，但移除计时目的的包裹，给下列原函数的返回值和 RNG 状态保存无损 pickle/npz：`construct_NG_null`、`assign_sorted_communities_gen_louvain`、`get_similarity_consensus`，以及 max-gamma/plateau/MMCP 的实际输出数组。记录 NumPy 和 Python random 初态/终态，种子列表、开始索引、返回索引。每个输出保存完整 dtype/shape/字节；trace 用输入文件+阶段+gamma+seed 索引定位，不按 PID/完成时间配对。诊断文件只用于比对，不反向加载进算法。

比较顺序为 O↔P，再 P↔C；支持域/边界测试要求未格式化值一致。首次差异写入 `reports/first-difference.json`，附 case、函数、轮/层/节点、两侧状态路径，然后立即退出该候选验收。所有诊断均不参与正式计时。

- [ ] **5. 运行所有相关测试并提交。**

```bash
cd "$CYWORK"
PY3_LOUVAIN_BACKEND=python "$PY" -m pytest test/tad/test_3dnetmod_cython.py -k 'acceptance_runtime or extracted_python' -q -p no:cacheprovider --basetemp="$CYEXP/pytest-python-contract-01"
PY3_LOUVAIN_BACKEND=cython PY3_LOUVAIN_DIAGNOSTICS="$CYEXP/diagnostics/contracts-05" "$PY" -m pytest test/tad -q -p no:cacheprovider --basetemp="$CYEXP/pytest-full-contract-01" --junitxml="$CYEXP/reports/pytest-full-contract-01.xml"
git add test/tad/test_3dnetmod_cython.py test/tad/test_3dnetmod_cython_diagnostics.py
git diff --cached --check
git commit -m "test: verify exact Cython sweeps and fallback contracts"
```

预期零失败、零错误、零意外 skip。新诊断目录包含故障注入计数，不能当作正式全原生覆盖报告。记录通过数量和告警类型，不硬编码旧测试数量。

## Task 6：复用并修正验收工具，执行九对、214 对和恢复验证

**Files:** 新实验副本 `$CYEXP/{prepare_case.py,prepare_post.py,compare_science.py,prepare_coverage_case.py,prepare_post_full.py,build_full_post_manifest.py,collect_post.py,run_candidate.py,run_coverage_02.py,check_full_candidate_resume.py,verify_five_mb_historical.py,run_case.sh}`；新增 `$CYEXP/migrate_helpers.py`、`partial_resume.py` 和 `jobs/*.dsub`。原 P1/P2 不修改。

**Interfaces:**

- 九对：`run_candidate.py LABEL REF_CODE NEW_CODE`，只用于快速筛查；实际范围约 0.2–5.804 Mb，不叫精确 5 Mb。
- 完整：`run_coverage_02.py LABEL REF_CODE NEW_CODE --scope 214 --state cold|frozen-context --full-manifest ABS_PATH`；已有三次交替配对及每次完整后处理。
- 后处理：`prepare_post_full.py POST_NAME CASE MANIFEST_PATH`，保留全样本上下文；`collect_post.py POST_NAME`，使用新 4 kb 和相同冻结 8/20 kb。
- 完成态恢复：`check_full_candidate_resume.py LABEL REF_CODE NEW_CODE COMPLETED_FULL_CASE --full-manifest ABS_PATH`。
- 单独新增环境：`TAD_EVIDENCE=$P2`（旧证据只读）、`CYTHON_PY=$FROZEN_PY`、`CYTHON_CODEDIR=$CCODE`（实际冻结候选）、`CYTHON_EXTDIR=$CYEXP/build/release/lib`。保留 TAD_EXP/TAD_BASE。

- [ ] **1. 在新实验生成 helper 副本并修复断言风险。** 将下列完整迁移程序保存为 `$CYEXP/migrate_helpers.py`。运行前应再次读取被固定的 helper；SHA 不匹配时检查真实差异再修订迁移，不能只改期望值。AST 变换只作用于实验工具，保留 assert 的正常执行语义，并确保其中的边界计算调用实际发生。

```python
import ast
import hashlib
import os
from pathlib import Path

destination = Path(os.environ["TAD_EXP"])
evidence = Path(os.environ["TAD_EVIDENCE"])
p1 = destination.parent / "3dnetmod-exact-performance-20260929"
p2_pins = {
 "run_coverage_02.py": "2cfaaa5d2d682c2fde468aa3f924e306a5350d3ad0ed56f399f275d50f97686f",
 "run_candidate.py": "0a208f35adc1b615948bdf825767edf3cf624431edb14ec07ce17241fcb00be0",
 "prepare_post_full.py": "283307679cefb3d5c9f79fcb9a937fe6f7f353318b9b8a874298e3ab5d26e83e",
 "prepare_coverage_case.py": "7bed947c148afed2021bec5de87eaf22803c4fbb843042aa136703872004262b",
 "collect_post.py": "20a2e9dd00911948d38728bf308c3a998c3b23c46f7f8006833c8ab369ca7652",
 "check_full_candidate_resume.py": "7c2c0bbd853fd65aa993584d5021ad101a4a305c5b17c60d1eadf8a447b9e8e4",
 "verify_five_mb_historical.py": "e738c957c56eff9ae3ab372bfcaac1b96fd1f00fe8b999719b92ec863442be20",
 "build_full_post_manifest.py": "3f62fb9bd288799e6bb7d306cb4fdc8cefea32302744c47722339b0ba3f10020",
}
p1_pins = {
 "prepare_case.py": "dad46d20a65492be71a530955f9e6ea2515644e17368fa3c2b7ee57b2104eae6",
 "prepare_post.py": "1bfd2a1c5e9e9a8e86920054556a0126a8eb8d8e7d914af1af6a3cbbc429b9e8",
 "compare_science.py": "ad4a5f28233c6dfafb210eea54e9f4330477efd38be6c83c00cb1eca6df0b020",
}
texts = {}
for root, pins in ((evidence, p2_pins), (p1, p1_pins)):
    for name, expected in pins.items():
        raw = (root / name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != expected:
            raise RuntimeError(f"helper changed: {root / name}")
        texts[name] = raw.decode()

def replace(name, old, new, count=1):
    if texts[name].count(old) != count:
        raise RuntimeError(f"unexpected anchor count: {name}: {old}")
    texts[name] = texts[name].replace(old, new)

for name in ("run_candidate.py", "run_coverage_02.py"):
    replace(name, 'PY = P1 / "validation-env/bin/python"',
            'PY = Path(os.environ["CYTHON_PY"]).resolve()\n'
            'EVIDENCE = Path(os.environ["TAD_EVIDENCE"]).resolve()')
for helper, count in (("prepare_case.py",1),("prepare_post.py",1),("compare_science.py",3)):
    replace("run_candidate.py", f'P1 / "{helper}"', f'ROOT / "{helper}"', count)
for helper, count in (("prepare_case.py",2),("compare_science.py",4)):
    replace("run_coverage_02.py", f'P1 / "{helper}"', f'ROOT / "{helper}"', count)
replace("check_full_candidate_resume.py", 'P1 / "compare_science.py"', 'ROOT / "compare_science.py"', 3)
replace("prepare_coverage_case.py", 'p1 / "prepare_case.py"', 'root / "prepare_case.py"')
for relative, count in (("reports/representative-selection.json",2),
    ("snapshots/original/scripts/python3_3dnetmod",1),
    ("reports/cold-original-self-repeat.json",1),("reports/full-post-expected-extra.json",1),
    ("reports/sources.json",1),("reference/scripts",2),
    ("reports/existing-result-provenance.json",1),("existing-results/results",1)):
    replace("run_coverage_02.py", f'ROOT / "{relative}"', f'EVIDENCE / "{relative}"', count)
for old,new in (
    ("manifest_path(ROOT, args.full_manifest)","manifest_path(EVIDENCE, args.full_manifest)"),
    ('checked_manifest(ROOT, Path(env["TAD_BASE"]), manifest)', 'checked_manifest(EVIDENCE, Path(env["TAD_BASE"]), manifest)'),
    ('original_case = ROOT / data["original_case"]','original_case = EVIDENCE / data["original_case"]'),
    ("validate_case(ROOT, base, original_case, data)","validate_case(EVIDENCE, base, original_case, data)")):
    replace("run_coverage_02.py",old,new)
replace("prepare_post_full.py", '    exp = Path(os.environ["TAD_EXP"]).resolve()',
        '    exp = Path(os.environ["TAD_EXP"]).resolve()\n'
        '    evidence = Path(os.environ["TAD_EVIDENCE"]).resolve()')
replace("prepare_post_full.py","selected_path = manifest_path(exp, selected_manifest)",
        "selected_path = manifest_path(evidence, selected_manifest)")
replace("prepare_post_full.py","manifest = checked_manifest(exp, base, selected_path)",
        "manifest = checked_manifest(evidence, base, selected_path)")
replace("prepare_post_full.py","    validate_case(exp, base, source, manifest)",
        "    validate_case(evidence, base, source, manifest)")
replace("prepare_coverage_case.py",'root / "reports/representative-selection.json"',
        'Path(os.environ["TAD_EVIDENCE"]) / "reports/representative-selection.json"',2)
replace("prepare_case.py", "exp / 'reports/five-mb-selection.json'",
        'Path(os.environ["TAD_EVIDENCE"]) / "reports/five-mb-selection.json"')
replace("prepare_post.py", 'exp / "reports/five-mb-selection.json"',
        'Path(os.environ["TAD_EVIDENCE"]) / "reports/five-mb-selection.json"')
replace("run_candidate.py", 'ROOT / "reports/five-mb-selection.json"',
        'EVIDENCE / "reports/five-mb-selection.json"')
replace("verify_five_mb_historical.py", 'exp / "reports/five-mb-selection.json"',
        'Path(os.environ["TAD_EVIDENCE"]) / "reports/five-mb-selection.json"')
for relative in ("reference/scripts","existing-results/results","reports/existing-result-provenance.json"):
    replace("collect_post.py",f'exp / "{relative}"',
            f'Path(os.environ["TAD_EVIDENCE"]) / "{relative}"')
replace("collect_post.py",'exp / "existing/4kb/D"','Path(os.environ["TAD_BASE"])')
replace("check_full_candidate_resume.py","coverage.manifest_path(ROOT, args.full_manifest)",
        "coverage.manifest_path(coverage.EVIDENCE, args.full_manifest)")
replace("check_full_candidate_resume.py","coverage.validate_case(ROOT, base, source, data)",
        "coverage.validate_case(coverage.EVIDENCE, base, source, data)")
replace("check_full_candidate_resume.py",'resume_tasks(ROOT / data["original_case"], data)',
        'resume_tasks(coverage.EVIDENCE / data["original_case"], data)')

class ExplicitChecks(ast.NodeTransformer):
    def visit_Assert(self,node):
        return ast.copy_location(ast.If(
            test=ast.UnaryOp(op=ast.Not(),operand=node.test),
            body=[ast.Raise(exc=ast.Call(func=ast.Name(id="AssertionError",ctx=ast.Load()),
                args=[] if node.msg is None else [node.msg],keywords=[]),cause=None)],
            orelse=[]),node)

preflight = ast.parse("import os, sys\nif sys.flags.optimize != 0 or not __debug__:\n"
                      "    raise RuntimeError('Scientific validation requires assertions enabled')\n").body
for name,source in texts.items():
    tree = ExplicitChecks().visit(ast.parse(source))
    at = 0
    if tree.body and isinstance(tree.body[0],ast.Expr) and isinstance(tree.body[0].value,ast.Constant) and isinstance(tree.body[0].value.value,str):
        at = 1
    while at < len(tree.body) and isinstance(tree.body[at],ast.ImportFrom) and tree.body[at].module == "__future__":
        at += 1
    tree.body[at:at] = preflight
    ast.fix_missing_locations(tree)
    rendered = ast.unparse(tree) + "\n"
    compile(rendered,name,"exec")
    with (destination / name).open("x") as stream:
        stream.write(rendered)
```

执行 `"$PY" "$CYEXP/migrate_helpers.py"`；预期只创建新副本。旧 manifest 仍绑定旧 EVIDENCE 的绝对路径/hash，不能改写旧 JSON 让检查通过。先审查原始报告的断言状态，旧 pass 标记不能自动继承为本阶段验收。原证据不完整则新跑 O 的同状态自重复，重新生成本任务 manifest，并把 EVIDENCE 切换到该新证据根；保留旧根及其文件。

- [ ] **2. 写入新的单次运行入口。** `$CYEXP/run_case.sh` 全文：

```bash
#!/bin/bash
set -euo pipefail
unset PYTHONOPTIMIZE
case_name=$1
code_dir=$2
case_dir=$TAD_EXP/$case_name
test -d "$case_dir"
test -f "$code_dir/3DNetMod_GPS_MMCP.py"
test ! -e "$TAD_EXP/reports/$case_name.time"
export PY3_CODEDIR="$code_dir" PYTHONPATH="$code_dir:$CYTHON_EXTDIR"
export PY3_OUTDIR="$case_dir" PY3_RUNDIR="$case_dir"
export PY3_LOUVAIN_DIAGNOSTICS="$TAD_EXP/diagnostics/$case_name"
if [ "$code_dir" = "$CYTHON_CODEDIR" ]; then
    export PY3_LOUVAIN_BACKEND=cython
else
    export PY3_LOUVAIN_BACKEND=python
fi
cd "$case_dir"
/usr/bin/time -v -o "$TAD_EXP/reports/$case_name.time" \
    "$CYTHON_PY" "$code_dir/3DNetMod_GPS_MMCP.py" settings_H1394.balanced.txt \
    > "$TAD_EXP/reports/$case_name.log" 2>&1
```

两个 runner 的后处理 post/run_post 中，child_env 完整替换为以下代码；九对使用 `name` 作为 post_name 的值，214 对使用既有 post_name。collector 使用既定冻结函数及新 case，不从候选偷读历史目标输出。计时后逐个候选 case 调用 summarize_backend，读取 artifact/源码/build-info 哈希与本批锁比对。

```python
child_env = dict(env, PY3_CODEDIR=str(code),
    PYTHONPATH=os.pathsep.join((str(code),os.environ["CYTHON_EXTDIR"])),
    PY3_OUTDIR=str(case), PY3_RUNDIR=str(case),
    PY3_LOUVAIN_BACKEND="cython" if code.resolve() == Path(os.environ["CYTHON_CODEDIR"]).resolve() else "python",
    PY3_LOUVAIN_DIAGNOSTICS=str(ROOT / "diagnostics" / case.name))
```

- [ ] **3. 把同一进程树采样覆盖到三个阶段。** 在复制的 run_candidate.py 新增以下函数；原 process_memory 保留。将 timed_case 的 Popen/采样块替换成对它的一次调用；保留已有 GNU time elapsed 解析。

```python
def sampled_run(command, env, log, memory_path, cwd):
    if memory_path.exists():
        raise FileExistsError(memory_path)
    samples = []
    started = time.monotonic()
    with log.open("x") as output:
        process = subprocess.Popen([str(v) for v in command], cwd=cwd, env=env,
                                   stdout=output, stderr=subprocess.STDOUT)
        while process.poll() is None:
            sample = process_memory(process.pid)
            sample["seconds"] = time.monotonic() - started
            samples.append(sample)
            time.sleep(0.5)
        result = process.wait()
    record = dict(sampling_interval_seconds=0.5, returncode=result, samples=samples,
        peak_rss_kib=max((r["rss_kib"] for r in samples),default=0),
        peak_pss_kib=max((r["pss_kib"] for r in samples),default=0),
        peak_processes=max((r["processes"] for r in samples),default=0),
        interpretation="process-tree samples; transient peaks may be missed; RSS counts shared pages")
    with memory_path.open("x") as stream:
        json.dump(record,stream,indent=2)
    if result:
        raise subprocess.CalledProcessError(result,command)
```

timed_case 的替换调用为：

```python
sampled_run(["bash", ROOT / "run_case.sh", name, code], env,
            ROOT / "reports" / f"{name}-launcher.log",
            ROOT / "reports" / f"{name}-memory.json", ROOT)
```

复制的 run_coverage_02.py 中 timed_post 全文替换为：

```python
def timed_post(command, env, name, stage, cwd=ROOT):
    report = ROOT / "reports"
    timing = report / f"{name}-{stage}.time"
    if timing.exists():
        raise FileExistsError(timing)
    memory = report / f"{name}-{stage}-memory.json"
    run_candidate.sampled_run(["/usr/bin/time","-v","-o",timing,*command], env,
                             report / f"{name}-{stage}.log", memory, cwd)
    result = parse_time(timing)
    result["sampled_memory"] = json.loads(memory.read_text())
    return result
```

0.5 秒采样可能漏短峰；RSS 包含共享页重复，PSS 分摊共享页。进程发现/readable 数一起报告；读取失败不能当成内存为零的证明。保存可靠作业总内存作交叉参照。所有阶段使用同一采样方法，两侧成本一致。

在复制的 run_candidate.py 增加以下验收函数，并在 timed_case 解析完 elapsed、return 前调用 `verify_backend(name,code,env)`。它也覆盖完整 runner 复用该函数的情况；源 O/P 无扩展时不要求计数。`CYTHON_REQUIRE_ALL_NATIVE=1` 用于预先确认全部适用域的用例，普通完整报告仍要求有真实原生工作并记录全部回退。

```python
def verify_backend(name, code, env):
    if code.resolve() != Path(os.environ["CYTHON_CODEDIR"]).resolve():
        return
    if env.get("CYTHON_EXPECT_NO_SWEEPS") == "1":
        diagnostic = ROOT / "diagnostics" / name
        if diagnostic.exists() and any(diagnostic.iterdir()):
            raise AssertionError("completed resume unexpectedly executed a sweep")
        return
    report = ROOT / "reports" / f"{name}-backend.json"
    command = [PY, ROOT / "summarize_backend.py", ROOT / "diagnostics" / name]
    if os.environ.get("CYTHON_REQUIRE_ALL_NATIVE") == "1":
        command.append("--require-all-native")
    run(command,env,report)
    observed = json.loads(report.read_text())
    if observed["totals"].get("native",0) <= 0:
        raise AssertionError("candidate performed no native work")
    root = Path(os.environ["CYTHON_EXTDIR"])
    expected = json.loads((root / "build-info.json").read_text())
    source_sha = hashlib.sha256((code / "_genlouvain_sweep.pyx").read_bytes()).hexdigest()
    lock_sha = hashlib.sha256((ROOT / "reports/build-lock.json").read_bytes()).hexdigest()
    if expected["source_sha256"] != source_sha or expected["build_lock_sha256"] != lock_sha:
        raise AssertionError("artifact does not match frozen candidate/build lock")
    for worker in observed["workers"]:
        item = worker["metadata"]
        if item["mode"] != "cython" or item["build"] is None:
            raise AssertionError("worker did not select native backend")
        for key,value in expected.items():
            if item["build"].get(key) != value:
                raise AssertionError(("worker build identity",key))
        artifact = Path(item["build"]["extension_path"])
        if artifact.parent.resolve() != root.resolve():
            raise AssertionError("worker imported extension from unexpected directory")
        if hashlib.sha256(artifact.read_bytes()).hexdigest() != expected["extension_sha256"]:
            raise AssertionError("extension changed during execution")
```

artifact/source/build-lock 自身在配对开始与结束也进入 source manifest 的冻结核对。后处理若有 sweep，以同样方法汇总其独立目录；没有 Louvain 调用的 collector 不制造虚构覆盖数。复制的 check_full_candidate_resume.py 中，在调用 timed_case 前加入 `env["CYTHON_EXPECT_NO_SWEEPS"] = "1"`，仅完成态使用；部分恢复和正式重算不得设置它。完成态同时通过原 helper 验证科学文件未改写。

- [ ] **4. 冻结最终候选与工具，并做快筛。** 提交候选后以 git archive 创建 `$CYEXP/snapshots/candidate`；记录 `.py/.pyx/.so/build-info` 及全部 helper hash，运行前后校验。正式代码目录不包含 trace 插桩。PCODE/CCODE/OCODE 均为绝对解析路径。

```bash
PCODE=$CYEXP/snapshots/python/scripts/python3_3dnetmod
CCODE=$CYEXP/snapshots/candidate/scripts/python3_3dnetmod
OCODE=$CYEXP/snapshots/original/scripts/python3_3dnetmod
export TAD_EVIDENCE="$P2" CYTHON_PY="$FROZEN_PY"
export CYTHON_CODEDIR="$CCODE" CYTHON_EXTDIR="$CYEXP/build/release/lib"
"$PY" "$CYEXP/run_candidate.py" cython-nine-01 "$PCODE" "$CCODE"
```

把以上 PCODE/CCODE/OCODE 及 export 固定写入 env.sh，保证独立 Donau shell 能解析相同路径：

```bash
cat >> "$CYEXP/env.sh" <<'ENV'
PCODE=$CYEXP/snapshots/python/scripts/python3_3dnetmod
CCODE=$CYEXP/snapshots/candidate/scripts/python3_3dnetmod
OCODE=$CYEXP/snapshots/original/scripts/python3_3dnetmod
export TAD_EVIDENCE="$P2" CYTHON_PY="$FROZEN_PY"
export CYTHON_CODEDIR="$CCODE" CYTHON_EXTDIR="$CYEXP/build/release/lib"
ENV
```

预期所有严格科学检查通过、候选确实执行 native；九对已有 runner 只给第一轮做完整下游，报告限定为快筛，不能将其时间当作最终全流程指标。先用微基准和九对确认值得继续；无收益时结束为 rejected，不强行进入大规模计算。

微基准使用 Task 5 从真实窗口捕获的 sweep 初态，复制状态在计时外进行；两侧均调用公开适配边界，包含守卫/计数，不只测内部 `_node`。固定交替顺序的最小计时代码为：

```python
from time import perf_counter

def measure_sweeps(python_fn, cython_fn, frozen_states):
    rows = []
    for repeat in range(3):
        order = (("cython",cython_fn),("python",python_fn)) if repeat == 1 else (("python",python_fn),("cython",cython_fn))
        for name,fn in order:
            seconds = 0.0
            for state in frozen_states:
                args = [value.copy() for value in state]
                started = perf_counter()
                fn(*args)
                seconds += perf_counter() - started
            rows.append(dict(repeat=repeat,backend=name,seconds=seconds))
    return rows
```

python_fn 为冻结 P 的抽取 sweep，cython_fn 为 MODE=cython 的 move_sweep；先严格验证每份输入输出一致再计时。该微基准不替代全链收益，也不计入完整染色体倍率。

正式之前先证明 O↔P 的完整科学关系：证据齐全可引用带全部 SHA 和断言状态的报告；不齐全则用新工具运行 O/P 同状态对照（OCODE 为 ref、PCODE 为 new，此时两侧运行 python），覆盖 cold、frozen-context 及完整后处理。此类运行耗时是基线诊断，不属于 Cython 收益。

- [ ] **5. 分别提交完整 cold 和 frozen-context 配对。** 每个状态一个作业，作业内三次交替，每对同节点顺序运行；两种状态不共用 case。保存下列模板为 `jobs/cold.dsub`；cache 作业名、日志名和命令明确换成 cache/frozen-context。设置资源前查 dnode/dqueue，仅核对可用性，不改变已批准的正式 20 CPU 口径。

```bash
#!/bin/bash
#DSUB -n tad_cython_cold
#DSUB -q arm
#DSUB -aa
#DSUB -R 'cpu=20'
#DSUB -o /share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/tmp/3dnetmod-cython-20261002/reports/cold_%J.out
set -euo pipefail
source /share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/tmp/3dnetmod-cython-20261002/env.sh
unset PYTHONOPTIMIZE
"$PY" "$CYEXP/run_coverage_02.py" cython-cold-01 "$PCODE" "$CCODE" \
    --scope 214 --state cold \
    --full-manifest "$TAD_EVIDENCE/reports/full-post-manifest-cold.json"
```

cache 作业体的确切命令：

```bash
"$PY" "$CYEXP/run_coverage_02.py" cython-cache-01 "$PCODE" "$CCODE" \
    --scope 214 --state frozen-context \
    --full-manifest "$TAD_EVIDENCE/reports/full-post-manifest-frozen-context.json"
```

提交用 `chmod +x "$CYEXP/jobs/cold.dsub" "$CYEXP/jobs/cache.dsub"` 后分别 `dsub -s`。构建、单元测试也使用同样有效的 Donau 头，任务名/log 独立。每次运行记录节点、调度实际 CPU/内存字段、解释器 optimize 和数值环境。使用不同后缀目录时同步改绝对 source/log 路径，不留旧路径。

每次 GPS/MMCP 后汇总候选全部 worker：

```bash
"$PY" "$CYEXP/summarize_backend.py" "$CYEXP/diagnostics/cython-cold-01-new-1" --require-all-native > "$CYEXP/reports/cython-cold-01-new-1-strict-coverage.json"
```

预先确认完全适用域的真实用例必须使用该强规则。完整工作负载如果有回退，普通汇总报告全部原因/比例，并由域边界测试证明合理，不能隐瞒；started=0、未绑定正确扩展或统计缺失均拒绝。汇总检查放在每次 timed_case 返回后、下一次计算前，失败立即停止余下配对。相同要求覆盖 trial 1/2/3 和 cache 三次。

- [ ] **6. 完成态与两种部分恢复。** 使用完成态 helper 比较科学集合/字节/元数据和跳过行为，完成态不得新增 native 工作。随后保存以下 `$CYEXP/partial_resume.py`，仅在全新复制目录删除明确目标完成标志：

```python
import argparse
import hashlib
import json
from pathlib import Path
import shutil

p = argparse.ArgumentParser()
p.add_argument("source",type=Path)
p.add_argument("destination",type=Path)
p.add_argument("state",choices=("mmcp","gps-mmcp"))
a = p.parse_args()
if a.destination.exists():
    raise FileExistsError(a.destination)
shutil.copytree(a.source,a.destination,copy_function=shutil.copy2)
targets = list(a.destination.glob("MMCP/unique_communities/results_files/Communities_HC04_A06.1H1394_*.txt"))
if len(targets) != 1:
    raise AssertionError(("community count",len(targets)))
if a.state == "gps-mmcp":
    gamma = list(a.destination.glob("GPS/gamma_dynamic_range/Avg_num_comm_v_gamma_HC04_A06.1H1394_*"))
    if len(gamma) != 2:
        raise AssertionError(("gamma marker count",len(gamma)))
    targets.extend(gamma)
record = {str(path.relative_to(a.destination)):hashlib.sha256(path.read_bytes()).hexdigest() for path in targets}
for path in targets:
    path.unlink()
(a.destination / "partial-resume-removed.json").write_text(json.dumps(record,indent=2)+"\n")
```

每种状态从同一已验收 cached 完成态建立 P/C 两个独立副本，调用 run_case.sh 重算，再用新 compare_science.py 对比 GPS/MMCP 全集合。第一种必须仅目标 MMCP 重算；第二种必须目标 GPS+MMCP 重算。对照目标 log、恢复文件字节和 C 的 native>0；其他任务科学字节和 mtime 不变。`.1H1394_` 前缀防止误删 `.10`，不删除旧实验任何文件。部分恢复最终字节需与同一 cached 计算路径对应，不与 cold 内存全精度路径混比。

完成态命令示例：

```bash
"$PY" "$CYEXP/check_full_candidate_resume.py" cython-complete-resume-01 "$PCODE" "$CCODE" cython-cache-01-ref-1 --full-manifest "$TAD_EVIDENCE/reports/full-post-manifest-frozen-context.json"
```

若源状态无法通过原 marker 数量/名称断言，先检查冻结输入和现有产物，不放松为删除任意匹配文件。恢复测试出现意外重算、改写或异常吞掉立即拒绝候选。

- [ ] **7. 判定科学与性能结果，保存完整证据。** 主指标为每轮 `gps_mmcp + hsvm + collect` 实测墙钟之和，前者包含前置扫描/max-gamma，collect 包含 collector/边界。共享全样本后处理单列，不能拿历史耗时填入；不把阶段最短值拼成总时间。cold 和 cache 分别应用：

```python
def accepted_speed(pairs):
    if len(pairs) < 3:
        raise AssertionError("at least three pairs required")
    reference = [p["ref"] for p in pairs]
    candidate = [p["new"] for p in pairs]
    return (all(c < r for r,c in zip(reference,candidate))
            and max(candidate) < min(reference))
```

输入 pairs 由 runner 的 `pair_totals(stages)` 生成。科学、恢复、原生覆盖、原内存预算也必须全部通过。队列等待、下载/安装/编译/首次加载诊断、输入准备/哈希/校验和 mcool 导出分列；正式进程普通导入和守卫计入时间。所有有效慢次保留；追加有噪声原因的配对先记理由，不无限重复到偶然成功。

进程树内存可重复上升时区分固定 `.so` 加载成本与随窗口/轮数增长的额外分配，检查没有 n² guard 副本、诊断轨迹进入发布或泄漏。不能增加内存申请以通过。性能不足时写 rejected、保留证据，不改聚合或减少计算量。

## Task 7：发布构建复核、报告与分支交付

**Files:** `docs/performance/3dnetmod-cython-performance.md`；本计划状态；必要的最终代码修复（仅已批准范围）。

**Interfaces:** 输入为所有严格对照、配对、恢复、构建/资源报告；输出为独立分支及明确 accept/reject。默认后端保持 python，不自动合并或发布。

- [ ] **1. 对实际交付二进制复核。** 如果 Task 6 后没有改代码/构建，使用已完成的完整测试证据，不机械重复耗时计算；若修复代码/编译参数，重新生成 artifact SHA，重跑受影响的正确性检查和性能配对，不用旧报告替代新构建。确认全部测试用的是最终 release `.so`，非另一个 trace/调试构建。
- [ ] **2. 独立规格审查与代码审查。** 审查浮点次序、阈值/平局、H/Hm、随机排列、修改前回退、加载失败、所有 worker 计数、科学文件完整集合、断言有效性、资源及测试负例。逐条处理反馈，记录剩余限制；任何科学差异不可“调整期望”关闭。
- [ ] **3. 写最终报告。** 文档必须逐项给出：O/P/C 提交及实际源码 hash；Python/数值库/构建锁/`.so` SHA；准确性覆盖/负例/首次差异（如有）；九对快筛；214 cold 三次原始阶段/总秒数；214 cache 三次原始阶段/总秒数；CPU、进程树 RSS/PSS、采样限制和作业资源；原生/回退原因和 worker 数；完成/部分恢复；最终保留或撤回理由。写出所有原始报告绝对路径，报告倍率用对应完整配对计算，不累乘历史优化倍率。

启用/切回示例使用本批实际路径：

```bash
export PYTHONPATH="$CCODE:$CYTHON_EXTDIR"
export PY3_LOUVAIN_BACKEND=cython
export PY3_LOUVAIN_DIAGNOSTICS="$CYEXP/diagnostics/manual-run-01"
```

```bash
export PY3_LOUVAIN_BACKEND=python
```

只说明在相同 frozen ABI/架构/数值环境中适用。新节点/解释器/构建需重建并验证；运行无需 Cython。失败应保留堆栈，不能“自动回退成功”。未达到稳定整体收益时文档明确不建议启用候选，并用只针对本任务的 revert/反向补丁移除加速接入，保留测试、测量报告及实验快照；不 reset 用户分支。

- [ ] **4. 检查提交范围并交付。**

```bash
cd "$CYWORK"
git diff --check
git diff "$BASELINE" --stat
git status --short
git add docs/performance/3dnetmod-cython-performance.md docs/superpowers/plans/2026-10-02-3dnetmod-cython.md
git diff --cached --check
git commit -m "docs: report exact Cython Louvain evaluation"
```

最终回复包含：实现或拒绝结论、分支/提交、实测完整范围与倍率、关键测试和限制、启用/切回文档。执行技能需询问分支处理时提供具体已验证结果；未经用户授权不合并、推送或替换生产环境。

## 计划自查与执行交接

本节由主代理自查，不委托子代理代审计划。对应关系：范围/基线/环境 Task 1–3；数值和副作用 Task 2/3/5；实际后端与全部 worker Task 4；raw/balanced、多分辨率、全精度、错误及 RNG Task 5；O↔P/P↔C、214 对、全样本后处理、恢复、资源、完整冷/缓存配对 Task 6；accept/reject、构建说明及生产默认值 Task 7。

2026-10-02 已完成主代理规格覆盖、占位扫描和接口一致性自查；对计划中的 Python 代码块做语法解析，并只读核验 11 个既有 helper 的 SHA 和迁移锚点。自查补齐了加载器必须是真正扩展、FPCR 检查先于数值探针、独立作业环境变量、后处理扩展路径，以及 Python-only 测试选择。上述检查不是 Cython 编译或科学计算验证；所有执行任务仍未勾选。

代码块是待实施的明确起点，实施时必须先读固定源码/技能、运行规定的红灯/绿灯和审查，不能把本计划的代码当成已经验证的实现。大型实验与计算步骤耗时可能远超单个编辑步骤；只在门槛通过后提交下一批任务。

交接选项：推荐子代理按任务实施并独立审查；也可由主代理在本会话按 executing-plans 分批执行。两者都遵守同一准确性和性能门槛。
