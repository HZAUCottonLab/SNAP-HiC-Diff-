# Handoff: 移植 yjwang25 的 staged 3DNetMod 接力开发（2026-10-16）

> 这份文档的用途：让**其它对话 / 其它会话 / 其它开发者**理解「如何把另一个账户下接力开发的内容
> 移植回本项目」的**方法**，而不只是结论。照着这个流程可以再做一次同类移植。

## 0. 一句话结论

在本地分支 `migration/yjwang25-3dnetmod-snakemake` 上完成移植：
6 个文档 commit 快进并入（保留原作者），实现/测试/配置提交为 `f84b6b6`；
结果数据按"只移汇总产物"拷入 gitignored 的 `results/`、`outputs/`。
**分支未推送**；默认工作流 DAG 未改变。

## 1. 背景与两边关系

- 本项目（MINE）：`/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff`
  移植时 HEAD = `dc63713`（分支 `codex/multiscale-background-rule-all`）。
- 接力方（YJ）：`/share/home/yjwang25/project/SNAP-HiC-Diff`，分支 `codex/3dnetmod-snakemake`。
- YJ 的仓库里有一个软链 `legacy -> MINE`，说明它是**从本项目分叉**出去的；
  它还保留 `source/*` 分支镜像本项目的各分支，另有一条 `migration/yjwang25`。
- **共同分叉点 = `dc63713`**（正是 MINE 当时的 HEAD）。这是整个比较的基准。

YJ 的推进主题只有一个：**staged 3DNetMod（分阶段 TAD）重构**，含性能/资源观测与验证。

## 2. 方法（可复用的关键步骤）

### 2.1 先做"权威差异比较"，不要凭印象

- **codegraph 不能跨仓库 diff**（它是单库结构智能；且 YJ 的 `.codegraph/codegraph.db` 对我们只读，
  `codegraph status` 直接报 `readonly database`）。所以跨库比较**不要指望 codegraph**。
- 权威手段是 **git 共同分叉点比较 + 递归目录内容比对**：
  ```bash
  # 读出 YJ 的 git 状态（跨用户需先加 safe.directory）
  git config --global --add safe.directory /share/home/yjwang25/project/SNAP-HiC-Diff
  git config --global --add safe.directory /share/home/yjwang25/project/SNAP-HiC-Diff/.git
  git -C /share/home/yjwang25/project/SNAP-HiC-Diff log --oneline -30
  git -C /share/home/yjwang25/project/SNAP-HiC-Diff diff --stat dc63713   # 含已提交+未提交
  ```
- **目录内容比对**（这才是"当前不同步"的真相，git diff 会漏掉未跟踪文件）：
  ```bash
  diff -rq --exclude='.git' --exclude='__pycache__' \
       --exclude='.snakemake' --exclude='logs' --exclude='results' --exclude='outputs' \
       /share/home/yjwang25/project/SNAP-HiC-Diff /share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff
  ```

### 2.2 分三类识别差异（本次的坑）

1. **文档 commit**：YJ `dc63713..0e75adc` 有 6 个 commit，**全是 docs**（改 `docs/superpowers/...`）。
2. **实现代码**：**几乎全部是未提交的**（对每个共享文件 `git diff dc63713 0e75adc` 都是 `committed_delta=0`，
   改动都在工作区）。→ **只 fetch commit 会漏掉整个实现**，必须同时复制工作区文件。
3. **干扰项**：`git diff --stat` 显示 157 文件 +2785 行，但其中 ~130 个文件的 `+8 行` 是
   **中文作者/来源注释头**（软著用），**两边副本都已有**，不是差异。→ 用目录比对排掉噪声。

### 2.3 "覆盖 vs 合并"的判定

对两边都改过的共享文件（本次 8 个），**不要盲目覆盖**。判定法：
- 看"只在我这边存在的行"：`diff MINE/f YJ/f | grep '^<'`。
  若只是注释头差异 → 可直接用 YJ 版本覆盖。
- 本次发现 YJ 对 `tad.smk`(+686)、`tad_from_mcool.py`(+118)、
  `slice_genomic_coordinates...py`(+192) 是**真重构**，于是逐文件核对：
  YJ 版 `tad_from_mcool.py` 把平衡深度缩放抽成 `_balanced_keep_and_scale()`，
  但**保留了完全相同的精确规约** `count[keep].sum()/value[keep].sum()` → 覆盖安全。
- 结论：YJ 版本是**兼容演进而非分叉**，覆盖不丢东西。

### 2.4 执行移植

```bash
# ① 建分支（从分叉点）
git switch -c migration/yjwang25-3dnetmod-snakemake
# ② fetch YJ 分支并快进其文档 commit（保留原作者/历史）
git fetch /share/home/yjwang25/project/SNAP-HiC-Diff codex/3dnetmod-snakemake
git merge --ff-only FETCH_HEAD
# ③ 逐文件复制实现/测试/配置（显式清单，别整目录 rsync，避开本地的实验垃圾）
#    跨用户 cp 不要加 -p（ACL 会报 "Invalid argument"）；拷完对 shell 脚本 chmod +x
# ④ 只 stage 迁移路径，做 integrity 校验
cmp -s MINE/f YJ/f   # 逐个应为一致
git add -- <迁移路径清单>     # 44 文件
```

### 2.5 结果数据的取舍（重要）

`results/3dnetmod-snakemake-10mb/` 有 5 次运行，**每次约 70 万个文件**（合计 ~300 万），
绝大多数在 `verify/` 和 `paired/` 里，是 3DNetMod 的**逐 gamma/seed/子区中间产物**；
另有单个 `comparison.json` 达 231 MB。
→ 按用户选择**只移汇总产物**（顶层 JSON + `settings_*.txt` + `sources.json` + `inputs/*.mcool`），
`verify/`、`paired/` 用 `rsync --exclude` 排掉。落点是 **gitignored** 的 `results/`、`outputs/`
（`.gitignore` 已含 `results/`、`logs/`）。

### 2.6 验证门（verification-before-completion）

登录节点可做的：
```bash
python3 -m py_compile <迁移的 .py>                     # 语法
( ulimit -v 6000000; snakemake --list )                # Snakefile+tad.smk 解析、列规则
export PYTHONPATH="$PWD/scripts:$PWD/test/tad:$PYTHONPATH"
pytest --import-mode=prepend -q test/tad/test_tad_window_inputs.py   # 77 passed
pytest --import-mode=prepend -q test/tad/test_tad_staged_comparison.py # 45 passed
pytest --import-mode=prepend -q test/tad/test_tad_staged_scale.py    # 12 passed（对冻结基线 exactness）
```
- 这些测试**不在默认 `pytest` 路径配置里**（本仓库无 conftest/pytest.ini），
  必须显式设 `PYTHONPATH`，且用 `--import-mode=prepend`（`importlib` 会让同/跨模块 import 失败）。
- 测试依赖一个**冻结基线 oracle**：`.superpowers/3dnetmod-staged/base-current/scripts/tad_from_mcool.py`
  （4.9M，含 baseline.json 与 review 轨迹）。**必须一并移植**，否则 exactness 测试报
  "literal frozen pre-task wrapper is required"。
- **重型测试未跑**：benchmark/cluster/resource_remote 等在登录节点被 OOM kill（exit 137），
  部分测试明确标注"仅计算节点授权"。

## 3. 关键设计点（避免误解）

- `rules/tad_staged.smk` 是**独立工作流**，自带 `rule all`，**未被默认 `Snakefile` include**；
  它是 launcher 驱动的适配器（运行时需 `--config output_dir=... manifest=...`），
  所以裸 `snakemake -s rules/tad_staged.smk -n` 会报 `'output_dir'` KeyError —— 这是**预期**，不是缺陷。
- 因此移植它**不改变默认 DAG**，风险低。

## 4. 遗留 / 未做

- 分支 `migration/yjwang25-3dnetmod-snakemake` **未推送**（沿用 YJ 的 no-push 约定）。
- 未合并进 `master` / `codex/multiscale-background-rule-all`。
- 完整测试套未在计算节点跑；一次真实 `tad_staged.smk` dry-run 未做（需 launcher 配置）。
- 副作用：加了 git 全局 `safe.directory`（指向 YJ 仓库，仅读取信任，可移除）。
- 记忆写入：本地 memory 文件 `yjwang25-staged-3dnetmod-migration.md`；
  Hindsight `retain_project_memory` 本次报错，未确认入队。

## 5. 参考

- 设计：`docs/superpowers/specs/2026-10-12-3dnetmod-snakemake-design.md`
- 计划：`docs/superpowers/plans/2026-10-12-3dnetmod-snakemake.md`
- 迁移 commit：`f84b6b6`（`git show f84b6b6`）
- 分支历史：`git log --oneline dc63713..HEAD`
