# 新数据：打开全部快速版

默认仍是原程序（`reference`），不改配置就不会用到快速版。新数据要用快速版，在 `config/config.yaml` 中逐行修改下面四处。不要把整段粘贴到文件末尾：`meltron:` 会重复出现，后一个会顶掉前一个，这一节的其他设置就丢了，而且不报错。

```yaml
outdir: "新的输出目录"          # 必须是新目录，不能沿用原程序或旧版本写过的目录

gap_qc: {backend: fast}          # 去掉行首的 # 即可
sliding_window: {backend: fast}  # 去掉行首的 # 即可

meltron:
  cworld_is:
    backend: banded              # 去掉行首的 # 即可；这一节的其他行保持不变
```

也可以不动 `config/config.yaml`，把上面这段单独存成一个文件（例如 `fast.yaml`），启动时用 `--configfile fast.yaml`。Snakemake 会先读 `config/config.yaml`，再只替换这几项。

启动命令与原来相同，必须带 `--use-conda`，因为绝缘分数和其他步骤用的是两个不同的环境：

```bash
CONDA_OFFLINE=true snakemake --use-conda --conda-prefix "$PWD/.snakemake/conda" --configfile config/config.yaml --cores 4 -- 目标文件
```

启动之前：

1. 确认没有别的流程在用这个输出目录。一个输出目录只给一个流程用。
2. 加 `-n` 试运行。目标包含这些步骤时，计划里应当出现规则 `compute_gap_qc_fast`，滑动窗口的命令应当调用 `sliding_window_fast.py`，绝缘分数的命令应当调用 `compute_is_banded.py`。看到 `compute_gap_qc.py`、`sliding_window.py` 或 CWorld 的 Perl 程序作为主程序，说明开关没有生效。
3. 新的染色体、分辨率或物种，先拿少量样本用两种后端各跑一遍，写到两个目录，在计算节点上比较，一致后再全量运行。比较方法见下。

比较缺口质控和滑动窗口：`scripts/compare_numeric_outputs.py` 只提供函数，不能当命令运行。在 `scripts/` 目录里，用 `SNAP-HiC-Diff` 环境的 Python 执行下面这段，应当输出 `0 different {}`，并且文件数通常等于“样本数 × 染色体数 × 尺度数 × 6”（没有窗口的染色体不写 4 个 HDF5 文件，会少一些）：

```bash
python - 原程序的输出目录 快速版的输出目录 <<'PY'
import sys
from pathlib import Path
from compare_numeric_outputs import compare_files
old, new = map(Path, sys.argv[1:])
files = sorted(str(p.relative_to(old)) for p in old.glob("window_scales/*/*/windows/*/*"))
count, differences = compare_files(old, new, files, sorted({str(Path(f).parent) for f in files}))
print(count, "files compared,", len(differences), "different", differences)
PY
```

比较绝缘分数：

```bash
python compare_is_backends.py --reference 原程序的输出目录 --candidate 快速版的输出目录 --samples 样本1 样本2
```

三个开关互不依赖，分别验证过：绝缘分数在第一轮，缺口质控和滑动窗口在第二轮。三个同时打开的流程跑过一次（2026-12-31，作业 43884284，主线 `46f827a`，4 核 20 GB）：

- **范围**：一条染色体（HC04_A01，4 kb）、一个材料（L319）的两个重复。起点是从 r2 复制来的平衡后矩阵，终点是合并后的配对指标表（`window_pair_metrics`）和绝缘分数表（`IS.tsv`）。
- **结果**：86 个配对文件（其中 60 个是缺口质控和滑动窗口的文件）和 24 个绝缘分数文件与 r2 比较，0 个不同。运行的都是快速程序。再次启动没有重算，也没有被拒绝。
- **用量**：流程 451.9 秒，CPU 781.1 秒。整个作业（含比较和再次启动）的调度器内存峰值为 2,862 MB。
- **没有跑**：抽稀和平衡、KNN p 值、Meltron、不同材料之间的配对、其他染色体。

调度器把这个作业记为 FAILED，原因是检查脚本数错了文件，不是流程出错，见 [报告第 11 节](round2_gap_window_report.md)。用覆盖文件（`--configfile fast.yaml`）的写法只比较过试运行的计划，与直接改 `config/config.yaml` 相同。

下面两部分分别说明绝缘分数，以及缺口质控和滑动窗口。

# 绝缘分数的带状后端

带状后端默认关闭。不改配置时，流程仍用 CWorld 的 Perl 程序。

## 打开

在 `config/config.yaml` 中改两处：

- `meltron.cworld_is.backend: banded`（文件里有一行注释好的，去掉 `#` 即可）；
- `outdir` 指向一个新的输出目录。

必须用新目录：同一目录里不能混放两种后端的结果，否则流程在启动时报错 `MixedBackendError` 并停止。旧目录保持不动，也不要用软链接把新目录指回旧目录。

## 中断后继续

1. 先确认没有别的 Snakemake 进程或作业在使用这个目录。
2. 如果提示目录被锁定，用原来的命令加 `--unlock` 执行一次，它只解锁，不计算。
3. 再用原来的命令加 `--rerun-incomplete` 运行。不要手工删除或修改 `.backend.json` 和 `.is_manifest.tsv`。

已知的检查盲区见 [known_limits.md](known_limits.md)。

配对作业默认用 4 核、20 GB，规则命令中每个进程只用一个 BLAS 线程。把 `config/hc04_a01_d300m.yaml` 中的 `pair: 4` 改成 `pair: 12`，有效设置就与 r2 相同：12 核、60 GB，每个进程的 BLAS 线程数等于该规则的线程数（最多 12，由 Snakemake 设定）。提交脚本导出的线程数 1 在两种情况下都只作用于 Snakemake 本身。与 r2 唯一的写法差别是，提交命令现在写明内存 `cpu=12,mem=60000MB`；r2 只写 `cpu=12`，由队列默认给出同样的 60 GB。

# 快速缺口质控和快速滑动窗口

两步都默认关闭，互不依赖，可以只开一个。规则要求结果与原程序相同：表格逐字节一致，HDF5 中的数值逐位一致。实际比较过的只有 HC04_A01（4 kb，64 个样本）和小的模拟数据，输入是本流程自己写出的文件。换染色体、分辨率、输入格式或计算平台，要先重新比较。

## 打开

在 `config/config.yaml` 中去掉这两行的 `#`，并把 `outdir` 指向新的输出目录（连同绝缘分数一起打开，见本页开头）：

```yaml
gap_qc: {backend: fast}
sliding_window: {backend: fast}
```

同一目录里不能混放两种后端的结果。流程启动时检查，发现另一种后端留下的文件就报 `MixedBackendError` 并停止。这项检查只看文件名和大小：已有文件被大小相同的另一个文件覆盖，启动时看不出来。怀疑时在计算节点上用 `scripts/window_backend.py` 的 `covered_files(尺度目录, 步骤, 样本, contents=True)` 核对 SHA-256。

## 与原来不同的地方

- 快速缺口质控每个样本只有一个作业（规则 `compute_gap_qc_fast`），一次写出全部窗口尺度的表。日志在 `OUTDIR/logs/compute_gap_qc_fast/SAMPLE.log`，不在各尺度的目录里。
- 快速滑动窗口仍是每个样本、每个尺度一个作业，但只用 1 个线程，不受 `parallel.threads_per_job` 影响。给 Snakemake 几个核，就能同时算几个尺度。
- 每个尺度的 `logs/gap_qc/` 和 `logs/windows/` 下多一个 `SAMPLE.backend.json`，记录程序、参数、输入和输出的 SHA-256。不要手工删除或修改。
- 尺度目录的上一级多一个 `.window_locks/` 文件夹，里面是写锁文件。运行结束后文件会留下，这是正常的，不要删除。
- 完成标志 `.done` 由快速程序自己写，规则只检查它在不在。

## 同一个输出目录同时只运行一次

不要让两个流程同时写同一个输出目录，也不要在旧作业结束前补投。快速程序有写锁：同一样本的缺口质控，或同一样本、同一尺度的滑动窗口，只允许一个进程写，跨节点也有效。后来的进程不等待，直接报错：

```text
another process is writing sliding_window of L319_rep1 (w25) in ...: host agent-ARM-40, process 18059, job 43880890, since 2026-12-30 21:26:55. ...
```

看到这条信息时：

1. 用 `djob 作业号` 查这个作业，或到所写的节点上查这个进程。
2. 让它跑完，或者停掉它，然后重新启动自己的流程。进程一结束，锁就自动解除，被强行杀掉也一样。
3. 进程确实已经不在，信息却一直出现，可能是节点失联：换一个新的输出目录。不要删除锁文件，删除后两个进程可能各锁各的文件。

写锁不能代替上面的规定。原程序不参加写锁，Snakemake 自己删除旧文件时也不看写锁，剩下的空隙见 [known_limits.md](known_limits.md)。

## 中断后继续

先按上面“中断后继续”一节解锁并加 `--rerun-incomplete` 重启。能不能在原目录继续，看中断时的状态：

| 状态 | 怎么办 |
|---|---|
| 没有 `.done`，记录 `SAMPLE.backend.json` 有效 | 在原目录重启，缺少的文件会重做 |
| `.done` 还在，但记录里的文件少了或大小变了 | 启动时报 `MixedBackendError`；保留原目录，换新的输出目录重跑 |
| 文件被大小相同的另一个文件覆盖 | 启动时看不出来；核对 SHA-256，不一致就换新的输出目录 |
| 有结果但没有记录，或记录由旧版合同 `gap-window-v1` 写出 | 启动时报 `MixedBackendError`；换新的输出目录 |

试过的中断是：杀掉正在写的程序，以及改名或落盘时出错。没有试过断电、磁盘真的写满和节点失联。

## 预期的资源

只有一对样本的实测：HC04_A01（4 kb）的 L319 两个重复。下面是只打开缺口质控和滑动窗口时的数字，三个开关全开的一次见本页开头。4 核、`parallel.single_thread_blas: true`。原程序跑了一次，1,018 秒；快速程序跑了两次，426 秒和 566 秒，较慢的一次与 11 个别的作业同在一台节点。三次的节点各不相同。调度器记录的作业内存峰值从 15,344 MB 降到 2,901 MB 和 2,828 MB。这一对的 HDF5 文件大小不变。其他染色体和分辨率没有测过，第一次运行时不要按这个数字压低内存申请。详见 [round2_gap_window_report.md](round2_gap_window_report.md)。
