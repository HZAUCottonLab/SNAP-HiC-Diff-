# 新数据使用带状绝缘分数后端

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

两步都默认关闭，互不依赖，可以只开一个。结果与原程序相同：表格逐字节一致，HDF5 中的数值逐位一致。

## 打开

在 `config/config.yaml` 中去掉这两行的 `#`，并把 `outdir` 指向新的输出目录：

```yaml
gap_qc: {backend: fast}
sliding_window: {backend: fast}
```

同一目录里不能混放两种后端的结果，否则流程启动时报 `MixedBackendError` 并停止。

## 与原来不同的地方

- 快速缺口质控每个样本只有一个作业（规则 `compute_gap_qc_fast`），一次写出全部窗口尺度的表。日志在 `OUTDIR/logs/compute_gap_qc_fast/SAMPLE.log`，不在各尺度的目录里。
- 快速滑动窗口仍是每个样本、每个尺度一个作业，但只用 1 个线程，不受 `parallel.threads_per_job` 影响。给 Snakemake 几个核，就能同时算几个尺度。
- 每个尺度的 `logs/gap_qc/` 和 `logs/windows/` 下多一个 `SAMPLE.backend.json`，记录程序、参数、输入和输出的 SHA-256。不要手工删除或修改。

中断后继续的方法与上面相同。

## 预期的资源

以 HC04_A01（4 kb）的一对样本为例，4 核、`parallel.single_thread_blas: true`：流程从 1,018 秒降到 426 秒，作业内存峰值从 15.3 GB 降到 2.9 GB。HDF5 文件的大小不变。其他染色体和分辨率没有测过，第一次运行时不要按这个数字压低内存申请。详见 `round2_gap_window_report.md`。
