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

配对作业默认用 4 核、20 GB、每进程一个 BLAS 线程。要恢复 12 核，把 `config/hc04_a01_d300m.yaml` 中的 `pair: 4` 改成 `pair: 12`，内存和 BLAS 设置随之恢复。
