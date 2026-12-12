# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 生成一致结构域结果文件的输出路径。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

# Nutures
# time: 2026-01-07
# Purpose: Central output directory for Python3 3DNetMod; overridable via PY3_OUTDIR.

import os
import hashlib


def consensus_filtered_filename(region, tag, gamma):
    digest = hashlib.sha256(
        "{}|{}|{}".format(region, tag, gamma).encode()
    ).hexdigest()[:16]
    return "Consensus_filtered_{}_{}_gamma_{}.csv".format(
        region, digest, gamma
    )


# When PY3_OUTDIR is set (e.g. by run_python3_pipeline.sh), all output goes there.
# Default "output" keeps legacy behavior (repo-root/output when run from repo root).
OUTDIR = os.environ.get("PY3_OUTDIR", "output")
