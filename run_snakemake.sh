#!/bin/bash
#DSUB -R 'cpu=10'
#DSUB -e %J.err
#DSUB -o %J.out
#DSUB -n SNAPHiCDiff_background_build
#DSUB -aa
#DSUB -q arm
# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-02（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 检查离线环境并启动Snakemake集群任务，设置提交、状态查询和取消命令。
# 使用说明: 环境须在登录节点提前准备；计算节点校验缓存后离线执行。


# SNAP-HiC-Diff Background Build Pipeline
# Submission script for Snakemake with dsub cluster executor

set -euo pipefail

WORKDIR="$(cd "$(dirname "$0")" && pwd)"
cd "${WORKDIR}"

MELTRON_CLI="${WORKDIR}/env/Meltron/command_line_apps/Meltron.R"
if [[ ! -f "${MELTRON_CLI}" ]]; then
    echo "ERROR: Meltron source is missing: ${MELTRON_CLI}" >&2
    echo "Initialize it with: git submodule update --init --recursive" >&2
    exit 1
fi

SNAKEFILE="${SNAKEFILE:-Snakefile}"
CONFIG="${CONFIG:-config/config.yaml}"
DSUB_SUBMIT_CMD="${DSUB_SUBMIT_CMD:-config/dsub_submit.sh}"

# Conda environments are built on the login node; compute nodes must stay offline.
export CONDA_PREFIX_DIR="${WORKDIR}/.snakemake/conda"
bash "${WORKDIR}/scripts/conda_envs.sh" verify
export CONDA_OFFLINE=true

# Create log directories
mkdir -p logs/cluster

# NOTE: Snakemake --use-conda handles environment activation automatically.
# No need to manually activate conda environments.

# Run snakemake with cluster-generic executor
snakemake \
    --executor cluster-generic \
    --use-conda \
    --conda-prefix "${CONDA_PREFIX_DIR}" \
    -j 1000 \
    -s "${SNAKEFILE}" \
    --configfile "${CONFIG}" \
    --rerun-incomplete \
    --keep-going \
    --latency-wait 180 \
    --cluster-generic-submit-cmd "bash ${DSUB_SUBMIT_CMD} {threads} {rulename}" \
    --cluster-generic-status-cmd "bash config/dsub_status.sh" \
    --cluster-generic-cancel-cmd dkill \
    --cluster-generic-cancel-nargs 1 \
    all
