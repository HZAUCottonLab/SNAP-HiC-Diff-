#!/usr/bin/env bash
# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-08-31（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 查询Donau作业状态并转换为Snakemake识别的状态。

# Translate a Donau job state for Snakemake's cluster-generic executor.

set -euo pipefail

job_id="${1:?missing job id}"
state="$(djob "${job_id}" | awk 'NR == 2 {print $3}')"

case "${state}" in
    SUCCEEDED) printf 'success\n' ;;
    FAILED|CANCELED|CANCELLED|ENDED) printf 'failed\n' ;;
    *) printf 'running\n' ;;
esac
