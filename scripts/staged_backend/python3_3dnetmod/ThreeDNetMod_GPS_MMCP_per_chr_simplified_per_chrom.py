#!/usr/bin/env python3
# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 兼容旧版按染色体简化模块的导入路径。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

"""Compatibility shim for legacy per-chromosome simplified import."""

from ThreeDNetMod_GPS_MMCP_per_chr import collective

__all__ = ["collective"]
