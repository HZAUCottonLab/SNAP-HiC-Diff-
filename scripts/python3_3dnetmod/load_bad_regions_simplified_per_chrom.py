#!/usr/bin/env python3
# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 兼容旧版分染色体排除区域读取模块。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

"""Compatibility shim for legacy per-chromosome simplified import."""

from load_bad_regions import load_bad_regions

__all__ = ["load_bad_regions"]
