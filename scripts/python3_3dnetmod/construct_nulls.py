# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 构建模块度计算使用的空模型矩阵。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。


import numpy as np


"""
This module constructs a Newman Girvan null model for a given symmetric input nxn numpy array.
NGij = ki*kj/(2*m) where ki is the degree of node i, kj is the degree of node j, and m is the total sum of edge weights for the network
"""

def construct_NG_null(A):
        NG = np.outer(np.sum(A,1),np.sum(A,1))/np.sum(A)
        return NG
