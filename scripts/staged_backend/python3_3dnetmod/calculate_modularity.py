# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 计算Louvain分区所需模块度结果。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

"""
This module uses the  louvain algorithm to calculate modularity
Input:
A: a square symmetric matrix of 5C counts data that does not contain NaNs
P: a square symmetric matrix with the same dimensions as A that serves as the null model matrix
resolution: structural resolution parameter used to assign communities within the louvain algorithm
seed: an integer seed used to set the random state of the louvain algorithm
Output:
Q, a scalar value of the modularity of the network at the given structural resolution parameter

"""
import numpy as np
from genlouvain import genlouvain


def calculate_modularity(A, P, resolution, seed):
        s = np.sum(A)
        B = (A-resolution*P)/s # B is the modularity matrix
        #print 'mean of modularity matrix', np.mean(np.mean(B))
        #print 'trace of modularity matrix', np.trace(B)
        [Ci, Q] = genlouvain(B, seed)

        return Q, Ci
