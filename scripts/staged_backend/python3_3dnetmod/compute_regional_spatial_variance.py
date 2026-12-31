# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 汇总区域内分区边界的空间方差。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。


import numpy as np

# Thomas Gilgenast

def compute_regional_spatial_variance(regional_counts, window_width, ddof=1):
    n = len(regional_counts)  # the size of the region
    w = window_width  # the width of the window
    r = (w-1)/2  # a "radius" for the window

    variances = []  # list to store variances

    for i in range(3*r, n-r):
        for j in range(r, i-2*r+1):
            counts_slice = regional_counts[j-r:j+r+1, i-r:i+r+1]
            if not np.any(~np.isfinite(counts_slice)):
                variances.append(np.var(counts_slice, ddof=ddof))

    return np.mean(variances)
