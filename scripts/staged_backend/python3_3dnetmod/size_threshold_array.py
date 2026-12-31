# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 按结构域大小构造筛选条件。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。


import itertools
import numpy as np
"""
This module zeroes out communities that are less than an input size_threshold.
[1, 1, 1, 2, 2, 3, 3, 3, 3, 4, 5, 5, 5, 6, 6]
with a size threshold of 2 becomes:
[1, 1, 1, 0, 0, 3, 3, 3, 3, 0, 5, 5, 5, 0, 0]
"""
def size_threshold_array(array, size_threshold):
        grouped = [list(g) for k, g in itertools.groupby(array)]
        thresholded_grouped = []
        for item in grouped:
                if len(item)<=size_threshold:
                        item = [0]*len(item)
                thresholded_grouped.append(item)

        thresholded_array = [x for sublist in thresholded_grouped for x in sublist]

        return np.asarray(thresholded_array)
