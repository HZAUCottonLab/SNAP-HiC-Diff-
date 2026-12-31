# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 从分区标签提取左右边界位置。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

import numpy as np
def find_left_right_boundary_from_partition(partition):

        #print 'in find_left_right_boundary_from_partition'
        idx = np.where(partition == 1)

        #print 'idx: '
        #print idx
        #print 'printed idx'
        min = np.min(idx)
        max = np.max(idx)

        return min, max
