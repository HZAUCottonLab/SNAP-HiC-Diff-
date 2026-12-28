# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 生成分区显示用颜色映射。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

from matplotlib import cm
import numpy as np
import matplotlib as mpl
mpl.use('Agg')

def get_colormap():
        # Custom jet colormap with 0 = black
        my_cmap = cm.get_cmap('jet', 100)
        my_cmap_values = my_cmap(np.arange(100))
        my_cmap_values = np.insert(my_cmap_values, 0, [0,0,0,0], axis=0)
        my_cmap = mpl.colors.LinearSegmentedColormap.from_list("my_cmap", my_cmap_values)
        return my_cmap
