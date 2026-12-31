# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 保存有效范围内的gamma参数。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

import os
from outdir_helper import OUTDIR


def save_gammas_in_range(settings, cell_type, new_gammas,tag):
        dir = OUTDIR + '/GPS/gamma_dynamic_range/'
        if not os.path.isdir(dir): os.makedirs(dir)
        for region in new_gammas:
                filename = 'gamma_dynamic_range_' + cell_type + '_' + region  + '_' + tag
                final_gammas = open(dir + filename, 'w')
                print('#gamma', file=final_gammas)
                for i in range(len(new_gammas[region])):
                        print(new_gammas[region][i], file=final_gammas)
                final_gammas.close()
