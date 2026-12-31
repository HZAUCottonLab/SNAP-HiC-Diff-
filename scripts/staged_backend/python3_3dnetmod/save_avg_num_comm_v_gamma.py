# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 保存不同gamma参数下的平均社区数量。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

import os
from outdir_helper import OUTDIR


def save_avg_num_comm_v_gamma(num_comm, gammas, settings, cell_type,tag):
        for region in gammas:
                filename = 'Avg_num_comm_v_gamma_' + cell_type + '_' + region  + '_' + tag
                dir = OUTDIR + '/GPS/gamma_dynamic_range/'
                dynamic_gammas = open(dir + filename, 'w')
                print('#gamma' + '\t' + 'avg_num_comm' + '\t', file=dynamic_gammas)
                for i in range(len(num_comm[region])):
                        gamma = gammas[region][i]
                        num = num_comm[region][i]
                        temp = str(gamma) + '\t' + str(num)
                        print(temp, file=dynamic_gammas)
                dynamic_gammas.close()
