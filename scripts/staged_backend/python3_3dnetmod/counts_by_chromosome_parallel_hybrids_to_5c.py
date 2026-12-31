# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 按染色体整理混合互作数据并转换标签。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

import numpy as np
from read_settings import read_settings
import sys

def parallelchr(element):

     #settings = read_settings('settings_genomewide.txt')
     tag = element[4]
     counts = open('input/' + element[3], 'r')
     counts_out = open('input/' + element[0] + '_' + tag + '_' + element[3], 'w')
     for line in counts:
          pieces = line.strip().split('\t')
          bin_1 = pieces[0]
          bin_2 = pieces[1]
          value = pieces[2]
          if int(bin_1) >= element[1] and int(bin_1) <= element[2]:
               modbin_1 = "HiC"+ str(element[0]).strip(" ") + "_BIN_" + str(int(bin_1) - element[1]) #adjust bin 1 to start at 1 per region
               modbin_2 = "HiC" + str(element[0]).strip(" ") + "_BIN_" + str(int(bin_2) - element[1]) #adjust bin 2 relative to bin 1
               temp = "%s\t%s\t%f" % (modbin_1, modbin_2, float(value))
               print(temp, file=counts_out)
          if int(line.strip().split('\t')[0]) > element[2]:
               break
     return 0


if __name__ == "__main__":
     parallelchr()
