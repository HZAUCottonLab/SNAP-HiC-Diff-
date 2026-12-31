# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 按染色体并行整理互作计数。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

import numpy as np
from read_settings import read_settings

def parallelchr(element):

     #settings = read_settings('settings_genomewide.txt')
     #counts = open('input/' + settings["counts_file_1"], 'r')
     tag = element[0][4]
     counts = open('input/' + str(element[0][3]), 'r')
     #counts_out = open('input/' + element[0] + '_' + str(settings["counts_file_1"]), 'w')
     counts_out = open('input/' + element[0][0] + '_' + tag + '_' + str(element[0][3]), 'w')
     lookat = 0
     for line in counts:
          pieces = line.strip().split("\t")
          bin_1 = int(pieces[0])
          bin_2 = int(pieces[1])
          value = pieces[2]
          while lookat < len(element) and bin_1 > element[lookat][2]:
               counts_out.close()
               lookat = lookat + 1
               if lookat < len(element):
                    counts_out = open("input/" + element[lookat][0] + "_" + tag + "_" + str(element[lookat][3]), "w")
          if lookat >= len(element):
               break
          if bin_1 < element[lookat][1]:
               continue
          modbin_1 = (bin_1 - element[lookat][1]) + 1
          modbin_2 = (bin_2 - element[lookat][1]) + 1
          temp = "%s\t%s\t%f" % (modbin_1, modbin_2, float(value))
          print(temp, file=counts_out)
     counts_out.close()
     return 0


if __name__ == "__main__":
     parallelchr()
