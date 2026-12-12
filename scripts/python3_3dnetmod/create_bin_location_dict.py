# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 构建bin标识到基因组位置的映射。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

"""
This module creates a dictionary of 5C bin locations.
Input: .bed file of the format
#Chromosome     Start Site      End Site        Bin ID
Ouptut: nested dictionary of bin_locations:
bin_location[region][bin_index] = [bin_name, chr, start, end]
"""

def create_bin_location_dict(bed_filename):
        def _region_name(bin_name):
                if '_BIN_' in bin_name:
                        return bin_name.rsplit('_BIN_', 1)[0]
                return bin_name.split('_')[0]

        def _bin_index(bin_name):
                parts = bin_name.split('_')
                if len(parts) > 3 and parts[2] == 'BIN':
                        return int(parts[3])
                return int(parts[2])

        # Create a bin location dictionary
        input = open(bed_filename, 'r')
        bin_location = {} # nested dictionary with keys as regions and bin numbers within regions and values as a list of genomic coordinates.
        for line in input:
                if line[0:1] == '#':
                        continue
                else:
                        chr = line.strip().split('\t')[0]
                        start = int(line.strip().split('\t')[1])
                        end = int(line.strip().split('\t')[2])
                        bin_name = line.strip().split('\t')[3]
                        region = _region_name(bin_name)
                        index_bin = _bin_index(bin_name)
                        if region not in bin_location:
                                bin_location[region] = {}
                        bin_location[region][index_bin] = [bin_name, chr, start, end]
        input.close()

        return bin_location
