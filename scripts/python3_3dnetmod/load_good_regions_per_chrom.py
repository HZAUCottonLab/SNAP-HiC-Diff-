# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 读取单条染色体的有效区域。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

from outdir_helper import OUTDIR


def load_good_regions(settings,tag,chrom):
    samples= []
    good_regions_dict = {}
    for sample_inst in settings:
         if sample_inst[:7] == 'sample_':
             samples.append(settings[sample_inst])
    samples = sorted(samples)
    all_sample_tag = ''
    for sample in samples:
         all_sample_tag = all_sample_tag + sample + '_'

    good_region_file = OUTDIR + '/GPS/bad_region_removal/good_regions_' + all_sample_tag + tag + '_' + chrom +'.txt'
    goodregions = []
    input = open(good_region_file, 'r')
    for line in input:
        if line.startswith('#'):
             continue
        else:
             region = line.strip().split('\t')[0]
             chrom = line.strip().split('\t')[1]
             if (region[-3:] !='001'):
                  goodregions.append((region, chrom))

    print('loaded good regions except for the first region of each chromosome ', goodregions)
    return goodregions
