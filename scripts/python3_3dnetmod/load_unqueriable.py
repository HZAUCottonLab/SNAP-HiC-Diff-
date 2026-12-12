# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 读取不可查询区域记录。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。


def load_unqueriable(filename):
        regions = []
        input = open(filename, 'r')
        for line in input:
                if line.startswith('#'):
                        continue
                else:
                        pieces = line.strip().split('\t')
                        region = {}
                        region['chrom'] =  pieces[0]
                        region['start'] = int(pieces[1])
                        region['end'] = int(pieces[2])
                        regions.append(region)

        input.close()
        return regions
