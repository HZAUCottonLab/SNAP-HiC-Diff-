# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 将区域标签转换回全基因组标签。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

def convert_tag_genomewide_reverse(tag, settings):
        pieces = tag.split('_')
        new_tag = ''
        for i in range(len(pieces)-1):
                piece = pieces[i]
                if piece.startswith('genomewide'):
                        newpiece = 'chr*'
                else:
                        newpiece = piece
                new_tag= new_tag + newpiece + '_'
        new_tag = new_tag + pieces[-1]
        return new_tag
