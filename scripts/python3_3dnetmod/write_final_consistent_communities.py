# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 写出最终一致结构域区间。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。



def write_final_consistent_communities(community_list, path):

        out_file = open(path, 'w')
        for element in community_list:
                output = element['chr'] + '\t' + element['start'] + '\t' + element['end']
                print(output, file=out_file)

        out_file.close()
