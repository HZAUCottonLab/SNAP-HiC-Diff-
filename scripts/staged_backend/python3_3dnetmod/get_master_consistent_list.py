# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 汇总一致社区的主列表。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。



def get_master_consistent_list(communities1, communities2):
        master_consistent_list = []
        master_consistent_names = []
        for community in communities1:
                community_id = community['chr'] + '_' + community['start'] + '_' + community['end']
                if community_id not in master_consistent_names:
                        master_consistent_names.append(community_id)
                        master_consistent_list.append(community)

        for community in communities2:
                community_id = community['chr'] + '_' + community['start'] + '_' + community['end']
                if community_id not in master_consistent_names:
                        master_consistent_names.append(community_id)
                        master_consistent_list.append(community)


        return master_consistent_list
