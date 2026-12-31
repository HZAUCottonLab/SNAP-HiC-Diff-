# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 计算区域的重叠信息。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

from check_intersect import check_intersect

def get_overlap(a, b):
        #print 'in get overlap'
        #print a
        #print b
        if a['chrom'] == b['chrom']:
                if (a['start']>b['start']) and (a['end']< b['end']): # community A is fully encompassed in B
                        #print "(a['start']>b['start']) and (a['end']< b['end'])"
                        overlap = a['end'] - a['start']
                        #print overlap
                        return overlap
                elif (b['start']>a['start']) and (b['end']< a['end']): # community B is fully encompassed in A
                        #print "(b['start']>a['start']) and (b['end']< a['end'])"
                        overlap = b['end'] - b['start']
                        #print overlap
                        return overlap
                elif check_intersect(a,b):

                        if a['start'] < b['end']:
                                #print "a['start'] < b['end']"
                                overlap = b['end'] - a['start']
                                #print overlap
                                return overlap
                        elif b['start'] < a['end']:
                                #print "b['start'] < a['end']"
                                overlap = a['end'] - b['start']
                                #print overlap
                        else:
                                print('intersect, but did not find an overlap!')
                else:
                        overlap = 0
                        #print overlap
                        return 0
        else:
                overlap = 0
                #print overlap
                return 0
