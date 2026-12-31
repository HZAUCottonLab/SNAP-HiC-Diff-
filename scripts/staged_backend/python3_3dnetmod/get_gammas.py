# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 生成gamma参数序列。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

def get_gammas(gamma_file):
        """
        Reads from a list of gamma and returns a list of float gammas
        INPUTs
        -----
        gamma_file, str
        name of file containing a separate gamma on each line
        OUTPUTs
        gamma, list of floats
        all the gammas from gamma_file
        """
        gammas = []
        input = open(gamma_file, 'r')
        for line in input:
                if line.startswith('#'):
                        continue
                else:
                        gamma = float(line.strip().split(' ')[0])
                        gammas.append(gamma)
        input.close()
        #print 'gammas: '
        #print gammas

        return gammas
