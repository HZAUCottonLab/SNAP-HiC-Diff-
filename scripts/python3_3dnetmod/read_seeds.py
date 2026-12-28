# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 读取固定随机种子列表。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

"""
This module reads in a .txt file of random seeds and returns a list of integer seeds
"""
import os

def read_seeds(seed_file, num_part):
        if not os.path.isabs(seed_file) and not os.path.isfile(seed_file):
                code_dir = os.environ.get('PY3_CODEDIR', os.path.dirname(os.path.abspath(__file__)))
                candidate = os.path.join(code_dir, seed_file)
                if os.path.isfile(candidate):
                        seed_file = candidate
        seeds = []
        input = open(seed_file, 'r')
        num_part = int(num_part)
        for line in input:
                seed = int(line.strip())
                if seed not in seeds:
                        seeds.append(seed)

        if num_part <=100:
                seeds = seeds[0:num_part]
        input.close()
        print("number of seeds",  len(seeds))
        return seeds


def main():
        seed_file = 'gen_louvain_seed.txt'
        seeds = read_seeds(seed_file)
        filename = 'gen_louvain_100_seeds.txt'
        seeds_to_write = open(filename, 'w')
        for i in range(100):
                print(seeds[i], file=seeds_to_write)
        seeds_to_write.close()


if __name__ == '__main__':
        main()
