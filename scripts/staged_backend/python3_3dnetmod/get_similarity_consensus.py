# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 比较共识分区的相似度。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

"""
05/21/16 Heidi Norton
This module finds a consensus partition from a number of community partitions by computing the adjusted RAND score between all possible pairs of
community partitions. The consensus partition is selected as the partition that has the highest similarity to all other consensus partitions.
Input:
communities: a (number of partitions) x (number of nodes) matrix containing community assignments
Output:
consensus: a consensus partition that is most similar to all other partitions
avg_simm: average similarity across all partitions.
"""
import numpy as np
import matplotlib.pyplot as pyplot
from sklearn.metrics.cluster import adjusted_rand_score

def get_similarity_consensus(communities):
        npart = communities.shape[0]
        #print 'npart', npart
        pairwise_simm = np.ones((npart,npart))

        # Cache only the plain, small integer-valued float64 labels used by the caller.
        row_keys = None
        if (type(communities) is np.ndarray and communities.dtype == np.dtype("float64")
                and communities.ndim == 2 and communities.size > 0
                and np.all(np.isfinite(communities)) and np.all(communities >= 0)
                and np.all(communities <= communities.shape[1])
                and np.all(communities == np.floor(communities))):
                row_keys = [row.tobytes() for row in communities]
                scores = {}

        # Calculate pairwise similarities between each partition
        for i in range(npart):
                for j in range(i, npart):
                        if row_keys is None:
                                score = adjusted_rand_score(communities[i,:], communities[j,:])
                        else:
                                # ARI is symmetric; raw bytes keep relabelings and signed zero distinct.
                                left, right = row_keys[i], row_keys[j]
                                key = (left, right) if left <= right else (right, left)
                                if key not in scores:
                                        scores[key] = adjusted_rand_score(communities[i,:], communities[j,:])
                                score = scores[key]
                        pairwise_simm[i,j] = score
                        pairwise_simm[j,i] = score

        # make matrix symmetric
        pairwise_simm = (pairwise_simm + np.transpose(pairwise_simm))/2
        #pyplot.imshow(pairwise_simm)
        #pyplot.show()
        #pyplot.clf()


        # compute average pairwise similarity
        avg_pairwise_simm = np.average(pairwise_simm, axis = 0)
        #print "average pairwise similarity",  avg_pairwise_simm


        # find the partition that has the maximal average similarity
        idx = np.argmax(avg_pairwise_simm)
        #print "idx of max average simm", idx

        consensus = communities[idx,:]

        # Compute global average similarity; this represents the 'quality' of the gamma value
        avg_simm = np.average(pairwise_simm)
        #print "global average simm", avg_simm

        return consensus, avg_simm
