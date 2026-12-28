# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 绘制空间方差分布和阈值。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt



def plot_variance_distribution(variance_distribution, variance_threshold, output, color = '0.87'):
        mpl.rcdefaults()
        results, edges = np.histogram(variance_distribution, bins = 50, density = True)
        binWidth = edges[1] - edges[0]
        plt.bar(edges[:-1], results*binWidth, binWidth, color = color)
        plt.axvline(x = variance_threshold, color = 'red')
        plt.savefig(output, dpi = 300, bbox_inches = 'tight')
        plt.clf()
        plt.close()


def plot_variance_distribution_zoom(variance_distribution, variance_threshold, output, xmax, color = '0.87'):
        mpl.rcdefaults()
        #results, edges = np.histogram(variance_distribution, bins = 50, range = (0,50), density=True)
        variance_distribution = np.asarray(variance_distribution)
        to_plot = variance_distribution[variance_distribution<xmax]
        to_plot.tolist()
        if len(to_plot) > 0:
                #results, edges = np.histogram(to_plot, bins = 50, density = True)
                #binWidth = 0.3
                binWidth = (xmax*0.6)/15.0 # so that different zooms have the same bin width
                results, edges = np.histogram(to_plot, bins= np.arange(min(to_plot), max(to_plot) + binWidth, binWidth), density = True)
                #binWidth = edges[1] - edges[0]
                plt.bar(edges[:-1], results*binWidth, binWidth, color = color)
                plt.axvline(x = variance_threshold, color = 'red')
                plt.xlim((0,xmax))
                plt.savefig(output, dpi = 300, bbox_inches = 'tight')
                plt.clf()
                plt.close()

def plot_variance_distribution_zoomout(variance_distribution, variance_threshold, output, xmax, color = '0.87'):
        mpl.rcdefaults()
        #results, edges = np.histogram(variance_distribution, bins = 50, range = (0,50), density=True)
        variance_distribution = np.asarray(variance_distribution)
        to_plot = variance_distribution[variance_distribution<xmax]
        to_plot.tolist()
        if len(to_plot)>0:
                #results, edges = np.histogram(to_plot, bins = 50, density = True)
                #binWidth = 5
                binWidth = (xmax*0.3)/15.0
                results, edges = np.histogram(to_plot, bins= np.arange(min(to_plot), max(to_plot) + binWidth, binWidth), density = True)
                #binWidth = edges[1] - edges[0]
                plt.bar(edges[:-1], results*binWidth, binWidth, color = color)
                plt.axvline(x = variance_threshold, color = 'red')
                plt.xlim((0,xmax))
                plt.savefig(output, dpi = 300, bbox_inches = 'tight')
                plt.clf()
                plt.close()
