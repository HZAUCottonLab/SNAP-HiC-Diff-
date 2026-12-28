# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 绘制模块度或空间方差相关散点图。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

import matplotlib
import matplotlib.pyplot as pyplot
import numpy as np
import os

def make_scatterplots(x, y, filename, dir):
        matplotlib.rcdefaults()
        if not os.path.isdir(dir): os.makedirs(dir)
        fig = pyplot.figure(figsize = (6, 4))
        ax1 = pyplot.subplot(111)
        l=ax1.plot(x, y, '.', color = 'g', markersize = 5)
        l = ax1.fill_between(x, y)
        ax1.set_xlim(np.min(x), np.max(x))
        ax1.set_ylim(0, np.max(y) + 5)
        ax1.grid('off')
        ax1.tick_params(axis = 'both', which = 'major', labelsize = 6)

        # Change the fill into a blueish color
        l.set_facecolors([[.5,.8,.5,0]])

        # change th edge color and thicknesss
        l.set_edgecolors([[0, .5, 0, .3]])
        l.set_linewidths([1])
        pyplot.savefig(os.path.join(dir,filename), dpi = 300)
        pyplot.clf()


def make_scatterplots_zoom(x, y, filename, dir, xrange):
        matplotlib.rcdefaults()
        if not os.path.isdir(dir): os.makedirs(dir)
        fig = pyplot.figure(figsize = (6, 4))
        ax1 = pyplot.subplot(111)
        l=ax1.plot(x, y, '.', color = 'g', markersize = 10)
        l = ax1.fill_between(x, y)
        #ax1.set_xlim(np.min(x), np.max(x))
        ax1.set_xlim(xrange)
        #ax1.set_ylim(0, np.max(y) + 5)
        ax1.set_ylim(0, 12)
        ax1.grid('off')
        ax1.tick_params(axis = 'both', which = 'major', labelsize = 6)

        # Change the fill into a blueish color
        l.set_facecolors([[.5,.8,.5,0]])

        # change th edge color and thicknesss
        l.set_edgecolors([[0, .5, 0, .3]])
        l.set_linewidths([1])
        pyplot.savefig(os.path.join(dir,filename), dpi = 300)
        pyplot.clf()


def make_scatterplots_no_line(x, y, filename, dir):

        if not os.path.isdir(dir): os.makedirs(dir)
        fig = pyplot.figure(figsize = (6, 4))
        ax1 = pyplot.subplot(111)
        l=ax1.plot(x, y, '.', color = 'g', markersize = 5)
        #l = ax1.fill_between(x, y)
        ax1.set_xlim(np.min(x), np.max(x))
        ax1.set_ylim(0, np.max(y) + 5)
        ax1.grid('on')
        ax1.tick_params(axis = 'both', which = 'major', labelsize = 6)

        # Change the fill into a blueish color
        #l.set_facecolors([[.5,.8,.5,0]])

        # change th edge color and thicknesss
        #l.set_edgecolors([[0, .5, 0, .3]])
        #l.set_linewidths([1])
        pyplot.savefig(os.path.join(dir,filename), dpi = 300)
        pyplot.clf()


def make_scatterplots_threshold(x, y, threshold, filename, dir):

        if not os.path.isdir(dir): os.makedirs(dir)
        fig = pyplot.figure(figsize = (6, 4))
        ax1 = pyplot.subplot(111)
        l=ax1.plot(x, y, '.', color = 'g', markersize = 5)
        l = ax1.fill_between(x, y)
        ax1.set_xlim(np.min(x), np.max(x))
        ax1.set_ylim(0, np.max(y) + 5)
        ax1.grid('on')
        ax1.tick_params(axis = 'both', which = 'major', labelsize = 6)

        # Change the fill into a blueish color
        l.set_facecolors([[.5,.8,.5,0]])

        # change th edge color and thicknesss
        l.set_edgecolors([[0, .5, 0, .3]])
        l.set_linewidths([1])
        pyplot.axhline(y=threshold, color = 'b')
        pyplot.savefig(os.path.join(dir,filename), dpi = 300)
        pyplot.clf()
