# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 依据区域坐标切分全基因组互作矩阵。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

import os
import sys
import re
import random
import copy
import csv
import numpy as np


def _bin_index(bin_name):
     parts = bin_name.split('_')
     if len(parts) > 3 and parts[2] == 'BIN':
          return int(parts[3])
     return int(parts[2])

'''
     split counts into uniform regions with overlap and no deadzone removal.  Assumes 5C format
     for input counts and bed (region_BIN_###)

'''


class MatrixMake:
      Maximum = 0
      Minimum = 100000
      logged = False

      def __init__(self, filename,filename2,start,stop,first,last,number,region,logged,stride,overlap,qnorm,find_char_counts,final_start,pixels=None,bed_rows=None):
           self.filename = filename  #input counts
           self.filename2 = filename2
           self.start = int(start)
           self.stop = int(stop)
           self.first = int(first)
           self.last = int(last)
           self.pcount = []
           self.list_of_bins = []
           self.list_of_regions = []
           self.number = number
           MatrixMake.logged = logged
           self.stop_processing = False
           self.stride = stride
           self.overlap = overlap
           self.end = 0
           self.qnorm = qnorm
           self.final_start = final_start
           self.find_char_counts = find_char_counts
           self.current_char_counts = find_char_counts
           self.increase_current_char_counts = True

           for i in range(int(self.start),int(self.stop)+1):
               self.list_of_bins.append(i)

           MatrixMake.Maximum = int(self.last)
           MatrixMake.Minimum = int(self.first)

           self.Heatmap = np.zeros(((self.stop-self.start)+1,(self.stop-self.start)+1))
           self.region = region
           if pixels is None:
                self.readfile()
           else:
                self.readmemory(pixels, bed_rows)
           self.fillemptydiags()
           self.pCountMake()


      def readfile(self):

           f = open(self.filename,"r")
           f.seek(self.find_char_counts)
           counter = 0
           testing_start = True
           for lines in f.readlines():
                if testing_start:
                    print(lines)
                    testing_start = False
                offset = len(lines) #must account for \n for character offset
                counter = counter + 1
                lines = lines.strip('\n')
                values = lines.split('\t')
                values = [i.strip(' ') for i in values]
                self.test(values)
                if self.increase_current_char_counts:
                     self.current_char_counts = self.current_char_counts  +  offset
                if (lines == ""): #EOF
                     self.end = 1
                if self.stop_processing:  #keep from wasting too much time processing lines if exceeds the end
                     counter = -10
                     break
           f.close()

           if counter >= 0:  #end
                self.end = 1

           f = open(self.filename2,"r")
           processing = 1
           for lines in f.readlines():
               lines = lines.strip('\n')
               values = lines.split('\t')
               values = [i.strip(' ') for i in values]
               self.test2(values,processing)
           f.close()

      def readmemory(self, pixels, bed_rows):
           """Feed indexed local pixels through the unchanged scientific parser."""
           bin1, bin2, values = pixels
           left = int(np.searchsorted(bin1, self.start, side="left"))
           right = int(np.searchsorted(bin1, self.stop, side="right"))
           for index in range(left, right):
                # parallelchr writes %f before MatrixMake reads its chromosome file.
                first = str(int(bin1[index]))
                second = str(int(bin2[index]))
                if eval(self.qnorm):
                     first = "input_BIN_" + first
                     second = "input_BIN_" + second
                self.test([first, second, "%f" % float(values[index])])
           for row in bed_rows[max(0, self.start - 1):self.stop]:
                self.test2(row, 1)
           self.end = int(right == len(bin1))

      def test(self,values):
           #test to see if input line from counts is suitable for storage

           if eval(self.qnorm):
                firstcol = _bin_index(values[0])
                secondcol = _bin_index(values[1])
           else:
                firstcol = values[0]
                secondcol = values[1]


           if ((int(firstcol) >= int(self.start)) and (int(firstcol) <= int(self.stop))):
                if ((int(secondcol) >= int(self.start)) and (int(secondcol) <= int(self.stop))):
                       bin1 = int(firstcol) - self.start
                       bin2 = int(secondcol) - self.start
                       if ((int(firstcol) >= (self.stop - self.overlap)) or (int(firstcol) >= self.final_start)):
                            self.increase_current_char_counts = False
                       if eval(MatrixMake.logged):
                            if float(values[2]) >= 1:
                                 self.Heatmap[bin1][bin2] = np.log2(float(values[2]))
                                 self.Heatmap[bin2][bin1] = np.log2(float(values[2]))
                            else:
                                 self.Heatmap[bin1][bin2] = 0
                                 self.Heatmap[bin2][bin1] = 0
                       else:
                            if float(values[2]) >= 0: #remove neg value from consideration
                                 self.Heatmap[bin1][bin2] = float(values[2])
                                 self.Heatmap[bin2][bin1] = float(values[2])
                            else:
                                 self.Heatmap[bin1][bin2] = 0
                                 self.Heatmap[bin2][bin1] = 0

           if int(firstcol) > self.stop:
                self.stop_processing = True

      def test2(self,values,processing):

           if eval(self.qnorm):
                forthcol = _bin_index(values[3])
           else:
                forthcol = values[3]
           binstart = int(forthcol) - self.start
           digits = len(str(MatrixMake.Maximum))

           if (int(forthcol) in self.list_of_bins):
               self.list_of_regions.append([values[0],values[1],values[2],str(self.region) + str(self.number).zfill(5) + "_BIN_" + str(binstart).zfill(digits)])  #attach all rows of .bed input to matching bins

      def fillemptydiags(self):
          #fill in empty diagonals
          diag_of_interest = []
          #find empty diagonals
          for i in range(0,len(self.Heatmap)):
              #diagonal is all zeros
              if float(len(self.Heatmap.diagonal(i)[self.Heatmap.diagonal(i)==0]))/float(len(self.Heatmap.diagonal(i))) == 1:
                  diag_of_interest.append(i)
              else:
                  break #immediately exit, avoid looking at off diagonals far from diagonal
          if len(diag_of_interest) > 0:
               np.fill_diagonal(self.Heatmap,0.0001) #if center is all zeros reset to 0.0001
               for col in range(len(diag_of_interest),1,-1):  #start at furthest from center diagonal
                   col_of_interest = diag_of_interest[col-1]
                   col_gap = diag_of_interest[col-1]
                   #only evaluate if there is a neighbor to right (diagonals not equal in size)
                   while col_of_interest < (len(self.Heatmap) - 1):
                       value = self.Heatmap[col_of_interest-(1*col_gap)][col_of_interest + 1]
                       self.Heatmap[col_of_interest-(1*col_gap)][col_of_interest] = value
                       self.Heatmap[col_of_interest][col_of_interest-(1*col_gap)] = value
                       col_of_interest = col_of_interest + 1
               #adjust center diagonal
               col_of_interest = 0
               while col_of_interest < (len(self.Heatmap) - 1):
                   value = self.Heatmap[col_of_interest][col_of_interest+1]
                   self.Heatmap[col_of_interest][col_of_interest] = value
                   col_of_interest = col_of_interest + 1
               for col in range(len(diag_of_interest)):
                   self.Heatmap[len(self.Heatmap) - 1 - col][len(self.Heatmap) - 1 - col] = 0.0001 #prevent left over zeros from influencing bad region removal



      def pCountMake(self):
          #store pcount data

          digits = len(str(MatrixMake.Maximum))
          temppcount =  []
          b = self.start + 1
          for i in range(0,len(self.Heatmap)):
               for a in range(self.start,b):
                   self.pcount.append([str(self.region) + str(self.number).zfill(5) + "_BIN_" + str(i).zfill(digits),str(self.region) + str(self.number).zfill(5) + "_BIN_" + str(a-self.start).zfill(digits),str(self.Heatmap[i][a-self.start]).strip(" ")])
               b = b + 1


      def save(self,fileName,fileName2,fileName3):

               np.savetxt("input/" + fileName, self.Heatmap, delimiter=',',fmt='%f')

               with open("input/" + fileName2,"w") as counts, open("input/" + fileName3,"w") as bed:
                    self.write_pair(counts, bed)

      def write_pair(self, counts, bed):
           """Append exactly one legacy window, including its trailing newline."""
           counts.write('\n'.join('\t'.join('{:1}'.format(item) for item in row) for row in self.pcount))
           counts.write('\n')
           bed.write('\n'.join('\t'.join('{:1}'.format(item) for item in row) for row in self.list_of_regions))
           bed.write('\n')



def window_plan(chrom, size, overlap, stride, logged, qnorm):
     """Original process4 constructor sequence, including its terminal group."""
     copies = int(np.floor((size-(overlap +1))/stride))
     extension = (size - (overlap+1)) % stride
     if eval(qnorm):
          begin = 0
          start = 0
     else:
          begin = 1
          start = 1
     last = size
     stop = start + stride
     if overlap > stride:
          if eval(qnorm):
               begin = overlap
               start = overlap
          else:
               begin = 1 + overlap
               start = 1 + overlap
          stop = start + stride
          copies = int(np.floor((size-(overlap + 1))/stride))
     maj_region_size = 3
     if copies >= maj_region_size:
          remainder = copies % maj_region_size
          number_maj_regions = int((copies - remainder)/maj_region_size)
     else:
          maj_region_size = 1
          number_maj_regions = copies
          remainder = 0
     if eval(qnorm):
          final_start = stride*copies
          final_end = size - 1
     else:
          final_start = stride*copies + 1
          final_end = size
     groups = {}
     rep = 1
     for majreg in range(1, number_maj_regions + 2):
          identifier = str(chrom) + "." + str(majreg)
          groups[identifier] = {"id": identifier, "chrom": str(chrom), "windows": []}
     # The original can name a negative terminal group on very short inputs.
     def add_window(majreg, window_start, window_stop):
          identifier = str(chrom) + "." + str(majreg)
          target = groups.setdefault(identifier, {"id": identifier, "chrom": str(chrom), "windows": []})
          target["windows"].append(dict(start=window_start, stop=window_stop, first=begin,
               last=last, number=rep, region="HiC" + str(chrom), logged=logged,
               stride=stride, overlap=overlap, qnorm=qnorm, final_start=final_start))
     for i in range(0, number_maj_regions):
          for j in range(0, maj_region_size):
               add_window(i + 1, start, stop)
               start = stop - overlap
               stop = stop + stride
               rep = rep + 1
     majreg = number_maj_regions + 1
     for j in range(0, remainder):
          add_window(majreg, start, stop)
          start = stop - overlap
          stop = stop + stride
          rep = rep + 1
     if extension > 0:
          add_window(majreg, final_start, final_end)
     return list(groups.values()), number_maj_regions + 1


def process4(element):
     #looks for qnormed counts

     chr = element[0]
     bed = element[1]
     counts = element[2]
     sample = element[3]
     overlap = int(element[4])
     stride = int(element[5])
     logged = element[6]
     size = int(element[7])
     qnorm = element[8]
     tag = element[9]
     file=str(chr) + "_" + tag + "_" + str(sample)# Update 'NAME' to be incorporated into output file name
     if eval(qnorm):
         counts_file='input/' + str(sample) + str(chr) + '_' + tag + '_qnormed.counts' #Update 'COUNTS' to the file path of specific chromosome counts file
     else:
         counts_file='input/' + str(chr) + '_' + tag + "_" + str(counts)
     bed_file='input/' + str(chr) + "_" + tag + "_" + bed #Update 'BED' to the .bed file path of specific bed counts file

     groups, number_superregions = window_plan(chr, size, overlap, stride, logged, qnorm)
     seek = 0
     for group in groups:
          for window in group["windows"]:
               file = group["id"] + "_" + tag + "_" + str(sample)
               data = MatrixMake(counts_file, bed_file, find_char_counts=seek, **window)
               rep = window["number"]
               data.save(file + str(rep).zfill(5) + "_heatmap.csv", file + str(rep).zfill(5) + "_pvalues.counts", file + str(rep).zfill(5) + ".bed")
               seek = data.current_char_counts
               print(seek)
     return chr, number_superregions


if __name__ == "__main__":
     process4()
