#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import division
import math
import time

Wseries = []
f = open('TableS1.tsv', 'r')
for i in f:
	Wseries.append(i.strip())
f.close()

# print('\n'.join(map(str, Wseries)))

# A) very wet: all positive
# B) wet: never two consecutive negatives AND <20% negatives in total
# C) no-stress: never two consecutive negatives
#
# D) minimum stress: two consecutive negatives exactly once
# E) repeated minimum stress: two consecutive negatives two or three times
# F) frequent minimum stress: two consecutive negatives
#
# G) moderate stress: three consecutive negatives exactly once
# H) repeated moderate stress: three consecutive negatives
#
# I) strong stress: four consecutive negatives exactly once
# J) repeated strong stress: four consecutive negatives

for row in Wseries:
	if (row.find("0") == -1):
		row = row + "A"
		print(row)
	else:
		if (row.find("0;0;0;0;0") != -1 ):
			row = row + "X"
			print(row)
		elif (row.find("0;0;0;0") != -1 ) and (row.find("1;0;0;0;1") == -1 ) and (row.find("1;0;0;1") == -1 ):
			count0 = row.count("0;0;0;0")
			if count0 == 1:
				row = row + "I"
				print(row)
			else:
				row = row + "J"
				print(row)
		elif (row.find("0;0;0") != -1 ) and (row.find("1;0;0;1") == -1 ):
			count0 = row.count("0;0;0")
			if count0 == 1:
				row = row + "G"
				print(row)
			else:
				row = row + "H"
				print(row)
		elif (row.find("0;0") != -1 ):
			count0 = row.count("0;0")
			if count0 == 1:
				row = row + "D"
				print(row)
			elif count0 <= 3:
				row = row + "E"
				print(row)
			else:
				row = row + "F"
				print(row)
		elif (row.find("1;0;1") != -1 ) and (row.find("0;0") == -1 ):
			count0 = row.count("0")
			if count0 <= 7:
				row = row + "B"
				print(row)
			else:
				row = row + "C"
				print(row)
		else:
			row = row + "X"
			print(row)
		


