#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import division
import math
import time
import random

random.seed
print("Series;W1a;W1b;W1c;W2a;W2b;W2c;W3a;W3b;W3c;W4a;W4b;W4c;W5a;W5b;W5c;W6a;W6b;W6c;W7a;W7b;W7c;W8a;W8b;W8c;W9a;W9b;W9c;W10a;W10b;W10c;W11a;W11b;W11c;W12a;W12b;W12c;Class")
for line in range(10000):
    print('S{0};'.format(line+1), end = '')
    for day in range(36):
        waterval = random.randint(0,1)
        print('{0};'.format(waterval), end = '')
    print()
