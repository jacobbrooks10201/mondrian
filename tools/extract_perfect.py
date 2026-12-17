#!/usr/bin/env python3
"""Turn PERFECT lines of a k42_scan log into integer certificate files results/perfect_k{k}_{lens}_{starts}.txt"""
import sys, ast
from fractions import Fraction as Fr
from math import lcm
for line in open(sys.argv[1]):
    if not line.startswith('PERFECT'):
        continue
    head, rest = line.split('[', 1)
    parts = head.split()
    k = int(parts[1])
    lens_end = line.index(')')
    lens = line[line.index('(') + 1:lens_end].replace(' ', '')
    after = line[lens_end + 1:].split()
    starts = after[0]
    rects = ast.literal_eval('[' + rest)
    rects = [tuple(Fr(c) for c in r) for r in rects]
    N = 1
    for r in rects:
        for c in r:
            N = lcm(N, c.denominator)
    fn = 'results/perfect_k%d_%s_%s.txt' % (k, lens.replace(',', '-'), starts)
    with open(fn, 'w') as f:
        f.write('%d\n' % N)
        for r in rects:
            f.write('%d %d %d %d\n' % tuple(int(c * N) for c in r))
    print(fn, 'N =', N)
