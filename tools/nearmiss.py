#!/usr/bin/env python3
"""Analyse dumped rational equal-area solutions (idx|floorplan|rects) for near misses.
For each solution: number of congruent pairs, whether any two rooms form a rectangle
(hidden guillotine leaf), and the number of cross (4-way) junctions."""
import sys, collections
from fractions import Fraction as Fr

def parse(line):
    idx, fp, rs = line.rstrip('\n').split('|')
    rects = [tuple(Fr(v) for v in r.split(',')) for r in rs.split()]
    return int(idx), fp, rects

def analyse(rects):
    k = len(rects)
    shapes = [tuple(sorted((r[2] - r[0], r[3] - r[1]))) for r in rects]
    cong = [(i, j) for i in range(k) for j in range(i + 1, k) if shapes[i] == shapes[j]]
    leaf = 0
    for i, j in cong:
        a, b = rects[i], rects[j]
        if (a[1] == b[1] and a[3] == b[3] and (a[2] == b[0] or b[2] == a[0])) or \
           (a[0] == b[0] and a[2] == b[2] and (a[3] == b[1] or b[3] == a[1])):
            leaf += 1
    # cross junctions: interior points that are a corner of 4 rooms
    corners = collections.Counter()
    for r in rects:
        for p in ((r[0], r[1]), (r[0], r[3]), (r[2], r[1]), (r[2], r[3])):
            corners[p] += 1
    cross = sum(1 for p, c in corners.items() if c == 4)
    return len(cong), leaf, cross

if __name__ == '__main__':
    stats = collections.Counter()
    best = []
    for line in open(sys.argv[1]):
        idx, fp, rects = parse(line)
        nc, leaf, cross = analyse(rects)
        stats[(nc, leaf, cross)] += 1
        if leaf == 0:
            best.append((nc, idx, fp, rects))
    print('(congruent pairs, of which 2-room-rectangle leaves, cross junctions): count')
    for key in sorted(stats):
        print(' ', key, stats[key])
    best.sort(key=lambda x: x[0])
    print('solutions with no 2-room rectangle leaf:', len(best))
    for nc, idx, fp, rects in best[:5]:
        print('  congruent pairs', nc, 'fp', idx)
