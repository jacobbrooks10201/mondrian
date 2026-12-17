#!/usr/bin/env python3
"""Mosaic floorplan (weak-equivalence rectangulation) generator.

A floorplan is stored as
  rooms: list of [L, R, B, T] maximal-segment ids
  segs : list of dicts {'o': 'V'|'H', 'a': [...], 'b': [...]}
         V segment: a = rooms on its left (bottom->top), b = rooms on its right (bottom->top)
         H segment: a = rooms below it (left->right), b = rooms above it (left->right)
Segment ids 0,1,2,3 = left, right, bottom, top sides of the square.

Generation: every floorplan with k>=2 rooms has a unique top-left room R, and deleting R (by sliding
its right side left, or its bottom side up, according to the T-junction at R's bottom-right corner) gives
a unique parent. The inverse insertions are
  V_i: push the top i rooms on the left boundary to the right and put R in front of them
  H_i: push the leftmost i rooms on the top boundary down and put R above them
so the generation tree has no duplicates. Counts are checked against the Baxter numbers.
"""
import sys

BAXTER = [1, 1, 2, 6, 22, 92, 422, 2074, 10754, 58202, 326240, 1882960, 11140560, 67329992]


def initial():
    rooms = [[0, 1, 2, 3]]
    segs = [{'o': 'V', 'a': [], 'b': [0]}, {'o': 'V', 'a': [0], 'b': []},
            {'o': 'H', 'a': [], 'b': [0]}, {'o': 'H', 'a': [0], 'b': []}]
    return rooms, segs


def copy(fp):
    rooms, segs = fp
    return [r[:] for r in rooms], [{'o': s['o'], 'a': s['a'][:], 'b': s['b'][:]} for s in segs]


def children(fp):
    rooms, segs = fp
    left = segs[0]['b']   # bottom->top
    m = len(left)
    for i in range(1, m + 1):
        rr, ss = copy(fp)
        R = len(rr)
        s = len(ss)
        pushed = left[m - i:]          # bottom->top: l_i .. l_1
        li = pushed[0]
        h = rr[li][2] if i < m else 2
        ss.append({'o': 'V', 'a': [R], 'b': pushed[:]})
        for q in pushed:
            rr[q][0] = s
        rr.append([0, s, h, 3])
        ss[0]['b'] = left[:m - i] + [R]
        ss[h]['b'] = [R] + ss[h]['b']
        ss[3]['a'] = [R] + ss[3]['a']
        yield rr, ss
    top = segs[3]['a']    # left->right
    m = len(top)
    for i in range(1, m + 1):
        rr, ss = copy(fp)
        R = len(rr)
        s = len(ss)
        pushed = top[:i]
        ti = pushed[-1]
        v = rr[ti][1] if i < m else 1
        ss.append({'o': 'H', 'a': pushed[:], 'b': [R]})
        for q in pushed:
            rr[q][3] = s
        rr.append([0, v, s, 3])
        ss[3]['a'] = [R] + top[i:]
        ss[v]['a'] = ss[v]['a'] + [R]
        ss[0]['b'] = ss[0]['b'] + [R]
        yield rr, ss


def forced_congruent(rooms):
    """F2: two rooms with the same (L,R) or the same (B,T) pair."""
    seenx, seeny = set(), set()
    for L, R, B, T in rooms:
        if (L, R) in seenx or (B, T) in seeny:
            return True
        seenx.add((L, R))
        seeny.add((B, T))
    return False


def generate(k, prune=False):
    """Yield all floorplans with k rooms. If prune, skip floorplans failing F2 at size k only
    (F2 is not hereditary under top-left deletion, so pruning applies only at the leaves)."""
    stack = [(initial(), 1)]
    while stack:
        fp, n = stack.pop()
        if n == k:
            if not prune or not forced_congruent(fp[0]):
                yield fp
            continue
        for c in children(fp):
            stack.append((c, n + 1))


if __name__ == "__main__":
    K = int(sys.argv[1])
    for k in range(1, K + 1):
        tot = 0
        good = 0
        for fp in generate(k):
            tot += 1
            if not forced_congruent(fp[0]):
                good += 1
        print(k, tot, BAXTER[k], "OK" if tot == BAXTER[k] else "MISMATCH", "F2-survivors:", good)
