#!/usr/bin/env python3
"""Independent exact-integer checker for a perfect Mondrian partition.

Input file format: first line N, then one rectangle per line: x0 y0 x1 y1 (integers).
Checks (all exact integer arithmetic, Python bigints):
  1. nondegenerate, inside [0,N]^2
  2. all areas equal
  3. pairwise interior-disjoint (separated along an axis)
  4. full coverage: sum of areas == N^2 (with 1 and 3 this implies coverage), and an
     independent grid-cell coverage check on the compressed coordinate grid
  5. pairwise non-congruent: sorted side pairs distinct
Exit code 0 iff all pass.
"""
import sys
from math import gcd
from functools import reduce


def load(path):
    with open(path) as f:
        toks = [l.split() for l in f if l.strip() and not l.startswith('#')]
    N = int(toks[0][0])
    rects = [tuple(int(v) for v in t) for t in toks[1:]]
    return N, rects


def check(N, rects, verbose=True):
    ok = True
    k = len(rects)
    def fail(msg):
        nonlocal ok
        ok = False
        print("FAIL:", msg)
    for i, (x0, y0, x1, y1) in enumerate(rects):
        if not (0 <= x0 < x1 <= N and 0 <= y0 < y1 <= N):
            fail(f"rect {i} degenerate/outside: {rects[i]}")
    areas = {(x1 - x0) * (y1 - y0) for x0, y0, x1, y1 in rects}
    if len(areas) != 1:
        fail(f"areas not equal: {sorted(areas)[:5]}...")
    A = next(iter(areas))
    for i in range(k):
        a = rects[i]
        for j in range(i + 1, k):
            b = rects[j]
            if not (a[2] <= b[0] or b[2] <= a[0] or a[3] <= b[1] or b[3] <= a[1]):
                fail(f"overlap {i} {j}")
    if sum((x1 - x0) * (y1 - y0) for x0, y0, x1, y1 in rects) != N * N:
        fail("total area != N^2")
    # independent grid coverage
    xs = sorted({v for r in rects for v in (r[0], r[2])} | {0, N})
    ys = sorted({v for r in rects for v in (r[1], r[3])} | {0, N})
    for xi in range(len(xs) - 1):
        for yi in range(len(ys) - 1):
            cx0, cx1, cy0, cy1 = xs[xi], xs[xi + 1], ys[yi], ys[yi + 1]
            cnt = sum(1 for r in rects if r[0] <= cx0 and cx1 <= r[2] and r[1] <= cy0 and cy1 <= r[3])
            if cnt != 1:
                fail(f"grid cell {(cx0, cy0, cx1, cy1)} covered {cnt} times")
    shapes = [tuple(sorted((x1 - x0, y1 - y0))) for x0, y0, x1, y1 in rects]
    if len(set(shapes)) != k:
        fail("congruent pair present")
    if verbose:
        print(f"N={N} k={k} area={A} grid={len(xs)-1}x{len(ys)-1}")
        print("ALL CHECKS PASS" if ok else "CHECKS FAILED")
    return ok


if __name__ == "__main__":
    N, rects = load(sys.argv[1])
    sys.exit(0 if check(N, rects) else 1)
