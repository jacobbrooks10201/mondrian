#!/usr/bin/env python3
"""Extract a sub-floorplan (gadget) from an explicit rectangulation given a set of room indices whose union
is a 'rectangle with split left side' (an L-shape, right-aligned). Its bounding rectangle's sides are mapped to
0..3 (the two left sides both to 0). Return (rooms, segs) from generate(g) with the same deletion code, together
with the band-line position pos (index in the left list where the rooms above the band line begin)."""
import sys
from fractions import Fraction as Fr
sys.path.insert(0, '/home/jacob/math/mondrian/tools')
from floorplan import generate
from symcheck import delcode
from rects2fp import to_fp


def gadget(N, rects, idxs):
    sub = [rects[i] for i in idxs]
    x0 = min(r[0] for r in sub); x1 = max(r[2] for r in sub)
    y0 = min(r[1] for r in sub); y1 = max(r[3] for r in sub)
    # left side of each row: rooms whose left edge is not abutted by another gadget room
    lefts = [r for r in sub if not any(s[2] == r[0] and s[1] < r[3] and r[1] < s[3] for s in sub)]
    # stretch the left-side rooms to x0, making the gadget a rectangle combinatorially
    sub2 = [((x0 if r in lefts else r[0]), r[1], r[2], r[3]) for r in sub]
    rooms, _ = to_fp(None, [(r[0] - x0, r[1] - y0, r[2] - x0, r[3] - y0) for r in sub2]) if False else (None, None)
    # to_fp needs N for the boundary ids: use a translated square-like frame with distinct W,H
    W, H = x1 - x0, y1 - y0
    tr = [(r[0] - x0, r[1] - y0, r[2] - x0, r[3] - y0) for r in sub2]
    rooms = fp_rect(W, H, tr)
    code = delcode(rooms)
    band_y = None
    lefts_sorted = sorted(lefts, key=lambda r: r[1])
    # band line: the boundary between left rooms whose left x differ
    g = len(sub)
    for G in generate(g):
        if delcode(G[0]) == code:
            return G, lefts_sorted, code
    raise ValueError('not found')


def fp_rect(W, H, rects):
    """Like rects2fp.to_fp but for a W x H rectangle (boundary ids 0..3)."""
    def comps(edges):
        out = {}
        by = {}
        for e in edges:
            by.setdefault(e[0], []).append(e)
        for c, es in by.items():
            es.sort(key=lambda e: e[1])
            cid = -1; hi = None
            for e in es:
                if hi is None or e[1] > hi:
                    cid += 1; hi = e[2]
                else:
                    hi = max(hi, e[2])
                out[(e[3], e[4])] = (c, cid)
        return out
    V = [(r[0], r[1], r[3], i, 0) for i, r in enumerate(rects)] + [(r[2], r[1], r[3], i, 1) for i, r in enumerate(rects)]
    Hh = [(r[1], r[0], r[2], i, 2) for i, r in enumerate(rects)] + [(r[3], r[0], r[2], i, 3) for i, r in enumerate(rects)]
    cv, ch = comps(V), comps(Hh)
    ids = {('V', 0, 0): 0, ('V', W, 0): 1, ('H', 0, 0): 2, ('H', H, 0): 3}
    rooms = []
    for i in range(len(rects)):
        rm = []
        for side in range(4):
            o = 'V' if side < 2 else 'H'
            c, cid = (cv if side < 2 else ch)[(i, side)]
            key = (o, c, cid)
            if key not in ids:
                ids[key] = len(ids)
            rm.append(ids[key])
        rooms.append(rm)
    return rooms


if __name__ == '__main__':
    L = [l.split() for l in open('/home/jacob/math/mondrian/data/kim42.txt') if l.strip()]
    N = int(L[0][0]); rects = [tuple(Fr(int(v), N) for v in l) for l in L[1:]]
    for name, idxs in (('G1', [23, 27, 9, 21, 3, 18, 25]), ('G2', [24, 28, 13, 6, 20, 26])):
        G, lefts, code = gadget(N, rects, idxs)
        rooms, segs = G
        print(name, 'code', code, 'rooms', rooms, 'left list (bottom->top)', segs[0]['b'])
        print('   left-side rooms (by y):', [(float(r[0]), float(r[1]), float(r[3])) for r in lefts])
