#!/usr/bin/env python3
"""Convert an explicit rectangulation (N, rects) to a floorplan (rooms as maximal-segment ids).
Maximal segments: at each x, connected unions (closed intervals) of the vertical room edges; same for y.
Segment ids 0..3 are the left, right, bottom and top sides. Reports cross (4-way) junctions."""
import sys
from fractions import Fraction as Fr

def to_fp(N, rects):
    segs = {}  # (orient, coord, comp) -> id
    def comps(edges):
        # edges: list of (coord, lo, hi, room, side)
        out = {}
        by = {}
        for e in edges: by.setdefault(e[0], []).append(e)
        for c, es in by.items():
            es.sort(key=lambda e: e[1])
            cur = None; cid = -1; hi = None
            for e in es:
                if hi is None or e[1] > hi:
                    cid += 1; hi = e[2]
                else:
                    hi = max(hi, e[2])
                out[(e[3], e[4])] = (c, cid)
        return out
    V = [(r[0], r[1], r[3], i, 0) for i, r in enumerate(rects)] + [(r[2], r[1], r[3], i, 1) for i, r in enumerate(rects)]
    H = [(r[1], r[0], r[2], i, 2) for i, r in enumerate(rects)] + [(r[3], r[0], r[2], i, 3) for i, r in enumerate(rects)]
    cv, ch = comps(V), comps(H)
    ids = {('V', 0, 0): 0, ('V', N, 0): 1, ('H', 0, 0): 2, ('H', N, 0): 3}
    rooms = []
    for i in range(len(rects)):
        rm = []
        for side in range(4):
            o = 'V' if side < 2 else 'H'
            c, cid = (cv if side < 2 else ch)[(i, side)]
            key = (o, c, cid)
            if key not in ids: ids[key] = len(ids)
            rm.append(ids[key])
        rooms.append(rm)
    return rooms, len(ids)

if __name__ == '__main__':
    L = [l.split() for l in open(sys.argv[1]) if l.strip()]
    N = int(L[0][0]); rects = [tuple(map(int, l)) for l in L[1:]]
    rooms, ns = to_fp(N, rects)
    print(len(rooms), 'rooms', ns, 'segments (generic needs k+3 =', len(rooms) + 3, ')')
    print(' '.join('%d %d %d %d' % tuple(r) for r in rooms))
