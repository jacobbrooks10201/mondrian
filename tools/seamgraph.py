#!/usr/bin/env python3
"""Tiling -> reciprocal network (plantri -a style line). Vertices: connected horizontal seams (segments at equal
height that overlap or touch, so a seam runs straight through a 4-way junction); an edge per tile from its bottom
seam to its top seam; plus the distinguished edge bottom-top. With 'v' as 2nd arg, uses vertical seams (the dual).
Prints: '<V> <adjacency>' and, on stderr, s, t and the potentials (seam heights / N)."""
import sys
from fractions import Fraction as Fr
def seams(N, R, vertical=False):
    if vertical: R = [(y0, x0, y1, x1) for x0, y0, x1, y1 in R]
    segs = {}
    for i, (x0, y0, x1, y1) in enumerate(R):
        segs.setdefault(y0, []).append((x0, x1, i, 'b'))
        segs.setdefault(y1, []).append((x0, x1, i, 't'))
    vid = {}; pot = []; bottom = {}; top = {}
    for y in sorted(segs):
        iv = sorted(segs[y])
        groups = []
        for a, b, i, kind in iv:
            if groups and a <= groups[-1][1]:
                groups[-1][1] = max(groups[-1][1], b); groups[-1][2].append((i, kind))
            else:
                groups.append([a, b, [(i, kind)]])
        for a, b, mem in groups:
            v = len(pot); pot.append(Fr(y, N))
            for i, kind in mem:
                (bottom if kind == 'b' else top)[i] = v
    E = [(bottom[i], top[i]) for i in range(len(R))]
    s = [v for v in range(len(pot)) if pot[v] == 0]; t = [v for v in range(len(pot)) if pot[v] == 1]
    assert len(s) == 1 and len(t) == 1
    return len(pot), E, s[0], t[0], pot
if __name__ == '__main__':
    L = [l.split() for l in open(sys.argv[1]) if l.strip()]
    N = int(L[0][0]); R = [tuple(map(int, l)) for l in L[1:]]
    V, E, s, t, pot = seams(N, R, len(sys.argv) > 2 and sys.argv[2] == 'v')
    adj = [[] for _ in range(V)]
    for a, b in E + [(s, t)]:
        adj[a].append(b); adj[b].append(a)
    assert len(set(map(frozenset, E + [(s, t)]))) == len(E) + 1, 'parallel edges'
    print(V, ','.join(''.join(chr(97 + j) for j in a) for a in adj))
    print('s', s, 't', t, 'V', V, 'E', len(E), file=sys.stderr)
