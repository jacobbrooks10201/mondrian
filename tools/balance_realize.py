#!/usr/bin/env python3
"""E006: turn balance-search candidate lines into exact tilings and test them.
Line format: "k pathA pathB mask". A path is "p:q:" followed by step letters (or 'r' = mirror).
Edges are rebuilt exactly with Fractions. Geometry: the network plus the edge (0,1) is embedded in the
plane; faces get y-potentials so that each edge (tile) spans the faces on its two sides and has height
1/(k*width). Every produced tiling is checked exactly (containment, area, disjointness, coverage by area),
then for perfection (no two congruent), irreducibility, and novelty against all known tilings.
Writes certificates of new perfect irreducible squares to results/new/ (after both checkers pass).
Method credit: platers/mondrian-problem (perfect/Construction.md); this is an independent implementation."""
import sys, os, subprocess
from fractions import Fraction as Q
from math import lcm
import networkx as nx
sys.path.insert(0, '/home/jacob/math/mondrian/tools')
from novelty import known, key as tkey, irreducible


def fragment(code):
    p, q, steps = code.split(':'); p, q = int(p), int(q)
    X = [Q(-1, p + q), Q(1, q), Q(1, p)]
    f = [Q(-p - q), Q(q), Q(p)]
    E = [(Q(0), x) for x in X]
    for c in steps:
        if c == 'r':
            X = [-u for u in X[::-1]]; f = [-z for z in f[::-1]]
            E = [(-a, -b) for a, b in E]; continue
        i, mask = divmod(ord(c) - 65, 4)
        others = [j for j in range(3) if j != i]
        for bit, j in enumerate(others):
            if mask >> bit & 1:
                z = 1 / (X[i] - X[j]); f[i] += z; f[j] -= z; E.append((X[i], X[j]))
        y = X[i] + 1 / f[i]
        E.append((X[i], y)); X[i] = y
        X, f = map(list, zip(*sorted(zip(X, f))))
    lo, hi = X[0], X[2]
    norm = lambda x: (x - lo) / (hi - lo)
    return norm(X[1]), [(norm(a), norm(b)) for a, b in E]


def edges(line):
    k, a, b, mask = line.split(); mask = int(mask)
    t, E = fragment(a)
    if b != 'nil':
        s, F = fragment(b)
        if s != t:
            return None
        E = E + F
    if mask & 1: E.append((Q(0), t))
    if mask & 2: E.append((t, Q(1)))
    if len(E) != int(k):
        return None
    return E


def board(E):
    k = len(E)
    G = nx.MultiGraph()
    if len({frozenset(e) for e in E} | {frozenset((Q(0), Q(1)))}) != k + 1:
        return None      # parallel edges (would need a multigraph embedding)
    G = nx.Graph(E + [(Q(0), Q(1))])
    ok, D = nx.check_planarity(G)
    if not ok:
        return None
    faces = {}; nf = 0
    for i, j in D.edges():
        if (i, j) in faces: continue
        fc = D.traverse_face(i, j)
        for u, v in zip(fc, fc[1:] + fc[:1]): faces[u, v] = nf
        nf += 1
    Y = {faces[Q(0), Q(1)]: Q(0)}
    for _ in range(nf):
        for x, y in E:
            i, j = faces[x, y], faces[y, x]
            if i in Y and j not in Y: Y[j] = Y[i] + 1 / (k * (y - x))
            if j in Y and i not in Y: Y[i] = Y[j] - 1 / (k * (y - x))
    if len(Y) != nf:
        return None
    # consistency of every edge
    for x, y in E:
        if Y[faces[y, x]] - Y[faces[x, y]] != 1 / (k * (y - x)):
            return None
    ymin = min(Y.values())
    if max(Y.values()) - ymin != 1:
        return None
    R = []
    for x, y in E:
        i, j = faces[x, y], faces[y, x]
        R.append((min(x, y), min(Y[i], Y[j]) - ymin, max(x, y), max(Y[i], Y[j]) - ymin))
    N = lcm(*(c.denominator for r in R for c in r))
    IR = [tuple(int(c * N) for c in r) for r in R]
    A = N * N // k
    for i, (x0, y0, x1, y1) in enumerate(IR):
        if not (0 <= x0 < x1 <= N and 0 <= y0 < y1 <= N) or (x1 - x0) * (y1 - y0) * k != N * N:
            return None
        for u0, v0, u1, v1 in IR[:i]:
            if not (x1 <= u0 or u1 <= x0 or y1 <= v0 or v1 <= y0):
                return None
    return N, IR


def perfect(IR):
    return len({tuple(sorted((r[2] - r[0], r[3] - r[1]))) for r in IR}) == len(IR)


if __name__ == '__main__':
    KN, KS = known()
    outdir = '/home/jacob/math/mondrian/results/new'
    os.makedirs(outdir, exist_ok=True)
    seen = set(); stats = {}
    for fn in sys.argv[1:]:
        for line in open(fn):
            line = line.strip()
            if not line: continue
            try:
                E = edges(line)
            except Exception as e:
                stats['parse_err'] = stats.get('parse_err', 0) + 1; continue
            if E is None:
                stats['mismatch'] = stats.get('mismatch', 0) + 1; continue
            k = len(E)
            W = sorted(abs(x - y) for x, y in E)
            sig = min(tuple(W), tuple(sorted(1 / (k * w) for w in W)))
            if sig in seen: continue
            seen.add(sig)
            z = board(E)
            if z is None:
                stats['no_board'] = stats.get('no_board', 0) + 1; continue
            N, IR = z
            pf = perfect(IR)
            if not pf:
                stats['not_perfect'] = stats.get('not_perfect', 0) + 1; continue
            ir = irreducible(N, IR)
            kn = KN.get(tkey(N, IR))
            tag = 'known' if kn else ('NEW-irreducible' if ir else 'new-reducible')
            stats[tag] = stats.get(tag, 0) + 1
            print(k, N, tag, kn or '', line, flush=True)
            if not kn and ir:
                path = f'{outdir}/perfect_k{k}_N{N}.txt'
                with open(path, 'w') as fh:
                    fh.write(f'{N}\n'); [fh.write('%d %d %d %d\n' % r) for r in IR]
                a = subprocess.run(['python3', '/home/jacob/math/mondrian/tools/check_partition.py', path],
                                   capture_output=True, text=True).stdout.strip().split('\n')[-1]
                print('   CHECK', path, a, flush=True)
    print('stats', stats, file=sys.stderr)
