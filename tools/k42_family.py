#!/usr/bin/env python3
"""E003: staircase-length variants of the k=42 construction.

The 42 floorplan = core (G1: 23,27,9,21,3,18,25; G2: 24,28,13,6,20,26; col 0; strip 41) + 4 staircases:
  S1 (bottom band, strips at the bottom) inside->out c16 s32 c11 s36 c5 s40 c2   terminals: left 0,  bottom 2
  S2 (middle-lower, strips at the top)   inside->out s29 c15 s31 c8 s35 c4 s38 c1 terminals: left X0, top Y2
  S3 (middle-upper, strips at the bottom) inside->out c22 s30 c17 s33 c12 s37 c7  terminals: left X0, bottom Y3
  S4 (top band, strips at the top)       inside->out c19 s34 c14 s39 c10          terminals: left 0,  top 3
A variant replaces each staircase by an alternating sequence of any length (start type given). k = 15 + sum.

Solving (integer-band heuristic from E001): fix y1 = m/k. Propagate with one symbolic parameter (univariate rational
functions) until the first residual room appears. Take its numerator's rational roots t, then propagate EXACTLY with
Fractions at (y1, t) and check every room (positive sides, area 1/k). Any hit is an exact solution; verify it
independently with check_partition.
"""
import sys, itertools, time
from fractions import Fraction as Fr
sys.path.insert(0, '/home/jacob/math/mondrian/tools')
import flint
from rects2fp import to_fp
from symcheck import delcode

L = [l.split() for l in open('/home/jacob/math/mondrian/data/kim42.txt') if l.strip()]
N0 = int(L[0][0]); RECTS = [tuple(map(int, l)) for l in L[1:]]
ROOMS42, NSEG42 = to_fp(N0, RECTS)
STAIRS = {
    'S1': [16, 32, 11, 36, 5, 40, 2],
    'S2': [29, 15, 31, 8, 35, 4, 38, 1],
    'S3': [22, 30, 17, 33, 12, 37, 7],
    'S4': [19, 34, 14, 39, 10],
}
CORE = [i for i in range(42) if not any(i in v for v in STAIRS.values())]


def stair_spec():
    """Read the attachment segments of each staircase from the 42 floorplan."""
    R = ROOMS42
    spec = {}
    # S1: first room c16: R=XGb1, B=Bc0, T=Y1. Terminals left 0, bottom 2.
    c16 = R[16]; spec['S1'] = dict(dir='bot', Lc0=c16[1], Ec0=c16[2], Y=c16[3], termL=0, termE=2)
    # S2: first room s29 (strip, top): L=XGt1, R=1, B=Tc0(G1 top), T=new
    s29 = R[29]; c15 = R[15]
    spec['S2'] = dict(dir='top', Lc0=s29[0], Ec0=s29[2], Y=c15[2], termL=R[1][0], termE=R[41][2])
    c22 = R[22]
    spec['S3'] = dict(dir='bot', Lc0=c22[1], Ec0=c22[2], Y=c22[3], termL=R[7][0], termE=R[41][3])
    c19 = R[19]
    spec['S4'] = dict(dir='top', Lc0=c19[1], Ec0=c19[3], Y=c19[2], termL=0, termE=3)
    return spec


SPEC = stair_spec()


def alt(start, n):
    return [('c' if (i % 2 == 0) == (start == 'c') else 's') for i in range(n)]


def build(seqs):
    """seqs: dict name -> list of 'c'/'s' (inside->out). Returns rooms list."""
    rooms = [list(ROOMS42[i]) for i in CORE]
    nid = [NSEG42]
    subst = {}

    def new():
        nid[0] += 1
        return nid[0] - 1
    extra = []
    for name, seq in seqs.items():
        sp = SPEC[name]
        Lc, Ec = sp['Lc0'], sp['Ec0']
        if 'c' not in seq:
            subst[Lc] = sp['termL']; Lc = sp['termL']
        if 's' not in seq:
            subst[Ec] = sp['termE']; Ec = sp['termE']
        lastc = max([i for i, m in enumerate(seq) if m == 'c'], default=-1)
        lasts = max([i for i, m in enumerate(seq) if m == 's'], default=-1)
        for i, m in enumerate(seq):
            if m == 'c':
                nl = sp['termL'] if i == lastc else new()
                if sp['dir'] == 'bot':
                    extra.append([nl, Lc, Ec, sp['Y']])
                else:
                    extra.append([nl, Lc, sp['Y'], Ec])
                Lc = nl
            else:
                ne = sp['termE'] if i == lasts else new()
                if sp['dir'] == 'bot':
                    extra.append([Lc, 1, ne, Ec])
                else:
                    extra.append([Lc, 1, Ec, ne])
                Ec = ne
    rooms = [[subst.get(s, s) for s in r] for r in rooms] + extra
    # compact segment ids
    ids = {0: 0, 1: 1, 2: 2, 3: 3}
    for r in rooms:
        for s in r:
            if s not in ids:
                ids[s] = len(ids)
    return [[ids[s] for s in r] for r in rooms], ids[SPEC['S1']['Y']]


class U:
    """univariate rational function over Q via fmpq_poly num/den"""
    __slots__ = ('n', 'd')

    def __init__(self, n, d):
        g = n.gcd(d)
        if g.degree() > 0:
            n = n // g; d = d // g
        self.n, self.d = n, d

    def __add__(s, o): return U(s.n * o.d + o.n * s.d, s.d * o.d)
    def __sub__(s, o): return U(s.n * o.d - o.n * s.d, s.d * o.d)
    def __mul__(s, o): return U(s.n * o.n, s.d * o.d)
    def __truediv__(s, o): return U(s.n * o.d, s.d * o.n)


def try_variant(rooms, Yseg, k, ms):
    """For each y1=m/k: shooting with seed Y fixed and at most one free parameter t. Returns exact hits."""
    nseg = max(max(r) for r in rooms) + 1
    hits = []
    # plan: propagate combinatorially with known={0..3, Yseg}; when stuck, choose a seed greedily
    from solve_fp import plan_seeds
    # emulate plan with Y forced known: add a fake room? simpler: run our own greedy
    def propagate(known, used, steps):
        ch = True
        while ch:
            ch = False
            for ri, r in enumerate(rooms):
                if ri in used:
                    continue
                unk = [j for j in range(4) if r[j] not in known]
                if len(unk) == 1:
                    known.add(r[unk[0]]); used.add(ri); steps.append((ri, r[unk[0]], unk[0])); ch = True
                elif len(unk) == 0:
                    used.add(ri); steps.append((ri, None, None)); ch = True   # residual (first)
    known = {0, 1, 2, 3, Yseg}; used = set(); steps = []
    propagate(known, used, steps)
    seeds = []
    while len(known) < nseg:
        best = None
        for c in range(4, nseg):
            if c in known:
                continue
            kk = set(known) | {c}; uu = set(used); st = []
            propagate(kk, uu, st)
            if best is None or len(kk) > best[0]:
                best = (len(kk), c)
        c = best[1]; seeds.append(c); known.add(c); steps.append((None, c, None))
        propagate(known, used, steps)
    if len(seeds) > 1:
        return None, len(seeds)
    a = Fr(1, k)
    for m in ms:
        y1 = Fr(m, k)
        one = flint.fmpq_poly([1]); T = flint.fmpq_poly([0, 1])
        def C(c): c = Fr(c); return U(flint.fmpq_poly([flint.fmpq(c.numerator, c.denominator)]), one)
        val = {0: C(0), 1: C(1), 2: C(0), 3: C(1), Yseg: C(y1)}
        A = C(a)
        first_res = None
        ok = True
        for ri, s, j in steps:
            if ri is None:
                val[s] = U(T, one); continue
            Lr, Rr, Br, Tr = rooms[ri]
            if s is None:
                if seeds and first_res is None:
                    first_res = ((val[Rr] - val[Lr]) * (val[Tr] - val[Br]) - A).n
                    break
                continue
            if j in (0, 1):
                h = val[Tr] - val[Br]
                if h.n == 0: ok = False; break
                w = A / h; val[s] = (val[Lr] + w) if j == 1 else (val[Rr] - w)
            else:
                w = val[Rr] - val[Lr]
                if w.n == 0: ok = False; break
                hh = A / w; val[s] = (val[Br] + hh) if j == 3 else (val[Tr] - hh)
        if not ok:
            continue
        if seeds:
            if first_res is None or first_res == 0:
                continue
            P = first_res.numer()
            roots = [Fr(-int(f[0]), int(f[1])) for f, _ in P.factor()[1] if f.degree() == 1]
        else:
            roots = [None]
        for t in roots:
            co = exact_propagate(rooms, steps, Yseg, y1, t, a)
            if co is not None:
                hits.append((y1, t, co))
    return hits, len(seeds)


def exact_propagate(rooms, steps, Yseg, y1, t, a):
    v = {0: Fr(0), 1: Fr(1), 2: Fr(0), 3: Fr(1), Yseg: y1}
    for ri, s, j in steps:
        if ri is None:
            v[s] = t; continue
        if s is None:
            continue
        Lr, Rr, Br, Tr = rooms[ri]
        if j in (0, 1):
            h = v[Tr] - v[Br]
            if h <= 0: return None
            v[s] = v[Lr] + a / h if j == 1 else v[Rr] - a / h
        else:
            w = v[Rr] - v[Lr]
            if w <= 0: return None
            v[s] = v[Br] + a / w if j == 3 else v[Tr] - a / w
    for Lr, Rr, Br, Tr in rooms:
        w, h = v[Rr] - v[Lr], v[Tr] - v[Br]
        if w <= 0 or h <= 0 or w * h != a:
            return None
    return v


def to_rects(rooms, v):
    return [(v[r[0]], v[r[2]], v[r[1]], v[r[3]]) for r in rooms]


if __name__ == '__main__':
    # validation: rebuild the 42 itself
    base = {'S1': alt('c', 7), 'S2': alt('s', 8), 'S3': alt('c', 7), 'S4': alt('c', 5)}
    rooms, Y = build(base)
    print('rebuild of 42 matches original (deletion code):', delcode(rooms) == delcode(ROOMS42))
    t0 = time.time()
    hits, p = try_variant(rooms, Y, 42, [11])
    print('42 with y1=11/42: seeds after fixing y1 =', p, 'hits', len(hits) if hits is not None else None, 'time %.1fs' % (time.time() - t0))
