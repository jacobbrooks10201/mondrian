#!/usr/bin/env python3
"""Exact equal-area solver for a mosaic floorplan (square side 1, every area 1/k).

Shooting: the boundary segments are known. Repeatedly, a room with 3 known sides fixes its 4th side
(division by a room side length, which is positive in any valid solution). When propagation stalls,
an unknown segment becomes a free parameter. Each remaining room gives a residual equation.

The solution set is then exactly {params : all residual numerators vanish, all used denominators != 0}.
p=1: rational roots of the gcd of the residual numerators (flint factorisation over Z).
p>=2: a lex Groebner basis via sympy (exact), or a resultant chain; see solve_multi.
"""
import sys
from fractions import Fraction as Fr
import flint

sys.setrecursionlimit(10000)


class RF:
    """Rational function num/den with fmpz_mpoly num, den (den is kept primitive and nonzero)."""
    __slots__ = ('n', 'd')

    def __init__(self, n, d):
        g = n.gcd(d)
        if g != 1 and not g.is_zero():
            n = n // g  # exact
            d = d // g
        self.n, self.d = n, d

    def __add__(self, o):
        return RF(self.n * o.d + o.n * self.d, self.d * o.d)

    def __sub__(self, o):
        return RF(self.n * o.d - o.n * self.d, self.d * o.d)

    def __mul__(self, o):
        return RF(self.n * o.n, self.d * o.d)

    def __truediv__(self, o):
        return RF(self.n * o.d, self.d * o.n)


def plan_seeds(rooms, nseg):
    """Choose seeds greedily to minimise the number of parameters.
    Returns (seeds, steps) where steps = list of (room, segment_determined, which_side)."""
    best = None
    unknown0 = [s for s in range(4, nseg)]

    def propagate(known, steps, used):
        changed = True
        while changed:
            changed = False
            for ri, (L, R, B, T) in enumerate(rooms):
                if ri in used:
                    continue
                sides = (L, R, B, T)
                unk = [j for j in range(4) if sides[j] not in known]
                if len(unk) == 1:
                    j = unk[0]
                    known.add(sides[j])
                    used.add(ri)
                    steps.append((ri, sides[j], j))
                    changed = True

    def run(first):
        known = {0, 1, 2, 3}
        steps, used, seeds = [], set(), []
        cur = first
        while True:
            if cur is not None:
                known.add(cur)
                seeds.append(cur)
                steps.append((None, cur, None))
            propagate(known, steps, used)
            rem = [s for s in unknown0 if s not in known]
            if not rem:
                return seeds, steps
            # greedy: pick the seed that determines the most
            bestc, bestn = None, -1
            for c in rem:
                kk = set(known) | {c}
                st, us = [], set(used)
                propagate(kk, st, us)
                if len(kk) > bestn:
                    bestn, bestc = len(kk), c
            cur = bestc

    if not unknown0:
        return [], []
    # first try with no seed (propagation from the boundary alone)
    for first in [None] + unknown0:
        seeds, steps = run(first)
        if best is None or len(seeds) < len(best[0]):
            best = (seeds, steps)
    return best


class Degenerate(Exception):
    """A room side is identically zero as a function of the parameters: no valid solution."""


def build_system(rooms, segs, k):
    nseg = len(segs)
    seeds, steps = plan_seeds(rooms, nseg)
    p = len(seeds)
    names = tuple('t%d' % i for i in range(max(p, 1)))
    ctx = flint.fmpz_mpoly_ctx.get(names, 'lex')
    one = ctx.from_dict({(0,) * len(names): 1})
    zero = ctx.from_dict({})
    gens = ctx.gens()

    def const(c):
        c = Fr(c)
        return RF(one * c.numerator, one * c.denominator)
    val = {0: const(0), 1: const(1), 2: const(0), 3: const(1)}
    a = const(Fr(1, k))
    used = set()
    denoms = []
    for ri, s, j in steps:
        if ri is None:
            val[s] = RF(gens[seeds.index(s)], one)
            continue
        used.add(ri)
        L, R, B, T = rooms[ri]
        if j in (0, 1):
            hgt = val[T] - val[B]
            if hgt.n.is_zero():
                raise Degenerate()
            denoms.append(hgt.n)
            w = a / hgt
            val[s] = (val[L] + w) if j == 1 else (val[R] - w)
        else:
            wid = val[R] - val[L]
            if wid.n.is_zero():
                raise Degenerate()
            denoms.append(wid.n)
            hh = a / wid
            val[s] = (val[B] + hh) if j == 3 else (val[T] - hh)
    residuals = []
    for ri, (L, R, B, T) in enumerate(rooms):
        if ri in used:
            continue
        e = (val[R] - val[L]) * (val[T] - val[B]) - a
        residuals.append(e.n)
    return ctx, seeds, val, residuals, denoms


def eval_rf(rf, point):
    n = rf.n
    d = rf.d
    # evaluate an fmpz_mpoly at rational points exactly
    def ev(P):
        tot = Fr(0)
        for exps, c in P.to_dict().items():
            term = Fr(int(c))
            for e, x in zip(exps, point):
                if e:
                    term *= x ** int(e)
            tot += term
        return tot
    dv = ev(d)
    if dv == 0:
        return None
    return ev(n) / dv


def realize(rooms, segs, val, point, k):
    """Return (ok_positive, rects as fractions) or (False, reason)."""
    coord = {}
    for s, rf in val.items():
        v = eval_rf(rf, point)
        if v is None:
            return False, 'pole'
        coord[s] = v
    rects = []
    for L, R, B, T in rooms:
        x0, x1, y0, y1 = coord[L], coord[R], coord[B], coord[T]
        if not (x1 > x0 and y1 > y0):
            return False, 'nonpositive'
        if (x1 - x0) * (y1 - y0) != Fr(1, k):
            return False, 'area'
        rects.append((x0, y0, x1, y1))
    return True, rects


def noncongruent(rects):
    shapes = [tuple(sorted((r[2] - r[0], r[3] - r[1]))) for r in rects]
    return len(set(shapes)) == len(shapes)


def rational_roots_univ(P):
    """All rational roots of a univariate fmpz_mpoly in var 0 (other vars absent)."""
    d = P.to_dict()
    coeffs = {}
    for exps, c in d.items():
        coeffs[exps[0]] = int(c)
    deg = max(coeffs)
    poly = flint.fmpz_poly([coeffs.get(i, 0) for i in range(deg + 1)])
    roots = []
    for fac, _ in poly.factor()[1]:
        if fac.degree() == 1:
            c0, c1 = int(fac[0]), int(fac[1])
            roots.append(Fr(-c0, c1))
    return roots, poly


def solve(rooms, segs, k):
    """Returns dict with keys: p, status, sols (rational valid sols), note."""
    try:
        ctx, seeds, val, residuals, denoms = build_system(rooms, segs, k)
    except Degenerate:
        return {'p': -1, 'sols': [], 'status': 'degenerate'}
    p = len(seeds)
    out = {'p': p, 'sols': [], 'status': None}
    nz = [r for r in residuals if not r.is_zero()]
    if p == 0:
        if nz:
            out['status'] = 'inconsistent'
            return out
        ok, rects = realize(rooms, segs, val, (), k)
        if ok:
            out['sols'].append(rects)
        out['status'] = 'determined'
        return out
    if not nz:
        out['status'] = 'POSDIM'  # residuals identically zero: positive-dimensional family
        return out
    if p == 1:
        g = nz[0]
        for r in nz[1:]:
            g = g.gcd(r)
        if g.is_constant():
            out['status'] = 'nosol'
            return out
        roots, poly = rational_roots_univ(g)
        out['deg'] = poly.degree()
        for t0 in roots:
            ok, rects = realize(rooms, segs, val, (t0,), k)
            if ok:
                out['sols'].append(rects)
        out['status'] = 'univ'
        out['poly'] = poly
        return out
    if p >= 2 and GENERAL:
        cand, posdim = rational_points(nz, p, denoms)
        for pt in cand:
            ok, rects = realize(rooms, segs, val, pt, k)
            if ok:
                out['sols'].append(rects)
        out['status'] = ('POSDIM%d' % p) if posdim else ('multi%d' % p)
        out['posdim'] = posdim
        return out
    if p == 2:
        return solve2(rooms, segs, k, nz, val, denoms, out)
    out['status'] = 'MULTI'
    out['residuals'] = nz
    out['val'] = val
    out['ctx'] = ctx
    return out


def univ_from(P, var):
    """fmpz_mpoly involving only variable index `var` -> fmpz_poly."""
    d = {}
    for exps, c in P.to_dict().items():
        assert all(e == 0 for i, e in enumerate(exps) if i != var)
        d[int(exps[var])] = int(c)
    return flint.fmpz_poly([d.get(i, 0) for i in range(max(d) + 1)])


def subs0(P, a):
    """Substitute t0 = a (Fraction) into fmpz_mpoly in (t0,t1); return list of Fraction coeffs in t1."""
    d = {}
    for exps, c in P.to_dict().items():
        e0, e1 = int(exps[0]), int(exps[1])
        d[e1] = d.get(e1, Fr(0)) + int(c) * a ** e0
    deg = max(d) if d else 0
    return [d.get(i, Fr(0)) for i in range(deg + 1)]


def rat_roots_fr(coeffs):
    """Rational roots of a polynomial with Fraction coefficients (low->high). None if identically 0."""
    while coeffs and coeffs[-1] == 0:
        coeffs = coeffs[:-1]
    if not coeffs:
        return None
    from math import lcm
    L = 1
    for c in coeffs:
        L = lcm(L, c.denominator)
    P = flint.fmpz_poly([int(c * L) for c in coeffs])
    if P.degree() <= 0:
        return []
    return [Fr(-int(f[0]), int(f[1])) for f, _ in P.factor()[1] if f.degree() == 1]


def solve2(rooms, segs, k, nz, val, denoms, out):
    """Exact rational points of V(nz) in Q^2 (variables t0,t1).
    Factor every residual into irreducibles. V = union over choices of one irreducible factor per
    residual. A choice whose factors all coincide is a curve component (reported as POSDIM unless that
    factor divides a side-length numerator, so that every point on it is degenerate). Otherwise the
    factors are pairwise coprime and the set is finite: t0 is a root of gcd_j res_t1(g1, gj), and
    t1 is a common root after substitution."""
    import itertools
    facs = []
    for P in nz:
        _, fl = P.factor()
        fs = {}
        for f, _ in fl:
            if not f.is_constant():
                fs[str(f)] = f
        if not fs:
            out['status'] = 'nosol'
            return out
        facs.append(fs)
    combos = set()
    for choice in itertools.product(*[sorted(f) for f in facs]):
        combos.add(frozenset(choice))
    allf = {}
    for f in facs:
        allf.update(f)
    curves = []
    cand = set()
    for S in combos:
        gs = [allf[s] for s in sorted(S)]
        if len(gs) == 1:
            g = gs[0]
            degenerate = any((dn % g).is_zero() if False else (dn.gcd(g) == g or dn.gcd(g) == -g) for dn in denoms)
            if not degenerate:
                curves.append(g)
            continue
        U = None
        for g in gs[1:]:
            r = gs[0].resultant(g, 't1')
            U = r if U is None else U.gcd(r)
        if U.is_zero():
            out.setdefault('warn', []).append('zero resultant')
            continue
        if U.is_constant():
            continue
        for a in [Fr(-int(f[0]), int(f[1])) for f, _ in univ_from(U, 0).factor()[1] if f.degree() == 1]:
            G = None
            for g in gs:
                rr = rat_roots_fr(subs0(g, a))
                if rr is None:
                    continue
                G = set(rr) if G is None else G & set(rr)
            if G is None:
                raise RuntimeError('all factors vanish identically at t0=%s (impossible for coprime factors)' % a)
            for b in G:
                cand.add((a, b))
    for pt in cand:
        ok, rects = realize(rooms, segs, val, pt, k)
        if ok:
            out['sols'].append(rects)
    out['status'] = 'POSDIM2' if curves else 'biv'
    out['curves'] = curves
    return out


GENERAL = True


def involves(P, i):
    return P.degrees()[i] > 0


def subs_prefix(P, q):
    """Substitute t0..t_{n-2} = q (Fractions) into P; P may involve only t0..t_{n-1} where n-1=len(q).
    Return Fraction coefficient list in t_{len(q)}."""
    n1 = len(q)
    d = {}
    for exps, c in P.to_dict().items():
        term = Fr(int(c))
        for i in range(n1):
            e = int(exps[i])
            if e:
                term *= q[i] ** e
        e = int(exps[n1])
        d[e] = d.get(e, Fr(0)) + term
    deg = max(d) if d else 0
    return [d.get(i, Fr(0)) for i in range(deg + 1)]


def degenerate_at(q, denoms):
    """True if some side-length numerator vanishes identically after t0..t_{len(q)-1} := q.
    Then every point over q has a zero-length side, so no valid solution lies over q."""
    m = len(q)
    for d in denoms:
        acc = {}
        for exps, c in d.to_dict().items():
            term = Fr(int(c))
            for i in range(m):
                e = int(exps[i])
                if e:
                    term *= q[i] ** e
            key = tuple(int(e) for e in exps[m:])
            acc[key] = acc.get(key, Fr(0)) + term
        if all(v == 0 for v in acc.values()):
            return True
    return False


def irr_factors(P):
    """Non-constant factors of P (irreducible when possible). Works around a python-flint bug
    (OverflowError when sorting factors with huge coefficients): a univariate P is factored as an fmpz_poly;
    otherwise P itself is returned. This is sound because the elimination only needs factors whose product
    has the same zero set; irreducibility only helps precision."""
    try:
        return [f for f, _ in P.factor()[1] if not f.is_constant()]
    except OverflowError:
        degs = P.degrees()
        vs = [i for i, d in enumerate(degs) if d > 0]
        if len(vs) == 1:
            v = vs[0]
            up = univ_from(P, v)
            ctx = P.context()
            nv = len(degs)
            out = []
            for f, _ in up.factor()[1]:
                if f.degree() <= 0:
                    continue
                d = {}
                for i in range(f.degree() + 1):
                    c = int(f[i])
                    if c:
                        e = [0] * nv
                        e[v] = i
                        d[tuple(e)] = c
                out.append(ctx.from_dict(d))
            return out
        return [P]


def rational_points(polys, n, denoms=()):
    """Superset of the rational points of V(polys) in Q^n (polys in vars t0..t_{n-1}).
    Returns (set_of_tuples, posdim_flag). posdim_flag=True means a component of positive dimension
    could not be excluded, and that floorplan must be handled separately (it is never silently dropped)."""
    import itertools
    polys = [P for P in polys if not P.is_zero()]
    if any(P.is_constant() for P in polys):
        return set(), False
    if n == 0:
        return {()}, False
    if not polys:
        return set(), True
    facs = []
    for P in polys:
        facs.append({str(f): f for f in irr_factors(P)})
    allf = {}
    for f in facs:
        allf.update(f)
    combos = {frozenset(c) for c in itertools.product(*[sorted(f) for f in facs])}
    # drop combos that contain another combo (their zero set is a subset)
    combos = [S for S in combos if not any(T < S for T in combos)]
    result, posdim = set(), False
    v = n - 1
    vname = 't%d' % v
    for S in combos:
        gs = [allf[x] for x in sorted(S)]
        inv = [g for g in gs if involves(g, v)]
        non = [g for g in gs if not involves(g, v)]
        if not inv:
            sub, pd = rational_points(non, n - 1, denoms)
            sub = [q for q in sub if not degenerate_at(q, denoms)]
            if sub or pd:
                posdim = True
            continue
        if len(inv) == 1:
            proj = non
        else:
            proj = non + [inv[i].resultant(inv[j], vname) for i in range(len(inv)) for j in range(i + 1, len(inv))]
        sub, pd = rational_points(proj, n - 1, denoms)
        posdim = posdim or pd
        for q in sub:
            G = None
            for g in inv:
                rr = rat_roots_fr(subs_prefix(g, q))
                if rr is None:
                    continue
                G = set(rr) if G is None else (G & set(rr))
            if G is None:
                if not degenerate_at(q, denoms):
                    posdim = True
                continue
            for b in G:
                result.add(q + (b,))
    return result, posdim
