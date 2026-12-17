#!/usr/bin/env python3
"""General exact shooting solver for floorplans needing 1 or 2 seeds (E005).
Every room has area 1/k in the unit square. Propagation fixes one unknown side per room; seeds are free variables.
Residual rooms (all four sides known) give polynomial equations. 1 seed: gcd of residual numerators -> rational roots.
2 seeds: resultant of two residual numerators in t2 -> rational roots t1 -> back-substitute -> roots t2.
Every candidate point is then propagated with exact Fractions and checked: positive sizes, all residuals zero.
Returns list of dicts seg -> Fraction. Sound: every returned point is checked exactly; completeness is only up to
the factorisation (all rational roots of the univariate polynomials are found)."""
import sys
from fractions import Fraction as Fr
import flint
sys.path.insert(0, '/home/jacob/math/mondrian/tools')
from plan2 import plan


from ratroots import rat_roots as _fast_rr

def rat_roots(p):
    return _fast_rr(p)

def rat_roots_factor(p):
    """Rational roots of fmpz_poly / fmpq_poly p (nonzero)."""
    if isinstance(p, flint.fmpq_poly):
        p = p.numer()
    out = []
    if p.degree() < 1:
        return out
    for f, _ in p.factor()[1]:
        if f.degree() == 1:
            out.append(Fr(-int(f[0]), int(f[1])))
    return out


def propagate_exact(rooms, steps, k, seedvals):
    """Exact propagation; returns (val, ok)."""
    a = Fr(1, k)
    v = {0: Fr(0), 1: Fr(1), 2: Fr(0), 3: Fr(1)}
    for ri, s, j in steps:
        if ri is None:
            v[s] = seedvals[s]; continue
        L, R, B, T = rooms[ri]
        if s is None:
            if (v[R] - v[L]) * (v[T] - v[B]) != a:
                return v, False
            continue
        try:
            if j in (0, 1):
                h = v[T] - v[B]
                if h <= 0: return v, False
                v[s] = v[L] + a / h if j == 1 else v[R] - a / h
            else:
                w = v[R] - v[L]
                if w <= 0: return v, False
                v[s] = v[B] + a / w if j == 3 else v[T] - a / w
        except ZeroDivisionError:
            return v, False
    for L, R, B, T in rooms:
        if v[R] <= v[L] or v[T] <= v[B]:
            return v, False
    return v, True


class Q:
    """Rational function num/den over fmpz_mpoly in ctx (both fmpz_mpoly)."""
    __slots__ = ('n', 'd')
    def __init__(s, n, d): s.n, s.d = n, d
    def __sub__(s, o): return Q(s.n * o.d - o.n * s.d, s.d * o.d).red()
    def __add__(s, o): return Q(s.n * o.d + o.n * s.d, s.d * o.d).red()
    def red(s):
        g = s.n.gcd(s.d)
        if g != 1 and not g.is_zero():
            s.n = s.n / g if hasattr(s.n, '__truediv__') else s.n // g
            s.d = s.d / g if hasattr(s.d, '__truediv__') else s.d // g
        return s


def symbolic(rooms, steps, seeds, k, pins=None):
    """Return list of residual numerators (fmpz_mpoly) and ctx."""
    n = len(seeds)
    ctx = flint.fmpz_mpoly_ctx.get(('t', n), 'lex')
    gens = ctx.gens()
    one = ctx.from_dict({(0,) * n: 1})
    def C(num, den=1): return Q(one * num, one * den)
    v = {0: C(0), 1: C(1), 2: C(0), 3: C(1)}
    sidx = {s: i for i, s in enumerate(seeds)}
    res = []
    for ri, s, j in steps:
        if ri is None:
            if j == 'pin':
                c = pins[s]; v[s] = Q(one * c.numerator, one * c.denominator)
            else:
                v[s] = Q(gens[sidx[s]], one)
            continue
        L, R, B, T = rooms[ri]
        if s is None:
            w = v[R] - v[L]; h = v[T] - v[B]
            # w*h - 1/k = 0  ->  k*wn*hn - wd*hd
            P = w.n * h.n * k - w.d * h.d
            if P.is_zero():
                continue
            res.append(P); continue
        if j in (0, 1):
            h = v[T] - v[B]          # width = 1/(k h) = h.d/(k h.n)
            wq = Q(h.d, h.n * k)
            v[s] = (v[L] + wq) if j == 1 else (v[R] - wq)
        else:
            w = v[R] - v[L]
            hq = Q(w.d, w.n * k)
            v[s] = (v[B] + hq) if j == 3 else (v[T] - hq)
    return res, ctx


def to_poly1(P, ctx, var, nvars):
    """mpoly in which only variable `var` occurs -> fmpz_poly."""
    coeffs = {}
    for exps, c in P.to_dict().items():
        coeffs[exps[var]] = coeffs.get(exps[var], 0) + int(c)
    deg = max(coeffs) if coeffs else 0
    return flint.fmpz_poly([coeffs.get(i, 0) for i in range(deg + 1)])


def solve(rooms, k, max_seeds=2, pins=None):
    pins = pins or {}
    steps, seeds = plan(rooms, tuple(pins))
    if len(seeds) > max_seeds:
        return None, len(seeds)
    if not seeds:
        v, ok = propagate_exact(rooms, steps, k, dict(pins))
        return ([v] if ok else []), 0
    res, ctx = symbolic(rooms, steps, seeds, k, pins)
    sols = []
    if not res:
        return [], len(seeds)
    if len(seeds) == 1:
        g = to_poly1(res[0], ctx, 0, 1)
        for P in res[1:]:
            g = g.gcd(to_poly1(P, ctx, 0, 1))
        for t in rat_roots(g):
            v, ok = propagate_exact(rooms, steps, k, {seeds[0]: t, **pins})
            if ok: sols.append(v)
        return sols, 1
    # two seeds: t0, t1. eliminate t1 using pairs of residuals
    cands = set()
    polys = res
    with_t1 = [P for P in polys if any(e[1] > 0 for e in P.to_dict())]
    only_t0 = [P for P in polys if all(e[1] == 0 for e in P.to_dict())]
    univ = []
    if only_t0:
        univ = [to_poly1(P, ctx, 0, 2) for P in only_t0]
    else:
        # resultant of the first two residuals involving t1
        for i in range(len(with_t1)):
            for j in range(i + 1, len(with_t1)):
                r = with_t1[i].resultant(with_t1[j], 't1')
                if not r.is_zero():
                    univ.append(to_poly1(r, ctx, 0, 2)); break
            if univ: break
    if not univ:
        return None, 2   # positive-dimensional or failure
    g = univ[0]
    for u in univ[1:]: g = g.gcd(u)
    for t0 in rat_roots(g):
        # substitute t0 numerically: evaluate as univariate in t1
        q = flint.fmpq(t0.numerator, t0.denominator)
        g1 = None
        for P in polys:
            co = {}
            for exps, c in P.to_dict().items():
                co[exps[1]] = co.get(exps[1], 0) + flint.fmpq(int(c)) * q ** exps[0]
            deg = max(co)
            up = flint.fmpq_poly([co.get(i, 0) for i in range(deg + 1)])
            if up.is_zero(): continue
            g1 = up if g1 is None else g1.gcd(up)
        if g1 is None:
            continue
        for t1 in rat_roots(g1):
            v, ok = propagate_exact(rooms, steps, k, {seeds[0]: t0, seeds[1]: t1})
            if ok: sols.append(v)
    return sols, 2


def to_rects(rooms, v, N):
    return [tuple(int(v[s] * N) for s in (r[0], r[2], r[1], r[3])) for r in rooms]


if __name__ == '__main__':
    import time
    from arms import load
    from math import lcm
    for f in sys.argv[1:]:
        N, R, rooms, coord = load(f)
        t = time.time()
        sols, ns = solve(rooms, len(rooms))
        print(f, 'k', len(rooms), 'seeds', ns, 'sols', None if sols is None else len(sols), '%.1fs' % (time.time() - t))
        for v in sols or []:
            ok = all(v[s] == coord[s] for s in coord)
            print('   reproduces base:', ok)
