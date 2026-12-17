"""Fast rational roots of an integer polynomial: roots mod p, Hensel (Newton) lifting, rational reconstruction.
Finds every rational root a/b with |a|, |b| <= 2^BITS (default 256). Each returned root is checked exactly
(f(a/b) == 0), so the output is sound; it is complete for roots within the height bound."""
import flint
from fractions import Fraction as Fr
from math import isqrt

def _ev(cs, x, m):
    r = 0
    for c in reversed(cs):
        r = (r * x + c) % m
    return r

def _ratrec(r, m, bound):
    # find a/b == r mod m with |a|,|b| <= bound
    r0, r1 = m, r % m; s0, s1 = 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    return Fr(r1, s1)

PRIMES = [p for p in range(1000003, 1001000, 2) if all(p % d for d in range(3, 1001, 2))]

def rat_roots(f, BITS=256):
    if isinstance(f, flint.fmpq_poly):
        f = f.numer()
    if f.degree() < 1:
        return []
    out = set()
    # factor out powers of x
    cs = [int(c) for c in f.coeffs()]
    while cs and cs[0] == 0:
        out.add(Fr(0)); cs = cs[1:]
    if len(cs) < 2:
        return sorted(out)
    f = flint.fmpz_poly(cs)
    g = f.gcd(f.derivative())
    if g.degree() > 0:
        f = f // g
    cs = [int(c) for c in f.coeffs()]
    d = len(cs) - 1
    if d == 1:
        r = Fr(-cs[0], cs[1]); out.add(r); return sorted(out)
    dcs = [i * cs[i] for i in range(1, d + 1)]
    bound = 1 << BITS
    target = 2 * bound * bound + 1
    for p in PRIMES:
        if cs[-1] % p == 0:
            continue
        fp = flint.nmod_poly([c % p for c in cs], p)
        if fp.gcd(fp.derivative()).degree() > 0:
            continue
        roots = [int(r) for r, _ in fp.roots()] if hasattr(fp, 'roots') else \
                [int(-fac[0] * pow(int(fac[1]), -1, p)) % p for fac, _ in fp.factor()[1] if fac.degree() == 1]
        for r in roots:
            m = p
            while m < target:
                m2 = m * m
                fr = _ev(cs, r, m2); dfr = _ev(dcs, r, m2)
                r = (r - fr * pow(dfr, -1, m2)) % m2
                m = m2
            q = _ratrec(r, m, bound)
            if q is None:
                continue
            # exact check
            a, b = q.numerator, q.denominator
            s = 0
            for c in reversed(cs):
                s = s * a + c * 1  # Horner on numerator scaled: sum c_i a^i b^(d-i)
            val = sum(c * a**i * b**(d - i) for i, c in enumerate(cs))
            if val == 0:
                out.add(q)
        return sorted(out)
    raise RuntimeError('no good prime')
