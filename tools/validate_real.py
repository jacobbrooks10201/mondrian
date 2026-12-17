#!/usr/bin/env python3
"""Validation of solver completeness against Dalfo et al. (arXiv 2007.09643): count REAL perfect
(equal-area, pairwise non-congruent) partitions of the square for small k (p=1 floorplans only;
the script reports whether any p>=2 floorplans were skipped). Floats are used here for validation only."""
import sys
sys.path.insert(0, '/home/jacob/math/mondrian/tools')
from floorplan import generate
from solve_fp import build_system
import flint
k = int(sys.argv[1])
flint.ctx.prec = 200
found = {}
skipped = 0
for idx, (rooms, segs) in enumerate(generate(k, prune=True)):
    ctx, seeds, val, res, denoms = build_system(rooms, segs, k)
    nz = [r for r in res if not r.is_zero()]
    if len(seeds) != 1:
        skipped += 1; continue
    g = nz[0]
    for r in nz[1:]: g = g.gcd(r)
    if g.is_constant(): continue
    d = {int(e[0]): int(c) for e, c in g.to_dict().items()}
    P = flint.fmpz_poly([d.get(i, 0) for i in range(max(d)+1)])
    for z in P.complex_roots():
        z = z[0]
        if abs(z.imag.mid()) > 1e-30 or not z.imag.contains(0): continue
        t = z.real
        def ev(Q):
            s = flint.arb(0)
            for e, c in Q.to_dict().items(): s += int(c) * t ** int(e[0])
            return s
        co = {}
        bad = False
        for s_, rf in val.items():
            dn = ev(rf.d)
            if dn.contains(0): bad = True; break
            co[s_] = ev(rf.n) / dn
        if bad: continue
        dims = []
        for L, R, B, T in rooms:
            w, h = co[R] - co[L], co[T] - co[B]
            dims.append((float(w.mid()), float(h.mid())))
        if min(min(a, b) for a, b in dims) <= 1e-12: continue
        sides = sorted(x for wh in dims for x in wh)
        sq = sum(1 for a, b in dims if abs(a - b) < 1e-12)
        mind = min(sides[i+1] - sides[i] for i in range(len(sides)-1))
        if sq <= 1 and (mind > 1e-12 or (sq == 1 and sorted(sides[i+1]-sides[i] for i in range(len(sides)-1))[1] > 1e-12)):
            key = tuple(sorted(tuple(sorted((round(a, 9), round(b, 9)))) for a, b in dims))
            found.setdefault(key, []).append((idx, float(t.mid())))
print('k', k, 'skipped(p>=2)', skipped, 'distinct perfect real solutions up to congruence of the piece set:', len(found))
for key, v in found.items(): print(' ', len(v), 'realisations (symmetry images)', key[:3], '...')
