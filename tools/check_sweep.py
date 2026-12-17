#!/usr/bin/env python3
"""Second independent exact checker (different algorithm from check_partition.py).
For every vertical slab between consecutive distinct x-coordinates, the tiles spanning that slab, sorted by y,
must stack exactly from 0 to N with no gap and no overlap. Together with every tile lying inside [0,N]^2 this
proves the tiles partition the square. Also checks k*w*h == N^2 for every tile and that the unordered
dimension pairs are pairwise distinct (no two congruent tiles)."""
import sys
def check(path):
    L = [l.split() for l in open(path) if l.strip()]
    N = int(L[0][0]); T = [tuple(map(int, l)) for l in L[1:]]
    k = len(T)
    for x0, y0, x1, y1 in T:
        assert 0 <= x0 < x1 <= N and 0 <= y0 < y1 <= N, 'outside'
        assert k * (x1 - x0) * (y1 - y0) == N * N, 'area'
    dims = {tuple(sorted((x1 - x0, y1 - y0))) for x0, y0, x1, y1 in T}
    assert len(dims) == k, 'congruent pair'
    xs = sorted({t[0] for t in T} | {t[2] for t in T})
    assert xs[0] == 0 and xs[-1] == N, 'x extent'
    for a, b in zip(xs, xs[1:]):
        col = sorted((t[1], t[3]) for t in T if t[0] <= a and b <= t[2])
        # tiles that partially overlap the slab would break the slab structure; xs contains all edges so none do
        y = 0
        for y0, y1 in col:
            assert y0 == y, 'gap or overlap in slab %d-%d at y=%d' % (a, b, y)
            y = y1
        assert y == N, 'slab not filled'
    return k, N
if __name__ == '__main__':
    bad = 0
    for p in sys.argv[1:]:
        try:
            k, N = check(p); print('SWEEP PASS', k, N, p)
        except AssertionError as e:
            bad += 1; print('SWEEP FAIL', p, e)
    sys.exit(1 if bad else 0)
