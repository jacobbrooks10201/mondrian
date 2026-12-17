#!/usr/bin/env python3
"""E005 scan: arm-length variants of a solved base layout, with the integer-level seed test.
Good seeds = core segments whose base coordinate is m/k AND which reproduce the base solution via try_variant.
For each variant (arm lengths within +-D of the base, each >= 2), each good seed sigma and each m in 1..k-1:
exact one-parameter shooting (k42_family.try_variant). Hits are printed with N and omega(N)."""
import sys, itertools, time, multiprocessing as mp
from fractions import Fraction as Fr
from math import lcm
sys.path.insert(0, '/home/jacob/math/mondrian/tools')
from arms import load, find_arms, build_variant
from k42_family import try_variant, to_rects
from solve_fp import noncongruent
from floorplan import forced_congruent

def factor(n):
    d = {}; p = 2
    while p * p <= n:
        while n % p == 0: d[p] = d.get(p, 0) + 1; n //= p
        p += 1 if p == 2 else 2
    if n > 1: d[n] = d.get(n, 0) + 1
    return d

def setup(path):
    N, rects, rooms, coord = load(path)
    k = len(rooms)
    arms = sorted(find_arms(rooms), key=lambda a: -a['n'])
    chosen = []
    for a in arms:
        if all(not (set(a['rooms']) & set(b['rooms'])) for b in chosen):
            chosen.append(a)
    armrooms = set().union(*[set(a['rooms']) for a in chosen])
    coresegs = {s for i, r in enumerate(rooms) if i not in armrooms for s in r} - {0, 1, 2, 3}
    good = []
    for s in sorted(coresegs):
        c = coord[s]
        if (c * k).denominator != 1:
            continue
        hits, p = try_variant(rooms, s, k, [int(c * k)])
        if hits:
            good.append(s)
    return rooms, chosen, good, k

import os
GENERAL_MODE = os.environ.get('GENERAL') == '1'
G = {}
def init(path):
    G['rooms'], G['arms'], G['good'], G['k0'] = setup(path)

def work(lengths):
    rooms, ids = build_variant(G['rooms'], G['arms'], lengths)
    k = len(rooms)
    if forced_congruent(rooms):
        return lengths, k, 'F2', []
    out = []
    if GENERAL_MODE:
        import shoot
        try:
            sols, ns = shoot.solve(rooms, k, 1)
        except Exception as e:
            return lengths, k, 'ERR ' + repr(e)[:60], out
        if sols is None:
            return lengths, k, 'seeds%d' % ns, out
        for v in sols:
            R = [(v[r[0]], v[r[2]], v[r[1]], v[r[3]]) for r in rooms]
            N = 1
            for r in R:
                for c in r: N = lcm(N, c.denominator)
            out.append((-1, 'gen', noncongruent(R), N, [tuple(str(c) for c in r) for r in R]))
        return lengths, k, 'ok', out
    for s in G['good']:
        sid = ids[s]
        try:
            hits, p = try_variant(rooms, sid, k, range(1, k))
        except Exception as e:
            return lengths, k, 'ERR ' + repr(e)[:60], out
        if not hits:
            continue
        for y, t, v in hits:
            R = to_rects(rooms, v)
            N = 1
            for r in R:
                for c in r: N = lcm(N, c.denominator)
            out.append((s, y, noncongruent(R), N, [tuple(str(c) for c in r) for r in R]))
    return lengths, k, 'ok', out

if __name__ == '__main__':
    path, D = sys.argv[1], int(sys.argv[2])
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    nvary = int(sys.argv[4]) if len(sys.argv) > 4 else 99
    tag = sys.argv[5] if len(sys.argv) > 5 else 'x'
    import os
    from novelty import known, irreducible
    from novelty import key as tkey
    KN, KS = known()
    os.makedirs('/home/jacob/math/mondrian/scratch/e005/cands', exist_ok=True)
    rooms, arms, good, k0 = setup(path)
    print('base', path, 'k', k0, 'arms', [a['n'] for a in arms], 'good seeds', good, flush=True)
    ranges = [range(max(2, a['n'] - D), a['n'] + D + 1) if i < nvary else [a['n']] for i, a in enumerate(arms)]
    jobs = list(itertools.product(*ranges))
    print('variants', len(jobs), flush=True)
    t = time.time(); seen = set(); n = 0
    with mp.Pool(nproc, initializer=init, initargs=(path,)) as pool:
        for lengths, k, st, out in pool.imap_unordered(work, jobs, chunksize=4):
            n += 1
            for s, y, nc, N, R in out:
                key = (k, N, tuple(sorted(R)))
                if key in seen: continue
                seen.add(key)
                f = factor(N)
                print('HIT k=%d lens=%s seed=%d val=%s perfect=%s omega=%d N=%d = %s' % (k, lengths, s, y, nc, len(f), N,
                      '*'.join('%d^%d' % (p, e) if e > 1 else str(p) for p, e in sorted(f.items()))), flush=True)
                if nc:
                    IR = [tuple(int(Fr(c) * N) for c in r) for r in R]
                    fn = '/home/jacob/math/mondrian/scratch/e005/cands/%s_k%d_%s.txt' % (tag, k, '-'.join(map(str, lengths)))
                    with open(fn, 'w') as fh:
                        fh.write('%d\n' % N); [fh.write('%d %d %d %d\n' % r) for r in IR]
                    print('PERFECT', k, lengths, N, 'irreducible', irreducible(N, IR), 'known', KN.get(tkey(N, IR)), fn, flush=True)
            if n % 500 == 0:
                print('progress', n, '%.0fs' % (time.time() - t), flush=True)
    print('done', n, '%.0fs' % (time.time() - t))
