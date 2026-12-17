#!/usr/bin/env python3
"""Scan staircase-length variants of the 42 construction with the integer-band test (y1 = m/k)."""
import sys, itertools, time, multiprocessing as mp
sys.path.insert(0, '/home/jacob/math/mondrian/tools')
from k42_family import build, alt, try_variant, to_rects
from solve_fp import noncongruent
from floorplan import forced_congruent
from fractions import Fraction as Fr

STARTS = {'S1': 'c', 'S2': 's', 'S3': 'c', 'S4': 'c'}

def work(args):
    lens, starts = args
    seqs = {nm: alt(st, n) for nm, st, n in zip(('S1', 'S2', 'S3', 'S4'), starts, lens)}
    rooms, Y = build(seqs)
    k = len(rooms)
    if forced_congruent(rooms):
        return lens, starts, k, 'F2', []
    try:
        hits, p = try_variant(rooms, Y, k, range(1, k))
    except Exception as e:
        return lens, starts, k, 'ERR ' + repr(e)[:80], []
    if hits is None:
        return lens, starts, k, 'p=%d' % p, []
    out = []
    for y1, t, v in hits:
        rects = to_rects(rooms, v)
        out.append((y1, t, noncongruent(rects), rects))
    return lens, starts, k, 'ok', out

if __name__ == '__main__':
    nmax = int(sys.argv[1]); allstarts = len(sys.argv) > 2 and sys.argv[2] == 'all'
    starts_list = list(itertools.product('cs', repeat=4)) if allstarts else [tuple(STARTS[n] for n in ('S1', 'S2', 'S3', 'S4'))]
    kmax = int(sys.argv[4]) if len(sys.argv) > 4 else 10**9
    kmin = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    jobs = [(lens, st) for st in starts_list for lens in itertools.product(range(nmax + 1), repeat=4) if kmin <= 15 + sum(lens) <= kmax]
    print('variants', len(jobs), flush=True)
    t = time.time(); n = 0; nh = 0; npf = 0
    import collections; stat = collections.Counter()
    with mp.Pool(int(sys.argv[3]) if len(sys.argv) > 3 else 4) as pool:
        for lens, st, k, status, out in pool.imap_unordered(work, jobs, chunksize=16):
            n += 1; stat[status.split(' ')[0]] += 1
            for y1, tt, nc, rects in out:
                nh += 1
                from math import lcm
                N = 1
                for r in rects:
                    for c in r: N = lcm(N, c.denominator)
                print('HIT k=%d lens=%s starts=%s y1=%s t=%s noncongruent=%s N=%d' % (k, lens, ''.join(st), y1, tt, nc, N), flush=True)
                if nc:
                    npf += 1
                    print('PERFECT', k, lens, ''.join(st), N, [tuple(str(c) for c in r) for r in rects], flush=True)
            if n % 2000 == 0:
                print('progress', n, dict(stat), 'hits', nh, 'perfect', npf, '%.0fs' % (time.time() - t), flush=True)
    print('done', n, dict(stat), 'hits', nh, 'perfect', npf, '%.0fs' % (time.time() - t))
