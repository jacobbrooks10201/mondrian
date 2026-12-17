#!/usr/bin/env python3
import sys, time, collections
sys.path.insert(0, '/home/jacob/math/mondrian/tools')
from floorplan import generate
from solve_fp import solve, noncongruent
k = int(sys.argv[1])
t = time.time()
stat = collections.Counter(); pc = collections.Counter()
nreal = 0
for idx, (rooms, segs) in enumerate(generate(k, prune=True)):
    r = solve(rooms, segs, k)
    stat[r['status']] += 1; pc[r['p']] += 1
    for rects in r['sols']:
        nreal += 1
        print('RATIONAL valid solution fp', idx, 'noncongruent=', noncongruent(rects), rects, flush=True)
print('k', k, dict(stat), 'params', dict(pc), 'rational valid sols', nreal, 'time %.1fs' % (time.time() - t))
