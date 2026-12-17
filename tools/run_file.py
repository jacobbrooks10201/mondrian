#!/usr/bin/env python3
"""E002 driver: solve every floorplan in a file (one per line, rooms as L R B T ...), in parallel.
Writes a summary; prints any rational valid NON-congruent solution (a perfect partition) and every
floorplan whose status could not be closed (POSDIM / errors)."""
import sys, time, collections, multiprocessing as mp
sys.path.insert(0, '/home/jacob/math/mondrian/tools')
from solve_fp import solve, noncongruent

def work(args):
    idx, line, k = args
    nums = list(map(int, line.split()))
    rooms = [nums[i:i+4] for i in range(0, len(nums), 4)]
    nseg = max(nums) + 1
    segs = [None] * nseg
    try:
        r = solve(rooms, segs, k)
    except Exception as e:
        return idx, 'ERROR:' + repr(e), -9, [], line
    sols = [(noncongruent(x), x) for x in r['sols']]
    return idx, r['status'], r['p'], sols, line

if __name__ == '__main__':
    path, k = sys.argv[1], int(sys.argv[2])
    lines = [l for l in open(path).read().split('\n') if l.strip()]
    t = time.time()
    stat = collections.Counter(); pc = collections.Counter(); nrat = 0; perfect = []
    unresolved = []
    dump = open(path + '.rational.txt', 'w')
    with mp.Pool(int(sys.argv[3]) if len(sys.argv) > 3 else 4) as pool:
        for idx, st, p, sols, line in pool.imap_unordered(work, [(i, l, k) for i, l in enumerate(lines)], chunksize=8):
            stat[st.split(':')[0]] += 1; pc[p] += 1
            if st.startswith('POSDIM') or st.startswith('ERROR') or st == 'MULTI':
                unresolved.append((idx, st, line)); print('UNRESOLVED', idx, st, line, flush=True)
            for nc, x in sols:
                nrat += 1
                dump.write('%d|%s|%s\n' % (idx, line, ' '.join('%s,%s,%s,%s' % r for r in x)))
                if nc:
                    perfect.append((idx, x)); print('PERFECT', idx, line, x, flush=True)
    print('k', k, 'floorplans', len(lines), dict(stat), 'params', dict(sorted(pc.items())),
          'rational valid sols', nrat, 'perfect', len(perfect), 'unresolved', len(unresolved), 'time %.1fs' % (time.time() - t))
