#!/usr/bin/env python3
"""E003: two-band templates = gadget + bottom staircase + top staircase.

Gadget G: any mosaic floorplan with g rooms plus a choice of band line hY = an interior horizontal segment
that meets G's left side. In the assembled square:
  * hY extends left to x=0 (it is the band line)
  * G's left-side rooms below hY get left segment XGb, those above get XGt (two different segments, so
    G is L-shaped in general); G's right side is x=1
  * bottom staircase (inside -> out), alternating col/strip:
      col  : L=new (0 for the last col), R=Lc, B=Bc, T=hY ; Lc := L
      strip: L=Lc, R=1, B=new (2 for the last strip), T=Bc ; Bc := B
    starting from Lc=XGb, Bc=YB (G's bottom). With no col, XGb=0; with no strip, YB=2.
  * top staircase symmetric with hY / YT / XGt.
Every assembled floorplan is solved exactly (solve_fp.solve). Rational valid solutions are reported.
"""
import sys, itertools, collections, time, multiprocessing as mp
sys.path.insert(0, '/home/jacob/math/mondrian/tools')
from floorplan import generate, forced_congruent
from solve_fp import solve, noncongruent
from nearmiss import analyse


def seqs(maxlen):
    yield ()
    for n in range(1, maxlen + 1):
        for start in 'cs':
            yield tuple(('c' if (i % 2 == 0) == (start == 'c') else 's') for i in range(n))


def assemble(G, hY_choice, bot, top):
    rooms, segs = G
    left = segs[0]['b']                    # bottom -> top
    pos = hY_choice                        # index j in left: rooms left[j:] are above hY
    hY = rooms[left[pos]][2]
    below = set(left[:pos])
    nid = [4]

    def new():
        nid[0] += 1
        return nid[0] - 1
    remap = {1: 1}
    for s in range(4, len(segs)):
        remap[s] = new()
    has_c_b, has_s_b = 'c' in bot, 's' in bot
    has_c_t, has_s_t = 'c' in top, 's' in top
    XGb = new() if has_c_b else 0
    XGt = new() if has_c_t else 0
    YB = new() if has_s_b else 2
    YT = new() if has_s_t else 3
    out = []
    for i, (L, R, B, T) in enumerate(rooms):
        nL = (XGb if i in below else XGt) if L == 0 else remap[L]
        nR = remap[R]
        nB = YB if B == 2 else remap[B]
        nT = YT if T == 3 else remap[T]
        out.append([nL, nR, nB, nT])
    Y = remap[hY]
    # bottom staircase
    Lc, Bc = XGb, YB
    lastc = max([i for i, m in enumerate(bot) if m == 'c'], default=-1)
    lasts = max([i for i, m in enumerate(bot) if m == 's'], default=-1)
    for i, m in enumerate(bot):
        if m == 'c':
            L = 0 if i == lastc else new()
            out.append([L, Lc, Bc, Y]); Lc = L
        else:
            B = 2 if i == lasts else new()
            out.append([Lc, 1, B, Bc]); Bc = B
    Lc, Tc = XGt, YT
    lastc = max([i for i, m in enumerate(top) if m == 'c'], default=-1)
    lasts = max([i for i, m in enumerate(top) if m == 's'], default=-1)
    for i, m in enumerate(top):
        if m == 'c':
            L = 0 if i == lastc else new()
            out.append([L, Lc, Y, Tc]); Lc = L
        else:
            T = 3 if i == lasts else new()
            out.append([Lc, 1, Tc, T]); Tc = T
    return out


def work(args):
    line, k = args
    nums = list(map(int, line.split()))
    rooms = [nums[i:i + 4] for i in range(0, len(nums), 4)]
    try:
        r = solve(rooms, [None] * (max(nums) + 1), k)
    except Exception as e:
        return line, 'ERROR ' + repr(e), []
    return line, r['status'], [(noncongruent(x), x) for x in r['sols']]


def candidates(gmax, smax, kmax):
    seen = set()
    for g in range(1, gmax + 1):
        for G in generate(g):
            rooms, segs = G
            left = segs[0]['b']
            for pos in range(1, len(left)):
                for bot in seqs(smax):
                    for top in seqs(smax):
                        k = g + len(bot) + len(top)
                        if k > kmax or k < 5:
                            continue
                        fp = assemble(G, pos, bot, top)
                        if forced_congruent(fp):
                            continue
                        key = ' '.join('%d %d %d %d' % tuple(r) for r in fp)
                        if key in seen:
                            continue
                        seen.add(key)
                        yield key, k


if __name__ == '__main__':
    gmax, smax, kmax = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    t = time.time()
    cands = list(candidates(gmax, smax, kmax))
    print('candidates', len(cands), 'by k', sorted(collections.Counter(k for _, k in cands).items()), flush=True)
    stat = collections.Counter(); nrat = 0
    with mp.Pool(4) as pool:
        for line, st, sols in pool.imap_unordered(work, cands, chunksize=4):
            stat[st.split(' ')[0]] += 1
            for nc, x in sols:
                nrat += 1
                k = len(x)
                ncp, leaf, cross = analyse(x)
                print('RATIONAL k=%d noncongruent=%s congpairs=%d leaves=%d crosses=%d %s' % (k, nc, ncp, leaf, cross, line), flush=True)
                if nc:
                    print('PERFECT', line, x, flush=True)
    print('done', dict(stat), 'rational', nrat, 'time %.1f' % (time.time() - t))
