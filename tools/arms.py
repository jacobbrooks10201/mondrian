#!/usr/bin/env python3
"""E005: generic staircase-arm detection and arm-length variants of any solved perfect partition.

An arm (canonical frame, 'bot' type) is a chain, outside -> in, of alternating
  col c : T = Y (a fixed horizontal segment)           strip s : R = 1 (the square's right side)
with links  col->strip: s.L == c.R and s.B == c.B ;  strip->col: c'.L == s.L and c'.B == s.T and c'.T == Y.
'top' type is the vertical mirror (cols have B = Y; links use T instead of B). All 8 orientations are covered by
detecting in each dihedral image of the floorplan (symcheck.image) and mapping rebuilt rooms back.
Rebuilding an arm with a new length uses the same rule as k42_family.build. Validation: rebuilding with the original
lengths must reproduce the base floorplan's deletion code.
"""
import sys, itertools
from fractions import Fraction as Fr
sys.path.insert(0, '/home/jacob/math/mondrian/tools')
from rects2fp import to_fp
from symcheck import delcode, image


def load(path):
    L = [l.split() for l in open(path) if l.strip()]
    N = int(L[0][0])
    rects = [tuple(map(int, l)) for l in L[1:]]
    rooms, nseg = to_fp(N, rects)
    # segment coordinates (as fractions of N)
    coord = {}
    for (x0, y0, x1, y1), (Ls, Rs, Bs, Ts) in zip(rects, rooms):
        coord[Ls] = Fr(x0, N); coord[Rs] = Fr(x1, N); coord[Bs] = Fr(y0, N); coord[Ts] = Fr(y1, N)
    return N, rects, [list(r) for r in rooms], coord


def inverse_of(g, rooms):
    for h in range(8):
        if [list(x) for x in image(image(rooms, g), h)] == [list(r) for r in rooms]:
            return h
    raise ValueError


def detect_canonical(rooms):
    """Return arms in this frame: list of dict(kind, chain(outside->in), Y)."""
    arms = []
    n = len(rooms)
    for kind in ('bot', 'top'):
        lo, hi = (2, 3) if kind == 'bot' else (3, 2)   # index of the 'near' edge (B for bot), 'far' edge
        def col_next(c):
            out = []
            for j in range(n):
                s = rooms[j]
                if s[1] == 1 and s[0] == rooms[c][1] and s[lo] == rooms[c][lo] and j != c:
                    out.append(j)
            return out
        def strip_next(s, Y):
            out = []
            for j in range(n):
                c = rooms[j]
                if c[hi] == Y and c[0] == rooms[s][0] and c[lo] == rooms[s][hi] and j != s:
                    out.append(j)
            return out
        # chains starting at every room, keep maximal ones
        chains = []
        for start in range(n):
            for Y in {r[hi] for r in rooms}:
                for first_is_col in (True, False):
                    if first_is_col and rooms[start][hi] != Y:
                        continue
                    if not first_is_col and rooms[start][1] != 1:
                        continue
                    ch = [start]; is_col = first_is_col
                    while True:
                        nx = col_next(ch[-1]) if is_col else strip_next(ch[-1], Y)
                        nx = [x for x in nx if x not in ch]
                        if len(nx) != 1:
                            break
                        ch.append(nx[0]); is_col = not is_col
                    if len(ch) >= 2:
                        chains.append((tuple(ch), Y, first_is_col))
        # keep maximal (not contained as a suffix/prefix of a longer chain with same Y)
        chains = list(set(chains))
        maximal = [c for c in chains if not any(set(c[0]) < set(d[0]) for d in chains)]
        for ch, Y, fic in maximal:
            arms.append(dict(kind=kind, chain=list(ch), Y=Y, outer_is_col=fic))
    return arms


def arm_params(rooms, arm):
    """Inside->out roles and attachment/terminal segments (canonical frame)."""
    kind = arm['kind']; lo, hi = (2, 3) if kind == 'bot' else (3, 2)
    ch = arm['chain']
    roles = []
    is_col = arm['outer_is_col']
    for r in ch:
        roles.append('c' if is_col else 's'); is_col = not is_col
    inner = ch[-1]; irole = roles[-1]
    if irole == 'c':
        Lc0, Ec0 = rooms[inner][1], rooms[inner][lo]
    else:
        Lc0, Ec0 = rooms[inner][0], rooms[inner][hi]
    cols = [r for r, ro in zip(ch, roles) if ro == 'c']
    strips = [r for r, ro in zip(ch, roles) if ro == 's']
    termL = rooms[cols[0]][0]
    termE = rooms[strips[0]][lo]
    return dict(kind=kind, Lc0=Lc0, Ec0=Ec0, Y=arm['Y'], termL=termL, termE=termE,
                inner_role=irole, n=len(ch), rooms=list(ch))


def build_arm(p, n, newseg):
    """Canonical-frame rooms of an arm of length n (inside->out), starting with p['inner_role']."""
    seq = [('c' if (i % 2 == 0) == (p['inner_role'] == 'c') else 's') for i in range(n)]
    lastc = max([i for i, m in enumerate(seq) if m == 'c'], default=-1)
    lasts = max([i for i, m in enumerate(seq) if m == 's'], default=-1)
    Lc, Ec = p['Lc0'], p['Ec0']
    out = []
    for i, m in enumerate(seq):
        if m == 'c':
            nl = p['termL'] if i == lastc else newseg()
            out.append([nl, Lc, Ec, p['Y']] if p['kind'] == 'bot' else [nl, Lc, p['Y'], Ec])
            Lc = nl
        else:
            ne = p['termE'] if i == lasts else newseg()
            out.append([Lc, 1, ne, Ec] if p['kind'] == 'bot' else [Lc, 1, Ec, ne])
            Ec = ne
    return out


def find_arms(rooms):
    """All arms over the 8 frames, deduplicated by room set, validated as self-contained."""
    found = {}
    for g in range(8):
        img = [list(x) for x in image(rooms, g)]
        h = inverse_of(g, rooms)
        for arm in detect_canonical(img):
            p = arm_params(img, arm)
            if p['inner_role'] is None:
                continue
            key = frozenset(p['rooms'])
            if key in found:
                continue
            # self-containedness: internal segments must not be used outside the arm
            ext = {p['Lc0'], p['Ec0'], p['Y'], p['termL'], p['termE'], 0, 1, 2, 3}
            internal = {s for r in p['rooms'] for s in img[r]} - ext
            if any(s in internal for i, r in enumerate(img) if i not in key for s in r):
                continue
            p['g'], p['h'] = g, h
            found[key] = p
    return list(found.values())


def build_variant(rooms, arms, lengths):
    """Replace each arm by one of the given length (>=2). Returns rooms with compacted ids and the id map."""
    armset = set().union(*[set(a['rooms']) for a in arms]) if arms else set()
    core = [list(r) for i, r in enumerate(rooms) if i not in armset]
    nid = [max(max(r) for r in rooms) + 1]
    def newseg():
        nid[0] += 1
        return nid[0] - 1
    extra = []
    for a, n in zip(arms, lengths):
        canon = build_arm(a, n, newseg)
        extra += [list(x) for x in image(canon, a['h'])]
    allr = core + extra
    ids = {0: 0, 1: 1, 2: 2, 3: 3}
    for r in allr:
        for s in r:
            if s not in ids:
                ids[s] = len(ids)
    return [[ids[s] for s in r] for r in allr], ids


if __name__ == '__main__':
    N, rects, rooms, coord = load(sys.argv[1])
    arms = find_arms(rooms)
    k = len(rooms)
    print('k', k, 'arms found:', len(arms))
    for a in arms:
        print('  frame g=%d kind=%s length=%d inner=%s rooms=%s' % (a['g'], a['kind'], a['n'], a['inner_role'], a['rooms']))
    # disjoint maximal set (greedy by length)
    arms.sort(key=lambda a: -a['n'])
    chosen = []
    for a in arms:
        if all(not (set(a['rooms']) & set(b['rooms'])) for b in chosen):
            chosen.append(a)
    rb, _ = build_variant(rooms, chosen, [a['n'] for a in chosen])
    print('chosen arms', [a['n'] for a in chosen], ' rebuild reproduces base:', delcode(rb) == delcode(rooms))
