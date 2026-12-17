#!/usr/bin/env python3
"""Cross-check of the symmetry reduction (independent Python port of delcode/image from gen.c).
The set of floorplans with >=1 rational valid solution in the FULL run must equal the union of the
dihedral orbits of the representatives with >=1 rational valid solution in the REP run.
Usage: symcheck.py full_dump rep_dump"""
import sys


def delcode(rooms):
    r = [list(x) for x in rooms]
    alive = [True] * len(r)
    code = []
    for _ in range(len(r) - 1):
        R = next(i for i in range(len(r)) if alive[i] and r[i][0] == 0 and r[i][3] == 3)
        s, h = r[R][1], r[R][2]
        if h == 2:
            typ = 0
        elif s == 1:
            typ = 1
        else:
            tee = any(alive[i] and i != R and r[i][0] == s and r[i][2] == h for i in range(len(r)))
            tri = any(alive[i] and i != R and r[i][1] == s and r[i][3] == h for i in range(len(r)))
            assert tee != tri
            typ = 0 if tee else 1
        c = 0
        for i in range(len(r)):
            if alive[i] and i != R:
                if typ == 0 and r[i][0] == s:
                    r[i][0] = 0; c += 1
                if typ == 1 and r[i][3] == h:
                    r[i][3] = 3; c += 1
        alive[R] = False
        code.append(typ * 64 + c)
    return tuple(code)


def image(rooms, g):
    out = []
    for L, R, B, T in rooms:
        if g & 1:
            L, R = R, L
            L = 0 if L == 1 else L
            R = 1 if R == 0 else R
        if g & 2:
            B, T = T, B
            B = 2 if B == 3 else B
            T = 3 if T == 2 else T
        if g & 4:
            L, R, B, T = (0 if B == 2 else B), (1 if T == 3 else T), (2 if L == 0 else L), (3 if R == 1 else R)
        out.append((L, R, B, T))
    return out


def fps(dump):
    S = set()
    for line in open(dump):
        nums = list(map(int, line.split('|')[1].split()))
        S.add(tuple(tuple(nums[i:i + 4]) for i in range(0, len(nums), 4)))
    return S


if __name__ == '__main__':
    full = {delcode(f) for f in fps(sys.argv[1])}
    orb = set()
    for f in fps(sys.argv[2]):
        for g in range(8):
            orb.add(delcode(image(f, g)))
    print('full-run floorplans with rational sols:', len(full), ' union of rep orbits:', len(orb), ' EQUAL' if full == orb else ' MISMATCH')
