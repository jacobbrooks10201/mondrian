#!/usr/bin/env python3
"""Novelty test for a perfect partition certificate.
 irreducible(N, rects): no union of 2..k-1 tiles forms a rectangle (bounding box of a top-left/bottom-right tile pair
   whose contained tiles exactly fill it) -- same test platers use for their catalogue.
 key(N, rects): D4-canonical tiling as fractions of the side (scale-free).
 shapes(N, rects): frozenset of normalised unordered (w/N, h/N) pairs.
Known set = platers catalogue (27) + every platers solution file in data/platers + our results/."""
import sys, glob
from fractions import Fraction as Fr

def load(p):
    L=[l.split() for l in open(p) if l.strip()]
    return int(L[0][0]), [tuple(map(int,l)) for l in L[1:]]

def key(N, R):
    best=None
    for g in range(8):
        out=[]
        for x0,y0,x1,y1 in R:
            pts=[]
            for x,y in ((x0,y0),(x1,y1)):
                if g&1: x=N-x
                if g&2: y=N-y
                if g&4: x,y=y,x
                pts.append((x,y))
            (a,b),(c,d)=pts
            out.append((Fr(min(a,c),N),Fr(min(b,d),N),Fr(max(a,c),N),Fr(max(b,d),N)))
        t=tuple(sorted(out))
        if best is None or t<best: best=t
    return best

def shapes(N, R):
    return frozenset(frozenset((Fr(r[2]-r[0],N),Fr(r[3]-r[1],N))) for r in R)

def irreducible(N, R):
    k=len(R); A=(R[0][2]-R[0][0])*(R[0][3]-R[0][1])
    for a in R:
        for b in R:
            x0,y0,x1,y1=a[0],a[1],b[2],b[3]
            if x1<=x0 or y1<=y0: continue
            inside=[r for r in R if r[0]>=x0 and r[1]>=y0 and r[2]<=x1 and r[3]<=y1]
            if 2<=len(inside)<=k-1 and len(inside)*A==(x1-x0)*(y1-y0):
                return False
    return True

def known():
    K={}; S={}
    files=sorted(glob.glob('/home/jacob/math/mondrian/data/catalogue/*.txt')+glob.glob('/home/jacob/math/mondrian/data/platers/*.txt')
                 +glob.glob('/home/jacob/math/mondrian/results/perfect_k*.txt')+glob.glob('/home/jacob/math/mondrian/data/kim42.txt')+glob.glob('/home/jacob/math/mondrian/data/platers_all/*.txt'))
    for f in files:
        try: N,R=load(f)
        except Exception: continue
        K[key(N,R)]=f; S[shapes(N,R)]=f
    return K,S

if __name__=='__main__':
    K,S=known()
    print('known tilings', len(K))
    for f in sys.argv[1:]:
        N,R=load(f)
        print(f, 'k',len(R),'N',N,'irreducible',irreducible(N,R),'match',K.get(key(N,R)),'same tile set',S.get(shapes(N,R)))
