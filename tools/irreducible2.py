#!/usr/bin/env python3
"""Second irreducibility test: enumerate every axis rectangle [x0,x1]x[y0,y1] whose sides lie on tile edges,
with x0 a left edge and x1 a right edge (y likewise), and ask whether it is exactly a union of m whole tiles,
1 < m < k (area m*A and exactly m tiles inside it). A union of whole tiles has its sides on tile edges, so this
enumeration covers every candidate union."""
import sys
def irreducible2(path):
    L=[l.split() for l in open(path) if l.strip()]; N=int(L[0][0]); T=[tuple(map(int,l)) for l in L[1:]]
    k=len(T); A=(T[0][2]-T[0][0])*(T[0][3]-T[0][1])
    lefts=sorted({t[0] for t in T}); rights=sorted({t[2] for t in T})
    bots=sorted({t[1] for t in T}); tops=sorted({t[3] for t in T})
    for x0 in lefts:
        for x1 in rights:
            if x1<=x0: continue
            col=[t for t in T if t[0]>=x0 and t[2]<=x1]
            if len(col)<2: continue
            for y0 in bots:
                for y1 in tops:
                    if y1<=y0: continue
                    area=(x1-x0)*(y1-y0)
                    if area%A: continue
                    m=area//A
                    if m<2 or m>=k: continue
                    if sum(1 for t in col if t[1]>=y0 and t[3]<=y1)==m:
                        return False,(x0,y0,x1,y1,m)
    return True,None
if __name__=='__main__':
    for p in sys.argv[1:]:
        ok,w=irreducible2(p); print('IRRED' if ok else 'REDUCIBLE', p, w or '')
