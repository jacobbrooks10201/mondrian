#!/usr/bin/env python3
"""Convert a platers-style CSV (id,x,y,width,height) to our certificate format (N, then x0 y0 x1 y1).
N is taken as max(x+width); the checker then verifies that max(y+height) agrees and the cover is exact."""
import sys, csv
rows = list(csv.DictReader(open(sys.argv[1])))
R = [(int(r['x']), int(r['y']), int(r['x']) + int(r['width']), int(r['y']) + int(r['height'])) for r in rows]
N = max(r[2] for r in R)
with open(sys.argv[2], 'w') as f:
    f.write('%d\n' % N)
    for r in R: f.write('%d %d %d %d\n' % r)
