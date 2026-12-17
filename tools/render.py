#!/usr/bin/env python3
"""Render a partition certificate (N, then x0 y0 x1 y1 per line) to PNG. y axis points up.
Pieces are coloured by region role guessed from geometry: full-width strips (reaching x=N) in blue tones,
others in warm tones; each piece is labelled with its index if large enough.
Usage: render.py cert.txt out.png [size]"""
import sys, colorsys
from PIL import Image, ImageDraw, ImageFont

path, out = sys.argv[1], sys.argv[2]
S = int(sys.argv[3]) if len(sys.argv) > 3 else 1200
L = [l.split() for l in open(path) if l.strip()]
N = int(L[0][0]); R = [tuple(map(int, l)) for l in L[1:]]
M = 40
img = Image.new('RGB', (S + 2 * M, S + 2 * M + 30), 'white')
d = ImageDraw.Draw(img)
try:
    font = ImageFont.truetype('DejaVuSans.ttf', 13)
    tfont = ImageFont.truetype('DejaVuSans.ttf', 18)
except OSError:
    font = tfont = ImageFont.load_default()

def X(v): return M + v * S / N
def Y(v): return M + S - v * S / N

k = len(R)
for i, (x0, y0, x1, y1) in enumerate(R):
    h = (i * 0.618034) % 1.0
    if x1 == N:
        col = colorsys.hls_to_rgb(0.55 + 0.1 * h, 0.72, 0.55)
    else:
        col = colorsys.hls_to_rgb(0.02 + 0.14 * h, 0.70, 0.65)
    col = tuple(int(255 * c) for c in col)
    d.rectangle([X(x0), Y(y1), X(x1), Y(y0)], fill=col, outline='black', width=2)
    w, hh = X(x1) - X(x0), Y(y0) - Y(y1)
    if w > 18 and hh > 14:
        d.text(((X(x0) + X(x1)) / 2, (Y(y0) + Y(y1)) / 2), str(i), fill='black', font=font, anchor='mm')
title = 'k=%d   N=%d   area=%d   (%s)' % (k, N, N * N // k, path.split('/')[-1])
d.text((M, S + 2 * M - 5), title, fill='black', font=tfont)
img.save(out)
print('wrote', out)
