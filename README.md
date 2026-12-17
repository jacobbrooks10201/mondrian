# Perfect Mondrian partitions: new examples and an independent lower bound

A *perfect Mondrian partition* cuts an N×N square into k rectangles with integer sides. All k rectangles have
the same area, and no two are congruent.

## New perfect Mondrian squares

**Eight new perfect Mondrian squares, with 42 and 43 rectangles.** We vary the staircase lengths of the first known
example (Ho Kim's 42-piece square, side 1,366,041,600). That gives these squares:

| Pieces k | Side N | N factored | Staircase lengths (S1-S2-S3-S4) | Certificate |
|---:|---:|---|---|---|
| 42 | 1,366,041,600 | 2¹⁰·3²·5²·7²·11² | 5-6-9-7 | [`perfect_k42_5-6-9-7_cscc.txt`](results/perfect_k42_5-6-9-7_cscc.txt) |
| 42 | 213,102,489,600 | 2¹²·3³·5²·7²·11²·13 | 9-10-5-3 | [`perfect_k42_9-10-5-3_cscc.txt`](results/perfect_k42_9-10-5-3_cscc.txt) |
| 43 | 4,195,699,200 | 2⁹·3²·5²·7·11²·43 | 5-6-9-8 | [`perfect_k43_5-6-9-8_cscc.txt`](results/perfect_k43_5-6-9-8_cscc.txt) |
| 43 | 4,195,699,200 | 2⁹·3²·5²·7·11²·43 | 6-6-9-7 | [`perfect_k43_6-6-9-7_cscc.txt`](results/perfect_k43_6-6-9-7_cscc.txt) |
| 43 | 4,195,699,200 | 2⁹·3²·5²·7·11²·43 | 7-8-7-6 | [`perfect_k43_7-8-7-6_cscc.txt`](results/perfect_k43_7-8-7-6_cscc.txt) |
| 43 | 4,195,699,200 | 2⁹·3²·5²·7·11²·43 | 8-8-7-5 | [`perfect_k43_8-8-7-5_cscc.txt`](results/perfect_k43_8-8-7-5_cscc.txt) |
| 43 | 218,176,358,400 | 2¹¹·3²·5²·7·11²·13·43 | 9-10-5-4 | [`perfect_k43_9-10-5-4_cscc.txt`](results/perfect_k43_9-10-5-4_cscc.txt) |
| 43 | 218,176,358,400 | 2¹¹·3²·5²·7·11²·13·43 | 10-10-5-3 | [`perfect_k43_10-10-5-3_cscc.txt`](results/perfect_k43_10-10-5-3_cscc.txt) |

The original uses lengths 7-8-7-5. The first row rearranges the same 42 rectangles as the original into a different
layout. The other seven use new rectangles and new side lengths. Renderings of all of them are in [`results/img/`](results/img/).

<img src="results/img/perfect_k43_5-6-9-8_cscc.png" width="420" alt="a new 43-piece perfect Mondrian square">

**Why the construction is rational.** In the 42-piece layout, every staircase band holds a whole number of pieces. At
those heights the cubic equation that closes the junction gadget degenerates to a linear one, so the solution is
rational (see `EFFORTS.md`, E001 and E003).

These are new examples, not records. The smallest known perfect square uses 24 pieces, with side 4,435,200
([platers/mondrian-problem](https://github.com/platers/mondrian-problem)).

## Other results

1. **No perfect partition uses 14 or fewer rectangles.** We checked every possible layout up to 14 pieces:
   414,499,438 layouts at k=14 alone, including layouts with 4-way crossings. For each one we solved the equal-area
   equations exactly. None has a solution with integer sides and no congruent pair.
   This is an *independent confirmation*, by a different method, of part of the stronger claim (k ≥ 24) in
   [platers/mondrian-problem](https://github.com/platers/mondrian-problem). The previously published bound was
   k ≥ 9 (Dalfó et al., arXiv 2007.09643). Details: [`results/LOWER_BOUND.md`](results/LOWER_BOUND.md).
2. **Up to 14 pieces, every equal-area tiling with rational sides is degenerate.** Ignore layouts where two pieces
   are forced to be congruent. Then each such tiling has a 4-way crossing that makes two pieces fit together into a
   rectangle, and those two pieces are congruent.
3. **Within the family built around the 42-piece example, nothing below 42 pieces is perfect.** We covered all start
   types and staircase lengths up to 12, with the band heights restricted to whole numbers of pieces. Every rational
   solution we found has band counts with a1+b1 and a2+b2 in {19, 20, 21}, which forces k between 40 and 44. The 40- and
   41-piece solutions all contain congruent pairs. This is a negative result for one family under one heuristic, not a
   general bound.

## Verification

Every claimed partition was checked by two independent exact-integer checkers (Python bigints and C 128-bit).
The checks cover: equal areas, containment, no overlaps, full coverage, and all pairs non-congruent.
**Nothing here has been peer reviewed.** The lower bound is a computer proof, and it relies on the correctness of
the code and of FLINT's exact factorisation.

## Where things are

| Path | Contents |
|---|---|
| `results/LOWER_BOUND.md` | Lower-bound statement, completeness argument, table of runs |
| `results/perfect_k*.txt` | Integer certificates (first line N, then `x0 y0 x1 y1` per rectangle) |
| `results/img/` | Renderings of all perfect partitions |
| `EFFORTS.md` | Research log: every effort, including negative results |
| `tools/gen.c` | Mosaic-floorplan generator (counts = Baxter numbers), dihedral symmetry reduction |
| `tools/solve_fp.py` | Exact equal-area solver (rational shooting, factorisation, resultants) |
| `tools/run_file.py` | Parallel driver for the exhaustive runs |
| `tools/k42_family.py`, `tools/k42_scan.py` | Staircase-length family around the 42-piece solution |
| `tools/check_partition.py`, `tools/check_partition.c` | Independent exact checkers |
| `logs/` | Run logs for every claimed computation |

## Reproduce

```sh
python3 -m venv .venv && .venv/bin/pip install python-flint sympy
gcc -O3 -o tools/check_partition tools/check_partition.c
for f in results/perfect_k*.txt; do python3 tools/check_partition.py $f; tools/check_partition $f; done

gcc -O3 -march=native -o tools/gen tools/gen.c
SYMRED=1 tools/gen 13 > data/rep_k13.txt          # prints total = Baxter(13) = 67,329,992
.venv/bin/python tools/run_file.py data/rep_k13.txt 13
```

The pipeline was validated against the known real-sided classification. It finds exactly one perfect real
7-piece square, with side value (8+√19)/15 as in Dalfó et al., and exactly two proper 8-piece squares.

## Sources and credits

**Prior work this builds on**
- **Ho Kim, [skyho0526/perfect-mondrian-partition](https://github.com/skyho0526/perfect-mondrian-partition)** (Apache-2.0,
  Dec 2026): the first perfect Mondrian partition (42 pieces, side 1,366,041,600). It was found by OpenAI GPT-6.3 Astra and
  formalised in Lean by GPT-6.1 Terra. `data/kim42.txt` is extracted from its `exampleRects`, and our 42/43-piece family
  is built on its layout.
- **[platers/mondrian-problem](https://github.com/platers/mondrian-problem)** (Dec 2026, developed with OpenAI GPT 6.3
  Astra / Codex): the 24-piece perfect square (side 4,435,200), the claimed bound k ≥ 24, results on prime divisors and
  smallest sides. We used it for context and comparison. We independently re-checked its certificates with our own
  checkers, but did not copy its code or data into this repository.
- **C. Dalfó, M. A. Fiol, N. López, A. Martínez-Pérez**, *Decompositions of a rectangle into non-congruent rectangles of
  equal area*, [arXiv:2007.09643](https://arxiv.org/abs/2007.09643): the real-sided classification for k ≤ 8 and the
  bound k ≥ 9 for integer sides. Our pipeline was validated against it.
- **C. Dalfó, M. A. Fiol, N. López**, *New results for the Mondrian art problem*, [arXiv:2007.09639](https://arxiv.org/abs/2007.09639):
  non-existence conditions on the prime factorisation of N.
- **N. García-Colín, D. Leemans, M. Müßig, É. Roldán**, *There is no perfect Mondrian partition for squares of side
  lengths less than 1001*, [arXiv:2311.02385](https://arxiv.org/abs/2311.02385).
- Background reading: **C. O'Kuhn, F. Slaughter**, [arXiv:2610.19193](https://arxiv.org/abs/2610.19193); **É. Roldán**,
  [arXiv:2612.12915](https://arxiv.org/abs/2612.12915); **T. Garrison, C. Seiler, A. Semchankau**,
  [arXiv:2609.01998](https://arxiv.org/abs/2609.01998).
- The Mondrian art puzzle is due to **Gordon Hamilton** (2015).

**Mathematical tools**
- Mosaic floorplans are counted by the Baxter numbers: **B. Yao, H. Chen, C.-K. Cheng, R. Graham**, *Floorplan
  representations: complexity and connections*, ACM TODAES 8 (2003). Our generator checks its totals against these numbers.
- Generation by deleting the top-left room follows **S. Nakano**, *Enumerating floorplans with n rooms* (ISAAC 2001).

**Software**
- [FLINT](https://flintlib.org) via [python-flint](https://github.com/flintlib/python-flint) (exact factorisation and
  resultants), [Pillow](https://python-pillow.org) (images), GCC.

**This repository**
- The computations, code and write-up were produced by Claude (Anthropic), running in Claude Code under the
  direction of the repository owner. No human mathematician has reviewed them yet.

Work in progress: the current effort is a perfect square whose side has only 3 or 4 distinct prime factors (see `EFFORTS.md`, E005).
