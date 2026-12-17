# Perfect Mondrian partitions: 127 new irreducible perfect squares, and an independent check that the minimum is 24

A *perfect Mondrian partition* cuts an N×N square into k rectangles with integer sides. All k rectangles have
the same area, and no two are congruent. A partition is *irreducible* if no group of 2 to k−1 of its rectangles
forms a rectangle; in particular, it is not a smaller perfect square with strips added.

## New: 127 irreducible perfect Mondrian squares

We found **127 new irreducible perfect Mondrian squares**, with 57 to 120 rectangles. As far as we can find, none
has been published before. **For 39 of these piece counts, no irreducible perfect square was previously known:**
k = 57, 69, 76, 79, 81–85, 87–95, 97, 98, 100, 101, 103–108 and 110–120. The full list, with sides and
factorisations, is in [`results/new/INDEX.md`](results/new/INDEX.md), with renderings in
[`results/img/new/`](results/img/new/).

<img src="results/img/new/perfect_k57_N14572069319808000.png" width="520" alt="a new irreducible 57-piece perfect Mondrian square">

*The new square with the fewest pieces: k = 57, side 14,572,069,319,808,000.*

| Highlight | k | Side N |
|---|---:|---|
| Fewest pieces | 57 | 14,572,069,319,808,000 |
| Smallest side | 69 | 20,238,985,166,400 |
| Fewest distinct primes in the side (6) | 110 | 7,708,572,748,800,000 = 2¹³·3⁵·5⁵·7²·11³·19 |

These are new examples, not records. The fewest pieces known is 24, and the smallest known side is 2,402,400; both
are from [platers/mondrian-problem](https://github.com/platers/mondrian-problem).

**How they were found.** We wrote an independent implementation of the "balance" search described by
platers/mondrian-problem (`perfect/Construction.md`). Vertical cut positions become nodes and rectangles become
edges, and two fragments, each with three exposed cut positions, are glued where their balances cancel. Their
published catalogue of 27 irreducible squares came from one run with a denominator cap of 10⁵, at most 80 pieces,
starting triples up to 70, and depth 22. We ran with a cap of 10⁷, up to 120 pieces, starting triples up to 200,
and depth 32 ([`tools/balance_explore.cpp`](tools/balance_explore.cpp)). Each candidate network is then turned into
an exact tiling through a planar embedding with face potentials ([`tools/balance_realize.py`](tools/balance_realize.py)).
The same pipeline rebuilds all 27 catalogue squares exactly.

**How they were verified.** Every one of the 127 squares:
- passes two independent exact-integer checkers, which use different algorithms. `tools/check_partition.py`
  checks grid coverage and overlaps; `tools/check_sweep.py` checks that each vertical slab stacks exactly from 0 to N.
  Both check equal areas and that no two tiles are congruent.
- passes two independent irreducibility tests (`tools/novelty.py`, `tools/irreducible2.py`).
- differs, up to rotation and reflection and by tile-shape set, from every tiling published in
  platers/mondrian-problem (all 46 tiling files, including the catalogue and the strip extensions) and in Ho Kim's
  repository, and from every other square here.

Platers' infinite irreducible family has 116H tiles, where H is a sufficiently large power of two, so it cannot
contain any of these piece counts.

## Independent check: the minimum is 24 pieces

We re-checked, with our own solver, that **no perfect Mondrian square has fewer than 24 rectangles**. Since a
24-piece one exists, the minimum is exactly 24. This result was first claimed by
[platers/mondrian-problem](https://github.com/platers/mondrian-problem). Our run is an independent reproduction,
not a new theorem.

- **Method.** We follow their reduction, re-derived in our own words. A tiling becomes a planar graph whose edges
  satisfy a balance equation. A smallest counterexample would be a 3-connected graph with k+1 edges, and plantri
  lists all such graphs. For every graph and every choice of distinguished edge, the solver finds all solutions mod
  a prime, lifts them to exact rationals, and checks them with exact integers.
- **Result.** We searched every k ≤ 23: 5.6 million graphs and 132 million edge choices. Every exact solution
  repeats a length, so none gives a perfect square. No case was left unresolved. The k = 23 run took 7 h 20 min
  on 4 cores.
- **Agreement with platers.** Graph and edge-choice counts match theirs exactly (as a total for k ≤ 19, and
  separately for each k from 20 to 23). The number of singular cases, which need a second prime, matches one of
  their recorded runs at each k from 20 to 23. Their solution lists for k ≤ 21 (1,863 solutions) match ours one
  for one.
- **Controls.** The solver recovers the exact cut positions of the known 24-, 25- and 26-piece squares.

What it depends on: plantri's enumeration being complete, the reduction argument, and one Lean-checked lemma from
platers (`Perfect.Rows.denominator`). Our solver code is independent of theirs. Write-up:
[`results/MINIMUM.md`](results/MINIMUM.md).

## Earlier results

1. **An independent check that no perfect partition uses 14 or fewer rectangles.** We generated every possible layout
   up to 14 pieces (414,499,438 layouts at k=14 alone, including layouts with 4-way crossings) and solved the
   equal-area equations exactly for each one. None has a solution with integer sides and no congruent pair.
   This is weaker than the k ≥ 24 check above. It uses a different method, though (floorplan enumeration rather
   than graphs), so it confirms the small cases a second way.
   The previously published bound was k ≥ 9 (Dalfó et al., arXiv 2007.09643).
   Details: [`results/LOWER_BOUND.md`](results/LOWER_BOUND.md).
2. **Up to 14 pieces, every equal-area tiling with rational sides is degenerate.** Ignore layouts where two pieces
   are forced to be congruent. Then each such tiling has a 4-way crossing that makes two pieces fit together into a
   rectangle, and those two pieces are congruent.
3. **Rediscovery, and an explanation of why it works.** Varying the staircase lengths in Ho Kim's 42-piece square
   independently rediscovers platers' 42-piece catalogue squares (sides 1,366,041,600, 213,102,489,600 and
   994,478,284,800) and their one-strip 43-piece extensions. Our certificates are in [`results/`](results/). Why the
   family is rational: every staircase band holds a whole number of pieces, and at those heights the cubic equation
   that closes the junction gadget degenerates to a linear one (`EFFORTS.md`, E001 and E003).
4. **A negative result for that family below 42 pieces.** We covered all start types and staircase lengths up to 12,
   with band heights restricted to whole numbers of pieces. Every rational solution has band counts with a1+b1 and
   a2+b2 in {19, 20, 21}, which forces k between 40 and 44, and the 40- and 41-piece solutions all contain congruent
   pairs. This covers one family under one restriction; it is not a general bound.

<img src="results/img/perfect_k42_9-10-5-3_cscc.png" width="420" alt="a 42-piece perfect Mondrian square (platers catalogue entry, rediscovered)">

## Verification

Every claimed partition was checked by two independent exact-integer checkers (Python bigints and C 128-bit).
The checks cover: equal areas, containment, no overlaps, full coverage, and all pairs non-congruent.
**Nothing here has been peer reviewed.** The lower bounds are computer proofs. They rely on the correctness of the
code, of FLINT's exact factorisation (k ≤ 14), and of plantri and GMP (k ≤ 23).

## Where things are

| Path | Contents |
|---|---|
| `results/new/` | **New irreducible squares**: certificates and `INDEX.md` |
| `tools/balance_explore.cpp`, `tools/balance_realize.py` | Balance search and exact realization (E006) |
| `tools/check_sweep.py`, `tools/irreducible2.py`, `tools/novelty.py` | Second checker, irreducibility tests, comparison with known tilings |
| `results/MINIMUM.md` | Independent check that the minimum is 24: reduction, completeness argument, validation, results |
| `tools/recip_solve.cpp`, `tools/recip_fast.cpp`, `tools/run_recip.sh` | Reference and fast solvers for the minimum check, and the plantri driver |
| `tools/seamgraph.py` | Converts a tiling to its graph (used for the positive controls) |
| `data/e007/` | Every exact solution found for k ≤ 23 (all repeat a length) |
| `results/LOWER_BOUND.md` | Lower-bound statement, completeness argument, table of runs |
| `results/perfect_k*.txt` | Integer certificates of the rediscovered squares (first line N, then `x0 y0 x1 y1` per rectangle) |
| `results/img/` | Renderings |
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

Minimum check (needs GMP and [plantri](https://users.cecs.anu.edu.au/~bdm/plantri/) 5.8, built as `tools/plantri`):

```sh
g++ -O3 -march=native -std=c++17 -o tools/recip_fast tools/recip_fast.cpp -lgmpxx -lgmp
SOLVER=recip_fast tools/run_recip.sh 22 4 data/e007/k22   # about 40 min on 4 cores; k = 23 about 7 h
```

The floorplan pipeline was validated against the known real-sided classification. It finds exactly one perfect real
7-piece square, with side value (8+√19)/15 as in Dalfó et al., and exactly two proper 8-piece squares.

## Sources and credits

**Prior work this builds on**
- **Ho Kim, [skyho0526/perfect-mondrian-partition](https://github.com/skyho0526/perfect-mondrian-partition)** (Apache-2.0,
  Dec 2026): the first perfect Mondrian partition (42 pieces, side 1,366,041,600). It was found by OpenAI GPT-6.3 Astra and
  formalised in Lean by GPT-6.1 Terra. `data/kim42.txt` is extracted from its `exampleRects`, and our 42/43-piece family
  is built on its layout.
- **[platers/mondrian-problem](https://github.com/platers/mondrian-problem)** (MIT, Dec 2026, developed with OpenAI GPT 6.3
  Astra / Codex): **the balance-search method our new squares come from** (we reimplemented it independently and ran
  it past their published bounds), and the 24-piece perfect square (side 4,435,200), the claimed bound k ≥ 24, results on prime divisors and
  smallest sides. It is also the source of **the reduction and the Lean lemma `Perfect.Rows.denominator` that our
  minimum check uses**, and of the recorded counts we compare against. We used it for context and comparison. We independently re-checked its certificates with our own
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
- **plantri**, by **G. Brinkmann and B. D. McKay**, *Fast generation of planar graphs*, MATCH Commun. Math. Comput.
  Chem. 58 (2007) 323–357 ([plantri](https://users.cecs.anu.edu.au/~bdm/plantri/)), generates the graphs for the
  minimum check. It is not redistributed here.
- Mosaic floorplans are counted by the Baxter numbers: **B. Yao, H. Chen, C.-K. Cheng, R. Graham**, *Floorplan
  representations: complexity and connections*, ACM TODAES 8 (2003). Our generator checks its totals against these numbers.
- Generation by deleting the top-left room follows **S. Nakano**, *Enumerating floorplans with n rooms* (ISAAC 2001).

**Software**
- [FLINT](https://flintlib.org) via [python-flint](https://github.com/flintlib/python-flint) (exact factorisation and
  resultants), [Pillow](https://python-pillow.org) (images), [GMP](https://gmplib.org) (exact lifting in the minimum check), GCC.

**This repository**
- The computations, code and write-up were produced by Claude (Anthropic), running in Claude Code under the
  direction of the repository owner. No human mathematician has reviewed them yet.

Work in progress: the current effort is a perfect square whose side has only 3 or 4 distinct prime factors (see `EFFORTS.md`, E005).
