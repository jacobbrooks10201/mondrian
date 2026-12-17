# EFFORTS — Perfect Mondrian Partition

Conventions: square side normalised to 1, every piece has area 1/k. A perfect partition = rational
solution of a layout's equal-area system with pairwise distinct side multisets.

Useful facts (proved inline, used as filters):
- F1. Equal areas: rectangles i,j are congruent  <=>  w_i=w_j or w_i=h_j. So in a perfect partition
  the 2k side lengths are pairwise distinct, except that a single square may repeat its own side.
- F2. Two rooms with the same (left,right) maximal segments, or the same (bottom,top) segments, have
  equal width (resp. height), so they are congruent. This includes every segment with exactly one room on
  each side, and so every guillotine leaf.
- F3. The equal-area system depends only on the weak equivalence class (mosaic floorplan), since
  each area is (x_r-x_l)(y_t-y_b) of its 4 maximal segments. Cross (4-way) junctions are degenerate
  realisations of a mosaic floorplan (two segments collinear), so they are covered by solving each
  mosaic floorplan and allowing equality in the strong order. The number of mosaic floorplans with k rooms
  is the Baxter number B(k): 1,2,6,22,92,422,2074,10754,58202,326240,1882960,11140560,...

---

## E001: Reproduce and reverse-engineer the k=42 solution
Target: A (baseline for the constructions).
Hypothesis: understanding the 42-piece construction shows which families might give smaller k.
Method: extract `exampleRects`. Check them with two independent exact checkers (Python bigint and
C __int128). Analyse the structure.
Time box: 30 min. Status: **done**.
Result:
- `data/kim42.txt`; `tools/check_partition.py` and `tools/check_partition.c` both report ALL CHECKS PASS
  (equal area 44430229831680000, inside the square, pairwise disjoint, total area N^2, every grid cell
  covered exactly once, all 42 shapes distinct).
- Structure (side 1): the layout is 4 staircases and 2 junction gadgets, plus a column and a strip that
  split the middle.
  * S1 (bottom, climbing): col 2 [0,1/11]x[0,11/42], strip 40, col 5, strip 36, col 11, strip 32, col 16 (7 pieces).
    Each column runs from its current y to y=11/42. Each strip runs from the column's edge to x=1.
  * S2 (middle-lower, descending from y=473/882): cols 1,4,8,15 and strips 38,35,31,29 (8 pieces).
  * Middle split: col 0 [0,1/22]x[11/42,11/14] and strip 41 (to x=1), at y in [473/882,55/98].
  * S3 (middle-upper, climbing): cols 7,12,17,22 and strips 37,33,30,26 (8 pieces).
  * S4 (top, descending): col 10 [0,1/9]x[11/14,1], strip 39, col 14, strip 34, col 19 (5 pieces).
  * G1 (S1 and S2 meet around y=11/42): pieces 23,27,9,21,3,18,25 (7 pieces, non-guillotine pinwheel).
  * G2 (S3 and S4 meet around y=11/14): pieces 24,28,13,6,20 (5 pieces).
- A staircase step is rational propagation: a column of height H has width (1/k)/H, and a strip of
  width W has height (1/k)/W. So the staircases are always rational and give k-many distinct shapes
  for free. The only algebraic constraints sit where the staircases close up in the gadgets. The
  hard parts are rationality at the gadget closure and avoiding congruent pairs.
- Band heights 11/42, 22/42, 9/42 (y=11/42 and y=11/14). Prime signature 2^10 3^2 5^2 7^2 11^2: it has
  5 primes, all of them repeated.
Next: E002 (exhaustive small-k), E003 (structured families for smaller k).

## E002: Exhaustive mosaic-floorplan enumeration with exact equal-area solving, k = 9, 10, 11, ...
Target: B (prove there is no perfect partition for k=9, 10, ...). It also covers A at small k, since any
rational, non-congruent solution found is a counterexample candidate.
Why critical path: this is the only route to a lower bound. It also finds every small solution that exists.
Method: generate all mosaic floorplans with k rooms (top-left-room insertion tree, checked against
the Baxter numbers). Filter with F2. Solve exactly by shooting: propagate rational functions in seed
parameters (a room with 3 known sides fixes its 4th). Residual numerators: univariate gives exact
rational roots (flint); multivariate gives resultants or a Gröbner basis. Every rational root is
checked for positivity and F1. Completeness: F3, plus the fact that every division in the shooting is by a
room side, which is positive in any valid solution.
Time box: 3 h for k=9,10. Kill if the exact solve averages more than 50 ms per floorplan at k=11
with no route to C.
Status: active.

## E003: Band-template constructions (staircases + gadgets) for k < 42 or smaller N
Target: A (a perfect partition with k<42, a smaller N, or a new prime signature).
Mechanism (found in E001-continued, scratch/k42_r3.py): the k=42 floorplan needs only 2 shooting
parameters (y1 = bottom band height, and t = one segment in gadget G1). With y1 symbolic, room 3's closure is
cubic in t, and its t^3 coefficient factors as y^3 (7y-1)^3 (21y-2)^3 (21y-1)^3 (14y-3)(42y-11). At
y1=11/42 (the band holds exactly 11 pieces) the closure degenerates to the linear 363t-235, and the G2 residuals
vanish at the same t. G1 covers exactly 4+3 = 7 pieces' worth of area across the band line. So: **bands holding a
whole number of pieces make the gadget closure degenerate to linear, and that gives rationality.**
Hypothesis: smaller band templates (2–3 bands, short staircases, small gadgets) reach rational
non-degenerate solutions for 16 <= k < 42.
Method: tools/bands.py builds floorplans = gadget G (any mosaic floorplan of g rooms with an interior horizontal
segment hY that touches G's left side, i.e. the band line) + a bottom staircase (alternating col/strip, length nb)
+ a top staircase (length nt). Solve each exactly with solve_fp, keep the rational non-congruent ones, and verify
them with the checkers.
Time box: 2 h. Kill criterion: no non-degenerate rational solution (even a congruent one) in the 2-band family
for g<=7, nb,nt<=8.
Status: active.
Results so far:
- v1 (tools/bands.py, 2-band square templates, gadget <= 7 rooms, staircases <= 10, k <= 27): 11213 floorplans,
  307 rational solutions, ALL degenerate (cross + 2-room-rectangle leaves), 0 perfect. logs/e003_bands_g7_s10.log. (negative)
- v2 (tools/k42_family.py, tools/k42_scan.py): 42 core (G1, G2, col0, strip41) + 4 staircases of arbitrary length;
  integer-band test y1=m/k with exact univariate closure. Validated: rebuilds the 42 floorplan exactly (deletion
  code) and recovers its solution. Scan with lengths <= 10 and the 42's start types (14641 variants): 24 rational hits,
  **9 perfect partitions, all verified by both checkers** (results/perfect_k*.txt):
    k=42: 7-8-7-5 (= the original), 5-6-9-7 (a new layout with the same 42 piece shapes and the same N),
          9-10-5-3 (N=213102489600)
    k=43: 5-6-9-8, 6-6-9-7, 7-8-7-6, 8-8-7-5 (N=4195699200 = 2^9 3^2 5^2 7 11^2 43), 9-10-5-4, 10-10-5-3 (N=218176358400)
  Near misses at k=40, 41: they have 3 forced congruent pairs (a middle staircase ending in a strip, which then has the
  same width as strip 41) or 21 pairs (a mirror-symmetric solution).
- v2b: all 16 start-type combinations, lengths <= 12, k <= 41 (286256 variants, F2-prefiltered): running
  (logs/e003_k42scan_all_k41.log).

## E004: Push E002 to k=14,15,16 (symmetry-reduced)
Target: B.
Method: C generator with dihedral canonical forms (SYMRED=1 tools/gen K). Validated: orbit sizes sum to the F2
counts (k<=13), and for k=9..12 the full-run floorplans with rational solutions = the union of the rep orbits (tools/symcheck.py).
Time box: k=14 ~10 min, k=15 ~1 h, k=16 overnight-scale (decide after k=15 timing).
Status: active (k=15 reps generating; k=14 rep run queued in tools/final_runs.sh).

## E005: Perfect square with a side having only 3 or 4 distinct primes (omega(N) <= 4)
Target: A (new prime signature; the user's choice, 2026-12-16). Context: platers/mondrian-problem proves omega(N) >= 3 (and gives
minimum Omega counts), but all known examples have omega >= 5 (24 pieces: 2^8 3^2 5^2 7 11; 26 pieces: omega 6).
Why plausible: in a staircase inside a band holding m pieces, the denominators run through m, m-1, m-2, ..., so band
counts <= 10 keep {2,3,5,7}, and k itself must be 7-smooth (N^2/k is an integer).
Method: tools/arms.py detects staircase arms in any solved layout (8 orientations), rebuilds them with new lengths, forces
the base layout's whole-piece levels as seeds (m/k), and solves the remaining variable exactly. Every hit is reported with N and omega(N);
candidates go to both checkers. Bases: platers 24/25a/26/30/39 and the 42.
Time box: 3 h. Kill criterion: no hit with omega <= 4 after scanning every base with lengths within +-4 of the base,
plus an analysis of which primes are forced.
Status: active.

---

## PROGRESS LOG
- 2026-12-16 17:55: E001 done. The solution verifies with 2 independent checkers, and its structure is decoded
  (4 staircases + 2 gadgets). Literature check: the real-sided minimum is k=7 (unique) and k=8 has 2 solutions, all
  irrational, so integer k>=9 (Dalfó et al.). No newer perfect-partition paper beyond the repo. E002 started.
- 2026-12-16 18:15 [self-check 1]: E002 is on the critical path and ahead of its time box. Floorplan generator
  (Python and C) matches the Baxter numbers for k<=13 (C) / k<=10 (Python), with identical F2-survivor sets at k=10.
  The solver reproduces Dalfó et al.'s real classification exactly (k=5,6: 0; k=7: 1 unique; k=8: 2
  proper + 2 strip-extended). k=9,10,11,12 come out exhaustively NEGATIVE (0 perfect, 0 unresolved). k=13 is
  running. Next: k=14,15 runs, and a near-miss analysis to steer E003.
- 2026-12-16 18:11 [self-check 2]: E002 still advancing. k=13 is negative (112366 floorplans, 768 rational solutions, 0 perfect).
  The 12 POSDIM flags were degenerate loci, now handled rigorously (side numerator vanishes identically).
  Added a dihedral symmetry reduction (C, deletion codes). Orbit sizes sum exactly to the F2 counts for k<=13, and the
  deletion codes are pairwise distinct for k<=11 (generator injective). Found a python-flint factor() OverflowError at
  k=14 and worked around it soundly. Killed the unreduced k=14 run (old code). Final reruns are in progress (tools/final_runs.sh).
  The k=42 algebra job hits its 10-min timeout: if it fails, analyse the gadgets locally instead (E003).
- 2026-12-16 18:23 [self-check 3]: E002 final-code runs are clean for k=9..13 (full and symmetry-reduced, 0 perfect,
  0 unresolved). Symmetry reduction cross-checked (symcheck EQUAL, k=9..13). EVERY rational equal-area solution for
  k<=13 is degenerate: >=1 cross junction and >=2 two-room-rectangle leaves. Key E001 insight: the 42's rationality comes
  from integer-piece bands (y1=11/42), which degenerate the gadget's cubic closure to linear.
  E003 2-band search (g<=7, staircases<=10, 11213 candidates) is running: so far only degenerate rational solutions.
  k=15 reps generated (266389 orbits).
- 2026-12-16 18:34 [self-check 4]: E003 v2 BREAKTHROUGH on the critical path: the staircase-length family around the 42 core
  plus the integer-band test gives 9 verified perfect partitions (k=42 x3, k=43 x6) with new N (e.g. 4195699200,
  213102489600, 218176358400) and new prime signatures. None has k<42 or smaller N yet. E003 v1 (2-band) is killed: exhaustive
  negative for g<=7, so 2 units joined by col0+strip41 seem essential. Now running the all-starts scan for k<=41. E004 k=14 reps
  (60770 orbits) running.
- 2026-12-16 18:43: E003 v2b DONE (negative): all 16 start types, lengths <= 12, k <= 41: 286256 variants, 246350 killed by F2,
  39906 solved, 0 rational hits, 0 perfect (753 s). Empirical rule from the 24 hits of the first scan: a rational hit needs
  a1+b1 in {19,20,21} and a2+b2 in {19,20,21}, so k = 2+(a1+b1)+(a2+b2) is in 40..44 for this core. The k=40/41 hits all carry
  either forced F2 congruences (a middle staircase ends in a strip of the same width as strip 41) or a mirror symmetry
  (a2=b1-ish, 21 pairs). Conclusion: the 42 core cannot give k<42 (within lengths <= 12 and y1 = m/k). Next: other gadgets/cores.
  Renderings of all perfect partitions: results/img/*.png (tools/render.py).
- 2026-12-16 18:47 [self-check 5] EXTERNAL DEVELOPMENT: github.com/platers/mondrian-problem (README dated 2026-12-13)
  claims (i) a perfect partition with k=24, N=4,435,200, (ii) one at k=26 with N=2,402,400, (iii) every k>=24, (iv) minimality
  k>=24 and uniqueness at 24 by a plantri graph search with a modular exclusion (outside Lean). I independently verified their
  certificates solution24/25a/25b/26/30/39/inset25 with BOTH of our checkers (data/platers/*.txt): ALL PASS.
  => Our A-results (k=42/43 variants) and our B-bound are SUPERSEDED as records. Our E002 bound is an independent
  confirmation, by a different method (Baxter floorplans + exact algebra), of their exclusions for k<=14:
  final_rep_k14: 60770 orbits, 235 rational solutions, 0 perfect, 0 unresolved (1147 s). So k>=15 holds by our method.
  Their stated open problem: the least perfect side, somewhere in [5040, 2402400]; side 5040 is open only for k=42.
  Pending: redirect the efforts (the user decides).

[2026-12-16] CORRECTION (novelty). The 42/43-piece squares from the E003 v2 family are NOT new. All 42-piece hits
(sides 1,366,041,600 / 213,102,489,600 / 994,478,284,800) match entries of platers/mondrian-problem
perfect/catalogue/irreducible.json exactly, up to D4 (committed 2026-12-13). Every 43-piece hit is a 42-piece entry
plus one full-side strip (catalogue/bases.csv lists 4,195,699,200). The prior-work check had looked at assembly/bases.csv
and missed catalogue/. An external reviewer caught it; confirmed by a D4-normalised comparison. README corrected.
E005 so far: the arm-length scans (24 base ±3, 25a base ±3, 42 family all starts k=42..46, lengths ≤12) found only
known squares, all with ω ≥ 5. Platers' 20 base sides and 27 catalogue entries all have ω ≥ 5 and contain 7·11,
so ω ≤ 4 is still open as far as we can tell. Lesson: before claiming novelty, compare D4-normalised against every
tiling file in the competing repos.

## E006 — balance-search extension (2026-12-16) — 127 NEW irreducible perfect squares
Independent implementation (tools/balance_explore.cpp) of the balance search described in platers/mondrian-problem
perfect/Construction.md + catalogue/README.md. Validation: the realizer (tools/balance_realize.py) rebuilds all 27
catalogue traces exactly. platers' documented run is cap 1e5, limit 80, seeds 70, depth 22 (10 s here).
Runs: 20k/80/40/22, 100k/80/70/22 (only known + reducible), 1M/100/100/26 (41 new irreducible),
10M/120/200/32 (1,280 candidates -> 127 new irreducible, 76 new reducible, 6 no board, 5 not perfect).
Verification of all 127: check_partition.py and check_sweep.py (independent algorithms; C checker overflows here),
novelty.irreducible and irreducible2 (independent), D4 + tile-set comparison with all 46 platers tiling files +
Kim + ours, pairwise dedup. 39 tile counts have no previously published irreducible example. Not records
(min k 57, min N 20,238,985,166,400, min omega 6). Logs: logs/e006_*.

## E007 — independent proof that the minimum is 24 (started 2026-12-16)
Reduction of platers (Layouts.md) re-derived in results/MINIMUM.md; it relies on plantri 5.8 and the Lean lemma
Perfect.Rows.denominator (statement read, no sorry). Own solver tools/recip_solve.cpp (reference) and
tools/recip_fast.cpp (bitmask/table, identical output). A sign bug in forced propagation (x_u = x_i + 1/need)
was caught by the positive control (24-piece seam graph gave 0 solutions) and fixed before any run was used.
Validation: positive controls 24/25/26 recover the true potentials; k<=19 618 repeated solutions identical to
platers repeated.txt; k=20 374 identical to hits20; k=21 871 identical to hits21 (exact rationals).
Results so far: k = 5..21 no solution with distinct lengths, 0 unresolved. k=22, 23 running (fast solver).
k=22 done 2392s: 822,788 graphs, 18,924,124 choices, 1070 repeated, 0 distinct, 0 unresolved (matches platers graph/choice counts)
k=23 done 26418s (2026-12-17 05:08): 4,280,533 graphs, 102,732,792 choices, 2,459 repeated, 0 distinct, 0 unresolved,
1,476,259 singular retries. Graph counts per V (233/79,773/1,263,032/2,937,495), choice counts and singular counts all
identical to platers run23.txt (k=22 singular 290,575 identical to records.txt too).
RESULT E007: independent reproduction of minimum k = 24 (C_k empty for k <= 23). Not a new theorem; not reviewed.
Shared dependencies: plantri 5.8, Lean lemma Perfect.Rows.denominator, platers' reduction (re-derived). Write-up: results/MINIMUM.md.
