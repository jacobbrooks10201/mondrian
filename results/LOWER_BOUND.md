# Lower bound: no perfect Mondrian partition with few pieces (E002)

**Claim (computer-assisted, unrefereed).** For every k <= K_max (K_max is given in the table below,
with the logs), no square has a partition into k integer-sided, pairwise non-congruent rectangles
of equal area. Equivalently, every perfect Mondrian partition has at least K_max+1 pieces.
(Previous bound: k >= 9 for integer sides, Dalfó–Fiol–López–Martínez-Pérez, arXiv 2007.09643.)

## Reduction to finitely many exact algebraic problems

Scale the square to side 1, so every piece has area 1/k. An integer perfect partition of the N×N square is
the same as a partition of the unit square with rational corners, equal areas 1/k, and no
congruent pair (multiply by the common denominator).

1. **Every rectangulation is a (possibly degenerate) realisation of a mosaic floorplan.**
   A rectangulation may have 4-way (cross) junctions. Resolve every cross combinatorially by declaring
   one of the two lines through it to continue. That gives a generic rectangulation structure, i.e. a
   mosaic floorplan F (weak equivalence class). Its maximal segments get the coordinates of the original
   lines, so two distinct segments of F may share a coordinate. Each room of F is one of the original
   rectangles, and its area is (x_R - x_L)(y_T - y_B) in terms of the coordinates of its 4 bounding
   segments. So the original partition is a point of
   S(F) = { segment coordinates : every room has positive width and height and area 1/k }.
   Conversely, every rational point of S(F) for which the rooms are pairwise non-congruent is checked by
   an independent exact checker before it is reported (tools/check_partition.py, tools/check_partition.c).

2. **All mosaic floorplans are generated** (tools/gen.c, tools/floorplan.py). Every floorplan with k>=2
   rooms has a unique top-left room. Deleting it (slide its right side left if the junction at its
   bottom-right corner is ┬, otherwise slide its bottom side up) gives a unique parent with k-1 rooms.
   The generator applies the inverse insertions V_i and H_i, so it outputs each floorplan exactly once
   (children of one parent are pairwise distinct, and the parent is recovered by deletion). The totals
   equal the Baxter numbers B(k) (= number of mosaic floorplans, Yao–Chen–Cheng–Graham 2003) for every
   k run: 58202, 326240, 1882960, 11140560, 67329992, 414499438 for k=9..14. The Python and C
   implementations output identical sets at k=10.

3. **Filter F2 (sound).** If two rooms have the same left and right bounding segments, they have
   equal widths in every realisation. Equal area then forces equal heights, so they are congruent.
   The same holds for bottom/top. Floorplans with such a pair are discarded. This is the only pruning
   applied.

4. **Exact solution of S(F)** (tools/solve_fp.py). The 4 sides of the square are known. A room with 3
   known bounding segments determines the 4th exactly: x_R = x_L + (1/k)/(y_T - y_B), and so on. When
   no room can be used, one unknown segment becomes a free parameter t_i. Every coordinate becomes a
   rational function in Q(t_1..t_p). Each division is by a room side, which is positive at every point
   of S(F). So every point of S(F) is a common zero of the residual numerators (from the unused rooms),
   at which none of the side-length numerators vanishes. If a side length is identically zero, S(F) is
   empty.
   * p = 1: the t-values of S(F) are among the roots of g = gcd(residual numerators) in Z[t]. The rational
     roots come from the linear factors of the exact factorisation of g over Z (FLINT).
   * p >= 2: factor every residual into irreducibles over Q. V = union over choices of one factor per
     residual. Within a choice, the distinct irreducible factors are pairwise coprime, so the pairwise
     resultants with respect to the last variable are nonzero, and any common zero projects into their
     common zero set. Recurse, then back-substitute and take exact rational roots. A prefix point is
     discarded only when some side-length numerator vanishes identically over it (then every point over it
     has a zero side). If a component of positive dimension cannot be excluded this way, the floorplan
     is reported UNRESOLVED and never dropped.
   * Each candidate rational point is evaluated exactly. All widths and heights must be > 0, all areas
     must equal 1/k exactly, and then the non-congruence test is exact (sorted side pairs distinct).

5. **Validation of the pipeline against the literature (real-sided case).** The same propagation
   with real roots (tools/validate_real.py) finds, for the square: k=5: 0 and k=6: 0 perfect real
   partitions. k=7: exactly 1 up to symmetry (8 images), with a side (8+√19)/15 = 0.823926..., as in
   Dalfó et al. k=8: exactly 2 proper solutions plus 2 that are the k=7 solution with a 1/8 strip added. This
   matches "exactly two proper perfect partitions for k=8" (Dalfó et al.).

## Results

| k | mosaic floorplans (=B(k)) | after F2 | params p (count) | rational valid solutions (all with a congruent pair) | perfect | unresolved | log |
|---|---|---|---|---|---|---|---|
| 9 | 58202 | 392 | 1:372, 2:20 | 32 | 0 | 0 | logs/e002_k9-11 (run_file) |
| 10 | 326240 | 1562 | 1:1380, 2:182 | 70 | 0 | 0 | |
| 11 | 1882960 | 6346 | 1:5068, 2:1278 | 158 | 0 | 0 | logs/e002_k11.log |
| 12 | 11140560 | 26462 | 1:18444, 2:7986, 3:32 | 346 | 0 | 0 | logs/e002_k12.log |

| 13 | 67329992 | 112366 (14098 orbits) | 1:66232, 2:45470, 3:664 | 768 | 0 | 0 | logs/final_full_k13.log, logs/final_rep_k13.log |
| 14 | 414499438 | 485504 (60770 orbits) | (orbits) 1:29423, 2:30435, 3:912 | 235 orbits | 0 | 0 | logs/final_rep_k14.log |

Symmetry reduction (k>=13 runs on dihedral orbit representatives): the orbit sizes sum exactly to the F2 counts, and
for k=9..13 the floorplans with rational solutions in the full run equal the union of the representatives' orbits
(tools/symcheck.py).

**Conclusion: no perfect Mondrian partition of a square has <= 14 pieces.**

**Structural by-product.** For every k <= 14, every rational equal-area realisation of an F2-surviving floorplan is
*degenerate*: it has at least one cross junction, and at least two pairs of pieces that together form a rectangle
(tools/nearmiss.py on the dumped solutions). So up to 14 pieces, rationality only arises from hidden guillotine leaves.

**Context.** github.com/platers/mondrian-problem (Dec 2026) claims the stronger bound k >= 24 (with a unique layout at 24),
from a plantri planar-graph enumeration with a modular exclusion test. Our computation is an independent confirmation
of their exclusions for k <= 14, by a different method: mosaic floorplans plus exact algebra over Q.

## What is NOT proven / caveats
- The proof is a computation. The code has not been independently re-implemented or reviewed by a human.
  The cross-checks are the Baxter counts, Python vs C generation, a second 2-parameter solver
  agreeing with the general solver on k<=11, and reproduction of the known real classification for k<=8.
- Correctness of FLINT's factorisation and resultants is assumed.
