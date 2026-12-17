# An independent computer proof that a perfect Mondrian square needs at least 24 rectangles

**Status: complete (E007, finished 2026-12-17).** Every tile count up to 23 was searched (for k ≤ 4 the vertex range is empty). No case was
left unresolved, and no solution with pairwise distinct lengths exists.

**Claim.** No perfect Mondrian partition of a square has fewer than 24 rectangles. A 24-piece one exists
(platers/mondrian-problem, side 4,435,200; it passes both of our exact checkers), so the minimum is exactly 24.

The claim was first made in [platers/mondrian-problem](https://github.com/platers/mondrian-problem)
(`perfect/search/Minimum.md`). Their proof is computer-assisted and has not been reviewed. This file gives an
**independent reproduction**:
- the reduction is re-derived and checked here, in our own words;
- the search runs on our own solver (`tools/recip_fast.cpp`, with `tools/recip_solve.cpp` as the reference);
- results are compared with every count and solution list they recorded.

We share two dependencies with them: the graph generator plantri 5.8 (B. McKay and G. Brinkmann), and one
Lean-checked lemma, `Perfect.Rows.denominator` in their `perfect/lean/Perfect.lean`.

## 1. From tilings to reciprocal networks

Consider a perfect tiling of the unit square by k rectangles of area 1/k. Take as vertices the maximal connected
horizontal seams, including the bottom side s and the top side t. Segments at the same height that overlap or
touch belong to one seam, so a seam runs straight through a four-way junction. Each tile gives an edge from its
bottom seam to its top seam. Then add a distinguished edge s–t in the outer face. The result is a plane graph.
Give each vertex its height x as potential. A tile of height h has width 1/(kh). At an interior seam, the total
width above equals the total width below, so

  Σ_{j ~ i} 1/(x_i − x_j) = 0  for every non-terminal vertex i  (ordinary edges only).

The tile heights are pairwise distinct: tiles with equal heights would have equal widths and be congruent.

Define the class **C_k**: connected plane graphs with terminals s, t joined by a distinguished edge and k ≥ 2
ordinary edges, rational potentials with x(s) = 0 and x(t) = 1, nonzero and pairwise distinct |differences| on
ordinary edges, and the balance equation at every non-terminal vertex. It suffices to show that C_k is empty for
k ≤ 23. Suppose not, and take the least such k and any G in C_k. Then:

1. **Monotone paths.** A non-terminal vertex has a nonzero sum of terms with both signs, so it has a neighbour
   above it and one below. An increasing walk can only stop at t, because a top at s would need a potential
   above 1 or below 0, which is impossible by the same argument. Hence every ordinary edge lies on a strictly
   increasing s–t path, and every interior potential lies in (0,1).
2. **Simple.** Parallel ordinary edges repeat a difference. An ordinary s–t edge has difference 1. Deleting it
   leaves a member of C_{k−1}, since the rest stays connected through monotone paths. With k−1 = 1, the only
   edge left would be another s–t edge, which repeats a difference. Either way this contradicts minimality.
3. **2-connected (with the distinguished edge).** If deleting a vertex v disconnects the graph, some component
   contains no terminal. A monotone path through it would have to enter and leave through v, which is
   impossible. An interior vertex of degree 2 forces x_i − a = b − x_i, a repeated difference.
4. **3-connected.** Suppose deleting {a, b} disconnects the graph. Take a component C with no terminal.
   Monotone paths through C enter at one of a, b and leave at the other, and always in the same direction,
   or else x(a) < x(b) < x(a). Keep the edges meeting C, add a distinguished edge a–b (drawable through the
   discarded part, which meets both a and b by step 3), and rescale x(a) = 0, x(b) = 1. This is a member of
   C_{k'} with 2 ≤ k' < k, which contradicts minimality.
5. **Dual.** Put current 1/(x_j − x_i) on each ordinary edge i → j and −k on the distinguished edge. Then
   Σ_i x_i · (net current at i) = (number of ordinary edges) = k, so the net current into t is k and out of
   s is −k. Every vertex balances, so the current defines face potentials. After dividing by k, the dual
   differences are 1/(k|Δx|), which are distinct, and the dual balance holds by telescoping. So the dual is
   also in C_k and also satisfies steps 1–4. Since V + V* = k + 3, one of G and G* has
   V ≤ ⌊(k+3)/2⌋. Simple planarity gives V ≥ ⌈(k+7)/3⌉.

Therefore it suffices to try every edge, as the distinguished edge, of every simple 3-connected planar graph
with k+1 edges and ⌈(k+7)/3⌉ ≤ V ≤ ⌊(k+3)/2⌋. Plantri generates these with `plantri -pa -e<k+1> <V>`.
One orientation of the distinguished edge suffices, because x ↦ 1 − x swaps s and t.

**The terminal identities** Σ_{j~s} 1/(x_s − x_j) = −k and Σ_{j~t} 1/(x_t − x_j) = k (from step 5) are used as
extra equations.

## 2. The integer grid (the one shared lemma)

`Perfect.Rows.denominator` (Lean-checked; no `sorry`, `admit` or new axioms in the repository) says the
following. Let integer tiles of area A lie in [0, n] in height, with the widths crossing every unit row summing
to n. Then n | k!·h for every tile height h. To apply it, take n a common denominator of all potentials and of
all widths 1/(k|Δx|). The widths crossing a horizontal level sum to 1, because the net current across any level
cut is k. So for F = k!, every X = F·x is an integer in [0, F], and every ordinary difference of X divides
F²/k, since the matching width at scale F is an integer. For a prime P > k every difference is therefore a unit
mod P, and the equations reduce mod P.

## 3. Search and completeness

For each graph and distinguished edge:
1. **Search mod P.** Enumerate every assignment of residues mod P (P the least prime above k) with x_s = 0,
   x_t = 1, adjacent residues distinct, and every balance equation (including the terminal identities) holding
   mod P. Propagation is exact: when a known vertex has one unknown neighbour, its equation determines that
   neighbour uniquely. Otherwise we branch over all P residues. No branch is pruned except by a violated
   congruence, so every rational solution appears among the residue solutions.
2. **Lift.** Lift each residue solution P-adically with the Jacobian of the V−2 interior equations, which is
   invertible mod P, until the modulus exceeds F. The lift is unique, so a rational solution with these
   residues equals it.
3. **Check exactly.** Read off X = F·x mod P^j in [0, F] and verify with exact integers: X(s) = 0, X(t) = F,
   differences nonzero and dividing F²/k, and all balance equations. Anything else is not a rational solution.
4. **Singular cases.** If any residue solution has a singular Jacobian, the whole edge choice is repeated at
   the next prime. An edge choice still singular at all 12 primes is reported UNRESOLVED.

An edge choice is excluded when every exact solution has a repeated |difference|. A perfect tiling with k
pieces would produce an exact solution with distinct differences, reported as `distinct=1`.

## 4. Validation

- **Positive controls.** The seam graphs of the known 24-, 25- and 26-piece squares are each solved. The solver
  recovers exactly the true potentials, flagged distinct, at the correct distinguished edge.
- **Agreement with the independent platers run, k ≤ 19.** Same totals: 45,976 graphs and 901,566 edge choices.
  The **618 repeated-length solutions are identical line for line** (`perfect/layouts/repeated.txt`).
- **Agreement at k = 20.** 72,405 graphs and 1,520,505 edge choices. The **374 repeated-length solutions are
  identical** to `perfect/search/hits20`, up to plantri's vertex labelling.
- **Agreement at k = 21.** 377,049 graphs and 8,295,078 edge choices. The **871 repeated-length solutions are
  identical** to `perfect/search/hits21`, compared as exact rationals. Their grid is 21!/20 and ours is 21!.
- **Agreement at k = 22 and 23.** Graph counts, edge-choice counts and singular-retry counts are identical to
  platers' recorded runs (`perfect/search/records.txt`, `run23.txt`): 822,788 / 18,924,124 / 290,575 at k = 22, and
  4,280,533 / 102,732,792 / 1,476,259 at k = 23. The k = 23 graph counts by vertex count, 233, 79,773, 1,263,032 and
  2,937,495 at V = 10..13, also match theirs. They did not publish the repeated-length solution lists for these k.
- **Fast solver regression.** The fast solver reproduces the reference solver's output exactly on k ≤ 19 and on
  a 281,400-choice sample at k = 23.

## 5. Results

| k | graphs | edge choices | exact solutions (all with repeated lengths) | distinct-length solutions | unresolved |
|---:|---:|---:|---:|---:|---:|
| 5–19 | 45,976 | 901,566 | 618 | **0** | 0 |
| 20 | 72,405 | 1,520,505 | 374 | **0** | 0 |
| 21 | 377,049 | 8,295,078 | 871 | **0** | 0 |
| 22 | 822,788 | 18,924,124 | 1,070 | **0** | 0 |
| 23 | 4,280,533 | 102,732,792 | 2,459 | **0** | 0 |

Run times on 4 cores: k = 22, 40 min; k = 23, 7 h 20 min (fast solver). At k = 23, 1,476,259 edge choices
hit a singular Jacobian at the first prime and were all resolved at a later prime.

**Conclusion.** C_k is empty for every k ≤ 23, so no perfect Mondrian square has fewer than 24 rectangles.
Together with the verified 24-piece square, **the minimum is exactly 24**. This reproduces the claim of
platers/mondrian-problem with an independently written solver. It is not a new theorem, and it is not peer
reviewed. It relies on our re-derivation of their reduction (section 1), on plantri's enumeration being
complete, and on the Lean lemma of section 2.

Logs: `logs/e007_*`. Solution lists: `data/e007/k*/sol.*.txt` (each line: `SOL V graph s t distinct X…`, X = k!·x).
