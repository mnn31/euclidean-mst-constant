# The planar Euclidean MST constant: the same search on a finer mesh

Manan Gupta, 25 December 2026

Status: computer-assisted, not peer reviewed.

## Summary

Let L_n be the length of a minimum spanning tree of n independent uniform points in the unit square. Then
L_n / sqrt(n) converges to a constant c. The note in the parent folder (../NOTE.md) proves c <= 0.6595027,
following Eriksson's method [E]. Here the same proof is run on a mesh twice as fine, and we get

    c <= 0.6573556.

Nothing in the proof changes. Only three constants change:

| | parent folder | this folder |
|---|---|---|
| N (coarse cells per unit length) | 24 | 48 |
| S (fine strips per coarse cell) | 12 | 6 |
| XN = 2N (columns of relay cells, x < 2) | 48 | 96 |
| H = S N (fine strips per unit length) | 288 | 288 (unchanged) |
| moves per side | 8 | 8 (unchanged) |

Two certified programs were run on this search, on all 128 nodes, both in integer arithmetic with every
rounding upward:

- `replay_m.cpp`, the parent's program with a faster loop order, gives T <= 0.657355568284 and c <= 0.657355568289.
- `check2/`, a second program written separately from the proof text, gives T <= 0.657355568236562 and
  c <= 0.657355568238 (it uses a sharper lower bound for pi and a sharper tail bound). It was run on a second
  machine.

At every node the two values of W agree to 4.7e-14. Both programs give c <= 0.6573556.

## 1. Why the proof carries over unchanged

Every statement of ../NOTE.md, sections 1 to 7, is written in terms of N, S, H = S N, M = H^2, XN and the
number of moves. The values N = 24, S = 12 appear only in the list of constants at the start of section 2
and in the final numbers. We checked each place where the mesh enters:

- **Section 2, cells and lists.** Labels are (floor(N X), floor(N rise)). The fine cell of p_1 has the
  label (floor(i/S), floor(j/S)), which needs H = S N; this holds. The candidate sets R_1, R_2(c,d) and
  K(c) are defined by integer inequalities in N and H, and every cell of a list is within distance 1 of
  every point of the current cell.
- **Section 3, freshness.** Items (d) and (e) use (i+1)^2 + (j+1)^2 <= H^2 and i^2 + (d+j)^2 >= N^2. Item (f)
  uses F1 (b + d + j >= N) and that a cell of move m meets only the cells (i, d+j) and (i, d+j+1) of the
  previous grid. Both hold for any N. The window [-1, 2] x [-9, 9] of section 1 needs X < 2, so XN = 2N, and
  8 moves.
- **Section 4, probe areas.** The barrier and chord use the tables U_l, L_l at the fine index l + S c and
  l + 1 + S (i+1), and the rise 128 S j in units 1/(128 H). These are the exact translations of c/N,
  (i+1)/N and j/N for any S with H = S N. f <= 2M still holds (largest f here: 99782 <= 2M = 165888).
- **Section 5, recursion.** delta = S^2 / M = 1/N^2 for coarse cells and 1/M for fine cells. All exponents
  are integer multiples of t/M.
- **Section 6, quadrature.** The constant A depends on the largest row area rho. Here the longest list has
  3463 coarse cells, so rho = 3463/2304 = 1.503038, A = 60.626 and z_1 = 166.70 (parent: 1.432292, 59.352,
  170.28). (The second program counts the longest row after the F1/F2 tests, 3462 cells, and gets
  A <= 60.618, z_1 >= 166.72. Either value is valid.) The bound on Q needs z_1 > 16 and the ratio e^{-3 z_1} 4^16 < 1/2. Both hold by a wide margin:
  Q <= 1.3e-31 (first program; 2.0e-32 with the second program's constants).
- **Section 7, rounding.** The node constants depend only on t and M, and M is unchanged.

The programs read N, S, XN and MOVES from the search file header. They check that every list in the file
is exactly the permutation of the candidate set that section 2 defines, and reject the file otherwise.

## 2. Why the bound improves

A step of the chain may only use cells that lie wholly within distance 1 of the whole current cell. On a
coarser mesh this wastes a rim of width about two cells. Simulation of an ideal 8-point chain (on random
points) puts the cost of this rim at about 0.0023 at N = 24 and about 0.0011 at N = 48. The certified gain,
0.0021, is larger than that estimate, because the finer cells also tighten the barrier and chord bounds of
section 4.

## 3. The search file and how it was made

`search.txt.gz` holds the search (header `SEARCH v1 N 48 S 6 XN 96 MOVES 8`, format as in ../NOTE.md
section 8). The SHA-256 of the uncompressed `search.txt` is

    a06d7fa31287970dccde29fca80ad707b1f26140b9848e9bfa75e6d9cc197430

It was made by `gen.cpp`, with the same rule as the parent search:
- pi_O(c,d) and pi_2(c,d) by decreasing probe area f, computed with the barrier max(U_{l+Sc}, U_l - 128 S d),
  ties by increasing i*N + j;
- pi_1 by increasing e^{-f/M} V_2 at t = 1 in floating point, ties by (i,j).

The orders do not affect validity: any permutations give a valid bound. Two checks on the generator:
- run with N = 24, S = 12, XN = 48, it rebuilds the parent search file byte for byte;
- run as below, it rebuilds this search file with the SHA-256 above.

## 4. Results

The first program, `replay_m.cpp`, is the parent's `replay.cpp` with one change: the loop nest of moves
3 to 8 is swapped (the previous label outer, for cache reuse), and the integer probe areas of formula (2) come
from an exact difference table instead of the direct strip sum. Each output value is the same sum in the
same order as before. About one state in 997 is compared with the direct sum (no mismatches). On the parent
search the program was run at three nodes (r = 0.75, 1, 1.25) and gives output identical to the parent's
expected file there.

| r | W, parent (N = 24) | W, this folder (N = 48) |
|---|---|---|
| 0.75 | 0.954132323 | 0.951987832 |
| 1 | 0.850372278 | 0.840632276 |
| 1.25 | 0.654794230 | 0.632427319 |
| 1.5 | 0.413544398 | 0.385640447 |

(Upper bounds on W from the first program, rounded to 9 digits.) The search has 117,048,770,931 row entries
over moves 3 to 8.
Then (expected/bound.txt)

    nodes 128 h 1/32 rho 1.503038 A 60.6255 z1 166.70
    T = 0.657355568284  Q <= 1.211e-31  tail <= 4.884e-12
    c <= 0.657355568289  (rounded up: 6573556/10^7)

The second program, `check2/`, was written separately from the proof text. It uses 51-bit fixed point with
exact row sums, its own node constants, a 20-digit lower bound for pi and a sharper tail bound. It gives

    W(r = 0.75) <= 0.951987832457679
    W(r = 1.00) <= 0.840632276488350
    W(r = 1.25) <= 0.632427319227624
    rho = 577/384, A <= 60.617672, z_1 >= 166.724895
    T    <= 0.657355568236562
    Q    <= 1.979e-32
    tail <= 7.815e-13
    c    <= T + sqrt(2) Q + tail <= 0.657355568237343
    c    <= 0.657355568238   (12 digits, rounded up)
    c    <= 0.6573556        (7 digits, rounded up)

At each of the 128 nodes the two values of W differ by at most 4.7e-14, with the second program lower each
time. That is the size of their different roundings. Both programs report the same number of row entries.

## 5. Consequence

The gain over the parent bound is 0.6595027 - 0.6573556 = 0.0021471.

For the planar Euclidean Steiner tree constant, the separate Steiner note proves beta_ST <= beta_MST - s*
with a certified s* >= 0.0040322076. With the bound here this gives beta_ST <= 0.6573556 - 0.0040322 = 0.6533234.
A second rule in that note's follow-up saves at least a further 0.0008771. With both,
beta_ST <= 0.6573556 - 0.0040322076 - 0.0008771 = 0.6524463 (rounded up).

## 6. Files and reproduction

See README.md.

## References

[E] L. Eriksson, Two-sided bounds for the planar Euclidean minimum spanning tree constant, preprint,
21 December 2026, airr.science ARR-2026-136SKJ4K1M8V7AMG.
