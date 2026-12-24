# A sharper upper bound for the planar Euclidean minimum spanning tree constant

Manan Gupta, 24 December 2026

Status: computer-assisted and not peer reviewed. No one other than the author has replayed it yet. The proof uses the framework of [E],
which is itself an unrefereed preprint: if that framework had a gap, this bound would have it too.

## Summary

Let L_n be the length of a minimum spanning tree of n independent uniform points in the unit square,
with Euclidean edge lengths. Then L_n / sqrt(n) converges to a constant c. Gilbert showed c <= 1/sqrt(2).
Eriksson [E] recently proved 0.64205 < c < 0.66387. Simulations put c near 0.647 (our own estimate,
from five runs of two million points, is 0.64706 +- 0.00013).

We prove

    c <= 0.6595027.

The proof follows Eriksson's upper-bound method. One looks for evidence that a given point is not the
leftmost point of its component, by exposing disjoint regions of the plane one after another. We make that
search longer and keep better track of which regions are still unexposed. The bound comes from one fixed,
finite search, stored as a file. A short program replays it in integer arithmetic with all rounding upward.

Reading guide: section 1 reduces the problem to one local search. Section 2 defines the search. Section 3
proves that every examined region is still unexposed, which is where such arguments can break. Section 4
bounds the probe areas. Section 5 gives the recursion. Section 6 gives the integration. Section 7 covers the
rounding. Sections 8 to 12 cover the files, the results, the checks and how to reproduce them.

Notation. Section numbers "E2", "E5" and "E6" refer to sections of [E].

## 0. Credit, and what is new

The method is Eriksson's [E]. The following are taken from his paper and used as stated there,
not reproved here:
- (E2) c = integral over r > 0 of C(r), where C(r) is the limit of E K_n(r) / n.
- (E2) The local experiment: after fixing a sample point, rescaling lengths by r and putting t = r^2, the
  configuration in any fixed bounded window converges to a Poisson process of intensity t. For a sequential
  test whose next region is a fixed function of what has been exposed, the unexposed part keeps this law.
- (E5) C(r) is the limit of the probability that a fixed sample point is the leftmost point of its component.
- (E5) The shape of the search: the empty left half-disk of o, upward chains through right points, cells with
  absolute horizontal and incremental vertical index, "first occupied cell", left probes, the mesh constants
  N = 24, H = 288, the integer tables L_l and U_l, the strip-wise lower bound for probe areas, the recursion (10),
  the fine first row and the rule for the second move.
- (E5, E6) The observation that one fixed search order at every radius makes F a positive mixture of
  polynomials times Gaussians, and the Fourier bound for the trapezoid rule on such functions.

New here:
1. The chain may use relay points with 1 <= X < 2 (cells with horizontal index up to 2N - 1). These have no
   left probe but continue the chain.
2. Eight moves per side instead of five.
3. Freshness rules F1 and F2 below. Eriksson requires each cell of move m >= 3 to lie at least 1 above
   p_{m-2}. Here a cell only has to lie at least 1 above p_{m-3} (rule F1) and avoid the cells that move m-1
   actually exposed (rule F2). F2 is made checkable by a fixed priority order per point label, so the exposed
   set is a function of a four-index state.
4. A three-term probe barrier (p_{m-1}, p_{m-2} and everything older), instead of one term. On its own,
   in Eriksson's search, this changes 0.663863 to 0.662451 (floating point).
5. A quadrature step h = 1/32 (128 nodes) with its own error count, needed because the mixture now has
   higher degree and wider exponents.

## 1. Reduction to one local search

Let o be a fixed sample point. Rescale so that o = (0,0), the threshold is 1 and the limiting process is
Poisson of intensity t = r^2. Let D_o = {(x,y): x < 0, x^2 + y^2 <= 1}.

If any sample point lies in the component of o and has smaller x coordinate than o, then o is not leftmost.
A "search" below is a sequential test that, when it succeeds, exhibits such a point through a chain of
sample points with consecutive distances at most 1. So

  P(o is leftmost) <= P(D_o empty, upper search fails, lower search fails).

All regions the searches look at lie in the bounded window [-1, 2] x [-9, 9], so by (E2) the limit of the
left side, C(r), is at most the same probability for the Poisson process. The lower search is the mirror
image in the x axis of the upper search. Every region of the upper search lies in y >= 0 and every region of
the lower search in y <= 0 (shown in section 3), so after the whole upper search the lower half-plane outside
D_o is still unexposed. Hence

  C(r) <= F(r) := e^{-pi t / 2} W(t)^2,  t = r^2,                                             (1)

where W(t) is any upper bound, uniform over the outcome of D_o being empty, for the failure probability of
the upper search. Below W(t) is defined by a recursion.

## 2. Constants, meshes and the upper search

Constants: N = 24, S = 12, H = S N = 288, M = H^2, XN = 2N = 48, and the number of moves is 8 (moves 1 to 8).
h(u) = sqrt(1 - u^2) for 0 <= u <= 1 and h(u) = 0 for u > 1.
For integers l >= 0: L_l = floor(128 H h(l/H)) and U_l = ceil(128 H h(l/H)); both are 0 for l >= H.

The chain is p_0 = o, p_1, p_2, ... with coordinates (X_m, Y_m). Each new point is a sample point found in a
scanned cell; X_m >= 0 and Y_m >= Y_{m-1} always.

Labels.
- p_1 lies in a fine cell (i,j): i/H <= X_1 < (i+1)/H, j/H <= Y_1 < (j+1)/H. Its label is the coarse cell
  (floor(i/S), floor(j/S)) = (floor(N X_1), floor(N Y_1)).
- For m >= 2, p_m has label (floor(N X_m), floor(N (Y_m - Y_{m-1}))).
So a label (c,d) means: c/N <= X < (c+1)/N, and the rise over the previous chain point is in [d/N, (d+1)/N).

Cells. A cell (i,j) "of move m" (m >= 2), when the current point is p_{m-1}, is the region
  [i/N, (i+1)/N) x [Y_{m-1} + j/N, Y_{m-1} + (j+1)/N).
Fine cells of move 1 are [i/H, (i+1)/H) x [j/H, (j+1)/H).

Candidate lists.
- Move 1: R_1 = {(i,j): i, j >= 0, (i+1)^2 + (j+1)^2 <= H^2}.
- Move 2, from p_1 with label (c,d) (always c^2 + d^2 < N^2): R_2(c,d) = {(i,j): 0 <= i < XN, 0 <= j < N,
  (|c-i|+1)^2 + (j+1)^2 <= N^2, i^2 + (d+j)^2 >= N^2}.
- Move m >= 3, from p_{m-1} with label (c,d): K(c) = {(i,j): 0 <= i < XN, 0 <= j < N,
  (|c-i|+1)^2 + (j+1)^2 <= N^2}.

The search file fixes, once and for all, a permutation pi_1 of R_1, a permutation pi_2(c,d) of R_2(c,d) for
each label with c^2 + d^2 < N^2, and a permutation pi_O(c,d) of K(c) for each 0 <= c < XN, 0 <= d < N, used at
every move m >= 3. rank_m(a,b; i,r) denotes the position (from 0) of cell (i,r) in the permutation used by
move m from a point with label (a,b); it is +infinity if (i,r) is not in that list.

Rows. The row of a move is the sublist of its candidate list, in the same order, defined by:
- Move 1: all of R_1, in the order pi_1.
- Move 2: all of R_2(c,d), in the order pi_2(c,d).
- Move m >= 3, with (a,b) the label of p_{m-2} and (c,d) the label of p_{m-1}: the cells (i,j) of K(c), in the
  order pi_O(c,d), that satisfy
  - F1: b + d + j >= N;
  - F2: for both r = d + j and r = d + j + 1, rank_{m-1}(a,b; i,r) > rank_{m-1}(a,b; c,d).
  (For m = 3 the move m - 1 = 2 uses pi_2(a,b); for m >= 4 it uses pi_O(a,b).)

One move. Scan the row in order and stop at the first cell that contains a sample point. If none does, the
search fails. Otherwise select one point q of that cell (say the lowest); q becomes p_m. If X_q < 1, probe:
the probe region is P(q) = (disk(q) intersected with {x < 0}) minus D_o minus the earlier probe regions.
If P(q) contains a sample point, the search succeeds. After move 8 without success, the search fails.

Each selected point is a neighbour of the current one: a cell (i,j) in a row satisfies
(|c-i|+1)^2 + (j+1)^2 <= N^2 (fine version for move 1), so its points are within distance 1 of p_{m-1}.
A probe hit is a point with x < 0 within distance 1 of q, so a success shows that o is not leftmost.

## 3. Freshness: every region is unexposed when it is examined

Exposed regions before move m: D_o; the probe regions of earlier moves; and, for each earlier move k, the
cells of move k scanned before or at the occupied one. We show that every cell of the row of move m and the
probe region of move m are disjoint from all of these, up to boundaries (null sets).

(a) Right cells versus left regions: right cells have x >= 0; D_o and probes have x < 0.

(b) Probes versus earlier left regions: P(q) excludes them by definition. Its area is bounded below in
section 4.

(c) Upper versus lower search: every right cell has height >= Y_{m-1} >= 0. For a probe, q has X_q >= 0 and
Y_q >= 0. A point p = (-u, -v) with u > 0, v > 0 satisfies |p - q|^2 = (X_q + u)^2 + (Y_q + v)^2 >= u^2 + v^2
= |p|^2, so if it is within distance 1 of q it lies in D_o, which P(q) excludes. Hence P(q) lies in y >= 0.
The lower search is the mirror image.

(d) Move 1 cells lie in the closed unit disk around o, because (i+1)^2 + (j+1)^2 <= H^2.

(e) Move 2 cells lie outside the unit disk around o: a point of cell (i,j) has X >= i/N and
Y >= Y_1 + j/N >= (d + j)/N, so its squared distance from o is at least (i^2 + (d+j)^2)/N^2 >= 1.
So they avoid all move 1 cells.

(f) Move m >= 3. Every cell scanned by an earlier move k lies in disk(p_{k-1}) intersected with
{y >= Y_{k-1}}, so its height is at most Y_{k-1} + 1.
- Moves k <= m - 2: then Y_{k-1} <= Y_{m-3}. A cell (i,j) of move m has lowest height
  Y_{m-1} + j/N >= Y_{m-3} + (b + d + j)/N >= Y_{m-3} + 1 by F1, because Y_{m-2} - Y_{m-3} >= b/N and
  Y_{m-1} - Y_{m-2} >= d/N. (For m = 3, p_{m-3} = o and b = floor(N Y_1).)
- Move k = m - 1 scanned cells of the grid [i'/N, (i'+1)/N) x [Y_{m-2} + r/N, Y_{m-2} + (r+1)/N), in the order
  of its permutation, up to and including the occupied cell (c,d). So every cell it exposed has
  rank_{m-1}(a,b; .) <= rank_{m-1}(a,b; c,d). (Cells skipped by that move's own rules were not exposed;
  counting them is harmless.) The cell (i,j) of move m lies in column i and, because
  Y_{m-1} - Y_{m-2} is in [d/N, (d+1)/N), in heights [Y_{m-2} + (d+j)/N, Y_{m-2} + (d+j+2)/N). So it meets only
  the previous-grid cells (i, d+j) and (i, d+j+1), which F2 requires to be unexposed.

(g) Within one move the cells are distinct, and a cell is examined once.

Given the exposed history, the next region is a fixed function of it (the cell indices, the selected points
and the permutations). By the local experiment (E2), conditionally on the history its configuration is
Poisson of intensity t, independent of the past.

## 4. Lower bound for the probe area

Fix move m and a point q selected in cell (i,j) with i < N (if i >= N then X_q >= 1 and there is no probe).
Write u > 0 for the distance to the left of the y axis, and measure heights from Y_{m-1} (for move 1 from 0).

Barrier. The union of D_o and all earlier probes is contained in the union over k <= m-1 of
disk(p_k) intersected with {x < 0}. At abscissa -u that union lies below max over k of Y_k + h(u + X_k)
(with p_0 = o). Bound the terms:
- k = m-1: h(u + X_{m-1}) <= h(u + c/N);
- k = m-2: Y_{m-2} - Y_{m-1} + h(u + X_{m-2}) <= -d/N + h(u + a/N);
- k <= m-3 (and o): Y_k - Y_{m-1} + h(u + X_k) <= -(b + d)/N + h(u).
On the strip l/H <= u < (l+1)/H, h is largest at u = l/H, so (in units 1/(128 H)) the barrier is at most
  move m >= 3:  a_l = max(U_{l+S c}, U_{l+S a} - 128 S d, U_l - 128 S E),  E = min(b + d, N);
  move 2:       a_l = max(U_{l+S c}, U_l - 128 S d)     ((c,d) = label of p_1, o exactly at 0);
  move 1:       a_l = U_l.
Replacing b + d by min(b + d, N) only raises the third term. Every a_l is >= 0 since U >= 0.

Chord. q has X_q < (i+1)/N (move 1: (i+1)/H) and height >= j/N above p_{m-1} (move 1: >= j/H). On the strip,
disk(q) contains the vertical segment of half-length h(u + X_q) >= h((l+1)/H + (i+1)/N) >= b_l / (128 H) with
  b_l = L_{l + 1 + S(i+1)}   (move 1: L_{l + 1 + (i+1)}).
So the part of P(q) in the strip has length at least min(2 b_l, (128 S j + b_l - a_l)_+) / (128 H)
(move 1: 128 j instead of 128 S j). This is increasing in the rise and the half-length and decreasing in the
barrier, so the worst cases above are the right ones. Summing over strips of width 1/H:

  area(P(q)) >= f / M,   f = floor( (1/128) sum_{l=0}^{H-1} min(2 b_l, (128 S j + b_l - a_l)_+) ).        (2)

f depends on (a,b,c,d) and (i,j) only. It is an integer, and f <= 2M because P(q) lies in a 1 by 2 rectangle.

## 5. The recursion

Let delta = S^2 / M = 1/N^2 for coarse cells and 1/M for fine cells.
A state of move m >= 3 is (a,b,c,d) = (label of p_{m-2}, label of p_{m-1}); a state of move 2 is the label
(c,d) of p_1. Define V_9 = 1. For m = 8 down to 3 and each state with (c,d) in the list of move m-1 from
(a,b), let the row be (i_k, j_k), k = 0..n-1, with areas f_k from (2), and put

  V_m(a,b,c,d) = e^{-t n delta} + (1 - e^{-t delta}) sum_{k=0}^{n-1} e^{-t (k delta + f_k / M)} V_{m+1}(c,d,i_k,j_k).   (3)

V_2(c,d) is the same formula with the move 2 row, areas and V_3(c,d,i_k,j_k). Finally
W(t) = the same formula for the first row with delta = 1/M, the fine areas and V_2(parent of the fine cell).

Claim: conditionally on any exposed history that reaches move m in state sigma (and has not succeeded),
the probability that the search fails from move m on is at most V_m(sigma). Proof by backward induction.
For V_9 = 1 it is trivial. At move m the row cells are fresh (section 3), so the chance that the first k cells
are empty and cell k is occupied is e^{-t k delta}(1 - e^{-t delta}), and the chance that all n are empty is
e^{-t n delta}. Given that cell k is occupied and any point q of it is selected, P(q) is fresh, so the probe
fails with probability e^{-t area(P(q))} <= e^{-t f_k / M}. After that the new state is (c,d,i_k,j_k) and the
induction hypothesis applies to the extended history. No uniformity of the selected point is needed.
So P(upper search fails | D_o empty) <= W(t), and (1) holds.

## 6. One fixed search at all radii, and the quadrature

The permutations are fixed (read from the search file) and do not depend on t. Expanding
1 - e^{-t delta} = integral_0^delta t e^{-t z} dz in (3) shows that W(t) is a positive mixture, with weights
independent of t, of functions t^j e^{-t A} with 0 <= j <= 8. Each selected cell contributes exponent
k delta + z + f_k/M <= n_max delta + 2 and an empty row contributes n delta <= n_max delta, where n_max delta
is the largest row area. So F(r) = e^{-pi r^2/2} W(r^2)^2 is a positive mixture of g(r) = r^{2j} e^{-a r^2}
with 0 <= j <= 16 and pi/2 <= a <= A, where A = pi/2 + 2 (8 (rho + 2) + rho) and rho is the largest row area
over all moves (the program prints rho and A).

Also 0 <= W(t) <= 1: by backward induction every V_m <= 1, since dropping the probe factors in (3) leaves
e^{-t n delta} + (1 - e^{-t delta}) sum_k e^{-t k delta} = 1. Hence F(r) <= e^{-pi r^2/2}, used twice below.

Lemma (quadrature). Let h = 1/32 and T = h (1/2 + sum_{i=1}^{128} F(i h)). Then
  integral_0^infinity F(r) dr <= T + sqrt(2) Q + tail,
  Q = sum_{m >= 1} e^{-z_m} (1 + 2 z_m)^{16},  z_m = pi^2 m^2 / (h^2 A),
  tail = h sum_{i > 128} e^{-pi (i h)^2 / 2}.
Proof. For g(x) = x^{2j} e^{-a x^2} (even, Schwartz), Poisson summation gives
h sum_{k in Z} g(k h) = sum_{m in Z} g^(m/h), with g^(0) = J := integral_R g. Shifting the contour by
i pi xi / a gives |g^(xi)| <= e^{-z} integral (x^2 + z/a)^j e^{-a x^2} dx with z = pi^2 xi^2 / a. Expanding and
using integral x^{2l} e^{-a x^2} = J_0 (2l-1)!!/(2a)^l shows this is at most J e^{-z} (1 + 2z)^j (the l-th
term is C(j,l) (2z)^{j-l} (2l-1)!!/(2j-1)!! times J). For z > j, e^{-z}(1+2z)^j decreases in z (its log has
derivative -1 + 2j/(1+2z) < 0), and it increases in j. With a <= A and j <= 16 the bound at xi = m/h is at
most J e^{-z_m}(1 + 2 z_m)^{16}, since z_m is about 170 m^2. So |h sum_Z g(kh) - J| <= 2 J Q.
To bound Q: the ratio of the (m+1)-th to the m-th term is at most e^{-3 z_1} 4^{16} < 1/2, so Q is at most
twice its first term; the program adds the first five terms and doubles. Halving
(g is even and F(0) = 1) gives |h (g(0)/2 + sum_{k>=1} g(kh)) - integral_0^inf g| <= 2 Q integral_0^inf g.
Summing over the mixture and using integral_0^inf F <= integral_0^inf e^{-pi r^2/2} dr = 1/sqrt(2) gives
the error sqrt(2) Q. Dropping the terms i > 128 needs the tail, since F(r) <= e^{-pi r^2/2}.

Theorem. c <= T + sqrt(2) Q + tail, with T computed from upward-rounded values of F at
the 128 nodes r = i/32.

## 7. Certified evaluation (directed rounding)

All exponents in (3) are integer multiples of t/M: k delta + f/M = (S^2 k + f)/M for coarse cells and
(k + f)/M for fine cells. For each node t_i = i^2/1024 the program
- computes rational bounds q_lo <= e^{-t_i/M} <= q_hi by the alternating Taylor series with exact rationals;
- builds upward-rounded tables of q_hi^n and downward-rounded q_lo^{S^2} and q_lo, so that
  e^{-t n/M} <= P_hi(n) and 1 - e^{-t delta} <= 1 - (lower bound of e^{-t delta});
- evaluates (3) in unsigned fixed point with 62 fractional bits, rounding every product and sum up;
- bounds e^{-pi t/2} above by 1 / (sum_{k <= K} (pi_lo t/2)^k / k!) with pi_lo = 3141592653/10^9 < pi;
- squares W up, multiplies up, and sums T, Q and tail with upward rounding (Q and tail by explicit
  geometric majorants).
Integer areas f use exact integer square roots for L and U. A second program can replay the search file:
it only needs this document, the file and its SHA-256.
The final sum T is formed exactly in rational arithmetic from the 128 upward-rounded values of F.

## 8. The search file

`search.txt.gz` holds the search. Its SHA-256 (uncompressed `search.txt`) is
be68d1fbba9b968fd6dc980cb23f03615fddad541b26f59d4163285ae41d7ae7

Format (plain text, integers separated by spaces):
- Line 1: `SEARCH v1 N 24 S 12 XN 48 MOVES 8`.
- Line 2: `F1 n` followed by n = 64841 fine cells in the order pi_1, cell (i,j) written as i*H + j.
- Then lines `L m1 m2 c d n` followed by n cells written as i*N + j: the permutation used at every move
  m1 <= m <= m2 from a point with label (c,d). The file has `L 2 2 c d` for each label with c^2 + d^2 < N^2
  whose list R_2(c,d) is non-empty, and `L 3 8 c d` for every 0 <= c < 48, 0 <= d < 24 (pi_O).

A checker must verify that each list is a permutation of the candidate set defined in section 2; the
replay program does this and rejects the file otherwise. How the orders were chosen does not matter for
validity. (They were: pi_O(c,d) and pi_2(c,d) by decreasing probe area f, computed with the barrier
max(U_{l+Sc}, U_l - 128 S d), ties by increasing i*N + j; pi_1 by increasing e^{-f/M} V_2 at t = 1 in floating
point, ties by (i,j).)

`search_eriksson.txt.gz` holds Eriksson's own five-move search in the same format: his rows and his rule for
the orders, as described in E5 and E6. It is only used as a check.

## 9. Result

The replay evaluates W at the 128 nodes r = i/32. The search has 1,634,338,164 row entries in total, and the
longest row has 825 coarse cells. So rho = 825/576 = 1.432292, A = 59.352 and z_1 = 170.28. Then

    T = 0.659502672685,  Q <= 3.2e-33,  tail <= 4.9e-12,  so  c <= 0.6595027.

For comparison, Eriksson's bound is 0.66387. With the same method the gain comes from the five new items in
section 0. In floating point the steps contribute as follows (all with one order fixed at t = 1):

| search | bound |
|---|---|
| Eriksson's search, reproduced | 0.663863 |
| plus the three-term probe barrier | 0.662451 |
| plus relays to x < 2, eight moves, rule F1, and the whole disk of p_{m-2} excluded | 0.660281 |
| plus rule F2 (exact memory of the previous scan) | 0.659503 |

## 10. Checks

1. Eriksson's search replayed by the same program, at his 64 nodes r = i/16, gives W_i that are between
   0.4e-12 and 1.1e-11 below his published values w_i. For example, at i = 16 the replay gives
   0.8673981763534 and his table gives 0.8673981763641. His tables round each power up at 1e-16, and the
   error compounds over long chains of powers. With his quadrature (h = 1/16) the replayed values give
   0.66386318, below his stated bound 0.66387.
2. An independent floating-point implementation of the same search agrees with the certified W to within
   4e-12 at the nodes r = i/16.
3. The frozen search itself was simulated on Poisson points (100,000 samples per radius, conditioned on D_o
   being empty). Its failure rate must be below the certified W, and it is:

   | r | certified W | simulated failure rate |
   |---|---|---|
   | 0.75 | 0.95413 | 0.95208 +- 0.00068 |
   | 1.00 | 0.85037 | 0.84242 +- 0.00115 |
   | 1.25 | 0.65479 | 0.64284 +- 0.00152 |

   The gaps, 0.002 to 0.012, are the expected loss from the cell discretisation.
4. The replay rejects a search file whose lists are not permutations of the candidate sets.
5. A second program (`checker2/`), written separately from sections 2 to 7 of this note and sharing no code with
   `replay.cpp`, replays the search file at all 128 nodes with 60-bit upward-rounded arithmetic. It gives
   T = 0.659502672685 and c <= 0.6595026727. The 128 values of W agree with the first program to 8e-14.
6. The freshness rules and the probe-area bound (2) were tested by brute force on random chains and random labels,
   including the corner cases c >= N, a >= N and b + d >= N. No scanned cell met an exposed region, and no probe
   area was below its bound.

## 11. Open checks

- This note has not been peer reviewed, and no outside person has replayed the computation.
- The statements taken from [E] (listed in section 0) are used as given there.

## 12. Reproducing the computation

Requirements: a C++ compiler (g++ or clang, including Apple clang on macOS) and Python 3. The simulation
also needs numpy. OpenMP is used if the compiler supports it; otherwise the replay runs on one core.

    sh run.sh eriksson   # Eriksson's search, 64 nodes: about 2 seconds
    sh run.sh quick      # new search at 3 of the 128 nodes: about 3 to 4 minutes on one core
    sh run.sh full       # all 128 nodes and the bound: about 15 to 20 minutes on one core, 4 on four cores;
                         # needs about 3.5 GB of memory
    sh run.sh simulate   # simulation of the frozen search, 20,000 samples per radius: about 1 minute

    sh checker2/run.sh   # the second program at 3 nodes (`full` for all 128)

Each mode checks the files against SHA256SUMS first. The eriksson, quick and full modes then compare their
output byte for byte with the files in `expected/`. Expected final lines of `sh run.sh full`:

    nodes 128 h 1/32 rho 1.432292 A 59.3520 z1 170.28
    T = 0.659502672685  Q <= 3.196e-33  tail <= 4.884e-12
    c <= 0.659502672690  (rounded up: 6595027/10^7)

Files:
- `replay.cpp`: reads a search file and a node file, checks the lists, evaluates the recursion (3) with
  upward rounding, and prints W and F (scaled by 2^62) per node.
- `nodes.py`: exact rational bounds for e^{-t/M} and e^{-pi t/2} at the nodes.
- `bound.py`: the final sum T and the error terms Q and tail, in exact rational arithmetic.
- `simulate.py`: runs the frozen search on random points.
- `checker2/`: the second program (`sh checker2/run.sh quick` or `full`).
- `checksums.py`, `run.sh`, `SHA256SUMS`, `expected/`.

## References

[E] L. Eriksson, Two-sided bounds for the planar Euclidean minimum spanning tree constant, preprint,
22 December 2026, airr.science ARR-2026-136SKJ4K1M8V7AMG.

[G] E. N. Gilbert, Random minimal trees, J. SIAM 13 (1965), 376 to 387.
