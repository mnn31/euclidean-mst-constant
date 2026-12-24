# 109a lower bound, short range: Lemma 2' (a sharper one-sided bypass bound)

24 Dec 2026. This note replaces Lemma 2 of [Eri2026-109a] and keeps everything else in that paper.

**Note.** The results below are intermediate. The final bound c >= 0.6427576, which combines Lemma 2' with the C_3 and C_4 tails of `../ctail` (and does not use the star term of section 5), is stated in `../README.md`.

**Intermediate results (certified by both programs):**

    c >= 0.642467807  (program A; program B gives 0.642467905) with Eriksson's four tail columns, against his 0.642054033;
    c >= 0.642508     after also replacing his C_4 column by the star bound of section 5 (0.0000971122).

## 1. What is used from Eriksson's paper

All of these were checked in `../replay/REPLAY.md`:
- Section 2: formula (1) to (3), the local Poisson limit, and the sequential-exposure rule. That rule says the
  unexamined region keeps the Poisson law given what has been exposed, and it holds in any fixed bounded window.
- Section 3, the paragraph "From rejected edges to length", giving (4):

      int_0^R C(r) dr >= R - I,  I = pi int_0^R (R - s) s e^{-lambda s^2} (1 - beta(s^2))^2 ds.

  The argument uses only that beta(s^2) is at most the probability that the one-sided bypass search succeeds,
  given the empty lens. A one-sided bypass is a path (-1/2,0) - q - p - (1/2,0) or (-1/2,0) - q - z - p - (1/2,0),
  with all edges shorter than 1 and all points in the upper half-plane. The squaring uses the independence of
  the two half-planes. We use a step function for beta in place of his B(t).
- Section 4: his tail columns C_1, C_2, C_3 on [R, 12/5] (certified sums 23092160, 9707574, 4547545 in units of
  1e-10), the bound g(x) = 2x - x^3/12 on the added area, and the spanning-tree union bound.
- The constants pi- = 3.1415926535 < pi < 3.1415926536 and lambda > l = 1.228369.

## 2. Setting

Normalise the edge to (-1/2,0), (1/2,0), with t = s^2. Put:
- D-, D+: the unit disks about the two endpoints;
- P = D+ \ D-, Q = D- \ D+, Z = complement of (D- u D+), all in the upper half-plane.

Given the empty lens, the points in P, Q and Z are independent Poisson processes of intensity t. We use only Z
inside the window [-3,3] x [0,2].

Integer grid: the unit is 1/N with N = 1280. Every cell below is a closed square with integer corners. "Surely
within 1 of X" means that the largest squared distance is at most N^2, and "surely at distance >= 1 from X" means
that the smallest squared distance is at least N^2. Both tests are exact integer arithmetic.
- Fine P cells c: Eriksson's P_n (n = 1280), with his count f_c. f_c is the number of mirrored fine Q cells that
  are surely within 1 of all of c. His totals M2 = 156557034408 and |P_n| = 1564729 are reproduced.
- Coarse parents C (mesh m = 128): C is the square of side 10 units containing c.
- Q cells (mesh 256): surely in D-, surely at distance >= 1 from (1/2,0), and y >= 0. There are 62178.
- Z cells w (mesh 256): surely at distance >= 1 from both endpoints, and y >= 0. There are 620142.
- For a parent C, the bridge cells are the w surely within 1 of all of C. For each of them,

      k(C,w) = # Q cells surely within 1 of all of w and surely at distance >= 1 from all of C,

  rounded down to a multiple of delta = 32.

**Disjointness.** The k(C,w) cells and the f_c cells are disjoint up to boundaries. The first lie outside B(p,1)
for every p in C, and the second lie inside B(p,1) for every p in c, a subset of C.

## 3. Lemma 2'

Order the fine P cells by (-f_c, i, j) with ranks r = 0, 1, ... (Eriksson's order). Write a = 1/N^2, aQ = aZ =
1/256^2. For each parent C, sort its bridge cells by decreasing k and group equal values as levels kappa_1 >
kappa_2 > ... with counts n_1, n_2, .... Let m_l = n_1 + ... + n_l, and put

    Phi_C(t) = sum_l e^{-t aZ m_{l-1}} (1 - e^{-t aZ n_l}) e^{-t aQ kappa_l} + e^{-t aZ m_last},

    UB(t) = sum_r e^{-t a r} (1 - e^{-t a}) e^{-t a f_r} Phi_{C(r)}(t) + e^{-t a |P_n|}.

**Lemma 2'.** Given the empty lens, the probability that no one-sided bypass exists is at most UB(t).

**Proof.**
1. **Choose p.** Expose the fine P cells in rank order and stop at the first occupied one, c (the probability of
   that is e^{-t a r}(1 - e^{-t a})). Let p be a point of P in c. If no cell is occupied, bound by 1.
2. **Choose z.** Z is independent of P. Expose the bridge cells of C(c) by decreasing level, and let M be the
   largest level of an occupied one (M = 0 if none is). Let z be a point of Z in a cell of level M.
   - All its cells lie within 1 of p, since p is in c, a subset of C.
   - P(M = kappa_l) = e^{-t aZ m_{l-1}}(1 - e^{-t aZ n_l}).
3. **No bypass means Q is empty on F u K.** If there is no bypass, Q has no point within distance 1 of p, nor
   within distance 1 of z (else q - p, or q - z - p, is a bypass). Hence Q has no point in F u K, where:
   - F is the union of the f_c fine cells, all within 1 of p;
   - K is the union of the k cells of z's cell, all within 1 of z.
4. **Count the area.** F and K are disjoint subsets of Q, of total area at least a f_c + aQ M.
5. **Use independence.** Q is independent of P and Z, so given the exposed P and Z the probability that Q
   avoids F u K is at most e^{-t(a f_c + aQ M)}.

Averaging over M gives Phi, and summing over c gives UB. The levels are rounded down, which only increases each
factor. QED.

**Monotonicity in t.** The bypass event is increasing in the point set. For t < t', a Poisson(t) process is a
thinning of a Poisson(t') process, so the true bypass probability increases with t. Therefore

    beta(s^2) := 1 - UB(s_k^2)  for s in [s_k, s_{k+1}),  s_k = k/1600,

is a valid choice in (4). The last piece ends at R = 113/100.

**Integral.** On each piece, int (R - s) s e^{-lambda s^2} ds is bounded above:
- program A replaces lambda by l and uses the alternating series of int_a^b (R - u) u^{2j+1} du, truncated after
  an even index (the terms decrease since l R^2 < 2);
- program B uses the closed form with erf in ball arithmetic.

Then I <= pi+ sum_k UB_k^2 W_k.

## 4. Certification

| step | program A | program B |
|---|---|---|
| tables | `tabA.c`: bitsets of Q cells, popcounts | `tabB.c`: per-row integer intervals, no bitsets |
| table check | the two binary tables are byte-identical (sha256 in `tables_sha256.txt`) | |
| UB(t_k) | `evA.c`: doubles with fesetround up/down, no libm; e^{-t a} enclosed by its Taylor polynomials, other exponentials as tabulated powers | `evB.c`: FLINT arb balls |
| I | `asmA.py`: exact rationals, pi+, l < lambda | in `evB.c`: arb erf |

Program A output (`asmA_K1600_out.txt`): **I <= 0.491323879610**, so

    c >= R - I + (23092160 + 9707574 + 4547545 + 569592)/1e10 = 0.642467807490.

For comparison, Eriksson has I <= 0.4917376541, and the float value of his B gives 0.49174.

**Where the gain comes from** (float, `nb.c`, `beta3.c`):
- At s = 1 the bypass bound is 0.06505, against Eriksson's 0.06143 and an exact one-sided probability of about
  0.0679 (Monte Carlo).
- His direct (3-edge) part is already near exact. The loss was in his bridge: one coarse J, and only the Z cells
  common to I and J.
- The single best z (the maximum of k) captures 99 % of the exact 4-edge event in Monte Carlo (`beta3.c`, V1).
- What remains is mesh loss: C 1/128, Q 1/256, Z 1/256.

## 5. C_4 star term (superseded by ../ctail)

C_4(r) = (1/4!) int J e^{-A} dx_2 dx_3 dx_4 (Eriksson (2), x_1 = 0). Let D be the set of vertices of maximum degree.
Then 1 = sum_v 1{v in D}/|D|, and relabelling (Eriksson's argument for C_3) gives

    int J e^{-A} = 4 int 1{0 in D}/|D| J e^{-A}.

**The star case.** Restricting to x_2, x_3, x_4 in the unit disk (origin of degree 3) and using his star tree
bound A <= t(pi + sum g(rho_i)) gives the weight 4/|D|, where Eriksson uses 1. Here |D| = 1 + #(leaves adjacent to
both other leaves).

**Its angular average.** Write a = alpha_23/(2 pi) etc., with alpha_ij = arccos((r_i^2 + r_j^2 - 1)/(2 r_i r_j)),
or 1/2 if r_i + r_j <= 1. Then

    W = 4 - 8(ab + ac + bc) + 3 T(a, b, c),

where T is the torus measure of {|x3| < a, |x4| < b, d(x3, x4) < c}, a sum of three shifted line integrals.
- 4/|D| decreases as edges are added, and alpha decreases in each radius. So W at a cell's lower radii is a lower
  bound on the cell.
- The radial weight factorises into J_i(t) = int rho e^{-t g(rho)} d rho over each coarse cell, bounded below by
  2000 fine bins with ceil(1000 g)/1000.

**Integration over r.** On [R, 12/5] in steps of 1/200, at the right end. As in Eriksson's C_4 column, r^6
e^{-(pi+G) r^2} decreases for r >= 1.13.

**Programs.** `c4/c4starA.py` (mpmath iv, closed-form T) and `c4/c4starB.py` (python-flint arb, T by exact
trapezoid over sorted breakpoints). With h = 80 coarse cells, both give:

    star C_4 tail >= 0.0000971122   (Eriksson's column: 0.0000569592).

With weight 1 and 1000 radial bins (h = 50), the same code reproduces his 0.0000569592 exactly. At 2000 bins it
gives 0.0000570843.
