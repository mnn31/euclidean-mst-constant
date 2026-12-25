# 109a lower bound, short range: Lemma 2' (a sharper one-sided bypass bound)

24 Dec 2026. This note replaces Lemma 2 of [Eri2026-109a] and keeps everything else in that paper.

**Result (certified by both programs):**

    c >= 0.642467806  (program A version 2; program B gives 0.642467905) with Eriksson's four tail columns, against his 0.642054033;
    c >= 0.6425079    after also replacing his C_4 column by the star bound of section 5 (0.0000971122); superseded by CTAIL.
    c >= 0.6433831    5-edge bypasses (section 6) with the checkpoint 2 tails (the certified T_3 and T_4 of ../ctail in place of his C_3 and C_4;
                      the star term of section 5 is then not used). Program A gives 0.643383143, program B 0.643383241.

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
factor. Points at distance exactly 1, or on a cell boundary, occur with probability 0, so the closed-cell tests
with <= and >= lose nothing. QED.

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
| UB(t_k) | `evA.c`: doubles in round-to-nearest with an outward nextafter step after every operation (`updn.h`), no fesetround; e^{-t a} enclosed by its Taylor polynomials (checked in exact rationals by `chk_e.py`), other exponentials as tabulated powers | `evB.c`: FLINT arb balls |
| I | `asmA.py`: exact rationals, pi+, l < lambda | in `evB.c`: arb erf |

Program A output (`asmA_K1600_v2_out.txt`): **I <= 0.491323880522**, so

    c >= R - I + (23092160 + 9707574 + 4547545 + 569592)/1e10 = 0.642467806578.

With the checkpoint 2 tails this is c >= 0.642757626178.

**Build note (version 2 of program A).**
- The first version of `evA.c` used fesetround. Built with GCC 13.3 at `-O2 -frounding-math -fopenmp`, it is not
  valid: inside the OpenMP region, GCC computes one division and reuses it for both rounding modes, even with
  volatile operands. `omp_round_test.c` reproduces this.
- Its printed I <= 0.491323879610 (`asmA_K1600_out.txt`) is therefore withdrawn. Version 2 is larger by 9.1e-10 in I.
- An independent check of the 5-edge program found the same compiler behaviour in a serial block.
- Version 2 uses no rounding modes at all; build it with `gcc -O2 -ffp-contract=off -fopenmp evA.c -lm`.
- `chk_e.py` verifies the two scalar enclosures el <= e^{-x} <= eh at every k, in exact rationals
  (`chk_e_K1600_v2_out.txt`: 0 violations).
- Program B (arb) does not depend on the floating-point environment.

For comparison, Eriksson has I <= 0.4917376541, and the float value of his B gives 0.49174.

**Where the gain comes from** (float, `nb.c`, `beta3.c`):
- At s = 1 the bypass bound is 0.06505, against Eriksson's 0.06143 and an exact one-sided probability of about
  0.0679 (Monte Carlo).
- His direct (3-edge) part is already near exact. The loss was in his bridge: one coarse J, and only the Z cells
  common to I and J.
- The single best z (the maximum of k) captures 99 % of the exact 4-edge event in Monte Carlo (`beta3.c`, V1).
- What remains is mesh loss: C 1/128, Q 1/256, Z 1/256.

## 5. C_4 star term (integrated in ../ctail)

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

## 6. Lemma 2'' (5-edge bypasses)

This section adds a second bridge point z2. A bypass is now also allowed to be a path

    (-1/2,0) - q - z2 - z1 - p - (1/2,0),

with all edges shorter than 1 and all points in the upper half-plane. Everything else is as in sections 2 and 3.

**New cells.** All of these are tested with the same exact integer tests as in section 2.
- **C2** is the parent of C at mesh m2 = 32: the square of side 40 units that contains C.
- **W** is the parent of a bridge cell w at mesh mw = 64: the square of side 20 units that contains w.
- **Stage-1 groups.** The bridge cells of C are grouped by (k, W). The groups are ordered by decreasing k, then by
  W (x first, then y). Group g has level kappa_g, parent W_g and n_g cells, and m_g = n_1 + ... + n_g.
- **U cells u** (mesh 128) are Z cells, as in section 2, that are:
  - surely within 1 of all of W;
  - surely at distance >= 1 from all of C2.
- **Q2 cells** (mesh 128) are defined as the Q cells of section 2.
- **The count k2.** For a U cell u,

      k2(C2, W, u) = # Q2 cells surely within 1 of all of u, surely >= 1 from all of C2 and surely >= 1 from all of W,

  rounded down to a multiple of delta2 = 64. Cells with k2 = 0 after rounding are dropped. In stage 1, cells with
  k = 0 are dropped too. Either choice can only increase Psi and Phi.
- **The factor Psi.** For each pair (C2, W), sort the U cells by decreasing k2 into levels kappa'_l with counts n'_l.
  With aU = aQ2 = 1/128^2, put

      Psi_{C2,W}(t) = sum_l e^{-t aU m'_{l-1}} (1 - e^{-t aU n'_l}) e^{-t aQ2 kappa'_l} + e^{-t aU m'_last}.

Phi_C of section 3 is replaced by

    Phi_C(t) = sum_g e^{-t aZ m_{g-1}} (1 - e^{-t aZ n_g}) e^{-t aQ kappa_g} Psi_{C2(C),W_g}(t) + e^{-t aZ m_last},

and UB is defined from it as before.

**Lemma 2''.** Given the empty lens, the probability that no one-sided bypass with at most 5 edges exists is at
most UB(t).

**Proof.** Steps 1 and 2 are as in section 3, with these changes.

1. **Choose z1.** Expose the groups in their order, stop at the first occupied group g, and let z1 be a point of Z
   in one of its cells. The probability of this is e^{-t aZ m_{g-1}}(1 - e^{-t aZ n_g}). The cell w of z1 has level
   kappa_g and parent W_g.
2. **The U cells are unexposed.** The exposed regions are:
   - the P cells up to c;
   - the bridge cells of C in groups 1 to g. Groups 1 to g-1 are known empty, and group g is conditioned to hold a
     point.

   A U cell lies in Z, so it is disjoint from P and from Q. It is surely at distance >= 1 from every point of C2,
   which contains C. A bridge cell is surely within 1 of every point of C. So the two are disjoint, up to a
   boundary of measure zero. The Z process on the U cells is therefore still Poisson(t), independent of everything
   exposed so far. This includes the conditioned group g; that is trap W1 of an independent check.
3. **Choose z2.** Expose the U cells of (C2, W_g) by decreasing k2. Let M2 be the largest level of an occupied
   cell (M2 = 0 if none is occupied), and let z2 be a point in such a cell. Then |z2 - z1| < 1 almost surely,
   since u is surely within 1 of all of W_g, and W_g contains z1.
4. **No bypass means Q avoids F u K1 u K2.** Let K2 be the union of the k2 cells of z2's cell; they are all within
   1 of z2. Suppose there is no bypass with at most 5 edges. Then Q has no point in F (else q - p), in K1 (else
   q - z1 - p), or in K2 (else q - z2 - z1 - p).
5. **The three sets are disjoint.**
   - K2 and F: every F cell is within 1 of all of c, which is contained in C2. Every K2 cell is surely at distance
     >= 1 from all of C2.
   - K2 and K1: every K1 cell is within 1 of all of w, which is contained in W_g. Every K2 cell is surely at
     distance >= 1 from all of W_g.

   This is check W2. The tables are indexed by z1's parent W_g, which is check W3, and every cell has y >= 0, which
   is W4. So Q, which is independent of P and Z, avoids the three sets with probability at most

       e^{-t (a f_c + aQ kappa_g + aQ2 M2)}.

Averaging over M2 gives Psi, and averaging over g gives the new Phi. Rounding the levels down only increases each
factor, and the cases of equality (distance exactly 1) have probability 0. QED.

**Monotonicity** in t is as in section 3, since the event is still increasing. The integral step is unchanged.

**Coarse t-grid for Psi.** Psi_{C2,W}(t) equals E e^{-t aQ2 M2(t)}, where M2(t) is the top occupied level under
Poisson(t). If we couple by thinning, M2 is nondecreasing in t, so Psi is nonincreasing in t. For t_k = (k/1600)^2,
both programs therefore use Psi(t_{8 floor(k/8)}) >= Psi(t_k), which is an upper bound.

**Certification (folder `edge5/`).**

| step | program A | program B |
|---|---|---|
| tables | `tab5A.c`: bitsets and popcounts | `tab5B.c`: per-row integer intervals with inclusion-exclusion of the two near intervals, no bitsets |
| UB(t_k) | `evA5.c`: doubles with outward nextafter steps (`../updn.h`), as in `evA.c` version 2 | `evB5.c`: FLINT arb; Psi is stored as a double rounded up |
| I | `asmA.py` (unchanged) | arb erf (in `evB5.c`) |

The stage-1 mesh is unchanged (128 / 256 / 256, delta 32). Stage 2 uses m2 = 32, mw = 64, mu = 128, mq2 = 128,
delta2 = 64. There are 18918829 stage-1 groups and 1314787 pairs (C2, W).

Rerun commands for program A:

    gcc -O2 -fopenmp -o tab5A tab5A.c -lm
    ./tab5A 128 256 256 32 32 64 128 128 64 t5A_full.bin      # tab5A_full_out.txt, 82 min on 4 cores, 3.8 GB
    gcc -O2 -ffp-contract=off -fopenmp -o evA5 evA5.c -lm
    EVA_ELOG=elog.txt ./evA5 t5A_full.bin 1600 0 1808 8 > evA5_K1600_S8_v2_out.txt
    python3 ../chk_e.py elog.txt 1600
    python3 ../asmA.py evA5_K1600_S8_out.txt 1600             # asmA5_out.txt

**Program A output (version 2, `asmA5_v2_out.txt`):** I <= 0.490698363347. `chk_e5_v2_out.txt` reports 0
violations over the 2036 enclosures of e^{-x} (227 coarse and 1809 fine k).
- The first build printed I <= 0.490698362429. It used fesetround, is invalid under GCC 13.3 (found by an
  independent check), and is withdrawn.
- An independent build with volatile qualifiers gives 0.490698362759. The bypass bound at s = 1 is 0.07238, against 0.06505 for Lemma 2'.

With the checkpoint 2 tails (Eriksson's C_1 and C_2, and the certified T_3 and T_4 of ../ctail), this gives

    c >= 1.13 - 0.490698363347 + 0.0023092160 + 0.0009707574 + 0.0005256213 + 0.0002759120 = 0.643383143353
       (`combine5.py`).

The line printed by `asmA.py` uses Eriksson's own four columns, and gives 0.643093323753.

**Program B.**
- `tab5B` writes a table byte-identical to `tab5A`'s: sha256 79b5fb9f5e33e0c26e66129a89ab2f80cd99980db47a6a9d750b4b3e9b5210dd
  (`tables5_sha256.txt`, 89 min).
- `evB5` (arb, 161 min) gives I in [0.490698264958785 +/- 2.9103e-10], so I <= 0.490698265249816, which gives
  **c >= 0.643383241450** (`combine5_out.txt`).
- Its 1 - UB is >= program A's at every k, and by at most 1.2e-9.

Build and run commands for program B:

    gcc -O2 -fopenmp -o tab5B tab5B.c -lm
    ./tab5B 128 256 256 32 32 64 128 128 64 t5B_full.bin
    gcc -O2 -fopenmp -o evB5 evB5.c -lflint -lm
    ./evB5 t5B_full.bin 1600 8 > evB5_K1600_S8_out.txt

**5-edge result (the weaker of the two, rounded down): c >= 0.6433831.**
