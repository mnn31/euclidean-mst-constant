# Rigorous C_3 and C_4 tail terms for the 109a lower bound (24 Dec 2026)

**Result** (interval arithmetic with directed rounding; logs below):

| term | Eriksson certified | float, exact (Monte Carlo) | **certified here** | gain |
|---|---|---|---|---|
| C_3 tail | 0.0004547545 | 0.0005342 +- 0.0000001 | **0.0005256213** | +0.0000709 |
| C_4 tail | 0.0000569592 | 0.0003359 +- 0.0000002 | **0.0002759120** | +0.0002190 |
| sum | 0.0005117137 | 0.0008701 | **0.0008015333** | **+0.0002898** |

- **How to use it:** in Eriksson's c >= (R - I) + sum_{k<=4} int_R^{12/5} C_k, with R = 113/100, replace his C_3 and C_4
  columns by these. His 0.642054033 becomes **0.6423438 (c > 0.64234)** with his Lemma 2 (combined with Lemma 2' it gives the final 0.6427576 of `../README.md`). The other columns are unchanged (replayed in
  tao-104/mst109/replay).
- **Not peer reviewed.**

## 1. Definitions and formulas

- **C_k(r)** = (1/k) P_Palm(|C(0)| = k): the number of k-point components per point in the graph of edges < r on a
  Poisson process of intensity 1 in the plane. Eriksson's C_1, ..., C_4 integrands are lower bounds of exactly these.
- **The tail term:** T_k = int_{113/100}^{12/5} C_k(r) dr.
- **Mecke formula and scaling y = r w:**

      T_k = (1 / (k (k-1)!)) int_{R^{2(k-1)}} 1{conn_1(0, w)} G_{2k-2}(A(0, w)) dw,
      G_m(A) = int_{113/100}^{12/5} rho^m e^{-A rho^2} d rho,

  where A is the area of the union of unit discs at 0, w_1, ..., w_{k-1}, and conn_1 means connected with edges < 1.
- **Root choice (mass transport).** All points of a component are equivalent, so a symmetric integrand can be rooted
  at any rule-chosen point.
  - **k = 3:** a connected triple is a triangle (all three pairs < 1) or a path. Root the path at its middle point.
    Then both other points lie in the unit disc, and the weight is 1 + 2 * 1{|w1 - w2| > 1}.
    This is exactly Eriksson's U structure, now with the exact union area.
  - **k = 4:** split by the shape of the 4-point MST.
    - Star: root at the centre, factor 4.
    - Path: root at an inner vertex, factor 4/2 = 2.
    - The path's role integral (a, b, c with a - 0 - b - c) counts each configuration once. The labelled integral is
      3! times it.
    - So T4 = (1/24) [4 * star integral (labelled) + 12 * path role integral].
- **MST shape conditions** (all tree edges < 1). With theta*(x, y) = acos(min(x, y) / (2 max(x, y))):
  - Star at 0: every pair of leaves has angle > theta*.
  - Path a - 0 - b - c:
    - angle(a, b) > theta*(|a|, |b|);
    - the angle at b between b -> 0 and b -> c is > theta*(|b|, |bc|);
    - |ac| > max(|a|, |b|, |bc|).
  - Each condition says that a non-tree edge is longer than every tree edge on its cycle.
- **Area bound used for k = 4:** A <= A3 + h(leaf edge).
  - A3 is the exact union area of the root and its two tree neighbours (star: 0, w1, w2; path: a, 0, b).
  - h(d) = pi - lens(d) = |B(x) \ B(y)| for |xy| = d. It bounds the extra area of the remaining leaf, since
    |B_leaf \ U| <= |B_leaf \ B_parent|.
  - Float cost of this bound: T4 0.0003359 becomes 0.0002904. The plain tree bound (pi + sum over MST edges of h)
    gives 0.0002665, and Eriksson's star-in-the-unit-disc gives 0.0000588.

**Float values** (`ctail_mc.c`, 4 x 5e6 samples, `mc.log`, exact union areas by Green's theorem):
- T3 = 0.0005342 +- 0.0000001;
- T4 = 0.0003359 +- 0.0000002 (star 0.0000502, path 0.0002858).

They match MST-simulation values: int C_3 = 0.00052 and int C_4 = 0.00033 over [R, 4].

## 2. Certification (`ctail_cert.c`)

**Coordinates:**
- w1 = r1 e1 (rotation gives 2 pi);
- w2 = r2 (c, sqrt(1 - c^2)), with c = cos(alpha) and alpha in (0, pi) (reflection gives 2);
- star leaf: w3 = r3 e^{i phi};
- path leaf: c-point = w1 + r3 e^{i gamma}, where b = w1 and a = w2.

Cells are taken in (r1, r2, c) and in r3. The measures of r dr and of alpha are exact enclosures. alpha = acos(c)
uses the rigorous atan of iv.h; no libm trig is used.

**Rigorous pieces:**
- **G_m tables:** G_m(A) is decreasing in A. A lower Riemann sum in rho (8192 steps) is valid because
  rho^m e^{-A rho^2} is decreasing on [1.13, 2.4] for A >= pi: its maximum is at sqrt(m/(2A)) < 1.
  - The exponentials come from an own interval exp: Taylor series of exp(-y/2^k) with an alternating remainder,
    then k squarings.
  - The table is built on A = pi_lo + j/2048. For a cell, G is looked up at the first table point >= A_upper.
- **A3 upper bound on a cell:** the union area at exact double centres (the interval Green's-theorem routine of
  ugeo.h, upper end), plus 2 x the displacement of each moving disc. Moving a unit disc by s adds at most 2s.
  The displacement of w2 is the distance from the centre point to the interval hull of w2 over the cell.
- **k = 3 weight:** 3 only if |w1 - w2|^2 > 1 on the whole cell, else 1. Since 1 + 2 * 1{...} >= 1, this is valid.
- **k = 4, star:**
  - A cell counts only if alpha > theta12 on the whole cell (c1 <= r_min/(2 r_max)).
  - The allowed phi measure is at least 2 pi - |(-theta13, theta13) u (alpha0 - theta23, alpha1 + theta23)|, using
    the upper ends of the theta*s.
  - h is evaluated at the upper end of r3.
- **k = 4, path:**
  - The allowed gamma lies in (-lam, lam), with lam = pi - theta*(r1, r3)_upper.
  - From it we remove every gamma with |c - a| <= max(r1, r2, r3)_upper. That set is an arc around the direction of
    a - b with half-width acos((r3^2 + D^2 - M^2) / (2 r3 D)), widened by interval enclosures over the cell. It is
    intersected with (-lam, lam) on all three 2 pi shifts.
- **Sums:** rounded down. Prefactors: 4 pi/6 (T3), 4 pi/6 (star), 2 pi (path).

**Results:**

| run | T3 | T4 | time (4 cores) |
|---|---|---|---|
| 32 / 64 / 32 | 0.0004358 | 0.0002223 | 3 s |
| 128 / 256 / 128 | 0.0005048 | 0.0002711 | 11 min |
| 256 / 512 (T3 only) | 0.0005184 | | 3.3 min |
| **512 / 1024 (T3 only)** | **0.0005256213** | | 26 min |
| **192 / 384 / 128 (T4 only)** | | **0.0002759120** | 37 min |

## 3. Where the remaining loss is

- **T3:** 1.6% below the float value (0.0005256 vs 0.0005342). This loss is first order in the cell size, from the
  Lipschitz term of A3: halving the cells halves it.
- **T4:** certified 0.0002759, against 0.0002904 for the A3 + h bound in float (5% cell loss) and 0.0003359 exact.
  The 13% gap between the exact value and the A3 + h bound would need the full 4-disc union area.
  - A next step, if wanted: A <= A3(a,0,b) + A3(b,0,c) - |B0 u Bb|. This is exact up to the overlap of Ba and Bc
    outside B0 u Bb, and it is still two 3-parameter tables, with a 5D cell loop.

## Files

- `ctail_mc.c`: the float Monte Carlo. Build with `gcc -O2 -o ctail_mc ctail_mc.c -lm`, run as
  `./ctail_mc 5000000 1`.
- `ctail_cert.c`: the certificate. Build with
  `gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o ctail_cert ctail_cert.c -lm`, run as
  `./ctail_cert NR NC NR3 MODE`.
- `iv.h` and `ugeo.h`: copied unchanged from mnn31/random-steiner-tree-constant at commit daa0a4a.
- Logs: `cert_T3_512.log`, `cert_T4_192.log`, `mc.log`.
