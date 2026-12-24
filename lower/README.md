# Lower bound c >= 0.6427576 for the planar Euclidean MST constant

Computer-assisted proof, 24 Dec 2026. Not peer reviewed.

**Statement.** The planar random Euclidean minimum spanning tree constant satisfies **c >= 0.6427576**. The
previous best lower bound is c > 0.642054033 by L. Eriksson, *Two-sided bounds for the planar Euclidean minimum
spanning tree constant*, AIRR.SCIENCE, 22 Dec 2026, ARR-2026-136SKJ4K1M8V7AMG.

| | value |
|---|---|
| program A (doubles with directed rounding, then exact rationals) | c >= 0.642757627090 |
| program B (FLINT arb balls) | c >= 0.642757724901 |
| **stated (the weaker of the two, rounded down)** | **c >= 0.6427576** |

## 1. Proof summary

Eriksson's framework is kept: c >= R - I + sum_{k<=4} int_R^{12/5} C_k, with R = 113/100. Three of its pieces change.

| piece | source | value used | replaces |
|---|---|---|---|
| short range I | **Lemma 2'** (`short/NOTE.md`, sections 2 to 4) | I <= 0.491323879610 (A), I <= 0.491323781799 (B) | his Lemma 2 and bound (5): I <= 0.4917376541 |
| C_1 tail column | Eriksson, unchanged | 0.0023092160 | (kept) |
| C_2 tail column | Eriksson, unchanged | 0.0009707574 | (kept) |
| C_3 tail | `ctail/CTAIL.md` | 0.0005256213 | his C_3 column 0.0004547545 |
| C_4 tail | `ctail/CTAIL.md` | 0.0002759120 | his C_4 column 0.0000569592 |

The C_4 star term of `short/NOTE.md` section 5 is not used (the C_4 tail supersedes it; using both would count C_4
twice). Section 6 of that note (5-edge bypasses) is future work and not used.

**Lemma 2'.** Eriksson's (4) accepts any lower bound beta(s^2) on the probability of a one-sided bypass given the
empty lens. Lemma 2' bounds the failure probability:
- p is chosen in the first occupied fine P cell, in Eriksson's order.
- The bridge point z is taken from the highest occupied level of the cells surely within 1 of all of p's parent cell
  C. The level of a cell is the number of Q cells surely within 1 of it and surely at distance >= 1 from C.
- Q must then avoid two disjoint regions, F (within 1 of p) and K (within 1 of z), which gives an exact Poisson
  avoidance factor.
- The bound is a step function in s, valid because the true bypass probability increases in t (thinning).

At s = 1 the new bound is 0.06505 against his 0.06143.

**C_3 and C_4 tails.** C_k(r) = (1/k) P_Palm(|C(0)| = k) in the graph of edges shorter than r on a unit-intensity
Poisson process, integrated over [R, 12/5] with interval arithmetic and certified lower bounds on the union areas
(`ctail/CTAIL.md`).

**Used from Eriksson's paper:** section 2 (formulas (1) to (3), the local Poisson limit, sequential exposure),
section 3's derivation of (4), section 4's C_1 and C_2 columns, and the constants pi+- and lambda > l
(`short/NOTE.md`, section 1).

## 2. Rerun: short range (`short/`)

Program A:

    gcc -O2 -fopenmp -o tabA tabA.c -lm
    ./tabA 128 256 256 32 tabA_128_256_256.bin          # tabA_out.txt
    gcc -O2 -frounding-math -fopenmp -o evA evA.c -lm
    ./evA tabA_128_256_256.bin 1600 1808 > evA_K1600_out.txt
    python3 asmA.py evA_K1600_out.txt 1600              # asmA_K1600_out.txt

Expected: `pieces 1808  I <= 491323879610 / 1e12`.

Program B:

    gcc -O2 -fopenmp -o tabB tabB.c -lm
    ./tabB 128 256 256 32 tabB_128_256_256.bin          # tabB_out.txt
    gcc -O2 -fopenmp -o evB evB.c -lflint -lm
    ./evB tabB_128_256_256.bin 1600 > evB_K1600_out.txt

Expected: `I in 0.491323781798854 +/- 2.7338e-13`.

The two 111 MB tables (not included; regenerate them as above) are byte-identical, sha256 in `tables_sha256.txt`.
`python3 combine2.py` gives the two values in the table above (`combine2_out.txt`).

## 3. Rerun: tails (`ctail/`)

    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o ctail_cert ctail_cert.c -lm
    ./ctail_cert 512 1024 1 1          # cert_T3_512.log: T3 >= 0.0005256213
    ./ctail_cert 192 384 128 2         # cert_T4_192.log: T4 >= 0.0002759120

The logs print T3 and T4 to 10 digits rounded to nearest; the error (under 1e-10) is far inside the 2.7e-8 margin
between 0.642757627 and the stated 0.6427576.

## 4. Replay of Eriksson's 0.64205 (`replay/`)

`replay/REPLAY.md` reproduces his lower bound from the paper's text alone (his Appendix A listing was not used):
every integer table, the four b, u, d, v inequalities, the pi bracket, lambda > l, I <= 0.491737654035, the U weight
sum and all four tail columns, giving c > 0.6420540332 (paper: 0.642054033).
