# Rerunning the CTAIL certificate (C_3 and C_4 tail terms, 109a lower bound)

The method and the results are in CTAIL.md. This file only shows how to rerun them.

## Build (gcc 13 on Linux x86_64 was used)

    gcc -O2 -fopenmp -frounding-math -ffp-contract=off -fno-fast-math -o ctail_cert ctail_cert.c -lm
    gcc -O2 -o ctail_mc ctail_mc.c -lm

The flags matter for `ctail_cert`. It runs in FE_DOWNWARD rounding mode (iv.h), so the compiler must not fold or
contract floating-point operations.

## Certified runs

Usage: `./ctail_cert NR NC NR3 MODE`. NR is the grid in r1 and r2, NC the grid in cos(alpha), and NR3 the grid in
the leaf length. MODE is 1 for T3 only, 2 for T4 only, 3 for both.

| command (4 threads) | expected output | time |
|---|---|---|
| `OMP_NUM_THREADS=4 ./ctail_cert 32 64 32 3` | T3 >= 0.0004358125, T4 >= 0.0002222673 | 3 s (smoke test) |
| `OMP_NUM_THREADS=4 ./ctail_cert 128 256 128 3` | T3 >= 0.0005047783, T4 >= 0.0002711294 | 11 min |
| `OMP_NUM_THREADS=4 ./ctail_cert 512 1024 1 1` | **T3 >= 0.0005256213** (log: cert_T3_512.log) | 26 min |
| `OMP_NUM_THREADS=4 ./ctail_cert 192 384 128 2` | **T4 >= 0.0002759120** (star 0.0000376895, path 0.0002382225; log: cert_T4_192.log) | 37 min |

- Results do not depend on the thread count beyond the last printed digit, since all sums round down.
- The printed values are lower bounds in every case.

## Float Monte Carlo (not part of the proof)

    for s in 1 2 3 4; do ./ctail_mc 5000000 $s; done      # mc.log

Each line prints T3 = 0.000534 and T4 = 0.000336, with about 0.0000005 noise. It also prints the float value of
the area bound used for T4, which is about 0.000290.

## Using the result

In Eriksson's c >= (R - I) + sum_{k<=4} int_R^{12/5} C_k, with R = 113/100, replace his C_3 column (0.0004547545)
and his C_4 column (0.0000569592) by 0.0005256213 and 0.0002759120. That gives c >= 0.6423438526.
