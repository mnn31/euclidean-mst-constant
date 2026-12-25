#!/usr/bin/env python3
"""Exact rational node constants for check2.

Usage: python3 nodes2.py N S NNODES > consts.txt

For node i = 1..NNODES, t = i^2/1024 (r = i/32), M = (S N)^2, it prints one line
  i  Q  OMDC  OMDF  E
(all four as integers in units of 2^-126, rounded up) with
  Q    = ceil(2^126 * qhi),  qhi >= e^{-t/M}
  OMDC = ceil(2^126 * (1 - lo)),  lo <= e^{-t S^2/M}   (coarse cells, delta = 1/N^2)
  OMDF = ceil(2^126 * (1 - lo)),  lo <= e^{-t/M}       (fine cells, delta = 1/M)
  E    = ceil(2^126 * ehi),  ehi >= e^{-pi t/2}
All bounds come from exact rational arithmetic (fractions.Fraction):
  e^{-x} for 0 < x < 1 by alternating Taylor partial sums,
  e^{-pi t/2} <= 1 / sum_{k<=K} (PI_LO t/2)^k / k!  with PI_LO < pi.
"""
import sys
from fractions import Fraction as Fr

PI_LO = Fr(314159265358979323846, 10**20)   # pi = 3.14159265358979323846264...


def ceil_div(a, b):
    return -((-a) // b)


def ceil_fr(x):
    return ceil_div(x.numerator, x.denominator)


def floor_fr(x):
    return x.numerator // x.denominator


def exp_neg_bounds(x, eps=Fr(1, 2**160)):
    """Return (lo, hi) with lo <= e^{-x} <= hi, for rational 0 <= x < 1."""
    assert 0 <= x < 1
    s = Fr(1)
    term = Fr(1)
    k = 0
    prev = None
    while True:
        k += 1
        term = term * (-x) / k
        prev = s
        s = s + term
        # |term| decreases (x < 1), so consecutive partial sums bracket e^{-x}
        if abs(term) < eps and k >= 2:
            break
    lo, hi = min(prev, s), max(prev, s)
    assert lo <= hi
    return lo, hi


def exp_neg_upper_big(y, eps=Fr(1, 2**200)):
    """Upper bound of e^{-y} for rational y >= 0: 1 / (partial sum of e^{y})."""
    assert y >= 0
    s = Fr(1)
    term = Fr(1)
    k = 0
    while True:
        k += 1
        term = term * y / k
        s += term
        if k > y and term < eps * s:
            break
    return 1 / s


def main():
    N = int(sys.argv[1]); S = int(sys.argv[2]); NN = int(sys.argv[3])
    H = S * N
    M = H * H
    print("# nodes2.py N %d S %d H %d M %d NNODES %d PI_LO %d/%d" %
          (N, S, H, M, NN, PI_LO.numerator, PI_LO.denominator))
    for i in range(1, NN + 1):
        t = Fr(i * i, 1024)
        lo1, hi1 = exp_neg_bounds(t / M)
        loc, hic = exp_neg_bounds(t * S * S / M)
        ehi = exp_neg_upper_big(PI_LO * t / 2)
        q126 = ceil_fr(hi1 * 2**126)
        omdc = ceil_fr((1 - loc) * 2**126)
        omdf = ceil_fr((1 - lo1) * 2**126)
        e126 = ceil_fr(ehi * 2**126)
        assert 0 < q126 < 2**126 and 0 < omdc < 2**126 and 0 < omdf < 2**126 and 0 < e126 <= 2**126
        print(i, q126, omdc, omdf, e126)


if __name__ == "__main__":
    main()
