#!/usr/bin/env python3
"""Final bound for check2 (PROOF.md section 6), exact rational arithmetic only.

Usage: python3 bound2.py [--pi-lo NUM/DEN] LOG [LOG ...]

With --pi-lo the F values are recomputed (exactly, in rationals) from the printed W values as
F_i = Ehi_i * W_i^2 with Ehi_i = 1 / sum_{k<=K} (pi_lo t_i / 2)^k / k!, using the given lower bound of
pi instead of the one in nodes2.py. This is only for comparison with other programs; the default
(certified) path uses the F values printed by check2.

The logs are outputs of check2 (several runs over different node ranges may be given).
Needed lines: INPUT (N, S, MOVES), SCALE s, RHO num den, and NODE i W w F f for every i = 1..128,
where F(t_i) <= f / 2^s.

  T    = h (1/2 + sum_{i=1}^{128} F_i),  h = 1/32
  A    = pi/2 + 2 (MOVES (rho + 2) + rho)          (upper bound, PI_HI > pi)
  z_m  = pi^2 m^2 / (h^2 A)  >=  m^2 z_lo,  z_lo = PI_LO^2 / (h^2 A_hi)
  Q    = sum_{m>=1} e^{-z_m} (1 + 2 z_m)^J,  J = 2 MOVES (degree of the mixture in r^2)
         <= e^{-z_lo} (1 + 2 z_lo)^J / (1 - e^{-3 z_lo} 4^J)
         (each term decreases in z for z > J, and the ratio of consecutive terms is at most
          e^{-3 z_1} 4^J)
  tail = h sum_{i > 128} e^{-pi (i h)^2 / 2}
         <= h e^{-PI_LO (129 h)^2 / 2} / (1 - e^{-PI_LO h^2 259 / 2})
  c   <= T + sqrt(2) Q + tail,  sqrt(2) <= 141422/100000.
"""
import sys
from fractions import Fraction as Fr

PI_LO = Fr(314159265358979323846, 10**20)
PI_HI = Fr(314159265358979323847, 10**20)
SQRT2_HI = Fr(141422, 100000)
NNODES = 128
H_STEP = Fr(1, 32)


def exp_neg_upper(y, eps=Fr(1, 10**60)):
    """Upper bound of e^{-y}, rational y >= 0: 1 / (partial sum of the series of e^{y})."""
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


def e_inv_upper():
    """Upper bound of e^{-1}: even partial sum of the alternating series."""
    s = Fr(0)
    term = Fr(1)
    for k in range(0, 41):          # terms k = 0..40, last term positive (k even)
        if k > 0:
            term = term / k
        s += term if k % 2 == 0 else -term
    return s


def ceil_dec(x, digits):
    """x rounded up to the given number of decimal digits, as a string."""
    scale = 10**digits
    q = -((-x.numerator * scale) // x.denominator)
    sgn = "-" if q < 0 else ""
    q = abs(q)
    return "%s%d.%0*d" % (sgn, q // scale, digits, q % scale)


def main():
    nodes = {}
    scale = None
    rho = None
    moves = None
    nn = None
    args = sys.argv[1:]
    pi_alt = None
    if args and args[0] == "--pi-lo":
        num, den = args[1].split("/")
        pi_alt = Fr(int(num), int(den))
        assert pi_alt <= PI_LO     # must be a lower bound of pi
        args = args[2:]
    for fn in args:
        for line in open(fn):
            t = line.split()
            if not t:
                continue
            if t[0] == "INPUT":
                kv = dict(zip(t[1::2], t[2::2]))
                m = int(kv["MOVES"])
                ncur = int(kv["N"])
                if moves is not None and (m != moves or ncur != nn):
                    sys.exit("logs disagree on N or MOVES")
                moves, nn = m, ncur
            elif t[0] == "SCALE":
                s = int(t[1])
                if scale is not None and s != scale:
                    sys.exit("logs disagree on SCALE")
                scale = s
            elif t[0] == "RHO":
                r = Fr(int(t[1]), int(t[2]))
                rho = r if rho is None else max(rho, r)
            elif t[0] == "NODE":
                i = int(t[1])
                assert t[2] == "W" and t[4] == "F"
                w, f = int(t[3]), int(t[5])
                if i in nodes and nodes[i] != (w, f):
                    sys.exit("logs disagree at node %d" % i)
                nodes[i] = (w, f)
            elif t[0] == "REJECT":
                sys.exit("a log contains REJECT")
    if scale is None or rho is None or moves is None:
        sys.exit("missing SCALE, RHO or INPUT line")
    missing = [i for i in range(1, NNODES + 1) if i not in nodes]
    if missing:
        sys.exit("missing nodes: %s" % missing)
    one = Fr(2**scale)
    h = H_STEP

    if pi_alt is None:
        T = h * (Fr(1, 2) + sum(Fr(nodes[i][1]) / one for i in range(1, NNODES + 1)))
    else:
        print("NOTE: F recomputed from W with pi_lo = %s (comparison mode)" % pi_alt)
        T = Fr(1, 2)
        for i in range(1, NNODES + 1):
            t = Fr(i * i, 1024)
            T += exp_neg_upper(pi_alt * t / 2, Fr(1, 10**40)) * (Fr(nodes[i][0]) / one) ** 2
        T *= h

    J = 2 * moves
    A_hi = PI_HI / 2 + 2 * (moves * (rho + 2) + rho)
    z_lo = PI_LO**2 / (h * h * A_hi)
    assert z_lo > J, "z_1 too small for the monotonicity argument"
    einv = e_inv_upper()
    term1 = einv ** (z_lo.numerator // z_lo.denominator) * (1 + 2 * z_lo) ** J
    z3 = 3 * z_lo
    ratio = einv ** (z3.numerator // z3.denominator) * Fr(4) ** J
    assert ratio < Fr(1, 2)
    Q = term1 / (1 - ratio)

    first = exp_neg_upper(PI_LO * (129 * h) ** 2 / 2)
    rt = exp_neg_upper(PI_LO * h * h * 259 / 2)
    assert rt < 1
    tail = h * first / (1 - rt)

    assert SQRT2_HI**2 >= 2
    bound = T + SQRT2_HI * Q + tail

    print("bound2.py: N %d MOVES %d SCALE %d, nodes 1..%d" % (nn, moves, scale, NNODES))
    for r_i in (24, 32, 40):
        print("  W(r = %s) <= %s" % (ceil_dec(Fr(r_i, 32), 5), ceil_dec(Fr(nodes[r_i][0]) / one, 15)))
    print("rho = %d/%d ~ %s" % (rho.numerator, rho.denominator, ceil_dec(rho, 6)))
    print("A  <= %s" % ceil_dec(A_hi, 6))
    print("z_1 >= %s" % ceil_dec(z_lo - Fr(1, 10**6), 6))
    print("T  <= %s" % ceil_dec(T, 15))
    print("Q  <= %.3e" % float(Q))
    print("tail <= %.3e" % float(tail))
    print("c  <= T + sqrt(2) Q + tail <= %s" % ceil_dec(bound, 15))
    print("c  <= %s   (12 digits, rounded up)" % ceil_dec(bound, 12))
    print("c  <= %s   (7 digits, rounded up)" % ceil_dec(bound, 7))


if __name__ == "__main__":
    main()
