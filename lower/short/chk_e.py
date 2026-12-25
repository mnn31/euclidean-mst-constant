# Exact check of the scalar enclosures used by evA.c / evA5.c: for every logged k,
#   el <= 1 - x + x^2/2 - x^3/6 <= e^{-x} <= 1 - x + x^2/2 <= eh,   x = k^2 / (K^2 N^2), 0 <= x <= 1.
# usage: chk_e.py elog.txt K   (N = 1280)
import sys
from fractions import Fraction as Q
K = int(sys.argv[2]); N = 1280; bad = 0; n = 0
for line in open(sys.argv[1]):
    k, a, b = line.split(); k = int(k); el = Q(float.fromhex(a)); eh = Q(float.fromhex(b))
    x = Q(k*k, K*K*N*N); assert 0 <= x <= 1
    lo = 1 - x + x*x/2 - x**3/6; hi = 1 - x + x*x/2
    if not (el <= lo and hi <= eh and el > 0): bad += 1
    n += 1
print('checked', n, 'k values; violations', bad)
