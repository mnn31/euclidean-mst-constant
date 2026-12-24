# Program A, part 3: exact-rational assembly of I <= pi+ * sum_k UB_k^2 * W_k^+ from evA's output (hex doubles).
#   W_k^+ >= int_{s_k}^{s_{k+1}} (R - s) s exp(-lambda s^2) ds, using lambda > l = 1.228369 (so e^{-lambda s^2} <= e^{-l s^2})
#   and the alternating series  int_a^b (R-u) u e^{-l u^2} du = sum_j (-l)^j/j! T_j,  T_j = int_a^b (R-u) u^{2j+1} du >= 0,
#   truncated after an even index J (terms decrease from j = 1 on because l b^2 < 2), which gives an upper bound.
# usage: asmA.py evA_out.txt K
import sys
from fractions import Fraction as Q
from math import factorial
K = int(sys.argv[2]); R = Q(113, 100); l = Q('1.228369'); pip = Q(31415926536, 10**10)
# lambda = 2pi/3 - sqrt(3)/2 > l: pi > 3.1415926535 (Machin, see replay/replay_short.py) and sqrt(3) < 1.73205081
assert Q('1.73205081')**2 > 3 and 2*Q(31415926535, 10**10)/3 - Q('1.73205081')/2 > l
UB = {}
for line in open(sys.argv[1]):
    k, hx = line.split()[:2]; UB[int(k)] = Q(float.fromhex(hx))
def T(j, a, b):
    p = 2*j + 1
    return R*(b**(p+1) - a**(p+1))/(p+1) - (b**(p+2) - a**(p+2))/(p+2)
J = 30
assert l*R*R < 2
I = Q(0); kmax = 0
while Q(kmax+1, K) < R: kmax += 1
for k in range(kmax+1):
    a = Q(k, K); b = min(Q(k+1, K), R)
    W = sum((-l)**j/factorial(j)*T(j, a, b) for j in range(J+1))   # J even: upper bound
    I += UB[k]*UB[k]*W
I_up = pip*I
den = 10**12; I_dec = -((-I_up.numerator*den)//I_up.denominator)   # ceil(I_up * 1e12)
print('pieces', kmax+1, ' I <= %d / 1e12' % I_dec)
tails = Q(23092160 + 9707574 + 4547545 + 569592, 10**10)          # Eriksson's certified tail columns
c = R - Q(I_dec, den) + tails
print('c >= R - I + tails = %.12f' % float(c), ' (exact rational lower bound, floored:', (c.numerator*den)//c.denominator, '/ 1e12)')
