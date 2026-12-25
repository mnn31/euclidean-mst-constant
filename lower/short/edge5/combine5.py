# 5-edge total: c >= R - I + C1 + C2 + T3 + T4 (as checkpoint 2, ../combine2.py), with I from Lemma 2''.
#   Program A version 2: asmA5_v2_out.txt.  Program B: evB5_K1600_S8_out.txt (arb upper end of I), when present.
import os, re
from fractions import Fraction as Q
R = Q(113, 100); tails = Q(23092160 + 9707574 + 5256213 + 2759120, 10**10)
IA = Q(int(re.search(r'I <= (\d+) / 1e12', open('asmA5_v2_out.txt').read()).group(1)), 10**12)
cA = R - IA + tails
print('program A: I <= %s, c >= %.12f' % (IA, float(cA)), ' floor 1e-9:', (cA.numerator*10**9)//cA.denominator)
if os.path.exists('evB5_K1600_S8_out.txt'):
    m = re.search(r'I upper end: ([0-9.]+)', open('evB5_K1600_S8_out.txt').read())
    if m:
        # the double printed is an upper bound of the ball (arf_get_d, ARF_RND_UP); %.15f rounds it to nearest, so add 1e-15
        IB = Q(m.group(1)) + Q(1, 10**15); cB = R - IB + tails
        print('program B: I <= %s, c >= %.12f' % (m.group(1), float(cB)))
