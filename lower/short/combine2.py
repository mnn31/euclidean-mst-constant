# Checkpoint 2 total: c >= R - I + C1 + C2 + T3 + T4, all lower bounds in units of 1e-10, I upper bounds.
#   C1, C2: Eriksson's certified columns (replayed in ../replay); T3, T4: the certified C_3, C_4 tails of ../ctail (CTAIL.md), which REPLACE his C_3 and C_4 columns.  The C_4 star term of NOTE.md
#   section 5 is NOT used here (T4 supersedes it; counting both would double count C_4).
# I: program A version 2 (asmA_K1600_v2_out.txt, rational ceiling at 1e-12) and program B (evB_K1600_out.txt, arb upper end).
from fractions import Fraction as Q
from flint import arb, fmpq
R = Q(113, 100)
C1, C2 = Q(23092160, 10**10), Q(9707574, 10**10)
T3, T4 = Q(5256213, 10**10), Q(2759120, 10**10)
IA = Q(491323880522, 10**12)                                   # program A, version 2 (asmA_K1600_v2_out.txt)
cA = R - IA + C1 + C2 + T3 + T4
print('program A: c >= %.12f' % float(cA), ' floor 1e-10:', (cA.numerator*10**10)//cA.denominator)
IB = arb('0.491323781798854 +/- 2.74e-13')                      # program B ball (evB_K1600_out.txt)
cB = arb(fmpq(113, 100)) - IB + arb(fmpq(23092160 + 9707574 + 5256213 + 2759120, 10**10))
print('program B: c in', cB.str(15), ' lower end %.12f' % float(cB.lower()))
