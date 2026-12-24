"""Node constants for chk.cpp, exact rationals -> integers in units of 2^60 (written from NOTE.md section 7 text).
For node i (t = i^2/1024):  qhi >= 2^60 e^{-t/M} (ceil of even Taylor T_6),  gc <= 2^60 e^{-t/576}, gf <= 2^60 e^{-t/M}
(floor of odd Taylor T_7). Output: i qhi gc gf"""
from fractions import Fraction as Q
from math import factorial
M=82944; ONE=1<<60
def T(x,k): return sum((-x)**n/Q(factorial(n)) for n in range(k+1))
def ceil_(x): return -((-x.numerator)//x.denominator)
def floor_(x): return x.numerator//x.denominator
with open('nodes.txt','w') as f:
    for i in range(1,129):
        t=Q(i*i,1024)
        qhi=ceil_(ONE*T(t/M,6)); gc=floor_(ONE*T(t/576,7)); gf=floor_(ONE*T(t/M,7))
        assert 0<gc<=ONE and 0<gf<=ONE and qhi<=ONE
        f.write(f"{i} {qhi} {gc} {gf}\n")
print("ok")
