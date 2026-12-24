"""Final bound from the checker's W values (units 2^-60, upward), NOTE.md section 6 quadrature, exact rationals."""
import sys
from fractions import Fraction as Q
from math import factorial
ONE=1<<60; PI_LO=Q(3141592653,10**9); PI_HI=Q(3141592654,10**9); h=Q(1,32)
W={}
for line in open(sys.argv[1]):
    i,w=map(int,line.split()); W[i]=Q(w,ONE)
assert sorted(W)==list(range(1,129)), len(W)
def gauss_up(t):  # e^{-pi t/2} <= 1/sum_{k<=K} x^k/k!, x = pi_lo t/2
    x=PI_LO*t/2; s=Q(0); term=Q(1)
    for k in range(80): s+=term; term=term*x/(k+1)
    return 1/s
T=h*(Q(1,2)+sum(gauss_up(Q(i*i,1024))*W[i]**2 for i in range(1,129)))
rho=Q(825,576)                       # largest candidate list |K(c)| = 825 bounds every row (move-2 rows <= 667, first row 0.78)
A=PI_HI/2+2*(8*(rho+2)+rho)
z1=PI_LO**2/(h*h*A)
assert z1>16
# e^{-z1}: upper bound via 1/partial sum of e^{z1} (all terms positive)
def exp_neg_up(z):
    s=Q(0); term=Q(1)
    for k in range(1500): s+=term; term=term*z/(k+1)
    return 1/s
ratio=exp_neg_up(3*z1)*4**16; assert ratio<Q(1,2)
Qb=2*exp_neg_up(z1)*(1+2*z1)**16
tail=Q(1,10**11)                     # >= e^{-8 pi}/(4 pi) = 1.0e-12
ub=T+Q(14143,10**4)*Qb+tail          # sqrt(2) < 1.4143
print(f"A = {float(A):.4f}, z1 = {float(z1):.3f}, Q <= {float(Qb):.3e}")
print(f"T = {float(T):.12f}")
print(f"c <= {float(ub):.10f}")
print("W at r=0.75,1,1.25:",[round(float(W[i]),5) for i in (24,32,40)])
