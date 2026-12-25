"""c <= T + sqrt(2) Q + tail (NOTE.md section 6) from the replay output at all nodes. usage: bound_m.py replay_output MOVES HDEN N H
(bound.py with the mesh N and the fine grid H as arguments instead of the constants 24 and 288)"""
import sys
from fractions import Fraction as Fr
lines=open(sys.argv[1]).read().split('\n'); MOVES=int(sys.argv[2]); HD=int(sys.argv[3]); NMESH=int(sys.argv[4]); HFINE=int(sys.argv[5]); h=Fr(1,HD)
Fs=[]; ids=[]; meta=None
for l in lines:
    if not l: continue
    if l[0]=='#': meta=l.split(); continue
    i,W,F=map(int,l.split()); Fs.append(Fr(F,2**62)); ids.append(i)
NNODE=len(Fs); assert sorted(ids)==list(range(1,4*HD+1)), 'the bound needs every node i = 1..4/h exactly once'
T=h*(Fr(1,2)+sum(Fs))
nmax=int(meta[meta.index('nmax')+1]); m1=int(meta[meta.index('m1')+1]); N=NMESH; M=HFINE*HFINE
rho=max(Fr(nmax,N*N),Fr(m1,M)); PI_HI=Fr(31416,10000); PI_LO=Fr(3141592653,10**9)
A=PI_HI/2+2*(MOVES*(rho+2)+rho); J=2*MOVES
E_LO=Fr(27,10)                                   # 2.7 < e
def expneg_up(z):                                # e^{-z} <= 2.7^{-floor z} for z >= 0
    return Fr(1)/E_LO**int(z)
Q=Fr(0)
for m in range(1,6):
    z=PI_LO**2*m*m/(h*h*A); assert z>J
    Q+=expneg_up(z)*(1+2*z)**J
Q*=2                                             # terms for m>=6 are far below the m<=5 sum (z grows like m^2)
r0=Fr(1)-Fr(19,100)+Fr(19,100)**2/2              # e^{-x} <= 1-x+x^2/2, x = 0.19 <= pi*129/(2*HD^2) for HD=32
assert Fr(19,100) <= PI_LO*(NNODE+1)/(2*HD*HD)
tail=h*r0**(NNODE+1)/(1-r0)
SQ2=Fr(1415,1000); bound=T+SQ2*Q+tail
print(f"nodes {NNODE} h 1/{HD} rho {float(rho):.6f} A {float(A):.4f} z1 {float(PI_LO**2/(h*h*A)):.2f}")
print(f"T = {float(T):.12f}  Q <= {float(Q):.3e}  tail <= {float(tail):.3e}")
up=-((-bound*10**7).numerator//(bound*10**7).denominator)
print(f"c <= {float(bound):.12f}  (rounded up: {up}/10^7)")
