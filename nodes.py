"""Exact rational node constants for replay. usage: nodes.py DEN NNODES out [comma-separated subset of i]
 t_i = i^2/DEN.  Writes i, q_hi, q_lo (bounds of e^{-t_i/M} scaled 2^62, up/down), eF_hi (bound of e^{-pi t/2}, up)."""
import sys
from fractions import Fraction as Fr
from math import ceil, floor
DEN=int(sys.argv[1]); NN=int(sys.argv[2]); out=open(sys.argv[3],'w')
SUB=set(int(x) for x in sys.argv[4].split(',')) if len(sys.argv)>4 else None
H=288; M=H*H; SC=2**62; PI_LO=Fr(3141592653,10**9)
def cl(x): return -((-x.numerator)//x.denominator)
def fl(x): return x.numerator//x.denominator
for i in range(1,NN+1):
    if SUB is not None and i not in SUB: continue
    t=Fr(i*i,DEN); x=t/M; term=Fr(1); s=Fr(0); parts=[]
    for k in range(0,12):
        s+=term; parts.append(s); term=term*(-x)/(k+1)
    hi=parts[10]; lo=parts[11]          # even partial sum >= e^{-x} >= odd partial sum (0<x<1)
    y=PI_LO*t/2; term=Fr(1); s=Fr(0)
    for k in range(0,160): s+=term; term=term*y/(k+1)
    eF=1/s                               # e^{-pi t/2} <= e^{-pi_lo t/2} <= 1/partial sum
    out.write(f"{i} {cl(hi*SC)} {fl(lo*SC)} {cl(eF*SC)}\n")
