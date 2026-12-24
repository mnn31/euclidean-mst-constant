import sys, numpy as np
from scipy.special import erf
D = np.loadtxt(sys.argv[1]); s, be = D[:, 0], D[:, 1]
R = 1.13; lam = 2*np.pi/3 - np.sqrt(3)/2
def F(x):  # int_0^x (R-u) u e^{-lam u^2} du
    return R*(1 - np.exp(-lam*x*x))/(2*lam) - (-x*np.exp(-lam*x*x)/(2*lam) + np.sqrt(np.pi)/(4*lam**1.5)*erf(np.sqrt(lam)*x))
m = s < R - 1e-12
lo = s[m]; hi = np.minimum(np.append(s[m][1:], R), R)
W = F(hi) - F(lo)
I_step = np.pi*np.sum(W*(1 - be[m])**2)
# trapezoid (non-rigorous, continuous) for comparison
ss = s[s <= R+1e-12]; bb = be[s <= R+1e-12]
I_cont = np.pi*np.trapezoid((R-ss)*ss*np.exp(-lam*ss*ss)*(1-bb)**2, ss)
B = lambda t: 0.058322*t*t*np.exp(-0.23274*t) + 0.027428*t**3*np.exp(-0.60778*t)
I_eri = np.pi*np.trapezoid((R-ss)*ss*np.exp(-lam*ss*ss)*(1-B(ss*ss))**2, ss)
print('I step (rigorous form) %.6f  continuous %.6f  Eriksson-B %.6f  gain(step) %.6f' % (I_step, I_cont, I_eri, I_eri - I_step))
