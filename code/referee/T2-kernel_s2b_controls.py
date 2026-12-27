# Negative controls for s2_exact_lemma: false constants must be rejected with a witness, and the
# witness is confirmed by direct evaluation of beta and kappa in 40 digits.
import importlib.util, sys
from fractions import Fraction as F
from mpmath import mp, mpf, sqrt
sp = importlib.util.spec_from_file_location("s2", "code/referee/T2-kernel_s2_exact_lemma.py")
s2 = importlib.util.module_from_spec(sp); sp.loader.exec_module(s2)
mp.dps = 40
def bk(m, k, y):
    y = mpf(y.numerator)/y.denominator; C = sqrt(y); G = s2.Gpoly(m, k); eps = (m-k) % 2
    b = eps + 2*sum(i*G[i]*y**i for i in range(len(G)))/sum(G[i]*y**i for i in range(len(G)))
    W = sqrt(k*k+4/y*(m*m-k*k)); return b, (m*m-k*k)/(m+W)
def check(m, k, kind, val):
    G = s2.Gpoly(m, k); eps = (m-k) % 2
    if kind == 'low':      # kappa - val <= beta on (0,4]
        p, _ = s2.q_poly(m, k, G, val); w = s2.nonneg(p, 0, 4)
    elif kind == 'up':     # beta <= kappa + val on (0,4]
        p, N = s2.q_poly(m, k, G, -val)
        lo, hi = F(0), F(4)
        if eps == 0 or val > 1:
            for _ in range(40):
                mid = (lo+hi)/2
                if s2.pev(N, mid) > 0: hi = mid
                else: lo = mid
        w = s2.nonneg(s2.neg(p), lo, 4)
    elif kind == 'ratio':  # beta <= val*kappa on [4,16]
        p, _ = s2.q_poly(m, k, G, 0, val); w = s2.nonneg(s2.neg(p), 4, 16)
    elif kind == 'low2':   # kappa <= beta/val on [4,16] with val>1 (false)
        p, _ = s2.q_poly(m, k, G, 0, val); w = s2.nonneg(p, 4, 16)
    return w
for (m, k, kind, val) in [(4,0,'low',F(1,3)),(4,0,'low',F(1,4)),(4,2,'low',F(1,5)),(40,0,'low',F(27,100)),(40,38,'low',F(27,100)),(40,38,'low',F(28,100)),
                          (4,0,'up',F(1,3)),(4,0,'up',F(28,100)),(40,0,'up',F(1,4)),(40,0,'up',F(26,100)),(2,0,'up',F(1,3)),(2,0,'up',F(33,100)),
                          (4,1,'low',F(0)),(4,1,'up',F(1)),(4,1,'up',F(9,10)),(5,2,'up',F(95,100)),(40,39,'up',F(99,100)),(40,1,'up',F(99,100)),
                          (4,0,'ratio',F(6,5)),(4,0,'ratio',F(8,7)),(4,3,'ratio',F(8,7)),(40,0,'ratio',F(78,77)),(40,20,'ratio',F(80,79)),(40,0,'low2',F(1001,1000)),(4,0,'low2',F(11,10))]:
    w = check(m, k, kind, val)
    if w == 0 and w is not True: w = F(1,10**12)
    if w is True: print(m, k, kind, val, "-> certified true")
    else:
        b, kap = bk(m, k, w); print(m, k, kind, val, "-> rejected at y =", float(w), " beta-kappa =", mp.nstr(b-kap, 12), " beta/kappa =", mp.nstr(b/kap, 12))
