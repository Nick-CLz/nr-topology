# Direct search for solutions of E_1=...=E_m=0 (Theorem 1.4): random starts, Levenberg-Marquardt.
# For H>=-1 only regular n-gons should appear; for H<-1 (norm^2 = n(-1-H)) irregular ones should be found.
import numpy as np, sys
from math import factorial
from scipy.optimize import least_squares
gam = lambda m, k, l: factorial(m)/(factorial(l)*factorial(l+k)*factorial(m-2*l-k))
def system(n, H, rho):
    m = n-1; co = [[(l, gam(m, k, l), m-2*l-k) for l in range((m-k)//2+1)] for k in range(1, m+1)]
    def f(v):
        x = v[:n]+1j*v[n:]; x = x*rho/np.linalg.norm(x); y = abs(x)**2; A = H+1+y; out = []
        s = rho/np.sqrt(n)                                       # typical modulus, for scaling
        for k in range(1, m+1):
            sc = sum(g*s**(2*l+k)*(abs(H+1)+s*s)**e for l, g, e in co[k-1])
            E = (x**k*sum(g*y**l*A**e for l, g, e in co[k-1])).sum()/sc
            out += [E.real, E.imag]
        return np.array(out+[np.linalg.norm(v)-1, 0.0])
    return f
def irregular(v, n):
    x = v[:n]+1j*v[n:]; x = x/np.linalg.norm(x)*np.sqrt(n); p = x**n
    d = min(abs(x[i]-x[j]) for i in range(n) for j in range(i))
    return not (abs(p-p[0]).max() < 1e-4 and d > 1e-3)
rng = np.random.default_rng(7)
starts = int(sys.argv[1])
for n in range(3, 10):
    for H, rhos in [(-1.0, [1.0]), (-0.97, [.2, 1.0]), (-0.5, [.7, 1.6]), (-1.3, [np.sqrt(n*.3)])]:
        for rho in rhos:
            f = system(n, H, rho); sol = irr = 0
            for _ in range(starts):
                v = rng.normal(size=2*n)
                if rng.random() < .4: v[:n] *= np.exp(rng.normal(size=n)); 
                v /= np.linalg.norm(v)
                r = least_squares(f, v, method='lm', xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=400)
                if np.abs(r.fun).max() < 1e-11:
                    sol += 1; irr += irregular(r.x, n)
            print("n=%d H=%5.2f rho=%.3f: starts %d, solutions %d, irregular %d" % (n, H, rho, starts, sol, irr), flush=True)
