# U1 / s10: adversarial search for a violation of calV > 0 (m >= 8), of N >= 0, and what happens for 2 <= m <= 7 (Remark 9.8, (43) with tau in place of ell)
import numpy as np, time, warnings
from math import factorial
from scipy.optimize import minimize
warnings.filterwarnings('ignore')
t0 = time.time(); rng = np.random.default_rng(8)
def logg_beta(m, C):
    """log g_k and beta_k, all terms positive"""
    LG = np.empty(m + 1); BE = np.empty(m + 1); lc = np.log(C)
    for k in range(m + 1):
        l = np.arange((m - k)//2 + 1); e = m - 2*l - k
        ln = np.array([np.log(float(factorial(m)//(factorial(int(a))*factorial(int(a + k))*factorial(int(m - 2*a - k))))) for a in l]) + e*lc
        M = ln.max(); w = np.exp(ln - M); LG[k] = M + np.log(w.sum()); BE[k] = (w*e).sum()/w.sum()
    return LG, BE
e2 = lambda v: 2*np.sinh(np.minimum(np.abs(v), 600)/2)**2
def ratio(m, C2, tau, cos, ck, Fn):
    """min over theta of (calV)/(cosh(m tau)-1); infinitesimal form for tau = 0"""
    a, b = logg_beta(m, C2)
    if tau < 1e-7: q = b**2/m**2; return (1 + cos[:, 1:] @ (ck*q)[1:])                      # second-order term only: relevant at the zeros of F_n
    L = logg_beta(m, C2*np.exp(tau))[0] - a; Mx = m*tau; s = min(1.0, 500/Mx); 
    den = e2(Mx); return (den + cos[:, 1:] @ (ck*e2(L))[1:] + Fn)/den
for m in (2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16, 24, 40):
    n = m + 1; k = np.arange(m + 1); ck = 1 - k/n; th = np.unique(np.concatenate([np.linspace(0, np.pi, 12*n + 1), 2*np.pi*np.arange(1, n//2 + 1)/n])); th = th[th <= np.pi + 1e-12]
    cos = np.cos(np.outer(th, k)); cos[:, 1:] *= 2; Fn = np.sin(n*th/2)**2; Fn = np.divide(Fn, n*np.sin(th/2)**2, out=np.full_like(Fn, float(n)), where=np.sin(th/2) > 1e-12)
    zer = np.array([np.argmin(abs(th - 2*np.pi*j/n)) for j in range(1, n//2 + 1)])
    best = (9., None); binf = (9., None)
    for c in np.concatenate([np.geomspace(1e-6, .1, 25), np.linspace(.1, 2, 60), np.linspace(2, 6, 25)]):
        v = ratio(m, c, 0, cos, ck, Fn)[zer].min(); binf = min(binf, (float(v), round(float(c), 4)))
        for tau in (1e-3, .03, .1, .2, .35, .5, .8, 1.2, 2, 3.5):
            v = ratio(m, c, tau, cos, ck, Fn).min(); best = min(best, (float(v), (float(c), tau)), key=lambda q: q[0])
    f = lambda p: float(ratio(m, np.exp(np.clip(p[0], -20, 3)), 1e-4 + np.exp(np.clip(p[1], -12, 2)), cos, ck, Fn).min()); s = minimize(f, [np.log(best[1][0]), np.log(best[1][1])], method='Nelder-Mead', options={'maxiter': 80 if m > 12 else 200})
    print(f'  m = {m:2d}: min calV/(cosh(m tau)-1): grid {best[0]:+.4f} at (C_2, tau) = {best[1]}, refined {s.fun:+.4f} at ({np.exp(s.x[0]):.4f}, {np.exp(s.x[1]):.4f});  tau -> 0 at zeros of F_n: {binf[0]:+.4f} at C = {binf[1]}   {time.time() - t0:.0f} s', flush=True)
    if m >= 8 or m <= 4: assert best[0] > 0 and s.fun > 0 and binf[0] > 0
