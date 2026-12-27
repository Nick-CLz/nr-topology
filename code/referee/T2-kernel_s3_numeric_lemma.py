# High-precision numerical test of Lemma 9.3 (all k, 1<=m<=M) : extremal values of beta_k-kappa_k and beta_k/kappa_k.
# Scan in double precision (all sums have positive terms, so relative errors are ~1e-14), refine in 50 digits.
import sys, numpy as np
from math import lgamma
from mpmath import mp, mpf, sqrt, log, exp, factorial
mp.dps = 50
def logG(m, k):
    N = (m-k)//2
    return np.array([lgamma(m+1)-lgamma(N-i+1)-lgamma(N-i+k+1)-lgamma(m-2*(N-i)-k+1) for i in range(N+1)])
def beta_np(m, k, C):
    N = (m-k)//2; eps = (m-k) % 2; a = logG(m, k)
    E = a[None, :] + 2*np.log(C)[:, None]*np.arange(N+1)[None, :]
    E -= E.max(axis=1, keepdims=True); w = np.exp(E)
    return eps + 2*(w*np.arange(N+1)).sum(1)/w.sum(1)
def kappa_np(m, k, C): return (m*m-k*k)/(m+np.sqrt(k*k+4/C**2*(m*m-k*k)))
cache = {}
def coef(m, k):
    if (m, k) not in cache:
        N = (m-k)//2
        cache[(m, k)] = [factorial(m)/(factorial(N-i)*factorial(N-i+k)*factorial(m-2*(N-i)-k)) for i in range(N+1)]
    return cache[(m, k)]
def beta_mp(m, k, C):
    a = coef(m, k); y = C*C; s0 = s1 = mpf(0); p = mpf(1)
    for i, c in enumerate(a): s0 += c*p; s1 += i*c*p; p *= y
    return (m-k) % 2 + 2*s1/s0
def kappa_mp(m, k, C): return (m*m-k*k)/(m+sqrt(k*k+4/C**2*(m*m-k*k)))
def refine(f, l, r, sign):
    g = (sqrt(mpf(5))-1)/2; l, r = mpf(l), mpf(r)
    a = r-g*(r-l); b = l+g*(r-l); fa, fb = sign*f(a), sign*f(b)
    for _ in range(90):
        if fa > fb: r, b, fb = b, a, fa; a = r-g*(r-l); fa = sign*f(a)
        else: l, a, fa = a, b, fb; b = l+g*(r-l); fb = sign*f(b)
    return (l+r)/2
def ext(fnp, fmp, grid, sign):
    v = sign*fnp(grid); i = int(np.argmax(v)); l, r = grid[max(i-1, 0)], grid[min(i+1, len(grid)-1)]
    C = refine(fmp, l, r, sign); best = max([(sign*fmp(c), c) for c in (C, mpf(float(grid[0])), mpf(float(grid[-1])))], key=lambda t: t[0])
    return sign*best[0], best[1]
if __name__ == '__main__':
    m0, m1, step = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 1
    g1 = np.exp(np.linspace(np.log(1e-7), np.log(2.0), 4000)); g1[-1] = 2.0
    g2 = np.linspace(2.0, 4.0, 800)
    allmax = dict(evlo=(mpf(-9),), evup=(mpf(-9),), odlo=(mpf(9),), odup=(mpf(-9),), r2=(mpf(-9),), r2lo=(mpf(9),))
    print(" m | even: min(b-k)  [k, C]        max(b-k) [k, C]      | odd: min(b-k) [k,C]     max(b-k)-1     | C>=2: (max b/k -1)*(2m-3) [k,C]   min b/k -1")
    for m in range(m0, m1+1, step):
        ev_lo = ev_up = od_lo = od_up = rr = rl = None
        for k in range(m):
            d = lambda C: beta_np(m, k, C)-kappa_np(m, k, C); D = lambda C: beta_mp(m, k, C)-kappa_mp(m, k, C)
            q = lambda C: beta_np(m, k, C)/kappa_np(m, k, C); Q = lambda C: beta_mp(m, k, C)/kappa_mp(m, k, C)
            lo, up = ext(d, D, g1, -1), ext(d, D, g1, 1); r = ext(q, Q, g2, 1); r_ = ext(q, Q, g2, -1)
            if (m-k) % 2 == 0:
                if ev_lo is None or lo[0] < ev_lo[0]: ev_lo = (*lo, k)
                if ev_up is None or up[0] > ev_up[0]: ev_up = (*up, k)
            else:
                if od_lo is None or lo[0] < od_lo[0]: od_lo = (*lo, k)
                if od_up is None or up[0] > od_up[0]: od_up = (*up, k)
            if rr is None or r[0] > rr[0]: rr = (*r, k)
            if rl is None or r_[0] < rl[0]: rl = (*r_, k)
        s = lambda t: "%s [%d, %s]" % (mp.nstr(t[0], 10), t[2], mp.nstr(t[1], 6)) if t else "-"
        print("%3d | %s  %s | %s  %s | %s [%d, %s]  %s" % (m, s(ev_lo), s(ev_up), s(od_lo), mp.nstr(od_up[0]-1, 5), mp.nstr((rr[0]-1)*(2*m-3), 10), rr[2], mp.nstr(rr[1], 5), mp.nstr(rl[0]-1, 8)))
        ok = (ev_lo is None or (ev_lo[0] >= -mpf(1)/3 and ev_up[0] <= mpf(1)/3+mpf(10)**-45)) and od_lo[0] >= 0 and od_up[0] <= 1 and rl[0] >= 1 and (m == 1 or (rr[0]-1)*(2*m-3) <= 1)
        if not ok: print("     ^^^^ violates the statement of Lemma 9.3 (with the constants as written) for m =", m)
