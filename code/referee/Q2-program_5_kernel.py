#!/usr/bin/env python3
"""Checker Q2-program, part (d), second half: the refined kernel V* with the functions u_k of Lemma lem:chord.   NUMERICAL.

phi(t) = sum_p A_p e^{(2p-d)t}, A_p >= 0, d = m-k;  q = sqrt(v^2 phi^2-phi'^2), u' = q/phi^2,
M(phi;tau) = phi(t)/phi(s)+phi(s)/phi(t)+phi(t)phi(s)(u(t)-u(s))^2,  t-s = tau;    V* = cosh(m tau) + sum_k c_k M_k cos k theta.
By translation (which only rescales the A_p) we may take s = -tau/2, t = tau/2.

 1. For every pair (d,v^2) that occurs for n = 6..10 and a grid of tau the smallest and the largest value of M over all A >= 0 are
    determined by optimisation (many starting points, single exponentials included); comparison with the two bounds of the lemma.
 2. Since the M_k can be chosen independently of each other, the smallest possible V* at (tau,theta) is
    cosh(m tau)+sum c_k(Mmin_k (cos k theta)_+ - Mmax_k (cos k theta)_-).  Its minimum over (tau,theta), divided by tau^2, is the
    infimum of V*/tau^2 over ALL systems with deg g_k <= m-k; it is compared with the infimum of W/tau^2.
 3. Random systems: V*/tau^2 at random tau for all theta on a grid.
 4. Extreme explicit systems (all phi_k single exponentials): V* against W, with 30 digits, at the minimum of W/tau^2.
usage: python3 Q2-program_5_kernel.py
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import time
import numpy as np, mpmath as mp
from scipy.optimize import minimize
t00 = time.time()
rng = np.random.default_rng(20261227)
# composite Gauss-Legendre rule (10 panels of 16 nodes on [-1,1]); a single rule with 48 nodes is not enough for d = 8, tau = 2.5
_x, _w = np.polynomial.legendre.leggauss(16)
GX = np.concatenate([(_x+2*i+1)/10-1 for i in range(10)]); GW = np.concatenate([_w/10]*10)

def Mfun(loga, d, v2, tau):
    """M for coefficient vectors exp(loga) (last axis of length d+1); q^2 = (v phi-phi')(v phi+phi') is evaluated without cancellation"""
    lam = 2*np.arange(d+1)-d; v = np.sqrt(v2)
    loga = loga-loga.max(-1, keepdims=True)
    A = np.exp(loga)
    ex = np.exp(np.multiply.outer(lam, GX*tau/2))              # (d+1, nodes)
    f = A@ex; q = np.sqrt((A*(v-lam))@ex*((A*(v+lam))@ex))
    du = (q/f**2)@GW*tau/2
    a = A@np.exp(-lam*tau/2); b = A@np.exp(lam*tau/2)
    return a/b+b/a+a*b*du**2

def lower(v2, tau): return 2+v2*tau**2
def upper(d, v2, tau):
    if d == 0: return 2+v2*tau**2
    de = d*np.sqrt(2-d*d/v2); return 2+2*v2/de**2*(np.cosh(de*tau)-1)

pairs = sorted({(d, float(d*d)) for d in range(1, 9)} | {(7, 62.), (5, 33.), (3, 23.)})
taus = np.r_[np.arange(1, 41)*.02, .8954, .4654288, .5470241, .2832783, .246623, 1., 1.2, 1.6, 2., 2.5]; taus.sort()    # contains the minima of W/tau^2 for n = 8, 9, 10
tab = {}
viol = 0.; closest = {}
for d, v2 in pairs:
    lo = np.empty(len(taus)); hi = np.empty(len(taus))
    for it, tau in enumerate(taus):
        # random and structured starting points, evaluated together
        S = [np.where(np.arange(d+1) == j, 0., -40.) for j in range(d+1)]
        S += [np.where((np.arange(d+1) == i) | (np.arange(d+1) == j), 0., -40.)+np.where(np.arange(d+1) == j, w, 0.) for i in range(d+1) for j in range(i+1, d+1) for w in (-4., -2., -1., 0., 1., 2., 4.)]
        S = np.array(S+list(rng.normal(0, 1, (300, d+1))*rng.choice([.5, 2, 5, 12], (300, 1))))
        val = Mfun(S, d, v2, tau)
        res = []
        for sg in (1, -1):
            best = (sg*val).min()
            for i in np.argsort(sg*val)[:3]:
                r = minimize(lambda z: sg*float(Mfun(z, d, v2, tau)), np.maximum(S[i], -12), method="L-BFGS-B", bounds=[(-40, 40)]*(d+1), options=dict(maxiter=60))
                best = min(best, r.fun)
            res.append(sg*best)
        lo[it], hi[it] = res
    L, U = lower(v2, taus), np.array([upper(d, v2, t) for t in taus])
    rl = (lo-L)/(v2*taus**2); ru = (U-hi)/(v2*taus**2)
    viol = min(viol, ((lo-L)/L).min(), ((U-hi)/U).min()); tab[d, v2] = (lo, hi)
    j = int(np.argmin(abs(taus-.5470241)))
    print("d=%d v^2=%2g: (Mmin-lower bound)/(v tau)^2 = %.1e, (upper bound-Mmax)/(v tau)^2 = %.1e at tau=0.547;  smallest over the grid %.1e, %.1e" % (d, v2, rl[j], ru[j], rl.min(), ru.min()))
print("no violation of the lemma beyond rounding: smallest value of (M-bound)/bound with the right sign: %.1e   (%.0f s)" % (viol, time.time()-t00))
assert viol > -1e-12

def speeds(n):
    v = {k: float((n-1-k)**2) for k in range(1, n)}
    if n == 10: v.update({2: 62., 4: 33., 6: 23.})
    return v

def Wval(n, tau, th):
    m = n-1; v = speeds(n); s = np.cosh(m*tau)*np.ones_like(th)
    for k in range(1, n):
        c = 1-k/n; ck = np.cos(k*th); d = m-k
        s += c*np.where(ck > 0, lower(v[k], tau), upper(d, v[k], tau))*ck
    return s

print("infimum of V*/tau^2 over all systems (optimised coefficients), and of W/tau^2:")
for n in range(6, 11):
    m = n-1; v = speeds(n); th = np.linspace(0, np.pi, 6001); best = (np.inf,); bW = (np.inf,)
    for it, tau in enumerate(taus):
        s = np.cosh(m*tau)*np.ones_like(th)
        for k in range(1, n):
            ck = np.cos(k*th); c = 1-k/n
            if m == k: s += 2*c*ck; continue
            lo, hi = tab[m-k, v[k]]; s += c*np.where(ck > 0, lo[it], hi[it])*ck
        w = Wval(n, tau, th)
        assert (s-w).min() > -1e-11*np.cosh(m*tau)
        i = s.argmin(); best = min(best, (s[i]/tau**2, tau**2, th[i]/np.pi)); i = w.argmin(); bW = min(bW, (w[i]/tau**2, tau**2, th[i]/np.pi))
    print("  n=%2d: min V*/tau^2 = %.4f (tau^2=%.4f, theta=%.4f pi);   min W/tau^2 = %.4f (tau^2=%.4f, theta=%.4f pi)" % ((n,)+best+bW))
print("  (on the grid of tau; infima that belong to tau -> 0 are listed at the smallest tau of the grid)")

print("random systems:")
for n in range(6, 11):
    m = n-1; v = speeds(n); th = np.linspace(0, np.pi, 60*n+1); C = np.cos(np.multiply.outer(np.arange(1, n), th)); best = (np.inf,); N = 4000
    for _ in range(N):
        tau = rng.uniform(.02, 6)/m if rng.random() < .7 else rng.uniform(.05, .8); s = np.cosh(m*tau)*np.ones_like(th)
        sc = rng.choice([.3, 2, 6, 15])
        for k in range(1, n):
            d = m-k; M = 2. if d == 0 else float(Mfun(rng.normal(0, 1, d+1)*sc+np.where(rng.random(d+1) < .4, -30, 0), d, v[k], tau))
            s += (1-k/n)*M*C[k-1]
        i = s.argmin(); best = min(best, (s[i]/tau**2, tau**2, th[i]/np.pi))
    print("  n=%2d: %d systems and pairs (r,s), %d angles each: smallest V*/tau^2 = %.4f (tau^2=%.4f, theta=%.4f pi)" % ((n, N, len(th))+best))
    assert best[0] > 0

mp.mp.dps = 30
print("extreme systems (single exponentials: g_k = 1 for cos k theta < 0; g_k = y^((m-k)/2) resp. y^((m-k-1)/2) for cos k theta > 0), theta=pi:")
for n, T in ((8, "0.0802466026"), (9, "0.2166260225"), (10, "0.2992353192")):
    m = n-1; v = speeds(n); tau = mp.sqrt(mp.mpf(T)); s = mp.cosh(m*tau); w = mp.cosh(m*tau)
    for k in range(1, n):
        d = m-k; ck = (-1)**k; c = mp.mpf(n-k)/n; v2 = mp.mpf(v[k])
        lam = -d if ck < 0 else (0 if d % 2 == 0 else 1)
        phi = lambda t: mp.exp(lam*t); mu = mp.sqrt(v2-lam*lam)  # q = mu*phi, u = -(mu/lam) e^{-lam t} (lam != 0), mu t (lam = 0)
        du = mu*tau if lam == 0 else mu/lam*(mp.exp(lam*tau/2)-mp.exp(-lam*tau/2))
        M = phi(tau)+1/phi(tau)+phi(tau/2)*phi(-tau/2)*du**2
        s += c*M*ck
        if ck > 0 or d == 0: b = 2+v2*tau**2
        else: de = d*mp.sqrt(2-d*d/v2); b = 2+2*v2/de**2*(mp.cosh(de*tau)-1)
        w += c*b*ck
    print("  n=%2d, tau^2=%s: V*/tau^2 = %s,  W/tau^2 = %s" % (n, T, mp.nstr(s/tau**2, 10), mp.nstr(w/tau**2, 10)))
print("total time %.0f s" % (time.time()-t00))
