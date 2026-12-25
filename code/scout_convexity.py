"""Checks of the Fejer-convexity mechanism.
(1) S_inf pair kernel: V_inf(tau,th) = d_0 + 2 sum_{k>=1} d_k cos(k th), d_k = (1-k/n) cosh((m-k) tau), k=0..n.
    Fejer: = sum_{k>=0} Delta^2 d_k * (sin((k+1)th/2)/sin(th/2))^2  >= Delta^2 d_0 > 0  if (d_k) convex.
(2) S_alpha (H=infinity-type limit) pair term positivity, f_k(r) = r^k (alpha + r^2)^(m-k), weights r^(2m).
(3) Full problem (H=0): is d_k = (1-k/n) cosh(psi_k(y1)-psi_k(y2)) convex in k?  (expected: NO near k=0)
"""
import numpy as np
from scipy.special import gammaln, logsumexp

def check1(n, taus):
    m = n-1; k = np.arange(0, n+3)
    worst = np.inf; okconv = True
    ths = np.linspace(1e-9, np.pi, 4001)
    for tau in taus:
        d = np.where(k <= n, (1-k/n)*np.cosh((m-k)*tau), 0.0)
        d2 = d[:-2] - 2*d[1:-1] + d[2:]
        okconv &= bool((d2 >= -1e-12*np.abs(d).max()).all())
        V = d[0] + 2*(d[1:n][None, :]*np.cos(np.outer(ths, k[1:n]))).sum(axis=1)
        worst = min(worst, (V.min() - d2[0])/max(d2[0], 1e-300))
    return okconv, worst

def check2(n, alpha, trials=20000, seed=0):
    rng = np.random.default_rng(seed); m = n-1; k = np.arange(1, m+1)
    mn = np.inf
    for _ in range(trials):
        r, s = np.exp(rng.uniform(-4, 4, 2)); th = rng.uniform(0, np.pi)
        if rng.random() < 0.5: s = r*np.exp(rng.uniform(-1, 1)*10**rng.uniform(-4, -1))
        lf = lambda x: k*np.log(x) + (m-k)*np.log(alpha + x*x)
        d = lf(r) - lf(s)
        c = 2*(1-k/n)*np.cos(k*th)
        # pair = s^(2m) K(r,s) + r^(2m) K(s,r); normalise by s^(2m)+r^(2m)
        a = 2*m*np.log(s); b = 2*m*np.log(r); M = max(a, b)
        val = np.exp(a-M)*(1 + (c*np.exp(np.clip(d, -700, 700))).sum()) + np.exp(b-M)*(1 + (c*np.exp(np.clip(-d, -700, 700))).sum())
        # use log-safe evaluation instead when exponents are large
        la = a + d; lb = b - d
        val = np.exp(a-M) + np.exp(b-M) + (c*(np.exp(la-M) + np.exp(lb-M))).sum()
        mn = min(mn, val)
    return mn

def psi_table(n, ys):
    m = n-1
    lb = gammaln(m+1) - gammaln(np.arange(m+1)+1) - gammaln(m-np.arange(m+1)+1)
    out = np.empty((len(ys), n))            # k = 0..m
    for k in range(0, m+1):
        bb = np.arange(0, m-k+1)
        out[:, k] = logsumexp((lb[bb] + lb[bb+k])[None, :] + np.outer(ys, 2*bb + k - m), axis=1)
    return out

def check3(n, pairs):
    m = n-1; res = []
    for (y1, y2) in pairs:
        P = psi_table(n, np.array([y1, y2]))
        dl = P[0] - P[1]
        k = np.arange(0, n)
        d = (1-k/n)*np.cosh(dl)
        d = np.r_[d, 0.0, 0.0]
        d0alt = np.cosh(m*(y1-y2))
        dd = d.copy(); dd[0] = d0alt
        d2 = dd[:-2] - 2*dd[1:-1] + dd[2:]
        neg = np.where(d2 < -1e-13*np.abs(dd).max())[0]
        ths = np.linspace(1e-9, np.pi, 8*n+1)
        V = dd[0] + 2*(dd[1:n][None, :]*np.cos(np.outer(ths, k[1:n]))).sum(axis=1)
        res.append((y1, y2, len(neg), (neg.min(), neg.max()) if len(neg) else None, V.min(), d0alt - np.cosh(dl[0])))
    return res

if __name__ == '__main__':
    for n in (3, 4, 7, 19, 60, 607, 2000):
        ok, w = check1(n, [1e-3, 1e-2, 0.05, 0.2, 1.0, 3.0])
        print(f"(1) n={n}: d_k convex: {ok};  min_th V_inf - Delta^2 d_0 >= 0 (relative slack {w:.3e})")
    for n in (4, 19, 100):
        for alpha in (0.0, 0.3, 1.0, 5.0):
            print(f"(2) n={n} alpha={alpha}: min normalised pair term over random (r,s,th): {check2(n, alpha):.3e}")
    for n in (19, 100):
        print(f"(3) n={n}: (y1,y2, #negative second differences, range of k, min_th V/(2(rs)^m), cosh(m tau)-cosh(delta_0))")
        for r in check3(n, [(0.5, 0.4), (1.0, 0.9), (1.0, 0.5), (2.0, 1.0), (3.0, 2.9), (0.2, 0.0), (6.0, 5.0)]):
            print("    ", r)
