#!/usr/bin/env python3
"""R9-explicit-rederive_threshold.py

How far can "the convexity method" go?  FLOAT64 exploration (log-scale evaluation, cancellation-free second
differences), with an mpmath (40 digits) confirmation of the located thresholds for n <= 60.
NUMERICAL EVIDENCE ONLY.

For X = e^{2 y_2} >= 1 and D = y_1 - y_2 > 0 let (d_k) be the sequence of Theorem thm:convex.
  rho(X, D)   := min_{1<=j<=m-1} D_j / D_j^0     (D_j^0 > 0 the ideal second difference, delta = 0);
  rho_u(X, D) := min_{1<=j<=m-1} (u_{j-1} - 2u_j + u_{j+1}) / (same with delta = 0)   (the paper's Step 2).
(d_k) is convex  <=>  rho >= 0   (the indices j >= m are always fine).
Reported per n:
  Xstar(n)   = sup { X : rho(X, D) < 0 for some D on the grid }      "true" convexity threshold of (d_k)
  Xstar0(n)  = the same in the limit D -> 0 (second differences of w_k = c_k b_k(y_2)^2, w_0 = m^2)
  Xu(n)      = sup { X : rho_u < 0 for some D }                     where the paper's Step 2 stops being true
  compared with  2 n^3 (paper),  X_R9(n) = (n-1)(3n^2-13n+16)/4 (referee's proof),  n^3/18 (first-order asymptotics).
"""
import os
import sys
import time

import numpy as np
from scipy.special import gammaln, logsumexp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import nrcore  # noqa: E402  (trusted helper; used only for a cross-check of log h_k)

t0 = time.time()


class Seq:
    def __init__(self, n):
        self.n = n
        m = self.m = n - 1
        j = np.arange(m + 1)
        lb = gammaln(m + 1) - gammaln(j + 1) - gammaln(m - j + 1)
        K, B = np.meshgrid(np.arange(m + 1), np.arange(m + 1), indexing='ij')
        valid = B <= m - K
        self.logcoef = np.where(valid, lb[np.minimum(B, m)] + lb[np.minimum(B + K, m)], -np.inf)
        self.B = B.astype(float)
        self.k = np.arange(m + 1).astype(float)
        self.c = 1.0 - np.arange(n + 1) / n

    def weights(self, X):
        T = self.logcoef - self.B * np.log(X)          # log(coef_b t^b), t = 1/X
        ls = logsumexp(T, axis=1)
        return np.exp(T - ls[:, None]), ls

    def delta(self, pi, D):
        # delta_k = -log sum_b pi_b e^{-2 D b}; log1p form (accurate for small D) unless the sum is close to -1
        sm = (pi * np.expm1(-2.0 * D * self.B)).sum(axis=1)
        out = np.empty_like(sm)
        small = sm > -0.5
        out[small] = -np.log1p(sm[small])
        if not np.all(small):
            with np.errstate(divide='ignore'):
                lp = np.log(pi[~small])
            out[~small] = -logsumexp(lp - 2.0 * D * self.B[~small], axis=1)
        return out

    def rho(self, X, D, pi=None):
        """returns (rho, j_at_min, rho_u, j_at_min_u)."""
        n, m = self.n, self.m
        if pi is None:
            pi, _ = self.weights(X)
        dl = self.delta(pi, D)
        A = (m - self.k) * D
        L = A - dl
        chm1 = 2.0 * np.sinh(L / 2.0)**2             # cosh L_k - 1, k = 0..m
        chm1_0 = 2.0 * np.sinh(A / 2.0)**2           # ideal
        E = np.zeros(n + 1)
        E[:m + 1] = self.c[:m + 1] * chm1
        E[0] = chm1_0[0]                             # d_0 = cosh(mD)
        E0 = np.zeros(n + 1)
        E0[:m + 1] = self.c[:m + 1] * chm1_0
        jj = np.arange(1, m)                         # 1..m-1
        Dj = E[jj - 1] - 2 * E[jj] + E[jj + 1]
        Dj0 = E0[jj - 1] - 2 * E0[jj] + E0[jj + 1]
        r = Dj / Dj0
        du = chm1[jj - 1] - 2 * chm1[jj] + chm1[jj + 1]
        du0 = chm1_0[jj - 1] - 2 * chm1_0[jj] + chm1_0[jj + 1]
        ru = du / du0
        i = int(np.argmin(r))
        iu = int(np.argmin(ru))
        return r[i], i + 1, ru[iu], iu + 1

    def rho0(self, X, pi=None):
        """D -> 0 limit: second differences of w_k = c_k b_k^2 (w_0 = m^2), and of b_k^2 (paper's Step 2)."""
        n, m = self.n, self.m
        if pi is None:
            pi, _ = self.weights(X)
        beta = 2.0 * (pi * self.B).sum(axis=1)
        b = (m - self.k) - beta
        w = np.zeros(n + 1)
        w[:m + 1] = self.c[:m + 1] * b**2
        w[0] = m * m
        w0 = np.zeros(n + 1)
        w0[:m + 1] = self.c[:m + 1] * (m - self.k)**2
        jj = np.arange(1, m)
        r = (w[jj - 1] - 2 * w[jj] + w[jj + 1]) / (w0[jj - 1] - 2 * w0[jj] + w0[jj + 1])
        ru = (b[jj - 1]**2 - 2 * b[jj]**2 + b[jj + 1]**2) / 2.0
        i = int(np.argmin(r))
        iu = int(np.argmin(ru))
        return r[i], i + 1, ru[iu], iu + 1


# cross-check of the float evaluation against nrcore.log_h at one point
s = Seq(12)
X, D = 37.0, 0.4
y2 = 0.5 * np.log(X)
psi = nrcore.log_h(12, [y2 + D, y2])
Lref = psi[0] - psi[1]
pi, _ = s.weights(X)
Lmine = (s.m - s.k) * D - s.delta(pi, D)
print(f"[float] cross-check L_k against nrcore.log_h (n=12): max abs diff = {np.max(np.abs(Lref - Lmine)):.2e}")


def refine(xs, vals, fun):
    """vals = fun on the geometric grid xs.  Largest grid X with fun < 0, refined by bisection towards the next
    grid point (fun is re-evaluated without any cache: one weight matrix in memory at a time).
    Returns (threshold or None, failure set on the grid is an interval starting at xs[0])."""
    neg = np.where(vals < 0)[0]
    if len(neg) == 0:
        return None, True
    i = neg[-1]
    a, b = xs[i], (xs[i + 1] if i + 1 < len(xs) else xs[i])
    for _ in range(40):
        mid = np.sqrt(a * b)
        if fun(mid) < 0:
            a = mid
        else:
            b = mid
    return a, bool(np.all(np.diff(neg) == 1))


print("   n |   Xstar0/n^3  (j) |  Xstar/n^3  (j, mD)  sqrt | X_R9/n^3 | Xu0/n^3  Xu/n^3 | first-order formula")
rows = []
NS = [3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 19, 25, 32, 50, 75, 100, 150, 200, 300, 450, 607, 900, 1200]
MDS = [1e-4, 1e-2, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0]
for n in NS:
    m = n - 1
    s = Seq(n)
    hi = 2.0 * n**3
    npts = 160 if n <= 100 else (90 if n <= 300 else 50)
    # grid values: one weight matrix per X, all D at once (memory: a few (m+1)^2 float arrays)
    xs0 = np.geomspace(1.05, hi, npts)          # D -> 0 limit (degenerate at X = 1, where all b_k vanish)
    xs1 = np.geomspace(1.0, hi, npts)           # finite D
    g0 = np.empty(npts)
    gu0 = np.empty(npts)
    for i, X in enumerate(xs0):
        r = s.rho0(X)
        g0[i], gu0[i] = r[0], r[2]
    g = np.empty((len(MDS), npts))
    gu = np.empty((len(MDS), npts))
    for i, X in enumerate(xs1):
        pi = s.weights(X)[0]
        for a_, mD in enumerate(MDS):
            r = s.rho(X, mD / m, pi)
            g[a_, i], gu[a_, i] = r[0], r[2]
        del pi
    x0, cont0 = refine(xs0, g0, lambda X: s.rho0(X)[0])
    xu0, _ = refine(xs0, gu0, lambda X: s.rho0(X)[2])
    best = (None, None, None)
    bestu = None
    for a_, mD in enumerate(MDS):
        D = mD / m
        xs_, _ = refine(xs1, g[a_], lambda X: s.rho(X, D)[0])
        if xs_ is not None and (best[0] is None or xs_ > best[0]):
            best = (xs_, s.rho(xs_ * 0.999, D)[1], mD)
        xu_, _ = refine(xs1, gu[a_], lambda X: s.rho(X, D)[2])
        if xu_ is not None and (bestu is None or xu_ > bestu):
            bestu = xu_
    j0 = s.rho0(x0 * 0.999)[1] if x0 else None
    xr9 = (n - 1) * (3 * n * n - 13 * n + 16) / 4.0
    P = (n - 1) * (n - 2)**2 / 2 - 2 * (n - 2) * (n - 3)**2 / 3 + (n - 3) * (n - 4)**2 / 4
    first = 4 * m * P / (6 * n - 16) if n >= 4 else float('nan')
    f = lambda v: "   none  " if v is None else f"{v / n**3:9.5f}"
    sq = "  -  " if best[0] is None else f"{np.sqrt(best[0] / n**3):.3f}"
    print(f"{n:5d}| {f(x0)} ({j0}) | {f(best[0])} ({best[1]}, {best[2]}) {sq} | {xr9 / n**3:8.5f} | {f(xu0)} {f(bestu)} | {first / n**3:8.5f}"
          + ("" if cont0 else "   [failure set in X not an interval]"))
    rows.append((n, x0, best[0], xu0, bestu))
    if time.time() - t0 > 135:
        print("   (time budget reached)")
        break

print(f"   1/18 = {1/18:.5f};   2/3 = {2/3:.5f}        t={time.time()-t0:.1f}s")

# ------------------------------------------------------------------------------------------------
# exact: the limit y_2 -> 0, D -> 0.  b_k(y) ~ kappa_k y with kappa_k = (m^2-k^2)/(2m-1), so for j >= 2 the sign of
# the second difference of (d_k) is the sign of  T_j := c_{j-1} kappa_{j-1}^2 - 2 c_j kappa_j^2 + c_{j+1} kappa_{j+1}^2.
from fractions import Fraction as Fr  # noqa: E402
first_neg = None
for n in range(4, 61):
    m = n - 1
    w = [Fr(n - k, n) * Fr(m * m - k * k)**2 for k in range(n + 1)]
    Tmin = min(w[j - 1] - 2 * w[j] + w[j + 1] for j in range(2, m)) if m >= 3 else None
    if Tmin is not None and Tmin < 0 and first_neg is None:
        first_neg = n
print(f"[exact] limit y_2 -> 0, D -> 0: min_j>=2 of the second difference of c_k (m^2-k^2)^2 is negative for the "
      f"first time at n = {first_neg}  (so for n >= {first_neg} convexity fails near the unit circle)")

# ------------------------------------------------------------------------------------------------
# mp confirmation of the sign change at the located D -> 0 thresholds, n <= 50
import mpmath as mp  # noqa: E402
from math import comb  # noqa: E402
mp.mp.dps = 40


def b_mp(n, X):
    m = n - 1
    t = 1 / mp.mpf(X)
    b = []
    for k in range(m + 1):
        num = sum(comb(m, bb) * comb(m, bb + k) * bb * t**bb for bb in range(m - k + 1))
        den = sum(comb(m, bb) * comb(m, bb + k) * t**bb for bb in range(m - k + 1))
        b.append((m - k) - 2 * num / den)
    return b


def rho0_mp(n, X):
    m = n - 1
    b = b_mp(n, X)
    w = [mp.mpf(n - k) / n * b[k]**2 for k in range(m + 1)] + [mp.mpf(0)]
    w[0] = mp.mpf(m * m)
    return min(w[j - 1] - 2 * w[j] + w[j + 1] for j in range(1, m))


okmp = True
for (n, x0, xs_, xu0, xu) in rows:
    if n > 50 or x0 is None:
        continue
    lo_, hi_ = rho0_mp(n, x0 * 0.995), rho0_mp(n, x0 * 1.005)
    good = (lo_ < 0) and (hi_ > 0)
    okmp &= good
    print(f"[mp 40 digits] n={n}: min_j second difference of w at 0.995*Xstar0: {mp.nstr(lo_, 5)}, "
          f"at 1.005*Xstar0: {mp.nstr(hi_, 5)}  -> sign change confirmed: {good}")


# mp scan for small n: is (d_k) convex for ALL pairs y_1 > y_2 >= 0 ?
def minDj_mp(n, X, D):
    m = n - 1
    t2 = 1 / mp.mpf(X)
    t1 = mp.exp(-2 * D) * t2
    L = []
    for k in range(m + 1):
        p1 = sum(comb(m, bb) * comb(m, bb + k) * t1**bb for bb in range(m - k + 1))
        p2 = sum(comb(m, bb) * comb(m, bb + k) * t2**bb for bb in range(m - k + 1))
        L.append((m - k) * D + mp.log(p1 / p2))
    d = [mp.cosh(m * D)] + [mp.mpf(n - k) / n * mp.cosh(L[k]) for k in range(1, m + 1)] + [mp.mpf(0)]
    best = mp.inf
    for j in range(1, m):
        q = n - j
        D0 = (2 * q * (mp.cosh(D) - 1) * mp.cosh((q - 1) * D) + 2 * mp.sinh(D) * mp.sinh((q - 1) * D)) / n
        best = min(best, (d[j - 1] - 2 * d[j] + d[j + 1]) / D0)
    return best


XS = [mp.mpf(1)] + [mp.mpf(1) + mp.mpf(10)**e for e in (-6, -4, -3, -2)] + \
     [mp.mpf(10)**(mp.mpf(i) / 40) for i in range(1, 161)]           # up to 1e4
DSS = [mp.mpf(10)**e for e in (-7, -5, -4, -3)] + [mp.mpf(v) for v in ('0.01', '0.03', '0.1', '0.2', '0.4', '0.7', '1',
                                                                       '1.5', '2.5', '4', '7', '12', '25')]
for n in (3, 4, 5, 6, 7, 8):
    best = (mp.inf, None, None)
    for X in XS:
        if X > 2 * n**3:
            break
        for D in DSS:
            v = minDj_mp(n, X, D)
            if v < best[0]:
                best = (v, X, D)
    print(f"[mp 40 digits] n={n}: min over X in [1, min(2n^3,1e4)] (165 values) and 17 values of D in [1e-7, 25] of "
          f"min_j D_j/D_j^0 = {mp.nstr(best[0], 8)}  at X = {mp.nstr(best[1], 8)}, D = {mp.nstr(best[2], 5)}"
          f"   -> {'convex on the whole grid' if best[0] >= 0 else 'NOT convex somewhere'}")
print("RESULT:", "mp confirmations ok" if okmp else "mp confirmation FAILED", f"  total time {time.time()-t0:.1f}s")
