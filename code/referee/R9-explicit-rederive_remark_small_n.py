#!/usr/bin/env python3
"""R9-explicit-rederive_remark_small_n.py

Checks bearing on Remark rem:sharpconvex ("for 3 <= n <= 1200 the sequence (d_k) fails to be convex for some pairs
as soon as e^{2 y_2} drops below a threshold which lies between 1e-2 n^3 and 1e-1 n^3") and on the sentence of
Section 10 it refers to ("... convex for all tested pairs with y_2 >= y_n^* and not convex for some pair below,
where e^{y_n^*}/n^{3/2} in [0.11, 0.32]", n in {4, 8, 19, 50, 100, 300, 607, 1200}).

 (S1) EXACT (Fractions): n = 3.  D_1 = cosh 2D - (4/3) cosh L_1 + 1/3 with L_1 = log(cosh y_1/cosh y_2) <= D, and
      cosh 2D - (4/3) cosh D + 1/3 = (2/3)(3 cosh D + 1)(cosh D - 1) > 0: (d_k) is convex for ALL y_1 > y_2 >= 0.
      We verify the polynomial identity and test rational points down to y_2 = 0.
 (S2) mpmath 40 digits (numerical evidence): for n = 4, 5, 6, 7 the sequence (d_k) is convex on a fine grid of
      X = e^{2 y_2} in [1, 2 n^3] and D in [1e-8, 30]  (no failure found at all), plus the D -> 0 limit.
      (S2b): denser scan for n = 5, 6, 7 near the unit circle (y_2 in [0, 1.2], D in [1e-4, 4]).
 (S3) EXACT (Fractions): certificates of NON-convexity for n = 8 (D_2 < 0 at X = 3, e^{-D} = 999/1000) and of
      convexity lost exactly where predicted for n = 19, 50 (X = 0.03 n^3 fails, X = 0.06 n^3 holds on the test set).
 (S4) EXACT (Fractions): the paper's Step 2 (convexity of u_k = cosh L_k) FAILS at X = n^3/2 (n = 20, 40) although
      (d_k) is still convex there: the proof structure of the paper cannot reach below about (2/3) n^3.
 (S5) FLOAT64: reproduction of the Section-10 experiment (140-point geometric grid y_2 in [0.05, 30],
      mD in {0.1, 0.3, 1, 3, 10, 30}) with an independent, cancellation-free evaluation: y_n^*, e^{y_n^*}/n^{3/2},
      and the number of failing grid values of y_2.
"""
import os
import sys
import time
from fractions import Fraction as Fr
from math import comb

import mpmath as mp
import numpy as np
from scipy.special import gammaln, logsumexp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import nrcore  # noqa: E402,F401  (kept for parity with the other scripts; evaluation below is independent)

t0 = time.time()
ok = True


def check(cond, msg):
    global ok
    if not cond:
        ok = False
        print("  FAIL:", msg)
    return cond


def exact_seq(n, X, sigma):
    """exact rationals: (u_k), (d_k), (D_j, j=1..n) for X = e^{2y_2}, sigma = e^{-D}."""
    m = n - 1
    t2 = Fr(1) / X
    t1 = sigma * sigma / X
    u = []
    for k in range(m + 1):
        cf = [comb(m, b) * comb(m, b + k) for b in range(m - k + 1)]
        R = sigma**(-(m - k)) * sum(c * t1**b for b, c in enumerate(cf)) / sum(c * t2**b for b, c in enumerate(cf))
        u.append((R + 1 / R) / 2)
    d = [(sigma**m + sigma**(-m)) / 2] + [Fr(n - k, n) * u[k] for k in range(1, m + 1)] + [Fr(0), Fr(0)]
    Dj = [None] + [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 1)]
    return u, d, Dj


SIG = [Fr(10**6 - 1, 10**6), Fr(999, 1000), Fr(99, 100), Fr(9, 10), Fr(3, 4), Fr(1, 2), Fr(1, 4), Fr(1, 50), Fr(1, 10**6)]

# ---------------------------------------------------------------- (S1)
import sympy as sp  # noqa: E402
cD = sp.symbols('c')
check(sp.expand((2 * cD**2 - 1) - sp.Rational(4, 3) * cD + sp.Rational(1, 3) - sp.Rational(2, 3) * (3 * cD + 1) * (cD - 1)) == 0,
      "(S1) identity cosh 2D - (4/3) cosh D + 1/3 = (2/3)(3c+1)(c-1)")
cnt = 0
for X in [Fr(1), Fr(1001, 1000), Fr(3, 2), Fr(2), Fr(5), Fr(27), Fr(54)]:
    for s in SIG:
        u, d, Dj = exact_seq(3, X, s)
        check(all(Dj[j] >= 0 for j in range(1, 4)) and Dj[1] > 0, f"(S1) n=3 X={X} sigma={s}")
        cnt += 1
print(f"[exact] (S1) n = 3: identity ok; (d_k) convex with D_1 > 0 at {cnt} rational points incl. y_2 = 0: {ok}")

# ---------------------------------------------------------------- (S2)
mp.mp.dps = 40


def minratio_mp(n, X, D):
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


def min_w_mp(n, X):
    """D -> 0 limit: min_j second difference of w_k = c_k b_k^2 (w_0 = m^2), divided by y_2^2-scale (1 - 1/X)^2."""
    m = n - 1
    t = 1 / mp.mpf(X)
    b = []
    for k in range(m + 1):
        num = sum(comb(m, bb) * comb(m, bb + k) * bb * t**bb for bb in range(m - k + 1))
        den = sum(comb(m, bb) * comb(m, bb + k) * t**bb for bb in range(m - k + 1))
        b.append((m - k) - 2 * num / den)
    w = [mp.mpf(m * m)] + [mp.mpf(n - k) / n * b[k]**2 for k in range(1, m + 1)] + [mp.mpf(0)]
    return min(w[j - 1] - 2 * w[j] + w[j + 1] for j in range(1, m)) / (1 - t)**2


DSS = [mp.mpf(10)**e for e in (-8, -6, -5, -4, -3)] + [mp.mpf(v) for v in
       ('0.003', '0.01', '0.02', '0.05', '0.1', '0.15', '0.25', '0.4', '0.6', '0.8', '1', '1.3', '1.8', '2.5', '4', '7', '12', '30')]
for n in (4, 5, 6, 7):
    XS = [mp.mpf(1)] + [1 + mp.mpf(10)**e for e in (-8, -6, -4, -3)] + \
         [mp.mpf(2 * n**3)**(mp.mpf(i) / 240) for i in range(1, 241)]
    best = (mp.inf, None, None)
    best0 = (mp.inf, None)
    for X in XS:
        if X > 1:
            v0 = min_w_mp(n, X)
            if v0 < best0[0]:
                best0 = (v0, X)
        for D in DSS:
            v = minratio_mp(n, X, D)
            if v < best[0]:
                best = (v, X, D)
    good = best[0] >= 0 and best0[0] > 0
    check(good, f"(S2) n={n}: non-convexity found, contradicting the referee's claim")
    print(f"[mp 40 digits] (S2) n={n}: min_j D_j/D_j^0 over {len(XS)} x {len(DSS)} grid = {mp.nstr(best[0], 6)} "
          f"(at X={mp.nstr(best[1], 8)}, D={mp.nstr(best[2], 4)}); D->0 limit: min normalised second difference of w = "
          f"{mp.nstr(best0[0], 6)} (at X={mp.nstr(best0[1], 8)})  -> convex everywhere on the grid: {good}   t={time.time()-t0:.1f}s")

# (S2b) denser scan near the unit circle for n = 5, 6, 7 (where the D -> 0, y_2 -> 0 margin is smallest)
for n in (5, 6, 7):
    best = (mp.inf, None, None)
    for iy in range(0, 49):
        y2 = mp.mpf(iy) / 40                       # y_2 in [0, 1.2]
        X = mp.exp(2 * y2)
        for iD in range(0, 40):
            D = mp.mpf(10)**(-4 + mp.mpf(iD) * (4 + mp.log10(4)) / 39)     # D in [1e-4, 4], geometric
            v = minratio_mp(n, X, D)
            if v < best[0]:
                best = (v, y2, D)
    check(best[0] >= 0, f"(S2b) n={n}: non-convexity near the unit circle")
    print(f"[mp 40 digits] (S2b) n={n}: y_2 in [0, 1.2] (49 values) x D in [1e-4, 4] (40 values): min_j D_j/D_j^0 = "
          f"{mp.nstr(best[0], 6)} at y_2 = {mp.nstr(best[1], 4)}, D = {mp.nstr(best[2], 4)}   t={time.time()-t0:.1f}s")

# ---------------------------------------------------------------- (S3)
u, d, Dj = exact_seq(8, Fr(3), Fr(999, 1000))
neg = [j for j in range(1, 9) if Dj[j] < 0]
check(neg == [2], f"(S3) n=8, X=3, e^-D=999/1000: expected exactly D_2 < 0, got negative indices {neg}")
print(f"[exact] (S3) n=8, X=3, e^(-D)=999/1000: negative second differences at j in {neg}; D_2 = {float(Dj[2]):.6e} (exact sign)")
for n in (19, 50):
    for cnum, expect_fail in ((Fr(3, 100), True), (Fr(6, 100), False)):
        X = cnum * n**3
        anyneg = False
        for s in (Fr(10**6 - 1, 10**6), Fr(999, 1000), Fr(99, 100), Fr(9, 10), Fr(1, 2), Fr(1, 10)):
            u, d, Dj = exact_seq(n, X, s)
            anyneg |= any(Dj[j] < 0 for j in range(1, n + 1))
        check(anyneg == expect_fail, f"(S3) n={n} X={cnum} n^3: non-convex somewhere = {anyneg}, expected {expect_fail}")
        print(f"[exact] (S3) n={n}, X = {cnum} n^3, six rational values of e^(-D): some D_j < 0: {anyneg}")

# ---------------------------------------------------------------- (S4)
for n in (20, 40):
    X = Fr(n**3, 2)
    u, d, Dj = exact_seq(n, X, Fr(999, 1000))
    d2u = [u[j - 1] - 2 * u[j] + u[j + 1] for j in range(1, n - 1)]
    negu = [j + 1 for j, v in enumerate(d2u) if v < 0]
    dconv = all(Dj[j] >= 0 for j in range(1, n + 1))
    check(len(negu) > 0 and dconv, f"(S4) n={n}")
    print(f"[exact] (S4) n={n}, X = n^3/2, e^(-D) = 999/1000: u_(j-1) - 2u_j + u_(j+1) < 0 at j in {negu}, "
          f"while all D_j >= 0: {dconv}")


# ---------------------------------------------------------------- (S5)
class Seq:
    def __init__(self, n):
        self.n = n
        m = self.m = n - 1
        j = np.arange(m + 1)
        lb = gammaln(m + 1) - gammaln(j + 1) - gammaln(m - j + 1)
        K, B = np.meshgrid(np.arange(m + 1), np.arange(m + 1), indexing='ij')
        self.logcoef = np.where(B <= m - K, lb[np.minimum(B, m)] + lb[np.minimum(B + K, m)], -np.inf)
        self.B = B.astype(float)
        self.k = np.arange(m + 1).astype(float)
        self.c = 1.0 - np.arange(n + 1) / n

    def minratio(self, y2, D):
        n, m = self.n, self.m
        T = self.logcoef - self.B * (2.0 * y2)
        pi = np.exp(T - logsumexp(T, axis=1)[:, None])
        sm = (pi * np.expm1(-2.0 * D * self.B)).sum(axis=1)
        dl = np.where(sm > -0.5, -np.log1p(np.maximum(sm, -0.5)), 0.0)
        if np.any(sm <= -0.5):
            with np.errstate(divide='ignore'):
                dl2 = -logsumexp(np.log(pi) - 2.0 * D * self.B, axis=1)
            dl = np.where(sm > -0.5, dl, dl2)
        A = (m - self.k) * D
        L = A - dl
        if A[0] > 1300:
            return np.nan
        E = np.zeros(n + 1)
        E0 = np.zeros(n + 1)
        E[:m + 1] = self.c[:m + 1] * 2.0 * np.sinh(L / 2.0)**2
        E0[:m + 1] = self.c[:m + 1] * 2.0 * np.sinh(A / 2.0)**2
        E[0] = E0[0]
        jj = np.arange(1, m)
        return np.min((E[jj - 1] - 2 * E[jj] + E[jj + 1]) / (E0[jj - 1] - 2 * E0[jj] + E0[jj + 1]))


ygrid = np.geomspace(0.05, 30.0, 140)
print("[float] (S5) reproduction of the Section-10 'convexity threshold' experiment:")
ratios = []
for n in (4, 8, 19, 50, 100, 300, 607, 1200):
    m = n - 1
    s = Seq(n)
    fails = np.array([any(s.minratio(yb, mD / m) < -1e-9 for mD in (0.1, 0.3, 1.0, 3.0, 10.0, 30.0)) for yb in ygrid])
    if fails.any():
        ystar = ygrid[np.where(fails)[0].max() + 1]
        ytrue_lo = ygrid[np.where(fails)[0].max()]
    else:
        ystar = ygrid[0]
        ytrue_lo = None
    ratios.append(np.exp(ystar) / n**1.5)
    print(f"   n={n:5d}: failing grid values of y_2: {int(fails.sum()):3d} of 140;  y_n^* = {ystar:.4f};  e^(y*)/n^1.5 = {np.exp(ystar)/n**1.5:.3f}"
          + (f";  last failing y_2 = {ytrue_lo:.4f} (e^y/n^1.5 = {np.exp(ytrue_lo)/n**1.5:.3f})" if ytrue_lo else
             ";  NO failing pair at all: 'not convex for some pair below' is vacuous") + f"   t={time.time()-t0:.1f}s")
print(f"   range of e^(y*)/n^1.5 over the eight n: [{min(ratios):.3f}, {max(ratios):.3f}]   (paper: [0.11, 0.32]);  "
      f"squares: [{min(ratios)**2:.4f}, {max(ratios)**2:.4f}]  (Remark: between 1e-2 and 1e-1)")
print("RESULT:", "ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED", f"  total time {time.time()-t0:.1f}s")
sys.exit(0 if ok else 1)
