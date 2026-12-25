#!/usr/bin/env python3
"""R9-explicit-rederive_small_facts.py

Three small facts quoted in referee/R9-explicit-rederive.md.

 (F1) EXACT.  Near the unit circle (y_2 -> 0+, D << y_2) the sign of the second difference D_2 of (d_k) is the
      sign of T_2 := c_1 k_1^2 - 2 c_2 k_2^2 + c_3 k_3^2, k_j = m^2 - j^2, because h_k'/h_k = (m^2-k^2) y/(2m-1) + O(y^3).
      n T_2 = -2 (2n^3 - 16n^2 + n + 78): positive for 4 <= n <= 7, negative for all n >= 8.
      The expansion of h_k'/h_k is also tested numerically (mpmath).
 (F2) FLOAT64.  D -> 0 convexity threshold Xstar0(n) of (d_k) for EVERY n in 8..80: Xstar0(n)/n^3 is strictly
      increasing, and the failure set in X is the whole interval (1, Xstar0(n)) (on a 400-point grid).
 (F3) EXACT/closed form.  The paper's displayed chain for D <= 1 with 2n^3 replaced by c n^3 and the paper's own
      bounds reads 1/(3c) + 1/(2 c^2 n) <= (5/12)(1 - 1/(c n))^2; the binding case is n = 3, where it is
      13 a^2 + 66 a - 45 <= 0 with a = 1/c, i.e. c >= 1.6425...
"""
import sys
import time
from fractions import Fraction as Fr
from math import comb, sqrt

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.special import gammaln, logsumexp

t0 = time.time()
ok = True


def check(cond, msg):
    global ok
    if not cond:
        ok = False
        print("  FAIL:", msg)
    return cond


# ------------------------------------------------------------------ (F1)
n = sp.symbols('n')
m = n - 1
expr = sp.expand((n - 1) * (m**2 - 1)**2 - 2 * (n - 2) * (m**2 - 4)**2 + (n - 3) * (m**2 - 9)**2)
check(sp.expand(expr + 2 * (2 * n**3 - 16 * n**2 + n + 78)) == 0, "(F1) factorisation")
pos = [N for N in range(4, 3001) if -2 * (2 * N**3 - 16 * N**2 + N + 78) > 0]
check(pos == [4, 5, 6, 7], f"(F1) sign pattern: positive for {pos}")
# cubic 2n^3 - 16n^2 + n + 78 is increasing for n >= 6 (derivative 6n^2 - 32n + 1 > 0) and positive at n = 8
check(all(6 * N * N - 32 * N + 1 > 0 for N in range(6, 50)) and 2 * 8**3 - 16 * 64 + 8 + 78 > 0, "(F1) monotone tail")
print(f"[exact] (F1) n*T_2 = {sp.factor(expr)};  T_2 > 0 exactly for n in {pos} (checked up to 3000; the cubic is "
      f"increasing for n >= 6 and positive at n = 8, so T_2 < 0 for all n >= 8)")
mp.mp.dps = 40
worst = mp.mpf(0)
for N in (4, 7, 8, 15):
    M = N - 1
    for k in range(0, M):
        y = mp.mpf('1e-6')
        h = sum(comb(M, b) * comb(M, b + k) * mp.exp((2 * b + k - M) * y) for b in range(M - k + 1))
        hp = sum(comb(M, b) * comb(M, b + k) * (2 * b + k - M) * mp.exp((2 * b + k - M) * y) for b in range(M - k + 1))
        worst = max(worst, abs(hp / h / y - mp.mpf(M * M - k * k) / (2 * M - 1)))
check(worst < mp.mpf(10)**(-8), "(F1) expansion of h_k'/h_k at 0")
print(f"[mp 40 digits] (F1) |(h_k'/h_k)(y)/y - (m^2-k^2)/(2m-1)| at y = 1e-6, n in (4,7,8,15), all k: max = {mp.nstr(worst, 3)}")


# ------------------------------------------------------------------ (F2)
def minsd(N, X):
    M = N - 1
    j = np.arange(M + 1)
    lb = gammaln(M + 1) - gammaln(j + 1) - gammaln(M - j + 1)
    K, B = np.meshgrid(np.arange(M + 1), np.arange(M + 1), indexing='ij')
    lc = np.where(B <= M - K, lb[np.minimum(B, M)] + lb[np.minimum(B + K, M)], -np.inf)
    T = lc - B * np.log(X)
    pi = np.exp(T - logsumexp(T, axis=1)[:, None])
    b = (M - np.arange(M + 1)) - 2 * (pi * B).sum(axis=1)
    w = np.zeros(N + 1)
    w[:M + 1] = (1 - np.arange(M + 1) / N) * b**2
    w[0] = M * M
    jj = np.arange(1, M)
    return np.min(w[jj - 1] - 2 * w[jj] + w[jj + 1])


prev = 0.0
mono = True
interval = True
vals = {}
for N in range(8, 81):
    xs = np.geomspace(1.05, 2.0 * N**3, 400)
    v = np.array([minsd(N, x) for x in xs])
    neg = np.where(v < 0)[0]
    i = neg[-1]
    a, b_ = xs[i], xs[i + 1]
    interval &= bool(np.all(np.diff(neg) == 1)) and neg[0] == 0
    for _ in range(40):
        mid = sqrt(a * b_)
        if minsd(N, mid) < 0:
            a = mid
        else:
            b_ = mid
    r = a / N**3
    mono &= r > prev
    prev = r
    vals[N] = r
check(mono and interval, "(F2)")
print(f"[float] (F2) Xstar0(n)/n^3, n = 8..80: strictly increasing: {mono}; failure set is the whole interval below it: "
      f"{interval};  values n=8: {vals[8]:.5f}, 10: {vals[10]:.5f}, 20: {vals[20]:.5f}, 40: {vals[40]:.5f}, 80: {vals[80]:.5f}   t={time.time()-t0:.1f}s")

# ------------------------------------------------------------------ (F3)
a = sp.symbols('a', positive=True)
cond = sp.expand(108 * (sp.Rational(5, 12) * (1 - a / 3)**2 - (a / 3 + a**2 / 6)))      # >= 0 required
check(sp.expand(cond - (45 - 66 * a - 13 * a**2)) == 0, "(F3) quadratic")
aroot = (-66 + sqrt(66**2 + 4 * 13 * 45)) / 26
print(f"[exact] (F3) n = 3: condition is 45 - 66a - 13a^2 >= 0 (a = 1/c), i.e. c >= {1/aroot:.4f}")
for c in (Fr(33, 20), Fr(2)):
    good = all(Fr(1, 3) / c + Fr(1, 2) / (c * c * N) <= Fr(5, 12) * (1 - Fr(1) / (c * N))**2 for N in range(3, 2001))
    check(good, f"(F3) c={c}")
    print(f"[exact] (F3) c = {c}: 1/(3c) + 1/(2c^2 n) <= (5/12)(1 - 1/(cn))^2 for all 3 <= n <= 2000: {good}")
check(not (Fr(1, 3) / Fr(8, 5) + Fr(1, 2) / (Fr(8, 5)**2 * 3) <= Fr(5, 12) * (1 - Fr(1) / (Fr(8, 5) * 3))**2), "(F3) c = 1.6 should fail")
print("RESULT:", "ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED", f"  total time {time.time()-t0:.1f}s")
sys.exit(0 if ok else 1)
