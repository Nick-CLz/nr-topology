#!/usr/bin/env python3
"""R1-prelim-pair_fejer.py -- referee checks for the Fejer-kernel facts of Section 2.3 and Remark rem:forced.

  (F1) 1 + 2 sum_{k=1}^{m} (1-k/n) cos(k t) = (1/n) (sin(n t/2)/sin(t/2))^2           [EXACT via Chebyshev/sympy, n <= 9; MP]
  (F2) F_n(0) = n; zeros exactly at t in (2 pi/n) Z \\ 2 pi Z (root count of the associated polynomial)   [EXACT, n <= 12]
  (F3) extremal property: T >= 0, degree <= n-1, mean 1  ==>  T(0) <= n, equality only for F_n.
       (i)  random T = |P|^2/||P||^2 (Fejer-Riesz form), T(0) <= n                         [float]
       (ii) linear programme: maximise T(0) over real trigonometric polynomials (cos AND sin terms) of
            degree <= n-1 with mean 1 that are >= 0 on a fine grid.  The optimum must be ~ n and the
            optimiser ~ F_n (coefficients 2(1-k/n), sine coefficients 0).                   [float, scipy HiGHS]
  (F4) consequence used in Remark rem:forced: with multipliers gamma_k instead of c_k the directed identity
       reads sum_{j != i} K^gamma = n' - T_gamma(0) (+ zero-point terms), checked in R1-prelim-pair_pair.py.
No absolute paths; nothing is read or written.  Runtime: a few seconds.
"""
import sys
import random

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import linprog

FAILS = []


def report(name, ok, extra=''):
    print(('PASS  ' if ok else 'FAIL  ') + name + (('   ' + extra) if extra else ''))
    if not ok:
        FAILS.append(name)


# (F1) exact: with z = e^{it}:  sum_{|k|<n} (1-|k|/n) z^k = (1/n) |1 + z + ... + z^{n-1}|^2
z = sp.symbols('z')
ok = True
for n in range(1, 13):
    lhs = sum(sp.Rational(n - abs(k), n) * z ** (k + n - 1) for k in range(-(n - 1), n))     # times z^{n-1}
    geo = sum(z ** j for j in range(n))
    # |geo|^2 on |z|=1 is geo(z) * geo(1/z);  times z^{n-1}:
    rhs = sp.expand(geo * sum(z ** (n - 1 - j) for j in range(n))) / n
    ok &= sp.expand(lhs - rhs) == 0
report('(F1a) sum_{|k|<n}(1-|k|/n) z^k = (1/n)|1+z+...+z^{n-1}|^2 on |z|=1, n=1..12 [EXACT]', ok)

mp.mp.dps = 50
rng = random.Random(7)
worst = mp.mpf(0)
for n in (2, 3, 4, 5, 10, 37, 200):
    m = n - 1
    for _ in range(20):
        t = mp.mpf(rng.uniform(-7, 7))
        lhs = 1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cos(k * t) for k in range(1, m + 1))
        rhs = (mp.sin(n * t / 2) / mp.sin(t / 2)) ** 2 / n
        worst = max(worst, abs(lhs - rhs))
    # value at 0 and zeros
    v0 = 1 + 2 * mp.fsum((1 - mp.mpf(k) / n) for k in range(1, m + 1))
    if abs(v0 - n) > mp.mpf(10) ** -40:
        FAILS.append('F_n(0) = n')
    for l in range(1, n):
        t = 2 * mp.pi * l / n
        v = 1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cos(k * t) for k in range(1, m + 1))
        if abs(v) > mp.mpf(10) ** -40:
            FAILS.append('F_n(2 pi l/n) = 0')
report('(F1b) closed form of F_n at random angles; F_n(0)=n; F_n(2 pi l/n)=0 for l=1..n-1 [MP]', worst < mp.mpf(10) ** -40,
       'max abs err = ' + mp.nstr(worst, 3))

# (F2) zeros exactly: z^{n-1} F_n = (1/n) (1+z+...+z^{n-1})^2 has the 2(n-1) roots = nontrivial n-th roots of unity (double)
ok = True
for n in range(2, 13):
    geo = sp.Poly(sum(z ** j for j in range(n)), z)
    # geo = prod_{l=1}^{n-1} (z - omega^l): its roots on the unit circle are exactly the nontrivial n-th roots of unity,
    # and geo(1) = n != 0.  Check gcd structure exactly: (z - 1) * geo = z^n - 1.
    ok &= sp.expand((z - 1) * geo.as_expr() - (z ** n - 1)) == 0
    ok &= geo.eval(1) == n
report('(F2) zeros of F_n on the circle = n-th roots of unity other than 1 (since (z-1)(1+...+z^{n-1}) = z^n-1) [EXACT]', ok)

# (F3i) random Fejer-Riesz polynomials
npr = np.random.default_rng(11)
worst_gap = np.inf
for n in (2, 3, 4, 7, 16, 50):
    for _ in range(2000):
        p = npr.normal(size=n) + 1j * npr.normal(size=n)
        ratio = abs(p.sum()) ** 2 / (np.abs(p) ** 2).sum()       # T(0)/mean(T) for T = |P|^2
        worst_gap = min(worst_gap, n - ratio)
    p = np.ones(n) * (0.3 - 0.4j)                                # the equality case P = c(1+z+..+z^{n-1})
    ratio = abs(p.sum()) ** 2 / (np.abs(p) ** 2).sum()
    if abs(ratio - n) > 1e-9:
        FAILS.append('equality case')
report('(F3i) T=|P|^2, deg P <= n-1: T(0)/mean(T) <= n, equality for P = c(1+...+z^{n-1}) [float]', worst_gap > -1e-9,
       'min (n - ratio) over samples = %.3e' % worst_gap)

# (F3ii) LP relaxation on a fine grid, general (not necessarily even) real trigonometric polynomials
ok = True
lines = []
for n in (2, 3, 4, 5, 6, 8, 11):
    m = n - 1
    N = 512 * n                                                  # grid contains all Fejer zeros and their neighbourhoods
    th = 2 * np.pi * np.arange(N) / N
    k = np.arange(1, m + 1)
    C = np.cos(np.outer(th, k))
    S = np.sin(np.outer(th, k))
    # variables: a_1..a_m, b_1..b_m;  T = 1 + sum a_k cos + b_k sin >= 0 on the grid;  maximise T(0) = 1 + sum a_k
    A_ub = -np.hstack([C, S])
    b_ub = np.ones(N)
    cost = -np.concatenate([np.ones(m), np.zeros(m)])
    res = linprog(cost, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * (2 * m), method='highs')
    if res.status != 0:
        ok = False
        lines.append('n=%d LP failed: %s' % (n, res.message))
        continue
    val = 1 - res.fun
    a, b = res.x[:m], res.x[m:]
    dev = max(np.abs(a - 2 * (1 - k / n)).max(), np.abs(b).max())
    lines.append('n=%2d: LP max T(0) = %.6f (n = %d), max |coeff - Fejer coeff| = %.2e' % (n, val, n, dev))
    ok &= (val >= n - 1e-7) and (val <= n * (1 + 1e-3)) and dev < 2e-2
report('(F3ii) LP over nonnegative-on-grid trig. polynomials of degree <= n-1, mean 1: max T(0) ~ n, optimiser ~ F_n [float]', ok)
for ln in lines:
    print('        ' + ln)

# uniqueness of the maximiser: on a grid the optimal set is a small polytope around F_n whose size shrinks like the
# mesh width (nonnegativity at the two neighbours of each Fejer zero only forces |T'| = O(mesh) there)
lines = []
ok = True
for n in (3, 5):
    m = n - 1
    k = np.arange(1, m + 1)
    devs = []
    for mult in (64, 256, 1024):
        N = mult * n
        th = 2 * np.pi * np.arange(N) / N
        A_ub = -np.hstack([np.cos(np.outer(th, k)), np.sin(np.outer(th, k))])
        res = linprog(-np.concatenate([np.ones(m), np.zeros(m)]), A_ub=A_ub, b_ub=np.ones(N),
                      bounds=[(None, None)] * (2 * m), method='highs')
        devs.append(max(np.abs(res.x[:m] - 2 * (1 - k / n)).max(), np.abs(res.x[m:]).max()))
    lines.append('n=%d: distance of the LP optimiser from F_n for mesh 2pi/(64n), 2pi/(256n), 2pi/(1024n): %.2e, %.2e, %.2e'
                 % (n, devs[0], devs[1], devs[2]))
    ok &= devs[2] < devs[0] and devs[2] < 5e-3
report('(F3iii) the LP optimiser converges to F_n as the grid is refined (uniqueness of the extremal polynomial) [float]', ok)
for ln in lines:
    print('        ' + ln)

print()
print('FAILED CHECKS:', FAILS if FAILS else 'none')
sys.exit(1 if FAILS else 0)
