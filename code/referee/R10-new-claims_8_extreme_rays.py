#!/usr/bin/env python3
"""R10-new-claims, part 8: Theorem thm:cosine on the extreme rays of the cone of its hypothesis.

If phi is continuous on [0,m^2], m times differentiable on (0,m^2) and (-1)^j phi^(j) >= 0 (0 <= j <= m), then phi^(m-1) is monotone
and differentiable everywhere, hence absolutely continuous on compact subintervals, and Taylor's formula at the right end gives
    phi(nu) = sum_{j<m} C_j (m^2-nu)^j + int (a-nu)_+^{m-1} dmu(a),   C_j >= 0,  dmu = (-1)^m phi^(m)(a) da/(m-1)! >= 0
(first on [eps, m^2-eps], then by a limit).  So the theorem is equivalent to the nonnegativity of
    S_a(theta)  = sum_{|k|<=m} c_|k| (a-k^2)_+^{m-1} e^{ik theta},  0 < a <= m^2,      and of
    P_j(theta)  = sum_{|k|<=m} c_|k| (m^2-k^2)^j e^{ik theta},      0 <= j <= m-1.
These functions are only m-2 times continuously differentiable (S_a), so they are the worst cases that the hypotheses admit.
Fixed point arithmetic with B bits (integers), so that values as small as e^{-c m} are resolved.

    python3 R10-new-claims_8_extreme_rays.py [n_min n_max]        default 2 30
"""
import sys
import time

import mpmath as mp
import numpy as np

t0 = time.time()
lo_n, hi_n = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (2, 30)
B = 700
mp.mp.prec = B + 60
ONE = 1 << B


def fx(v):
    return int(mp.nint(mp.ldexp(v, B)))


ok = True
glob = None
for n in range(lo_n, hi_n + 1):
    m = n - 1
    T = 6 * n if n <= 20 else 3 * n
    th = [mp.pi * i / T for i in range(T + 1)]                # contains all multiples of pi/n (zeros of F_n) and pi
    cosm = np.array([[fx(mp.cos(k * t)) for t in th] for k in range(m + 1)], dtype=object)      # (k, theta)
    # a-values: per node interval ((i-1)^2, i^2] a uniform grid including the right end and points close to both ends
    per = 12 if n <= 20 else 6
    A = []
    for i in range(1, m + 1):
        l, h = mp.mpf((i - 1) ** 2), mp.mpf(i * i)
        A += [l + (h - l) * mp.mpf(q) / per for q in range(1, per + 1)] + [l + (h - l) * mp.mpf(10) ** (-6), h - (h - l) * mp.mpf(10) ** (-6)]
    W = np.zeros((len(A), m + 1), dtype=object)               # weights normalised by a^{m-1}, times c_k and the factor 2 for k >= 1
    for ia, a in enumerate(A):
        for k in range(m + 1):
            v = (1 - mp.mpf(k * k) / a)
            v = v ** (m - 1) if v > 0 else mp.mpf(0)
            if m == 1:                                        # (a-nu)_+^0 = 1 for nu < a
                v = mp.mpf(1) if k * k < a else mp.mpf(0)
            W[ia, k] = fx((1 if k == 0 else 2) * (1 - mp.mpf(k) / n) * v)
    S = W.dot(cosm)                                           # scaled by 2^(2B)
    mn = S.min()
    ia, it = np.unravel_index(np.argmin(S), S.shape)
    tol = -(ONE << 60)                                        # rounding: about 2^-(B-60) relative
    good = mn >= tol
    W2 = np.zeros((m, m + 1), dtype=object)
    for j in range(m):
        for k in range(m + 1):
            v = (1 - mp.mpf(k * k) / mp.mpf(m * m)) ** j if (k < m or j > 0) else mp.mpf(1)
            W2[j, k] = fx((1 if k == 0 else 2) * (1 - mp.mpf(k) / n) * v)
    S2 = W2.dot(cosm)
    mn2 = S2[1:].min() if m > 1 else S2.min()
    good = good and S2.min() >= tol
    ok = ok and good
    val = mp.ldexp(mp.mpf(int(mn)), -2 * B)
    val2 = mp.ldexp(mp.mpf(int(mn2)), -2 * B)
    if n <= 12 or n % 5 == 0 or not good:
        print(f"n={n:3d}: {'OK ' if good else 'NEGATIVE'}  {S.size} values of S_a: min S_a/a^(m-1) = {mp.nstr(val, 6):>14s} at a = {mp.nstr(A[ia], 8)}, "
              f"theta/pi = {it}/{T};  (m^2-nu)^j, j>=1: min {mp.nstr(val2, 6)}")
# negative control: exponent m-2 instead of m-1 (one derivative less) must fail for small n
neg = {}
for n in (3, 4):
    m = n - 1
    best = 1.0
    for a in np.linspace(0.01, m * m, 4000):
        k = np.arange(m + 1)
        v = np.where(k * k < a, np.maximum(a - k * k, 0.0) ** (m - 2), 0.0) / a ** (m - 2)
        w = (1 - k / n) * v * np.where(k == 0, 1, 2)
        best = min(best, float((w @ np.cos(np.outer(k, np.linspace(0, np.pi, 721)))).min()))
    neg[n] = best
print("negative control, exponent m-2:", {k: round(v, 4) for k, v in neg.items()})
ok = ok and all(v < -1e-3 for v in neg.values())
print(f"elapsed {time.time() - t0:.1f} s")
print("ALL PASS" if ok else "SOME CHECK FAILED")
sys.exit(0 if ok else 1)
