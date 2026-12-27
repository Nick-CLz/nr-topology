#!/usr/bin/env python3
"""R03-toeplitz, part 7 (NUMERICAL, double precision).  No file of the repository is read.

Question: can the criterion displayed in Section 9.2,
        T(a0) - rho0 I positive definite,  rho0 = largest row sum of T(b0) - T(a0),          (L)
cover (0,2] with as few intervals as the paper reports (373 for n = 29)?

For a0 in [0,2] let b*(a0) = sup{ b0 : rho0(a0,b0) < lambda_min(T(a0)) } (the largest admissible
right end).  If b* is nondecreasing, the greedy cover (always take b0 = b*(a0)) has the smallest
possible number of intervals.  The script checks the monotonicity of b* on a grid of 2001 points
and counts the intervals of the greedy cover in floating point.  Result: 533 intervals for n = 29
(the same number as the exact greedy certificate of part 2), so 373 intervals are not possible
with (L); the number in the paper belongs to the centred criterion (M) of part 5.
"""
import os
import sys
from math import factorial

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np


def gam(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))


def tvec(m, C):
    t = np.empty(m)
    t[0] = 1.0 / m
    for k in range(1, m):
        if C == 0:
            t[k] = ((m - k) % 2) / (m * m - k * k)
            continue
        g = d = 0.0
        for l in range((m - k) // 2 + 1):
            e = m - 2 * l - k
            term = gam(m, k, l) * C ** e
            g += term
            d += e * term
        t[k] = d / g / (m * m - k * k)
    return t


def lam_min(t):
    m = len(t)
    idx = np.abs(np.subtract.outer(np.arange(m), np.arange(m)))
    return np.linalg.eigvalsh(t[idx])[0]


def rowsum(d):
    m = len(d)
    pre = np.concatenate([[0.0], np.cumsum(d[1:])])
    return max(pre[i] + pre[m - 1 - i] for i in range(m))


def bstar(m, a, ta, lm):
    lo, hi = a, 4.0
    if rowsum(tvec(m, hi) - ta) < lm:
        return hi
    for _ in range(50):
        mid = (lo + hi) / 2
        if rowsum(tvec(m, mid) - ta) < lm:
            lo = mid
        else:
            hi = mid
    return lo


ok = True
for n in (12, 20, 28, 29):
    m = n - 1
    As = np.linspace(0, 2, 2001)
    bs = []
    for a in As:
        ta = tvec(m, a)
        bs.append(bstar(m, a, ta, lam_min(ta)))
    bs = np.array(bs)
    viol = int(np.sum(np.diff(bs) < -1e-12))
    a = 0.0
    cnt = 0
    while a < 2:
        ta = tvec(m, a)
        a = bstar(m, a, ta, lam_min(ta))
        cnt += 1
    print("n = %2d: b* nondecreasing on the grid: %s; greedy number of intervals for (L): %d; shortest admissible step %.3e" % (
        n, viol == 0, cnt, float(np.min(bs - As))))
    ok = ok and viol == 0
print("RESULT:", "b* is nondecreasing (greedy is optimal for (L))" if ok else "b* is not monotone on the grid")
sys.exit(0)
