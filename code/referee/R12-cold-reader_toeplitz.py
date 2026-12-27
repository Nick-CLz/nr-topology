#!/usr/bin/env python3
"""R12-cold-reader: independent check of the criterion of Section 9.2 of paper/main.tex for 5 <= n <= 29 (and n = 3, 4), and the failure at n = 30.

    OMP_NUM_THREADS=1 python3 R12-cold-reader_toeplitz.py

The paper covers (0,2] by intervals [a0,b0] on which T(a0) + T(b0) - rho0 I is positive definite, rho0 = largest row sum of T(b0) - T(a0),
and decides this with exact integers.  Here the same criterion is tested in a different way: g_k(C) is computed from the recurrence of
Lemma 9.4 in the variable C (not from the multinomial formula), the smallest eigenvalue is computed with numpy in double precision, and an
interval is accepted only if   lambda_min(T(a0)+T(b0)) - rho0 > SAFETY = 1e-8,  which is far larger than the rounding errors (about 1e-14).
So this is NUMERICAL evidence with a margin, not a proof.  The intervals are found adaptively and need not be those of the paper."""
import numpy as np
from math import factorial
SAFETY = 1e-8

def polys(m):
    """coefficients of g_k, k = 0..m, as arrays (index = power of C): q_{j+2} = ((m-j)^2 - k^2) q_j / (4 (j+1)(j+2)), downwards from the top q_{m-k}"""
    out = []
    for k in range(m + 1):
        q = [0.0] * (m - k + 1); q[m - k] = float(factorial(m) // (factorial(k) * factorial(m - k))); j = m - k - 2
        while j >= 0:
            q[j] = q[j + 2] * 4 * (j + 1) * (j + 2) / ((m - j) ** 2 - k * k); j -= 2
        out.append(np.array(q))
    return out

def entries(m, g, C):
    """P_0 = 1/m and P_k = beta_k(C)/(m^2 - k^2), 1 <= k < m; for C = 0 the limits 0 or 1/(m^2-k^2)"""
    P = np.empty(m); P[0] = 1 / m
    for k in range(1, m):
        if C == 0: b = float((m - k) % 2)
        else:
            j = np.arange(m - k + 1); w = g[k] * C ** j; b = (j * w).sum() / w.sum()
        P[k] = b / (m * m - k * k)
    return P

idx = lambda m: np.abs(np.subtract.outer(np.arange(m), np.arange(m)))

if __name__ == '__main__':
    counts, worst_all = {}, {}
    for n in range(3, 30):
        m = n - 1; g = polys(m); I = idx(m)
        a, h, cnt, worst = 0.0, 0.25, 0, np.inf; Pa = entries(m, g, 0)
        while a < 2:
            b = min(2.0, a + h); Pb = entries(m, g, b); D = Pb - Pa
            assert D.min() >= -1e-15                                             # beta_k nondecreasing
            margin = np.linalg.eigvalsh((Pa + Pb)[I])[0] - D[I].sum(axis=1).max()
            if margin > SAFETY: cnt += 1; worst = min(worst, margin); a, Pa = b, Pb; h *= 1.25
            else:
                h /= 2; assert h > 1e-6, (n, a)
        top = entries(m, g, 2.0); assert np.abs(top[1:] - 1 / (2 * m - 1)).max() < 1e-13
        counts[n] = cnt; worst_all[n] = worst
    print('criterion of Section 9.2 satisfied on a covering of (0,2] for n = 3..29')
    print('  number of intervals (this program):', counts)
    print('  smallest accepted margin:', f'{min(worst_all.values()):.2e}')
    m = 29; g = polys(m); I = idx(m); lam = np.linalg.eigvalsh(entries(m, g, 0.745)[I])[0]
    print(f'n = 30: smallest eigenvalue of T(0.745) = {lam:.4e}'); assert lam < -1e-4
    m = 28; g = polys(m); I = idx(m); grid = np.linspace(0.6, 0.9, 1201)
    v = [np.linalg.eigvalsh(entries(m, g, c)[I])[0] for c in grid]
    print(f'n = 29: smallest eigenvalue of T(C) for 0.6 <= C <= 0.9: {min(v):.4e} at C = {grid[int(np.argmin(v))]:.4f}')
