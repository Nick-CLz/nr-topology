#!/usr/bin/env python3
"""Referee R06-products, part 8 (outside the core of the task: the STATEMENT of
Lemma lem:elementary is taken as given; its proof is not examined here).

 (E1) Remark rem:threshold: for m = 13, J = 2, sigma_1 = sigma_2 = 1/2, x = 12/25 the
      expression  F = a sigma + x min(sigma U, mu* U) - 2 x D q  of the lemma is
      negative (exact rational arithmetic), and the hypotheses other than
      m >= 29 are satisfied at this point.
 (E2) sanity check of the statement for m = 29, 30, 39 and J = 2, 3, 5
      (and m = 50, 100, 1000, 10^5, J = 2, 3, 5, 8):
      numerical minimum of F over 0 < x < 1 and
      max{1/2, theta_m/(theta_m+t)} <= sigma_j <= 1  (grid in x; all sigma_j equal on a
      grid, two-level configurations, random vectors).  NUMERICAL, doubles.
 (E3) Remark rem:threshold, 'in our experiments it held for 14 <= m <= 28':
      the same scan for m = 13..28 and J = 2..6.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('VECLIB_MAXIMUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import time
from fractions import Fraction as Fr

import numpy as np

t0 = time.time()
ok_all = True


def F_exact(m, x, sig):
    a = Fr(m, m + 1)
    t = 1 - x * x
    s = sum(sig)
    D = (1 - a * x) / t
    U = 2 * a * x - 1 + 2 * x * x * D * s
    mus = sum(sj * (1 + t - sj) / (1 - x * x * sj) for sj in sig)
    q = sum(sj * (2 - sj) for sj in sig)
    return a * s + x * min(s * U, mus * U) - 2 * x * D * q, U, t


# ---------------------------------------------------------------- (E1)
m = 13
x = Fr(12, 25)
val, U, t = F_exact(m, x, [Fr(1, 2), Fr(1, 2)])
th = Fr(8 * m + 4, 3 * m * m)
hyp = max(Fr(1, 2), th / (th + t)) <= Fr(1, 2)
ok = val < 0 and hyp
ok_all &= ok
print('(E1) m = 13, J = 2, sigma = (1/2, 1/2), x = 12/25: F = %s = %.6f < 0, U = %.4f, lower bound for sigma_j is 1/2: %s -> %s'
      % (val, float(val), float(U), hyp, 'OK (remark confirmed)' if ok else 'FAIL'))


# ---------------------------------------------------------------- (E2), (E3)
def F_vec(m, X, S):
    """X: array (nx,), S: array (nx, nconf, J) -> F of shape (nx, nconf)."""
    a = m / (m + 1.0)
    Xc = X[:, None]
    T = 1 - Xc * Xc
    s = S.sum(axis=2)
    D = (1 - a * Xc) / T
    U = 2 * a * Xc - 1 + 2 * Xc * Xc * D * s
    mus = (S * (1 + T[:, :, None] - S) / (1 - (Xc * Xc)[:, :, None] * S)).sum(axis=2)
    q = (S * (2 - S)).sum(axis=2)
    return a * s + Xc * np.minimum(s * U, mus * U) - 2 * Xc * D * q


def scan(m, J, nx=1500, rng=None):
    X = np.concatenate((np.linspace(0.0005, 0.9995, nx), 1 - np.logspace(-6, -3.5, 30)))
    X = np.unique(X)
    T = 1 - X * X
    th = (8 * m + 4) / (3.0 * m * m)
    lo = np.maximum(0.5, th / (th + T))
    confs = []
    lev = np.linspace(0.0, 1.0, 41)
    # all equal
    for u in lev:
        confs.append(np.repeat((lo + u * (1 - lo))[:, None], J, axis=1))
    # two-level: k entries at level u1, J-k at level u2
    for k in range(1, J):
        for u1 in lev[::4]:
            for u2 in lev[::4]:
                c = np.empty((len(X), J))
                c[:, :k] = (lo + u1 * (1 - lo))[:, None]
                c[:, k:] = (lo + u2 * (1 - lo))[:, None]
                confs.append(c)
    # random
    R = rng.random((60, J))
    for r in R:
        confs.append(lo[:, None] + r[None, :] * (1 - lo)[:, None])
    S = np.stack(confs, axis=1)
    Fv = F_vec(m, X, S)
    i, j = np.unravel_index(np.argmin(Fv), Fv.shape)
    return Fv[i, j], X[i], S[i, j]


rng = np.random.default_rng(11)
for m in (29, 30, 39):
    for J in (2, 3, 5):
        fmin, xmin, smin = scan(m, J, rng=rng)
        ok = fmin > 0
        ok_all &= ok
        print('(E2) m = %d, J = %d: min F = %.5f at x = %.4f, sigma = %s -> %s'
              % (m, J, fmin, xmin, np.array2string(smin, precision=4), 'OK' if ok else 'FAIL'))
for m in (50, 100, 1000, 10 ** 5):
    vals = []
    for J in (2, 3, 5, 8):
        fmin, xmin, smin = scan(m, J, rng=rng)
        vals.append('J=%d: %.4f (x=%.4f)' % (J, fmin, xmin))
        ok_all &= bool(fmin > 0)
    print('(E2) m = %d: min F  %s' % (m, ', '.join(vals)))

res = {}
for m in range(13, 29):
    res[m] = min(scan(m, J, nx=700, rng=rng)[0] for J in (2, 3, 4, 5, 6))
neg = [m for m in res if res[m] <= 0]
ok = (neg == [13])
ok_all &= ok
print('(E3) min F over the scan, J = 2..6: ' + ', '.join('m=%d: %.4f' % (m, res[m]) for m in sorted(res)))
print('     m with a nonpositive value: %s -> %s' % (neg, 'OK (agrees with the remark: false for m = 13, no failure found for 14..28)' if ok else 'DIFFERS FROM THE REMARK'))

print('time %.1f s' % (time.time() - t0))
print('ALL OK' if ok_all else 'SOME CHECK FAILED')
