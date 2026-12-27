#!/usr/bin/env python3
"""Referee R06-products, part 9: Remark rem:threshold ('the inequality of Lemma
lem:elementary is false for m = 13 ...; so the method does not reach small n').

The lemma bounds the bracket of (eq:Gprime) from below using only the ranges
(eq:ranges); its failure at sigma_1 = sigma_2 = 1/2 (m = 13) does not show that
G' < 0 fails for the functions b_e themselves, whose sigma_j stay away from 1/2
for small m.  Here the bracket of (eq:Gprime),
    a sigma + x mu U - 2 x D (sigma + sum d_j),
is evaluated for the TRUE functions sigma_j(x) = sigma(zeta_j; m^2 x^2), for
m = 2, 3, 4, 5, 6, 8, 10, 13, 14, 20, 28 and J = 2, 3 (all multisets from a pool
of 36 values of zeta below 2 and the symbol '>= 2'; 124 points x).
NUMERICAL (doubles, be_fast); the located minima for m = 2, 3, 4, 13 are
recomputed with 30 digits (be_mp).
Result to be read off: the bracket is negative somewhere for m = 2, 3 and
positive on the whole sample for all m >= 4 tested.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('VECLIB_MAXIMUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import importlib.util
import itertools
import time
from fractions import Fraction as Fr

import numpy as np
import mpmath as mp

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r06lib', os.path.join(here, 'R06-products_lib.py'))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

t0 = time.time()
mp.mp.dps = 30
POOL = [0.02, 0.05, 0.08, 0.1, 0.13, 0.16, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75,
        0.8, 0.85, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 1.95, 1.98, 1.995]
GE2 = len(POOL)
X = np.concatenate(([0.005, 0.01, 0.02], (np.arange(118) + 1.0) / 120.0, [0.99, 0.995, 0.998]))
T = 1 - X * X


def bracket_mp(m, zetas, x):
    """bracket of (eq:Gprime) with 30 digits; zetas: list of Fractions (< 2) or None (>= 2)."""
    a = mp.mpf(m) / (m + 1)
    xf = mp.mpf(x.numerator) / x.denominator
    t = 1 - xf * xf
    nu = m * m * x * x
    sig = mu = dsum = mp.mpf(0)
    for z in zetas:
        if z is None:
            sig += 1
            mu += 1
            continue
        b, b1, b2 = L.be_mp(m, z, nu, digits=30)
        v = m * m * t
        s = -v * b1 / b
        d = v * (b1 / b - v * (b2 / b - (b1 / b) ** 2))
        b0, b01, _ = L.be_mp(m, z, Fr(0), digits=30)
        s0 = -m * m * b01 / b0
        sig += s
        mu += s0 + (s - s0) / xf ** 2
        dsum += d
    D = (1 - a * xf) / t
    U = 2 * a * xf - 1 + 2 * xf * xf * D * sig
    return a * sig + xf * mu * U - 2 * xf * D * (sig + dsum)


summary = {}
for m in (2, 3, 4, 5, 6, 8, 10, 13, 14, 20, 28):
    a = m / (m + 1.0)
    nz = GE2 + 1
    sg = np.ones((nz, len(X)))
    dd = np.zeros((nz, len(X)))
    sg0 = np.ones(nz)
    for iz, z in enumerate(POOL):
        sg0[iz] = L.sigma_pack(m, z, 0.0)['sigma']
        for ix, x in enumerate(X):
            p = L.sigma_pack(m, z, (m * x) ** 2)
            sg[iz, ix] = p['sigma']
            dd[iz, ix] = p['d']
    mu_t = sg0[:, None] + (sg - sg0[:, None]) / X ** 2
    D = (1 - a * X) / T
    line = 'm = %2d: min sigma_j = %.4f;' % (m, sg[:GE2].min())
    for J in (2, 3):
        best = (np.inf, None, None)
        for tup in itertools.combinations_with_replacement(range(nz), J):
            idx = list(tup)
            sig = sg[idx].sum(0)
            U = 2 * a * X - 1 + 2 * X * X * D * sig
            B = a * sig + X * mu_t[idx].sum(0) * U - 2 * X * D * (sig + dd[idx].sum(0))
            k = int(np.argmin(B))
            if B[k] < best[0]:
                best = (B[k], tup, X[k])
        nm = '(' + ', '.join('>=2' if i == GE2 else '%g' % POOL[i] for i in best[1]) + ')'
        line += '  J = %d: min bracket %+.4f at zeta = %s, x = %.4f;' % (J, best[0], nm, best[2])
        summary[(m, J)] = best
    print(line)

# recomputation of the located minima with 30 digits
ok_all = True
for m in (2, 3, 4, 13):
    val, tup, x = summary[(m, 2)]
    zs = [None if i == GE2 else Fr(POOL[i]).limit_denominator(1000) for i in tup]
    xq = Fr(float(x)).limit_denominator(10 ** 6)
    ref = bracket_mp(m, zs, xq)
    ok = abs(float(ref) - val) < 1e-6
    ok_all &= ok
    print('   30-digit value of the bracket at the located minimum, m = %d, J = 2: %s (doubles: %+.6f) -> %s'
          % (m, mp.nstr(ref, 10), val, 'OK' if ok else 'MISMATCH'))

neg = sorted(set(m for (m, J), v in summary.items() if v[0] <= 0))
print('m with a negative bracket somewhere on the sample: %s' % neg)
ok = (neg == [2, 3])
ok_all &= ok
print('time %.1f s' % (time.time() - t0))
print('ALL OK (negative only for m = 2, 3; positive for all tested m >= 4)' if ok_all else 'RESULT DIFFERS FROM THE DESCRIPTION IN THE HEADER')
