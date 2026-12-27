#!/usr/bin/env python3
"""Referee R06-products, part 5: direct numerical test of Proposition prop:products,
    M_J(theta; zeta) = sum_{|k|<=m} c_|k| prod_j tilde beta_|k|(zeta_j) e^{ik theta} >= 0,
for n = 30, 31, 40 (m = 29, 30, 39), J = 2, 3, 5 and tuples zeta with entries
below 2, equal to 2 and above 2, and of its consequence M(theta) >= 0 (eq:Mdef).
The entries are taken from 15 values below 2 and 9 values >= 2 (18 fixed, 6
random with a fixed seed): all multisets for J = 2, 3; for J = 5 the tuples with
at most two distinct entries of the form (z1,..,z1,z2) and 1500 random multisets.

tilde beta_k(C) = b_e(C; k^2) for C < 2 (series, be_fast of R06-products_lib.py),
                = beta_k(C) = C g_k'(C)/g_k(C) for C >= 2 (polynomial g_k).
Nothing from Section 9.5 is used: the trigonometric polynomial is evaluated on a
grid of 2001 points of [0, pi], and every local minimum of the grid values is
refined on 201 points of the two adjacent grid cells.  NUMERICAL, doubles.

Also checked:
 * step 1 of the proof: for zeta_j = 2 the factor is (m^2-k^2)/(2m-1) (exact), and
   tilde beta_k is continuous at C = 2 from below (so the three index sets fit);
 * Pi_zeta(theta) = sum omega(|k|/m) e^{ik theta} > 0 for the same tuples with the
   entries > 2 replaced by A_j = 1 - x^2 (this is what Step 2 proves);
 * M(theta) >= 0 for several pairs C_1 > C_2 (Lambda_k from log g_e and log g_k).
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('VECLIB_MAXIMUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import importlib.util
import itertools
import math
import random
import time
from fractions import Fraction as Fr

import numpy as np
import mpmath as mp

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r06lib', os.path.join(here, 'R06-products_lib.py'))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

t0 = time.time()
random.seed(7)
BELOW = [0.02, 0.1, 0.2, 0.3, 0.5, 0.8, 1.1, 1.4, 1.7, 1.9, 1.99]
ABOVE = [2.0, 2.01, 2.3, 3.0, 5.0, 20.0, 200.0]
BELOW += [round(random.uniform(0.05, 0.6), 4), round(random.uniform(0.05, 0.6), 4),
          round(random.uniform(0.6, 1.999), 4), round(random.uniform(0.6, 1.999), 4)]
ABOVE += [round(random.uniform(2.0, 2.2), 4), round(random.uniform(2.2, 8.0), 4)]
ZS = sorted(BELOW) + sorted(ABOVE)
NTH = 2001
TH = np.linspace(0.0, math.pi, NTH)
H = TH[1] - TH[0]


def min_trig(w, COS, ks):
    """min over theta of w_0 + 2 sum_{k>=1} w_k cos(k theta), by grid + local refinement."""
    vals = COS @ w
    best = vals.min()
    loc = np.where((vals[1:-1] <= vals[:-2]) & (vals[1:-1] <= vals[2:]))[0] + 1
    cand = list(loc) + [0, NTH - 1]
    for i in cand:
        lo = max(TH[i] - H, 0.0)
        hi = min(TH[i] + H, math.pi)
        th = np.linspace(lo, hi, 201)
        v = (np.cos(np.outer(th, ks)) * MULT) @ w
        best = min(best, v.min())
    return best


ok_all = True
for m in (29, 30, 39):
    n = m + 1
    ks = np.arange(m + 1)
    ck = 1.0 - ks / n
    MULT = np.where(ks == 0, 1.0, 2.0)
    COS = np.cos(np.outer(TH, ks)) * MULT
    rows = {}
    for z in ZS:
        rows[z] = np.array(L.beta_tilde_row(m, z), dtype=float)
    # zeta_j = 2: exact value (m^2-k^2)/(2m-1) of Lemma lem:KC, and continuity from below
    ex2 = [L.beta_poly(m, k, Fr(2)) == Fr(m * m - k * k, 2 * m - 1) for k in range(m + 1)]
    cont = max(abs(L.be_fast(m, 1.9999, float(k * k))[0] - (m * m - k * k) / (2 * m - 1.0)) / (m * m - k * k)
               for k in range(m))
    okc = all(ex2) and cont < 1e-4
    ok_all &= okc
    print('m = %d (n = %d): beta_k(2) = (m^2-k^2)/(2m-1) exactly: %s; |b_e(1.9999;k^2) - beta_k(2)|/(m^2-k^2) <= %.1e -> %s'
          % (m, n, all(ex2), cont, 'OK' if okc else 'FAIL'))
    xk = ks / m
    for J in (2, 3, 5):
        tuples = list(itertools.combinations_with_replacement(ZS, J))
        if len(tuples) > 3000:
            special = [tuple([z] * J) for z in ZS] + \
                      [tuple(sorted([z1] * (J - 1) + [z2])) for z1 in ZS for z2 in ZS if z1 != z2]
            tuples = sorted(set(special + random.sample(tuples, 1500)))
        res = dict(below=(np.inf, None), mixed=(np.inf, None), above=(np.inf, None))
        resPi = (np.inf, None)
        for tup in tuples:
            w = ck.copy()
            for z in tup:
                w = w * rows[z]
            M0 = w[0] + 2 * w[1:].sum()             # = M_J(0) = max |M_J|, all w_k >= 0
            val = min_trig(w, COS, ks) / M0
            nb = sum(1 for z in tup if z < 2)
            kind = 'below' if nb == J else ('above' if nb == 0 else 'mixed')
            if val < res[kind][0]:
                res[kind] = (val, tup)
            # Pi_zeta: entries >= 2 replaced by 1 - x^2
            if nb > 0:
                wp = ck.copy()
                for z in tup:
                    wp = wp * (rows[z] if z < 2 else (1 - xk * xk))
                P0 = wp[0] + 2 * wp[1:].sum()
                v2 = min_trig(wp, COS, ks) / P0
                if v2 < resPi[0]:
                    resPi = (v2, tup)
        ok = all(v[0] > 0 for v in res.values()) and resPi[0] > 0
        ok_all &= ok
        print('  J = %d, %4d tuples: min_theta M_J(theta)/M_J(0):' % (J, len(tuples)))
        for kind in ('below', 'mixed', 'above'):
            print('      all zeta_j %-6s: %.3e at zeta = %s' % ({'below': '< 2', 'mixed': 'mixed', 'above': '>= 2'}[kind],
                                                               res[kind][0], res[kind][1]))
        print('      min_theta Pi_zeta(theta)/Pi_zeta(0) (tuples with some zeta_j < 2): %.3e at %s -> %s'
              % (resPi[0], resPi[1], 'OK' if ok else 'FAIL'))

    # consequence: M(theta) >= 0 for pairs C_1 > C_2
    def logg(C, k):
        """log of g_e(C;k^2) for C < 2 (normalised g_e(0) = 1), of g_e(2;k^2) g_k(C)/g_k(2) for C >= 2,
        so that Lambda_k = logg(C_1,k) - logg(C_2,k)."""
        g2 = mp.gamma(mp.mpf(1) / 2) * mp.gamma(m + mp.mpf(1) / 2) / (
            mp.gamma(mp.mpf(1 + m + k) / 2) * mp.gamma(mp.mpf(1 + m - k) / 2))
        if C < 2:
            return float(mp.log(L.ge_mp(m, Fr(C).limit_denominator(10 ** 6), k * k, digits=25)))
        co = L.gamma_coeffs(m, k)
        gk = lambda c: mp.fsum(g * mp.mpf(c) ** e for e, g in co)
        return float(mp.log(g2) + mp.log(gk(C)) - mp.log(gk(2)))

    worst = (np.inf, None)
    for C1, C2 in ((0.5, 0.1), (1.0, 0.5), (1.9, 0.2), (1.99, 1.5), (2.0, 1.0), (2.5, 1.5), (3.0, 0.3),
                   (10.0, 1.9), (1.2, 1.19), (2.02, 1.98), (50.0, 0.05)):
        Lam = np.array([logg(C1, k) - logg(C2, k) for k in range(m + 1)])
        assert abs(Lam[m]) < 1e-12 and np.all(Lam >= -1e-12) and np.all(Lam <= (m - ks) * math.log(C1 / C2) + 1e-9)
        w = ck * 2 * np.sinh(Lam / 2) ** 2          # c_k (cosh Lambda_k - 1)
        M0 = w[0] + 2 * w[1:].sum()
        val = min_trig(w, COS, ks) / M0
        if val < worst[0]:
            worst = (val, (C1, C2))
    ok = worst[0] > -1e-13
    ok_all &= ok
    print('  M(theta) of (eq:Mdef) for 11 pairs (C_1, C_2): min_theta M/M(0) = %.3e at %s -> %s'
          % (worst[0], worst[1], 'OK' if ok else 'FAIL'))

print('time %.1f s' % (time.time() - t0))
print('ALL OK' if ok_all else 'SOME CHECK FAILED')
