#!/usr/bin/env python3
"""Referee R06-products, part 4: numerical test of G' < 0 (eq:Gprime) in the
proof of Proposition prop:products, for n = 30, 31, 40 and J = 2, 3, 5, with
tuples zeta containing entries below 2 and entries >= 2.

For a tuple zeta:  A_j(x) = b_e(zeta_j; m^2 x^2) if zeta_j < 2, A_j = 1 - x^2 otherwise,
A = prod A_j, omega = (1 - a x) A, a = m/(m+1), lambda = 2 sum_j sigma_j(0),
G = -omega' - lambda x omega.

Checked on a grid of 157 points x in (0,1), for multisets of size J from a pool of
32 values of zeta below 2 (15 fixed, 17 random with a fixed seed) and the symbol
'>= 2' (for zeta_j >= 2 the factor A_j does not depend on zeta_j): all multisets
for J = 2, 3; for J = 5 all with at most two distinct entries and 12000 random ones:
 (G1) G' computed directly from A_j, A_j', A_j'' (product rule; no use of
      Lemma lem:computation) agrees with -(2xA/t) * bracket of (eq:Gprime);
 (G2) bracket > 0, i.e. G' < 0;
 (G3) the hypotheses of Lemma lem:elementary hold for the numbers sigma_j(x), and
      bracket >= a sigma + x min(sigma U, mu* U) - 2 x D q > 0  (the lemma's expression);
 (G4) G itself (which needs first derivatives only) is strictly decreasing along
      the grid, G(0) = a A(0) > 0 and G(x) -> 0 as x -> 1.
NUMERICAL, double precision (be_fast of R06-products_lib.py, validated against
30-digit values in R06-products_be_check.py).
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('VECLIB_MAXIMUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import importlib.util
import itertools
import random
import time

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r06lib', os.path.join(here, 'R06-products_lib.py'))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

t0 = time.time()
_rng = np.random.default_rng(5)
POOL = [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.85, 1.95, 1.99]
POOL += [round(float(q), 4) for q in _rng.uniform(0.03, 0.6, 9)] + [round(float(q), 4) for q in _rng.uniform(0.6, 1.995, 8)]
GE2 = len(POOL)                      # index of the symbol 'zeta_j >= 2'
_pyrng = random.Random(5)
X = np.concatenate(([0.005, 0.01, 0.02], (np.arange(150) + 1.0) / 152.0, [0.99, 0.995, 0.998, 0.999]))
X = np.unique(X)
T = 1.0 - X * X

ok_all = True
for m in (29, 30, 39):
    a = m / (m + 1.0)
    th = (8 * m + 4) / (3.0 * m * m)
    nz = len(POOL) + 1
    # tables: logarithmic derivatives l1 = A'/A, l2 = A''/A - (A'/A)^2, sigma, d, sigma(0), log A
    logA = np.zeros((nz, len(X)))
    l1 = np.zeros((nz, len(X)))
    l2 = np.zeros((nz, len(X)))
    sg = np.zeros((nz, len(X)))
    dd = np.zeros((nz, len(X)))
    sg0 = np.zeros(nz)
    A0 = np.zeros(nz)
    for iz, zeta in enumerate(POOL):
        p0 = L.sigma_pack(m, zeta, 0.0)
        sg0[iz] = p0['sigma']
        A0[iz] = p0['b']
        for ix, x in enumerate(X):
            nu = (m * x) ** 2
            p = L.sigma_pack(m, zeta, nu)
            b, b1, b2 = p['b'], p['b1'], p['b2']
            Ap = 2 * m * m * x * b1
            App = 2 * m * m * b1 + 4 * m ** 4 * x * x * b2
            logA[iz, ix] = np.log(b)
            l1[iz, ix] = Ap / b
            l2[iz, ix] = App / b - (Ap / b) ** 2
            sg[iz, ix] = p['sigma']
            dd[iz, ix] = p['d']
    logA[GE2] = np.log(T)
    l1[GE2] = -2 * X / T
    l2[GE2] = -2 / T - (2 * X / T) ** 2
    sg[GE2] = 1.0
    dd[GE2] = 0.0
    sg0[GE2] = 1.0
    A0[GE2] = 1.0
    mu_t = sg0[:, None] + (sg - sg0[:, None]) / X ** 2
    s_star = np.maximum(0.5, th / (th + T))
    D = (1 - a * X) / T
    print('m = %d (n = %d): tables for %d values zeta < 2 on %d points x (%.1f s)'
          % (m, m + 1, len(POOL), len(X), time.time() - t0))

    for J in (2, 3, 5):
        ntup = 0
        max_id = 0.0
        min_B = (np.inf, None)
        min_E = (np.inf, None)
        min_gap = np.inf
        hyp_ok = True
        mono_ok = True
        ends_ok = True
        if J <= 3:
            tuples = list(itertools.combinations_with_replacement(range(nz), J))
        else:   # J = 5: all tuples with at most two distinct entries, and 12000 random multisets
            tuples = set()
            for i in range(nz):
                for j in range(nz):
                    for k in range(J + 1):
                        tuples.add(tuple(sorted([i] * k + [j] * (J - k))))
            while len(tuples) < 12000 + nz * nz * 3:
                tuples.add(tuple(sorted(_pyrng.randrange(nz) for _ in range(J))))
            tuples = sorted(tuples)
        min_gap_some = np.inf
        for tup in tuples:
            idx = list(tup)
            ntup += 1
            LA = logA[idx].sum(axis=0)
            A = np.exp(LA)
            s1 = l1[idx].sum(axis=0)
            s2 = l2[idx].sum(axis=0)
            Ap = A * s1
            App = A * (s1 * s1 + s2)
            om = (1 - a * X) * A
            omp = -a * A + (1 - a * X) * Ap
            ompp = -2 * a * Ap + (1 - a * X) * App
            lam = 2 * sg0[idx].sum()
            G = -omp - lam * X * om
            Gp = -ompp - lam * (om + X * omp)
            Bdir = -Gp * T / (2 * X * A)
            sig = sg[idx].sum(axis=0)
            mu = mu_t[idx].sum(axis=0)
            dsum = dd[idx].sum(axis=0)
            U = 2 * a * X - 1 + 2 * X * X * D * sig
            B = a * sig + X * mu * U - 2 * X * D * (sig + dsum)
            scale = a * sig + np.abs(X * mu * U) + 2 * X * D * (sig + dsum)
            max_id = max(max_id, np.max(np.abs(Bdir - B) / scale))
            sj = sg[idx]
            mustar = (sj * (1 + T - sj) / (1 - X * X * sj)).sum(axis=0)
            q = (sj * (2 - sj)).sum(axis=0)
            E = a * sig + X * np.minimum(sig * U, mustar * U) - 2 * X * D * q
            hyp_ok &= bool(np.all(sj >= s_star - 1e-12) and np.all(sj <= 1 + 1e-12))
            k = int(np.argmin(B))
            if B[k] < min_B[0]:
                min_B = (B[k], (tup, X[k]))
            k = int(np.argmin(E))
            if E[k] < min_E[0]:
                min_E = (E[k], (tup, X[k]))
            min_gap = min(min_gap, np.min((B - E) / scale))
            if any(i != GE2 for i in tup):
                min_gap_some = min(min_gap_some, np.min((B - E) / scale))
            mono_ok &= bool(np.all(np.diff(G) < 0))
            G0 = a * np.prod(A0[idx])                 # G(0) = -omega'(0) = a A(0)
            ends_ok &= bool(G[0] > 0 and abs(G[0] / G0 - 1) < 0.05 and 0 < G[-1] < 1e-2 * G0)

        def name(tup):
            return '(' + ', '.join('>=2' if i == GE2 else '%g' % POOL[i] for i in tup) + ')'
        ok = (max_id < 1e-6 and min_B[0] > 0 and min_E[0] > 0 and min_gap > -1e-7 and hyp_ok and mono_ok and ends_ok)
        ok_all &= ok
        print('  J = %d: %5d tuples | (G1) max rel. dev. direct G\' vs eq:Gprime %.1e | (G2) min bracket %.4f at zeta = %s, x = %.4f'
              % (J, ntup, max_id, min_B[0], name(min_B[1][0]), min_B[1][1]))
        print('         (G3) hypotheses of lem:elementary: %s; min of the lemma\'s expression %.4f at zeta = %s, x = %.4f; '
              'min (bracket - expr)/scale: %.1e over all tuples (equality for all zeta_j >= 2), %.1e over tuples with some zeta_j < 2'
              % (hyp_ok, min_E[0], name(min_E[1][0]), min_E[1][1], min_gap, min_gap_some))
        print('         (G4) G strictly decreasing on the grid: %s; end values consistent with G(0) = aA(0), G(1) = 0: %s -> %s'
              % (mono_ok, ends_ok, 'OK' if ok else 'FAIL'))

print('time %.1f s' % (time.time() - t0))
print('ALL OK' if ok_all else 'SOME CHECK FAILED')
