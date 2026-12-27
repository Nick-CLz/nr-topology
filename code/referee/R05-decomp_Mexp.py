#!/usr/bin/env python3
"""R05-decomp, part 5: the expansion eq:Mexp of M through the sums M_J of Proposition prop:products.

For some (n, C_1, C_2), in all three positions relative to 2:
 (i)   Lambda_k = int_{log C_2}^{log C_1} tilde beta_k(e^s) ds by numerical quadrature (mpmath, 30 digits,
       interval split at log 2) against the closed form used in parts 3 and 4
       (log g_e(min(C_1,2)) - log g_e(C_2) + log g_k(C_1)/g_k(2));  the same for L_k with beta_k;
 (ii)  the integral of M_J(theta; e^{s_1},...,e^{s_J}) over the cube [log C_2, log C_1]^J for J = 2, 3
       (tensor Gauss-Legendre rule, M_J evaluated from its definition at every node) against
       sum_{|k|<=m} c_k Lambda_k^J e^{ik theta};
 (iii) M(theta) (eq:Mdef) against the partial sums of the series eq:Mexp, with the bound
       |term_i| <= (2m+1) (m tau)^{2i}/(2i)! for the absolute convergence;
 (iv)  the part of the cube on which at least one zeta_j = e^{s_j} is >= 2.
"""
import os
import sys
import time
import importlib.util

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r05lib', os.path.join(here, 'R05-decomp_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
import mpmath as mp

t0 = time.time()
lib.set_dps(30)
fails = []
CASES = [(8, '1.9', '0.4'), (8, '3', '0.4'), (9, '2.6', '1.2'), (12, '5', '2.5'), (30, '2.5', '0.3'), (31, '1.7', '0.2')]
NG = 24
xg, wg = np.polynomial.legendre.leggauss(NG)

for (n, C1s, C2s) in CASES:
    m = n - 1
    C1 = mp.mpf(C1s)
    C2 = mp.mpf(C2s)
    tau = mp.log(C1 / C2)
    pot = lib.Potentials(n)
    d1 = pot.at(C1)
    d2 = pot.at(C2)
    L = [d1[0][k] - d2[0][k] for k in range(m + 1)]
    Lam = [d1[1][k] - d2[1][k] for k in range(m + 1)]
    a, b = mp.log(C2), mp.log(C1)
    brk = [a, b] if not (C2 < 2 < C1) else [a, mp.log(2), b]
    # (i) quadrature for a few k (all k for small n)
    ks = list(range(m + 1)) if n <= 12 else [0, 1, 2, 5, 10, m - 3, m - 2, m - 1, m]
    e1 = mp.mpf(0)
    e2 = mp.mpf(0)
    for k in ks:
        q1 = mp.quad(lambda s: lib.tilde_beta(m, k, mp.exp(s)), brk)
        q2 = mp.quad(lambda s: lib.gk_and_beta(m, k, mp.exp(s))[1], brk)
        e1 = max(e1, abs(q1 - Lam[k]))
        e2 = max(e2, abs(q2 - L[k]))
    if e1 > mp.mpf(10) ** (-18) or e2 > mp.mpf(10) ** (-18):
        fails.append(('quad', n, C1s, C2s, e1, e2))
    # (ii) cube integrals, double precision
    segs = [(float(brk[i]), float(brk[i + 1])) for i in range(len(brk) - 1)]
    nodes = np.concatenate([0.5 * (u + v) + 0.5 * (v - u) * xg for (u, v) in segs])
    wts = np.concatenate([0.5 * (v - u) * wg for (u, v) in segs])
    TB = np.array([[float(lib.tilde_beta(m, k, mp.exp(mp.mpf(float(s))))) for k in range(m + 1)] for s in nodes])
    c = np.array([(n - k) / n for k in range(m + 1)])
    mult = np.array([1.0] + [2.0] * m)
    Lamf = np.array([float(x) for x in Lam])
    e3 = 0.0
    for theta in (0.0, 1.0, np.pi, 2 * np.pi / n):
        ck = np.cos(np.arange(m + 1) * theta) * mult * c
        # J = 2:  sum_{p,q} w_p w_q M_2(theta; zeta_p, zeta_q),  M_2 = sum_k c_k tb_k(zeta_p) tb_k(zeta_q) e^{ik theta}
        M2 = np.einsum('pk,qk,k->pq', TB, TB, ck)
        I2 = float(wts @ M2 @ wts)
        ref2 = float(np.sum(ck * Lamf ** 2))
        M3 = np.einsum('pk,qk,rk,k->pqr', TB, TB, TB, ck)
        I3 = float(np.einsum('pqr,p,q,r->', M3, wts, wts, wts))
        ref3 = float(np.sum(ck * Lamf ** 3))
        scale2 = float(np.sum(mult * c * Lamf ** 2))
        scale3 = float(np.sum(mult * c * Lamf ** 3))
        e3 = max(e3, abs(I2 - ref2) / scale2, abs(I3 - ref3) / scale3)
    if e3 > 1e-9:
        fails.append(('cube', n, C1s, C2s, e3))
    # (iii) the series
    cm = [mp.mpf(n - k) / n for k in range(m + 1)]
    e4 = mp.mpf(0)
    iters = 0
    for theta in (mp.mpf(0), mp.mpf(1), mp.pi, 2 * mp.pi / n):
        cosk = [mp.cos(k * theta) for k in range(m + 1)]
        Mdef = sum((1 if k == 0 else 2) * cm[k] * (mp.cosh(Lam[k]) - 1) * cosk[k] for k in range(m + 1))
        M0 = sum((1 if k == 0 else 2) * cm[k] * (mp.cosh(Lam[k]) - 1) for k in range(m + 1))
        tot = mp.mpf(0)
        i = 0
        while True:
            i += 1
            term = sum((1 if k == 0 else 2) * cm[k] * Lam[k] ** (2 * i) * cosk[k] for k in range(m + 1)) / mp.factorial(2 * i)
            bound = (2 * m + 1) * (m * tau) ** (2 * i) / mp.factorial(2 * i)
            if abs(term) > bound:
                fails.append(('bound', n, C1s, C2s, i))
            tot += term
            if bound < mp.mpf(10) ** (-40) * M0 and 2 * i > m * tau:
                break
        iters = max(iters, i)
        e4 = max(e4, abs(tot - Mdef) / M0)
    if e4 > mp.mpf(10) ** (-25):
        fails.append(('series', n, C1s, C2s, e4))
    # (iv)
    frac = float(1 - (min(mp.log(2), b) - a) / (b - a)) if C2 < 2 else 1.0
    frac = max(frac, 0.0)
    print('n=%2d C1=%-4s C2=%-4s tau=%.4f | max|quad-closed| Lambda %s, L %s | cube J=2,3 rel.err %.1e | series: %d terms, rel.err %s | '
          'share of [log C2, log C1] with zeta>=2: %.3f, of the cube^2 with some zeta_j>=2: %.3f'
          % (n, C1s, C2s, float(tau), mp.nstr(e1, 2), mp.nstr(e2, 2), e3, iters, mp.nstr(e4, 2), frac, 1 - (1 - frac) ** 2))
    sys.stdout.flush()

print()
print('failures:', len(fails))
for f in fails:
    print('   FAIL', f)
print('time %.1f s' % (time.time() - t0))
sys.exit(1 if fails else 0)
