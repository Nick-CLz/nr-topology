#!/usr/bin/env python3
"""R1-prelim-pair_consistency.py -- end-to-end sanity checks of Sections 2-3 (FLOAT ONLY, evidence not proof).

  (C1) The objects of Definition def:system agree with what the literature (as summarised in the project
       archive, not re-verified) says about them:
       directed kernel in the large-radius limit, Lambda(x,th) = 1 + 2 sum c_k x^(2m-k) cos k th (phi_k = r^(2m-k)):
       d/dx Lambda(1, 2pi/n) = -2m + 1/sin^2(pi/n)  (negative for n <= 18, positive for n >= 19), and
       min Lambda > 0 on a grid for n = 18 but < 0 for n = 19.
  (C2) PC(n) on a grid for small n (n = 2..12): V_0(e^y1, e^y2, th) > 0 for y1 > y2 >= 0 (numerical evidence only),
       computed twice: from eq:VH (via code/nrcore.log_h) and from the definitions eq:V, eq:fk (mpmath) at a few points.
  (C3) "Try to break Proposition prop:criterion": random-start least-squares solutions of the NR system
       E_k(x) = 0 (k = 1..m) for n = 3, 4, 5 and H in {0, 1.3}; every converged solution x != 0 should be a regular
       n-gon (all its power sums of order 1..n-1 vanish), with no point at the origin and no repeated point.
No absolute paths; nothing is read or written.  Runtime: about a minute (well under the 3-minute limit).
"""
import math
import os
import sys

import mpmath as mp
import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import nrcore as nc  # noqa: E402  (trusted helper of the project, one directory up)

FAILS = []


def report(name, ok, extra=''):
    print(('PASS  ' if ok else 'FAIL  ') + name + (('   ' + extra) if extra else ''))
    if not ok:
        FAILS.append(name)


# ---------------------------------------------------------------------------------------------------------
# (C1)
# ---------------------------------------------------------------------------------------------------------
ok = True
lines = []
for n in (17, 18, 19, 20):
    m = n - 1
    k = np.arange(1, m + 1)
    ck = 1 - k / n
    th = 2 * np.pi / n
    deriv = (2 * ck * (2 * m - k) * np.cos(k * th)).sum()
    formula = -2 * m + 1 / math.sin(math.pi / n) ** 2
    xs = np.linspace(0.0, 1.0, 4001)[:-1]
    ths = np.linspace(0, np.pi, 8 * n + 1)
    Lam = 1 + 2 * np.einsum('k,xk,tk->xt', ck, xs[:, None] ** (2 * m - k)[None, :], np.cos(np.outer(ths, k)))
    lines.append('n=%d: d/dx Lambda(1,2pi/n) = %+.4f (formula %+.4f);  min Lambda on grid = %+.3e' % (n, deriv, formula, Lam.min()))
    ok &= abs(deriv - formula) < 1e-9
    ok &= (Lam.min() > 0) == (n <= 18)
report('(C1) directed kernel of the limit system: sign change between n = 18 and n = 19, as reported in the literature summary [float]', ok)
for ln in lines:
    print('        ' + ln)

# ---------------------------------------------------------------------------------------------------------
# (C2)
# ---------------------------------------------------------------------------------------------------------


def V0_grid(n, y1, y2, nth):
    m = n - 1
    psi = nc.log_h(n, [y1, y2])
    L = psi[0] - psi[1]
    k = np.arange(0, m + 1)
    coef = (1 - k / n) * np.cosh(L)
    coef[0] = np.cosh(m * (y1 - y2))
    th = 2 * np.pi * np.arange(nth) / nth
    return coef[0] + 2 * (coef[1:, None] * np.cos(np.outer(k[1:], th))).sum(axis=0)


ok = True
lines = []
for n in range(2, 13):
    m = n - 1
    worst = np.inf
    y2s = np.concatenate([[0.0], np.geomspace(1e-3, 6, 40)])
    Ds = np.concatenate([np.geomspace(1e-4, 1, 25), [2, 4]])
    for y2 in y2s:
        for D in Ds:
            V = V0_grid(n, y2 + D, y2, 16 * n)
            worst = min(worst, V.min() / (np.cosh(m * D) - 1))
    lines.append('n=%2d: min V_0/(cosh(mD)-1) on the grid = %.4f' % (n, worst))
    ok &= worst > 0
report('(C2a) PC(n) on a grid, n = 2..12: V_0(e^y1, e^y2, theta) > 0 for y1 > y2 >= 0 [float, evidence only]', ok)
for ln in lines:
    print('        ' + ln)

mp.mp.dps = 40


def fk(m, k, H, r):
    return mp.fsum(mp.factorial(m) / (mp.factorial(b) * mp.factorial(b + k) * mp.factorial(m - 2 * b - k))
                   * r ** (2 * b + k) * (H + 1 + r ** 2) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))


def V_from_def(n, H, r, s, t):
    m = n - 1
    Krs = 1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * fk(m, k, H, r) / fk(m, k, H, s) * mp.cos(k * t) for k in range(1, m + 1))
    Ksr = 1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * fk(m, k, H, s) / fk(m, k, H, r) * mp.cos(k * t) for k in range(1, m + 1))
    return (s ** (2 * m) * Krs + r ** (2 * m) * Ksr) / (2 * r ** m * s ** m)


worst = 0.0
for n in (3, 6, 12):
    for (y1, y2) in ((0.3, 0.0), (1.1, 0.4), (2.5, 2.4)):
        Vg = V0_grid(n, y1, y2, 16 * n)
        for p in (0, 5, 8 * n, 8 * n + 3):
            t = 2 * mp.pi * p / (16 * n)
            Vd = V_from_def(n, 0, mp.exp(y1), mp.exp(y2), t)
            worst = max(worst, abs(float(Vd) - Vg[p]) / (1 + abs(Vg[p])))
report('(C2b) nrcore-based evaluation of eq:VH agrees with the definitions eq:V + eq:fk [float vs MP]', worst < 1e-10,
       'max rel diff = %.2e' % worst)

# ---------------------------------------------------------------------------------------------------------
# (C3)
# ---------------------------------------------------------------------------------------------------------


def make_system(n, H):
    m = n - 1
    gam = {}
    for k in range(1, m + 1):
        gam[k] = [(math.factorial(m) / (math.factorial(b) * math.factorial(b + k) * math.factorial(m - 2 * b - k)), b)
                  for b in range((m - k) // 2 + 1)]

    def rel_E(x):
        """E_k(x) / sum_j f_k(|x_j|): scale-free residuals (a small configuration is NOT automatically a near-solution)"""
        t = np.abs(x) ** 2
        out = []
        for k in range(1, m + 1):
            Gk = sum(g * t ** b * (H + 1 + t) ** (m - 2 * b - k) for (g, b) in gam[k])
            out.append((x ** k * Gk).sum() / (np.abs(x) ** k * Gk).sum())
        return np.array(out)

    def resid(v):
        e = rel_E(v[:n] + 1j * v[n:])
        return np.concatenate([e.real, e.imag])

    return rel_E, resid


rs = np.random.default_rng(2026)
ok = True
lines = []
NSTART = 80
for n in (3, 4, 5):
    for H in (0.0, 1.3):
        rel_E, resid = make_system(n, H)
        n_conv = n_poly = n_other = 0
        worst_other = None
        for trial in range(NSTART):
            scale = np.exp(rs.uniform(-1.5, 1.5))
            v0 = scale * rs.normal(size=2 * n)
            if trial % 5 == 0:
                v0[0] = v0[n] = 1e-3 * rs.normal()            # start with a point near the origin
            if trial % 7 == 0:
                v0[1], v0[n + 1] = v0[2], v0[n + 2]           # start with two coincident points
            sol = least_squares(resid, v0, xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=800)
            x = sol.x[:n] + 1j * sol.x[n:]
            if not np.all(np.isfinite(x)) or np.abs(rel_E(x)).max() > 1e-9:
                continue
            n_conv += 1
            ps = max(abs((x ** k).sum()) / (np.abs(x) ** k).sum() for k in range(1, n))
            nrm = np.abs(x).max()
            if ps < 1e-6:
                n_poly += 1
                # a regular n-gon: all radii equal, no repeated point, no point at the origin
                if np.ptp(np.abs(x)) > 1e-5 * nrm or min(abs(x[i] - x[j]) for i in range(n) for j in range(i)) < 1e-3 * nrm:
                    ok = False
            else:
                n_other += 1
                worst_other = (x, ps)
        lines.append('n=%d H=%.1f: converged %d of %d starts (relative residual < 1e-9): %d regular n-gons, %d OTHER'
                     % (n, H, n_conv, NSTART, n_poly, n_other))
        if n_conv < NSTART // 4:
            ok = False
        if n_other:
            ok = False
            lines.append('          non-polygonal candidate (inspect!): %s, power-sum defect %.2e'
                         % (np.array2string(worst_other[0], precision=6), worst_other[1]))
report('(C3) random-start solutions of the NR system for n = 3,4,5: only regular n-gons are found [float, evidence only]', ok)
for ln in lines:
    print('        ' + ln)

print()
print('FAILED CHECKS:', FAILS if FAILS else 'none')
sys.exit(1 if FAILS else 0)
