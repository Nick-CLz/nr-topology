#!/usr/bin/env python3
"""S5-limits-changed_falsify.py  --  attempts to falsify thm:A, thm:B and thm:transfer numerically (FLOAT64 only).

  [F1] Solution search for S_inf (sum_j a_j^k |a_j|^(2(m-k)) = 0, k = 1..m) on the unit sphere, n = 2..7:
       Levenberg-Marquardt / trust-region least squares from random starts, including starts with a point
       near the origin and starts with two nearly coincident points.  Every converged zero (residual < 1e-11)
       is classified: regular n-gon  <=>  power sums p_1..p_{n-1} vanish.  thm:A predicts: only n-gons.
  [F2] Same for S_alpha with alpha = 1 (x -> x/sqrt(alpha) reduces every alpha > 0 to 1) on spheres of random
       radius rho in [0.05, 20].  thm:B predicts: only n-gons.
  [F3] Same for the shifted NR system eq:Ek with H in {0, 0.5, 5} for n = 3..6 on spheres of random radius.
       (Not a theorem of Sections 2-6 for n >= 8; for n <= 7 it is prop:small.  Included as a sanity test of
       the whole chain lem:fourier -> prop:criterion -> thm:transfer.)
  [F4] Direct minimisation of V_phi over (r, s, theta) for S_alpha, and of V_H for a few (n, H): the minimum
       over pairs with r != s should be positive, tending to 0 only as r/s -> 1 (at Fejer zeros).
       n in {2,3,4,7,19,100}; uses the cosh form eq:Vcosh in logarithmic scale.
Nothing here is a proof; failures to find a counterexample are numerical evidence only.
No absolute paths; nothing is written to disk.  Run time: about a minute.
"""
import os
import sys
import numpy as np
from math import comb, factorial
from scipy.optimize import least_squares, minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import nrcore                                                   # noqa: E402  (trusted helper, float)

rng = np.random.default_rng(20261226)
FAIL = []


def check(name, ok, info=''):
    tag = 'ok  ' if ok else 'FAIL'
    if not ok:
        FAIL.append(name)
    print(f'  [{tag}] {name} {info}')


def gamma(m, k, b):
    return factorial(m) / (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))


def E_system(kind, n, x, par):
    """complex vector (E_1..E_m), each divided by a natural scale so that the residual is dimensionless."""
    m = n - 1
    t = np.abs(x) ** 2
    out = np.empty(m, complex)
    for k in range(1, m + 1):
        if kind == 'inf':
            g = t ** (m - k)
        elif kind == 'alpha':
            g = (par + t) ** (m - k)
        else:                                                    # 'nr', par = H
            g = sum(gamma(m, k, b) * t ** b * (par + 1 + t) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1)) / comb(m, k)
        out[k - 1] = np.sum(x ** k * g)
    return out


def residual(v, kind, n, par, rho):
    x = v[:n] + 1j * v[n:]
    E = E_system(kind, n, x, par)
    m = n - 1
    # scale: E_k is homogeneous of degree about 2m-k in size rho (for 'alpha'/'nr' use (par+rho^2) for the weight)
    if kind == 'inf':
        sc = np.array([rho ** (2 * m - k) for k in range(1, m + 1)])
    else:
        base = (par if kind == 'alpha' else par + 1) + rho ** 2
        sc = np.array([rho ** k * base ** (m - k) for k in range(1, m + 1)])
    E = E / sc
    return np.concatenate([E.real, E.imag, [np.sum(np.abs(x) ** 2) / rho ** 2 - 1.0, x[0].imag / rho]])


def is_polygon(x):
    """regular n-gon centred at 0  <=>  x != 0 and power sums of orders 1..n-1 vanish."""
    n = len(x)
    R = np.sqrt(np.mean(np.abs(x) ** 2))
    ps = max(abs(np.sum((x / R) ** k)) for k in range(1, n))
    return ps < 1e-6, ps


def search(kind, n, par, nstart, rho_range):
    found = 0
    nonpoly = []
    worst_ps = 0.0
    for it in range(nstart):
        rho = float(np.exp(rng.uniform(np.log(rho_range[0]), np.log(rho_range[1]))))
        x0 = rng.normal(size=n) + 1j * rng.normal(size=n)
        mode = it % 4
        if mode == 1 and n >= 3:
            x0[rng.integers(n)] *= 1e-3                           # a point near the origin
        if mode == 2 and n >= 3:
            i, j = rng.choice(n, 2, replace=False)
            x0[j] = x0[i] * (1 + 1e-3 * rng.normal())             # two nearly coincident points
        if mode == 3:
            x0 = np.exp(2j * np.pi * rng.permutation(n) / n) * (1 + 0.5 * rng.normal(size=n))   # distorted polygon
        x0 *= rho / np.sqrt(np.sum(np.abs(x0) ** 2))
        x0 *= np.exp(-1j * np.angle(x0[0]))
        v0 = np.concatenate([x0.real, x0.imag])
        sol = least_squares(residual, v0, args=(kind, n, par, rho), method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        if np.max(np.abs(sol.fun)) < 1e-11:
            found += 1
            x = sol.x[:n] + 1j * sol.x[n:]
            okp, ps = is_polygon(x)
            if okp:
                worst_ps = max(worst_ps, ps)
            else:
                nonpoly.append((rho, x, ps, np.max(np.abs(sol.fun))))
    return found, nonpoly, worst_ps


print('== [F1] zeros of S_inf on the unit sphere')
for n in [2, 3, 4, 5, 6, 7]:
    found, nonpoly, wps = search('inf', n, None, 240 if n <= 5 else 160, (1.0, 1.0))
    check(f'n={n} S_inf: {found} converged zeros, non-polygons: {len(nonpoly)}', len(nonpoly) == 0 and found > 0,
          f'(max power-sum defect among polygons {wps:.1e})')
    for (rho, x, ps, res) in nonpoly[:3]:
        print('      NON-POLYGON ZERO:', np.round(x, 6), 'power-sum defect', ps, 'residual', res)

print('== [F2] zeros of S_alpha (alpha = 1) on spheres of radius rho in [0.05, 20]')
for n in [2, 3, 4, 5, 6, 7]:
    found, nonpoly, wps = search('alpha', n, 1.0, 240 if n <= 5 else 160, (0.05, 20.0))
    check(f'n={n} S_1: {found} converged zeros, non-polygons: {len(nonpoly)}', len(nonpoly) == 0 and found > 0,
          f'(max power-sum defect among polygons {wps:.1e})')
    for (rho, x, ps, res) in nonpoly[:3]:
        print('      NON-POLYGON ZERO: rho', rho, np.round(x, 6), 'power-sum defect', ps, 'residual', res)

print('== [F3] zeros of the shifted NR system on spheres of radius rho in [0.1, 10]')
for n in [3, 4, 5, 6]:
    for H in [0.0, 0.5, 5.0]:
        found, nonpoly, wps = search('nr', n, H, 120, (0.1, 10.0))
        check(f'n={n} H={H}: {found} converged zeros, non-polygons: {len(nonpoly)}', len(nonpoly) == 0 and found > 0,
              f'(max power-sum defect among polygons {wps:.1e})')
        for (rho, x, ps, res) in nonpoly[:3]:
            print('      NON-POLYGON ZERO: rho', rho, np.round(x, 6), 'power-sum defect', ps, 'residual', res)

# a self-test of the search: the residual vanishes on polygons, and the classifier rejects a perturbed polygon
n = 5
x = 0.8 * np.exp(2j * np.pi * np.arange(n) / n)
r0 = residual(np.concatenate([x.real, x.imag]), 'nr', n, 0.5, np.sqrt(np.sum(np.abs(x) ** 2)))
x2 = x * (1 + 0.01 * np.arange(n))
check('self-test: residual vanishes on a polygon; classifier rejects a perturbed polygon',
      np.max(np.abs(r0)) < 1e-12 and not is_polygon(x2)[0], f'(residual {np.max(np.abs(r0)):.1e}, defect {is_polygon(x2)[1]:.2e})')

# -------------------------------------------------------------------------------------------- [F4]
print('== [F4] minimisation of the pair kernels over (radii, theta)')


def logcosh(z):
    z = np.abs(z)
    return z + np.log1p(np.exp(-2 * z)) - np.log(2.0)


def V_alpha_norm(n, u, v, th):
    """V_phi/cosh(m(u-v)) for S_alpha (r = sqrt(alpha) e^u, s = sqrt(alpha) e^v), any alpha."""
    m = n - 1
    k = np.arange(1, m + 1)
    sigma = np.log(np.cosh(u) / np.cosh(v))
    co = 2 * (1 - k / n) * np.exp(logcosh((m - k) * sigma) - logcosh(m * (u - v)))
    return 1.0 + np.sum(co[:, None] * np.cos(np.outer(k, th)), axis=0)


def V_H_norm(n, H, r, s, th):
    """V_H/cosh(m log(r/s)) from eq:VH, with log h_k from nrcore."""
    m = n - 1
    k = np.arange(1, m + 1)
    psi = nrcore.log_h(n, nrcore.Ymap(H, np.array([r, s])))
    L = psi[0, 1:] - psi[1, 1:]
    co = 2 * (1 - k / n) * np.exp(logcosh(L) - logcosh(m * np.log(r / s)))
    return 1.0 + np.sum(co[:, None] * np.cos(np.outer(k, th)), axis=0)


for n in [2, 3, 4, 7, 19, 100]:
    m = n - 1
    th = 2 * np.pi * np.arange(0, 8 * n + 1) / (8 * n)
    # S_alpha: scan u, v on a grid, |u - v| from 1e-4 up
    best = (np.inf, None)
    us = np.concatenate([np.linspace(-4, 4, 33), [0.0, 1e-3, -1e-3]])
    for u in us:
        for dv in [1e-4, 1e-3, 1e-2, 0.05, 0.2, 0.7, 2.0]:
            for v in (u + dv, u - dv, -u + dv):
                if abs(u - v) < 1e-9:
                    continue
                Vn = V_alpha_norm(n, u, v, th)
                # compare with the trivial scale of the gain: 1 - 1/cosh(m(u-v))
                val = Vn.min() / (1 - 1 / np.cosh(min(m * abs(u - v), 700)))
                if val < best[0]:
                    best = (val, (u, v, th[int(np.argmin(Vn))]))
    check(f'n={n:3d} S_alpha: min of V_phi/(cosh m(u-v) - 1) over the grid = {best[0]:.4e} at (u,v,th/pi) = '
          f'({best[1][0]:.3g},{best[1][1]:.3g},{best[1][2] / np.pi:.4f})', best[0] > 0)
    if n <= 19 or n == 100:
        for H in [0.0, 0.3, 30.0]:
            bestH = (np.inf, None)
            rs = np.exp(np.linspace(-3, 3, 25 if n <= 19 else 13))
            for r in rs:
                for q in [1 + 1e-4, 1 + 1e-3, 1.01, 1.1, 1.5, 3.0]:
                    for s in (r * q, (H + 1) / r * q):            # near the diagonal and near the mirror radius (H+1)/r
                        if abs(np.log(r / s)) < 1e-9:
                            continue
                        Vn = V_H_norm(n, H, r, s, th)
                        val = Vn.min() / (1 - 1 / np.cosh(min(m * abs(np.log(r / s)), 700)))
                        if val < bestH[0]:
                            bestH = (val, (r, s, th[int(np.argmin(Vn))]))
            # for n <= 7 positivity is a theorem of the paper (prop:small + thm:transfer); for n = 19, 100 it is not
            # proved for all radii (PC(n) is the open hypothesis), so a negative value there would NOT contradict
            # Sections 2-6; it is reported but not counted as a failure of these sections.
            proved = n <= 7
            tag = ('trivial: V = cosh(log r/s) + cos theta' if n == 2 else 'theorem (prop:small)') if proved else 'open range, evidence only'
            ok = bestH[0] > 0
            if proved:
                check(f'n={n:3d} NR H={H:5.1f}: min of V_H/(cosh(m log r/s) - 1) = {bestH[0]:.4e} [{tag}]', ok)
            else:
                print(f'  [info] n={n:3d} NR H={H:5.1f}: min of V_H/(cosh(m log r/s) - 1) = {bestH[0]:.4e} at (r,s,th/pi) = '
                      f'({bestH[1][0]:.4g},{bestH[1][1]:.4g},{bestH[1][2] / np.pi:.4f}) [{tag}]')

print()
print('RESULT:', 'ALL CHECKS PASSED' if not FAIL else f'{len(FAIL)} FAILED: {FAIL}')
