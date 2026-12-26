#!/usr/bin/env python3
"""N2-elementary, part (e), script 2: OPTIMISED adversarial search for the inequality of step 8.

Objective  f = LHS/sigma  (see N2-elementary_e1_random.py for the formula), minimised over
    x in (0,1)   and   s_j = s_min(x) + (1 - s_min(x)) y_j,  y_j in [0,1]   (so the boundary y_j = 0 or 1 is included).
Two charts for x:  chart A: x itself in [1e-9, 1-1e-12];  chart B (layer): r = t/theta_m in [1e-9, 6].
Optimiser: scipy differential_evolution (global, population based) followed by L-BFGS-B polishing, and in addition
multi-start Nelder-Mead from random points.  m runs over integers and non-integers >= 29, J over 2..50.

Then a structured scan: all "corner" configurations (k factors at s_min, J-k factors at 1) and all "equal"
configurations on a fine x grid (uniform + geometric towards 0 and 1 + layer), J = 2..50.
Usage: python3 N2-elementary_e2_optimise.py [part]     part = 1 (DE, about 35 s), 2 (multi-start, about 30 s),
       3 (structured scan, about 10 s); default: all three (run the parts separately on a loaded machine).
"""
import sys
import numpy as np
from scipy.optimize import differential_evolution, minimize

def f_from_h(m, h, Y):
    """h = 1 - x (scalar), Y in [0,1]^J.  Returns LHS/sigma, U."""
    delta = 1.0/(m + 1.0); a = m/(m + 1.0)
    x = 1.0 - h
    t = h*(2.0 - h)
    D = (delta + a*h)/t
    theta = (8*m + 4)/(3.0*m*m)
    wmax = min(0.5, t/(theta + t))
    W = wmax*(1.0 - np.asarray(Y))
    S = 1.0 - W
    sigma = S.sum()
    q = (S*(1.0 + W)).sum()
    mustar = (S*(t + W)/(W + S*t)).sum()
    U = 2*a*x - 1 + 2*x*x*D*sigma
    LHS = a*sigma + x*min(sigma*U, mustar*U) - 2*x*D*q
    return LHS/sigma, U

def objA(z, m):
    x = min(max(z[0], 1e-9), 1 - 1e-12)
    return f_from_h(m, 1.0 - x, np.clip(z[1:], 0, 1))[0]

def objB(z, m):
    theta = (8*m + 4)/(3.0*m*m)
    r = min(max(z[0], 1e-9), 6.0)
    t = min(r*theta, 0.999999)
    h = t/(1.0 + np.sqrt(1.0 - t))
    return f_from_h(m, h, np.clip(z[1:], 0, 1))[0]

part = int(sys.argv[1]) if len(sys.argv) > 1 else 0
rng = np.random.default_rng(5)
overall = (np.inf, None)

def upd(val, info):
    global overall
    if val < overall[0]:
        overall = (val, info)

if part in (0, 1):
    print('== differential evolution + polish ==')
    for m in (29, 29.3, 30, 40, 1000):
        for J in (2, 3, 7, 50):
            for chart, obj, b0 in (('A', objA, (1e-9, 1 - 1e-12)), ('B', objB, (1e-9, 6.0))):
                bounds = [b0] + [(0.0, 1.0)]*J
                res = differential_evolution(obj, bounds, args=(m,), seed=int(rng.integers(1 << 30)), tol=1e-12,
                                             popsize=12 if J <= 7 else 6, maxiter=150 if J <= 7 else 60,
                                             polish=True, init='sobol')
                z = res.x
                if chart == 'A':
                    xx = z[0]
                else:
                    theta = (8*m + 4)/(3.0*m*m); xx = np.sqrt(1 - min(z[0]*theta, 0.999999))
                upd(res.fun, dict(m=m, J=J, chart=chart, x=float(xx), y=np.round(np.clip(z[1:], 0, 1), 6).tolist()[:6]))
                if J in (2, 50) or res.fun < 0.09:
                    print(f'  m = {m:<6g} J = {J:<3d} chart {chart}: min f = {res.fun:.10f} at x = {xx:.7f},'
                          f' max y_j = {np.clip(z[1:], 0, 1).max():.2e}')

if part in (0, 2):
    print('== multi-start Nelder-Mead ==')
    nstart = 0
    for m in (29, 29.5, 30, 35, 60, 200, 1e5):
        for J in (2, 3, 5):
            for it in range(25):
                z0 = np.concatenate(([rng.random()], rng.random(J)**rng.choice([1, 4])))
                chart = rng.choice(['A', 'B'])
                obj = objA if chart == 'A' else objB
                if chart == 'B':
                    z0[0] = 4*rng.random()
                # penalised objective (box constraints)
                def pen(z, m=m, obj=obj, chart=chart):
                    lo, hi = (1e-9, 1 - 1e-12) if chart == 'A' else (1e-9, 6.0)
                    zz = z.copy(); p = 0.0
                    if zz[0] < lo: p += (lo - zz[0]); zz[0] = lo
                    if zz[0] > hi: p += (zz[0] - hi); zz[0] = hi
                    yy = np.clip(zz[1:], 0, 1); p += np.abs(zz[1:] - yy).sum(); zz[1:] = yy
                    return obj(zz, m) + 10*p
                res = minimize(pen, z0, method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-13, maxiter=4000))
                nstart += 1
                z = res.x
                if chart == 'A':
                    xx = min(max(z[0], 1e-9), 1 - 1e-12)
                else:
                    theta = (8*m + 4)/(3.0*m*m); xx = np.sqrt(1 - min(max(z[0], 1e-9)*theta, 0.999999))
                upd(res.fun, dict(m=m, J=J, chart=chart, x=float(xx), y=np.round(np.clip(z[1:], 0, 1), 6).tolist()))
    print(f'  {nstart} starts done')

if part in (0, 3):
    print('== structured scan (corners and equal configurations) ==')
    def grid_h(m):
        theta = (8*m + 4)/(3.0*m*m)
        xs = np.linspace(1e-6, 1 - 1e-6, 4001)
        hs = [1 - xs, 10.0**np.linspace(-15, -1, 600), 1 - 10.0**np.linspace(-15, -1, 300)]
        tl = np.linspace(1e-6, 5.0, 2001)*theta
        tl = tl[tl < 0.999]
        hs.append(tl/(1 + np.sqrt(1 - tl)))
        return np.concatenate(hs)
    tot = 0; neg = 0
    for m in (29, 29.5, 30, 31, 35, 50, 100, 1000, 1e6):
        delta = 1.0/(m + 1.0); a = m/(m + 1.0); theta = (8*m + 4)/(3.0*m*m)
        h = grid_h(m); x = 1 - h; t = h*(2 - h); D = (delta + a*h)/t
        wmax = np.minimum(0.5, t/(theta + t))
        best_m = (np.inf, None)
        for J in range(2, 51):
            # k factors with w = wmax*(1-y) and J-k factors with w = 0 (s = 1); y on a small grid
            for k in range(0, J + 1):
                for y in ((0.0, 0.25, 0.5, 0.75) if k > 0 else (0.0,)):
                    w = wmax*(1 - y); s = 1 - w
                    sigma = k*s + (J - k)
                    q = k*s*(1 + w) + (J - k)
                    mustar = k*s*(t + w)/(w + s*t) + (J - k)
                    U = 2*a*x - 1 + 2*x*x*D*sigma
                    val = (a*sigma + x*np.minimum(sigma*U, mustar*U) - 2*x*D*q)/sigma
                    tot += val.size; neg += int((val <= 0).sum())
                    i = int(np.argmin(val))
                    if val[i] < best_m[0]:
                        best_m = (float(val[i]), dict(m=m, J=J, k=k, y=y, x=float(x[i])))
        upd(best_m[0], best_m[1])
        print(f'  m = {m:<8g}: min f = {best_m[0]:.10f} at J = {best_m[1]["J"]}, k = {best_m[1]["k"]} factors at'
              f' s_min + {best_m[1]["y"]}(1 - s_min), x = {best_m[1]["x"]:.6f}')
    print(f'  {tot} evaluations, {neg} with LHS <= 0')

print(f'\nsmallest LHS/sigma found by this script: {overall[0]:.12f} at {overall[1]}')
print('RESULT:', 'no counterexample' if overall[0] > 0 else 'COUNTEREXAMPLE')
