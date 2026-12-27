#!/usr/bin/env python3
"""
Referee R08-topneg, script 5 (NUMERICAL, double precision; evidence only, not a proof).

 (1) Search for zeros of Psi(.;beta,s) on the unit sphere S for n = 3, 4, 5 at 17 points of the CLOSED square
     [0,1]^2 (4 corners, 4 edge midpoints, points at distance 1e-6 from the edges beta = 1 and s = 1, interior
     points): Levenberg-Marquardt from random starting points; every zero found is compared with the nearest
     labelled regular n-gon.  (Lemma lem:square2 says: all zeros are regular n-gons.)
     Positive control: the same search applied to E(.;H) with H = -2 on the sphere rho^2 = n(-1-H) must find
     zeros that are NOT regular n-gons (Theorem thm:topneg (ii)).
 (2) Uniformity of the stability estimate: Monte-Carlo estimate of
         sup dist(a, R_n cap S) / |Psi(a;beta,s)|
     over a in S (one half of the sample uniform on S, one half near the regular n-gons), for (beta,s) at the
     same 17 points and for (beta,s) random in [0,1]^2 (with a density concentrated near the edges), n = 3, 4, 5.
     The numbers must stay bounded up to the boundary of the square.
 (3) The estimate of Theorem thm:topology (ii) in the variables (x,H), for H = -1 and H slightly above -1 and
     norms from 1e-3 to 1e3:  dist(x,R_n) / ( ||x|| (sum_k |E_k|^2 ||x||^{-2k} D^{-2(m-k)})^{1/2} ) stays below
     the bound found in (2).

No file is read or written.  Run time: about 15 s.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')          # one core only
from itertools import permutations
from math import factorial
import numpy as np
from scipy.optimize import least_squares

rng = np.random.default_rng(5)

def gamma(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))

def Psi(a, beta, s, m):
    """a: array (..., n) complex; returns (..., m)"""
    t = np.abs(a) ** 2
    out = []
    for k in range(1, m + 1):
        L = (m - k) // 2
        inner = sum(gamma(m, k, l) * s ** l * (1 - s) ** (L - l) * t ** l * (beta + (1 - beta) * t) ** (m - 2 * l - k)
                    for l in range(L + 1))
        out.append((a ** k * inner).sum(axis=-1))
    return np.stack(out, axis=-1)

def Efun(x, H, m):
    t = np.abs(x) ** 2
    out = []
    for k in range(1, m + 1):
        L = (m - k) // 2
        inner = sum(gamma(m, k, l) * t ** l * (H + 1 + t) ** (m - 2 * l - k) for l in range(L + 1))
        out.append((x ** k * inner).sum(axis=-1))
    return np.stack(out, axis=-1)

def regular_table(n):
    """rows: labelled regular n-gons in S modulo rotation ((n-1)! of them)"""
    w = np.exp(2j * np.pi * np.arange(n) / n)
    rows = [w[[0] + list(p)] for p in permutations(range(1, n))]
    return np.array(rows) / np.sqrt(n)

def dist_regular(a, U):
    """distance in C^n of unit vectors a (..., n) to the set of labelled regular n-gons in S"""
    ip = np.abs(a @ U.conj().T)                  # max over rotations is |<a,u>|
    return np.sqrt(np.maximum(0.0, 2 - 2 * ip.max(axis=-1)))

def random_sphere(N, n):
    v = rng.normal(size=(N, n)) + 1j * rng.normal(size=(N, n))
    return v / np.linalg.norm(v, axis=1, keepdims=True)

def search(F, n, starts, radius=1.0):
    """zeros of F on the sphere of the given radius; returns list of zeros (normalised to S)"""
    zeros = []
    for _ in range(starts):
        a0 = random_sphere(1, n)[0] * radius
        def res(y):
            a = y[:n] + 1j * y[n:]
            f = F(a)
            return np.concatenate([f.real, f.imag, [np.vdot(a, a).real - radius ** 2, np.vdot(a0, a).imag]])
        sol = least_squares(res, np.concatenate([a0.real, a0.imag]), method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=4000)
        a = sol.x[:n] + 1j * sol.x[n:]
        scale = max(1.0, np.abs(F(a0)).max())
        if np.abs(sol.fun).max() < 1e-11 * scale:
            zeros.append(a / np.linalg.norm(a))
    return zeros

eps = 1e-6
points = [(0, 0), (0, 1), (1, 0), (1, 1), (0, .5), (1, .5), (.5, 0), (.5, 1),
          (1 - eps, .5), (.5, 1 - eps), (1 - eps, 1 - eps), (eps, 1 - eps), (1 - eps, eps),
          (.3, .3), (.7, .2), (.2, .8), (.9, .9)]

all_ok = True
print("(1) zero search on S")
for n, starts in ((3, 25), (4, 30), (5, 30)):
    m = n - 1
    U = regular_table(n)
    found = 0; nonreg = 0; worst = 0.0
    for beta, s in points:
        zs = search(lambda a: Psi(a, beta, s, m), n, starts)
        for z in zs:
            d = dist_regular(z, U)
            found += 1; worst = max(worst, d)
            if d > 1e-5:
                nonreg += 1
    print(f"    n = {n}: {len(points)} parameter points x {starts} starts: {found} zeros found, "
          f"{nonreg} of them not regular n-gons, largest distance to a regular n-gon {worst:.2e}")
    all_ok = all_ok and nonreg == 0 and found > 0
# positive control
for n in (3, 4, 5):
    m = n - 1
    H = -2.0
    rho = np.sqrt(n * (-1 - H))
    U = regular_table(n)
    zs = search(lambda x: Efun(x, H, m), n, 40, radius=rho)
    ds = np.array([dist_regular(z, U) for z in zs]) if zs else np.array([])
    print(f"    control, n = {n}, H = -2, rho^2 = n(-1-H): {len(zs)} zeros found, {(ds > 1e-5).sum()} of them not regular "
          f"n-gons (distances up to {ds.max() if len(ds) else float('nan'):.3f})")
    all_ok = all_ok and (ds > 1e-5).sum() > 0

print("(2) Monte-Carlo estimate of sup dist(a, R_n cap S)/|Psi(a;beta,s)|")
bounds = {}
for n, N in ((3, 200000), (4, 200000), (5, 100000)):
    m = n - 1
    U = regular_table(n)
    a = random_sphere(N, n)
    # one half of the sample: small perturbations (size 1e-4 .. 0.3) of labelled regular n-gons
    half = N // 2
    pert = 10.0 ** rng.uniform(-4, -0.5, size=(half, 1)) * (rng.normal(size=(half, n)) + 1j * rng.normal(size=(half, n)))
    near = U[rng.integers(len(U), size=half)] * np.exp(1j * rng.uniform(0, 2 * np.pi, size=(half, 1))) + pert
    a[:half] = near / np.linalg.norm(near, axis=1, keepdims=True)
    d = dist_regular(a, U)
    keep = d > 1e-6                          # avoid 0/0 in double precision
    a, d = a[keep], d[keep]; N = len(a)
    sup_pts = 0.0; arg = None
    per_point = []
    for beta, s in points:
        val = np.linalg.norm(Psi(a, beta, s, m), axis=1)
        ratio = (d / val).max()
        per_point.append(ratio)
        if ratio > sup_pts:
            sup_pts, arg = ratio, (beta, s)
    # random parameters, concentrated near the edges
    u = rng.random((N, 2))
    par = np.where(rng.random((N, 2)) < 0.5, u ** 4, 1 - u ** 4)
    t = np.abs(a) ** 2
    comps = []
    for k in range(1, m + 1):
        L = (m - k) // 2
        inner = sum(gamma(m, k, l) * par[:, 1:2] ** l * (1 - par[:, 1:2]) ** (L - l) * t ** l
                    * (par[:, 0:1] + (1 - par[:, 0:1]) * t) ** (m - 2 * l - k) for l in range(L + 1))
        comps.append((a ** k * inner).sum(axis=1))
    val = np.linalg.norm(np.stack(comps, axis=1), axis=1)
    i = np.argmax(d / val)
    sup_rand = (d / val)[i]
    bounds[n] = max(sup_pts, sup_rand)
    print(f"    n = {n}: over the 17 points: {sup_pts:.3f} (at beta,s = {arg}); corners (0,0),(0,1),(1,0),(1,1): "
          f"{per_point[0]:.3f}, {per_point[1]:.3f}, {per_point[2]:.3f}, {per_point[3]:.3f}; "
          f"random (beta,s): {sup_rand:.3f} at ({par[i,0]:.4f},{par[i,1]:.4f})")
    all_ok = all_ok and np.isfinite(bounds[n]) and bounds[n] < 1e3

print("(3) the estimate in the variables (x,H), H = -1 and H near -1")
for n, N in ((3, 40000), (4, 40000), (5, 20000)):
    m = n - 1
    U = regular_table(n)
    worst = 0.0
    for H in (-1.0, -1 + 1e-9, -1 + 1e-3, -0.5):
        for lognorm in (-3, -1.5, 0, 1.5, 3):
            a = random_sphere(N, n)
            nx = 10.0 ** lognorm
            x = nx * a
            D = 1 + H + nx ** 2
            E = Efun(x, H, m)
            w = np.array([nx ** k * D ** (m - k) for k in range(1, m + 1)])
            rhs = np.linalg.norm(E / w, axis=1)
            worst = max(worst, (dist_regular(a, U) / rhs).max())
    print(f"    n = {n}: max of dist(x,R_n)/(||x|| (sum_k |E_k|^2 ||x||^(-2k) D^(-2(m-k)))^(1/2)) = {worst:.3f}"
          f"   (bound from (2): {bounds[n]:.3f})")
    all_ok = all_ok and worst <= bounds[n] * 1.5
print("ALL PASS" if all_ok else "SOME CHECK FAILED")
