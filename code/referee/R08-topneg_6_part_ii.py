#!/usr/bin/env python3
"""
Referee R08-topneg, script 6 (NUMERICAL, mpmath 60 digits; part (3) double precision, information only).

Part (ii) of Theorem thm:topneg and the last sentence of the theorem.

 (1) H < -1, R = sqrt(-1-H), rho^2 = n(-1-H).  The configurations of Proposition prop:negative (i):
       n even: n/2 pairs +-R e^{i phi_i} (all pairs equal, and pairs with random arguments);
       n odd : a regular n-gon of radius R with one vertex x_1 replaced by -x_1;
     they have norm rho, E_k(x;H) = 0 for k = 1..m (E_k from the DEFINITION, by discrete Fourier transform of
     theta -> sum_j (H+|e^{i theta}-x_j|^2)^m), and their distance to the set of regular n-gons is positive.
     For even n two configurations with different angles between the pairs are not rotations of each other
     (so the family gives infinitely many zeros modulo rotation).
 (2) The regular n-gons of norm rho are zeros as well (every real H).
 (3) Information: for n = 3, 5 (odd) and H = -2 the number of classes of zeros modulo rotation that a random
     search finds on the sphere rho^2 = n(-1-H), compared with (n-1)!.

No file is read or written.  Run time: about 10 s.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')
import random
from itertools import permutations
from math import factorial
import mpmath as mp
import numpy as np
from scipy.optimize import least_squares

mp.mp.dps = 60
random.seed(6)

def E_numeric(x, H, m):
    M = 2 * m + 3
    vals = []
    for t in range(M):
        z = mp.expjpi(mp.mpf(2 * t) / M)
        vals.append(sum((H + abs(z - xj) ** 2) ** m for xj in x))
    E = [(-1) ** k * sum(vals[t] * mp.expjpi(mp.mpf(2 * t * k) / M) for t in range(M)) / M for k in range(1, m + 1)]
    spread = max(abs(v - vals[0]) for v in vals)          # the function itself must be constant
    return E, spread

def dist_to_regular(x):
    """distance of x to the set of labelled regular n-gons (any radius, rotation, labelling), n <= 8"""
    n = len(x)
    best = mp.inf
    nx2 = sum(abs(v) ** 2 for v in x)
    for p in permutations(range(1, n)):
        perm = [0] + list(p)
        # minimise |x - zeta u|^2 over zeta in C, u_j = omega^{perm_j}:  |x|^2 - |<u,x>|^2/n
        ip = sum(mp.expjpi(-mp.mpf(2 * perm[j]) / n) * x[j] for j in range(n))
        best = min(best, nx2 - abs(ip) ** 2 / n)
    return mp.sqrt(max(best, 0))

all_ok = True
print("(1),(2) configurations of Proposition prop:negative (i)")
for n in (3, 4, 5, 6, 7, 8):
    m = n - 1
    for H in (mp.mpf('-1.01'), mp.mpf(-2), mp.mpf('-37.5')):
        R = mp.sqrt(-1 - H)
        rho2 = n * (-1 - H)
        configs = []
        if n % 2 == 0:
            phi0 = mp.mpf(random.uniform(0, 6.28))
            configs.append(("all pairs equal", [(-1) ** j * R * mp.expj(phi0) for j in range(n)]))
            phis = [mp.mpf(random.uniform(0, 6.28)) for _ in range(n // 2)]
            configs.append(("random pairs", [(-1) ** j * R * mp.expj(phis[j // 2]) for j in range(n)]))
            phis2 = list(phis); phis2[0] += mp.mpf('0.37')
            configs.append(("random pairs, one pair turned", [(-1) ** j * R * mp.expj(phis2[j // 2]) for j in range(n)]))
        else:
            phi0 = mp.mpf(random.uniform(0, 6.28))
            x = [R * mp.expj(phi0 + 2 * mp.pi * j / n) for j in range(n)]
            x[0] = -x[0]
            configs.append(("regular n-gon with one vertex reflected", x))
        reg = [R * mp.expj(mp.mpf('0.3') + 2 * mp.pi * j / n) for j in range(n)]
        Ereg, spread_reg = E_numeric(reg, H, m)
        size = sum((abs(H) + (1 + R) ** 2) ** m for _ in range(n))
        ok = max(abs(e) for e in Ereg) / size < mp.mpf(10) ** -50
        line = []
        for name, x in configs:
            E, spread = E_numeric(x, H, m)
            zero = max(abs(e) for e in E) / size < mp.mpf(10) ** -50 and spread / size < mp.mpf(10) ** -50
            norm_ok = abs(sum(abs(v) ** 2 for v in x) - rho2) < mp.mpf(10) ** -50 * rho2
            d = dist_to_regular(x) / mp.sqrt(rho2)
            ok = ok and zero and norm_ok and d > mp.mpf('0.01')
            line.append(f"{name}: zero {'yes' if zero else 'NO'}, norm rho {'yes' if norm_ok else 'NO'}, "
                        f"dist to regular n-gons/rho = {mp.nstr(d, 4)}")
        if n % 2 == 0:
            # two members of the family that are not rotations of each other: |<x,y>| < |x||y|
            xa, xb = configs[1][1], configs[2][1]
            ip = abs(sum(mp.conj(u) * v for u, v in zip(xa, xb))) / rho2
            ok = ok and ip < 1 - mp.mpf(10) ** -6
            line.append(f"|<x,y>|/rho^2 for two members = {mp.nstr(ip, 6)} < 1")
        if H == -2:
            print(f"    n = {n}, H = {mp.nstr(H, 5)}: regular n-gon of norm rho is a zero; " + "; ".join(line))
        else:
            print(f"    n = {n}, H = {mp.nstr(H, 5)}: {'same checks pass' if ok else 'FAILURE'}")
        all_ok = all_ok and ok

# ---------------------------------------------------------------- (3) information
rng = np.random.default_rng(66)

def gamma(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))

def Efun(x, H, m):
    t = np.abs(x) ** 2
    out = []
    for k in range(1, m + 1):
        L = (m - k) // 2
        inner = sum(gamma(m, k, l) * t ** l * (H + 1 + t) ** (m - 2 * l - k) for l in range(L + 1))
        out.append((x ** k * inner).sum(axis=-1))
    return np.stack(out, axis=-1)

print("(3) information (double precision): classes of zeros modulo rotation found by a random search, H = -2")
for n, starts in ((3, 150), (5, 250)):
    m = n - 1; H = -2.0; rho = np.sqrt(n * (-1 - H))
    w = np.exp(2j * np.pi * np.arange(n) / n)
    U = np.array([w[[0] + list(p)] for p in permutations(range(1, n))]) / np.sqrt(n)
    classes = []          # unit vectors
    for _ in range(starts):
        v = rng.normal(size=n) + 1j * rng.normal(size=n); a0 = rho * v / np.linalg.norm(v)
        def res(y):
            a = y[:n] + 1j * y[n:]
            f = Efun(a, H, m)
            return np.concatenate([f.real, f.imag, [np.vdot(a, a).real - rho ** 2, np.vdot(a0, a).imag]])
        sol = least_squares(res, np.concatenate([a0.real, a0.imag]), method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        if np.abs(sol.fun).max() < 1e-10:
            a = sol.x[:n] + 1j * sol.x[n:]; a = a / np.linalg.norm(a)
            if not any(abs(np.vdot(b, a)) > 1 - 1e-6 for b in classes):
                classes.append(a)
    reg = sum(1 for a in classes if np.abs(U.conj() @ a).max() > 1 - 1e-6)
    on_circle = sum(1 for a in classes if np.abs(np.abs(a) * rho - 1).max() < 1e-6)
    print(f"    n = {n}: {len(classes)} classes found, {reg} of them regular n-gons ((n-1)! = {factorial(n-1)}), "
          f"{on_circle} with all |x_j| = sqrt(-1-H)")
    all_ok = all_ok and len(classes) > factorial(n - 1) and reg <= factorial(n - 1)
print("ALL PASS" if all_ok else "SOME CHECK FAILED")
