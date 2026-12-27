# Numerical tests of claims in the introduction and in the remarks of my part.
# 1. Theorem 1.3(i)/1.4/1.5: search for zeros of E(.;H) for random H >= -1 (n = 3..6) -> only regular n-gons; for H < -1 non-regular ones are found.
# 2. Theorem 1.3(ii)/1.5(i): the quotient dist(x,R_n)/(||x|| * root) stays bounded for all H >= -1 (random sample), including H -> -1, H -> oo.
# 3. The estimate with the factor (1+c)^{2 l_k} (last sentence of Section 9.5).
# 4. G_k: degree n-1-k, nonnegative coefficients, G_k(0) > 0 iff H > -1 (k < m).
import numpy as np, time
from math import factorial, comb
from itertools import permutations
from scipy.optimize import least_squares
t0 = time.time(); rng = np.random.default_rng(2026)
def gam(m, k, l): return factorial(m) / (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))
def E(x, H):
    m = len(x) - 1; y = np.abs(x) ** 2
    return np.array([np.sum(x ** k * sum(gam(m, k, l) * y ** l * (H + 1 + y) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))) for k in range(1, m + 1)])
def regular(x, tol=1e-6):
    n = len(x); r = np.abs(x)
    return r.max() - r.min() < tol * r.max() and max(abs(np.sum((x / r.max()) ** k)) for k in range(1, n)) < tol
def solve(n, H, rho, tries):
    m = n - 1; out = []
    for _ in range(tries):
        v = rng.normal(size=2 * n); v *= rho / np.linalg.norm(v); D = 1 + H + rho ** 2; sc = np.array([rho ** k * (abs(D) + rho) ** (m - k) for k in range(1, m + 1)])
        def F(v):
            e = E(v[:n] + 1j * v[n:], H) / sc; return np.concatenate([e.real, e.imag, [(v @ v) / rho ** 2 - 1]])
        s = least_squares(F, v, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=200)
        if np.abs(s.fun).max() < 1e-11: out.append(s.x[:n] + 1j * s.x[n:])
    return out
tot = 0
for n in (3, 4, 5, 6):
    for H in (-1., -.999, -.7, -.2, 0., 1., 30.):
        for rho in (.2, 1., 1.7, 5.):
            for x in solve(n, H, rho, 6): assert regular(x, 1e-4), (n, H, rho, x); tot += 1
print(f'H >= -1: {tot} zeros found for n = 3..6, all regular n-gons; {time.time()-t0:.1f}s', flush=True)
for n in (3, 4, 5, 6):
    H = -1.8; rho = np.sqrt(n * .8); xs = solve(n, H, rho, 60); nr = [x for x in xs if not regular(x, 1e-4)]
    print(f'H = {H}, n = {n}: {len(xs)} zeros found, {len(nr)} of them not regular'); assert nr
best = {}; best2 = {}
for n in (2, 3, 4, 5):
    m = n - 1; w = np.exp(2j * np.pi / n); gons = np.array([[w ** p[j] for j in range(n)] for p in ([0] + list(q) for q in permutations(range(1, n)))]) / np.sqrt(n); assert len(gons) == factorial(n - 1)
    b = b2 = 0
    for i in range(8000):
        a = rng.normal(size=n) + 1j * rng.normal(size=n)
        if i % 3: a = gons[rng.integers(len(gons))] + 10 ** rng.uniform(-3, -.3) * a
        a /= np.linalg.norm(a); H = -1 + 10 ** rng.uniform(-9, 4) if i % 5 else -1.; nx = 10 ** rng.uniform(-4, 3); x = nx * a; D = 1 + H + nx ** 2; c = nx ** 2 / D ** 2
        # dist(a, R_n) = min over gons and rotation and radius: || a - t u || with t = <a,u>, distance^2 = 1 - |<a,u>|^2
        d = np.sqrt(max(0., 1 - np.max(np.abs(gons.conj() @ a)) ** 2)); e = E(x, H); k = np.arange(1, m + 1); lk = (m - k) // 2
        q = np.sqrt(np.sum((np.abs(e) / (nx ** k * D ** (m - k))) ** 2)); q2 = np.sqrt(np.sum((np.abs(e) / (nx ** k * D ** (m - k) * (1 + c) ** lk)) ** 2))
        if d > 1e-6: b = max(b, d / q); b2 = max(b2, d / q2); assert q2 <= q * (1 + 1e-12)
    best[n] = b; best2[n] = b2
print('largest dist/(||x|| root), H >= -1:', {k: round(v, 3) for k, v in best.items()}, ' with the factor (1+c)^{-2l_k}:', {k: round(v, 3) for k, v in best2.items()}); assert max(best2.values()) < 100
for m in range(1, 9):
    for H in (-1., -.5, 0., 2.):
        for k in range(1, m + 1):
            P = np.zeros(1)
            for l in range((m - k) // 2 + 1): P = np.polynomial.polynomial.polyadd(P, gam(m, k, l) * np.concatenate([np.zeros(l), np.polynomial.polynomial.polypow([H + 1, 1], m - 2 * l - k)]))
            assert P.min() >= 0 and len(P) == m - k + 1 and P[-1] > 0 and abs(P[0] - comb(m, k) * (1 + H) ** (m - k)) < 1e-9 * (1 + P[0]) and ((P[0] > 0) == (H > -1 or k == m))
print(f'G_k as stated; {time.time()-t0:.1f}s')
