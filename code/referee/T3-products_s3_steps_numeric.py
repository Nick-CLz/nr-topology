# Numerical test of Steps 2,3,4 and of G' <= 0 (Proposition 9.7), many r, x, nu; includes extreme cases.
import numpy as np
rng = np.random.default_rng(12345)


def parts(r, x, nu):
    t = (1 - x) * (1 + x)
    S = np.sqrt(t + r * r * x * x)
    u = r / S
    sg = 1 + u
    la = 1 + r
    # accurate forms: (sigma(1-u))/t = (1-r^2)/S^2 ; sigma-lam t from (siglam)
    q = (1 - r) * (1 + r) / S**2
    d = la * x * x * (S + r) * (1 + S - r) / (S * (1 + S))      # sigma - lambda t
    return t, S, u, sg, la, q, d


def Omega(r, x, nu):
    t, S, u, sg, la, q, d = parts(r, x, nu)
    return x * sg - (nu - 2 * x) * d - x * x * (nu - x) * sg * (q + la)


def tX(ri, rj, x, nu):   # t * X_ij
    t, Si, ui, si, li, qi, di = parts(ri, x, nu)
    t, Sj, uj, sj, lj, qj, dj = parts(rj, x, nu)
    return x * x * (nu - x) * (si * dj + sj * di)


N = 4_000_000
def draw_r(n, kind):
    if kind == 0:
        return rng.uniform(0, 2, n)
    if kind == 1:
        return 10 ** rng.uniform(-8, np.log10(2), n)
    if kind == 2:
        return np.clip(1 + rng.normal(size=n) * 10 ** rng.uniform(-6, 0, n), 1e-9, 2)
    return 2 - 10 ** rng.uniform(-8, 0.3, n).clip(None, 0.29)


def draw_x(n, kind):
    if kind == 0:
        return rng.uniform(0, 1, n)
    if kind == 1:
        return 10 ** rng.uniform(-6, 0, n) * (1 - 1e-15)
    return 1 - 10 ** rng.uniform(-12, 0, n) * (1 - 1e-12)


minX = np.inf; min3a = np.inf; min3b = np.inf; min4 = np.inf; min4b = np.inf
for rep in range(24):
    n = 500_000
    r = np.maximum(draw_r(n, rep % 4), 1e-12)
    r2 = np.maximum(draw_r(n, (rep // 4) % 4), 1e-12)
    x = draw_x(n, rep % 3)
    x = np.clip(x, 1e-12, 1 - 1e-15)
    m = rng.integers(8, 200, n).astype(float)
    m[rng.random(n) < 0.5] = 8
    m[rng.random(n) < 0.1] = 1e6
    nu = 1 + 1 / m
    t = (1 - x) * (1 + x)
    X_t = tX(r, r2, x, nu)
    minX = min(minX, X_t.min())
    Om = Omega(r, x, nu)
    sg = parts(r, x, nu)[3]
    E = Om / (x * sg)
    a = r >= 1
    min3a = min(min3a, E[a].min())
    b = (r <= 1) & (x <= 2 / 3)
    min3b = min(min3b, E[b].min())
    c = (r <= 1) & (x >= 2 / 3)
    val = (Om + 0.5 * X_t / t) / (x * sg)
    if c.any():
        min4 = min(min4, val[c].min())
print("min t*X_ij                               :", minX)
print("min E, r>=1                              :", min3a)
print("min E, r<=1, x<=2/3                      :", min3b)
print("min (Omega_i+X_ij/2)/(x sigma_i), step 4 :", min4, "  (claimed >= 1/144 = %.5f)" % (1 / 144))

# structured minimisation for the three quantities, nu = 9/8
from scipy.optimize import minimize, differential_evolution
nu = 9 / 8
f3a = lambda p: Omega(p[0], p[1], nu) / (p[1] * parts(p[0], p[1], nu)[3])
r3a = differential_evolution(f3a, [(1, 2), (1e-6, 1 - 1e-9)], tol=1e-12, seed=1)
print("E, r in [1,2]: min", r3a.fun, "at r,x =", r3a.x)
r3b = differential_evolution(f3a, [(1e-9, 1), (1e-6, 2 / 3)], tol=1e-12, seed=1)
print("E, r in (0,1], x<=2/3: min", r3b.fun, "at r,x =", r3b.x)


def f4(p):
    ri, rj, x = p
    t = (1 - x) * (1 + x)
    return (Omega(ri, x, nu) + 0.5 * tX(ri, rj, x, nu) / t) / (x * parts(ri, x, nu)[3])


r4 = differential_evolution(f4, [(1e-9, 1), (1e-9, 2), (2 / 3, 1 - 1e-7)], tol=1e-12, seed=1, popsize=40, maxiter=3000)
print("step 4 quantity: min", r4.fun, "at ri,rj,x =", r4.x)
