import numpy as np, sympy as sp
rng = np.random.default_rng(10)
N = 6000000


def E(r, x, nu):
    S = np.sqrt((1 - x) * (1 + x) + r * r * x * x)
    return 1 - (nu - 2 * x) * x * (1 + r) * (1 - r / (1 + S)) - x * (nu - x) * (1 + r + (1 - r * r) / S**2)


# simplified Step 3, x<=9/16, all r in (0,2], all nu in (1,9/8]
r = np.where(rng.random(N) < .5, rng.uniform(1e-12, 2, N), 2 * 10 ** rng.uniform(-9, 0, N))
x = np.where(rng.random(N) < .5, rng.uniform(0, 9 / 16, N), 9 / 16 * 10 ** rng.uniform(-7, 0, N))
nu = 1 + rng.uniform(1e-9, 1 / 8, N)
gap = E(r, x, nu) - (1 - 273 / 64 * x + 59 / 12 * x**2)
print("Step 3 short: min of E - quadratic on x<=9/16:", gap.min(), "(must be >= 0 up to rounding)")
print("min of the quadratic on [0,9/16]:", min(1 - 273 / 64 * y + 59 / 12 * y * y for y in np.linspace(0, 9 / 16, 100001)))
r1 = rng.uniform(1, 2, N); x1 = rng.uniform(9 / 16, 1, N)
print("Step 3 short, r>=1, x>=9/16: min E =", E(r1, x1, nu).min(), ">= 295/1024 =", 295 / 1024)

# exact: J=1, m=2, theta=pi
R, S = sp.symbols('r S', positive=True)
k0 = 2 * R / (R + 1)                           # kappa(2r;0)=m A(0)
k1 = 2 * R * sp.Rational(3, 4) / (R + S)       # kappa(2r;1)=m A(1/2), S=sqrt((3+r^2)/4)
val = k0 - 2 * sp.Rational(2, 3) * k1
print("J=1, m=2, theta=pi: sum/kappa_0 - (S-1)/(r+S) =", sp.simplify(val / k0 - (S - 1) / (R + S)), " (negative iff S<1 iff r<1 iff zeta<2)")

# paper's method for J=1:  E >= 0 on (0,1) iff r >= r_c(m) ?
from scipy.optimize import brentq
xs = np.concatenate([np.linspace(1e-6, 1, 200001), 1 - np.geomspace(1e-9, 1e-2, 4001)])
for m in (8, 9, 10, 20, 60, 200, 1000):
    nu0 = 1 + 1 / m
    rc = brentq(lambda q: q + q**-2 - (2 * m - 1), 1e-6, 1)
    a = min(E(q, xs, nu0).min() for q in np.geomspace(rc * (1 + 1e-9), 2, 300))
    print("m=%4d r_c=%.5f (zeta_c=%.4f): min over r in [r_c,2], x in (0,1] of E = %.3g" % (m, rc, 2 * rc, a))
