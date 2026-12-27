# Adversarial global search for a negative value in Proposition 9.7, J=2,3,4; plus some extreme J.
import numpy as np, sys
sys.path.insert(0, "code/referee/T3-products_*")
from s4_proposition import coeffs, cosmat, minval
from scipy.optimize import differential_evolution

for m in (8, 9, 10, 20, 60):
    L = 12
    th = np.linspace(0, np.pi, L * m + 1)
    CM = np.cos(np.outer(np.arange(m + 1), th))
    for J in (2, 3, 4):
        def f(p):
            a = coeffs(m, np.minimum(10 ** p, 4))
            w = 2 * a; w[0] = a[0]
            return (w @ CM).min()
        res = differential_evolution(f, [(-10, np.log10(4))] * J, seed=1, popsize=12, maxiter=60, tol=1e-9)
        v, t = minval(m, np.minimum(10 ** res.x, 4))
        print("m=%2d J=%d: global min of sum/coeff_0 = %.7f at zeta=%s theta/pi=%.4f" % (m, J, v, np.array2string(np.sort(np.minimum(10**res.x, 4)), precision=3), t / np.pi))
for m in (8, 9, 20, 60):
    for z in (1e-9, 0.5, 2, 4):
        for J in (50, 400):
            v, t = minval(m, [z] * J)
            print("m=%2d J=%3d all zeta=%g : min %.6g" % (m, J, z, v), end=";  ")
        print()

from fractions import Fraction as Fr
print("exact J=2, zeta->0, theta=pi:", {m: 1 + 2 * sum((-1)**k * Fr(m + 1 - k, m + 1) * Fr(m * m - k * k, m * m) for k in range(1, m + 1)) for m in (2, 8, 9, 10, 20)})

# the remark: Omega_i < 0 near x=1 iff r + r^-2 > 2m-1
from mpmath import mp, mpf, sqrt, findroot
mp.dps = 30
def Om(r, x, nu):
    t = 1 - x * x; S = sqrt(1 - (1 - r * r) * x * x); u = r / S; s = 1 + u; l = 1 + r
    return x * s - (nu - 2 * x) * (s - l * t) - x * x * (nu - x) * s * (s * (1 - u) / t + l)
for m in (8, 20, 100):
    nu = 1 + mpf(1) / m
    r0 = findroot(lambda r: r + r**-2 - (2 * m - 1), 1 / sqrt(2 * m - 1))
    print("m=%d: critical r = %s ; Omega at x=1-1e-12 for r=0.98 r0: %s, for r=1.02 r0: %s" % (m, mp.nstr(r0, 8), mp.nstr(Om(r0 * mpf('0.98'), 1 - mpf(10)**-12, nu), 6), mp.nstr(Om(r0 * mpf('1.02'), 1 - mpf(10)**-12, nu), 6)))
