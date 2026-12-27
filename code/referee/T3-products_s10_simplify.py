# Verification of the proposed simplification of Steps 3 and 4 (single threshold x=9/16) and of the
# alternative proof of Lemma 9.6; range of m for which G'<=0 holds for J=2.
import sympy as sp, numpy as np
R = sp.Rational
x, t, r, s = sp.symbols('x t r s', positive=True)

print("== exact part")
print("t >= 1-(9/16)^2 =", 1 - R(9, 16)**2, "> 2/3:", 1 - R(9, 16)**2 > R(2, 3), " < 7/10:", 1 - R(9, 16)**2 < R(7, 10))
f = 1 + 1 / t + t / 4
print("f(t)=1+1/t+t/4: f' =", sp.diff(f, t), " f(2/3) =", f.subs(t, R(2, 3)), " f(1) =", f.subs(t, 1))
pol = sp.expand(1 - R(9, 8) * x * (R(9, 8) - 2 * x) - R(8, 3) * x * (R(9, 8) - x))
print("quadratic:", pol, " (273/64)^2 =", R(273, 64)**2, "~", float(R(273, 64)**2), " 4*59/12 =", R(59, 3), "~", float(R(59, 3)))
print("minimum value of the quadratic:", 1 - R(273, 64)**2 / (4 * R(59, 12)), float(1 - R(273, 64)**2 / (4 * R(59, 12))))
print("r>=1, x>=9/16: 1-9/4*81/256 =", 1 - R(9, 4) * R(81, 256))
# step 4, r_j<=1 : 2 + s/2 + s/2 -(s-1)/t = 3-(s-1)(1/t-1)
print("step4 r_j<=1:", sp.simplify(2 + s - (s - 1) / t - (3 - (s - 1) * (1 / t - 1))) == 0)
# r_j>=1 : 2+3/2+s/2-(s-1)/t = 4-(s-1)(1/t-1/2)
print("step4 r_j>=1:", sp.simplify(2 + R(3, 2) + s / 2 - (s - 1) / t - (4 - (s - 1) * (1 / t - R(1, 2)))) == 0,
      "; value at s=2, t=7/10:", 4 - (R(10, 7) - R(1, 2)), float(4 - (R(10, 7) - R(1, 2))))
print("1-31/10*81/256 =", 1 - R(31, 10) * R(81, 256), float(1 - R(31, 10) * R(81, 256)))

print("== numerical part")
rng = np.random.default_rng(4)
N = 3000000
for name, draw in [("uniform", lambda: rng.uniform(1e-12, 1, N)), ("log", lambda: 10 ** rng.uniform(-10, 0, N))]:
    ri = draw(); rj = 2 * draw(); X = np.where(rng.random(N) < .5, rng.uniform(9 / 16, 1, N), 1 - (7 / 16) * 10 ** rng.uniform(-10, 0, N))
    X = np.clip(X, 9 / 16, 1 - 1e-14)
    nu = 9 / 8
    T = (1 - X) * (1 + X)
    Si = np.sqrt(T + ri**2 * X**2); Sj = np.sqrt(T + rj**2 * X**2)
    si = 1 + ri / Si; sj = 1 + rj / Sj; li = 1 + ri; lj = 1 + rj
    br = -(sj - 1) / T + li + lj / 2 + li * sj / (2 * si)
    print("   step 4 bracket on x>=9/16, %s: max %.6f (claimed <= 43/14=%.6f)" % (name, br.max(), 43 / 14))

print("== alternative proof of Lemma 9.6: int G sin = [G(1)(1-cos xi) - int G' (1-cos xi x)]/xi")
from mpmath import mp, mpf, quad, sin, cos, exp
mp.dps = 25
G = lambda y: (1 - y)**2 * exp(-y) + mpf('0.3') - y / 7
dG = lambda y: -2 * (1 - y) * exp(-y) - (1 - y)**2 * exp(-y) - mpf(1) / 7
for xi in (mpf('0.7'), mpf(5), mpf(23)):
    a = quad(lambda y: G(y) * sin(xi * y), [i / mpf(8) for i in range(9)])
    b = (G(1) * (1 - cos(xi)) - quad(lambda y: dG(y) * (1 - cos(xi * y)), [i / mpf(8) for i in range(9)])) / xi
    print("   xi=%s: %s %s" % (xi, mp.nstr(a, 15), mp.nstr(b, 15)))

print("== min over r1,r2,x of -tG'/(F x (sigma1+sigma2)), J=2, as a function of m")
from scipy.optimize import differential_evolution


def val(p, nu):
    r1, r2, X = 10 ** p[0], 10 ** p[1], p[2]
    T = (1 - X) * (1 + X)
    tot = 0; sg = []; d = []; ss = 0
    for q in (r1, r2):
        S = np.sqrt(T + q * q * X * X)
        g = 1 + q / S
        dl = (1 + q) * X * X * (S + q) * (1 + S - q) / (S * (1 + S))
        sg.append(g); d.append(dl)
        tot += X * g - (nu - 2 * X) * dl - X * X * (nu - X) * g * ((1 - q * q) / S**2 + 1 + q)
    tot += X * X * (nu - X) * (sg[0] * d[1] + sg[1] * d[0]) / T
    return tot / (X * sum(sg))


for m in range(1, 13):
    res = differential_evolution(lambda p: val(p, 1 + 1 / m), [(-6, np.log10(2)), (-6, np.log10(2)), (1e-4, 1 - 1e-9)], seed=2, tol=1e-10, popsize=30, maxiter=600)
    print("   m=%2d: min = %.6f at r=(%.4g, %.4g), x=%.4f" % (m, res.fun, 10 ** res.x[0], 10 ** res.x[1], res.x[2]))
