# (a) -tG'/F from numerical differentiation of the true omega against the split formula for J=2..6
# (b) G' <= 0 for random / extreme parameters
# (c) verification of two possible simplifications
from mpmath import mp, mpf, sqrt, diff
import numpy as np, random
mp.dps = 50
random.seed(11)


def split_value(rs, x, nu):
    t = 1 - x * x
    S = [sqrt(1 - (1 - r * r) * x * x) for r in rs]
    u = [r / s for r, s in zip(rs, S)]
    sg = [1 + v for v in u]
    la = [1 + r for r in rs]
    J = len(rs)
    Om = [x * sg[j] - (nu - 2 * x) * (sg[j] - la[j] * t) - x * x * (nu - x) * sg[j] * (sg[j] * (1 - u[j]) / t + la[j]) for j in range(J)]
    tot = sum(Om)
    for i in range(J):
        for j in range(J):
            if i != j:
                tot += mpf(1) / 2 * x * x * (nu - x) * (sg[i] * (sg[j] / t - la[j]) + sg[j] * (sg[i] / t - la[i]))
    return tot


worst = 0
for J in (2, 3, 4, 5, 6):
    for _ in range(40):
        rs = [random.choice([mpf(random.random()) * 2, mpf(10) ** (-random.random() * 4), mpf(1), mpf(2)]) for _ in range(J)]
        m = random.choice([1, 2, 5, 8, 9, 30, 1000])
        nu = 1 + mpf(1) / m
        x = mpf(random.random()) * mpf('0.98') + mpf('0.01')

        def omega(y):
            v = nu - y
            for r in rs:
                v *= r * (1 - y * y) / (r + sqrt(1 - (1 - r * r) * y * y))
            return v
        lam = sum(1 + r for r in rs)
        G = lambda y: -diff(omega, y, h=mpf(10)**-12) - lam * y * omega(y)
        F = omega(x) / (nu - x)
        # second derivative of omega directly
        d1 = diff(omega, x); d2 = diff(omega, x, 2)
        dG = -d2 - lam * omega(x) - lam * x * d1
        lhs = -(1 - x * x) * dG / F
        rhs = split_value(rs, x, nu)
        worst = max(worst, abs(lhs - rhs) / (1 + abs(rhs)))
print("(a) largest relative difference of -tG'/F and the split formula, J=2..6:", mp.nstr(worst, 5))

# (b)
rng = np.random.default_rng(8)


def tsplit(R, x, nu):
    """R: (J,N) ; returns t*(-tG'/F) computed stably"""
    t = (1 - x) * (1 + x)
    S = np.sqrt(t + R**2 * x**2)
    u = R / S
    sg = 1 + u
    la = 1 + R
    d = la * x * x * (S + R) * (1 + S - R) / (S * (1 + S))
    q = (1 - R) * (1 + R) / S**2
    Om = x * sg - (nu - 2 * x) * d - x * x * (nu - x) * sg * (q + la)
    out = t * Om.sum(0)
    J = R.shape[0]
    X = np.zeros_like(x)
    ssum = sg.sum(0); dsum = d.sum(0)
    # sum_{i<>j} sg_i d_j
    X = x * x * (nu - x) * (ssum * dsum - (sg * d).sum(0))
    return out + X, t, sg


print("(b) min over random parameters of  [-tG'/F] / (x * sum sigma_i)   (must be >=1/144 or so):")
for J in (2, 3, 4, 8, 30):
    mn = np.inf; arg = None
    for rep in range(12):
        N = 200000
        kind = rep % 6
        if kind == 0:
            R = rng.uniform(0, 2, (J, N))
        elif kind == 1:
            R = 10 ** rng.uniform(-9, np.log10(2), (J, N))
        elif kind == 2:
            R = np.tile(10 ** rng.uniform(-9, np.log10(2), N), (J, 1))
        elif kind == 3:
            R = np.where(rng.random((J, N)) < 0.5, 2.0, 10 ** rng.uniform(-9, 0, (J, N)))
        elif kind == 4:
            R = np.where(rng.random((J, N)) < 0.5, 1.0, 10 ** rng.uniform(-9, 0, (J, N)))
        else:
            R = 2 - 10 ** rng.uniform(-9, 0.29, (J, N))
        x = [rng.uniform(0, 1, N), 1 - 10 ** rng.uniform(-14, 0, N), 10 ** rng.uniform(-7, 0, N)][rep % 3]
        x = np.clip(x, 1e-9, 1 - 1e-15)
        nu = 9 / 8 if rep % 2 == 0 else 1 + 1 / rng.integers(8, 1000, N)
        v, t, sg = tsplit(R, x, nu)
        w = v / t / (x * sg.sum(0))
        i = w.argmin()
        if w[i] < mn:
            mn = w[i]; arg = (R[:, i][:4], x[i])
    print("   J=%2d  min %.6f at r=%s x=%.6f" % (J, mn, arg[0], arg[1]))

# (c1) simplification of Step 3
import sympy as sp
X, T = sp.symbols('x t')
R_ = sp.Rational
f = 1 + 1 / T + T / 4
print("(c1) 1+1/t+t/4 at t=2/3:", f.subs(T, R_(2, 3)), "; 175/256>2/3:", R_(175, 256) > R_(2, 3), "; at t=1:", f.subs(T, 1), ">= ... 9/4 =", R_(9, 4))
pol = sp.expand(1 - R_(9, 8) * X * (R_(9, 8) - 2 * X) - R_(8, 3) * X * (R_(9, 8) - X))
print("     common polynomial for x<=9/16:", pol, " discriminant:", sp.discriminant(pol, X), float(sp.discriminant(pol, X)),
      " (273/64)^2 =", R_(273, 64)**2, float(R_(273, 64)**2), "< 59/3")
Rr = rng.uniform(1e-9, 2, 2000000); xx = rng.uniform(0, 9 / 16, 2000000)
tt = 1 - xx**2; SS = np.sqrt(tt + Rr**2 * xx**2)
print("     numerically max B1 (x<=9/16, r in (0,2]) = %.5f <= 9/8, max B2 = %.5f <= 8/3" % (((1 + Rr) * (1 - Rr / (1 + SS))).max(), (1 + Rr + (1 - Rr**2) / SS**2).max()))
