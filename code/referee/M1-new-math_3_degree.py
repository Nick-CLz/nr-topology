"""Checker M1-new-math, script 3: Remark rem:degree.

A  the hypothesis "g_k nondecreasing, u^(k-m) g_k(u) nonincreasing" is equivalent to |L_k| <= (m-k) log(r/s) (both directions, random functions);
   polynomials with nonnegative coefficients satisfy it if and only if their degree is at most m-k
B  the identity behind Proposition prop:criterion for f_k(r) = r^k g_k(r^2), w(r) = r^m, for arbitrary x (also with x_j = 0 and x_j = x_l)
C  n = 2,...,5: fine grid test of V(r,s,theta) > 0 for random admissible g_k (polynomials, and nonsmooth functions)
D  n = 2,...,5: zeros of random admissible systems by least squares: all regular n-gons; starts with x_j = 0 and x_j = x_l included
E  n = 6: explicit polynomials with nonnegative coefficients and degrees <= 5-k for which V(r,s,pi) < 0, exact rational values;
   the smallest value over all admissible L_k
F  the systems E_k(.;H), H >= -1: degree m-k, nonnegative coefficients, g_k(0) > 0 exactly for H > -1 (or k = m)
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import time
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from scipy.optimize import least_squares, minimize_scalar

T0 = time.time()
rng = np.random.default_rng(777)


def stamp(s):
    print("%s   [%.1f s]" % (s, time.time() - T0), flush=True)


def cm1(x):
    return 2 * np.sinh(x / 2) ** 2


class Poly:
    """nonnegative coefficients, degree <= d"""
    def __init__(self, d, zero_ok=True):
        c = 10.0 ** rng.uniform(-3, 3, d + 1)
        if zero_ok:
            c *= rng.random(d + 1) < .7
        if c.sum() == 0:
            c[rng.integers(0, d + 1)] = 1.0
        self.c = c

    def lg(self, t):                                  # log g(e^t)
        e = np.log(np.where(self.c > 0, self.c, 1.0)) + np.multiply.outer(t, np.arange(len(self.c)))
        e = np.where(self.c > 0, e, -np.inf)
        mx = e.max(-1)
        return mx + np.log(np.exp(e - mx[..., None]).sum(-1))


class Rough:
    """log g(e^t) piecewise linear with slopes in [0, d]: exactly the hypothesis of the remark, not C^1"""
    def __init__(self, d):
        k = rng.integers(2, 9)
        self.t = np.sort(rng.normal(0, 2, k))
        self.s = d * np.where(rng.random(k + 1) < .6, rng.integers(0, 2, k + 1), rng.random(k + 1))
        self.v = np.concatenate([[0], np.cumsum(self.s[1:-1] * np.diff(self.t))])

    def lg(self, t):
        t = np.asarray(t, float)
        y = np.interp(t, self.t, self.v)
        return y + np.where(t < self.t[0], self.s[0] * (t - self.t[0]), 0) + np.where(t > self.t[-1], self.s[-1] * (t - self.t[-1]), 0)


def system(n, kind=None):
    m = n - 1
    kind = kind or rng.choice(["poly", "rough"])
    return [Poly(m - k) if kind == "poly" else Rough(m - k) for k in range(1, m + 1)]


# ------------------------------------------------------------------ A
viol = 0
sharp = 0
for _ in range(20000):
    n = rng.integers(2, 6)
    m = n - 1
    G = system(n)
    a, b = rng.normal(0, 3, 2)                        # log r > log s
    lr, ls = max(a, b), min(a, b)
    tau = lr - ls
    for k in range(1, m + 1):
        L = (k - m) * tau + G[k - 1].lg(2 * lr) - G[k - 1].lg(2 * ls)
        viol += abs(L) > (m - k) * tau + 1e-9 * (1 + abs(L) + tau)
        sharp += m > k and abs(L) > .999 * (m - k) * tau
print("A  random systems, n = 2..5: violations of |L_k| <= (m-k) tau: %d (bound nearly attained %d times)" % (viol, sharp))
u, v, kk, mm = sp.symbols("u v k m", positive=True)
# L_k = (k-m) tau + log g(r^2)/g(s^2);  L_k >= -(m-k) tau <=> g(r^2) >= g(s^2);  L_k <= (m-k) tau <=> r^{2(k-m)} g(r^2) <= s^{2(k-m)} g(s^2)
r, s, gr, gs = sp.symbols("r s g_r g_s", positive=True)
L = (kk - mm) * sp.log(r / s) + sp.log(gr / gs)
A1 = sp.simplify(sp.expand_log(L + (mm - kk) * sp.log(r / s) - sp.log(gr / gs), force=True))
A2 = sp.simplify(sp.expand_log((mm - kk) * sp.log(r / s) - L - (sp.log(s ** (2 * (kk - mm)) * gs) - sp.log(r ** (2 * (kk - mm)) * gr)), force=True))
print("A  symbolic: L_k + (m-k)tau = log(g(r^2)/g(s^2)): %s;  (m-k)tau - L_k = log of the quotient of u^(k-m) g_k(u) at s^2 and r^2: %s" % (A1 == 0, A2 == 0))
# a polynomial with a coefficient c_d > 0, d > m-k, violates the second condition for large u
print("A  u^(k-m) u^d is nonincreasing iff d <= m-k: clear; so for polynomials with nonnegative coefficients the hypothesis is deg g_k <= m-k")


# ------------------------------------------------------------------ B
def lf(G, k, lr):                                     # log f_k(e^lr)
    return k * lr + G[k - 1].lg(2 * lr)


def V(G, n, lr, ls, th):
    m = n - 1
    o = np.cosh(m * (lr - ls)) + 0 * th
    for k in range(1, m + 1):
        o = o + 2 * (1 - k / n) * np.cosh(lf(G, k, lr) - lf(G, k, ls) - m * (lr - ls)) * np.cos(k * th)
    return o


err = 0
for _ in range(3000):
    n = rng.integers(2, 6)
    m = n - 1
    G = system(n)
    lr = rng.normal(0, .7, n)
    th = rng.uniform(0, 2 * np.pi, n)
    J = np.arange(n)
    if rng.random() < .4:
        J = J[:rng.integers(1, n)]                    # the other coordinates are 0
    if len(J) > 1 and rng.random() < .4:
        lr[1], th[1] = lr[0], th[0]                   # a double point
    E = [sum(np.exp(lf(G, k, lr[j]) + 1j * k * th[j]) for j in J) for k in range(1, m + 1)]
    rhs = 2 * sum((1 - k / n) * E[k - 1] * sum(np.exp(2 * m * lr[i] - lf(G, k, lr[i]) - 1j * k * th[i]) for i in J) for k in range(1, m + 1)).real
    W = sum(np.exp(2 * m * lr[i]) for i in J)
    lhs = (n - len(J)) * W + sum(2 * np.exp(m * (lr[i] + lr[j])) * V(G, n, lr[i], lr[j], th[i] - th[j]) for a, i in enumerate(J) for j in J[:a])
    size = (n - len(J)) * W + sum(2 * np.exp(m * (lr[i] + lr[j])) * V(G, n, lr[i], lr[j], 0.0) for a, i in enumerate(J) for j in J[:a])
    err = max(err, abs(lhs - rhs) / size)
print("B  identity (n-|J|) sum w^2 + sum 2 w w V = 2 Re sum c_k E_k(...): largest relative error %.1e (3000 cases, with zeros and double points)" % err)
stamp("B done")

# ------------------------------------------------------------------ C
TH = np.linspace(0, np.pi, 721)
for n in range(2, 6):
    m = n - 1
    F = np.abs(sum(np.exp(1j * k * TH) for k in range(n))) ** 2 / n
    low = np.inf
    cnt = 0
    for _ in range(700):
        G = system(n)
        ls = rng.normal(0, 2, 40)
        tau = 10 ** rng.uniform(-5, 1.0, 40)
        val = F[None, :] + cm1(m * tau)[:, None]
        nor = val.copy()
        for k in range(1, m):
            Lk = (k - m) * tau + G[k - 1].lg(2 * (ls + tau)) - G[k - 1].lg(2 * ls)
            val = val + 2 * (1 - k / n) * cm1(Lk)[:, None] * np.cos(k * TH)[None, :]
        low = min(low, (val / nor).min())
        cnt += val.size
    print("C  n=%d: %d values of V, min V/(F_n + cosh m tau - 1) = %.4f" % (n, cnt, low))
stamp("C done")


# ------------------------------------------------------------------ D
def regular(lr, th, tol=1e-5):
    a = np.sort(th % (2 * np.pi))
    return np.ptp(lr) < tol and np.abs(np.diff(np.append(a, a[0] + 2 * np.pi)) - 2 * np.pi / len(th)).max() < tol


for n in range(2, 6):
    m = n - 1
    found = reg = 0
    odd = []
    starts = 200 if n < 5 else 450
    for _ in range(starts):
        G = system(n, "poly")
        q = n if rng.random() < .7 else rng.integers(1, n + 1)            # number of nonzero coordinates
        if q == 1:
            continue
        lr0 = rng.normal(0, rng.choice([.05, .5, 1.5]), q)
        th0 = rng.uniform(0, 2 * np.pi, q)
        if rng.random() < .3:
            lr0[1], th0[1] = lr0[0], th0[0]

        def f(v):
            lr, th = np.clip(v[:q], -30, 30), v[q:]
            o = []
            for k in range(1, m + 1):
                w = lf(G, k, lr)
                w = np.exp(w - w.max())
                e = (w * np.exp(1j * k * th)).sum() / w.sum()
                o += [e.real, e.imag]
            return np.array(o)
        res = least_squares(f, np.concatenate([lr0, th0]), max_nfev=120, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        lr, th = res.x[:q], res.x[q:]
        if np.abs(res.fun).max() < 1e-10 and np.ptp(lr) < 12:
            found += 1
            if q == n and regular(lr, th):
                reg += 1
            else:
                odd.append((q, np.ptp(lr), np.abs(res.fun).max()))
    print("D  n=%d: %d starts, %d zeros, %d regular n-gons, others: %s" % (n, starts, found, reg, odd[:5]))
stamp("D done")


# ------------------------------------------------------------------ E
def Vpi_exact(g, uu, vv):
    """n = 6, theta = pi, r^2 = uu, s^2 = vv, uu*vv must be a square; g[k] = coefficient lists"""
    n, m = 6, 5
    ev = lambda c, x: sum(Fr(a) * x ** i for i, a in enumerate(c))
    rs = sp.sqrt(sp.Rational((uu * vv).numerator, (uu * vv).denominator))
    assert rs.is_rational
    rs = Fr(int(sp.numer(rs)), int(sp.denom(rs)))
    # f_k(r)/w(r) = r^(k-m) g_k(r^2); quotient q_k = (r/s)^(k-m) g_k(uu)/g_k(vv), (r/s) = uu/rs
    ratio = uu / rs
    tot = (ratio ** m + ratio ** -m) / 2
    for k in range(1, m + 1):
        qk = ratio ** (k - m) * ev(g[k], uu) / ev(g[k], vv)
        tot += 2 * (1 - Fr(k, n)) * (qk + 1 / qk) / 2 * (-1) ** k
    return tot


ex = {1: [1], 2: [0, 1, 1], 3: [1], 4: [1, 1], 5: [1]}
val = Vpi_exact(ex, Fr(3, 2), Fr(2, 3))
print("E  n=6, g_1=g_3=g_5=1, g_2=u+u^2, g_4=1+u, r^2=3/2, s^2=2/3, theta=pi: V =", val, "=", float(val))
eps = Fr(1, 1000)
ex2 = {1: [1, 0, 0, 0, eps], 2: [eps, 1, 1, eps], 3: [1, 0, eps], 4: [1, 1], 5: [1]}
val2 = Vpi_exact(ex2, Fr(3, 2), Fr(2, 3))
print("E  the same with g_1=1+eps u^4, g_2=eps+u+u^2+eps u^3, g_3=1+eps u^2, eps=1/1000 (all g_k(0)>0): V =", val2, "=", float(val2))
ex3 = {1: [1], 2: [1, 0, 0, 1], 3: [1], 4: [1, 1], 5: [1]}
val3 = Vpi_exact(ex3, Fr(3, 2), Fr(2, 3))
print("E  n=6, g_1=g_3=g_5=1, g_2=1+u^3, g_4=1+u (degrees <= 5-k, all g_k(0)=1): V =", val3, "=", float(val3))
# second route: formula (eq:V) literally, with f_k(r) = r^k g_k(r^2), w(r) = r^5, in the field Q(sqrt 6)
r_, s_ = sp.sqrt(sp.Rational(3, 2)), sp.sqrt(sp.Rational(2, 3))
gs_ = {1: lambda u: 1, 2: lambda u: 1 + u ** 3, 3: lambda u: 1, 4: lambda u: 1 + u, 5: lambda u: 1}
tot_ = (r_ ** 5 / s_ ** 5 + s_ ** 5 / r_ ** 5) / 2
for k in range(1, 6):
    q_ = (r_ ** k * gs_[k](r_ ** 2) / r_ ** 5) / (s_ ** k * gs_[k](s_ ** 2) / s_ ** 5)
    tot_ += 2 * (1 - sp.Rational(k, 6)) * (q_ + 1 / q_) / 2 * sp.cos(k * sp.pi)
print("E  the same by the formula for V with f_k = r^k g_k(r^2), w = r^5:", sp.nsimplify(sp.simplify(tot_)), "; equal:", sp.simplify(tot_ - sp.Rational(-1043, 5184)) == 0)
w = lambda t: np.cosh(5 * t) - 5 / 3 * np.cosh(4 * t) - np.cosh(2 * t) + 5 / 3
o = minimize_scalar(w, bounds=(.1, .8), method="bounded", options={"xatol": 1e-12})
print("E  closed form at theta=pi: V = cosh 5t - (5/3)cosh 4t - cosh 2t + 5/3, minimum %.6f at t = log(r/s) = %.6f (r/s = %.5f); negative for 0 < t < %.5f"
      % (o.fun, o.x, np.exp(o.x), __import__("scipy.optimize", fromlist=["brentq"]).brentq(w, .45, 1.5)))
x = sp.symbols("x", positive=True)
print("E  second-order term at t=0: V = %s t^2 + O(t^4)" % (sp.Rational(25, 2) - sp.Rational(5, 3) * 8 - 2))
for n in range(6, 12):                                # the same question for larger n: worst admissible L_k
    m = n - 1
    tt = np.geomspace(1e-3, 3, 600)[:, None]
    ths = np.linspace(0, np.pi, 2001)[None, :]
    F = np.abs(sum(np.exp(1j * k * ths) for k in range(n))) ** 2 / n
    W = F + cm1(m * tt)
    for k in range(1, m):
        W = W - 2 * (1 - k / n) * cm1((m - k) * tt) * np.maximum(-np.cos(k * ths), 0)
    i, j = np.unravel_index(np.argmin(W), W.shape)
    print("E  n=%d: min over |L_k| <= (m-k) tau of V = %.4f at tau=%.3f, theta/pi=%.4f" % (n, W[i, j], tt[i, 0], ths[0, j] / np.pi))

# ------------------------------------------------------------------ F
from math import factorial
tau_, h = sp.symbols("tau h", nonnegative=True)       # h = H+1 >= 0
ok = True
for n in range(2, 9):
    m = n - 1
    for k in range(1, m + 1):
        G = sp.Poly(sp.expand(sum(sp.Integer(factorial(m)) / (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k)) * tau_ ** l * (h + tau_) ** (m - 2 * l - k)
                                  for l in range((m - k) // 2 + 1))), tau_)
        ok &= G.degree() == m - k
        ok &= all(all(c >= 0 for c in sp.Poly(cf, h).coeffs()) for cf in G.all_coeffs())
        c0 = G.eval(0)
        ok &= sp.expand(c0 - sp.Integer(factorial(m)) / (factorial(k) * factorial(m - k)) * h ** (m - k)) == 0
print("F  E_k(.;H) with h = H+1 >= 0: degree m-k, coefficients nonnegative, g_k(0) = binom(m,k) h^(m-k), n = 2..8:", ok)
stamp("done")
