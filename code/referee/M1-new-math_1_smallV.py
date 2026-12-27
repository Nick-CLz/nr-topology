"""Checker M1-new-math, script 1: the case n <= 5 in the proof of Theorem thm:kernelneg (display eq:smallV).

A  exact: weights 2 c_k (m-k)^2/m^2 and the constants 2/3, 2/9, 9/10, 3/10, 1/20, 13/20 - 9/(10 sqrt 2)
B  exact: beta_k in [0, m-k], g_m = 1 (so L_m = 0), g_k from the multinomial formula = coefficient of w^k in (C+w+1/w)^m
C  the bracket for n = 2,...,6 on a grid of 2 million theta, and its exact minimum for n = 5 (piecewise, by hand formula)
D  (cosh(x tau)-1)/x^2 nondecreasing in x
E  grid test of   V >= line 1 >= line 2 > 0   with the true L_k of the polynomials g_k (C_1 > C_2 > 0)
F  the same with arbitrary L_k, |L_k| <= (m-k) tau (worst choice for every theta, and random choices), n = 2,...,5
G  n = 6: the worst choice gives negative values
All differences cosh(x)-1 are computed as 2 sinh(x/2)^2, so that small tau is harmless.
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import time
from fractions import Fraction as Fr
from math import factorial
import numpy as np
import sympy as sp

T0 = time.time()


def stamp(s):
    print("%s   [%.1f s]" % (s, time.time() - T0), flush=True)


def cm1(x):
    return 2 * np.sinh(x / 2) ** 2


# ------------------------------------------------------------------ A
for n in range(2, 8):
    m = n - 1
    w = [2 * (1 - Fr(k, n)) * Fr((m - k) ** 2, m * m) for k in range(1, m)]
    print("n=%d  weights of (cos k theta)_-: %s   1 - sum = %s" % (n, [str(x) for x in w], 1 - sum(w)))
print("13/20 - 9/(10 sqrt 2) = %.6f, exact sign:" % (13 / 20 - 9 / (10 * 2 ** .5)), sp.sign(sp.Rational(13, 20) - sp.Rational(9, 10) / sp.sqrt(2)))

# ------------------------------------------------------------------ B
C, w_ = sp.symbols("C w", positive=True)


def gpoly(m, k):
    """coefficients {power of C: gamma_{k,l}}"""
    return {m - 2 * l - k: factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k)) for l in range((m - k) // 2 + 1)}


ok = True
for n in range(2, 8):
    m = n - 1
    e = sp.expand((C + w_ + 1 / w_) ** m * w_ ** m)
    for k in range(m + 1):
        ok &= sp.expand(sp.Poly(e, w_).coeff_monomial(w_ ** (m + k)) - sum(c * C ** p for p, c in gpoly(m, k).items())) == 0
    ok &= gpoly(m, m) == {0: 1}
print("B  g_k = coefficient of w^k in (C+w+1/w)^m and g_m = 1 for n = 2..7:", ok)
# 0 <= beta_k <= m-k: C g' and (m-k) g - C g' have nonnegative coefficients
print("B  C g_k' >= 0 and (m-k) g_k - C g_k' >= 0 coefficientwise:",
      all(p >= 0 and (n - 1 - k) - p >= 0 for n in range(2, 8) for k in range(n) for p in gpoly(n - 1, k)))

# ------------------------------------------------------------------ C
th = np.linspace(0, 2 * np.pi, 2_000_001)


def bracket(n, th):
    m = n - 1
    b = np.ones_like(th)
    for k in range(1, m):
        b -= 2 * (1 - k / n) * (m - k) ** 2 / m ** 2 * np.maximum(-np.cos(k * th), 0)
    return b


for n in range(2, 7):
    b = bracket(n, th)
    i = int(np.argmin(b))
    print("C  n=%d  min of the bracket on the grid %.12f at theta/pi = %.6f" % (n, b[i], th[i] / np.pi))
b5 = bracket(5, th)
c2 = np.cos(2 * th)
print("C  n=5: min where cos 2theta >= 0: %.9f (claimed >= 0.05);  min where cos 2theta < 0: %.9f (claimed > %.9f)"
      % (b5[c2 >= 0].min(), b5[c2 < 0].min(), 13 / 20 - 9 / (10 * 2 ** .5)))
print("C  n=5: max |cos theta| where cos 2theta < 0: %.9f < 1/sqrt 2 = %.9f" % (np.abs(np.cos(th[c2 < 0])).max(), 2 ** -.5))
# exact on pi/2 < theta < 3pi/4 : cos 3theta > 0, t = |cos theta| < 1/sqrt 2, bracket = 7/10 - 9t/10 + 6 t^2/10, decreasing for t < 3/4
t = sp.symbols("t")
print("C  exact infimum on pi/2 < theta < 3pi/4:", sp.nsimplify((sp.Rational(7, 10) - sp.Rational(9, 10) * t + sp.Rational(6, 10) * t ** 2).subs(t, 1 / sp.sqrt(2))),
      "=", float((sp.Rational(7, 10) - sp.Rational(9, 10) * t + sp.Rational(6, 10) * t ** 2).subs(t, 1 / sp.sqrt(2))))
stamp("C done")

# ------------------------------------------------------------------ D
x = np.linspace(1e-3, 6, 6000)[:, None]
tau = np.geomspace(1e-6, 30, 400)[None, :]
q = cm1(x * tau) / x ** 2 / cm1(6 * tau) * 36
print("D  smallest increment of (cosh(x tau)-1)/x^2 in x, relative: %.2e (rounding only)" % (np.diff(q, axis=0) / q[1:]).min())


# ------------------------------------------------------------------ E, F, G
def fejer(n, th):
    # 1 + 2 sum c_k cos k th as a square, so that it is >= 0 in floating point
    s = np.zeros_like(th, dtype=complex)
    for k in range(n):
        s += np.exp(1j * k * th)
    return np.abs(s) ** 2 / n


TH = np.concatenate([np.linspace(0, np.pi, 1441), 2 * np.pi * np.arange(1, 4) / 5, np.pi * np.array([1 / 3, 2 / 3, 1 / 2, 1])])
for n in range(2, 6):
    m = n - 1
    F = fejer(n, TH)
    ck = [1 - k / n for k in range(n)]
    c2g = np.concatenate([np.geomspace(1e-6, 1e6, 73), np.linspace(0.01, 4, 60)])
    taug = np.concatenate([np.geomspace(1e-6, 1, 40), np.linspace(1.05, 20, 60)])
    worst = [np.inf] * 4
    for C2 in c2g:
        C1 = C2 * np.exp(taug)
        L = np.zeros((m + 1, len(taug)))
        for k in range(m + 1):
            g = gpoly(m, k)
            # log(g(C1)/g(C2)) = log1p of a sum of nonnegative terms
            den = sum(c * C2 ** p for p, c in g.items())
            L[k] = np.log1p(sum(c * C2 ** p * np.expm1(p * taug) for p, c in g.items()) / den)
        up = (m - np.arange(m + 1))[:, None] * taug[None, :]
        assert (L >= 0).all() and (L <= up * (1 + 1e-12) + 1e-300).all()
        top = cm1(m * taug)[:, None]
        V = F[None, :] + top
        l1 = F[None, :] + top
        l2 = np.zeros_like(V)
        for k in range(1, m):
            cs = np.cos(k * TH)[None, :]
            V = V + 2 * ck[k] * cm1(L[k])[:, None] * cs
            l1 = l1 - 2 * ck[k] * cm1(L[k])[:, None] * np.maximum(-cs, 0)
        l2 = F[None, :] + top * bracket(n, TH)[None, :]
        sc = F[None, :] + top
        worst[0] = min(worst[0], ((V - l1) / sc).min())
        worst[1] = min(worst[1], ((l1 - l2) / sc).min())
        worst[2] = min(worst[2], (l2 / sc).min())
        worst[3] = min(worst[3], (V / sc).min())
    print("E  n=%d  %d x %d x %d grid: min (V-line1) %.1e, min (line1-line2) %.1e, min line2 %.4f, min V %.4f  (all divided by F_n + cosh m tau - 1)"
          % ((n, len(c2g), len(taug), len(TH)) + tuple(worst)))
stamp("E done")

rng = np.random.default_rng(20261227)
taug = np.concatenate([np.geomspace(1e-7, 1, 300), np.linspace(1.01, 40, 700)])
THf = np.linspace(0, np.pi, 7201)
for n in range(2, 7):
    m = n - 1
    F = fejer(n, THf)
    top = cm1(m * taug)[:, None]
    W = F[None, :] + top
    for k in range(1, m):
        W = W - 2 * (1 - k / n) * cm1((m - k) * taug)[:, None] * np.maximum(-np.cos(k * THf), 0)[None, :]
    R = W / (F[None, :] + top)
    i, j = np.unravel_index(np.argmin(R), R.shape)
    a, b = np.unravel_index(np.argmin(W), W.shape)
    print("%s  n=%d  worst |L_k| <= (m-k) tau: min W/(F_n+cosh m tau -1) = %.6f at tau=%.3g, theta/pi=%.4f;  min W = %.6g at tau=%.4g, theta/pi=%.4f"
          % ("G" if n == 6 else "F", n, R[i, j], taug[i], THf[j] / np.pi, W[a, b], taug[a], THf[b] / np.pi))
stamp("F, G done")
for n in range(2, 6):
    m = n - 1
    N = 2_000_000
    tau = np.exp(rng.uniform(np.log(1e-6), np.log(30), N))
    ta = np.where(rng.random(N) < .3, 2 * np.pi * rng.integers(1, n, N) / n + rng.normal(0, 1, N) * np.minimum(1, tau), rng.uniform(0, 2 * np.pi, N))
    F = fejer(n, ta)
    V = F + cm1(m * tau)
    for k in range(1, m):
        L = (m - k) * tau * np.where(rng.random(N) < .5, rng.choice([-1, 0, 1], N), rng.uniform(-1, 1, N))
        V += 2 * (1 - k / n) * cm1(L) * np.cos(k * ta)
    print("F  n=%d  %d random (tau, theta, L): min V/(F_n+cosh m tau-1) = %.4f, number of V <= 0: %d" % (n, N, (V / (F + cm1(m * tau))).min(), int((V <= 0).sum())))
stamp("done")
