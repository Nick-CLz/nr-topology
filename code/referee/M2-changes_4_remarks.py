"""M2-changes, script 4: statements of Section 1, Section 7 (Remarks), Section 9.6 and Section 10 that are new or changed.

Usage: OMP_NUM_THREADS=1 python3 M2-changes_4_remarks.py
One core, fixed seeds, no file is read or written.
"""
import time
from fractions import Fraction
from math import comb, factorial

import mpmath as mp
import numpy as np
import sympy as sp

t0 = time.time()
ok_all = True
rng = np.random.default_rng(424242)


def report(name, ok, extra=''):
    global ok_all
    ok_all &= bool(ok)
    print('%-7s %s %s' % ('ok' if ok else 'FAILED', name, extra))


def gam(m, k, l):
    return factorial(m) / (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))


def fk(m, k, r, H):
    return sum(gam(m, k, l) * r ** (2 * l + k) * (H + 1 + r * r) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))


def Ek(x, H, m, k):
    r, z = np.abs(x), np.exp(1j * np.angle(x))
    return sum(fk(m, k, a, H) * w ** k for a, w in zip(r, z) if a > 0)


# ---------------------------------------------------------------- 1. E_k against the definition of the sum, and the class of thm:limits
err = 0
for _ in range(200):
    n = int(rng.integers(2, 8))
    m = n - 1
    H = float(rng.choice([rng.uniform(-3, -1), -1.0, rng.uniform(-1, 0), rng.uniform(0, 3)]))
    x = rng.standard_normal(n) + 1j * rng.standard_normal(n)
    if rng.random() < .3:
        x[0] = 0
    N = 64
    th = 2 * np.pi * np.arange(N) / N
    S = ((H + np.abs(np.exp(1j * th)[:, None] - x[None, :]) ** 2) ** m).sum(1)
    F = np.fft.fft(S) / N                           # F[k] is the coefficient of e^{ik th}
    for k in range(1, m + 1):
        e = Ek(x, H, m, k)
        err = max(err, abs(F[-k] - (-1) ** k * e) / (1 + abs(e) + np.abs(S).max()))
report('(-1)^k E_k(x;H) is the coefficient of e^{-ik th}, every real H', err < 1e-12, 'error %.1e' % err)
# E_k = sum x_j^k g_k(|x_j|^2), g_k(tau) = sum gamma tau^l (H+1+tau)^(m-2l-k): degree and value at 0
good = True
tau, h = sp.symbols('tau h')
for m in range(1, 8):
    for k in range(1, m + 1):
        g = sp.expand(sum(sp.Integer(factorial(m)) / (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k)) * tau ** l * (h + tau) ** (m - 2 * l - k)
                          for l in range((m - k) // 2 + 1)))
        P = sp.Poly(g, tau, h)
        good &= sp.degree(g, tau) == m - k and all(c > 0 for c in P.coeffs())
        g0 = sp.expand(g.subs(tau, 0))
        good &= sp.expand(g0 - comb(m, k) * h ** (m - k)) == 0
report('g_k has degree n-1-k, nonnegative coefficients, g_k(0) = binom(m,k) (1+H)^(m-k)', good)

# ---------------------------------------------------------------- 2. the identity of the third remark of Section 10
err = 0
lhsmin = np.inf
for _ in range(400):
    n = int(rng.integers(2, 8))
    m = n - 1
    H = float(rng.choice([0.0, rng.uniform(0, 4)]))
    x = rng.standard_normal(n) + 1j * rng.standard_normal(n)
    for i in range(n - 1):
        if rng.random() < .2:
            x[i] = 0
    J = [j for j in range(n) if x[j] != 0]
    r, th = np.abs(x), np.angle(x)
    lhs = (n - len(J)) * sum(r[i] ** (2 * m) for i in J)
    for a in range(len(J)):
        for b in range(a):
            i, j = J[a], J[b]
            V = np.cosh(m * np.log(r[i] / r[j]))
            for k in range(1, m + 1):
                V += 2 * (1 - k / n) * np.cosh(np.log(fk(m, k, r[i], H) / r[i] ** m * r[j] ** m / fk(m, k, r[j], H))) * np.cos(k * (th[i] - th[j]))
            lhs += 2 * (r[i] * r[j]) ** m * V
    rhs = 0
    for k in range(1, m + 1):
        rhs += (1 - k / n) * Ek(x, H, m, k) * sum(r[i] ** (2 * m) * np.exp(-1j * k * th[i]) / fk(m, k, r[i], H) for i in J)
    rhs = 2 * np.real(rhs)
    err = max(err, abs(lhs - rhs) / (abs(lhs) + 1e-300))
    lhsmin = min(lhsmin, lhs)
report('identity of the third remark, H >= 0, coordinates 0 allowed', err < 1e-9 and lhsmin > 0, 'relative error %.1e, smallest left-hand side %.2e' % (err, lhsmin))
# near a regular n-gon: left-hand side of second order, E_k and the inner sums of first order
n, m, H = 5, 4, 0.3
base = 0.8 * np.exp(2j * np.pi * np.arange(n) / n)
dv = rng.standard_normal(n) + 1j * rng.standard_normal(n)
rows = []
for e in (1e-2, 1e-3):
    x = base + e * dv
    r, th = np.abs(x), np.angle(x)
    inner = max(abs(sum(r[i] ** (2 * m) * np.exp(-1j * k * th[i]) / fk(m, k, r[i], H) for i in range(n))) for k in range(1, m + 1))
    EE = max(abs(Ek(x, H, m, k)) for k in range(1, m + 1))
    L = 0
    for k in range(1, m + 1):
        L += (1 - k / n) * Ek(x, H, m, k) * sum(r[i] ** (2 * m) * np.exp(-1j * k * th[i]) / fk(m, k, r[i], H) for i in range(n))
    rows.append((2 * L.real, EE, inner))
o = [np.log10(a / b) for a, b in zip(*rows)]
report('orders near a regular 5-gon (left-hand side, E_k, inner sums)', abs(o[0] - 2) < .1 and abs(o[1] - 1) < .1 and abs(o[2] - 1) < .1, '%.3f %.3f %.3f' % tuple(o))

# ---------------------------------------------------------------- 3. second remark: integers 1 <= p < n-1
good = True
for n in range(3, 9):
    for p in range(1, n - 1):
        for H in (0.0, 0.7):
            y = np.concatenate([0.9 * np.exp(2j * np.pi * np.arange(p + 1) / (p + 1)), np.zeros(n - p - 1)])
            good &= max(abs(Ek(y, H, p, k)) for k in range(1, p + 1)) < 1e-12
            x0 = 0.9 * np.exp(2j * np.pi * np.arange(n) / n)
            cols = []
            for j in range(n):
                for d in (1, 1j):
                    e = np.zeros(n, complex)
                    e[j] = 1e-6 * d
                    col = [(Ek(x0 + e, H, p, k) - Ek(x0 - e, H, p, k)) / 2e-6 for k in range(1, p + 1)]
                    cols.append(np.concatenate([np.real(col), np.imag(col)]))
            sv = np.linalg.svd(np.array(cols).T, compute_uv=False)
            good &= len(sv) == 2 * p and sv[-1] > 1e-3
report('1 <= p < n-1: (p+1)-gon with zeros is a solution, the 2p equations have rank 2p at the regular n-gon (3 <= n <= 8)', good)

# ---------------------------------------------------------------- 4. Remark on Hartman and the remark on spectral theory
mp.mp.dps = 30
p, nu, t = sp.symbols('p nu t')
f = sp.Function('f')
y = sp.symbols('y', positive=True)
expr = sp.diff(f(sp.coth(y)), y, 2) - (nu + p * (p + 1) / sp.sinh(y) ** 2) * f(sp.coth(y))
# (1-t^2) f'' - 2 t f' + (p(p+1) - nu/(1-t^2)) f = 0 multiplied by -(t^2-1) ... compare on a test function f = t^3 + 2 t + 1/t
tf = lambda s: s ** 3 + 2 * s + 1 / s
lhs = sp.diff(tf(sp.coth(y)), y, 2) - (nu + p * (p + 1) / sp.sinh(y) ** 2) * tf(sp.coth(y))
leg = (1 - t ** 2) * sp.diff(tf(t), t, 2) - 2 * t * sp.diff(tf(t), t) + (p * (p + 1) - nu / (1 - t ** 2)) * tf(t)
val = [(lhs + leg.subs(t, sp.coth(y)) * (sp.coth(y) ** 2 - 1)).subs({y: a, p: b, nu: c}).evalf(25) for a, b, c in ((sp.Rational(7, 10), 3, 5), (sp.Rational(3, 2), sp.Rational(5, 2), 2))]
report('psi\'\' = (nu + p(p+1)/sinh^2) psi is Legendre\'s equation in t = coth y', max(abs(v) for v in val) < 1e-20)


def psi(yy, kap, pp):
    w = mp.exp(-2 * yy)
    return 2 ** pp * mp.exp(-kap * yy) * (1 - w) ** (-pp) * mp.hyp2f1(-pp, kap - pp, kap + 1, w)


def chi(yy, kap, pp):
    h = mp.mpf(10) ** -10
    return -(psi(yy + h, kap, pp) - psi(yy - h, kap, pp)) / (2 * h) / psi(yy, kap, pp)


mx = mp.mpf(0)
for pp, yy, s in ((3, mp.mpf('0.6'), mp.mpf('2.5')), (mp.mpf('2.5'), mp.mpf('1.1'), mp.mpf('0.4')), (5, mp.mpf('0.9'), mp.mpf(7))):
    q = psi(yy, 1j * mp.sqrt(s), pp)
    dens = 4 ** pp * mp.sqrt(s) / (mp.pi * abs(q) ** 2)              # (s+p^2) rho_y(s)
    eps = mp.mpf(10) ** -12
    lam = s + 1j * eps                                             # Weyl function -chi(y;-lambda), upper side of the spectrum
    kap = mp.sqrt(-lam)
    if mp.re(kap) < 0:
        kap = -kap
    mfun = -chi(yy, kap, pp)
    mx = max(mx, abs(mp.im(mfun) / mp.pi - dens) / dens)
report('(1/pi) Im of the Weyl function -chi(y;-lambda) at lambda = s + i0 is (s+p^2) rho_y(s)', mx < 1e-8, 'relative error %s' % mp.nstr(mx, 3))
q = [chi(mp.mpf('0.8'), mp.mpf('0.7') * P, P) / (P * mp.sqrt(mp.mpf('0.49') + 1 / mp.sinh(mp.mpf('0.8')) ** 2)) for P in (10, 40, 160)]
report('quotient of chi and p sqrt(kappa_0^2 + sinh^-2 y) tends to 1', abs(q[2] - 1) < abs(q[1] - 1) < abs(q[0] - 1) < 0.05, ', '.join(mp.nstr(v, 5) for v in q))

# ---------------------------------------------------------------- 5. Section 9.6: (eq:EPsi), the correspondence of the parameters, the case s = 1
err = 0
for _ in range(300):
    n = int(rng.integers(3, 8))
    m = n - 1
    H = float(rng.choice([-1.0, rng.uniform(-1, 3)]))
    x = (rng.standard_normal(n) + 1j * rng.standard_normal(n)) * rng.uniform(.2, 2)
    nx = np.linalg.norm(x)
    a, D = x / nx, 1 + H + nx ** 2
    be, c = (1 + H) / D, nx ** 2 / D ** 2
    s = c / (1 + c)
    err = max(err, abs(D - (1 - be) / c) / D, abs(nx ** 2 - (1 - be) ** 2 / c) / nx ** 2, abs(1 + H - be * (1 - be) / c) / D)
    for k in range(1, m + 1):
        lk = (m - k) // 2
        Ps = sum(a ** k * sum(gam(m, k, l) * s ** l * (1 - s) ** (lk - l) * np.abs(a) ** (2 * l) * (be + (1 - be) * np.abs(a) ** 2) ** (m - 2 * l - k)
                              for l in range(lk + 1)))
        E = Ek(x, H, m, k)
        err = max(err, abs(E - nx ** k * D ** (m - k) * (1 + c) ** lk * Ps) / (nx ** k * D ** (m - k) * (1 + c) ** lk))
report('(eq:EPsi) and the inverse of the chart', err < 1e-12, 'error %.1e' % err)
# beta = 1, 0 < s < 1: f_k(r)/r^m = c^((m-k)/2) g_k(1/(sqrt(c) r))
err = 0
for _ in range(200):
    m = int(rng.integers(2, 9))
    k = int(rng.integers(1, m + 1))
    c, r = np.exp(rng.uniform(-2, 2, 2))
    f = r ** k * sum(gam(m, k, l) * c ** l * r ** (2 * l) for l in range((m - k) // 2 + 1))
    C = 1 / (np.sqrt(c) * r)
    g = sum(gam(m, k, l) * C ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
    err = max(err, abs(f / r ** m / (c ** ((m - k) / 2) * g) - 1))
report('beta = 1: f_k(r)/w(r) = c^((m-k)/2) g_k(C(r))', err < 1e-12, 'error %.1e' % err)

# ---------------------------------------------------------------- 6. H < -1: the points of Proposition prop:negative(i) and norm of thm:topneg(ii)
good = True
for n in range(3, 10):
    m = n - 1
    H = -1.0 - float(rng.uniform(.1, 2))
    R = np.sqrt(-1 - H)
    if n % 2 == 0:
        z = np.exp(2j * np.pi * rng.random(n // 2))
        x = R * np.concatenate([z, -z])
    else:
        x = R * np.exp(2j * np.pi * np.arange(n) / n)
        x[0] = -x[0]
    good &= max(abs(Ek(x, H, m, k)) for k in range(1, m + 1)) < 1e-9 and abs(np.linalg.norm(x) ** 2 - n * (-1 - H)) < 1e-9
report('irregular solutions for H < -1 with rho^2 = n(-1-H), 3 <= n <= 9', good)

# ---------------------------------------------------------------- 7. Remark rem:threshold: closed form at J = 2, sigma_1 = sigma_2 = x = 1/2, exact
good = True
for m in range(2, 60):
    a, x, t, sg = Fraction(m, m + 1), Fraction(1, 2), Fraction(3, 4), [Fraction(1, 2)] * 2
    th = Fraction(8 * m + 4, 3 * m * m)
    D = (1 - a * x) / t
    U = 2 * a * x - 1 + 2 * x * x * D * sum(sg)
    mu = sum(v * (1 + t - v) / (1 - x * x * v) for v in sg)
    q = sum(v * (2 - v) for v in sg)
    lhs = a * sum(sg) + x * min(sum(sg) * U, mu * U) - 2 * x * D * q
    good &= lhs == Fraction(m - 13, 6 * (m + 1)) and (th / (th + t) <= Fraction(1, 2)) == (m >= 4)
report('left-hand side of the elementary inequality is (m-13)/(6(m+1)); sigma = 1/2 is admissible exactly for m >= 4', good)


# ---------------------------------------------------------------- 8. Remark rem:topform, converse: the index at a regular n-gon
def detsign(n, H, R, perm):
    """sign of the real determinant of dE(x*) on the complement of C x*; second value: the product over the pairs k, n-k"""
    m, u = n - 1, R * R
    x = R * np.exp(2j * np.pi * perm / n)
    A, B = np.zeros((m, n), complex), np.zeros((m, n), complex)
    ab = {}
    for k in range(1, m + 1):
        g = dg = 0.0
        for l in range((m - k) // 2 + 1):
            c, e, s = gam(m, k, l), m - 2 * l - k, H + 1 + u
            g += c * u ** l * s ** e
            dg += c * ((l * u ** (l - 1) if l else 0) * s ** e + (u ** l * e * s ** (e - 1) if e else 0))
        A[k - 1] = k * x ** (k - 1) * g + x ** k * dg * np.conj(x)
        B[k - 1] = x ** (k + 1) * dg
        sc = np.abs(A[k - 1]).max() + np.abs(B[k - 1]).max()
        A[k - 1] /= sc
        B[k - 1] /= sc
        ab[k] = (k * g + u * dg, u * dg)
    Q = np.linalg.svd(np.conj(x)[None, :])[2][1:].conj().T
    assert np.abs(np.conj(x) @ Q).max() < 1e-9 * R
    A1, B1 = A @ Q, B @ np.conj(Q)
    d = np.linalg.slogdet(np.block([[A1.real + B1.real, B1.imag - A1.imag], [A1.imag + B1.imag, A1.real - B1.real]]))[0]
    prod = 1.0
    if n % 2 == 0:
        a, b = ab[n // 2]
        prod = np.sign(a * a - b * b)
    return d, prod


cnt = [0, 0, 0]
for _ in range(600):
    n = int(rng.integers(2, 9))
    H = float(rng.choice([-1.0, rng.uniform(-1, 3)]))
    d, prod = detsign(n, H, float(np.exp(rng.uniform(-1, 1))), rng.permutation(n))
    cnt[0] += d > 0 and prod > 0
report('H >= -1: the determinant at a labelled regular n-gon is positive (index +1), 2 <= n <= 8', cnt[0] == 600, '%d of 600' % cnt[0])
for _ in range(600):
    n = int(rng.integers(2, 9))
    d, prod = detsign(n, float(rng.uniform(-4, -1)), float(np.exp(rng.uniform(-1, 1))), rng.permutation(n))
    cnt[1] += d == prod
    cnt[2] += d < 0
d, _ = detsign(4, -2.0, 0.75 ** .5, np.arange(4))
report('control H < -1: sign = sign(a^2-b^2) for k = n/2, +1 for odd n; n = 4, H = -2, R^2 = 3/4 has index -1', cnt[1] == 600 and d == -1, '%d of 600, %d negative' % (cnt[1], cnt[2]))

print('\nall tests passed' if ok_all else '\nSOME TEST FAILED', '(%.1f s)' % (time.time() - t0))
