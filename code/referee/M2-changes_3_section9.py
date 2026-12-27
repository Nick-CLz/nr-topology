"""M2-changes, script 3: Section 9 after the change of notation v -> Delta = m^2 - nu, and the case n <= 5.

Usage: OMP_NUM_THREADS=1 python3 M2-changes_3_section9.py
One core, fixed seeds, no file is read or written.
"""
import random
import time
from math import comb, factorial

import mpmath as mp
import numpy as np
import sympy as sp

t0 = time.time()
ok_all = True


def report(name, ok, extra=''):
    global ok_all
    ok_all &= bool(ok)
    print('%-7s %s %s' % ('ok' if ok else 'FAILED', name, extra))


def zero(e):
    return sp.simplify(sp.together(sp.expand(e))) == 0


# ------------------------------------------------------------------ 1. algebra of Lemmas lem:exponent and lem:bobe
m, De, z, C, nu = sp.symbols('m Delta z C nu', positive=True)
rho = 4 / C ** 2 - 1
g0, g1, b, eta, bd, eps = sp.symbols('g g1 b eta bdot epsilon', positive=True)
rdot = C * sp.diff(rho, C)
report('dot rho = -2 (rho + 1)', zero(rdot + 2 * (rho + 1)))
# Riccati equation (eq:riccati) from (eq:odeC)
bdot = (De - rho * b ** 2 - (2 * m - 1 - rho) * b) / rho
g2 = (bdot + b ** 2 - b) / C ** 2                 # g''/g, with g'/g = b/C
report('(eq:riccati) follows from (eq:odeC)', zero((C ** 2 - 4) * g2 + (1 - 2 * m) * b + De))

r = sp.symbols('rho', positive=True)              # from here on rho is a symbol with dot rho = -2(rho+1)
Rb = De - r * b ** 2 - (2 * m - 1 - r) * b         # rho * dot b
# (eq:eta): derivative of the Riccati equation with respect to Delta
Re = 1 - (2 * r * b + 2 * m - 1 - r) * eta         # rho * dot eta
report('(eq:eta)', zero(sp.diff(Rb, De) + sp.diff(Rb, b) * eta - Re))


def rdt(f, extra=None):
    """rho times the derivative C d/dC of a function of rho, b, eta (Delta fixed)"""
    s = sp.diff(f, r) * (-2 * (r + 1)) * r + sp.diff(f, b) * Rb + sp.diff(f, eta) * Re
    return s


vp = b * sp.sqrt(r / De)
report('(eq:varpi), both forms', zero(rdt(vp) - sp.sqrt(r / De) * (De - r * b ** 2 - 2 * m * b)) and
       zero(rdt(vp) - (sp.sqrt(r * De) * (1 - vp ** 2) - 2 * m * vp)))
c0 = (2 * m + 1) / 3
f1 = De / (r + c0) - b
e1 = rdt(f1).subs(b, De / (r + c0))
report('Step 4: rho dot f_1 at a zero of f_1',
       zero(e1 - De * (r * De + c0 * (4 * m - 4) / 3) / (r + c0) ** 2) and zero(2 * m + 1 - 3 * c0) and zero(2 * m - 1 - c0 - (4 * m - 4) / 3))
report('(eq:rb2): max of Delta b - c_0 b^2 is 3 Delta^2/(8m+4)', zero(De ** 2 / (4 * c0) - 3 * De ** 2 / (8 * m + 4)))
ep = b / (De * eta) - 1
report('(eq:eps)', zero(rdt(ep) - (1 + ep) * (r * b - De * ep / b)))
E = sp.symbols('E', positive=True)                # value of epsilon
rhs = (1 + E) * (r * b - De * E / b)
report('Step 5: derivative of 1 - eps at eps = 1', zero(-rhs.subs(E, 1) / r - 2 * (De - r * b ** 2) / (r * b)))
report('Step 6: derivative of eps_0 - eps at eps = eps_0', zero(-rhs / r - (1 + E) * (De * E - r * b ** 2) / (r * b)))
f2 = De - r * b ** 2 - m * b
bz = sp.solve(f2, De)[0]
report('Step 7: Riccati equation and rho dot f_2 at a zero of f_2',
       zero(Rb.subs(De, bz) + (m - 1 - r) * b) and zero(rdt(f2).subs(De, bz) - m * b * (2 * r * b + m - 1 - r)))
report('Step 7: 2(rho + c_0 - m) + m - 1 - rho = rho + (m-1)/3', zero(2 * (r + c0 - m) + m - 1 - r - (r + (m - 1) / 3)))
w = sp.symbols('w', positive=True)                # value of varpi = eps
bb = w * sp.sqrt(De / r)
lhs = sp.sqrt(r * De) * (1 - w ** 2) - 2 * m * w - rhs.subs(E, w).subs(b, bb)
report('Step 8: both lines', zero(lhs - (sp.sqrt(r * De) * (1 - w ** 2) - 2 * m * w - (1 + w) * (w * sp.sqrt(r * De) - sp.sqrt(r * De)))) and
       zero(lhs - 2 * sp.sqrt(r / De) * f2.subs(b, bb)))
# Step 9: rho dot eps = F(rho, b, eps, Delta); d/dDelta with d b/d Delta = eta = b/(Delta(1+eps))
eD = sp.symbols('eps_Delta')
F = (1 + E) * (r * b - De * E / b)
total = sp.diff(F, De) + sp.diff(F, b) * b / (De * (1 + E)) + sp.diff(F, E) * eD
N = De / b * (1 + 2 * E) - r * b
report('(eq:epsv)', zero(total + N * eD - (b ** 2 * r / De - E ** 2) / b))
report('(eq:f3)', zero(F / De - (-N * eD + (b ** 2 * r / De - E ** 2) / b) + N * (E / De - eD) - 2 * E ** 2 / b))
# expansions
zz = sp.symbols('z')
nus = m ** 2 - De


def series(even, order):
    s, p = 0, sp.Integer(1)
    for i in range(order + 1):
        s += zz ** i / sp.factorial(2 * i + (0 if even else 1)) * p
        p *= ((m - 2 * i) ** 2 - nus) if even else ((m - 1 - 2 * i) ** 2 - nus)
    return s


ge, go = series(True, 4), series(False, 4)
be = sp.series(2 * zz * sp.diff(ge, zz) / ge, zz, 0, 4).removeO()
bo = sp.series(1 + 2 * zz * sp.diff(go, zz) / go, zz, 0, 3).removeO()
report('(eq:bexp)', zero(be.coeff(zz, 1) - De) and zero(be.coeff(zz, 2) + De * (De + 2 * m - 2) / 3) and zero(bo.coeff(zz, 0) - 1)
       and zero(bo.coeff(zz, 1) - ((m - 1) ** 2 - nus) / 3))
etaz = sp.expand(sp.diff(be, De))
eser = sp.series(sp.cancel(sp.expand(be / zz)) / sp.cancel(sp.expand(De * etaz / zz)) - 1, zz, 0, 3).removeO()
f3s = sp.expand(eser / De - sp.diff(eser, De))
report('eps = Delta z/3 + O(z^2), f_3 = (2 Delta/45) z^2 + O(z^3)',
       zero(eser.coeff(zz, 0)) and zero(eser.coeff(zz, 1) - De / 3) and zero(f3s.coeff(zz, 1)) and zero(f3s.coeff(zz, 2) - 2 * De / 45))
f1s = sp.series(De * zz / (1 - (1 - c0) * zz) - be, zz, 0, 3).removeO()
report('f_1 = Delta^2 z^2/3 + O(z^3)', zero(f1s.coeff(zz, 1)) and zero(f1s.coeff(zz, 2) - De ** 2 / 3))
report('Lemma lem:bobe: d = 1 - (2 Delta + 2m - 1) z/3 + O(z^2)', zero((bo - be).coeff(zz, 1) + (2 * De + 2 * m - 1) / 3))
bo_, be_ = sp.symbols('b_o b_e')
d = bo_ - be_
diff = Rb.subs(b, bo_) - Rb.subs(b, be_)
report('Lemma lem:bobe: rho dot d', zero(diff + d * (r * (2 * be_ + d) + 2 * m - 1 - r)))

# ------------------------------------------------------------------ 2. the inequalities of the two lemmas, numerically
mp.mp.dps = 110                                   # b_o - b_e can be as small as (1 - C^2/4)^(m - 1/2)
rnd = random.Random(20261227)


def ge_all(mm, nn, Cc):
    """b_e, b_o and d b_e / d nu, sigma, d sigma/d nu by series and high-precision differences"""
    def be_num(v):
        zc = Cc ** 2 / 4
        s = t = mp.mpf(1)
        ds = mp.mpf(0)
        i = 0
        while True:
            t *= zc * ((mm - 2 * i) ** 2 - v) / ((2 * i + 1) * (2 * i + 2))
            i += 1
            s += t
            ds += 2 * i * t
            if (abs(t) * i < mp.mpf(10) ** -115 * abs(s) and i > mm) or i > 20000:
                break
        return ds / s

    def bo_num(v):
        zc = Cc ** 2 / 4
        s = t = mp.mpf(1)
        ds = mp.mpf(1)
        i = 0
        while True:
            t *= zc * ((mm - 1 - 2 * i) ** 2 - v) / ((2 * i + 2) * (2 * i + 3))
            i += 1
            s += t
            ds += (2 * i + 1) * t
            if (abs(t) * i < mp.mpf(10) ** -115 * abs(s) and i > mm) or i > 20000:
                break
        return ds / s
    h = mp.mpf(10) ** -25
    B = be_num(nn)
    bn = (be_num(nn + h) - be_num(nn - h)) / (2 * h)
    bnn = (be_num(nn + h) - 2 * B + be_num(nn - h)) / h ** 2
    De_ = mm ** 2 - nn
    sig = -De_ * bn / B
    dsig = bn / B - De_ * bnn / B + De_ * bn ** 2 / B ** 2
    return B, bo_num(nn), bn, sig, dsig, De_


worst = dict(i=mp.inf, i2=mp.inf, ii=mp.inf, iii=mp.inf, iv=mp.inf, bobe=mp.inf)
cnt = 0
for _ in range(160):
    mm = rnd.choice([2, 3, 4, 7, 12, 29, 40])
    Cc = mp.mpf(rnd.uniform(0.05, 1.9))
    nn = mp.mpf(rnd.choice([rnd.uniform(0, mm ** 2 * 0.999), rnd.uniform(-mm ** 2, 0)]))
    B, Bo, bn, sig, dsig, D_ = ge_all(mm, nn, Cc)
    rh = 4 / Cc ** 2 - 1
    vals = dict(i=min(B, D_ / (rh + (2 * mm + 1) / mp.mpf(3)) - B) / B, i2=(D_ - rh * B * B) / D_, ii=min(-bn, sig - mp.mpf(1) / 2, 1 - sig),
                iii=3 * D_ / (8 * mm + 4) - (1 / sig - 1), iv=min(dsig, sig * (1 - sig) / D_ - dsig), bobe=min(Bo - B, 1 - (Bo - B)))
    for k in worst:
        worst[k] = min(worst[k], vals[k])
    cnt += 1
report('Lemmas lem:exponent and lem:bobe at %d random points' % cnt, min(worst.values()) > 0,
       ', '.join('%s: %s' % (k, mp.nstr(v, 2)) for k, v in worst.items()))

# ------------------------------------------------------------------ 3. the polynomials g_k and Lemma lem:KC
good = True
for mm in range(2, 13):
    for k in range(mm + 1):
        g = [(factorial(mm) // (factorial(l) * factorial(l + k) * factorial(mm - 2 * l - k)), mm - 2 * l - k) for l in range((mm - k) // 2 + 1)]
        g2v, dg2 = sum(c * 2 ** e for c, e in g), sum(c * e * 2 ** (e - 1) for c, e in g if e)
        good &= g2v == comb(2 * mm, mm + k) and 2 * dg2 * (2 * mm - 1) == (mm * mm - k * k) * g2v
        X = sp.symbols('X')
        p = sum(c * X ** e for c, e in g)
        if mm <= 7:
            good &= sp.expand((X ** 2 - 4) * sp.diff(p, X, 2) + (1 - 2 * mm) * X * sp.diff(p, X) + (mm ** 2 - k ** 2) * p) == 0
report('g_k(2) = binom(2m, m+k), beta_k(2) = (m^2-k^2)/(2m-1) for m <= 12, (eq:odeC) for m <= 7', good)
report('convexity: line through (m^2, 0), ((m-1)^2, 1) has the value m^2/(2m-1) at 0', zero(m ** 2 / (m ** 2 - (m - 1) ** 2) - m ** 2 / (2 * m - 1)))


def coef(mm):
    return [[(float(factorial(mm) // (factorial(l) * factorial(l + k) * factorial(mm - 2 * l - k))), mm - 2 * l - k)
             for l in range((mm - k) // 2 + 1)] for k in range(mm + 1)]


# ------------------------------------------------------------------ 4. the case n <= 5
rng = np.random.default_rng(5)
exact_br = {3: (sp.Rational(2, 3),), 4: (sp.Rational(2, 9),), 5: (sp.Rational(1, 20), sp.Rational(13, 20) - 9 / (10 * sp.sqrt(2)))}
for n in (2, 3, 4, 5):
    mm = n - 1
    ck = [1 - sp.Rational(k, n) for k in range(n)]
    co = [2 * ck[k] * sp.Rational((mm - k) ** 2, mm ** 2) for k in range(1, mm)]
    if n > 2:
        print('        n = %d: coefficients of (cos k theta)_-: %s; 1 - sum = %s' % (n, co, 1 - sum(co)))
    if n == 5:
        ok_all &= co == [sp.Rational(9, 10), sp.Rational(3, 10), sp.Rational(1, 20)]
        good = True
        th = np.linspace(0, np.pi, 400001)
        neg = lambda k: np.maximum(-np.cos(k * th), 0)
        br = 1 - .9 * neg(1) - .3 * neg(2) - .05 * neg(3)
        pos = np.cos(2 * th) >= 0
        good = br[pos].min() >= 0.05 - 1e-12 and br[~pos].min() > 0.65 - 0.9 / np.sqrt(2) > 0
        report('n = 5: bracket at least 1/20 if cos 2 theta >= 0, more than 13/20 - 9/(10 sqrt 2) otherwise', good,
               'minima %.6f and %.6f, 13/20 - 9/(10 sqrt 2) = %.6f' % (br[pos].min(), br[~pos].min(), 0.65 - 0.9 / np.sqrt(2)))
        report('n = 5: 1 - 9/10 - 1/20 >= 1/20 also if cos 3 theta < 0', 1 - sp.Rational(9, 10) - sp.Rational(1, 20) == sp.Rational(1, 20))
    if n == 4:
        ok_all &= 1 - sum(co) == sp.Rational(2, 9)
    if n == 3:
        ok_all &= 1 - sum(co) == sp.Rational(2, 3)
    # random L_k with |L_k| <= (m-k) tau: both inequalities of (eq:smallV) and positivity
    M_ = 300000
    tau = np.exp(rng.uniform(-6, 1.2, M_))
    th = rng.uniform(0, np.pi, M_)
    L = np.stack([np.where(rng.random(M_) < .5, rng.uniform(-1, 1, M_), rng.choice([-1., 0., 1.], M_)) * (mm - k) * tau for k in range(1, mm + 1)]) if mm else None
    c = np.array([1 - k / n for k in range(1, mm + 1)])[:, None]
    kk = np.arange(1, mm + 1)[:, None]
    ch1 = lambda x: 2 * np.sinh(x / 2) ** 2
    Fn = 1 + 2 * (c * np.cos(kk * th)).sum(0)
    V = Fn + ch1(mm * tau) + 2 * (c * ch1(L) * np.cos(kk * th)).sum(0)
    ng = np.maximum(-np.cos(kk * th), 0)
    A = Fn + ch1(mm * tau) - 2 * (c * ch1(L) * ng)[:-1].sum(0)
    B = Fn + ch1(mm * tau) * (1 - 2 * (c * ((mm - kk) / mm) ** 2 * ng)[:-1].sum(0))
    tol = 1e-12 * np.cosh(mm * tau)
    report('n = %d: (eq:smallV) and V > 0 for %d random L_k, |L_k| <= (m-k) tau' % (n, M_), (V >= A - tol).all() and (A >= B - tol).all() and
           ((V - Fn) / ch1(mm * tau) > 0).all() and Fn.min() > -1e-12, 'smallest (V - F_n)/(cosh m tau - 1) = %.4f' % ((V - Fn) / ch1(mm * tau)).min())

# ------------------------------------------------------------------ 5. the matrix T(C), floating point
lmin = (np.inf, None, None)
for n in range(3, 30):
    mm = n - 1
    co = coef(mm)
    I = np.abs(np.arange(mm)[:, None] - np.arange(mm)[None, :])
    for Cc in np.linspace(0.005, 2, 400 if n > 20 else 120):
        beta = [sum(c * e * Cc ** e for c, e in g) / sum(c * Cc ** e for c, e in g) for g in co]
        row = np.array([1 / mm] + [beta[k] / (mm * mm - k * k) for k in range(1, mm)])
        lmin = min(lmin, (np.linalg.eigvalsh(row[I])[0], n, float(Cc)))
report('T(C) > 0 on a grid in (0,2] for 3 <= n <= 29', lmin[0] > 0, 'smallest eigenvalue %.3e at n = %d, C = %.3f' % lmin)
mm = 29
beta = [sum(c * e * .745 ** e for c, e in g) / sum(c * .745 ** e for c, e in g) for g in coef(mm)]
row = np.array([1 / mm] + [beta[k] / (mm * mm - k * k) for k in range(1, mm)])
I = np.abs(np.arange(mm)[:, None] - np.arange(mm)[None, :])
ev = np.linalg.eigvalsh(row[I])[0]
report('n = 30: T(0.745) has a negative eigenvalue', ev < 0, '%.4e' % ev)
print('\nall tests passed' if ok_all else '\nSOME TEST FAILED', '(%.1f s)' % (time.time() - t0))
