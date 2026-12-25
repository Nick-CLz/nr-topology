#!/usr/bin/env python3
"""R1-prelim-pair_fourier.py -- referee checks for Section 2 (sec:prelim) of paper/main.tex.

What is tested (EXACT = sympy polynomial identity / rational arithmetic; MP = mpmath, 50-60 digits):
  (A) eq:fk    : coefficient of w^k in (A + r(w+1/w))^m equals the stated multinomial sum   [EXACT, m <= 9]
                 and the integral (1/2pi) int (H+1+r^2+2r cos psi)^m cos(k psi) dpsi agrees  [MP]
  (B) lem:fourier : for |z| = 1 the coefficient of z^{-k} in (H + |z-x|^2)^m is
                 (-1)^k x^k G_k(|x|^2) = (-1)^k f_k(r) e^{ik theta}                           [EXACT, m <= 8]
                 and, for random configurations (zeros and repeated points included), the
                 Fourier coefficients of f_x on the circle are (-1)^k E_k(x)                 [MP]
  (C) eq:hk    : coefficient of w^k in (q + 1/q + w + 1/w)^m = sum_b C(m,b)C(m,b+k) q^(2b+k-m);
                 evenness, h_k(0) = C(2m, m-k), h_m = 1, monotonicity                         [EXACT, m <= 10]
  (D) lem:reduction : f_k(r) = r^m h_k(Y_H(r))                                               [EXACT m <= 10, MP]
  (E) Y_0 = |log r|, minimum of Y_H, derivative formula, Lipschitz bound eq:Ylip and its
      strictness for H > 0                                                                     [MP]
No absolute paths; nothing is read or written.  Runtime: well under a minute.
"""
import os
import sys
import random

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))   # code/ (for nrcore, used only for a cross-check)

FAILS = []


def report(name, ok, extra=''):
    print(('PASS  ' if ok else 'FAIL  ') + name + (('   ' + extra) if extra else ''))
    if not ok:
        FAILS.append(name)


def gam(m, k, b):
    """multinomial coefficient m!/(b!(b+k)!(m-2b-k)!) of eq:fk"""
    return sp.factorial(m) / (sp.factorial(b) * sp.factorial(b + k) * sp.factorial(m - 2 * b - k))


# ----------------------------------------------------------------------------------------------
# (A) eq:fk, exact
# ----------------------------------------------------------------------------------------------
A, r, w = sp.symbols('A r w')
ok = True
for m in range(1, 10):
    # w^m (A + r(w + 1/w))^m = (A w + r w^2 + r)^m
    P = sp.Poly(sp.expand((A * w + r * w ** 2 + r) ** m), w)
    for k in range(0, m + 1):
        rhs = sum(gam(m, k, b) * r ** (2 * b + k) * A ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))
        ok &= sp.expand(P.coeff_monomial(w ** (m + k)) - rhs) == 0
        ok &= sp.expand(P.coeff_monomial(w ** (m - k)) - rhs) == 0     # symmetric in w <-> 1/w
    # f_m = r^m
    ok &= sp.expand(P.coeff_monomial(w ** (2 * m)) - r ** m) == 0
report('(A1) eq:fk closed form = coefficient of w^k, w^-k in (A + r(w+1/w))^m, m=1..9, all k [EXACT]', ok)

mp.mp.dps = 40
rng = random.Random(20261225)


def fk_closed(m, k, H, rr):
    return mp.fsum(mp.mpf(int(gam(m, k, b))) * rr ** (2 * b + k) * (H + 1 + rr ** 2) ** (m - 2 * b - k)
                   for b in range((m - k) // 2 + 1))


def fk_integral(m, k, H, rr):
    # trapezoid rule with N > m + k nodes is exact for a trigonometric polynomial of degree m + k
    N = 2 * m + 5
    return mp.fsum((H + 1 + rr ** 2 + 2 * rr * mp.cos(2 * mp.pi * p / N)) ** m * mp.cos(2 * mp.pi * p * k / N)
                   for p in range(N)) / N


# NOTE on precision: the integrand has size M = (H+1+r^2+2r)^m while f_k(r) can be as small as r^m, so the
# comparison is done at 200 digits; "rel" is the relative error of the two values, "abs/M" the error in units of M.
mp.mp.dps = 200
worst_rel = mp.mpf(0)
worst_abs = mp.mpf(0)
for m in (1, 2, 3, 6, 11, 20):
    for _ in range(6):
        H = mp.mpf(rng.choice([0, 0, rng.uniform(0, 3), rng.uniform(0, 300)]))
        rr = mp.mpf(rng.choice([0, 1, rng.uniform(0, 3), mp.exp(rng.uniform(-6, 6))]))
        M = (H + 1 + rr ** 2 + 2 * rr) ** m
        for k in range(0, m + 1):
            a, b_ = fk_closed(m, k, H, rr), fk_integral(m, k, H, rr)
            worst_abs = max(worst_abs, abs(a - b_) / M)
            if a != 0:
                worst_rel = max(worst_rel, abs(a - b_) / a)
            if rr > 0 and not a > 0:
                FAILS.append('f_k > 0')
            if rr == 0 and k >= 1 and a != 0:
                FAILS.append('f_k(0) = 0')
            if k == m and abs(a - rr ** m) > mp.mpf(10) ** -150 * (1 + rr ** m):
                FAILS.append('f_m = r^m')
report('(A2) eq:fk integral (trapezoid rule, exact for trig. polynomials) = closed form; f_k>0, f_k(0)=0, f_m=r^m [MP 200 digits]',
       worst_abs < mp.mpf(10) ** -150 and worst_rel < mp.mpf(10) ** -60,
       'max err/M = ' + mp.nstr(worst_abs, 3) + ', max rel err = ' + mp.nstr(worst_rel, 3))
mp.mp.dps = 40
# one genuine adaptive quadrature, to make sure the trapezoid shortcut is not hiding anything
m, k, H, rr = 7, 3, mp.mpf('0.37'), mp.mpf('1.9')
q_int = mp.quad(lambda ps: (H + 1 + rr ** 2 + 2 * rr * mp.cos(ps)) ** m * mp.cos(k * ps), mp.linspace(0, 2 * mp.pi, 9)) / (2 * mp.pi)
report('(A3) eq:fk by adaptive quadrature at m=7,k=3,H=0.37,r=1.9 [MP]',
       abs(q_int - fk_closed(m, k, H, rr)) < mp.mpf(10) ** -25 * q_int)

# ----------------------------------------------------------------------------------------------
# (B) lem:fourier, exact single-point identity (sum over j is then linear)
# ----------------------------------------------------------------------------------------------
x, xb, Hs, z = sp.symbols('x xb H z')
ok = True
for m in range(1, 9):
    # on |z| = 1: |z - x|^2 = (z - x)(1/z - xb) = 1 + x xb - xb z - x/z ;  multiply by z^m
    P = sp.Poly(sp.expand(((Hs + 1 + x * xb) * z - xb * z ** 2 - x) ** m), z)
    for k in range(1, m + 1):
        Gk = sum(gam(m, k, b) * (x * xb) ** b * (Hs + 1 + x * xb) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))
        ok &= sp.expand(P.coeff_monomial(z ** (m - k)) - (-1) ** k * x ** k * Gk) == 0     # coefficient of z^{-k}
        ok &= sp.expand(P.coeff_monomial(z ** (m + k)) - (-1) ** k * xb ** k * Gk) == 0    # coefficient of z^{+k}
report('(B1) coefficient of z^-k in (H+|z-x|^2)^m is (-1)^k x^k G_k(|x|^2) (and conj. for z^k), m=1..8 [EXACT]', ok)

mp.mp.dps = 120
worst = mp.mpf(0)
for n in (2, 3, 4, 5, 8, 13):
    m = n - 1
    for trial in range(4):
        H = mp.mpf(rng.choice([0, rng.uniform(0, 2), rng.uniform(0, 40)]))
        pts = []
        for j in range(n):
            pts.append(mp.mpc(0) if rng.random() < 0.2 else mp.exp(rng.uniform(-1, 1)) * mp.expjpi(rng.uniform(0, 2)))
        if trial == 1 and n >= 3:
            pts[1] = pts[0]                    # a repeated point
        if trial == 2:
            pts[0] = mp.mpc(0)                 # a point at the origin
        N = 4 * m + 4
        vals = [mp.fsum((H + abs(mp.expjpi(mp.mpf(2 * p) / N) - xj) ** 2) ** m for xj in pts) for p in range(N)]
        scale = max(vals)
        for k in range(1, m + 1):
            # coefficient of e^{-ik phi}:  (1/N) sum_p f(phi_p) e^{+ik phi_p}   (exact: f_x has degree m < N)
            ck = mp.fsum(vals[p] * mp.expjpi(mp.mpf(2 * p * k) / N) for p in range(N)) / N
            # E_k from the *integral* definition of f_k (independent of the closed form)
            Ek = mp.fsum(fk_integral(m, k, H, abs(xj)) * (xj / abs(xj)) ** k for xj in pts if xj != 0)
            worst = max(worst, abs(ck - (-1) ** k * Ek) / scale)
            # and the coefficient of e^{+ik phi} is the complex conjugate
            ckp = mp.fsum(vals[p] * mp.expjpi(-mp.mpf(2 * p * k) / N) for p in range(N)) / N
            worst = max(worst, abs(ckp - (-1) ** k * mp.conj(Ek)) / scale)
report('(B2) Fourier coefficient of e^{-ik phi} of f_x equals (-1)^k E_k(x), random configurations with zeros/repeats [MP 120 digits]',
       worst < mp.mpf(10) ** -100, 'max err / max f = ' + mp.nstr(worst, 3))
mp.mp.dps = 40

# solutions: regular polygons and the zero configuration; a perturbed polygon is not a solution
ok = True
for n in (2, 3, 4, 7, 12):
    m = n - 1
    H = mp.mpf('0.8')
    R = mp.mpf('1.7')
    poly = [R * mp.expjpi(mp.mpf(2 * j) / n + mp.mpf('0.123')) for j in range(n)]
    for k in range(1, m + 1):
        Ek = mp.fsum(fk_closed(m, k, H, abs(xj)) * (xj / abs(xj)) ** k for xj in poly)
        ok &= abs(Ek) < mp.mpf(10) ** -25 * fk_closed(m, k, H, R)
report('(B3) regular n-gons satisfy E_k = 0, k=1..m  (n = 2,3,4,7,12) [MP]', ok)

# ----------------------------------------------------------------------------------------------
# (C) eq:hk, exact
# ----------------------------------------------------------------------------------------------
q = sp.symbols('q', positive=True)
ok = True
for m in range(1, 11):
    # (q w)^m (q + 1/q + w + 1/w)^m = (w + q)^m (q w + 1)^m
    P = sp.Poly(sp.expand((w + q) ** m * (q * w + 1) ** m), w)
    for k in range(0, m + 1):
        hk_qm = sum(sp.binomial(m, b) * sp.binomial(m, b + k) * q ** (2 * b + k) for b in range(m - k + 1))   # q^m h_k
        ok &= sp.expand(P.coeff_monomial(w ** (m + k)) - hk_qm) == 0
        ok &= sp.expand(P.coeff_monomial(w ** (m - k)) - hk_qm) == 0
        # evenness: q^m h_k(q) is a palindromic polynomial of degree 2m (support k..2m-k)
        pal = sp.Poly(hk_qm, q)
        coeffs = [pal.coeff_monomial(q ** e) for e in range(2 * m + 1)]
        ok &= coeffs == coeffs[::-1]
        ok &= all(c >= 0 for c in coeffs)
        ok &= hk_qm.subs(q, 1) == sp.binomial(2 * m, m - k)
        if k == m:
            ok &= sp.expand(hk_qm - q ** m) == 0
        # leading behaviour: coefficient of q^(2m-k) (i.e. e^{(m-k) y}) is C(m,k)
        ok &= pal.coeff_monomial(q ** (2 * m - k)) == sp.binomial(m, k)
report('(C1) eq:hk = coefficient of w^k; even in y; h_k(0)=C(2m,m-k); h_m=1; top coefficient C(m,k), m=1..10 [EXACT]', ok)

# ----------------------------------------------------------------------------------------------
# (D) reduction f_k(r) = r^m h_k(Y_H(r)), exact:  with c = 2 cosh Y = q + 1/q,
#     sum_b gam(m,k,b) c^(m-2b-k) = h_k,  and f_k(r) = r^m * [that sum at c = (H+1+r^2)/r] termwise.
# ----------------------------------------------------------------------------------------------
ok = True
for m in range(1, 11):
    for k in range(0, m + 1):
        lhs = sum(gam(m, k, b) * (q ** 2 + 1) ** (m - 2 * b - k) * q ** (2 * b + k) for b in range((m - k) // 2 + 1))
        rhs = sum(sp.binomial(m, b) * sp.binomial(m, b + k) * q ** (2 * b + k) for b in range(m - k + 1))
        ok &= sp.expand(lhs - rhs) == 0
report('(D1) sum_b m!/(b!(b+k)!(m-2b-k)!) (2cosh y)^(m-2b-k) = h_k(y), m=1..10 [EXACT]', ok)

mp.mp.dps = 60


def hk(m, k, y):
    return mp.fsum(mp.binomial(m, b) * mp.binomial(m, b + k) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1))


def Y(H, rr):
    return mp.acosh((H + 1 + rr ** 2) / (2 * rr))


worst = mp.mpf(0)
cases = []
for _ in range(60):
    H = mp.mpf(rng.choice([0, 0, rng.uniform(0, 1), rng.uniform(0, 50), 10 ** rng.uniform(-6, 4)]))
    rr = mp.exp(mp.mpf(rng.uniform(-9, 9)))
    cases.append((H, rr))
cases += [(mp.mpf(0), mp.mpf(1)), (mp.mpf(3), mp.mpf(2)), (mp.mpf('0.5'), mp.sqrt(mp.mpf('1.5'))), (mp.mpf(0), mp.mpf('1e-8'))]
for (H, rr) in cases:
    for m in (1, 2, 5, 9, 30):
        for k in range(0, m + 1):
            a = fk_closed(m, k, H, rr)
            b_ = rr ** m * hk(m, k, Y(H, rr))
            worst = max(worst, abs(a - b_) / a)
report('(D2) f_k(r) = r^m h_k(Y_H(r)) incl. (H,r)=(0,1), r=sqrt(H+1), extreme r; m in {1,2,5,9,30} [MP 60 digits]',
       worst < mp.mpf(10) ** -40, 'max rel err = ' + mp.nstr(worst, 3))

# cross-check against the project helper (float64), independent implementation
try:
    import numpy as np
    import nrcore as nc
    w_ = 0.0
    for n in (2, 3, 7, 25):
        for H in (0.0, 0.4, 77.0):
            rs = np.exp(np.linspace(-3, 3, 7))
            lf = nc.log_f_direct(n, H, rs)
            for i, rr in enumerate(rs):
                for k in range(n):
                    mine = mp.log(fk_closed(n - 1, k, mp.mpf(H), mp.mpf(float(rr))))
                    w_ = max(w_, abs(float(mine) - lf[i, k]))
    report('(D3) cross-check with code/nrcore.log_f_direct [float]', w_ < 1e-9, 'max |diff of logs| = %.2e' % w_)
except Exception as exc:                                   # the helper is optional for this script
    print('SKIP  (D3) nrcore cross-check not run:', repr(exc))

# ----------------------------------------------------------------------------------------------
# (E) the map Y_H
# ----------------------------------------------------------------------------------------------
ok = True
for _ in range(200):
    rr = mp.exp(mp.mpf(rng.uniform(-12, 12)))
    ok &= abs(Y(mp.mpf(0), rr) - abs(mp.log(rr))) < mp.mpf(10) ** -45 * (1 + abs(mp.log(rr)))
ok &= Y(mp.mpf(0), mp.mpf(1)) == 0
report('(E1) Y_0(r) = |log r|  [MP]', ok)

ok = True
for _ in range(200):
    H = mp.mpf(10) ** rng.uniform(-8, 5)
    r0 = mp.sqrt(H + 1)
    ymin = mp.acosh(mp.sqrt(H + 1))
    ok &= abs(Y(H, r0) - ymin) < mp.mpf(10) ** -25          # sqrt-type loss of digits at the minimum is expected
    for fac in (mp.mpf('0.999'), mp.mpf('1.001'), mp.exp(rng.uniform(-5, 5))):
        if fac != 1:
            ok &= Y(H, r0 * fac) > ymin
report('(E2) Y_H(r) >= arccosh sqrt(H+1), equality at r = sqrt(H+1) only (sampled) [MP]', ok)

# derivative formula (dY/du)^2 = (H+1) sinh^2 u / ((H+1) sinh^2 u + H),  r = sqrt(H+1) e^u
worst = mp.mpf(0)
for _ in range(100):
    H = mp.mpf(10) ** rng.uniform(-4, 3)
    u = mp.mpf(rng.uniform(-4, 4))
    num = mp.diff(lambda t: Y(H, mp.sqrt(H + 1) * mp.exp(t)), u)
    form = mp.sqrt(H + 1) * mp.sinh(u) / mp.sqrt((H + 1) * mp.sinh(u) ** 2 + H)
    worst = max(worst, abs(num - form))
    if not abs(form) < 1:
        FAILS.append('|dY/du| < 1')
report('(E3) dY_H/du = sqrt(H+1) sinh u / sqrt((H+1) sinh^2 u + H), |.| < 1 for H > 0  [MP numerical derivative]',
       worst < mp.mpf(10) ** -20, 'max abs err = ' + mp.nstr(worst, 3))

# Lipschitz bound and strictness
viol = 0
nonstrict = 0
maxratio = mp.mpf(0)
for _ in range(20000):
    H = mp.mpf(rng.choice([10 ** rng.uniform(-10, 5), rng.uniform(0, 2)]))
    a, b_ = mp.mpf(rng.uniform(-8, 8)), mp.mpf(rng.uniform(-8, 8))
    if rng.random() < 0.3:
        b_ = a + mp.mpf(10) ** rng.uniform(-12, 0) * rng.choice([-1, 1])      # close pairs
    if rng.random() < 0.1:
        b_ = mp.log(H + 1) - a + mp.mpf(10) ** rng.uniform(-12, -3)           # near the mirror point (H+1)/r
    rr, ss = mp.exp(a), mp.exp(b_)
    lhs, rhs = abs(Y(H, rr) - Y(H, ss)), abs(a - b_)
    if rhs == 0:
        continue
    if lhs > rhs:
        viol += 1
    if not lhs < rhs:
        nonstrict += 1
    maxratio = max(maxratio, lhs / rhs)
report('(E4) eq:Ylip for H > 0: |Y(r)-Y(s)| < |log r - log s| strictly, 20000 random pairs [MP 60 digits]',
       viol == 0 and nonstrict == 0, 'violations=%d, non-strict=%d, 1 - max ratio = %s (> 0; the ratio tends to 1 as H -> 0 or |u| -> infinity)' % (viol, nonstrict, mp.nstr(1 - maxratio, 3)))

viol = 0
eq_same_sign = True
strict_opp = True
for _ in range(5000):
    a, b_ = mp.mpf(rng.uniform(-8, 8)), mp.mpf(rng.uniform(-8, 8))
    lhs, rhs = abs(Y(mp.mpf(0), mp.exp(a)) - Y(mp.mpf(0), mp.exp(b_))), abs(a - b_)
    if lhs > rhs * (1 + mp.mpf(10) ** -50):
        viol += 1
    if a * b_ > 0:
        eq_same_sign &= abs(lhs - rhs) < mp.mpf(10) ** -45
    else:
        strict_opp &= lhs < rhs
report('(E5) eq:Ylip for H = 0: holds; equality iff log r, log s have the same sign (sampled) [MP]',
       viol == 0 and eq_same_sign and strict_opp)

print()
print('FAILED CHECKS:', FAILS if FAILS else 'none')
sys.exit(1 if FAILS else 0)
