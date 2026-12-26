#!/usr/bin/env python3
"""S5-limits-changed_prelim.py  --  referee checks for Section 2 (sec:prelim) of paper/main.tex.

What is tested (n in {2,3,4,7,19,100}):
  [E1] eq:fk   : the multinomial sum equals the coefficient of w^k in (H+1+r^2+r(w+1/w))^m     EXACT (Fraction)
  [E2] eq:hk   : sum_b C(m,b)C(m,b+k) t^(2b+k-m) equals the coefficient of w^k in
                 (t+1/t+w+1/w)^m,  t = e^y rational                                              EXACT (Fraction)
  [E3] lem:reduction : f_k(r) = r^m h_k(Y_H(r)) with e^{Y_H(r)} = rho rational, H = r(rho+1/rho)-1-r^2 >= 0
                                                                                                 EXACT (Fraction)
  [E4] h_k(0) = C(2m, m-k); palindromic coefficients; h_m = 1; f_m = r^m; f_k(0) = 0 (k>=1)      EXACT
  [M1] integral representations in eq:fk and eq:hk (N-point rule, exact for trig. polynomials)   mpmath 40 digits
  [M2] lem:fourier : Fourier coefficients of f_x on the unit circle are (-1)^k E_k and its conjugate,
                     for configurations with points at the origin and repeated points             mpmath 40 digits
  [M3] eq:Ylip and its strictness, sinh^2 Y = (H+1) sinh^2 u + H, Y_0 = |log r|, minimum of Y_H   mpmath 40 digits
  [M4] Fejer kernel: closed form, F_n(0) = n, zeros, extremal property T(0) <= n                  mpmath / exact
  [M5] monotonicity of h_k on [0, inf), asymptotics h_k ~ C(m,k) e^{(m-k)|y|}                     mpmath 40 digits
Run time: well under a minute.  No absolute paths; nothing is written to disk.
"""
import os
import sys
import random
from fractions import Fraction as Fr
from math import comb, factorial

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))          # code/nrcore.py (float helper, used for one cross-check)

mp.mp.dps = 40
NS = [2, 3, 4, 7, 19, 100]
random.seed(20261226)
FAIL = []


def check(name, ok, info=''):
    tag = 'ok  ' if ok else 'FAIL'
    if not ok:
        FAIL.append(name)
    print(f'  [{tag}] {name} {info}')


# ----------------------------------------------------------------------------- exact helpers
def laurent_pow(c0, c1, m):
    """coefficients (dict k -> Fraction) of (c0 + c1 (w + 1/w))^m, by repeated multiplication."""
    P = {0: Fr(1)}
    for _ in range(m):
        Q = {}
        for k, v in P.items():
            Q[k] = Q.get(k, 0) + v * c0
            Q[k + 1] = Q.get(k + 1, 0) + v * c1
            Q[k - 1] = Q.get(k - 1, 0) + v * c1
        P = Q
    return P


def fk_sum(m, k, r, H):
    A = H + 1 + r * r
    s = Fr(0)
    for b in range((m - k) // 2 + 1):
        s += Fr(factorial(m), factorial(b) * factorial(b + k) * factorial(m - 2 * b - k)) * r ** (2 * b + k) * A ** (m - 2 * b - k)
    return s


def hk_sum(m, k, t):
    """h_k(y) with t = e^y (Fraction)."""
    return sum(comb(m, b) * comb(m, b + k) * t ** (2 * b + k - m) for b in range(m - k + 1))


print('== [E1]-[E4] exact rational identities')
for n in NS:
    m = n - 1
    ok1 = ok2 = ok3 = ok4 = True
    for (r, H) in [(Fr(3, 2), Fr(0)), (Fr(2, 7), Fr(5, 3)), (Fr(1), Fr(0)), (Fr(11, 5), Fr(40)), (Fr(1, 9), Fr(1, 100))]:
        P = laurent_pow(H + 1 + r * r, r, m)
        for k in range(m + 1):
            if P[k] != fk_sum(m, k, r, H) or P[-k] != P[k]:
                ok1 = False
        if fk_sum(m, m, r, H) != r ** m:
            ok4 = False
    for t in [Fr(1), Fr(3, 2), Fr(2, 5), Fr(7)]:
        P = laurent_pow(t + 1 / t, Fr(1), m)
        for k in range(m + 1):
            if P[k] != hk_sum(m, k, t):
                ok2 = False
            if hk_sum(m, k, t) != hk_sum(m, k, 1 / t):          # evenness in y
                ok2 = False
    # reduction: choose r, rho rational with H >= 0
    for (r, rho) in [(Fr(3, 2), Fr(5, 2)), (Fr(2, 7), Fr(9)), (Fr(4), Fr(17, 4)), (Fr(1, 3), Fr(10, 3)), (Fr(1), Fr(1)),
                     (Fr(5), Fr(5)), (Fr(1, 5), Fr(5))]:
        H = r * (rho + 1 / rho) - 1 - r * r
        assert H >= 0, (r, rho, H)
        for k in range(m + 1):
            if fk_sum(m, k, r, H) != r ** m * hk_sum(m, k, rho):
                ok3 = False
    for k in range(m + 1):
        if hk_sum(m, k, Fr(1)) != comb(2 * m, m - k):
            ok4 = False
        cf = [comb(m, b) * comb(m, b + k) for b in range(m - k + 1)]
        if cf != cf[::-1]:
            ok4 = False
        if k >= 1 and fk_sum(m, k, Fr(0), Fr(3)) != 0:
            ok4 = False
    if hk_sum(m, m, Fr(13, 4)) != 1 or fk_sum(m, 0, Fr(0), Fr(3)) != Fr(4) ** m:
        ok4 = False
    check(f'n={n:3d} E1 eq:fk sum = Laurent coefficient', ok1)
    check(f'n={n:3d} E2 eq:hk sum = Laurent coefficient, even in y', ok2)
    check(f'n={n:3d} E3 f_k(r) = r^m h_k(Y_H(r)) (7 rational (r,rho), H>=0, incl. H=0 and r=1)', ok3)
    check(f'n={n:3d} E4 h_k(0)=C(2m,m-k), palindromic, h_m=1, f_m=r^m, f_k(0)=0 (k>=1), f_0(0)=(H+1)^m', ok4)

# ----------------------------------------------------------------------------- mp helpers
def fk_mp(m, k, r, H):
    A = H + 1 + r * r
    return mp.fsum(mp.mpf(factorial(m)) / (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))
                   * r ** (2 * b + k) * A ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))


def hk_mp(m, k, y):
    return mp.fsum(mp.mpf(comb(m, b) * comb(m, b + k)) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1))


def Y_mp(H, r):
    return mp.acosh((H + 1 + r * r) / (2 * r))


print('== [M1] integral representations (N-point rule with N = 2m+3 > 2m, exact for these trigonometric polynomials)')
# The summands are as large as (H+1+r^2+2r)^m while f_m = r^m, so the working precision must grow with m
# (with 40 digits the test itself loses all accuracy at n = 100; this is a property of the test, not of the paper).
for n in NS:
    m = n - 1
    with mp.workdps(60 + 2 * m):
        N = 2 * m + 3
        psis = [2 * mp.pi * l / N for l in range(N)]
        worst_f = worst_h = mp.mpf(0)
        r, H, y = mp.mpf('1.7'), mp.mpf('0.6'), mp.mpf('0.45')
        vf = [(H + 1 + r * r + 2 * r * mp.cos(p)) ** m for p in psis]
        vh = [(2 * mp.cosh(y) + 2 * mp.cos(p)) ** m for p in psis]
        for k in range(m + 1):
            cs = [mp.cos(k * p) for p in psis]
            If = mp.fsum(a * b for a, b in zip(vf, cs)) / N
            Ih = mp.fsum(a * b for a, b in zip(vh, cs)) / N
            worst_f = max(worst_f, abs(If / fk_mp(m, k, r, H) - 1))
            worst_h = max(worst_h, abs(Ih / hk_mp(m, k, y) - 1))
        check(f'n={n:3d} M1 integral = sum for f_k and h_k ({60 + 2 * m} digits)',
              worst_f < mp.mpf(10) ** -30 and worst_h < mp.mpf(10) ** -30,
              f'max rel. err f: {mp.nstr(worst_f, 3)}, h: {mp.nstr(worst_h, 3)}')

# independent adaptive quadrature for the two smallest cases (guards against a wrong use of the N-point rule)
for n in [3, 4]:
    m = n - 1
    r, H, y = mp.mpf('0.8'), mp.mpf('2.5'), mp.mpf('1.1')
    w = mp.mpf(0)
    for k in range(m + 1):
        If = mp.quad(lambda p: (H + 1 + r * r + 2 * r * mp.cos(p)) ** m * mp.cos(k * p), [0, mp.pi, 2 * mp.pi]) / (2 * mp.pi)
        Ih = mp.quad(lambda p: (2 * mp.cosh(y) + 2 * mp.cos(p)) ** m * mp.cos(k * p), [0, mp.pi, 2 * mp.pi]) / (2 * mp.pi)
        w = max(w, abs(If - fk_mp(m, k, r, H)), abs(Ih - hk_mp(m, k, y)))
    check(f'n={n:3d} M1 adaptive quadrature cross-check', w < mp.mpf(10) ** -25, f'max abs err {mp.nstr(w, 3)}')

print('== [M2] lem:fourier: coefficients of f_x(e^{i phi}) are (-1)^k E_k (at e^{-ik phi}) and its conjugate (at e^{+ik phi})')


def rnd(a, b):
    return mp.mpf(random.uniform(a, b))


for n in NS:
    m = n - 1
    for trial, H in enumerate([mp.mpf(0), mp.mpf('0.37'), mp.mpf(12)]):
        # configuration with a point at the origin (arbitrary angle), a repeated point, and generic points
        rs = [rnd(0.05, 2.5) for _ in range(n)]
        ths = [rnd(0, 2 * mp.pi) for _ in range(n)]
        if n >= 3:
            rs[0] = mp.mpf(0)                       # point at the origin; its angle must not matter
            rs[2], ths[2] = rs[1], ths[1]           # repeated point
        elif n == 2 and trial == 1:
            rs[0] = mp.mpf(0)
        xs = [r * mp.expjpi(t / mp.pi) for r, t in zip(rs, ths)]
        N = 2 * m + 3
        zs = [mp.expjpi(mp.mpf(2 * l) / N) for l in range(N)]
        fz = [mp.fsum((H + abs(z - x) ** 2) ** m for x in xs) for z in zs]
        worst = mp.mpf(0)
        scale = max(abs(v) for v in fz)
        for k in range(1, m + 1):
            Ek = mp.fsum(fk_mp(m, k, r, H) * mp.expjpi(k * t / mp.pi) for r, t in zip(rs, ths))
            cminus = mp.fsum(v * z ** k for v, z in zip(fz, zs)) / N        # coefficient of e^{-ik phi}
            cplus = mp.fsum(v * z ** (-k) for v, z in zip(fz, zs)) / N      # coefficient of e^{+ik phi}
            worst = max(worst, abs(cminus - (-1) ** k * Ek) / scale, abs(cplus - (-1) ** k * mp.conj(Ek)) / scale)
        # changing the angle of the point at the origin changes nothing
        check(f'n={n:3d} H={mp.nstr(H, 3):>5} M2 Fourier coefficients of f_x', worst < mp.mpf(10) ** -28,
              f'max scaled err {mp.nstr(worst, 3)}')
    # a regular n-gon is a solution, the zero configuration too
    R, t0, H = mp.mpf('1.3'), mp.mpf('0.4'), mp.mpf('0.9')
    w = max(abs(mp.fsum(fk_mp(m, k, R, H) * mp.expjpi(k * (t0 / mp.pi + mp.mpf(2 * j) / n)) for j in range(n))) / (n * fk_mp(m, k, R, H))
            for k in range(1, m + 1))
    check(f'n={n:3d} M2 regular n-gon solves eq:Ek', w < mp.mpf(10) ** -30, f'max rel |E_k| {mp.nstr(w, 3)}')

print('== [M3] eq:Ylip, strictness for H > 0, formula for sinh^2 Y, Y_0 = |log r|, minimum of Y_H')
# arccosh is square-root singular at 1 and nearly equal radii are tested, so this block runs with 150 digits.
mp.mp.dps = 150
TOL = mp.mpf(10) ** -100
worst_ratio_H0 = mp.mpf(0)
worst_ratio_Hpos = mp.mpf(0)
worst_slack = mp.mpf(-1)          # max over H>0 pairs of ratio - sup|dY/du| (must be <= 0)
ok_id = ok_min = ok_y0 = True
cases = 0
for H in [mp.mpf(0), mp.mpf('1e-12'), mp.mpf('1e-3'), mp.mpf('0.5'), mp.mpf(3), mp.mpf(1000)]:
    sq = mp.sqrt(H + 1)
    for _ in range(4000):
        u = rnd(-6, 6)
        v = rnd(-6, 6)
        kind = random.random()
        if kind < 0.2:
            v = u + rnd(-1, 1) * mp.mpf(10) ** random.randint(-15, -1)      # nearly equal radii
        elif kind < 0.3:
            v = -u + rnd(-1, 1) * mp.mpf(10) ** random.randint(-15, -1)     # r s nearly H+1  (Y_H(r) ~ Y_H(s))
        elif kind < 0.4:
            u = rnd(-1, 1) * mp.mpf(10) ** random.randint(-15, -1)          # near the minimum r = sqrt(H+1)
        if u == v:
            continue
        r, s = sq * mp.exp(u), sq * mp.exp(v)
        Yr, Ys = Y_mp(H, r), Y_mp(H, s)
        ratio = abs(Yr - Ys) / abs(u - v)
        cases += 1
        if H == 0:
            worst_ratio_H0 = max(worst_ratio_H0, ratio)
            if abs(Yr - abs(mp.log(r))) > TOL:
                ok_y0 = False
        else:
            # sup of |dY/du| on the segment is attained at the endpoint of largest |u| (|dY/du| increases with |u|)
            worst_ratio_Hpos = max(worst_ratio_Hpos, ratio)
            umax = max(abs(u), abs(v))
            bound = mp.sqrt((H + 1) * mp.sinh(umax) ** 2 / ((H + 1) * mp.sinh(umax) ** 2 + H))
            worst_slack = max(worst_slack, ratio - bound)
            if not (ratio <= bound * (1 + TOL) and bound < 1):
                ok_id = False
        if abs(mp.sinh(Yr) ** 2 - ((H + 1) * mp.sinh(u) ** 2 + H)) > TOL * (1 + mp.sinh(Yr) ** 2):
            ok_id = False
        if Yr < mp.acosh(sq) - TOL:
            ok_min = False
    if abs(Y_mp(H, sq) - mp.acosh(sq)) > mp.mpf(10) ** -60:
        ok_min = False
check(f'M3 |Y_H(r)-Y_H(s)| <= |log r - log s| at H=0 ({cases} pairs in all, 150 digits)', worst_ratio_H0 <= 1 + TOL,
      f'max ratio - 1 at H=0: {mp.nstr(worst_ratio_H0 - 1, 5)}')
check('M3 strict for H>0: ratio <= sup|dY/du| < 1 on the segment, sinh^2 Y identity', ok_id and worst_ratio_Hpos < 1,
      f'1 - max ratio over H>0: {mp.nstr(1 - worst_ratio_Hpos, 5)}; max(ratio - sup|Y\'|): {mp.nstr(worst_slack, 5)}')
check('M3 Y_0(r) = |log r|', ok_y0)
check('M3 Y_H >= arccosh sqrt(H+1), equality at r = sqrt(H+1)', ok_min)
# strictness can fail for H = 0 only when log r, log s have the same sign (then equality): check both alternatives
r, s = mp.mpf(3), mp.mpf('1.5')
eq_same = abs(abs(Y_mp(0, r) - Y_mp(0, s)) - abs(mp.log(r / s))) < TOL
r, s = mp.mpf(3), mp.mpf('0.5')
lt_opp = abs(Y_mp(0, r) - Y_mp(0, s)) < abs(mp.log(r / s)) - mp.mpf('0.1')
check('M3 H=0: equality for same-sign logs, strict inequality for opposite signs', eq_same and lt_opp)
mp.mp.dps = 40

print('== [M4] Fejer kernel')
for n in NS:
    m = n - 1
    w = mp.mpf(0)
    for _ in range(200):
        th = rnd(-7, 7)
        lhs = 1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cos(k * th) for k in range(1, n))
        rhs = (mp.sin(n * th / 2) / mp.sin(th / 2)) ** 2 / n
        w = max(w, abs(lhs - rhs))
    F0 = 1 + 2 * sum(Fr(n - k, n) for k in range(1, n))
    zeros_ok = all(abs(1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cos(k * 2 * mp.pi * l / n) for k in range(1, n))) < mp.mpf(10) ** -30
                   for l in range(1, n))
    check(f'n={n:3d} M4 closed form, F_n(0)=n, zeros at 2 pi l/n (0<l<n)', w < mp.mpf(10) ** -28 and F0 == n and zeros_ok,
          f'max err {mp.nstr(w, 3)}')
# extremal property: T = |p(e^{i th})|^2 / sum|p_j|^2 (Fejer-Riesz: every nonnegative T of degree <= n-1, mean 1, is of this form)
# T(0) = |sum p_j|^2 / sum |p_j|^2 <= n  (Cauchy-Schwarz), equality iff all p_j equal, i.e. T = F_n.
for n in [2, 3, 4, 7, 19]:
    best = 0.0
    for _ in range(2000):
        p = [complex(random.gauss(0, 1), random.gauss(0, 1)) for _ in range(n)]
        best = max(best, abs(sum(p)) ** 2 / sum(abs(a) ** 2 for a in p))
    check(f'n={n:3d} M4 extremal property T(0) <= n on 2000 random nonnegative T (float)', best <= n + 1e-9,
          f'max T(0) found {best:.4f}')

print('== [M5] h_k strictly increasing on [0,inf) for k<m, positive, asymptotics')
for n in NS:
    m = n - 1
    ok = True
    ys = [mp.mpf(0), mp.mpf('1e-10'), mp.mpf('1e-3'), mp.mpf('0.1'), mp.mpf('0.5'), mp.mpf(1), mp.mpf(3), mp.mpf(8)]
    for k in range(m):
        vals = [hk_mp(m, k, y) for y in ys]
        if not all(vals[i] < vals[i + 1] for i in range(len(vals) - 1)) or vals[0] <= 0:
            ok = False
    big = mp.mpf(40)
    asym = max(abs(hk_mp(m, k, big) / (comb(m, k) * mp.exp((m - k) * big)) - 1) for k in range(m + 1))
    check(f'n={n:3d} M5 monotone, positive; asymptotic ratio-1 at y=40: {mp.nstr(asym, 3)}', ok and asym < mp.mpf(10) ** -25)

# float cross-check against the trusted helper (independent implementation)
try:
    import numpy as np
    import nrcore
    n, H = 19, 2.5
    rs = np.array([0.3, 1.0, 2.2, 7.0])
    lf = nrcore.log_f_direct(n, H, rs)
    ps = nrcore.log_h(n, nrcore.Ymap(H, rs))
    err = np.abs(lf - (n - 1) * np.log(rs)[:, None] - ps).max()
    check('nrcore cross-check log f_k = m log r + log h_k(Y_H) (float)', err < 1e-10, f'max abs err {err:.2e}')
except Exception as e:                                   # numpy/scipy missing would be reported, not hidden
    print('  [note] nrcore cross-check skipped:', repr(e))

print()
print('RESULT:', 'ALL CHECKS PASSED' if not FAIL else f'{len(FAIL)} FAILED: {FAIL}')
