#!/usr/bin/env python3
"""Referee R06-products, part 2: validation of the two implementations of b_e
in R06-products_lib.py (needed before they are used to test Section 9.5).
be_mp = series of Lemma lem:even(i) in fixed-point integer arithmetic (about 30
digits), be_fast = Euler-transformed series in doubles.

 (V1) be_mp(C; k^2) against beta_k(C) = C g_k'/g_k (exact rational arithmetic
      with the polynomial g_k) for m - k even               [Lemma lem:even(ii)]
 (V2) be_mp against mpmath's hyp2f1 (independent code path):
      g_e = 2F1(-(m+kappa)/2, -(m-kappa)/2; 1/2; z), kappa = sqrt(nu)
 (V3) the Riccati equation (eq:riccati) for be_mp, derivative in C by mp.diff
 (V4) be_fast (doubles) against be_mp at random points: b, b_nu, b_nunu, sigma, d
 (V5) limits: b_e(C; nu) -> (m^2-nu)/(2m-1) as C -> 2 ; expansion (eq:bexp) as C -> 0;
      b_e(C; m^2) = 0 and b_e is smooth across nu = m^2 (needed for x = 1).
"""
import importlib.util
import math
import os
import random
import time
from fractions import Fraction

import mpmath as mp

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r06lib', os.path.join(here, 'R06-products_lib.py'))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

t0 = time.time()
mp.mp.dps = 30
ok_all = True

# (V1) ------------------------------------------------------------------
worst = 0
for m in (29, 30, 39):
    for C in (Fraction(3, 10), Fraction(1), Fraction(17, 10), Fraction(39, 20)):
        for k in range(m % 2, m + 1, 6):      # m - k even
            exact = L.beta_poly(m, k, C)
            val = L.be_mp(m, mp.mpf(C.numerator) / C.denominator, k * k, digits=30)[0]
            ex = mp.mpf(exact.numerator) / exact.denominator
            err = abs(val - ex) / (abs(ex) if ex != 0 else 1)
            worst = max(worst, err)
ok = worst < mp.mpf(10) ** (-25)
ok_all &= ok
print('(V1) be_mp(C;k^2) vs exact beta_k(C), m-k even: max rel. error %s -> %s'
      % (mp.nstr(worst, 3), 'OK' if ok else 'FAIL'))

# (V2) ------------------------------------------------------------------
def be_hyp(m, C, nu):
    z = mp.mpf(C) ** 2 / 4
    kap = mp.sqrt(mp.mpf(nu))
    a_, b_ = -(m + kap) / 2, -(m - kap) / 2
    g = mp.hyp2f1(a_, b_, mp.mpf(1) / 2, z)
    gz = a_ * b_ * 2 * mp.hyp2f1(a_ + 1, b_ + 1, mp.mpf(3) / 2, z)
    return 2 * z * gz / g

worst = 0
random.seed(1)
mp.mp.dps = 60
for m in (29, 30, 39):
    for _ in range(6):
        C = mp.mpf(random.uniform(0.05, 1.9))
        nu = mp.mpf(random.uniform(0, m * m))
        v1 = L.be_mp(m, C, nu, digits=30)[0]
        v2 = be_hyp(m, C, nu)
        worst = max(worst, abs(v1 - v2) / abs(v2))
mp.mp.dps = 30
ok = worst < mp.mpf(10) ** (-20)
ok_all &= ok
print('(V2) be_mp vs mpmath hyp2f1 (18 random points): max rel. error %s -> %s'
      % (mp.nstr(worst, 3), 'OK' if ok else 'FAIL'))

# (V3) ------------------------------------------------------------------
worst = 0
random.seed(2)
for m in (29, 39):
    for _ in range(3):
        C = mp.mpf(random.uniform(0.2, 1.8))
        nu = mp.mpf(random.uniform(0, m * m))
        b = L.be_mp(m, C, nu, digits=30)[0]
        hC = mp.mpf(10) ** (-8)
        # central difference in log C, error O(h^2) ~ 1e-16
        bp = L.be_mp(m, C * mp.exp(hC), nu, digits=30)[0]
        bm = L.be_mp(m, C * mp.exp(-hC), nu, digits=30)[0]
        bdot = (bp - bm) / (2 * hC)
        rho = 4 / C ** 2 - 1
        v = m * m - nu
        res = rho * bdot - (v - rho * b * b - (2 * m - 1 - rho) * b)
        worst = max(worst, abs(res) / v)
ok = worst < mp.mpf(10) ** (-12)
ok_all &= ok
print('(V3) Riccati equation (eq:riccati), residual/v (6 points, central differences): %s -> %s'
      % (mp.nstr(worst, 3), 'OK' if ok else 'FAIL'))

# (V4) ------------------------------------------------------------------
random.seed(3)
worst = dict(b=0.0, b1=0.0, b2=0.0, sigma=0.0, d=0.0)
pts = 0
for m in (29, 30, 39):
    for _ in range(14):
        C = random.choice([random.uniform(0.02, 0.5), random.uniform(0.5, 1.5), random.uniform(1.5, 1.97)])
        x = random.choice([0.0, random.uniform(0.0, 0.3), random.uniform(0.3, 0.9), random.uniform(0.9, 0.999)])
        nu = m * m * x * x
        ref = L.sigma_pack(m, C, nu, fn=lambda mm, CC, nn: L.be_mp(mm, CC, nn, digits=30))
        fast = L.sigma_pack(m, C, nu)
        pts += 1
        for key in worst:
            r = float(ref[key])
            scale = abs(r) if key in ('b', 'b1', 'b2', 'sigma') else max(abs(r), 1e-3 * float(ref['sigma'] * (1 - ref['sigma'])))
            e = abs(fast[key] - r) / scale
            worst[key] = max(worst[key], e)
ok = worst['b'] < 1e-9 and worst['b1'] < 1e-8 and worst['b2'] < 1e-6 and worst['sigma'] < 1e-8 and worst['d'] < 1e-5
ok_all &= ok
print('(V4) be_fast vs be_mp at %d random points, max rel. errors: %s -> %s'
      % (pts, ', '.join('%s %.1e' % kv for kv in worst.items()), 'OK' if ok else 'FAIL'))

# (V5) ------------------------------------------------------------------
m = 29
worst = 0
worst_f = 0
for nu in (0, 100.5, 400, 840):
    lim = mp.mpf(m * m - nu) / (2 * m - 1)
    val = L.be_mp(m, mp.mpf('1.999'), nu, digits=20)[0]
    worst = max(worst, abs(val - lim) / lim)
    valf = L.be_fast(m, 1.9999, float(nu))[0]
    worst_f = max(worst_f, abs(valf - float(lim)) / float(lim))
ok = worst < 1e-2 and worst_f < 1e-3
ok_all &= ok
print('(V5a) b_e(C; nu) vs (m^2-nu)/(2m-1), m = 29: rel. dev. %s at C = 1.999 (be_mp), %.2e at C = 1.9999 (be_fast) -> %s'
      % (mp.nstr(worst, 3), worst_f, 'OK' if ok else 'FAIL'))

worst = 0
for nu in (0, 300, 800):
    v = m * m - nu
    C = mp.mpf('0.002')
    z = C * C / 4
    val = L.be_mp(m, C, nu, digits=30)[0]
    appr = v * z - mp.mpf(v * (v + 2 * m - 2)) / 3 * z * z
    worst = max(worst, abs(val - appr) / (v * z) / z ** 2)      # should be O(1)*v^2
ok = worst < 10 * m ** 4
ok_all &= ok
print('(V5b) (eq:bexp): |b_e - vz + v(v+2m-2)z^2/3| / (v z^3) at C = 0.002: %s (bounded) -> %s'
      % (mp.nstr(worst, 3), 'OK' if ok else 'FAIL'))

# smoothness across nu = m^2 (x = 1): values and derivatives on both sides
C = mp.mpf('1.3')
val = L.be_mp(m, C, m * m, digits=30)
h = mp.mpf('1e-6')
vp = L.be_mp(m, C, m * m + h, digits=30)
vm = L.be_mp(m, C, m * m - h, digits=30)
ok = abs(val[0]) < mp.mpf(10) ** (-28) and abs((vp[0] - vm[0]) / (2 * h) - val[1]) < 1e-9 * abs(val[1]) \
    and abs((vp[1] - vm[1]) / (2 * h) - val[2]) < 1e-9 * abs(val[2]) and val[1] < 0
ok_all &= ok
print('(V5c) b_e(1.3; m^2) = %s, d_nu b_e = %s, d_nu^2 b_e = %s; two-sided differences agree -> %s'
      % (mp.nstr(val[0], 3), mp.nstr(val[1], 8), mp.nstr(val[2], 8), 'OK' if ok else 'FAIL'))

print('time %.1f s' % (time.time() - t0))
print('ALL OK' if ok_all else 'SOME CHECK FAILED')
