#!/usr/bin/env python3
"""Referee R06-products, part 3: numerical test of the three claims (eq:ranges)
in the proof of Proposition prop:products, for n = 30, 31, 40 (m = 29, 30, 39).

For zeta in (0,2), 0 < x < 1, nu = m^2 x^2, t = 1 - x^2:
    sigma_j(x) = sigma(zeta; nu) = -(m^2-nu) d_nu log b_e(zeta; nu),
    mu_j       = sigma_j(0) + (sigma_j - sigma_j(0))/x^2,
    d_j        = t sigma_j'(x)/(2x) = (m^2-nu) d_nu sigma(zeta; nu),
    theta_m    = (8m+4)/(3m^2).
Claims:
  (R1) max{1/2, theta_m/(theta_m+t)} <= sigma_j <= 1
  (R2) sigma_j <= mu_j <= sigma_j (1+t-sigma_j)/(1-x^2 sigma_j)
  (R3) 0 <= d_j <= sigma_j (1-sigma_j)
The identities sigma_j = -t A_j'/(2x A_j) and d_j = t sigma_j'/(2x) for
A_j(x) = b_e(zeta; m^2 x^2) are chain-rule identities (checked by hand, and
numerically below by a difference quotient in x).

All values are computed with about 30 digits (series of Lemma lem:even(i) in
fixed-point integer arithmetic, be_mp of R06-products_lib.py); zeta and x are
exact rationals.  NUMERICAL: grid of 27 values of zeta in [1/100, 1.995] times
43 values of x in [1/1000, 0.999999], and 160 random points (fixed seed);
reported are the smallest normalized margins.
"""
import importlib.util
import os
import random
import time
from fractions import Fraction as Fr

import mpmath as mp

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r06lib', os.path.join(here, 'R06-products_lib.py'))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

mp.mp.dps = 30
t0 = time.time()

ZETAS = [Fr(1, 100), Fr(3, 100), Fr(1, 20), Fr(1, 10), Fr(3, 20), Fr(1, 5), Fr(3, 10), Fr(2, 5), Fr(1, 2),
         Fr(3, 5), Fr(7, 10), Fr(4, 5), Fr(9, 10), Fr(1), Fr(11, 10), Fr(6, 5), Fr(13, 10), Fr(7, 5),
         Fr(3, 2), Fr(8, 5), Fr(17, 10), Fr(9, 5), Fr(19, 10), Fr(39, 20), Fr(197, 100), Fr(99, 50),
         Fr(399, 200)]
XS = [Fr(1, 1000), Fr(1, 100), Fr(1, 20)] + [Fr(i, 40) for i in range(4, 39)] + \
     [Fr(98, 100), Fr(995, 1000), Fr(999, 1000), Fr(9999, 10000), Fr(999999, 1000000)]
XS = sorted(set(XS))


def pack(m, zeta, x):
    nu = m * m * x * x
    b, b1, b2 = L.be_mp(m, zeta, nu, digits=30)
    v = mp.mpf(m * m) - mp.mpf(nu.numerator) / nu.denominator
    sig = -v * b1 / b
    dsig = b1 / b - v * (b2 / b - (b1 / b) ** 2)
    return b, b1, sig, v * dsig


# additional random points (fixed seed), exact rationals with denominator 10^6
_rnd = random.Random(2026)
RANDOM_PTS = []
for _ in range(160):
    zr = _rnd.choice([_rnd.uniform(0.005, 0.5), _rnd.uniform(0.5, 1.5), _rnd.uniform(1.5, 1.99)])
    xr = _rnd.choice([_rnd.uniform(0.0005, 0.2), _rnd.uniform(0.2, 0.9), _rnd.uniform(0.9, 0.99999)])
    RANDOM_PTS.append((Fr(int(zr * 10 ** 6), 10 ** 6), Fr(int(xr * 10 ** 6), 10 ** 6)))

ok_all = True
for m in (29, 30, 39):
    th = mp.mpf(8 * m + 4) / (3 * m * m)
    mins = dict(R1_half=mp.inf, R1_theta=mp.inf, R1_one=mp.inf, R2_low=mp.inf, R2_up=mp.inf,
                R3_low=mp.inf, R3_up=mp.inf)
    arg = dict()
    sig_min = (mp.inf, None)
    viol = 0
    npts = 0
    work = [(zeta, XS) for zeta in ZETAS] + [(zeta, [x]) for zeta, x in RANDOM_PTS]
    for zeta, xlist in work:
        _, _, sig0, _ = pack(m, zeta, Fr(0))
        for x in xlist:
            xf = mp.mpf(x.numerator) / x.denominator
            t = 1 - xf * xf
            b, b1, sig, d = pack(m, zeta, x)
            mu = sig0 + (sig - sig0) / xf ** 2
            ub = sig * (1 + t - sig) / (1 - xf * xf * sig)
            lowb = th / (th + t)
            npts += 1
            if sig < sig_min[0]:
                sig_min = (sig, (zeta, x))
            # normalized margins (all must be >= 0; they are > 0 for zeta < 2)
            vals = dict(
                R1_half=sig - mp.mpf(1) / 2,
                R1_theta=(sig - lowb) / (1 - lowb),
                R1_one=(1 - sig) / t,                      # 1 - sigma_j vanishes like t at x = 1
                R2_low=(mu - sig) / (ub - sig),            # in [0,1] iff sigma <= mu <= ub
                R2_up=(ub - mu) / (ub - sig),
                R3_low=d / (sig * (1 - sig)),              # in [0,1] iff 0 <= d <= sigma(1-sigma)
                R3_up=(sig * (1 - sig) - d) / (sig * (1 - sig)),
            )
            for key, val in vals.items():
                if val < mins[key]:
                    mins[key] = val
                    arg[key] = (zeta, x)
                if not val > 0:
                    viol += 1
    ok = (viol == 0)
    ok_all &= ok
    print('m = %d (n = %d), theta_m = %s: %d points (zeta, x), violations: %d -> %s'
          % (m, m + 1, mp.nstr(th, 6), npts, viol, 'OK' if ok else 'FAIL'))
    print('   smallest sigma_j: %s at (zeta, x) = (%s, %s)' % (mp.nstr(sig_min[0], 8), sig_min[1][0], sig_min[1][1]))
    for key in mins:
        print('   min normalized margin %-9s = %-12s at (zeta, x) = (%s, %s)'
              % (key, mp.nstr(mins[key], 5), arg[key][0], arg[key][1]))

# chain rule: sigma_j = -t A_j'/(2x A_j), d_j = t sigma_j'/(2x), by difference quotients in x
m = 29
worst = 0
for zeta, x in ((Fr(1, 2), Fr(3, 10)), (Fr(13, 10), Fr(7, 10)), (Fr(19, 10), Fr(19, 20))):
    h = Fr(1, 10 ** 8)
    xf = mp.mpf(x.numerator) / x.denominator
    t = 1 - xf * xf
    b, b1, sig, d = pack(m, zeta, x)
    bp, _, sigp, _ = pack(m, zeta, x + h)
    bm, _, sigm, _ = pack(m, zeta, x - h)
    hf = mp.mpf(h.numerator) / h.denominator
    Ap = (bp - bm) / (2 * hf)
    sp_ = (sigp - sigm) / (2 * hf)
    e1 = abs(-t * Ap / (2 * xf * b) - sig) / sig
    e2 = abs(t * sp_ / (2 * xf) - d) / abs(d)
    worst = max(worst, e1, e2)
ok = worst < 1e-10
ok_all &= ok
print('chain rule sigma_j = -tA_j\'/(2xA_j), d_j = t sigma_j\'/(2x) by central differences: max rel. dev. %s -> %s'
      % (mp.nstr(worst, 3), 'OK' if ok else 'FAIL'))

print('time %.1f s' % (time.time() - t0))
print('ALL OK' if ok_all else 'SOME CHECK FAILED')
