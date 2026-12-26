#!/usr/bin/env python3
"""
F6-sceptic, part b.  NUMERICAL checks (mpmath, 50 digits unless stated) of the analytic
links of the chain of Theorem 1.1 of paper/main.tex:

  B1  Lemma hk      series (hkseries) against the integral (hk); h_k(0) closed form
  B2  Lemma ode     u solves (i); psi>0; asymptotics (psiinf)
  B3  Prop monotone (i): signs of d^j b / d nu^j, j=1..6;  (ii): b(y;p^2)=0, sign of b
  B4  (Qnu)         d chi/d nu = int_y^infty (psi(v)/psi(y))^2 dv
  B5  Lemma f0      both inequalities, also for -1<H<0 across the gap of the admissible set

Run:  python3 F6-sceptic_b_monotone.py
"""
import sys
import random
import mpmath as mp

mp.mp.dps = 50
random.seed(6)
FAIL = []


def check(name, ok, info=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + info if info else ""))
    if not ok:
        FAIL.append(name)


def u(y, kap, p):
    z = mp.e ** (-2 * y)
    return mp.e ** ((p - kap) * y) * mp.hyp2f1(-p, kap - p, kap + 1, z)


def b(y, nu, p):
    """d/dy log u(y; sqrt(nu))."""
    kap = mp.sqrt(nu)
    z = mp.e ** (-2 * y)
    a_, b_, c_ = -p, kap - p, kap + 1
    F = mp.hyp2f1(a_, b_, c_, z)
    dF = a_ * b_ / c_ * mp.hyp2f1(a_ + 1, b_ + 1, c_ + 1, z)
    return (p - kap) + (-2 * z) * dF / F


def psi(y, kap, p):
    return u(y, kap, p) / mp.sinh(y) ** p


def hk_series(k, y, p):
    return (-1) ** k * mp.rf(-p, k) / mp.factorial(k) * u(y, k, p)


def hk_integral(k, y, p):
    f = lambda s: (2 * mp.cosh(y) - 2 * mp.cos(s)) ** p * mp.cos(k * s)
    return (-1) ** k * mp.quad(f, mp.linspace(0, mp.pi, 9)) / mp.pi


# ---------------------------------------------------------------- B1
worst = 0
for (p, y) in [(mp.mpf(1), mp.mpf('0.3')), (mp.mpf('1.5'), mp.mpf('0.8')), (mp.mpf('2.25'), mp.mpf('0.05')),
               (mp.mpf(4), mp.mpf('1.7')), (mp.mpf('0.4'), mp.mpf('0.6')), (mp.mpf('6.7'), mp.mpf('2.2'))]:
    for k in range(0, 9):
        s1 = hk_series(k, y, p)
        s2 = hk_integral(k, y, p)
        worst = max(worst, abs(s1 - s2) / (abs(s2) + mp.mpf(10) ** -20))
check("B1a (hkseries) = integral (hk), 6 pairs (p,y) with p real in [0.4,6.7], k=0..8 (also k>p)",
      worst < mp.mpf(10) ** -25, "max rel. diff %s" % mp.nstr(worst, 3))
worst = 0
for p in [mp.mpf(1), mp.mpf('1.5'), mp.mpf('2.25'), mp.mpf(4), mp.mpf('6.7')]:
    for k in range(0, 9):
        closed = mp.gamma(2 * p + 1) * mp.rgamma(p + k + 1) * mp.rgamma(p - k + 1)
        # series at y=0: 2F1 at z=1 by Gauss
        val = (-1) ** k * mp.rf(-p, k) / mp.factorial(k) * mp.hyp2f1(-p, k - p, k + 1, 1)
        worst = max(worst, abs(closed - val))
        if k <= 3:   # integral with the endpoint singularity at psi=0 only for a few k (slow)
            f = lambda s: (2 - 2 * mp.cos(s)) ** p * mp.cos(k * s)
            integ = (-1) ** k * mp.quad(f, mp.linspace(0, mp.pi, 5)) / mp.pi
            worst = max(worst, abs(closed - integ))
check("B1b h_k(0) = Gamma(2p+1)/(Gamma(p+k+1)Gamma(p-k+1)), 5 real p, k=0..8",
      worst < mp.mpf(10) ** -25, "max abs diff %s" % mp.nstr(worst, 3))

# positivity of h_k for 0<=k<=p (and for k<p+1), sign pattern beyond
ok = True
for p in [mp.mpf(1), mp.mpf('1.5'), mp.mpf('2.25'), mp.mpf(4), mp.mpf('6.7'), mp.mpf('9.99')]:
    for y in [mp.mpf('0.01'), mp.mpf('0.4'), mp.mpf('1.3'), mp.mpf(5)]:
        for k in range(0, int(mp.floor(p)) + 1):
            ok &= hk_series(k, y, p) > 0
check("B1c h_k(y)>0 for integers 0<=k<=p, 6 values of p, 4 values of y", ok)

# ---------------------------------------------------------------- B2
worst = 0
okpos = True
for trial in range(12):
    p = mp.mpf(random.uniform(1, 9))
    kap = mp.mpf(random.uniform(0, 12))
    y = mp.mpf(random.uniform(0.05, 3))
    uu = lambda t: u(t, kap, p)
    res = mp.diff(uu, y, 2) - 2 * p * mp.coth(y) * mp.diff(uu, y) + (p ** 2 - kap ** 2) * uu(y)
    worst = max(worst, abs(res) / abs(uu(y)))
    okpos &= psi(y, kap, p) > 0
check("B2a u''-2p coth(y)u'+(p^2-kappa^2)u = 0, 12 random (p,kappa,y)", worst < mp.mpf(10) ** -30,
      "max rel. residual %s" % mp.nstr(worst, 3))
check("B2b psi>0 at these points", okpos)
worst = 0
for (p, kap) in [(mp.mpf(2), mp.mpf(0)), (mp.mpf('3.3'), mp.mpf('1.2')), (mp.mpf(5), mp.mpf(7))]:
    y = mp.mpf(12)
    worst = max(worst, abs(psi(y, kap, p) / (2 ** p * mp.e ** (-kap * y)) - 1) * mp.e ** (2 * y))
check("B2c (psiinf): |psi/(2^p e^{-kappa y}) - 1| e^{2y} bounded at y=12", worst < 100,
      "value %s" % mp.nstr(worst, 5))

# ---------------------------------------------------------------- B3
ok = True
minrel = mp.inf
samples = 0
for trial in range(30):
    p = mp.mpf(random.choice([1, 2, 3, 5, 8])) if trial % 3 == 0 else mp.mpf(random.uniform(1, 9))
    y = mp.mpf(random.uniform(0.05, 3.5))
    nu = mp.mpf(random.uniform(0.02, 1.6)) * p ** 2 if trial % 2 == 0 else mp.mpf(random.uniform(0.02, 3))
    for j in range(1, 7):
        d = mp.diff(lambda v: b(y, v, p), nu, j)
        val = (-1) ** j * d
        ok &= val > 0
        samples += 1
        # size of the derivative in natural units (to show that the sign is not rounding noise:
        # mp.diff at 50 digits is accurate to far better than 1e-20 in these units)
        minrel = min(minrel, val * nu ** j / (p + 1))
check("B3a (-1)^j d^j b/d nu^j > 0, j=1..6, 30 random (p,y,nu), p in [1,9] (integer and real)", ok,
      "%d derivative values, all with the claimed sign; smallest scaled value %s" % (samples, mp.nstr(minrel, 3)))
ok = True
worst = 0
for trial in range(20):
    p = mp.mpf(random.uniform(1, 9))
    y = mp.mpf(random.uniform(0.05, 3.5))
    worst = max(worst, abs(b(y, p ** 2, p)))
    ok &= b(y, mp.mpf(random.uniform(0, 0.999)) * p ** 2, p) > 0
    ok &= b(y, mp.mpf(0), p) > 0
    ok &= b(y, mp.mpf(random.uniform(1.001, 3)) * p ** 2, p) < 0
check("B3b b(y;p^2)=0, b>0 for 0<=nu<p^2 and b<0 for nu>p^2, 20 random (p,y)", ok and worst < mp.mpf(10) ** -40,
      "max |b(y;p^2)| = %s" % mp.nstr(worst, 3))

# ---------------------------------------------------------------- B4
worst = 0
for (p, y, nu) in [(mp.mpf(2), mp.mpf('0.7'), mp.mpf('1.3')), (mp.mpf('3.6'), mp.mpf('0.2'), mp.mpf(9)),
                   (mp.mpf(1), mp.mpf('1.5'), mp.mpf('0.25')), (mp.mpf(6), mp.mpf('1.1'), mp.mpf(30))]:
    chi = lambda v: p * mp.coth(y) - b(y, v, p)
    lhs = mp.diff(chi, nu)
    kap = mp.sqrt(nu)
    py = psi(y, kap, p)
    rhs = mp.quad(lambda v: (psi(v, kap, p) / py) ** 2, [y, y + 1, y + 3, y + 8, y + 20, y + 60, mp.inf])
    worst = max(worst, abs(lhs - rhs) / abs(lhs))
check("B4  (Qnu) d chi/d nu = int_y^infty (psi(v)/psi(y))^2 dv, 4 samples", worst < mp.mpf(10) ** -20,
      "max rel. diff %s" % mp.nstr(worst, 3))

# ---------------------------------------------------------------- B5
mp.mp.dps = 30


def f0(r, H, p):
    # H+1+r^2-2r cos s = [H+(1-r)^2] + 2r(1-cos s); the bracket is >= 0 for admissible r
    # (it is 0 at the ends of the gap; rounding may give -1e-31 there, so it is clamped)
    c0 = H + (1 - r) ** 2
    if c0 < 0:
        assert abs(c0) < mp.mpf(10) ** -25, "radius not admissible"
        c0 = mp.mpf(0)
    f = lambda s: (c0 + 4 * r * mp.sin(s / 2) ** 2) ** p
    return mp.quad(f, mp.linspace(0, mp.pi, 7)) / mp.pi


ok = True
count = 0
for H in [mp.mpf(0), mp.mpf('0.7'), mp.mpf(10), mp.mpf('-0.3'), mp.mpf('-0.9'), mp.mpf('-0.999')]:
    for p in [mp.mpf(1), mp.mpf('1.5'), mp.mpf('3.2'), mp.mpf(7)]:
        if H >= 0:
            rs = [mp.mpf(x) for x in ('0.02', '0.3', '0.8', '1', '1.01', '1.6', '4', '25')]
        else:
            h = mp.sqrt(-H)
            lo = [(1 - h) * mp.mpf(x) for x in ('0.05', '0.5', '0.9', '1')]
            hi = [(1 + h) * mp.mpf(x) for x in ('1', '1.1', '2', '10')]
            rs = lo + hi
        vals = [f0(r, H, p) for r in rs]
        for i in range(len(rs) - 1):
            ok &= vals[i + 1] > vals[i]
            ok &= vals[i + 1] / rs[i + 1] ** (2 * p) < vals[i] / rs[i] ** (2 * p)
            count += 1
check("B5  Lemma f0: f_0 increasing and r^{-2p} f_0 decreasing on the admissible set "
      "(H in {0,0.7,10,-0.3,-0.9,-0.999}, p in {1,1.5,3.2,7})", ok, "%d consecutive pairs" % count)

print()
if FAIL:
    print("FAILED:", FAIL)
    sys.exit(1)
print("all numerical checks of part b passed")
