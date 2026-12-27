#!/usr/bin/env python3
"""
R07-elementary, part 5.  Remark rem:threshold: the counterexample for m = 13, and the range 14 <= m <= 28.

 (1) EXACT: the left-hand side of Lemma lem:elementary at m=13, J=2, sigma_1=sigma_2=1/2, x=12/25;
     and at x=1/2, J=2, sigma_1=sigma_2=s_* for m = 1..15 (it equals (m-13)/(6(m+1)) for m >= 4).
 (2) NUMERICAL + EXACT: for every integer m = 1..28 the minimum of Phi = lhs/sigma over x and the
     extreme configurations (J = 2,3,4,10,50; k of the sigma_j at s_*, J-k at 1) and over random interior
     points (J = 2,3,4); the smallest value is recomputed in exact rational arithmetic.
 (3) EXACT certificate for every integer m = 12..40 (in particular 14..28):
       (i)  a^2 > 27/32, so that the bound of the case U<0 of the proof, sigma[a - 9x/2 + 6ax^2] > 0, holds
            (that part of the proof uses nothing else about m);
       (ii) E(x) > 0 on (0,1) by root counting (Sturm sequences):
              N_a = tE              = a-4x+4ax^2+3x^3-4ax^4                      on  t >= vartheta_m,
              N_b = t(vartheta+t)E  (polynomial of degree 6 in x)                on  t <  vartheta_m.
     The reduction "lhs >= sigma E if U >= 0" of the proof does not use m >= 29 either, and it is an
     equality for J=2, sigma_1=sigma_2=s_*; since lhs <= a sigma + x sigma U - 2xDq always, the lemma is
     FALSE for a given m as soon as E <= 0 somewhere.  So for a^2 > 27/32:   lemma true  <=>  E > 0 on (0,1).
 (4) EXACT: the real threshold m_0 (double root of N_a), and a NUMERICAL scan of min E for real m.
 (5) EXACT: the ingredients of an argument (given in the report) which proves the inequality for every
     real m >= 14: a root count for 15(1-x)P - R on [0,5/6], and an estimate for t < vartheta_m which is
     valid for real m >= 13 (identities by computer algebra, the chain at 4000 rational points).

Run:  python3 code/referee/R07-elementary_5_threshold.py
"""
import os
import sys
from fractions import Fraction as Fr
from math import isqrt
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np
import sympy as sp

rng = np.random.default_rng(13)
ok = True


def lhs_exact(m, x, sig):
    m = Fr(m); x = Fr(x)
    a = m / (m + 1); t = 1 - x * x
    th = (8 * m + 4) / (3 * m * m)
    ss = max(Fr(1, 2), th / (th + t))
    assert all(ss <= s <= 1 for s in sig), "not admissible"
    sigma = sum(sig)
    D = (1 - a * x) / t
    U = 2 * a * x - 1 + 2 * x * x * D * sigma
    mu = sum(s * (1 + t - s) / (1 - x * x * s) for s in sig)
    q = sum(s * (2 - s) for s in sig)
    return a * sigma + x * min(sigma * U, mu * U) - 2 * x * D * q, U, ss, sigma


print("(1) the counterexample of Remark rem:threshold, EXACT")
F, U, ss, sigma = lhs_exact(13, Fr(12, 25), [Fr(1, 2), Fr(1, 2)])
th13 = Fr(8 * 13 + 4, 3 * 169)
t13 = 1 - Fr(12, 25) ** 2
print("    m=13: a=13/14, vartheta_13=%s, t=%s, vartheta/(vartheta+t)=%s < 1/2, so s_*=%s and sigma_j=1/2 is admissible"
      % (th13, t13, th13 / (th13 + t13), ss))
print("    U = %s = %.6f >= 0,  left-hand side = %s = %.9f" % (U, float(U), F, float(F)))
if not (F < 0 and ss == Fr(1, 2)):
    ok = False
    print("    THE COUNTEREXAMPLE IS NOT CONFIRMED")
else:
    print("    confirmed: the left-hand side is negative")
xs13 = sp.Symbol('x')
a13 = sp.Rational(13, 14)
Na13 = sp.Poly(a13 - 4 * xs13 + 4 * a13 * xs13 ** 2 + 3 * xs13 ** 3 - 4 * a13 * xs13 ** 4, xs13)
r13 = [r for r in sp.real_roots(Na13) if 0 < r < 1]
print("    for m=13, J=2, sigma_1=sigma_2=1/2: tE = N_a(x) < 0 exactly for x in (%.6f, %s) (U > 0 there: %s)"
      % (float(r13[0]), r13[1], all(lhs_exact(13, Fr(z), [Fr(1, 2)] * 2)[1] > 0 for z in (Fr(4619, 10000), Fr(12, 25), Fr(1, 2)))))

print("    the point x = 1/2, J = 2, sigma_1 = sigma_2 = s_* for m = 1..15 (EXACT):")
for m in range(1, 16):
    th = Fr(8 * m + 4, 3 * m * m)
    s_half = max(Fr(1, 2), th / (th + Fr(3, 4)))
    Fh, Uh, ssh, sgh = lhs_exact(m, Fr(1, 2), [s_half, s_half])
    formula = Fr(m - 13, 6 * (m + 1))
    note = ""
    if m >= 4:
        note = "  = (m-13)/(6(m+1)): %s" % (Fh == formula)
        if Fh != formula or s_half != Fr(1, 2):
            ok = False
    if (m <= 12 and not Fh < 0) or (m == 13 and Fh != 0) or (m >= 14 and not Fh > 0):
        ok = False
    print("      m=%2d: s_* = %-8s lhs = %-14s (%+.6f), U = %+.4f%s" % (m, s_half, Fh, float(Fh), float(Uh), note))


def phi_float(m, x, k, J):
    a = m / (m + 1.0)
    t = 1.0 - x * x
    th = (8.0 * m + 4.0) / (3.0 * m * m)
    s = np.maximum(0.5, th / (th + t))
    sigma = k * s + (J - k)
    D = (1.0 - a * x) / t
    U = 2 * a * x - 1 + 2 * x * x * D * sigma
    mu = k * s * (1 + t - s) / (1 - x * x * s) + (J - k)
    q = k * s * (2 - s) + (J - k)
    return (a * sigma + x * np.minimum(sigma * U, mu * U) - 2 * x * D * q) / sigma


def phi_random(m, J, n):
    a = m / (m + 1.0)
    th = (8.0 * m + 4.0) / (3.0 * m * m)
    x = np.concatenate([rng.uniform(1e-6, 1 - 1e-6, n // 2), rng.uniform(0.3, 0.7, n - n // 2)])
    t = 1 - x * x
    s0 = np.maximum(0.5, th / (th + t))
    u = rng.uniform(0, 1, (n, J)) ** 3
    S = s0[:, None] + u * (1 - s0[:, None])
    sigma = S.sum(axis=1)
    mu = (S * (1 + t[:, None] - S) / (1 - (x * x)[:, None] * S)).sum(axis=1)
    q = (S * (2 - S)).sum(axis=1)
    D = (1 - a * x) / t
    U = 2 * a * x - 1 + 2 * x * x * D * sigma
    return float(((a * sigma + x * np.minimum(sigma * U, mu * U) - 2 * x * D * q) / sigma).min())


print()
print("(2) minimum of Phi = lhs/sigma for m = 1..28 (NUMERICAL search; the smallest value recomputed EXACTLY)")
print("    %3s  %-14s %-4s %-4s %-10s %-14s %-16s %s" % ("m", "min (extreme)", "J", "k", "x", "min (random)", "exact at x_rat", "verdict"))
xs = np.unique(np.concatenate([np.linspace(1e-9, 1 - 1e-9, 40001), np.logspace(-12, -1, 2001),
                               1 - np.logspace(-12, -1, 4001), np.linspace(0.3, 0.7, 8001)]))
no_counterexample = []
for m in range(1, 29):
    best = None
    for J in (2, 3, 4, 10, 50):
        for k in range(J + 1):
            v = phi_float(m, xs, k, J)
            i = int(np.argmin(v))
            if best is None or v[i] < best[0]:
                best = (float(v[i]), J, k, float(xs[i]))
    rmin = min(phi_random(m, J, 20000) for J in (2, 3, 4))
    v0, J, k, x0 = best
    xr = Fr(x0).limit_denominator(1000)
    th = Fr(8 * m + 4, 3 * m * m)
    ssr = max(Fr(1, 2), th / (th + 1 - xr * xr))
    Fe, Ue, sse, sig = lhs_exact(m, xr, [ssr] * k + [Fr(1)] * (J - k))
    found = min(v0, rmin, float(Fe / sig))
    verdict = "COUNTEREXAMPLE (lhs = %s at x = %s, J=%d, sigma_j=%s)" % (Fe, xr, J, ssr) if Fe <= 0 else (
        "no counterexample found" if found > 0 else "negative float value, exact value positive")
    if found > 0:
        no_counterexample.append(m)
    print("    %3d  %-14.10f %-4d %-4d %-10.6f %-14.10f %-16.10f %s" % (m, v0, J, k, x0, rmin, float(Fe / sig), verdict))
print("    integers m <= 28 without a counterexample:", no_counterexample)
if no_counterexample != list(range(14, 29)):
    ok = False
    print("    THIS IS NOT THE SET 14..28 OF THE REMARK")

print()
print("(3) EXACT certificate: a^2 > 27/32 and E > 0 on (0,1), by root counting, for m = 12..40")
X = sp.Symbol('x')
T = 1 - X ** 2
proved = []
for m in range(12, 41):
    a = sp.Rational(m, m + 1)
    th = sp.Rational(8 * m + 4, 3 * m * m)
    c1 = a ** 2 > sp.Rational(27, 32)
    Ea = a * (1 + 2 * X ** 2) - X - 2 * X * (1 - a * X) / T * (2 - sp.Rational(1, 2) * (1 + 2 * X ** 2))
    Eb = a * (1 + 2 * X ** 2) - X - 2 * X * (1 - a * X) / T * (2 - th / (th + T) * (1 + 2 * X ** 2))
    Na = sp.Poly(sp.cancel(Ea * T), X)
    Nb = sp.Poly(sp.cancel(Eb * T * (th + T)), X)
    assert sp.expand(Na.as_expr() - (a - 4 * X + 4 * a * X ** 2 + 3 * X ** 3 - 4 * a * X ** 4)) == 0
    assert Nb.degree() == 6
    # rational bounds x_- <= sqrt(1-vartheta_m) < x_+
    v = 1 - Fr(8 * m + 4, 3 * m * m)
    den = 10 ** 12
    n0 = isqrt(v.numerator * den * den // v.denominator)
    xm, xp = Fr(n0, den), Fr(n0 + 1, den)
    assert xm * xm <= v < xp * xp
    xm_s, xp_s = sp.Rational(xm.numerator, xm.denominator), sp.Rational(xp.numerator, xp.denominator)
    ra = Na.count_roots(0, xp_s)            # roots in the closed interval [0, x_+]
    rb = Nb.count_roots(xm_s, 1)            # roots in the closed interval [x_-, 1]
    c2 = (ra == 0 and Na.eval(0) > 0)
    c3 = (rb == 0 and Nb.eval(1) > 0 and Nb.eval(1) == 2 * (1 - a) * th)
    good = bool(c1 and c2 and c3)
    if good:
        proved.append(m)
    print("    m=%2d: a^2>27/32: %-5s  roots of N_a in [0,x_+]: %d  roots of N_b in [x_-,1]: %d   ->  %s" % (
        m, bool(c1), ra, rb, "inequality of the lemma PROVED for this m" if good else
        ("E has a zero: inequality FALSE" if (ra > 0 or rb > 0) else "not decided by this test")))
print("    proved for the integers:", proved)
if proved != list(range(14, 41)):
    ok = False
    print("    UNEXPECTED SET")
print("    second method (numerical roots with 40 digits, m = 14..28): real roots of N_a and N_b in (0,1), x_b = sqrt(1-vartheta_m)")
for m in range(14, 29):
    a = sp.Rational(m, m + 1)
    th = sp.Rational(8 * m + 4, 3 * m * m)
    Na = sp.Poly(a - 4 * X + 4 * a * X ** 2 + 3 * X ** 3 - 4 * a * X ** 4, X)
    Eb = a * (1 + 2 * X ** 2) - X - 2 * X * (1 - a * X) / T * (2 - th / (th + T) * (1 + 2 * X ** 2))
    Nb = sp.Poly(sp.cancel(Eb * T * (th + T)), X)
    xb = sp.N(sp.sqrt(1 - th), 40)
    ra = sorted(sp.re(z) for z in Na.nroots(n=40) if abs(sp.im(z)) < sp.Float(10) ** (-30) and 0 < sp.re(z) < 1)
    rb = sorted(sp.re(z) for z in Nb.nroots(n=40) if abs(sp.im(z)) < sp.Float(10) ** (-30) and 0 < sp.re(z) < 1)
    good = all(r > xb for r in ra) and all(r < xb for r in rb)
    if not good:
        ok = False
    print("      m=%2d: x_b = %.8f; roots of N_a in (0,1): %s (all > x_b: %s); roots of N_b in (0,1): %s (all < x_b: %s)" % (
        m, float(xb), ["%.8f" % float(r) for r in ra], all(r > xb for r in ra),
        ["%.8f" % float(r) for r in rb], all(r < xb for r in rb)))

print()
print("(4) the real threshold")
A = sp.Symbol('a')
NaA = sp.Poly(A - 4 * X + 4 * A * X ** 2 + 3 * X ** 3 - 4 * A * X ** 4, X)
disc = sp.factor(sp.discriminant(NaA.as_expr(), X))
print("    discriminant of N_a in x:", disc)
dpol = sp.Poly(sp.discriminant(NaA.as_expr(), X), A)
# N_a = a R(x) - x(4-3x^2), R = 1+4x^2-4x^4 > 0 on [0,1]:  N_a > 0  <=>  a > alpha(x) := x(4-3x^2)/R(x)
alpha = X * (4 - 3 * X ** 2) / (1 + 4 * X ** 2 - 4 * X ** 4)
assert sp.simplify(NaA.as_expr() - (A * (1 + 4 * X ** 2 - 4 * X ** 4) - X * (4 - 3 * X ** 2))) == 0
num = sp.Poly(sp.numer(sp.together(sp.diff(alpha, X))), X)
crit = [r for r in sp.real_roots(num) if 0 < r < 1]
print("    alpha(x) = x(4-3x^2)/(1+4x^2-4x^4);  N_a > 0 <=> a > alpha(x);  alpha(1) = 1 (zero of N_a next to x = 1, outside t >= vartheta_m)")
print("    critical points of alpha in (0,1): %s,  values of alpha there: %s" % (
    [sp.N(r, 15) for r in crit], [sp.N(alpha.subs(X, r), 20) for r in crit]))
cands = [r for r in sp.real_roots(dpol) if sp.Rational(9, 10) < r < 1]
for r in cands:
    a0 = sp.N(r, 30)
    m0 = a0 / (1 - a0)
    print("    root of the discriminant in (0.9,1): a_0 = %s,  m_0 = a_0/(1-a_0) = %s" % (sp.N(a0, 20), sp.N(m0, 20)))
a0 = sp.N(cands[0], 30)
x0 = min(crit, key=lambda r: abs(sp.N(alpha.subs(X, r), 30) - a0))
print("    the local maximum of alpha at x_0 = %s equals a_0: difference %s" % (sp.N(x0, 15), sp.N(alpha.subs(X, x0) - a0, 5)))
print("    alpha(1/2) = %s  (= 13/14: for m = 13 the polynomial N_a vanishes at x = 1/2)" % alpha.subs(X, sp.Rational(1, 2)))
print("    so, for a^2 > 27/32: E > 0 on {t >= vartheta_m}  <=>  a > a_0  <=>  m > m_0 = %s  (as long as the zero of N_a next to 1 stays in t < vartheta_m)" % sp.N(a0 / (1 - a0), 12))


def E_float(m, x):
    a = m / (m + 1.0)
    t = 1.0 - x * x
    th = (8.0 * m + 4.0) / (3.0 * m * m)
    s = np.maximum(0.5, th / (th + t))
    return a * (1 + 2 * x * x) - x - 2 * x * (1 - a * x) / t * (2 - s * (1 + 2 * x * x))


xe = np.unique(np.concatenate([np.linspace(1e-7, 1 - 1e-7, 200001), 1 - np.logspace(-12, -1, 4001)]))
print("    NUMERICAL scan of min_x E for real m (double precision, 2*10^5 values of x):")
prev = None
mono = True
for mm in [12.0, 13.0, 13.05, 13.1, 13.11, 13.12, 13.13, 13.15, 13.2, 13.5, 14.0, 20.0, 28.0, 29.0]:
    e = E_float(mm, xe)
    i = int(np.argmin(e))
    print("      m = %-6s min E = %+.8f at x = %.6f" % (mm, e[i], xe[i]))
    if prev is not None and e[i] <= prev:
        mono = False
    prev = e[i]
print("    min_x E increasing along this list:", mono)
mgrid = np.linspace(13.0, 30.0, 1701)
mins = np.array([E_float(mm, xe).min() for mm in mgrid])
first_pos = mgrid[np.argmax(mins > 0)]
print("    on the grid m = 13.00, 13.01, ..., 30.00: min_x E > 0 for all m >= %.2f; increasing in m: %s"
      % (first_pos, bool(np.all(np.diff(mins) > 0))))
# region (b) alone
minb = np.inf
for mm in np.concatenate([np.linspace(13.0, 30.0, 341), np.logspace(np.log10(30), 7, 400)]):
    th = (8.0 * mm + 4.0) / (3.0 * mm * mm)
    if th >= 1:
        continue
    xb = np.sqrt(np.clip(1 - th * np.concatenate([np.linspace(1e-9, 1, 4001)[:-1], np.logspace(-12, -3, 200)]), 0, None))
    xb = xb[(xb > 0) & (xb < 1)]
    minb = min(minb, float(E_float(mm, xb).min()))
print("    region (b) (t < vartheta_m) alone, real m in [13, 10^7]: min E = %.6f  (the proof shows E > 7/60 = %.6f for m >= 29)"
      % (minb, 7 / 60))

print()
print("(5) an argument for all real m >= 14 (not claimed in the paper; see the report): EXACT checks of its ingredients")
# (5a) region t >= vartheta_m, x <= 5/6:  tE = (1-x)P - delta R >= (1-x)P - R/15 for delta <= 1/15, since R >= 1 > 0
Pp = 1 - 3 * X + X ** 2 + 4 * X ** 3
Rr = 1 + 4 * X ** 2 - 4 * X ** 4
pol15 = sp.Poly(15 * (1 - X) * Pp - Rr, X)
c5a = (pol15.count_roots(0, sp.Rational(5, 6)) == 0 and pol15.eval(0) > 0)
print("    (5a) 15(1-x)P - R has no zero in [0,5/6] and is positive at 0: %s   (so tE > 0 for 0 < x <= 5/6 and every real m >= 14)" % c5a)
pol14 = sp.Poly(14 * (1 - X) * Pp - Rr, X)
print("         for comparison, 14(1-x)P - R (m = 13) has %d zeros in [0,5/6]: %s" % (
    pol14.count_roots(0, sp.Rational(5, 6)), [str(sp.nsimplify(r)) if r.is_rational else "%.6f" % float(r) for r in sp.real_roots(pol14) if 0 < r < sp.Rational(5, 6)]))
# (5b) region t < vartheta_m, real m >= 13:  E > 9/8 - 15/4 vartheta - 3 delta + 2 delta vartheta >= 1059/9464
w_, c_, th_, de_ = sp.symbols('w c vartheta delta', positive=True)
h = (1 + sp.Rational(3, 4) / w_) * (c_ * w_ - 1) / (1 + w_)              # c = 2(1+vartheta)
dh = sp.together(sp.diff(h, w_))
c5b1 = sp.simplify(dh - ((4 * c_ + 16) * w_ ** 2 + 24 * w_ + 12) / (16 * w_ ** 2 * (1 + w_) ** 2)) == 0
c5b2 = sp.simplify(h.subs({w_: 1, c_: 2 * (1 + th_)}) - sp.Rational(7, 8) * (1 + 2 * th_)) == 0
c5b3 = sp.expand((1 - de_) * (3 - 2 * th_) - 1 - sp.Rational(7, 8) * (1 + 2 * th_)
                 - (sp.Rational(9, 8) - sp.Rational(15, 4) * th_ - 3 * de_ + 2 * de_ * th_)) == 0
c5b4 = sp.Rational(9, 8) - sp.Rational(15, 4) * sp.Rational(36, 169) - sp.Rational(3, 14) == sp.Rational(1059, 9464)
print("    (5b) d/dw[(1+3/(4w))(cw-1)/(1+w)] = ((4c+16)w^2+24w+12)/(16w^2(1+w)^2) > 0: %s;  value at w=1 is 7/8(1+2 vartheta): %s" % (c5b1, c5b2))
print("         a(3-2 vartheta)-1-7/8(1+2 vartheta) = 9/8-15/4 vartheta-3 delta+2 delta vartheta: %s;  9/8-15/4*36/169-3/14 = 1059/9464: %s" % (c5b3, c5b4))
import random
random.seed(5)
bad = 0
npts = 0
for _ in range(4000):
    mm = Fr(random.randint(13 * 10 ** 4, 40 * 10 ** 4), 10 ** 4) if random.random() < 0.8 else Fr(random.randint(13, 10 ** 5))
    aa = mm / (mm + 1); dd = 1 - aa; thh = (8 * mm + 4) / (3 * mm * mm)
    ww = Fr(random.randint(1, 10 ** 6 - 1), 10 ** 6) if random.random() < 0.8 else random.choice([Fr(1, 10 ** 9), 1 - Fr(1, 10 ** 9), Fr(5, 11), Fr(1, 2)])
    tt = ww * thh
    # x with x^2 = 1 - t need not be rational: take a rational x and recompute t, w from it
    xx = Fr(isqrt((1 - tt).numerator * 10 ** 24 // (1 - tt).denominator), 10 ** 12)
    tt = 1 - xx * xx
    if not (0 < tt < thh and 0 < xx < 1):
        continue
    ww = tt / thh
    sst = thh / (thh + tt)
    Dd = (1 - aa * xx) / tt
    B = 2 - sst * (1 + 2 * xx * xx)
    Ee = aa * (1 + 2 * xx * xx) - xx - 2 * xx * Dd * B
    K1 = aa * (3 - 2 * thh) - 1
    good = (B == (2 * ww * (1 + thh) - 1) / (1 + ww)) and (aa * (1 + 2 * xx * xx) - xx > K1 > 0)
    if B <= 0:
        good = good and (Ee >= aa * (1 + 2 * xx * xx) - xx)
    else:
        good = good and (2 * xx * Dd < 1 + 2 * dd / (ww * thh) < 1 + Fr(3, 4) / ww)
        good = good and ((1 + Fr(3, 4) / ww) * B <= Fr(7, 8) * (1 + 2 * thh))
        good = good and (Ee > K1 - Fr(7, 8) * (1 + 2 * thh) == Fr(9, 8) - Fr(15, 4) * thh - 3 * dd + 2 * dd * thh >= Fr(1059, 9464))
    good = good and Ee > Fr(1059, 9464)
    npts += 1
    if not good:
        bad += 1
print("         the chain of (5b) tested in exact arithmetic at %d rational points (real m in [13,40] and integers up to 10^5): failures %d" % (npts, bad))
if not (c5a and c5b1 and c5b2 and c5b3 and c5b4 and bad == 0 and npts > 3000):
    ok = False
# (5c) the estimates of the paper, as written, still close for m = 28 (delta = 1/29, a = 28/29)
d28 = Fr(1, 29); a28 = Fr(28, 29); th28 = Fr(8 * 28 + 4, 3 * 28 * 28)
c5c = (Fr(128, 1715) - 2 * d28 > 0 and Fr(53, 750) - 2 * d28 == Fr(37, 21750) and th28 == Fr(19, 196) < Fr(1, 10)
       and Fr(14, 5) * a28 - 1 == Fr(247, 145) and Fr(247, 145) - Fr(53, 20) * Fr(3, 5) == Fr(329, 2900) > 0
       and Fr(81, 4) < 24 * a28 * a28)
print("    (5c) with delta = 1/29: 128/1715 - 2 delta > 0, 53/750 - 2 delta = 37/21750, vartheta_28 = 19/196 < 1/10,")
print("         14a/5 - 1 - (53/20)(3/5) = 329/2900 > 0, 81/4 < 24a^2: %s   (the written proof also covers m = 28)" % c5c)
if not c5c:
    ok = False

print()
print("ALL CHECKS AS EXPECTED" if ok else "SOME CHECK DID NOT GIVE THE EXPECTED RESULT")
sys.exit(0 if ok else 1)
