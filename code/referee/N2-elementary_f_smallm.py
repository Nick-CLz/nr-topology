#!/usr/bin/env python3
"""N2-elementary, part (f) and an independent exact certificate for step 8.

Part 1.  Independent certificate, integer m (exact, Sturm sequences via sympy Poly.count_roots).
  By the two reductions of the hand proof (verified in N2-elementary_c_exact.py):
     U >= 0:  LHS >= sigma * G(x; s_min(x)),   G(x; s) = a(1+2x^2) - x - 2xD[2 - s(1+2x^2)]   (increasing in s),
     U <  0:  LHS >= sigma * (a - (9/2)x + 6ax^2)                                             (> 0 iff m >= 12).
  So for m >= 12 the inequality of step 8 follows from  G(x; s_min(x)) > 0 on (0,1).  Since G is increasing in s and
  s_min >= 1/2, s_min >= theta/(theta+t), it suffices that for some rational r in (0,1)
     N1(x) := t G(x; 1/2)                         > 0 on [0, r]      (polynomial of degree 4),
     N2(x) := t (theta + t) G(x; theta/(theta+t)) > 0 on [r, 1]      (polynomial of degree 6),
  and this is decided exactly.  This does not use the intervals and constants of the hand proof.
  Conversely, where the configuration J = 2, s = (s_min, s_min) has U >= 0, LHS = sigma G exactly, so a point with
  G <= 0 and U >= 0 is a counterexample; such points are exhibited (exactly) for m <= 13.
Part 2.  Exact enclosure of the infimum of LHS/sigma for m = 29.
Part 3.  The hand proof of the note for m < 29: which line holds for which m (exact).
"""
import sympy as sp
from fractions import Fraction as Fr

x = sp.Symbol('x')

def polys(m):
    m = sp.Rational(m)
    a = m/(m + 1); th = (8*m + 4)/(3*m**2)
    t = 1 - x**2
    N1 = sp.expand(sp.cancel(t*(a*(1 + 2*x**2) - x) - 2*x*(1 - a*x)*(2 - sp.Rational(1, 2)*(1 + 2*x**2))))
    # G(x; s) * t * (th + t) with s = th/(th+t)
    N2 = sp.expand(sp.cancel((th + t)*t*(a*(1 + 2*x**2) - x) - 2*x*(1 - a*x)*(2*(th + t) - th*(1 + 2*x**2))))
    return sp.Poly(N1, x), sp.Poly(N2, x), a, th

def rational_near_sqrt(val, den=10**6):
    """a rational within 1/den of sqrt(val), val a positive rational < 1"""
    return sp.Rational(int(sp.floor(sp.sqrt(val)*den)), den)

def certificate(m, kappa=0):
    """True if G(x; s_min) > kappa on (0,1), proved by root counting; returns (ok, r)."""
    P1, P2, a, th = polys(m)
    t = 1 - x**2
    if kappa:
        P1 = sp.Poly(P1.as_expr() - kappa*t, x)
        P2 = sp.Poly(P2.as_expr() - kappa*t*(th + t), x)
    if th >= 1:
        return False, None
    r = rational_near_sqrt(1 - th)
    ok1 = (P1.count_roots(0, r) == 0) and P1.eval(0) > 0
    ok2 = (P2.count_roots(r, 1) == 0) and P2.eval(1) > 0
    return bool(ok1 and ok2), r

print('== Part 1: exact certificate  G(x; s_min(x)) > 0 on (0,1)  for integer m ==')
good = []; bad = []
for m in range(2, 401):
    ok, r = certificate(m)
    (good if ok else bad).append(m)
print('  certificate succeeds for m in', (good[0], good[-1]) if good else None, 'except', [m for m in range(good[0], 401) if m not in good])
print('  certificate fails for m =', bad)
for m in (10**3, 10**4, 10**6, 12345678):
    print(f'  m = {m}: certificate', certificate(m)[0])

# exact counterexamples for m <= 13 (J = 2, s = (1/2,1/2); the point must be admissible: t >= theta, i.e. s_min = 1/2)
def exact_lhs(m, xx, s):
    a = Fr(m, m + 1); t = 1 - xx*xx; D = (1 - a*xx)/t
    sigma = sum(s); q = sum(v*(2 - v) for v in s)
    mustar = sum(v*(1 + t - v)/(1 - xx*xx*v) for v in s)
    U = 2*a*xx - 1 + 2*xx*xx*D*sigma
    return a*sigma + xx*min(sigma*U, mustar*U) - 2*xx*D*q, U

print('  explicit points with LHS < 0 (J = 2, s = (s_min, s_min)), exact:')
cex = {}
for m in range(2, 15):
    th = Fr(8*m + 4, 3*m*m)
    found = None
    for k in range(1, 400):
        xx = Fr(k, 400); t = 1 - xx*xx
        smin = max(Fr(1, 2), th/(th + t))
        val, U = exact_lhs(m, xx, [smin, smin])
        if val < 0 and (found is None or val < found[0]):
            found = (val, xx, U, smin)
    cex[m] = found
    if found:
        print(f'    m = {m:2d}: x = {found[1]}, s_min = {float(found[3]):.4f}, U = {float(found[2]):+.4f}, LHS = {float(found[0]):+.6f}')
    else:
        print(f'    m = {m:2d}: no negative value on the grid k/400')

print('== Part 2: enclosure of inf LHS/sigma for m = 29 (exact) ==')
ok, r = certificate(29, sp.Rational(807, 10000))
print('  G(x; s_min) > 0.0807 on (0,1):', ok)
# U < 0 branch: LHS/sigma >= a - 27/(32a) = 653/6960 > 0.0807
print('  U < 0 branch: LHS/sigma >= a - 27/(32a) =', Fr(29, 30) - Fr(27, 32)/Fr(29, 30), '>', Fr(807, 10000),
      ':', Fr(29, 30) - Fr(27, 32)/Fr(29, 30) > Fr(807, 10000))
xx = Fr(4552368, 10**7)
val, U = exact_lhs(29, xx, [Fr(1, 2), Fr(1, 2)])
print(f'  at x = {xx}, s = (1/2,1/2), J = 2: U = {float(U):+.6f} (>= 0), LHS/sigma = {float(val):.12f} < 0.08075: {val < Fr(8075, 100000)}')
print('  => 0.0807 < inf LHS/sigma < 0.08075 for m = 29')
allk = all(certificate(mm, sp.Rational(807, 10000))[0] for mm in range(29, 401))
print('  G(x; s_min) > 0.0807 on (0,1) for every integer 29 <= m <= 400 (exact):', allk)
print('  (U < 0 branch: a - 27/(32a) is increasing in a, so >= 653/6960 > 0.0807 for m >= 29)')
prev = None; mono = True
for m in list(range(29, 200)):
    P1, P2, a, th = polys(m)
    # minimum of G(x;1/2) = N1/t on a rational grid (numerical, only to display monotonicity in m)
    vals = [(float(P1.eval(sp.Rational(k, 2000)))/(1 - (k/2000.0)**2), k) for k in range(700, 1100)]
    mn = min(vals)
    if prev is not None and mn[0] < prev: mono = False
    prev = mn[0]
print('  min over the grid of G(x;1/2) is increasing in m for 29 <= m < 200:', mono,
      ' (exact reason: t G(x;1/2) = (1-x)c - delta u, u > 0, is decreasing in delta)')

print('== Part 3: the hand proof of the note, line by line, for smaller m (exact) ==')
print('  m | U<0: 24a^2>81/4 | [0,3/5]: 128/1715>2delta | [3/5,5/6]: 53/750>2delta | theta_m<1/10 | 2.8a-1>1.59 | 2.8a-1>=1.706 | 2delta<=1/15')
first_ok = None
for m in range(34, 9, -1):
    a = Fr(m, m + 1); dl = Fr(1, m + 1); th = Fr(8*m + 4, 3*m*m)
    c1 = 24*a*a > Fr(81, 4)
    c2 = Fr(128, 1715) > 2*dl
    c3 = Fr(53, 750) > 2*dl
    c4 = th < Fr(1, 10)
    c5 = Fr(28, 10)*a - 1 > Fr(159, 100)
    c6 = Fr(28, 10)*a - 1 >= Fr(1706, 1000)
    c7 = 2*dl <= Fr(1, 15)
    allok = c1 and c2 and c3 and c4 and c5
    print(f'  {m:2d} | {str(c1):5s} | {str(c2):5s} ({float(Fr(128,1715)-2*dl):+.5f}) | {str(c3):5s} ({float(Fr(53,750)-2*dl):+.5f}) |'
          f' {str(c4):5s} ({float(th):.5f}) | {str(c5):5s} | {str(c6):5s} | {str(c7):5s} |'
          f' argument works: {allok}; literal constants valid: {allok and c6 and c7}')
print('  ([5/6,1) with t >= theta_m needs nothing about m; the covering [0,5/6] subset {t >= theta_m} needs theta_m <= 11/36)')
