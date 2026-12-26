#!/usr/bin/env python3
"""N2-elementary, part (c): step 8 of notes/NEGATIVE-SHIFTS-handoff.md, line by line, exact.

Every line of the hand proof is turned into either a polynomial identity (sympy, exact) or an inequality between
rational numbers / polynomials that is decided exactly.  Statements "for every m >= 29" are proved for REAL m >= 29 by
writing m = 29 + p and checking that a polynomial in p has only nonnegative coefficients (and a positive constant term),
or by an explicit monotonicity.  No floating point is used for any decision.

Notation: a = m/(m+1) = 1 - delta, delta = 1/(m+1), t = 1 - x^2, D = (1 - a x)/t, theta = theta_m = (8m+4)/(3m^2),
          s_j = sigma_j in [s_min, 1], s_min = max(1/2, theta/(theta + t)), sigma = sum s_j, J >= 2,
          U = 2ax - 1 + 2x^2 D sigma, q = sum s_j(2 - s_j), mu* = sum s_j(1 + t - s_j)/(1 - x^2 s_j),
          LHS = a sigma + x min(sigma U, mu* U) - 2 x D q.
"""
import sympy as sp
from fractions import Fraction as Fr

x, s, a, dl, m, p, X, T, th = sp.symbols('x s a delta m p X T theta', real=True)
t = 1 - x**2
checks = []

def record(name, ok, info=''):
    checks.append((name, bool(ok)))
    print(('  ok   ' if ok else '  FAIL ') + name + (('   [' + info + ']') if info else ''))

def nonneg_coeffs(expr, var, strict_const=True):
    """True if expr is a polynomial in var with all coefficients >= 0 (and constant term > 0 if strict_const)."""
    P = sp.Poly(sp.expand(expr), var)
    cs = P.all_coeffs()
    ok = all(c >= 0 for c in cs)
    if strict_const:
        ok = ok and cs[-1] > 0
    return ok, cs

print('== Case U < 0 ==')
# (1) per factor: (3/2) s - s(1+t-s)/(1-x^2 s) = s [ (2s-1) + x^2 (2-3s) ] / (2 (1 - x^2 s))
expr = sp.Rational(3, 2)*s - s*(1 + t - s)/(1 - x**2*s)
num = sp.simplify(expr*2*(1 - x**2*s)/s)
record('mu*: (3/2)s - s(1+t-s)/(1-x^2 s) = s[(2s-1) + x^2(2-3s)]/(2(1-x^2 s))',
       sp.expand(num - ((2*s - 1) + x**2*(2 - 3*s))) == 0)
# the numerator is affine in X = x^2 in [0,1]: value 2s-1 >= 0 at X=0 and 1-s >= 0 at X=1  (1/2 <= s <= 1)
N = (2*s - 1) + X*(2 - 3*s)
record('  numerator affine in x^2; equals 2s-1 at x^2=0 and 1-s at x^2=1 (both >= 0 for 1/2 <= s <= 1)',
       sp.expand(N.subs(X, 0) - (2*s - 1)) == 0 and sp.expand(N.subs(X, 1) - (1 - s)) == 0)
# (2) per factor: (3/2) s - s(2-s) = s (s - 1/2)
record('q: (3/2)s - s(2-s) = s(s - 1/2) >= 0', sp.expand(sp.Rational(3, 2)*s - s*(2 - s) - s*(s - sp.Rational(1, 2))) == 0)
# (3) mu* >= sigma per factor (so that min(sigma U, mu* U) = mu* U when U < 0)
record('mu* >= sigma: s(1+t-s)/(1-x^2 s) - s = t s(1-s)/(1-x^2 s)',
       sp.simplify(s*(1 + t - s)/(1 - x**2*s) - s - t*s*(1 - s)/(1 - x**2*s)) == 0)
# (4) |U| <= 1 - 2ax - 2x^2 D  when sigma >= 1:  U - (2ax - 1 + 2x^2 D) = 2 x^2 D (sigma - 1)
sg, Dd = sp.symbols('sigma D', positive=True)
Uexp = 2*a*x - 1 + 2*x**2*Dd*sg
record('U - (2ax - 1 + 2x^2 D) = 2x^2 D (sigma - 1) >= 0 for sigma >= 1 (sigma >= J/2 >= 1)',
       sp.expand(Uexp - (2*a*x - 1 + 2*x**2*Dd) - 2*x**2*Dd*(sg - 1)) == 0)
# (5) simplification with t D = 1 - a x
Dx = (1 - a*x)/t
lhs5 = a - sp.Rational(3, 2)*x*(1 - 2*a*x - 2*x**2*Dx) - 3*x*Dx
record('a - (3/2)x(1 - 2ax - 2x^2 D) - 3xD = a - (9/2)x + 6ax^2',
       sp.simplify(lhs5 - (a - sp.Rational(9, 2)*x + 6*a*x**2)) == 0)
# (6) positivity: discriminant (9/2)^2 - 24 a^2 < 0  <=>  24 a^2 > 81/4
#     24 m^2 * 4 - 81 (m+1)^2 > 0 for m >= 12:  m = 12 + p
e6 = sp.expand((96*m**2 - 81*(m + 1)**2).subs(m, 12 + p))
ok6, cs = nonneg_coeffs(e6, p)
record('24a^2 > 81/4 for every real m >= 12 (96m^2 - 81(m+1)^2 at m = 12+p has positive coefficients)', ok6, str(cs))
record('  and it fails at m = 11', 96*11**2 - 81*12**2 < 0, f'96*121 - 81*144 = {96*121 - 81*144}')
amin = sp.Rational(29, 30)
minval = sp.nsimplify(amin - sp.Rational(81, 96)/amin)
print(f'     min over x of a - (9/2)x + 6ax^2 = a - 27/(32a); at m = 29 it is {minval} = {float(minval):.6f}')

print('== Case U >= 0 ==')
# (7) LHS - sigma*G = 2xD [ sum s_j (s_j - smin) + x^2 sigma (sigma - 2 smin) ]   (J generic: checked for J = 2..5)
smin = sp.Symbol('smin', positive=True)
allok = True
for J in (2, 3, 4, 5):
    ss = sp.symbols('s1:%d' % (J + 1), positive=True)
    sig = sum(ss)
    q = sum(v*(2 - v) for v in ss)
    U = 2*a*x - 1 + 2*x**2*Dd*sig
    LHS = a*sig + x*sig*U - 2*x*Dd*q
    Gs = a*(1 + 2*x**2) - x - 2*x*Dd*(2 - smin*(1 + 2*x**2))
    diff = sp.expand(LHS - sig*Gs - 2*x*Dd*(sum(v*(v - smin) for v in ss) + x**2*sig*(sig - 2*smin)))
    allok &= (diff == 0)
    # the route of the note: first sum s_j^2 >= sigma^2/J
    LHS_cs = a*sig + x*sig*U - 2*x*Dd*(2*sig - sig**2/J)
    diff2 = sp.expand(LHS_cs - sig*Gs - 2*x*Dd*sig*((sig/J - smin) + x**2*(sig - 2*smin)))
    allok &= (diff2 == 0)
record('LHS - sigma G = 2xD[ sum s_j(s_j - smin) + x^2 sigma(sigma - 2 smin) ] >= 0 for J >= 2, s_j >= smin (J=2..5)', allok)
record('  route of the note: LHS >= LHS(with sum s_j^2 -> sigma^2/J) = sigma G + 2xD sigma[(sigma/J - smin) + x^2(sigma - 2smin)]', allok)

# (8) t G = (1-x) c(x) - delta u(x) at smin = 1/2
c = 1 - 3*x + x**2 + 4*x**3
u = 2 - (2*x**2 - 1)**2
aa = 1 - dl
Dxx = (1 - aa*x)/t
Ghalf = aa*(1 + 2*x**2) - x - 2*x*Dxx*(2 - sp.Rational(1, 2)*(1 + 2*x**2))
record('t G = (1-x) c(x) - delta u(x) for s_min = 1/2, c = 1-3x+x^2+4x^3, u = 2-(2x^2-1)^2',
       sp.simplify(t*Ghalf - ((1 - x)*c - dl*u)) == 0)
record('  u = 1 + 4x^2 - 4x^4', sp.expand(u - (1 + 4*x**2 - 4*x**4)) == 0)
# G is increasing in s_min (so G(s_min) >= G(1/2) always): dG/ds_min = 2xD(1+2x^2) > 0
Gs = a*(1 + 2*x**2) - x - 2*x*Dd*(2 - smin*(1 + 2*x**2))
record('  dG/ds_min = 2xD(1 + 2x^2) > 0', sp.expand(sp.diff(Gs, smin) - 2*x*Dd*(1 + 2*x**2)) == 0)

# (9) c >= 64/343: tangent lines of x^3 and x^2 at 3/7
r = sp.Rational(3, 7)
tan3 = 3*r**2*x - 2*r**3      # tangent of x^3 at r (x^3 - tan3 = (x-r)^2 (x+2r) >= 0 for x >= 0)
tan2 = 2*r*x - r**2           # tangent of x^2 at r (x^2 - tan2 = (x-r)^2)
record('x^3 - tangent = (x-3/7)^2 (x+6/7), x^2 - tangent = (x-3/7)^2',
       sp.expand(x**3 - tan3 - (x - r)**2*(x + 2*r)) == 0 and sp.expand(x**2 - tan2 - (x - r)**2) == 0)
lin = sp.expand(1 - 3*x + tan2 + 4*tan3)
record('1 - 3x + tan2 + 4 tan3 = 64/343 + (3/49) x', sp.expand(lin - (sp.Rational(64, 343) + sp.Rational(3, 49)*x)) == 0, str(lin))
record('c(x) = 64/343 + (3/49)x + (x-3/7)^2 (4x + 31/7)  (>= 64/343 for x >= 0)',
       sp.expand(c - (sp.Rational(64, 343) + sp.Rational(3, 49)*x + (x - r)**2*(4*x + sp.Rational(31, 7)))) == 0)
# (10) c increasing on [3/7, 1]
dc = sp.diff(c, x)
record("c'(3/7) = 3/49 > 0 and c'' = 24x + 2 > 0: c increasing on [3/7,1]",
       dc.subs(x, r) == sp.Rational(3, 49) and sp.expand(sp.diff(c, x, 2) - (24*x + 2)) == 0)
record('c(3/5) = 53/125', c.subs(x, sp.Rational(3, 5)) == sp.Rational(53, 125))
record('c(5/6) = 163/108', c.subs(x, sp.Rational(5, 6)) == sp.Rational(163, 108))
# (11) u <= 2 on [0,1]; u decreasing on [5/6,1]; u(5/6) = 599/324; u >= 1 on [0,1]
record('u = 2 - (2x^2-1)^2 <= 2;  u - 1 = 4x^2(1-x^2) >= 0 on [0,1]', sp.expand(u - 1 - 4*x**2*(1 - x**2)) == 0)
record("u' = -8x(2x^2-1) < 0 for x > 1/sqrt 2 (5/6 > 1/sqrt2 since 25/36 > 1/2); u(5/6) = 599/324",
       sp.expand(sp.diff(u, x) + 8*x*(2*x**2 - 1)) == 0 and u.subs(x, sp.Rational(5, 6)) == sp.Rational(599, 324)
       and sp.Rational(25, 36) > sp.Rational(1, 2))

# (12) the three intervals; delta <= 1/30 for m >= 29
d29 = Fr(1, 30)
v1 = Fr(64, 343)*Fr(2, 5) - 2*d29
record('[0,3/5]: (1-x)c - delta u >= (2/5)(64/343) - 2 delta >= 128/1715 - 1/15 > 0', v1 > 0, f'= {v1} = {float(v1):.6f}')
v2 = Fr(1, 6)*Fr(53, 125) - 2*d29
record('[3/5,5/6]: (1-x)c - delta u >= (1/6)(53/125) - 2 delta >= 53/750 - 1/15 = 1/250', v2 == Fr(1, 250), f'= {v2}')
# coverage: on [0,5/6], t >= 11/36 > theta_m, so s_min = 1/2 there
e = sp.expand((11*3*m**2 - 36*(8*m + 4)).subs(m, 29 + p))
okc, cs = nonneg_coeffs(e, p)
record('theta_m < 11/36 = t(5/6) for every real m >= 29 (so [0,5/6] lies in the region s_min = 1/2)', okc, str(cs))
# (13) [5/6,1) with t >= theta:  1 - x > t/2 >= theta/2 > (4/3) delta
record('t = (1-x)(1+x) < 2(1-x) for 0 <= x < 1', sp.expand(2*(1 - x) - t - (1 - x)**2) == 0, '2(1-x) - t = (1-x)^2')
thm = (8*m + 4)/(3*m**2)
dm = 1/(m + 1)
e13 = sp.together(thm/2 - sp.Rational(4, 3)*dm)
n13, d13 = sp.fraction(e13)
record('theta_m/2 - (4/3) delta = (12m+4)/(6m^2(m+1)) > 0 for every m > 0',
       sp.expand(n13*6*m**2*(m + 1) - (12*m + 4)*d13) == 0, str(sp.factor(e13)))
v3 = Fr(163, 108)*Fr(4, 3)
record('(163/108)(4/3) = 652/324 > 599/324', v3 == Fr(652, 324) and v3 > Fr(599, 324))
print('     hence on [5/6,1) with t >= theta_m:  t G > delta (652 - 599)/324 = (53/324) delta > 0, for every m > 0')

print('== Layer t < theta_m ==')
# (14) theta_m < 1/10 for m >= 29 (3m^2 - 80m - 40 > 0)
e14 = sp.expand((3*m**2 - 10*(8*m + 4)).subs(m, 29 + p))
ok14, cs = nonneg_coeffs(e14, p)
record('theta_m < 1/10 for every real m >= 29', ok14, str(cs) + f'; theta_29 = {Fr(8*29 + 4, 3*29**2)}')
# (15) a(1+2x^2) - x >= 2.8 a - 1 when x^2 > 9/10, x < 1; and 2.8a - 1 >= 1.706 for a >= 29/30
val = Fr(28, 10)*Fr(29, 30) - 1
record('2.8*(29/30) - 1 >= 1.706 (a increasing in m)', val >= Fr(1706, 1000), f'= {val} = {float(val):.6f}')
# (16) bracket = 2 - s_min (1 + 2x^2) = 2 - s_min (3 - 2t) <= 2 - (3-2t)/2 = 1/2 + t < 0.6
record('1 + 2x^2 = 3 - 2t; with s_min >= 1/2: bracket <= 1/2 + t < 0.6 for t < 1/10',
       sp.expand((1 + 2*x**2) - (3 - 2*t)) == 0 and sp.expand(2 - sp.Rational(1, 2)*(3 - 2*T) - (sp.Rational(1, 2) + T)) == 0)
# (17) bracket > 0 <=> t/theta > 1/(2(1+theta)) > 5/11 (theta < 1/10)
br = 2 - th/(th + T)*(3 - 2*T)
record('bracket * (theta + t) = 2t(1+theta) - theta   (so bracket > 0 <=> t/theta > 1/(2(1+theta)))',
       sp.simplify(br*(th + T) - (2*T*(1 + th) - th)) == 0)
record('1/(2(1+theta)) > 5/11 for theta < 1/10', Fr(1, 1)/(2*(1 + Fr(1, 10))) == Fr(5, 11))
# (18) 2xD = 2x/(1+x) + 2 delta x^2/t <= 1 + 2 delta/t
Dxx = (1 - (1 - dl)*x)/t
record('2xD = 2x/(1+x) + 2 delta x^2/t', sp.simplify(2*x*Dxx - (2*x/(1 + x) + 2*dl*x**2/t)) == 0)
# delta/theta < 3/8: 8*3m^2 < 3(m+1)(8m+4)
record('delta/theta_m < 3/8 for every m > 0: 3(m+1)(8m+4) - 24m^2 = 36m + 12 > 0',
       sp.expand(3*(m + 1)*(8*m + 4) - 24*m**2 - (36*m + 12)) == 0)
v18 = 1 + 2*Fr(11, 5)*Fr(3, 8)
record('1 + 2 (11/5)(3/8) = 2.65', v18 == Fr(265, 100), str(v18))
v19 = Fr(1706, 1000) - Fr(265, 100)*Fr(6, 10)
record('1.706 - 2.65*0.6 = 0.116 > 0', v19 == Fr(116, 1000), str(v19))

print()
bad = [n for n, ok in checks if not ok]
print(f'{len(checks)} exact checks, {len(bad)} failed')
for n in bad:
    print('FAILED:', n)
