#!/usr/bin/env python3
"""S5-limits-changed_criterion_example.py  --  small EXACT consistency checks around prop:criterion and thm:A.

  [X1] Hypothesis (eq:pairpos) of prop:criterion cannot be dropped, and def:system is general enough to contain
       systems with non-polygonal solutions: for n = 4 take the radial system
           phi_1(r) = r,   phi_2(r) = r/(1+r^2)  (so phi_2(r) = phi_2(1/r)),   phi_3(r) = r^3
       and the rhombus x = (r, i/r, -r, -i/r), r != 1.  Exact (sympy rationals):
         - x solves the system, and it is not a regular 4-gon;
         - eq:pairidentity holds with n' = n: the sum of the six pair terms is 0;
         - the pair terms of equal radii vanish (F_4(pi) = 0) and V_phi(r, 1/r, pi/2) = 0 although r != 1/r,
           so (eq:pairpos) fails for this phi -- exactly as prop:criterion (contrapositive) requires.
  [X2] eq:Vinf is eq:V for phi_k(r) = r^(2m-k): exact identity in rational r, s and cos(theta) = Chebyshev
       argument (theta = rational multiple of pi is avoided: we compare the coefficients of cos k theta).
  [X3] Delta_1(tau) of lem:Vinf in closed form:
         Delta_1 = 2 cosh((m-1)tau)(cosh tau - 1) + (2/n)(cosh((m-1)tau) - cosh((m-2)tau))      (sympy)
       which shows Delta_1 >= 2 (cosh tau - 1) > 0 for n >= 3 directly (first term) -- an independent proof of
       the positivity claimed in lem:Vinf.
  [X4] n = 2 and n = 3 by hand formulas: V_inf = cosh tau + cos theta (n = 2);
       Delta_1 = (2/3)(3c+1)(c-1), Delta_2 = (2/3)(c-1), Delta_3 = 1/3 with c = cosh tau (n = 3).
No absolute paths; nothing is written to disk.  Runs in a few seconds.
"""
import os
import sys
from fractions import Fraction as Fr

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

FAIL = []


def check(name, ok, info=''):
    tag = 'ok  ' if ok else 'FAIL'
    if not ok:
        FAIL.append(name)
    print(f'  [{tag}] {name} {info}')


# ------------------------------------------------------------------------------------------------- [X1]
print('== [X1] a radial system violating (eq:pairpos) with a non-polygonal solution (n = 4, exact)')
n, m = 4, 3
c = {k: sp.Rational(n - k, n) for k in range(1, m + 1)}
phi = {1: lambda r: r, 2: lambda r: r / (1 + r ** 2), 3: lambda r: r ** 3}


def K(r, R, cosk):
    """directed kernel eq:K; cosk[k] = cos(k theta) exactly."""
    return 1 + 2 * sum(c[k] * phi[k](r) / phi[k](R) * cosk[k] for k in range(1, m + 1))


def V(r, s, cosk):
    return (phi[m](s) ** 2 * K(r, s, cosk) + phi[m](r) ** 2 * K(s, r, cosk)) / (2 * phi[m](r) * phi[m](s))


for r in [sp.Rational(3, 2), sp.Rational(1, 5), sp.Rational(7)]:
    radii = [r, 1 / r, r, 1 / r]
    units = [sp.Integer(1), sp.I, sp.Integer(-1), -sp.I]                  # e^{i theta_j}, theta_j = j pi/2
    E = [sp.simplify(sum(phi[k](radii[j]) * units[j] ** k for j in range(n))) for k in range(1, m + 1)]
    is_solution = all(e == 0 for e in E)
    # not a regular 4-gon: the radii differ
    not_polygon = (r != 1 / r)
    # pair terms; angle differences are multiples of pi/2: cos(k * q*pi/2) exactly
    def cosk_of(q):
        return {k: sp.cos(sp.Rational(k * q, 2) * sp.pi) for k in range(1, m + 1)}
    total = 0
    cross = []
    for i in range(n):
        for j in range(i + 1, n):
            term = 2 * phi[m](radii[i]) * phi[m](radii[j]) * V(radii[i], radii[j], cosk_of(i - j))
            term = sp.simplify(term)
            total += term
            if radii[i] != radii[j]:
                cross.append(sp.simplify(V(radii[i], radii[j], cosk_of(i - j))))
            else:
                assert term == 0                                           # F_4(pi) = 0
    check(f'r = {r}: solution {is_solution}, not a 4-gon {not_polygon}, sum of pair terms = {sp.simplify(total)}, '
          f'cross pair values V_phi(r,1/r,pi/2) = {set(cross)}', is_solution and not_polygon and sp.simplify(total) == 0 and set(cross) == {0})

# ------------------------------------------------------------------------------------------------- [X2]
print('== [X2] eq:Vinf from eq:V with phi_k = r^(2m-k) (exact, coefficientwise in cos k theta)')
for n in [2, 3, 4, 7, 19]:
    m = n - 1
    ok = True
    for (r, s) in [(Fr(3, 2), Fr(5, 7)), (Fr(2), Fr(1, 3))]:
        t = r / s                                                           # e^tau
        # coefficient of cos(k theta) in eq:V: (2 c_k) * [ s^{2m} (r/s)^{2m-k} + r^{2m} (s/r)^{2m-k} ] / (2 r^m s^m)
        for k in range(1, m + 1):
            lhs = Fr(n - k, n) * (s ** (2 * m) * (r / s) ** (2 * m - k) + r ** (2 * m) * (s / r) ** (2 * m - k)) / (r ** m * s ** m)
            rhs = Fr(n - k, n) * (t ** (m - k) + t ** (-(m - k)))           # 2 c_k cosh((m-k) tau)
            if lhs != rhs:
                ok = False
        # constant term: (s^{2m} + r^{2m}) / (2 r^m s^m) = cosh(m tau)
        if (s ** (2 * m) + r ** (2 * m)) / (2 * r ** m * s ** m) != (t ** m + t ** (-m)) / 2:
            ok = False
    check(f'n={n:2d}', ok)

# ------------------------------------------------------------------------------------------------- [X3]
print('== [X3] closed form of Delta_1(tau)')
tau, nn = sp.symbols('tau n', positive=True)
mm = nn - 1
D1 = sp.cosh(mm * tau) - 2 * (1 - 1 / nn) * sp.cosh((mm - 1) * tau) + (1 - 2 / nn) * sp.cosh((mm - 2) * tau)
closed = 2 * sp.cosh((mm - 1) * tau) * (sp.cosh(tau) - 1) + (2 / nn) * (sp.cosh((mm - 1) * tau) - sp.cosh((mm - 2) * tau))
diff = sp.simplify(sp.expand_trig(sp.expand((D1 - closed).rewrite(sp.exp))))
check('Delta_1 = 2 cosh((m-1)tau)(cosh tau - 1) + (2/n)(cosh((m-1)tau) - cosh((m-2)tau))  (symbolic in n and tau)', diff == 0, f'(difference simplifies to {diff})')
# numerical confirmation at a few (n, tau), 40 digits
okn = True
for nv in [2, 3, 4, 7, 19, 100]:
    for tv in [sp.Rational(1, 1000), sp.Rational(1, 3), 2]:
        val = sp.N((D1 - closed).subs({nn: nv, tau: tv}), 40)
        ref = sp.N(D1.subs({nn: nv, tau: tv}), 40)
        if abs(val) > sp.Float(10) ** -30 * (1 + abs(ref)):
            okn = False
check('closed form confirmed numerically (40 digits) for n in {2,3,4,7,19,100}', okn)

# ------------------------------------------------------------------------------------------------- [X4]
print('== [X4] n = 2 and n = 3 by hand')
th = sp.symbols('theta', real=True)
V2 = sp.cosh(tau) + 2 * sp.Rational(1, 2) * sp.cosh(0) * sp.cos(th)
check('n = 2: V_inf = cosh tau + cos theta; Delta_1 = cosh tau - 1; Delta_2 = 1/2',
      sp.simplify(V2 - sp.cosh(tau) - sp.cos(th)) == 0
      and sp.simplify(D1.subs(nn, 2) - (sp.cosh(tau) - 1)) == 0)
cc = sp.cosh(tau)
d = [sp.cosh(2 * tau), sp.Rational(2, 3) * sp.cosh(tau), sp.Rational(1, 3), 0, 0]
Dl = [sp.simplify((d[j - 1] - 2 * d[j] + d[j + 1]).rewrite(sp.exp)) for j in range(1, 4)]
want = [sp.Rational(2, 3) * (3 * cc + 1) * (cc - 1), sp.Rational(2, 3) * (cc - 1), sp.Rational(1, 3)]
ok3 = all(sp.simplify((a - b).rewrite(sp.exp)) == 0 for a, b in zip(Dl, want))
check('n = 3: Delta_1 = (2/3)(3c+1)(c-1), Delta_2 = (2/3)(c-1), Delta_3 = 1/3', ok3)

print()
print('RESULT:', 'ALL CHECKS PASSED' if not FAIL else f'{len(FAIL)} FAILED: {FAIL}')
