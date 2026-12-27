#!/usr/bin/env python3
"""Referee R06-products, part 6: numerical test of Lemma lem:poisson on explicit
test functions with closed-form transforms (mpmath, 30 digits).

 (eq:poisson)  sum_{|k|<=m} omega(|k|/m) e^{ik theta} = 2m sum_{l in Z} omega^(m(theta + 2 pi l)),
               omega^(xi) = int_0^1 omega(x) cos(xi x) dx,
 for   omega_0 = 1 - x                  (Fejer kernel; closed form of both sides),
       omega_1 = (1-x)(1+x/2)           (omega'(0) != 0 and omega'(1) != 0),
       omega_2 = (1-ax)(1-x^2)^2, a = 29/30,
       omega_3 = (1-x) cos 3x,
 m in {1, 2, 5, 29} and six values of theta (including 0 and pi).
 Decay:  xi^2 |omega^(xi)| <= |omega'(1)| + |omega'(0)| + int_0^1 |omega''|.
 Control omega_4 = 1 - x^2/2 with omega(1) = 1/2: the series is then only
 conditionally convergent, and its symmetric partial sums converge to the sum
 with HALF weights at k = +-m, not to the left-hand side; so omega(1) = 0 is needed.
"""
import time

import sympy as sp
import mpmath as mp

t0 = time.time()
mp.mp.dps = 30
ok_all = True
x, xi = sp.symbols('x xi', positive=True)
a29 = sp.Rational(29, 30)


def transform(om):
    """closed form of int_0^1 om(x) cos(xi x) dx as an mpmath function of real xi"""
    expr = sp.simplify(sp.integrate(sp.expand(om * sp.cos(xi * x)), (x, 0, 1)))
    f = sp.lambdify(xi, expr, 'mpmath')
    f0 = mp.mpf(str(sp.N(sp.integrate(om, (x, 0, 1)), 40)))

    def hat(u):
        u = abs(mp.mpf(u))
        if u < mp.mpf('1e-9'):
            return f0
        return f(u)
    return hat


def lhs(omf, m, theta):
    return mp.fsum(omf(mp.mpf(abs(k)) / m) * mp.cos(k * theta) for k in range(-m, m + 1))


tests = [('omega_0 = 1-x', 1 - x),
         ('omega_1 = (1-x)(1+x/2)', (1 - x) * (1 + x / 2)),
         ('omega_2 = (1-ax)(1-x^2)^2', (1 - a29 * x) * (1 - x ** 2) ** 2),
         ('omega_3 = (1-x)cos(3x)', (1 - x) * sp.cos(3 * x))]
thetas = [mp.mpf(0), mp.mpf('0.3'), mp.mpf(1), mp.pi, mp.mpf('2.5'), mp.mpf(6)]
for name, om in tests:
    hat = transform(om)
    omf = sp.lambdify(x, om, 'mpmath')
    worst = 0
    for m in (1, 2, 5, 29):
        for th in thetas:
            left = lhs(omf, m, th)
            right = 2 * m * mp.nsum(lambda l: hat(m * (th + 2 * mp.pi * l)), [-mp.inf, mp.inf])
            worst = max(worst, abs(left - right))
            if name.startswith('omega_0') and th != 0:
                fej = (mp.sin(m * th / 2) / mp.sin(th / 2)) ** 2 / m
                worst = max(worst, abs(left - fej))
    d1 = sp.diff(om, x)
    d2 = sp.diff(om, x, 2)
    bound = abs(float(d1.subs(x, 1))) + abs(float(d1.subs(x, 0))) + \
        float(mp.quad(sp.lambdify(x, sp.Abs(d2), 'mpmath'), mp.linspace(0, 1, 9)))
    sup = max(float(u * u * abs(hat(u))) for u in mp.linspace(0.5, 400, 1600))
    ok = worst < mp.mpf(10) ** (-20) and sup <= bound * (1 + 1e-9)
    ok_all &= ok
    print('%-28s max |LHS - RHS| over m in {1,2,5,29} and 6 theta: %s ; sup xi^2|omega^| = %.4f <= %.4f -> %s'
          % (name, mp.nstr(worst, 3), sup, bound, 'OK' if ok else 'FAIL'))

# control: omega(1) != 0
om4 = 1 - x ** 2 / 2
hat4 = transform(om4)
om4f = sp.lambdify(x, om4, 'mpmath')
m, th = 5, mp.mpf(1)
left = lhs(om4f, m, th)
sym = 2 * m * (hat4(m * th) + mp.nsum(lambda l: hat4(m * (th + 2 * mp.pi * l)) + hat4(m * (th - 2 * mp.pi * l)), [1, mp.inf]))
half = left - om4f(mp.mpf(1)) * mp.cos(m * th)          # weights 1/2 at k = +-m
ok = abs(sym - half) < mp.mpf(10) ** (-15) and abs(sym - left) > mp.mpf('0.1')
ok_all &= ok
print('control omega_4 = 1 - x^2/2 (omega(1) = 1/2), m = 5, theta = 1: LHS = %s, symmetric sum of the series = %s = LHS with half weights at k = +-m (%s) -> %s'
      % (mp.nstr(left, 12), mp.nstr(sym, 12), mp.nstr(half, 12), 'OK' if ok else 'FAIL'))

print('time %.1f s' % (time.time() - t0))
print('ALL OK' if ok_all else 'SOME CHECK FAILED')
