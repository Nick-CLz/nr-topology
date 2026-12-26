#!/usr/bin/env python3
"""N2-elementary, part (a): the identity of step 6 of notes/NEGATIVE-SHIFTS-handoff.md.

Symbolic check (sympy) for GENERIC smooth factors A_j(x) (undefined functions), J = 1, 2, 3, 4:

    omega = (1 - a x) prod_j A_j,   t = 1 - x^2,   D = (1 - a x)/t,
    sigma_j = -t A_j'/(2 x A_j),    sigma = sum_j sigma_j,
    U  = 2 a x - 1 + 2 x^2 D sigma,
    mu = s0 + (sigma - s0)/x^2      (s0 a free constant; in the note s0 = sigma(0)),
    G  = -omega' - lambda x omega,  lambda = 2 s0.

  (I1) omega'      = -A (a + 2 x D sigma)
  (I2) (x omega)'  = -A U
  (I3) G           =  A (a + 2 x^3 D mu)
  (I4) G'          = -(2 x A / t) [ a sigma + x mu U - 2 x D (sigma + t sigma'/(2x)) ]

A deliberately wrong variant (I4 with the sign of the last term flipped, and with mu replaced by sigma) is
tested as well, to show that the test can fail.  Second part: an independent numerical test with concrete
positive functions (mpmath, 40 digits, derivative by mp.diff) at random points, including a = m/(m+1).
"""
import sympy as sp
import mpmath as mp
import random

x, a, s0 = sp.symbols('x a s0')
t = 1 - x**2
D = (1 - a*x)/t

def check_generic(J):
    fs = [sp.Function('A%d' % j)(x) for j in range(1, J + 1)]
    A = sp.Integer(1)
    for f in fs:
        A *= f
    sig_j = [-t*sp.diff(f, x)/(2*x*f) for f in fs]
    sigma = sum(sig_j)
    omega = (1 - a*x)*A
    U = 2*a*x - 1 + 2*x**2*D*sigma
    mu = s0 + (sigma - s0)/x**2
    lam = 2*s0
    G = -sp.diff(omega, x) - lam*x*omega
    r1 = sp.simplify(sp.diff(omega, x) + A*(a + 2*x*D*sigma))
    r2 = sp.simplify(sp.diff(x*omega, x) + A*U)
    r3 = sp.simplify(G - A*(a + 2*x**3*D*mu))
    bracket = a*sigma + x*mu*U - 2*x*D*(sigma + t*sp.diff(sigma, x)/(2*x))
    r4 = sp.simplify(sp.diff(G, x) + (2*x*A/t)*bracket)
    # wrong variants (must NOT vanish)
    bracket_w1 = a*sigma + x*mu*U + 2*x*D*(sigma + t*sp.diff(sigma, x)/(2*x))
    bracket_w2 = a*sigma + x*sigma*U - 2*x*D*(sigma + t*sp.diff(sigma, x)/(2*x))
    w1 = sp.simplify(sp.diff(G, x) + (2*x*A/t)*bracket_w1)
    w2 = sp.simplify(sp.diff(G, x) + (2*x*A/t)*bracket_w2)
    return r1, r2, r3, r4, w1 != 0, w2 != 0

ok = True
for J in (1, 2, 3, 4):
    r1, r2, r3, r4, w1, w2 = check_generic(J)
    good = (r1 == 0 and r2 == 0 and r3 == 0 and r4 == 0)
    ok &= good and w1 and w2
    print(f'J={J}: (I1) residual {r1}, (I2) residual {r2}, (I3) residual {r3}, (I4) residual {r4};'
          f' wrong variants rejected: {w1}, {w2}')

# definition of sigma through nu:  A_j(x) = B(m^2 x^2),  sigma(nu) = -(m^2 - nu) d/dnu log B
m, nu = sp.symbols('m nu', positive=True)
B = sp.Function('B')
Ax = B(m**2*x**2)
sig_x = -t*sp.diff(Ax, x)/(2*x*Ax)
sig_nu = (-(m**2 - nu)*sp.diff(B(nu), nu)/B(nu))
res = sp.simplify(sig_x - sig_nu.subs(nu, m**2*x**2).doit())
print('sigma_j via x equals sigma via nu at nu = m^2 x^2: residual', res)
ok &= (res == 0)
# t sigma_j'/(2x) = v d sigma/d nu  (v = m^2 - nu = m^2 t)
S = sp.Function('S')
lhs = t*sp.diff(S(m**2*x**2), x)/(2*x)
rhs = ((m**2 - nu)*sp.diff(S(nu), nu)).subs(nu, m**2*x**2).doit()
res = sp.simplify(lhs - rhs)
print('t sigma_j\'/(2x) = v d sigma/d nu: residual', res)
ok &= (res == 0)

# factor 1 - x^2
f = 1 - x**2
sig = sp.simplify(-t*sp.diff(f, x)/(2*x*f))
print('factor 1 - x^2: sigma_j =', sig)
ok &= (sig == 1)

# D' formula and x^2 mu = sigma - t s0
sg = sp.Symbol('sigma')
print("D' + a/t - 2xD/t =", sp.simplify(sp.diff(D, x) + a/t - 2*x*D/t),
      ';  x^2 mu - (sigma - t s0) =', sp.simplify(x**2*(s0 + (sg - s0)/x**2) - (sg - t*s0)))

# ---------------------------------------------------------------- numerical test with concrete functions
mp.mp.dps = 40
random.seed(20261226)
worst = mp.mpf(0)
ntest = 0
for trial in range(60):
    J = random.choice([1, 2, 3, 5])
    mm = random.choice([2, 5, 29, 30, 31, 100, 29.5, 1000])
    av = mp.mpf(mm)/(mp.mpf(mm) + 1)
    # even positive functions of x that vanish at x = 1 (like the true factors), plus generic ones
    pars = [(mp.mpf(random.uniform(0.2, 3)), mp.mpf(random.uniform(0.1, 2)), random.choice([0, 1])) for _ in range(J)]
    def Aj(j, xx):
        p, q, kind = pars[j]
        if kind == 0:
            return (1 - xx**2)*mp.exp(-p*xx**2)*(1 + q*xx**4)
        return (mp.cosh(p*(1 - xx**2)) - 1) + q*(1 - xx**2)
    def Afun(xx):
        r = mp.mpf(1)
        for j in range(J):
            r *= Aj(j, xx)
        return r
    def sigma_fun(xx):
        return sum(-(1 - xx**2)*mp.diff(lambda y: Aj(j, y), xx)/(2*xx*Aj(j, xx)) for j in range(J))
    # sigma(0): A_j even, so sigma_j(0) = -A_j''(0)/(2 A_j(0))
    sig0 = sum(-mp.diff(lambda y: Aj(j, y), 0, 2)/(2*Aj(j, 0)) for j in range(J))
    lam = 2*sig0
    omega = lambda xx: (1 - av*xx)*Afun(xx)
    Gf = lambda xx: -mp.diff(omega, xx) - lam*xx*omega(xx)
    for xv in (mp.mpf('0.001'), mp.mpf(random.uniform(0.05, 0.95)), mp.mpf('0.999')):
        tt = 1 - xv**2
        Dv = (1 - av*xv)/tt
        sg_ = sigma_fun(xv)
        dsg = mp.diff(sigma_fun, xv)
        Uv = 2*av*xv - 1 + 2*xv**2*Dv*sg_
        muv = sig0 + (sg_ - sig0)/xv**2
        br = av*sg_ + xv*muv*Uv - 2*xv*Dv*(sg_ + tt*dsg/(2*xv))
        lhs = mp.diff(Gf, xv)
        rhs = -(2*xv*Afun(xv)/tt)*br
        e4 = abs(lhs - rhs)/(abs(lhs) + abs(rhs) + mp.mpf(10)**(-30))
        e2 = abs(mp.diff(lambda y: y*omega(y), xv) + Afun(xv)*Uv)
        e3 = abs(Gf(xv) - Afun(xv)*(av + 2*xv**3*Dv*muv))
        worst = max(worst, e4, e2, e3)
        ntest += 1
print(f'numerical test: {ntest} points, largest residual (relative for I4, absolute for I2, I3) = {mp.nstr(worst, 5)}')
ok &= (worst < mp.mpf(10)**(-12))
print('ALL IDENTITIES OF STEP 6 VERIFIED' if ok else 'FAILURE')
