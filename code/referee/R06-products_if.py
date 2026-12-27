#!/usr/bin/env python3
"""Referee R06-products, part 7: numerical tests of Lemma lem:if and of the last
step of the proof of Proposition prop:products.

 (I1) Lemma lem:if for omega = (1-ax)(1-x^2)^J, a = 29/30, lambda = 2J (the case
      of [KN], all sigma_j = 1), closed-form transforms, 30 digits:
      hypothesis (G = -omega' - lambda x omega decreasing, G(1) = 0),
      identity  xi omega^(xi) + lambda omega^'(xi) = int_0^1 G(x) sin(xi x) dx,
      its sign, monotonicity of exp(xi^2/(2 lambda)) omega^(xi), and the lower bound
      omega^(xi) >= omega^(0) exp(-xi^2/(2 lambda)).
      Control a = 0: for omega = (1-x^2)^2, lambda = 4, G = 4x^3(1-x^2) is not
      monotone and omega^ takes negative values (the conclusion fails).
 (I2) the function omega of the proposition for m = 29 and three tuples zeta
      (entries below 2, equal to 2, above 2); Gauss-Legendre quadrature with
      4000 nodes on [0,1], doubles:
      omega^(xi) >= omega^(0) exp(-xi^2/(2 lambda)) for 0 <= xi <= 400,
      int_0^1 G sin(xi x) dx > 0, the identity above, monotonicity of
      exp(xi^2/(2 lambda)) omega^ on [0,50], and (eq:poisson): the direct sum
      Pi_zeta(theta) against 2m sum_{|l|<=25} omega^(m(theta+2 pi l)) plus the tail
      computed from omega^(xi) = -omega'(0)/xi^2 + O(xi^-3), -omega'(0) = a A(0).
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('VECLIB_MAXIMUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import importlib.util
import math
import time

import numpy as np
import sympy as sp
import mpmath as mp
from scipy.special import polygamma

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r06lib', os.path.join(here, 'R06-products_lib.py'))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

t0 = time.time()
mp.mp.dps = 30
ok_all = True
x, xi = sp.symbols('x xi', positive=True)
a29 = sp.Rational(29, 30)

# ---------------------------------------------------------------- (I1)
for J in (2, 3, 5):
    om = (1 - a29 * x) * (1 - x ** 2) ** J
    lam = 2 * J
    expr = sp.simplify(sp.integrate(sp.expand(om * sp.cos(xi * x)), (x, 0, 1)))
    hat_ = sp.lambdify(xi, expr, 'mpmath')
    hatp = sp.lambdify(xi, sp.diff(expr, xi), 'mpmath')
    hat0 = mp.mpf(str(sp.N(sp.integrate(om, (x, 0, 1)), 40)))
    hat = lambda u: hat0 if u == 0 else hat_(u)
    G = sp.expand(-sp.diff(om, x) - lam * x * om)
    Gf = sp.lambdify(x, G, 'mpmath')
    Gp = sp.lambdify(x, sp.diff(G, x), 'mpmath')
    hyp = all(Gp(mp.mpf(i) / 2000) < 0 for i in range(1, 2000)) and abs(Gf(mp.mpf(1))) < mp.mpf(10) ** (-25) \
        and Gf(mp.mpf(0)) > 0
    # exact: G' has no zero in (0,1)  (Sturm sequence via sympy real root counting)
    nroots = sp.Poly(sp.diff(G, x), x).count_roots(sp.Rational(1, 10 ** 9), 1 - sp.Rational(1, 10 ** 9))
    worst = 0
    mp.mp.dps = 50                       # closed forms cancel for small xi
    for u in (mp.mpf('0.7'), mp.mpf(2), mp.mpf(5), mp.mpf('11.3'), mp.mpf(40), mp.mpf(150)):
        S = mp.quad(lambda y: Gf(y) * mp.sin(u * y), mp.linspace(0, 1, 26))
        worst = max(worst, abs(u * hat(u) + lam * hatp(u) - S))
    us = [mp.mpf(s) / 8 for s in range(4, 8 * 300 + 1)]
    smin = min(u * (u * hat(u) + lam * hatp(u)) for u in us)
    us = [mp.mpf(s) / 8 for s in range(0, 8 * 50 + 1)]
    vals = [mp.exp(u * u / (2 * lam)) * hat(u) for u in us]
    mono = all(vals[i + 1] >= vals[i] for i in range(len(vals) - 1))
    lb = all(hat(u) >= hat0 * mp.exp(-u * u / (2 * lam)) for u in [mp.mpf(s) / 4 for s in range(0, 1600)])
    mp.mp.dps = 30
    ok = hyp and nroots == 0 and worst < mp.mpf(10) ** (-25) and smin > 0 and mono and lb
    ok_all &= ok
    print('(I1) omega = (1-ax)(1-x^2)^%d, lambda = %d: G decreasing, G(1) = 0: %s (zeros of G\' in (0,1), exact count: %d); '
          'identity deviation %s; min over (0,300] of xi*(xi*omega^ + lambda*omega^\') = %s > 0; '
          'exp(xi^2/2lambda)*omega^ nondecreasing on [0,50]: %s; lower bound on [0,400]: %s -> %s'
          % (J, lam, hyp, nroots, mp.nstr(worst, 3), mp.nstr(smin, 5), mono, lb, 'OK' if ok else 'FAIL'))

om = (1 - x ** 2) ** 2
expr = sp.simplify(sp.integrate(sp.expand(om * sp.cos(xi * x)), (x, 0, 1)))
hat_ = sp.lambdify(xi, expr, 'mpmath')
Gc = sp.factor(-sp.diff(om, x) - 4 * x * om)
neg = min(hat_(mp.mpf(s) / 4) for s in range(4, 200))
ok = neg < 0
ok_all &= ok
print('(I1) control a = 0, omega = (1-x^2)^2, lambda = 4: G = %s is not monotone, min omega^ = %s < 0 -> %s'
      % (Gc, mp.nstr(neg, 5), 'OK (no contradiction: hypothesis fails)' if ok else 'FAIL'))
print('     time %.1f s' % (time.time() - t0))

# ---------------------------------------------------------------- (I2)
m = 29
a = m / (m + 1.0)
NG = 4000
nodes, weights = np.polynomial.legendre.leggauss(NG)
X = 0.5 * (nodes + 1.0)
Wt = 0.5 * weights
T = 1 - X * X
cache = {}


def table(zeta):
    if zeta not in cache:
        b = np.empty(NG)
        l1 = np.empty(NG)
        for i, xx in enumerate(X):
            bb, b1, _ = L.be_fast(m, zeta, (m * xx) ** 2)
            b[i] = bb
            l1[i] = 2 * m * m * xx * b1 / bb
        cache[zeta] = (b, l1, L.sigma_pack(m, zeta, 0.0))
    return cache[zeta]


XI = np.arange(0.0, 400.0001, 0.25)
COSM = None
for tup in ((0.2, 0.2), (0.5, 1.5, 3.0), (1.9, 0.1, 1.0, 2.0, 7.0)):
    A = np.ones(NG)
    s1 = np.zeros(NG)
    lam = 0.0
    A0 = 1.0
    for z in tup:
        if z < 2:
            b, l1, p0 = table(z)
            A *= b
            s1 += l1
            lam += 2 * p0['sigma']
            A0 *= p0['b']
        else:
            A *= T
            s1 += -2 * X / T
            lam += 2.0
    om = (1 - a * X) * A
    omp = -a * A + (1 - a * X) * A * s1
    G = -omp - lam * X * om
    hat = np.array([np.dot(Wt, om * np.cos(u * X)) for u in XI])
    S = np.array([np.dot(Wt, G * np.sin(u * X)) for u in XI])
    hatp = np.array([-np.dot(Wt, X * om * np.sin(u * X)) for u in XI])
    dev = np.max(np.abs(XI * hat + lam * hatp - S)) / hat[0]
    pos = bool(np.all(hat > 0))
    logq = np.log(hat[1:] / hat[0]) + XI[1:] ** 2 / (2 * lam)      # log of omega^(xi) e^{xi^2/2lam} / omega^(0)
    lb_ok = pos and bool(np.all(logq >= -1e-9))
    S_ok = bool(np.all(S[1:] > 0))
    sel = XI[1:] <= 50
    mono = bool(np.all(np.diff(logq[sel]) >= -1e-9))
    # Poisson: direct sum versus 2m * sum over l, tail from omega^(xi) ~ a A(0)/xi^2
    ks = np.arange(-m, m + 1)
    xk = np.abs(ks) / m
    wk = 1 - a * xk
    for z in tup:
        if z < 2:
            wk = wk * np.array([L.be_fast(m, z, float(k * k))[0] if abs(k) < m else 0.0 for k in ks])
        else:
            wk = wk * (1 - xk * xk)
    Lmax = 25
    worstP = 0.0
    minPi = np.inf
    Pi0 = float(np.sum(wk))
    for th in (0.0, 0.05, 0.1, 0.5, 1.0, 2.0, math.pi):
        left = float(np.dot(wk, np.cos(ks * th)))
        us = m * (th + 2 * math.pi * np.arange(-Lmax, Lmax + 1))
        right = sum(np.dot(Wt, om * np.cos(u * X)) for u in us)
        tail = (polygamma(1, Lmax + 1 + th / (2 * math.pi)) + polygamma(1, Lmax + 1 - th / (2 * math.pi))) / (4 * math.pi ** 2)
        right = 2 * m * (right + a * A0 * tail / m ** 2)
        worstP = max(worstP, abs(left - right) / Pi0)
        minPi = min(minPi, left / Pi0)
    ok = dev < 1e-9 and lb_ok and S_ok and mono and worstP < 1e-8 and minPi > 0 and lam >= len(tup)
    ok_all &= ok
    print('(I2) m = 29, zeta = %s, J = %d, lambda = %.4f: omega^ > 0 and omega^ >= omega^(0)exp(-xi^2/2lambda) on [0,400]: %s '
          '(min of log quotient %.2e); int G sin(xi x) dx > 0: %s; identity dev %.1e; '
          'exp(xi^2/2lambda)omega^ nondecreasing on [0,50]: %s; Poisson |LHS-RHS|/Pi(0) <= %.1e, min Pi/Pi(0) on 7 theta %.2e -> %s'
          % (tup, len(tup), lam, lb_ok, logq.min(), S_ok, dev, mono, worstP, minPi, 'OK' if ok else 'FAIL'))

print('time %.1f s' % (time.time() - t0))
print('ALL OK' if ok_all else 'SOME CHECK FAILED')
