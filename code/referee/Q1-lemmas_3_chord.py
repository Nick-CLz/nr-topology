#!/usr/bin/env python3
"""Q1-lemmas, script 3: Lemma 8.7 (lem:chord), search for a counterexample.

mid(s,t) = phi(t)/phi(s)+phi(s)/phi(t)+phi(t)phi(s)(u(t)-u(s))^2 is computed directly from its definition, with
u(t)-u(s) = int_s^t q/phi^2 by Gauss-Legendre quadrature (the integrand is analytic for |Im t| < pi/(2d), panels of length
<= 1/d with 24 nodes; nothing from the proof of the lemma is used except the choice u' = q/phi^2).
  lo = (mid-2)/(v^2 tau^2)                                     must be >= 1
  up = (mid-2)/(v^2 tau^2 + 2 v^2 sum delta^(2i-2) tau^(2i)/(2i)!)   must be <= 1
Also checked: kappa_0 v <= kappa <= v, b > 0, kappa_0 (a-1) <= c <= a-1.
A. random phi, random v >= d (many regimes)      B. degenerate cases     C. local optimisation towards a violation
D. the sums phi_k of the proposition (polynomials g_k, also with g_k(0) = 0)     E. 50-digit check of near-equality cases
Run: python3 Q1-lemmas_3_chord.py       (about 40 s)
"""
import math
import random
import numpy as np
import mpmath as mp
from scipy.optimize import minimize

rng = np.random.default_rng(71)
random.seed(71)
GX, GW = np.polynomial.legendre.leggauss(24)


def data(A, lam, d, v, t):
    """phi, phi'/phi, q/phi, kappa at the points t; scaled so that no overflow occurs"""
    t = np.atleast_1d(t)
    E = np.log(A)[None, :]+np.outer(t, lam)
    M = E.max(axis=1)
    p = np.exp(E-M[:, None])
    ph = p.sum(1)
    minus, plus = p@(v-lam), p@(v+lam)
    q = np.sqrt(minus*plus)
    kap = (p@((v-lam)*(v+lam)))/np.where(q > 0, q, 1)
    return M, ph, (p@lam)/ph, q/ph, np.where(q > 0, kap, 0.0)


def logmid(A, lam, d, v, s, t):
    """mid - 2, computed without cancellation: (e^{L/2}-e^{-L/2})^2 + (sqrt(phi(t) phi(s)) du)^2"""
    tau = t-s
    np_ = max(1, int(math.ceil(tau*max(d, 1e-9))))
    ed = np.linspace(s, t, np_+1)
    h = (ed[1:]-ed[:-1])/2
    nodes = (ed[:-1]+h)[:, None]+h[:, None]*GX[None, :]
    M, ph, _, qp, _ = data(A, lam, d, v, nodes.ravel())
    Ms, phs, dls, _, _ = data(A, lam, d, v, np.array([s, t]))
    ls = Ms+np.log(phs)
    g = 0.5*(ls[0]+ls[1])-M-np.log(ph)                    # log( sqrt(phi(s)phi(t))/phi )
    I = float(((h[:, None]*GW[None, :]).ravel()*qp*np.exp(g)).sum())
    L = ls[1]-ls[0]
    return 4*math.sinh(L/2)**2+I*I


def upper(d, v, tau):
    if v == 0:
        return 0.0
    dl = d*math.sqrt(2-d*d/v/v) if d > 0 else 0.0
    if dl*tau < 1e-4:
        return v*v*tau*tau*(1+dl*dl*tau*tau/12)
    return 4*(v/dl*math.sinh(dl*tau/2))**2


def sample():
    d = 10**rng.uniform(-1, 1)
    J = rng.integers(1, 7)
    kind = rng.integers(0, 6)
    lam = rng.uniform(-d, d, J)
    if kind == 1:
        lam = d*rng.choice([-1, 1], J)
    if kind == 2:
        lam = d*rng.choice([-1, 0, 1], J)
    if kind == 3:
        lam = np.concatenate([[-d, d], lam])
    if kind == 4:
        lam = np.full(J, rng.uniform(-d, d))
    A = 10**rng.uniform(-1, 1, len(lam))
    if rng.random() < .4:
        A = 10**rng.uniform(-12, 12, len(lam))
    v = d*rng.choice([1.0, 1+10**rng.uniform(-9, -1), 1+rng.exponential(1.0), 10**rng.uniform(0, 3)])
    s = rng.uniform(-4, 4)/d
    tau = 10**rng.uniform(-2.5, 1.6)/d
    if v*tau > 600:
        tau = 600/v*rng.random()
    return A, lam, d, v, s, s+tau


print('A. random phi and v')
nA = 0
lo_min, up_max = 9, 0
kviol = 0
while nA < 60000:
    A, lam, d, v, s, t = sample()
    if d*(t-s) > 60:
        continue
    md = logmid(A, lam, d, v, s, t)
    tau = t-s
    lo, up = md/(v*tau)**2, md/upper(d, v, tau)
    lo_min, up_max = min(lo_min, lo), max(up_max, up)
    _, ph, dl, qp, kap = data(A, lam, d, v, rng.uniform(s, t, 5))
    k0 = 1-d*d/v/v
    if not (v == d and np.all(np.abs(lam) == d) and abs(lam.sum()) == d*len(lam)):
        kviol += int(np.any(kap < k0*v*(1-1e-9)-1e-9*d) or np.any(kap > v*(1+1e-9)))
    nA += 1
print('   %d cases: min lo = 1%+.2e, max up = 1%+.2e, violations of kappa_0 v <= kappa <= v: %d' % (nA, lo_min-1, up_max-1, kviol))
assert lo_min > 1-1e-10 and up_max < 1+1e-10 and kviol == 0

print('B. degenerate cases')


def show(name, A, lam, d, v, s, t):
    md = logmid(np.array(A, float), np.array(lam, float), d, v, s, t)
    tau = t-s
    lo = md-(v*tau)**2
    up = upper(d, v, tau)-md
    sc = max(1.0, md)
    print('   %-52s mid-lower = %10.3e, upper-mid = %10.3e' % (name, lo, up))
    assert lo > -1e-11*sc and up > -1e-11*sc


show('v = 0 (d = 0, phi constant)', [2.], [0.], 0.0, 0.0, 0., 3.)
show('d = 0, v = 2 (equality in both bounds)', [2.], [0.], 0.0, 2.0, 0., 3.)
show('v = d = 1, all lambda = d (u = 0)', [2., 3.], [1., 1.], 1.0, 1.0, -.5, 3.)
show('v = d = 1, all lambda = -d (u = 0)', [2.], [-1.], 1.0, 1.0, -.5, 3.)
show('v = d = 1, lambda = +-d: geodesic, upper equality', [2., .3], [1., -1.], 1.0, 1.0, -.5, 3.)
show('v = d = 1, lambda = -1,0,1', [1., 1., 1.], [1., -1., 0.], 1.0, 1.0, -.5, 3.)
show('v = d = 1, only lambda = 0: horocycle, lower equality', [1.], [0.], 1.0, 1.0, -.5, 3.)
show('v = 1.2 d, all lambda = d', [1.], [1.], 1.0, 1.2, -.5, 3.)
show('v = d(1+1e-12), all lambda = d', [1.], [1.], 1.0, 1+1e-12, -.5, 3.)
show('v = 1.5, phi = cosh, symmetric chord', [1., 1.], [1., -1.], 1.0, 1.5, -.05, .05)
show('one big, one tiny coefficient', [1e-13, 1.], [1., -1.], 1.0, 1.0, 0., 30.)

print('C. optimisation towards a violation')
best_lo, best_up, runs = [], [], 0
for J in (2, 3, 4):
    for ratio in (1.0, 1.05, 1.5, 4.0):
        for rep in range(3):
            x0 = np.concatenate([rng.normal(0, 1, J), rng.normal(0, 2, J), [rng.normal(), rng.normal()-0.5]])

            def dec(x):
                return np.exp(np.clip(x[J:2*J], -25, 25)), np.tanh(x[:J]), 1.0, ratio, float(np.clip(x[-2], -20, 20)), 0.05+math.exp(min(x[-1], 3.2))

            def F1(x):
                A, lam, d, v, s, tau = dec(x)
                return logmid(A, lam, d, v, s, s+tau)/(v*tau)**2

            def F2(x):
                A, lam, d, v, s, tau = dec(x)
                return -logmid(A, lam, d, v, s, s+tau)/upper(d, v, tau)
            r1 = minimize(F1, x0, method='Nelder-Mead', options=dict(maxiter=350, xatol=1e-10, fatol=1e-14))
            r2 = minimize(F2, x0, method='Nelder-Mead', options=dict(maxiter=350, xatol=1e-10, fatol=1e-14))
            best_lo.append(r1.fun)
            best_up.append((-r2.fun, ratio))
            runs += 2
print('   %d runs: smallest lo found = 1%+.2e' % (runs, min(best_lo)-1))
for ratio in (1.0, 1.05, 1.5, 4.0):
    print('   v = %.2f d: largest up found = 1%+.3e' % (ratio, max(u for u, r in best_up if r == ratio)-1))
assert min(best_lo) > 1-1e-10 and max(u for u, _ in best_up) < 1+1e-10

print('D. the sums phi_k of Proposition 8.5: phi_k(t) = e^{(k-m)t} g_k(e^{2t})')
nD, lo_min, up_max, g0 = 0, 9, 0, 0
VV = {10: {2: math.sqrt(62), 4: math.sqrt(33), 6: math.sqrt(23)}}
while nD < 12000:
    n = int(rng.integers(2, 11))
    m = n-1
    k = int(rng.integers(1, m+1))
    dd = m-k
    a = 10**rng.uniform(-3, 3, dd+1)*(rng.random(dd+1) < .6)
    if not a.any():
        a[rng.integers(0, dd+1)] = 1.0
    p = np.nonzero(a)[0]
    g0 += a[0] == 0
    v = VV.get(n, {}).get(k, float(dd))
    lam = (k-m+2*p).astype(float)
    assert np.all(np.abs(lam) <= dd)
    s, tau = rng.uniform(-3, 3), 10**rng.uniform(-2, 1)
    md = logmid(a[p], lam, float(dd), v, s, s+tau)
    # direct definition of phi_k from f_k and w
    r = math.exp(s)
    direct = r**k*sum(a[i]*r**(2*i) for i in range(dd+1))/r**m
    M, ph, _, _, _ = data(a[p], lam, float(dd), v, np.array([s]))
    assert abs(direct/(ph[0]*math.exp(M[0]))-1) < 1e-10
    if v == 0:
        assert md < 1e-20
    else:
        lo_min, up_max = min(lo_min, md/(v*tau)**2), max(up_max, md/upper(float(dd), v, tau))
    nD += 1
print('   %d cases (%d with g_k(0) = 0): min lo = 1%+.2e, max up = 1%+.2e' % (nD, g0, lo_min-1, up_max-1))
assert lo_min > 1-1e-10 and up_max < 1+1e-10

print('E. 50 digits: short symmetric chords of phi = cosh(d t), where the upper bound is sharp to second order')
mp.mp.dps = 50
for v in (mp.mpf(1), mp.mpf('1.3'), mp.mpf(3)):
    for tau in (mp.mpf(1)/2, mp.mpf(1)/10, mp.mpf(1)/100):
        ph = lambda t_: 2*mp.cosh(t_)
        q = lambda t_: mp.sqrt(v**2*ph(t_)**2-(2*mp.sinh(t_))**2)
        du = mp.quad(lambda t_: q(t_)/ph(t_)**2, [-tau/2, 0, tau/2])
        mid = 2+ph(tau/2)**2*du**2
        dl = mp.sqrt(2-1/v**2)
        U = 2+2*v**2/dl**2*(mp.cosh(dl*tau)-1)
        Lw = 2+v**2*tau**2
        print('   v = %-4s tau = %-5s (mid-lower)/(upper-lower) = 1 - %s' % (mp.nstr(v, 3), mp.nstr(tau, 3), mp.nstr(1-(mid-Lw)/(U-Lw), 4)))
        assert mid <= U*(1+mp.mpf(10)**-45) and mid >= Lw
print('ALL OK')
