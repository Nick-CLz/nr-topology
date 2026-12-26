#!/usr/bin/env python3
"""N2-elementary, part (b): from the bracket of step 6 to the expression of step 8.

Bracket of step 6:   Br = a sigma + x mu U - 2 x D (sigma + t sigma'/(2x)),
claimed lower bound: L  = a sigma + x min(sigma U, mu* U) - 2 x D q,
  q = sum sigma_j (2 - sigma_j),  mu* = sum sigma_j (1 + t - sigma_j)/(1 - x^2 sigma_j).

Inputs taken from step 7, per factor (v = m^2 - nu = m^2 t,  eps = 1/sigma - 1):
  (i)   1/2 < sigma_j < 1  (sigma_j = 1 for the factors 1 - x^2),
  (iii) 0 <= d sigma/d nu <= sigma (1 - sigma)/v      <=>   0 <= sigma_j'(x) <= 2 x sigma_j (1 - sigma_j)/t.

Part 1 (symbolic): the algebra behind  sigma_j <= mu_j <= sigma_j (1+t-sigma_j)/(1-x^2 sigma_j).
Part 2 (symbolic): the extremal family sigma = 1/(1 + k t) (equality in the upper half of (iii)) attains the upper
        bound for mu_j exactly; the constant family attains the lower bound: both bounds are sharp, directions right.
Part 3 (exact rational arithmetic): random admissible profiles  eps(t) = c0 + c1 t + c2 t/(1 + k t)  (c_i >= 0), i.e.
        eps nondecreasing in t and eps/t nonincreasing in t, which is exactly (iii); mixed with factors 1 - x^2.
        At random rational x:  sigma_j <= mu_j <= bound,  0 <= t sigma_j'/(2x) <= sigma_j (1 - sigma_j),  and  Br >= L,
        separately counted for U >= 0 and U < 0.
Part 4: what goes wrong if the min is replaced by one fixed choice (shows that both cases of the sign of U are needed).
"""
import sympy as sp
from fractions import Fraction as Fr
import random

# ------------------------------------------------------------------ Part 1
x, e, e0, k = sp.symbols('x e e0 k', positive=True)
t = 1 - x**2
mu_j = e0 + (e - e0)/x**2
print('Part 1')
print('  mu_j - (e - t e0)/x^2                =', sp.simplify(mu_j - (e - t*e0)/x**2))
print('  mu_j - e - (e - e0) t/x^2            =', sp.simplify(mu_j - e - (e - e0)*t/x**2))
ub = e*(1 + t - e)/(1 - x**2*e)
lowe0 = t*e/(1 - x**2*e)                       # lower bound for e(0) obtained from (iii)
print('  mu_j at e0 = t e/(1-x^2 e) minus bound =', sp.simplify(mu_j.subs(e0, lowe0) - ub))
print('  d mu_j / d e0                        =', sp.simplify(sp.diff(mu_j, e0)), ' (negative for 0<x<1: mu_j decreases in e0)')
# R = (1-e)/(t e) = eps/t;  R' = (2x e(1-e) - t e')/(t e)^2
E = sp.Function('E')(x)
R = (1 - E)/(t*E)
print("  R' - (2x E(1-E) - t E')/(tE)^2       =", sp.simplify(sp.diff(R, x) - (2*x*E*(1 - E) - t*sp.diff(E, x))/(t*E)**2))
# R(x) >= R(0)  <=>  e0 >= t e/(1 - x^2 e):  1/e0 - 1 <= (1-e)/(t e)
print('  1/(1 + (1-e)/(t e)) - t e/(1-x^2 e)  =', sp.simplify(1/(1 + (1 - e)/(t*e)) - lowe0))
# ub - e = t e (1-e)/(1-x^2 e) >= 0, so mu* >= sigma
print('  bound - e - t e(1-e)/(1-x^2 e)       =', sp.simplify(ub - e - t*e*(1 - e)/(1 - x**2*e)))

# ------------------------------------------------------------------ Part 2
print('Part 2')
ext = 1/(1 + k*t)
print("  extremal family: sigma' - 2x sigma(1-sigma)/t =", sp.simplify(sp.diff(ext, x) - 2*x*ext*(1 - ext)/t))
mu_ext = ext.subs(x, 0) + (ext - ext.subs(x, 0))/x**2
print('  extremal family: mu_j - upper bound          =', sp.simplify(mu_ext - ext*(1 + t - ext)/(1 - x**2*ext)))
print('  constant family: mu_j - sigma_j              =', sp.simplify((e + (e - e)/x**2) - e))
print('  factor 1-x^2 (sigma_j = 1): upper bound      =', sp.simplify(ub.subs(e, 1)), ', sigma_j(1-sigma_j) = 0, q_j = 1')

# ------------------------------------------------------------------ Part 3
print('Part 3 (exact rational arithmetic)')
random.seed(11)

def rnd(lo, hi, den=1000):
    return Fr(random.randint(int(lo*den), int(hi*den)), den)

def profile():
    """returns functions eps(t), d eps/dt  with eps nondecreasing and eps/t nonincreasing in t, eps(1) <= 1"""
    kind = random.choice(['const', 'lin', 'mix', 'one'])
    if kind == 'one':                       # factor 1 - x^2
        return (lambda tt: Fr(0)), (lambda tt: Fr(0)), kind
    c0 = rnd(0, 0.5) if kind in ('const', 'mix') else Fr(0)
    c1 = rnd(0, 0.5) if kind in ('lin', 'mix') else Fr(0)
    c2 = rnd(0, 2) if kind == 'mix' else Fr(0)
    kk = rnd(0, 20)
    # normalise so that eps(1) <= 1  (sigma >= 1/2)
    tot = c0 + c1 + c2/(1 + kk)
    if tot > 1:
        c0, c1, c2 = c0/tot, c1/tot, c2/tot
    f = lambda tt: c0 + c1*tt + c2*tt/(1 + kk*tt)
    df = lambda tt: c1 + c2/(1 + kk*tt)**2
    return f, df, kind

cnt = {'U>=0': 0, 'U<0': 0}
viol = 0
min_gap = None
min_slack_mu_low = None
min_slack_mu_up = None
for trial in range(20000):
    J = random.choice([2, 2, 3, 4, 7])
    m = random.choice([2, 5, 14, 29, 30, 31, 100, 10**4])
    a = Fr(m, m + 1)
    xx = random.choice([rnd(0.001, 0.999), Fr(1, random.randint(2, 2000)), 1 - Fr(1, random.randint(2, 2000)),
                        rnd(0.001, 0.55)])
    tt = 1 - xx*xx
    D = (1 - a*xx)/tt
    sig = []; sigp_term = []; mus = []
    for j in range(J):
        f, df, kind = profile()
        ep = f(tt); s = 1/(1 + ep)
        s0 = 1/(1 + f(Fr(1)))
        # sigma'(x) = -eps'(x)/(1+eps)^2,  eps'(x) = -2x d eps/dt
        dsdx = 2*xx*df(tt)/(1 + ep)**2
        term = tt*dsdx/(2*xx)                       # t sigma_j'/(2x)
        muj = s0 + (s - s0)/(xx*xx)
        up = s*(1 + tt - s)/(1 - xx*xx*s)
        if not (s <= muj <= up):
            viol += 1
        if not (0 <= term <= s*(1 - s)):
            viol += 1
        if not (Fr(1, 2) <= s <= 1):
            viol += 1
        d1 = muj - s; d2 = up - muj
        min_slack_mu_low = d1 if min_slack_mu_low is None else min(min_slack_mu_low, d1)
        min_slack_mu_up = d2 if min_slack_mu_up is None else min(min_slack_mu_up, d2)
        sig.append(s); sigp_term.append(term); mus.append(muj)
    sigma = sum(sig); mu = sum(mus)
    U = 2*a*xx - 1 + 2*xx*xx*D*sigma
    q = sum(s*(2 - s) for s in sig)
    mustar = sum(s*(1 + tt - s)/(1 - xx*xx*s) for s in sig)
    Br = a*sigma + xx*mu*U - 2*xx*D*(sigma + sum(sigp_term))
    L = a*sigma + xx*min(sigma*U, mustar*U) - 2*xx*D*q
    cnt['U>=0' if U >= 0 else 'U<0'] += 1
    if Br < L:
        viol += 1
    g = Br - L
    min_gap = g if min_gap is None else min(min_gap, g)
print(f'  20000 random configurations, cases: {cnt}; violations of any inequality: {viol}')
print(f'  smallest Br - L = {float(min_gap):.3e} (>= 0 required); smallest mu_j - sigma_j = {float(min_slack_mu_low):.3e};'
      f' smallest bound - mu_j = {float(min_slack_mu_up):.3e}')

# ------------------------------------------------------------------ Part 4
print('Part 4 (the min is needed; exact)')
# U < 0 example: small x.  With mu strictly between sigma and mu*, "x sigma U" is NOT a lower bound of x mu U.
a = Fr(29, 30); xx = Fr(1, 5); tt = 1 - xx*xx; D = (1 - a*xx)/tt
kk = Fr(1)                     # sigma_j = 1/(1 + k t) for both factors (extremal family), J = 2
s = 1/(1 + kk*tt); s0 = 1/(1 + kk)
mu = 2*(s0 + (s - s0)/(xx*xx)); sigma = 2*s
U = 2*a*xx - 1 + 2*xx*xx*D*sigma
print(f'  x = 1/5, sigma_j = 1/(1+t): U = {float(U):.4f} < 0;  x mu U = {float(xx*mu*U):.5f} < x sigma U = {float(xx*sigma*U):.5f}'
      f'  => for U < 0 one must use mu* (mu = mu* here: {mu == 2*s*(1 + tt - s)/(1 - xx*xx*s)})')
xx = Fr(4, 5); tt = 1 - xx*xx; D = (1 - a*xx)/tt
s = 1/(1 + kk*tt); mu = 2*(s0 + (s - s0)/(xx*xx)); sigma = 2*s
U = 2*a*xx - 1 + 2*xx*xx*D*sigma
print(f'  x = 4/5, same factors: U = {float(U):.4f} > 0;  x mu U = {float(xx*mu*U):.5f} > x sigma U = {float(xx*sigma*U):.5f}'
      f'  => for U >= 0 the lower bound is sigma U')
print('RESULT:', 'reduction verified, no violation' if viol == 0 and min_gap >= 0 else 'VIOLATION FOUND')
