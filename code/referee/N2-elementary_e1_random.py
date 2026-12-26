#!/usr/bin/env python3
"""N2-elementary, part (e), script 1: adversarial RANDOM search for a counterexample to the inequality of step 8

    LHS := a sigma + x min(sigma U, mu* U) - 2 x D q  > 0,
    U = 2ax - 1 + 2x^2 D sigma, D = (1-ax)/t, t = 1-x^2, a = m/(m+1),
    q = sum s_j(2-s_j), mu* = sum s_j(1+t-s_j)/(1-x^2 s_j), sigma = sum s_j,
    s_j in [s_min, 1], s_min = max(1/2, theta_m/(theta_m+t)), theta_m = (8m+4)/(3m^2), J >= 2.

Float64 (numpy), written so that x -> 1 and s_j -> 1 lose no precision: the variables are h = 1-x and w_j = 1-s_j
(1 - a x = delta + a h, t = h(2-h), 1 - x^2 s = w + s t, 1 - s_min = min(1/2, t/(theta+t))).
Sampling: m in a list that contains 29, 30, non-integers and very large values; J = 2..50; x uniform, x -> 0, x -> 1,
and the layer t = r*theta_m with r in (0,4); s_j at the boundary s_min, at 1, mixed corners, uniform, clustered.
Besides the minimum of LHS/sigma the script tests the two intermediate bounds of the hand proof:
    U >= 0:  LHS/sigma >= G(x) := a(1+2x^2) - x - 2xD[2 - s_min(1+2x^2)],
    U <  0:  LHS/sigma >= a - (9/2)x + 6ax^2.
Near x = 1 the quantities are of size D ~ delta/(2(1-x)) up to 1e13, so these two gaps are measured RELATIVELY,
gap/(1 + |LHS/sigma|), and the sample with the smallest gap is re-evaluated in exact rational arithmetic (a float is
an exact binary rational).  The point with the smallest LHS/sigma is re-evaluated exactly as well.
Usage: python3 N2-elementary_e1_random.py [seed]      (about 15 s; 8.96 million samples per seed)
"""
import sys
import numpy as np
from fractions import Fraction as Fr

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
rng = np.random.default_rng(seed)

def evaluate(m, h, W):
    """h: array (N,), W: array (N,J) of w_j = 1 - s_j.  Returns LHS/sigma, U, G, quadratic bound, s_min."""
    delta = 1.0/(m + 1.0); a = m/(m + 1.0)
    x = 1.0 - h
    t = h*(2.0 - h)
    D = (delta + a*h)/t
    S = 1.0 - W
    sigma = S.sum(axis=1)
    q = (S*(1.0 + W)).sum(axis=1)
    tt = t[:, None]
    mustar = (S*(tt + W)/(W + S*tt)).sum(axis=1)
    U = 2*a*x - 1 + 2*x*x*D*sigma
    LHS = a*sigma + x*np.minimum(sigma*U, mustar*U) - 2*x*D*q
    theta = (8*m + 4)/(3.0*m*m)
    wmax = np.minimum(0.5, t/(theta + t))          # 1 - s_min
    smin = 1.0 - wmax
    G = a*(1 + 2*x*x) - x - 2*x*D*(2 - smin*(1 + 2*x*x))
    Q = a - 4.5*x + 6*a*x*x
    return LHS/sigma, U, G, Q, smin

def sample(m, J, N):
    theta = (8*m + 4)/(3.0*m*m)
    mode = rng.integers(0, 6, size=N)
    h = np.empty(N)
    u = rng.random(N)
    h[mode == 0] = u[mode == 0]                                   # uniform
    h[mode == 1] = 1.0 - 10.0**(-12*u[mode == 1])                 # x -> 0
    h[mode == 2] = 10.0**(-14*u[mode == 2])                       # x -> 1 (log scale down to 1e-14)
    r = 4.0*u[mode == 3]                                          # layer t = r theta
    tt = np.minimum(r*theta, 0.999)
    h[mode == 3] = tt/(1.0 + np.sqrt(1.0 - tt))                   # h = 1 - sqrt(1-t)
    h[mode == 4] = 1.0 - (0.3 + 0.3*u[mode == 4])                 # the region of the global minimum, x in (0.3,0.6)
    h[mode == 5] = 1.0 - 0.6*u[mode == 5]                         # x in (0,0.6): where U < 0 can occur
    h = np.clip(h, 1e-15, 1 - 1e-15)
    t = h*(2 - h)
    wmax = np.minimum(0.5, t/(theta + t))
    smode = rng.integers(0, 7, size=N)
    V = rng.random((N, J))
    Y = np.empty((N, J))                                          # Y in [0,1]: w = wmax*(1-Y), i.e. Y=0 <-> s = s_min
    Y[smode == 0] = 0.0
    Y[smode == 1] = 1.0
    Y[smode == 2] = V[smode == 2]
    Y[smode == 3] = (V[smode == 3] < 0.5)
    Y[smode == 4] = V[smode == 4]**6
    Y[smode == 5] = 1.0 - V[smode == 5]**6
    k = (smode == 6)
    Y[k] = np.where(rng.random((k.sum(), J)) < 0.8, 0.0, V[k])
    W = wmax[:, None]*(1.0 - Y)
    return h, W

ms = [29, 29.000001, 29.5, 30, 30.5, 31, 33, 37, 45, 60, 100, 300, 1000, 1e4, 1e6, 1e9]
Js = [2, 2, 2, 3, 3, 4, 5, 6, 8, 11, 17, 26, 37, 50]
N = 40000
best = (np.inf, None)
worst_gapG = (np.inf, None); worst_gapQ = (np.inf, None)
count = 0; nneg = 0; nUneg = 0
per_m = {}
for m in ms:
    bm = (np.inf, None)
    for J in Js:
        h, W = sample(m, J, N)
        val, U, G, Q, smin = evaluate(m, h, W)
        count += N
        nneg += int((val <= 0).sum())
        pos = U >= 0
        nUneg += int((~pos).sum())
        gG = np.where(pos, (val - G)/(1 + np.abs(val)), np.inf)
        gQ = np.where(~pos, (val - Q)/(1 + np.abs(val)), np.inf)
        iG = int(np.argmin(gG)); iQ = int(np.argmin(gQ))
        if gG[iG] < worst_gapG[0]:
            worst_gapG = (float(gG[iG]), dict(m=m, h=float(h[iG]), W=W[iG].tolist()))
        if gQ[iQ] < worst_gapQ[0]:
            worst_gapQ = (float(gQ[iQ]), dict(m=m, h=float(h[iQ]), W=W[iQ].tolist()))
        i = int(np.argmin(val))
        rec = (float(val[i]), dict(m=m, J=J, x=1 - h[i], h=h[i], s=(1 - W[i]).tolist(), U=float(U[i]), smin=float(smin[i])))
        if rec[0] < bm[0]: bm = rec
        if rec[0] < best[0]: best = rec
    per_m[m] = bm
    print(f'm = {m:<12g} min LHS/sigma = {bm[0]:.10f} at J = {bm[1]["J"]}, x = {bm[1]["x"]:.6f}, U = {bm[1]["U"]:+.4f},'
          f' s_min = {bm[1]["smin"]:.4f}, s = {np.round(bm[1]["s"][:4], 4).tolist()}{"..." if bm[1]["J"] > 4 else ""}')
print(f'\nsamples: {count}; samples with U < 0: {nUneg}; samples with LHS <= 0: {nneg}')
print(f'smallest LHS/sigma found: {best[0]:.12f} at {best[1]}')
print(f'smallest relative (LHS/sigma - G(x)) over samples with U >= 0: {worst_gapG[0]:.3e}   (hand proof claims >= 0)')
print(f'smallest relative (LHS/sigma - (a - 4.5x + 6ax^2)) over samples with U < 0: {worst_gapQ[0]:.3e}   (hand proof claims >= 0)')

# exact re-evaluation of the overall best point (rational numbers close to the floats)
def exact_lhs(m, x, s):
    a = Fr(m)/(Fr(m) + 1)
    t = 1 - x*x
    D = (1 - a*x)/t
    sigma = sum(s)
    q = sum(v*(2 - v) for v in s)
    mustar = sum(v*(1 + t - v)/(1 - x*x*v) for v in s)
    U = 2*a*x - 1 + 2*x*x*D*sigma
    return (a*sigma + x*min(sigma*U, mustar*U) - 2*x*D*q)/sigma, U

def exact_gaps(rec):
    """exact LHS/sigma - G and LHS/sigma - (a - 4.5x + 6ax^2) at a float sample (floats are exact binary rationals)"""
    m = Fr(rec['m']); h = Fr(rec['h']); x = 1 - h; a = m/(m + 1); t = 1 - x*x; D = (1 - a*x)/t
    theta = (8*m + 4)/(3*m*m); smin = max(Fr(1, 2), theta/(theta + t))
    s = [min(Fr(1), max(smin, 1 - Fr(w))) for w in rec['W']]
    val, U = exact_lhs(m, x, s)
    G = a*(1 + 2*x*x) - x - 2*x*D*(2 - smin*(1 + 2*x*x))
    Q = a - Fr(9, 2)*x + 6*a*x*x
    return val, U, val - G, val - Q

v, U, gG, gQ = exact_gaps(worst_gapG[1])
print(f'  exact at the worst U >= 0 sample (m = {worst_gapG[1]["m"]}, 1-x = {worst_gapG[1]["h"]:.3e}): U = {float(U):.3e},'
      f' LHS/sigma = {float(v):.6e}, LHS/sigma - G = {float(gG):.3e} (sign: {"+" if gG >= 0 else "-"})')
exG = (gG >= 0)
v, U, gG2, gQ = exact_gaps(worst_gapQ[1])
print(f'  exact at the worst U < 0 sample (m = {worst_gapQ[1]["m"]}, x = {1 - worst_gapQ[1]["h"]:.6f}): U = {float(U):.3e},'
      f' LHS/sigma = {float(v):.6e}, LHS/sigma - quadratic = {float(gQ):.3e} (sign: {"+" if gQ >= 0 else "-"})')
exQ = (gQ >= 0)

b = best[1]
mF = Fr(b['m']).limit_denominator(10**6); xF = Fr(b['x']).limit_denominator(10**9)
thetaF = (8*mF + 4)/(3*mF*mF); sminF = max(Fr(1, 2), thetaF/(thetaF + 1 - xF*xF))
sF = [max(sminF, min(Fr(1), Fr(v).limit_denominator(10**9))) for v in b['s']]
val, U = exact_lhs(mF, xF, sF)
print(f'exact re-evaluation at m = {mF}, x = {xF}, J = {len(sF)}: LHS/sigma = {float(val):.12f}, U = {float(U):+.6f}')
print('RESULT:', 'no counterexample' if nneg == 0 and worst_gapG[0] > -1e-12 and worst_gapQ[0] > -1e-12 and exG and exQ
      else 'PROBLEM FOUND')
