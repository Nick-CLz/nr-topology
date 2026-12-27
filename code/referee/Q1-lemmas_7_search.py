#!/usr/bin/env python3
"""Q1-lemmas, script 7: search for a counterexample to Proposition 8.5(i) over ALL admissible systems at once.

x is a zero of some system with polynomials g_k != 0 with nonnegative coefficients and deg g_k <= n-1-k if and only if for
every k = 1..n-1 the point 0 lies in the convex hull of the numbers S_{k,p} = sum_j x_j^k |x_j|^{2p}, 0 <= p <= n-1-k.
For x invariant under complex conjugation these numbers are real, and the condition is margin(x) >= 0 with
   margin(x) = min_k min( max_p s_{k,p}, max_p (-s_{k,p}) ),   s_{k,p} = S_{k,p} / sum_j |x_j|^{k+2p} .
The margin is maximised (smoothed objective, BFGS, random starting points with a multiple positive coordinate, pairs of
conjugate numbers and a negative coordinate).  Regular n-gons have margin 0.
Control: for the vector for n = 45 in the file degree_examples.json (an irregular zero) the same function gives a positive
margin over k <= n-2, and S_{n-1,0} = 0.
Run: python3 Q1-lemmas_7_search.py [degree_examples.json]      (about 50 s)
"""
import json
import math
import os
import sys
import time
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(2)


def ratios(lr, ps, sg, mu, lx, K):
    out = []
    for k, p in K:
        e = k+2*p
        A = 2*np.exp(np.outer(e, lr))
        num, den = A@np.cos(k*ps), A.sum(1)
        if len(sg):
            B = mu*np.exp(np.outer(e, lx))
            num, den = num+B@(sg**k), den+B.sum(1)
        out.append(num/den)
    return out


def margin(*a):
    return min(min(s.max(), -s.min()) for s in ratios(*a))


def soft(v, q, sg, mu, K, beta):
    v = np.concatenate([np.clip(v[:q], -3, 3), v[q:2*q], np.clip(v[2*q:], -3, 3)])
    t = []
    for s in ratios(v[:q], v[q:2*q], sg, mu, v[2*q:], K):
        for sign in (1, -1):
            a = beta*sign*s
            M = a.max()
            t.append((M+math.log(np.exp(a-M).sum()))/beta if len(s) > 1 else sign*s[0])
    t = -beta*np.array(t)
    M = t.max()
    return (M+math.log(np.exp(t-M).sum()))/beta


def irregularity(z):
    n, r = len(z), np.abs(z)
    a = np.sort(np.angle(z) % (2*np.pi))
    gap = np.diff(np.concatenate([a, [a[0]+2*np.pi]]))
    return max((r.max()-r.min())/r.max(), np.abs(gap-2*np.pi/n).max())


total = time.time()
for n in range(4, 11):
    m = n-1
    K = [(k, np.arange(0, m-k+1)) for k in range(1, m+1)]
    best, irr_best, runs, t0 = -9.0, -9.0, 0, time.time()
    while time.time()-t0 < 6.5:
        c, neg = int(rng.integers(0, n//2+1)), int(rng.integers(0, 2))
        if (n-c-neg) % 2:
            neg = 1-neg
        q = (n-c-neg)//2
        if q < 1:
            continue
        runs += 1
        sg = np.array(([1.0] if c else [])+([-1.0] if neg else []))
        mu = np.array(([float(c)] if c else [])+([1.0] if neg else []))
        if rng.random() < .6:
            ps, sig = np.sort(rng.uniform(0, math.pi, q)), .2
        else:
            ps, sig = 2*math.pi/n*np.arange(1, q+1)+rng.normal(0, .08, q), .08
        v = np.concatenate([rng.normal(0, sig, q), ps, rng.normal(0, sig, len(sg))])
        for beta in (10, 40, 160, 640, 2560):
            v = minimize(soft, v, args=(q, sg, mu, K, beta), method='BFGS', options=dict(maxiter=40, gtol=1e-9)).x
        v = np.concatenate([np.clip(v[:q], -3, 3), v[q:2*q], np.clip(v[2*q:], -3, 3)])
        M = margin(v[:q], v[q:2*q], sg, mu, v[2*q:], K)
        z = np.concatenate([np.exp(v[:q]+1j*v[q:2*q]), np.exp(v[:q]-1j*v[q:2*q])]+[np.full(int(u), s_*math.exp(l_)) for u, s_, l_ in zip(mu, sg, v[2*q:])])
        best = max(best, M)
        if irregularity(z) > .02:
            irr_best = max(irr_best, M)
    print('n = %2d: %3d runs, largest margin %.1e (regular n-gon: 0), largest margin of an irregular point %.3f' % (n, runs, best, irr_best), flush=True)
    assert best < 1e-9 and irr_best < 0

here = os.path.dirname(os.path.abspath(__file__))
path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, '..', 'degree_examples.json')
if os.path.exists(path):
    J = json.load(open(path, encoding='utf-8'))
    D = J['unit']
    ex = [e for e in J['examples'] if (e['N'], e['order']) == (45, 44)][0]
    n, m = 45, 44
    lr = np.array([math.log(R/D) for R, T in ex['pairs']])
    ps = np.array([math.pi-2*math.atan2(T, D) for R, T in ex['pairs']])                # -r e^{+-i psi} = r e^{+-i(pi-psi)}
    sg, mu = np.array([1.0, -1.0]), np.array([float(ex['positive'][0]), 1.0])
    lx = np.array([math.log(ex['positive'][1]/D), math.log(ex['negative']/D)])
    fr = ex['free']
    rest = mu@(sg**m*np.exp(m*lx))+2*sum(math.exp(m*lr[j])*math.cos(m*ps[j]) for j in range(len(lr)) if j != fr)
    lr[fr] = math.log(-rest/(2*math.cos(m*ps[fr])))/m                                  # S_{m,0} = 0
    K = [(k, np.arange(0, m-k+1)) for k in range(1, m)]
    M = margin(lr, ps, sg, mu, lx, K)
    s44 = ratios(lr, ps, sg, mu, lx, [(m, np.arange(0, 1))])[0][0]
    print('control, irregular zero for n = 45 from the data file: margin over k <= 43: %+.2e, |s_{44,0}| = %.0e' % (M, abs(s44)))
    assert M > 1e-5 and abs(s44) < 1e-14
else:
    print('control skipped: data file not found')
print('total %.0f s' % (time.time()-total))
print('ALL OK')
