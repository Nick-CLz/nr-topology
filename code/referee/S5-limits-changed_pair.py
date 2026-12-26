#!/usr/bin/env python3
"""S5-limits-changed_pair.py  --  referee checks for Section 3 (sec:pair) of paper/main.tex.

What is tested (n in {2,3,4,7,19,100}; mpmath, 50 digits unless said otherwise):
  [P1] eq:Vcosh equals the definition eq:V for random radial data (random positive values phi_k(r), phi_k(s));
       V(r,s,th) = V(s,r,th) = V(r,s,-th);  K(R,R,.) = F_n,  K(0,R,.) = 1,  V(r,r,.) = F_n.
  [P2] the algebra behind eq:directed / eq:pairidentity, WITHOUT assuming that x is a solution:
         sum_{pairs in N} 2 phi_m(r_i) phi_m(r_j) V(r_i,r_j,th_i-th_j) + (n-n') sum_{i in N} phi_m(r_i)^2
           = sum_{i in N} phi_m(r_i)^2 sum_k (2 c_k / phi_k(r_i)) Re( e^{-ik th_i} E_k(x) ),   E_k = sum_j phi_k(r_j) e^{ik th_j}.
       For a solution the right-hand side vanishes, which is eq:pairidentity.  Tested for three radial systems
       (NR with shift H, S_inf, S_alpha) on configurations with points at the origin (arbitrary angles),
       repeated points and equal radii.  This is the identity on which prop:criterion rests.
  [P3] eq:VH: V_f computed from eq:V with the multinomial f_k of eq:fk equals
       cosh(m log(r/s)) + 2 sum c_k cosh(L_k) cos k th with L_k = log h_k(Y_H(r))/h_k(Y_H(s)).
  [P4] paragraph after def:PC:  V_0(r,s,th) - V_0(e^{|log r|}, e^{|log s|}, th)
         = cosh(m log(r/s)) - cosh(m(|log r|-|log s|)) >= 0, = 0 for same-sign logs;
       V_0(r,1/r,th) = cosh(2m log r) - 1 + F_n(th);   V_0(1/r,1/s,th) = V_0(r,s,th).
  [P5] rem:forced: the weights are not forced: with arbitrary positive weights lambda_i in place of phi_m(r_i)^2
       the same manipulation gives an identity (checked in the non-solution form as in [P2]).
  [P6] regular n-gon: all pair terms vanish (V = F_n at a Fejer zero), consistent with prop:criterion.
No absolute paths; nothing is written to disk.  Run time: about two minutes (dominated by n = 100 in [P2]).
"""
import os
import sys
import random
from math import comb, factorial

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

mp.mp.dps = 50
NS = [2, 3, 4, 7, 19, 100]
random.seed(4242)
FAIL = []
TOL = mp.mpf(10) ** -35


def check(name, ok, info=''):
    tag = 'ok  ' if ok else 'FAIL'
    if not ok:
        FAIL.append(name)
    print(f'  [{tag}] {name} {info}')


def rnd(a, b):
    return mp.mpf(random.uniform(a, b))


def c(n, k):
    return 1 - mp.mpf(k) / n


def fejer(n, th):
    return 1 + 2 * mp.fsum(c(n, k) * mp.cos(k * th) for k in range(1, n))


# ---- radial systems: each returns the list [phi_1(r), ..., phi_m(r)]
def phi_NR(m, H):
    def f(r):
        A = H + 1 + r * r
        return [mp.fsum(mp.mpf(factorial(m)) / (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))
                        * r ** (2 * b + k) * A ** (m - 2 * b - k) for b in range((m - k) // 2 + 1)) for k in range(1, m + 1)]
    return f


def phi_inf(m):
    return lambda r: [r ** (2 * m - k) for k in range(1, m + 1)]


def phi_alpha(m, alpha):
    return lambda r: [r ** k * (alpha + r * r) ** (m - k) for k in range(1, m + 1)]


def K_def(n, pr, pR, th):
    """directed kernel from eq:K; pr, pR = lists phi_k(r), phi_k(R); pr = zeros for r = 0."""
    m = n - 1
    return 1 + 2 * mp.fsum(c(n, k) * pr[k - 1] / pR[k - 1] * mp.cos(k * th) for k in range(1, m + 1))


def V_def(n, pr, ps, th):
    """pair kernel from the definition eq:V."""
    return (ps[-1] ** 2 * K_def(n, pr, ps, th) + pr[-1] ** 2 * K_def(n, ps, pr, th)) / (2 * pr[-1] * ps[-1])


def V_cosh(n, pr, ps, th):
    """pair kernel from eq:Vcosh."""
    m = n - 1
    Lam = [mp.log(a / b) for a, b in zip(pr, ps)]
    return mp.cosh(Lam[-1]) + 2 * mp.fsum(c(n, k) * mp.cosh(Lam[k - 1] - Lam[-1]) * mp.cos(k * th) for k in range(1, m + 1))


print('== [P1] eq:Vcosh vs definition eq:V; symmetries; diagonal values')
for n in NS:
    m = n - 1
    w = mp.mpf(0)
    for _ in range(20):
        pr = [mp.exp(rnd(-8, 8)) for _ in range(m)]       # arbitrary positive values: nothing but positivity is used
        ps = [mp.exp(rnd(-8, 8)) for _ in range(m)]
        th = rnd(-7, 7)
        a, b = V_def(n, pr, ps, th), V_cosh(n, pr, ps, th)
        sc = abs(a) + abs(b) + 1
        w = max(w, abs(a - b) / sc, abs(V_def(n, ps, pr, th) - a) / sc, abs(V_def(n, pr, ps, -th) - a) / sc)
        w = max(w, abs(K_def(n, pr, pr, th) - fejer(n, th)), abs(K_def(n, [0] * m, pr, th) - 1),
                abs(V_def(n, pr, pr, th) - fejer(n, th)))
    check(f'n={n:3d} P1', w < TOL, f'max scaled err {mp.nstr(w, 3)}')

print('== [P2] pair identity in non-solution form (points at 0, repeated points, equal radii) for NR(H), S_inf, S_alpha')


def pair_identity_defect(n, phi, rs, ths, weights=None):
    """returns (lhs - rhs)/scale for the identity in the docstring; weights=None means phi_m(r_i)^2."""
    m = n - 1
    Nset = [i for i in range(n) if rs[i] > 0]
    nprime = len(Nset)
    P = {i: phi(rs[i]) for i in Nset}
    lam = {i: (P[i][-1] ** 2 if weights is None else weights[i]) for i in Nset}
    zero = [mp.mpf(0)] * m
    # E_k of the configuration (points at the origin contribute 0 whatever their angle)
    E = [mp.fsum(P[j][k - 1] * mp.expj(k * ths[j]) for j in Nset) for k in range(1, m + 1)]
    lhs = mp.mpf(0)
    for a in range(nprime):
        for b in range(a + 1, nprime):
            i, j = Nset[a], Nset[b]
            # ordered contributions lam_i K(r_j, r_i, th_j - th_i) + lam_j K(r_i, r_j, th_i - th_j)
            lhs += lam[i] * K_def(n, P[j], P[i], ths[j] - ths[i]) + lam[j] * K_def(n, P[i], P[j], ths[i] - ths[j])
    pairV = mp.mpf(0)
    if weights is None:
        for a in range(nprime):
            for b in range(a + 1, nprime):
                i, j = Nset[a], Nset[b]
                pairV += 2 * P[i][-1] * P[j][-1] * V_def(n, P[i], P[j], ths[i] - ths[j])
    rhs = mp.fsum(lam[i] * mp.fsum(2 * c(n, k) / P[i][k - 1] * mp.re(mp.expj(-k * ths[i]) * E[k - 1]) for k in range(1, m + 1))
                  for i in Nset) - (n - nprime) * mp.fsum(lam[i] for i in Nset)
    # also the directed identity for each i:  sum_j K(r_j, r_i, th_j - th_i) - n  = sum_k (2c_k/phi_k(r_i)) Re(e^{-ik th_i} E_k)
    dmax = mp.mpf(0)
    for i in Nset:
        tot = mp.fsum(K_def(n, (P[j] if rs[j] > 0 else zero), P[i], ths[j] - ths[i]) for j in range(n))
        d = tot - n - mp.fsum(2 * c(n, k) / P[i][k - 1] * mp.re(mp.expj(-k * ths[i]) * E[k - 1]) for k in range(1, m + 1))
        dmax = max(dmax, abs(d) / (abs(tot) + n))
    scale = abs(lhs) + abs(rhs) + 1
    out = [abs(lhs - rhs) / scale, dmax]
    if weights is None:
        out.append(abs(pairV - lhs) / scale)
    return max(out), nprime


for n in NS:
    m = n - 1
    systems = [('NR H=0', phi_NR(m, mp.mpf(0))), ('NR H=2.5', phi_NR(m, mp.mpf('2.5'))), ('S_inf', phi_inf(m)),
               ('S_alpha=0.7', phi_alpha(m, mp.mpf('0.7')))]
    if n == 100:
        systems = systems[1:3]                 # run time: two systems suffice at n = 100 (4950 pairs each)
    for name, phi in systems:
        w = mp.mpf(0)
        seen = set()
        ntr = 6 if n <= 19 else 1
        for trial in range(ntr):
            rs = [mp.exp(rnd(-1.0, 1.0)) for _ in range(n)]
            ths = [rnd(0, 2 * mp.pi) for _ in range(n)]
            # put zeros / repeats / equal radii
            nz = trial % 3 if n > 2 else trial % 2          # number of points at the origin
            for j in range(min(nz, n - 1)):
                rs[j] = mp.mpf(0)
            if n - nz >= 3 and trial % 2 == 1:
                rs[-1], ths[-1] = rs[-2], ths[-2]            # repeated nonzero point
            if n - nz >= 4:
                rs[-3] = rs[-2]                              # equal radii, different angles
            d, nprime = pair_identity_defect(n, phi, rs, ths)
            seen.add(nprime)
            w = max(w, d)
        check(f'n={n:3d} P2 {name:12s} (n\' values seen: {sorted(seen)})', w < TOL, f'max scaled defect {mp.nstr(w, 3)}')

print('== [P3] eq:VH: definition with multinomial f_k  vs  cosh formula through h_k(Y_H)')


def hk(m, k, y):
    return mp.fsum(mp.mpf(comb(m, b) * comb(m, b + k)) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1))


def V_H_formula(n, H, r, s, th):
    m = n - 1
    Yr, Ys = mp.acosh((H + 1 + r * r) / (2 * r)), mp.acosh((H + 1 + s * s) / (2 * s))
    return mp.cosh(m * mp.log(r / s)) + 2 * mp.fsum(c(n, k) * mp.cosh(mp.log(hk(m, k, Yr) / hk(m, k, Ys))) * mp.cos(k * th)
                                                     for k in range(1, m + 1))


for n in NS:
    m = n - 1
    w = mp.mpf(0)
    for H in [mp.mpf(0), mp.mpf('0.3'), mp.mpf(50)]:
        f = phi_NR(m, H)
        for _ in range(4 if n <= 19 else 2):
            r, s, th = mp.exp(rnd(-2, 2)), mp.exp(rnd(-2, 2)), rnd(-7, 7)
            a, b = V_def(n, f(r), f(s), th), V_H_formula(n, H, r, s, th)
            w = max(w, abs(a - b) / (abs(a) + abs(b) + 1))
    check(f'n={n:3d} P3', w < TOL, f'max scaled err {mp.nstr(w, 3)}')

print('== [P4] paragraph after def:PC')
for n in NS:
    m = n - 1
    w = mp.mpf(0)
    ok_sign = True
    for trial in range(6 if n <= 19 else 4):
        r, s, th = mp.exp(rnd(-2, 2)), mp.exp(rnd(-2, 2)), rnd(-7, 7)
        if trial % 2 == 1:
            # radii close to each other and to 1, so that cosh(m log(r/s)) does not swamp the cosine sum
            # (both sign patterns of (log r, log s) occur)
            r, s = mp.exp(rnd(-1, 1) / (2 * n)), mp.exp(rnd(-1, 1) / (2 * n))
        R, S = mp.exp(abs(mp.log(r))), mp.exp(abs(mp.log(s)))
        V1, V2 = V_H_formula(n, 0, r, s, th), V_H_formula(n, 0, R, S, th)
        br = mp.cosh(m * mp.log(r / s)) - mp.cosh(m * (abs(mp.log(r)) - abs(mp.log(s))))
        sc = abs(V1) + abs(V2) + 1
        w = max(w, abs(V1 - V2 - br) / sc)
        if br < -TOL * sc:
            ok_sign = False
        if mp.log(r) * mp.log(s) > 0 and abs(br) > TOL * sc:
            ok_sign = False
        # inversion symmetry
        w = max(w, abs(V_H_formula(n, 0, 1 / r, 1 / s, th) - V1) / sc)
        # s = 1/r
        V3 = V_H_formula(n, 0, r, 1 / r, th)
        w = max(w, abs(V3 - (mp.cosh(2 * m * mp.log(r)) - 1 + fejer(n, th))) / (abs(V3) + 1))
    check(f'n={n:3d} P4', w < TOL and ok_sign, f'max scaled err {mp.nstr(w, 3)}')

print('== [P5] arbitrary positive weights lambda_i (rem:forced)')
for n in [2, 3, 4, 7, 19]:
    m = n - 1
    phi = phi_NR(m, mp.mpf('0.8'))
    rs = [mp.exp(rnd(-1, 1)) for _ in range(n)]
    ths = [rnd(0, 2 * mp.pi) for _ in range(n)]
    if n >= 3:
        rs[0] = mp.mpf(0)
    lam = [mp.exp(rnd(-3, 3)) for _ in range(n)]
    d, nprime = pair_identity_defect(n, phi, rs, ths, weights=lam)
    check(f'n={n:3d} P5 (n\'={nprime})', d < TOL, f'scaled defect {mp.nstr(d, 3)}')

print('== [P6] regular n-gon: every pair term is F_n at a Fejer zero, i.e. 0; the sum of directed kernels is n')
for n in NS:
    m = n - 1
    phi = phi_NR(m, mp.mpf('1.5'))
    R = mp.mpf('1.9')
    pR = phi(R)
    w = max(abs(V_def(n, pR, pR, 2 * mp.pi * l / n)) for l in range(1, n))
    tot = mp.fsum(K_def(n, pR, pR, 2 * mp.pi * l / n) for l in range(n))
    check(f'n={n:3d} P6', w < TOL and abs(tot - n) < TOL, f'max |pair term| {mp.nstr(w, 3)}')

print()
print('RESULT:', 'ALL CHECKS PASSED' if not FAIL else f'{len(FAIL)} FAILED: {FAIL}')
