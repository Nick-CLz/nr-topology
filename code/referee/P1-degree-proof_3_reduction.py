#!/usr/bin/env python3
"""Checker P1, script 3: the reduction in the proof of Proposition 8.5(ii).

    python3 P1-degree-proof_3_reduction.py degree_examples.json

(a) exact, in Q(i): for y_i = z_i^d with Gaussian rational z_i and d = 1, 2, 4 all d-th roots are Gaussian rational.  With arbitrary positive
    rational c_{k,p} the identities sum_j x_j^k g_k(|x_j|^2) = d sum_i y_i^{k'} h_{k'}(|y_i|^2) (k = d k') and sum_j x_j^k = 0 (d does not divide k),
    the degrees, k' <= N and the number of coordinates are tested; repeated y_i are included.
(b) the decomposition n = d N + r: every n from 45 to 300000, and the end points of the ranges for d = 2^i, i <= 40.
(c) positive c_{k,p} for given numbers with both signs: the explicit choice used here.
(d) 60 digits: the full systems for the end points n = 45, 59, 60, 118, 119, 236, 237, 472 of the ranges and some n in between:
    n coordinates, deg g_k <= n-1-k, all coefficients >= 0, g_k(0) > 0, residuals of all n-1 equations.
"""
import json, random, sys
from fractions import Fraction as F
import mpmath as mp

rnd = random.Random(103)
mul = lambda a, b: (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def pw(a, k):
    r = (F(1), F(0))
    for _ in range(k): r = mul(r, a)
    return r

# (a) ---------------------------------------------------------------------------------------------
cnt = 0
for d in (1, 2, 4):
    unit = {1: (F(1), F(0)), 2: (F(-1), F(0)), 4: (F(0), F(1))}[d]            # primitive d-th root of unity
    for _ in range(12):
        N = rnd.randint(2, 5); z = [(F(rnd.randint(-9, 9), rnd.randint(1, 9)), F(rnd.randint(1, 9), rnd.randint(1, 9))) for _ in range(N)]
        if rnd.random() < .5: z[-1] = z[0]                                     # repeated numbers
        y = [pw(a, d) for a in z]
        for r in range(1, d + 1):
            n = d * N + r; x = [mul(a, pw(unit, l)) for a in z for l in range(d)] + [(F(0), F(0))] * r; assert len(x) == n
            c = {kk: [F(rnd.randint(1, 20), rnd.randint(1, 20)) for _ in range(N - kk + 1)] for kk in range(1, N + 1)}
            for k in range(1, n):
                if k % d: g = {0: F(1)}
                else:
                    kk = k // d; assert 1 <= kk <= N; g = {d * p: v for p, v in enumerate(c[kk])}
                assert max(g) <= n - 1 - k and g[0] > 0 and min(g.values()) > 0
                E = [F(0), F(0)]
                for a in x:
                    t = a[0] ** 2 + a[1] ** 2; gv = sum(v * t ** q for q, v in g.items()); b = pw(a, k); E[0] += b[0] * gv; E[1] += b[1] * gv
                if k % d: assert E == [0, 0]
                else:
                    G = [F(0), F(0)]
                    for a in y:
                        t = a[0] ** 2 + a[1] ** 2; hv = sum(v * t ** q for q, v in enumerate(c[kk])); b = pw(a, kk); G[0] += b[0] * hv; G[1] += b[1] * hv
                    assert E == [d * G[0], d * G[1]]
                cnt += 1
print(f'(a) reduction identities in Q(i), d = 1, 2, 4: {cnt} cases, exact')

# (b) ---------------------------------------------------------------------------------------------
def split(n):
    """d = 2^i with 59 d + 1 <= n <= 118 d; the ranges for consecutive i are adjacent"""
    d = 1
    while not 59 * d + 1 <= n <= 118 * d: d *= 2; assert d < 2 * n
    N = (n - 1) // d; return d, N, n - d * N
seen = set()
for n in range(60, 300001):
    d, N, r = split(n); assert n == d * N + r and 1 <= r <= d and 59 <= N <= 117; seen.add(N)
assert seen == set(range(59, 118))
for i in range(41):
    d = 2 ** i; assert split(59 * d + 1) == (d, 59, 1) and split(118 * d) == (d, 117, d) and 59 * (2 * d) + 1 == 118 * d + 1
print('(b) n = d N + r, d = 2^i, 1 <= r <= d, 59 <= N <= 117: every n in 60..300000, end points for i <= 40; the ranges are disjoint and adjacent')

# (c), (d) ---------------------------------------------------------------------------------------
mp.mp.dps = 60
def positive(S):
    """positive c with sum c_p S_p = 0, if S has both signs; c = 1 for S = (0) (the case k = m)"""
    a = mp.fsum(v for v in S if v > 0); b = -mp.fsum(v for v in S if v < 0); assert a > 0 and b > 0
    return [b if v > 0 else a if v < 0 else mp.mpf(1) for v in S]
J = json.load(open(sys.argv[1], encoding='utf-8')); D = mp.mpf(J['unit'])
def vector(N, m):
    e = [e for e in J['examples'] if (e['N'], e['order']) == (N, m)]; assert len(e) == 1; e = e[0]
    t = [mp.mpf(T) / D for _, T in e['pairs']]; r = [mp.mpf(R) / D for R, _ in e['pairs']]; f = e['free']; psi = [2 * mp.atan(x) for x in t]
    rest = e['positive'][0] * (e['positive'][1] / D) ** m + (0 if e['negative'] is None else (-1) ** m * (e['negative'] / D) ** m)
    rest += mp.fsum(2 * (-1) ** m * r[j] ** m * mp.cos(m * psi[j]) for j in range(len(r)) if j != f)
    q = -rest / (2 * (-1) ** m * mp.cos(m * psi[f])); assert q > 0; r[f] = mp.root(q, m); assert abs(r[f] - e['pairs'][f][0] / D) < 1e-7
    y = [mp.mpc(e['positive'][1] / D)] * e['positive'][0] + ([] if e['negative'] is None else [mp.mpc(-e['negative'] / D)])
    for a, b in zip(r, psi): y += [-a * mp.expj(b), -a * mp.expj(-b)]
    assert len(y) == N; return y
def polys(y, m):
    ay = [abs(v) ** 2 for v in y]; col = [[mp.mpf(1)] * len(y)]
    for _ in range(m): col.append([u * v for u, v in zip(col[-1], ay)])
    z = [mp.mpc(1)] * len(y); h = {}
    for k in range(1, m + 1):
        z = [u * v for u, v in zip(z, y)]; S = [mp.fsum(u.real * v for u, v in zip(z, col[p])) for p in range(m - k + 1)]
        if k == m: assert abs(S[0]) < mp.mpf(10) ** -55; h[k] = [mp.mpf(1)]
        else: h[k] = positive(S)
    return h
cases = [45, 46, 52, 58, 59, 60, 61, 118, 119, 120, 236, 237, 240, 472]; worst = mp.mpf(0)
for n in cases:
    if n < 60: d, N, r, m = 1, n, 0, n - 1
    else: d, N, r = split(n); m = N
    y = vector(N, m); h = polys(y, m); x = [mp.root(abs(v), d) * mp.expj((mp.arg(v) + 2 * mp.pi * l) / d) for v in y for l in range(d)] + [mp.mpc(0)] * r; assert len(x) == n
    ax = [abs(v) for v in x]; assert (min(ax) == 0) if r else (max(ax) - min(ax) > mp.mpf('0.01'))      # not a regular n-gon
    td = [v ** (2 * d) for v in ax]; z = [mp.mpc(1)] * n; res = mp.mpf(0)
    for k in range(1, n):
        z = [u * v for u, v in zip(z, x)]
        if k % d: g = [mp.mpf(1)]
        else: g = h[k // d]
        assert d * (len(g) - 1) <= n - 1 - k and min(g) > 0
        val = []
        for u, t in zip(z, td):
            s = mp.mpf(0)
            for c in reversed(g): s = s * t + c
            val.append(u * s)
        res = max(res, abs(mp.fsum(val)) / mp.fsum(abs(v) for v in val))
    worst = max(worst, res); print(f'(d) n = {n}: d = {d}, N = {N}, r = {r}, order {m}; largest relative residual of the {n - 1} equations {mp.nstr(res, 2)}', flush=True)
assert worst < mp.mpf(10) ** -45
print('all assertions passed')
