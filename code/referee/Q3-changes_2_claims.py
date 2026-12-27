#!/usr/bin/env python3
"""Q3-changes, script 2: exact checks of the statements in the changed passages of the new version of paper/main.tex.

usage:  python3 Q3-changes_2_claims.py [degree_examples.json]      (default: ../degree_examples.json next to this folder)

Everything marked EXACT uses integers or rational numbers only.  About 15 seconds, one core, no random numbers except in (g).
"""
import json
import math
import os
import random
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, '..', 'degree_examples.json')


def say(name, value, kind='EXACT'):
    print('ok  %-9s %s: %s' % (kind, name, value), flush=True)


def c(n, k):
    return F(n - k, n)


# ------------------------------------------------------------------ (a) change 9: the example for n = 5
def cpow(z, k):
    u = (F(1), F(0))
    for _ in range(k):
        u = (u[0] * z[0] - u[1] * z[1], u[0] * z[1] + u[1] * z[0])
    return u


A, B, s, r = (F(55, 73), F(48, 73)), (F(-60, 229), F(221, 229)), F(1499, 1500), F(-99, 100)
assert A[0] ** 2 + A[1] ** 2 == 1 == B[0] ** 2 + B[1] ** 2
signs = []
for k in range(1, 5):
    v = [2 * cpow(A, k)[0] + 2 * s ** (k + 2 * p) * cpow(B, k)[0] + r ** k * abs(r) ** (2 * p) for p in (1400, 90, 0)]
    signs.append(''.join('+' if x > 0 else '-' for x in v))
    # positive rational coefficients a, b, c with a v0 + b v1 + c v2 = 0
    co = [F(1)] * 3
    R = sum(v)
    i = v.index(min(v)) if R > 0 else v.index(max(v))
    co[i] -= R / v[i]
    assert min(co) > 0 and sum(x * y for x, y in zip(co, v)) == 0
assert signs == ['++-', '+--', '-+-', '--+']
say('(a) n = 5, signs for p = 1400, 90, 0 and k = 1..4; positive rational combination exists for every k', signs)


# ------------------------------------------------------------------ (b) change 14: "If the functions u_k are omitted, the proof works only for n <= 5"
def ch(z):
    return (z + 1 / z) / 2


q = F(3, 2)
g = {1: lambda y: F(1), 2: lambda y: 1 + y ** 3, 3: lambda y: F(1), 4: lambda y: 1 + y, 5: lambda y: F(1)}
V = ch(q ** 5) + sum(2 * c(6, k) * ch(q ** (k - 5) * g[k](F(3, 2)) / g[k](F(2, 3))) * (-1) ** k for k in range(1, 6))
assert V == F(-1043, 5184)
say('(b) n = 6: V for g_1=g_3=g_5=1, g_2=1+y^3, g_4=1+y, r^2=3/2, s^2=2/3, theta=pi', V)
# The same family for every n >= 6: g_k = 1 for odd k, g_k = 1 + y^(m-k) for even k, s = 1/r.  Then L_k = -(m-k) tau for odd k and L_k = 0 for even k, and
#   V(theta = pi) = e_n/n + sum_{i>=1} (m tau)^(2i)/(2i)! (1 - S_i),   S_i = 2 sum_{k odd < m} c_k (1-k/m)^(2i),  e_n = 1 (n odd) or 0 (n even).
# With m tau = 1:  V <= e_n/n + (1 - S_1)/2 + (cosh 1 - 3/2), and S_1 increases along even n and along odd n.
cosh1 = sum(F(1, math.factorial(2 * i)) for i in range(12)) + F(1, math.factorial(23))          # upper bound for cosh 1
S1 = {n: 2 * sum(c(n, k) * F(n - 1 - k, n - 1) ** 2 for k in range(1, n - 1, 2)) for n in range(4, 401)}
bound = {n: (F(1, n) if n % 2 else 0) + (1 - S1[n]) / 2 + cosh1 - F(3, 2) for n in S1}
assert all(bound[n] < 0 for n in range(6, 401)) and all(S1[n + 2] > S1[n] for n in range(4, 399))
say('(b) V < 0 at theta = pi, m tau = 1 for this family, n = 6..400 (S_1 increases with n, so for every n >= 6)',
    'largest bound %.4f at n = %d' % max((float(bound[n]), n) for n in range(6, 401)))
for n in (6, 7, 8, 9, 10):                                   # direct evaluation with rational e^tau, theta = pi
    m = n - 1
    x = F(round(math.exp(1 / m) * 1000), 1000)
    val = ch(x ** m) + sum(2 * c(n, k) * (-1) ** k * (ch(x ** (m - k)) if k % 2 else 1) for k in range(1, n))
    assert val < 0
    say('(b) direct evaluation, n = %d, e^tau = %s' % (n, x), '%.4f' % float(val))
# control: for n <= 5 the coefficients of (40) keep the bracket positive
assert 1 - sum(2 * c(3, k) * F(2 - k, 2) ** 2 for k in (1,)) == F(2, 3) and 1 - sum(2 * c(4, k) * F(3 - k, 3) ** 2 for k in (1, 2)) == F(2, 9)
assert [2 * c(5, k) * F(4 - k, 4) ** 2 for k in (1, 2, 3)] == [F(9, 10), F(3, 10), F(1, 20)]
assert 2 * F(13, 20) ** 2 > F(9, 10) ** 2 and 1 - F(9, 10) - F(1, 20) == F(1, 20)
say('(b) the bracket in (40): 2/3 (n = 3), 2/9 (n = 4), coefficients 9/10, 3/10, 1/20 (n = 5); for n = 2 the sum is empty', 'as printed')

# ------------------------------------------------------------------ (c) change 14: the numbers for n <= 8, and the speeds for n = 10
for n in range(2, 200):
    m = n - 1
    al = [c(n, k) * (m - k) ** 2 for k in range(n)] + [F(0), F(0)]
    assert all(al[k] - 2 * al[k + 1] + al[k + 2] >= 0 for k in range(n)) and al[0] - 2 * al[1] + al[2] == 6 - F(10, n)
Q = {n: [2 * c(n, k) * F(n - 1 - k, n - 1) ** 4 for k in range(1, n)] + [F(0)] * (8 - n) for n in range(2, 9)}
assert [2401 * x for x in Q[8]] == [2268, F(1875, 2), 320, 81, 12, F(1, 2), 0]
assert all(Q[n][k] <= Q[n + 1][k] for n in range(2, 8) for k in range(7))
assert 2401 * sum(Q[8][1:]) == 1351
assert 1716 < 2401 * (Q[8][0] ** 2 / (8 * Q[8][1]) + Q[8][1] + sum(Q[8][3:])) < 1717
assert 1178 < 1296 * (Q[7][0] + sum(Q[7][2:])) < 1179
b2 = 2401 - 2401 * (Q[8][0] + sum(Q[8][2:]))
b3 = 7 ** 6 - 2 * sum(c(8, k) * (7 - k) ** 6 for k in range(1, 8) if k != 2)
assert b2 == F(-561, 2) and b3 == F(60207, 2) and (b2 / 24) ** 2 < 4 * F(19, 8) * b3 / 720 and 6 - F(10, 8) == F(19, 4)
say('(c) convexity (n < 200), 6 - 10/n, the seven numbers, 1351, 1717, 1179, 2681.5, -280.5, 30103.5, the discriminant', 'as printed')
sp = {k: F((9 - k) ** 2) for k in range(1, 10)}
sp.update({2: F(62), 4: F(33), 6: F(23)})
dl = {k: F((9 - k) ** 2) * (2 - F((9 - k) ** 2) / sp[k]) if k < 9 else F(0) for k in sp}
assert all(sp[k] >= (9 - k) ** 2 for k in sp) and all(dl[k] <= 81 for k in dl)
say('(c) n = 10: v_k >= m-k and delta_k <= 9', 'delta_k^2 = ' + ', '.join('%.2f' % float(dl[k]) for k in range(1, 10)))


def W_upper(n, v2, d2, x, cosk, N=40):
    """upper bound of W for tau^2 = x; cosk[k] = cos k theta (rational); the tail i > N is bounded with (cos)_- >= 0 dropped"""
    m = n - 1
    val = 1 + 2 * sum(c(n, k) * cosk[k] for k in range(1, n))
    val += x / 2 * (m * m + 2 * sum(c(n, k) * v2[k] * cosk[k] for k in range(1, n)))
    for i in range(2, N + 1):
        val += x ** i / math.factorial(2 * i) * (m ** (2 * i) - 2 * sum(c(n, k) * v2[k] * d2[k] ** (i - 1) * max(F(0), -cosk[k]) for k in range(1, n)))
    return val + 2 * x ** (N + 1) * F(m) ** (2 * N + 2) / math.factorial(2 * N + 2)


w = W_upper(10, {k: F((9 - k) ** 2) for k in range(1, 10)}, {k: F((9 - k) ** 2) for k in range(1, 10)}, F(17, 50), {k: F((-1) ** k) for k in range(1, 10)})
assert w < 0
say('(c) n = 10, v_k = m-k, theta = pi, tau^2 = 17/50: W is negative', '%.4f' % float(w))

# ------------------------------------------------------------------ (d) changes 11, 14, 16-18: the data file
J = json.load(open(DATA, encoding='utf-8'))
D = J['unit']
base = sorted(e['N'] for e in J['examples'] if e['order'] == e['N'])
direct = sorted(e['N'] for e in J['examples'] if e['order'] == e['N'] - 1)
assert base == list(range(59, 118)) and direct == list(range(45, 60)) and len(J['examples']) == 74
mult = [e['positive'][0] for e in J['examples']]
for e in J['examples']:
    assert e['positive'][0] + 2 * len(e['pairs']) + (1 if e['negative'] else 0) == e['N']
    assert len(set(map(tuple, e['pairs']))) == len(e['pairs'])
assert min(mult) >= 2
say('(d) 59 vectors of order N = 59..117 and 15 of order N-1, N = 45..59; every vector has a repeated coordinate', 'multiplicity c = %d..%d' % (min(mult), max(mult)))
say('(d) vectors with a negative coordinate', sum(1 for e in J['examples'] if e['negative']))
todo = set(range(60, 100001))
d = 1
while 59 * d + 1 <= 100000:
    todo -= set(range(59 * d + 1, 118 * d + 1))
    d *= 2
assert not todo and all(118 * 2 ** i + 1 >= 59 * 2 ** (i + 1) + 1 for i in range(60))
say('(d) the intervals 59d+1..118d, d = 1, 2, 4, ..., cover all n >= 60', 'tested up to 100000; adjacent for every d')
table_r = '0.95837 0.97577 0.98239 0.98544 0.98788 0.98986 0.99190 0.99400 0.99513 0.99553 0.99589 0.99634 0.99697 0.99782 0.99912 1.00000 0.99994 0.99992'.split()
table_t = '1.18042 1.08551 0.99311 0.90321 0.81821 0.73873 0.66379 0.59386 0.52800 0.46496 0.40428 0.34585 0.28929 0.23428 0.18065 0.12866 0.07711 0.02562'.split()
ex = [e for e in J['examples'] if e['N'] == 59 and e['order'] == 58][0]
assert ex['positive'] == [23, 8309500000] and not ex['negative'] and ex['free'] == 17 and len(ex['pairs']) == 18
for j, (R, T) in enumerate(ex['pairs']):
    assert F(T, D) == F(table_t[j]) and (F(R, D) == F(table_r[j]) if j != 17 else abs(F(R, D) - F(table_r[j])) < F(1, 10 ** 5))
psi = [2 * math.degrees(math.atan(float(t))) for t in table_t]
steps = [a - b for a, b in zip(psi, psi[1:])]
assert 99.45 < psi[0] < 99.55 and 2.85 < psi[-1] < 2.95 and 4.7 < min(steps) and max(steps) < 5.9
say('(d) the table for N = 59, m = 58 agrees with the file; angles', '%.2f ... %.2f degrees, steps between %.4f and %.4f' % (psi[0], psi[-1], min(steps), max(steps)), 'NUMERICAL')

# ------------------------------------------------------------------ (e) change 11: for n <= 118 the coordinates can be separated
import mpmath as mp                                          # noqa: E402
mp.mp.dps = 60


def separated(e, eps):
    """the c equal numbers a are replaced by a + j eps; the free radius is solved again; returns the smallest normalised margin"""
    m = e['order']
    pts = [(mp.mpf(e['positive'][1]) / D + j * eps, mp.mpf(0), 1) for j in range(e['positive'][0])]
    fr = None
    for j, (R, T) in enumerate(e['pairs']):
        ang = mp.pi - 2 * mp.atan(mp.mpf(T) / D)
        if j == e['free']:
            fr = ang
        else:
            pts.append((mp.mpf(R) / D, ang, 2))
    if e['negative']:
        pts.append((mp.mpf(e['negative']) / D, mp.pi, 1))
    rest = mp.fsum(mu * x ** m * mp.cos(m * a) for x, a, mu in pts)
    rad = (-rest / (2 * mp.cos(m * fr))) ** (mp.mpf(1) / m)
    pts.append((rad, fr, 2))
    mod = [x for x, a, mu in pts]
    assert max(mod) - min(mod) > 0.001
    co = [x * mp.expj(a) for x, a, mu in pts] + [x * mp.expj(-a) for x, a, mu in pts if mu == 2]
    assert len(co) == e['N'] and min(abs(co[i] - co[j]) for i in range(len(co)) for j in range(i)) > eps / 2
    worst = mp.mpf(1)
    for k in range(1, m):
        cs = [mu * mp.cos(k * a) for x, a, mu in pts]
        pw = [x ** k for x, a, mu in pts]
        sq = [x * x for x, a, mu in pts]
        best = [mp.mpf(-1), mp.mpf(-1)]
        for p in range(m - k + 1):
            S = mp.fsum(u * v for u, v in zip(cs, pw)) / mp.fsum(mu * v for (x, a, mu), v in zip(pts, pw))
            best = [max(best[0], S), max(best[1], -S)]
            pw = [u * v for u, v in zip(pw, sq)]
        worst = min(worst, *best)
    return worst


for key in ((45, 44), (59, 59), (117, 117)):
    e = [z for z in J['examples'] if (z['N'], z['order']) == key][0]
    w = separated(e, mp.mpf(10) ** -10)
    assert w > 0
    say('(e) N = %d, order %d: pairwise different coordinates, conditions still satisfied' % key, 'smallest margin %s' % mp.nstr(w, 3), 'NUMERICAL')


# ------------------------------------------------------------------ (f) change 19 (Remark 8.8): the factors of x_j^k in E(.;H), Phi and Psi
def pmul(a, b):
    z = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            z[i + j] += x * y
    return z


def factor(m, k, terms):
    """sum over l of coefficient * tau^l * (al + be tau)^(m-2l-k)"""
    out = [F(0)] * (m - k + 1)
    for l, (co, al, be) in enumerate(terms):
        q = [F(1)]
        for _ in range(m - 2 * l - k):
            q = pmul(q, [al, be])
        for i, x in enumerate(q):
            if x:
                out[i + l] += co * x
    return out


cnt = 0
zero0 = 0
for n in range(3, 11):
    m = n - 1
    for k in range(1, m + 1):
        gam = [F(math.factorial(m), math.factorial(l) * math.factorial(l + k) * math.factorial(m - 2 * l - k)) for l in range((m - k) // 2 + 1)]
        lk = (m - k) // 2
        fam = [[(gm, F(h), F(1)) for gm in gam] for h in (0, F(1, 7), 1, 5)]                                                    # E_k(.;H), h = H+1
        fam += [[(gm * al ** l, be, 1 - be) for l, gm in enumerate(gam)] for al in (F(0), F(1, 3), F(1)) for be in (F(0), F(2, 5), F(1))]   # shape of the limit systems with s = 0 and of (35)
        fam += [[(gm * s_ ** l * (1 - s_) ** (lk - l), be, 1 - be) for l, gm in enumerate(gam)] for s_ in (F(0), F(1, 3), F(1)) for be in (F(0), F(2, 5), F(1))]  # (59)
        for t in fam:
            p = factor(m, k, t)
            assert min(p) >= 0 and max(p) > 0 and len(p) == n - k
            cnt += 1
            zero0 += p[0] == 0
say('(f) the factor of x_j^k has nonnegative coefficients, degree <= n-1-k and is not 0 (n = 3..10)', '%d systems and orders, in %d of them the value at 0 is 0' % (cnt, zero0))
# so the hypothesis g_k(0) > 0 of Proposition 8.5 is not satisfied for them; only the proof of part (i) covers these systems

# ------------------------------------------------------------------ (g) sanity: W > 0 on a grid with the speeds of the paper, n = 2..10
for n in range(2, 11):
    m = n - 1
    v2 = {k: float((m - k) ** 2) for k in range(1, n)}
    if n == 10:
        v2.update({2: 62., 4: 33., 6: 23.})
    d2 = {k: (m - k) ** 2 * (2 - (m - k) ** 2 / v2[k]) if k < m else 0. for k in range(1, n)}
    low = 9e9
    for a in range(0, 40 * n + 1):
        th = math.pi * a / (40 * n)
        cs = [math.cos(k * th) for k in range(n)]
        Fn = 1 + 2 * sum((1 - k / n) * cs[k] for k in range(1, n))
        for b in range(1, 61):
            tau = b / 10 / m
            up = [0.0] + [2 * v2[k] / d2[k] * (math.cosh(math.sqrt(d2[k]) * tau) - 1) if d2[k] else v2[k] * tau ** 2 for k in range(1, n)]
            W = Fn + math.cosh(m * tau) - 1 + sum((1 - k / n) * cs[k] * (v2[k] * tau ** 2 if cs[k] > 0 else up[k]) for k in range(1, n))
            low = min(low, W / (max(Fn, 0) + math.cosh(m * tau) - 1))
    assert low > 0
    say('(g) W/(F_n + cosh(m tau) - 1) on a grid, n = %d' % n, '%.4f' % low, 'NUMERICAL')

# ------------------------------------------------------------------ (h) Lemma 8.7 with random data, v = d and v > d (own quadrature, Simpson)
rng = random.Random(3)
lowest = 9.0
for _ in range(300):
    d = rng.uniform(.3, 6)
    v = d * (1 if rng.random() < .4 else rng.uniform(1, 2.5))
    lam = [rng.uniform(-d, d) for _ in range(rng.randint(1, 4))]
    if rng.random() < .5:
        lam[0] = rng.choice((-d, d))
    co = [math.exp(rng.uniform(-3, 3)) for _ in lam]
    s0, tau = rng.uniform(-1, 1), rng.uniform(.05, 3) / d

    def ph(x):
        return sum(a * math.exp(j * x) for a, j in zip(co, lam))

    def up(x):
        p, p1 = ph(x), sum(a * j * math.exp(j * x) for a, j in zip(co, lam))
        return math.sqrt(max(0., v * v * p * p - p1 * p1)) / p ** 2

    N = 400
    h = tau / N
    U = h / 3 * (up(s0) + up(s0 + tau) + 4 * sum(up(s0 + (2 * i + 1) * h) for i in range(N // 2)) + 2 * sum(up(s0 + 2 * i * h) for i in range(1, N // 2)))
    mid = ph(s0 + tau) / ph(s0) + ph(s0) / ph(s0 + tau) + ph(s0) * ph(s0 + tau) * U * U
    de = d * math.sqrt(2 - d * d / v / v)
    top = 2 + 2 * v * v / de ** 2 * (math.cosh(de * tau) - 1)
    y = v * v * tau * tau
    lowest = min(lowest, (mid - 2 - y) / y, (top - mid) / y)
assert lowest > -1e-8
say('(h) both bounds of Lemma 8.7, 300 random sums with real exponents, 40 per cent with v = d', 'smallest relative margin %.1e' % lowest, 'NUMERICAL')
print('all checks passed')
