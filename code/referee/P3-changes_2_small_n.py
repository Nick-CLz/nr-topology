#!/usr/bin/env python3
"""P3-changes, part 2: the other new or changed formulas of the new version of paper/main.tex (Sections 1, 8.4, 9.2).

    python3 P3-changes_2_small_n.py

EXACT unless marked NUMERICAL; nothing is read or written.
 1 the functions G_k of Section 1.1: degree, leading coefficient, G_k(0)          (change 8, 10, 22)
 2 the expression Q for n = 6 and for the other n                                  (change 18)
 3 the sets near the regular hexagon: both signs for k = 1..5                      (change 19)
 4 the explicit zero for n = 5 with rational coefficients                          (change 19)
 5 Proposition prop:degree(i): hypothesis <=> |L_k| <= (m-k) tau, the bracket in eq:smallV, the worst case (NUMERICAL)
 6 the kernel value for n = 6                                                      (change 22)
 7 Remark rem:three for H < -1                                                     (change 23, 24)
 8 Remark rem:twomoduli: one modulus => at least n points (rank)                   (change 20)
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')
import random, time
from fractions import Fraction as F
from math import comb, factorial
import numpy as np
import sympy as sp
import mpmath as mp

t0 = time.time(); rnd = random.Random(2612); nrnd = np.random.default_rng(2612)

# ---- 1  E_k(x;H): the coefficient of e^{-ik t} in (H + |e^{it} - x|^2)^m for x = r > 0 is (-1)^k r^k G_k(r^2)
s, u, w, r = sp.symbols('s u w r', positive=True)
for n in range(2, 9):
    m = n - 1
    P = sp.expand((s + r ** 2 - r * w - r / w) ** m * w ** m)               # s = H + 1
    for k in range(1, m + 1):
        G = sp.expand((-1) ** k * sp.Poly(P, w).coeff_monomial(w ** (m - k)) / r ** k)
        G = sp.Poly(sp.expand(G.subs(r, sp.sqrt(u))), u, s)
        assert all(c > 0 for c in G.coeffs()) and G.degree(u) == n - 1 - k
        assert sp.expand(G.as_expr().coeff(u, n - 1 - k)) == comb(n - 1, k)
        assert sp.expand(G.as_expr().subs(u, 0) - comb(n - 1, k) * s ** (n - 1 - k)) == 0
print('1  n = 2..8: G_k has degree exactly n-1-k in |x|^2, leading coefficient binom(n-1,k), G_k(0) = binom(n-1,k)(H+1)^(n-1-k), all coefficients >= 0 for H >= -1')

# ---- 2  Q = sin^2(t2) cos(t1) + sin^2(t1) cos(t2)
Q = lambda a, b: sp.sin(b) ** 2 * sp.cos(a) + sp.sin(a) ** 2 * sp.cos(b)
assert sp.simplify(Q(sp.pi / 3, 2 * sp.pi / 3)) == 0
mp.mp.dps = 30; q = lambda a, b: mp.sin(b) ** 2 * mp.cos(a) + mp.sin(a) ** 2 * mp.cos(b)
assert all((q(mp.pi / n, 3 * mp.pi / n) if n % 2 else q(2 * mp.pi / n, 4 * mp.pi / n)) > 0 for n in range(5, 400) if n != 6)
print('2  Q = 0 for n = 6 (theta_1 = 60, theta_2 = 120 degrees); Q > 0 for the other n = 5..399')

# ---- 3  sets {+-(2pi/3+e+e^2)}, {1}, {+-(pi/3+e)}, {-1}
e = sp.symbols('e', positive=True); lead = []
for k in range(1, 6):
    a, b = k * (2 * sp.pi / 3 + e + e ** 2), k * (sp.pi / 3 + e); T = [2 * sp.cos(a)]
    T.append(T[-1] + 1); T.append(T[-1] + 2 * sp.cos(b)); T.append(T[-1] + (-1) ** k); L = []
    for t in T:
        se = sp.series(sp.expand_trig(t), e, 0, 4).removeO(); se = sp.expand(sp.simplify(se))
        for j in range(4):
            c = sp.simplify(se.coeff(e, j))
            if c != 0: L.append((j, c)); break
        else: L.append((None, 0))
    sg = [int(sp.sign(c)) for j, c in L]; assert 1 in sg and -1 in sg, (k, L); lead.append((k, L))
for k, L in lead: print(f'3  hexagon, k = {k}: leading terms of T_1..T_4 as eps -> 0: ' + ', '.join(f'({c}) eps^{j}' if j else f'{c}' for j, c in L))
mp.mp.dps = 60
for t in range(1, 13):
    E = mp.mpf(10) ** -t / 2
    for k in range(1, 6):
        v = [2 * mp.cos(k * (2 * mp.pi / 3 + E + E * E))]; v.append(v[0] + 1); v.append(v[1] + 2 * mp.cos(k * (mp.pi / 3 + E))); v.append(v[2] + (-1) ** k)
        assert max(v) > 0 > min(v)
print('3  hexagon: both signs for every k at eps = 5*10^-2, ..., 5*10^-13 (NUMERICAL, 60 digits)')

# ---- 4  n = 5
def cpow(z, k):
    x = (F(1), F(0))
    for _ in range(k): x = (x[0] * z[0] - x[1] * z[1], x[0] * z[1] + x[1] * z[0])
    return x
A, B, s2, s3 = (F(55, 73), F(48, 73)), (F(-60, 229), F(221, 229)), F(1499, 1500), F(-99, 100)
assert A[0] ** 2 + A[1] ** 2 == 1 == B[0] ** 2 + B[1] ** 2
pts = [A, (A[0], -A[1]), (s2 * B[0], s2 * B[1]), (s2 * B[0], -s2 * B[1]), (s3, F(0))]; mod2 = [z[0] ** 2 + z[1] ** 2 for z in pts]
want = {1: '++-', 2: '+--', 3: '-+-', 4: '--+'}; mar = []
for k in range(1, 5):
    zk = [cpow(z, k) for z in pts]; S = []
    for p in (1400, 90, 0):
        re_, im_ = sum(z[0] * t ** p for z, t in zip(zk, mod2)), sum(z[1] * t ** p for z, t in zip(zk, mod2)); assert im_ == 0; S.append(re_)
    assert ''.join('+' if t > 0 else '-' for t in S) == want[k]
    i, j = max(range(3), key=lambda i: S[i]), min(range(3), key=lambda i: S[i]); l = 3 - i - j; c = [F(1)] * 3
    if S[l] + S[i] > 0: c[j] = (S[l] + S[i]) / -S[j]
    else: c[i] = -(S[l] + S[j]) / S[i]
    assert min(c) > 0 and sum(a * b for a, b in zip(c, S)) == 0
    mar.append(min(abs(float(t)) for t in S))
print(f'4  n = 5: the twelve signs are as stated; positive rational coefficients with E_k(x) = 0 exist for k = 1..4; smallest |sum| for k = 1..4: ' + ', '.join(f'{t:.4f}' for t in mar))
print(f'   the bound of Proposition prop:degree would be deg g_k <= 4-k; here deg g_k = 1400')

# ---- 5  n <= 5
for _ in range(4000):
    n = rnd.randint(2, 9); m = n - 1; k = rnd.randint(1, m); co = [F(rnd.choice([0, 1, 5, 40]), rnd.randint(1, 9)) for _ in range(m - k + 1)]
    if not any(co): co[0] = F(1)
    g = lambda u: sum(c * u ** i for i, c in enumerate(co)); b_, a_ = sorted([F(rnd.randint(1, 60), rnd.randint(1, 20)), F(rnd.randint(1, 60), rnd.randint(1, 20))])
    if a_ == b_: continue                                                  # a_ = r^2 > b_ = s^2;  exp(2 L_k) = (g(a)/g(b))^2 (b/a)^(m-k)
    q2 = (g(a_) / g(b_)) ** 2 * (b_ / a_) ** (m - k); assert (b_ / a_) ** (m - k) <= q2 <= (a_ / b_) ** (m - k)
br = {n: [2 * (1 - F(k, n)) * F(n - 1 - k, n - 1) ** 2 for k in range(1, n - 1)] for n in (2, 3, 4, 5)}
assert br[2] == [] and br[3] == [F(1, 3)] and br[4] == [F(2, 3), F(1, 9)] and br[5] == [F(9, 10), F(3, 10), F(1, 20)]
assert F(13, 20) ** 2 > F(81, 200)
low = {}
for n in (2, 3, 4, 5, 6):                                                  # V is affine in every cosh(L_k): the minimum is at cosh(L_k) = 1 or cosh((m-k) tau)
    m = n - 1; th = np.linspace(0, np.pi, 2001)[:, None]; ta = np.geomspace(1e-3, 12, 500)[None, :]
    v = np.cosh(m * ta) + sum(2 * (1 - k / n) * np.minimum(np.cos(k * th), np.cosh((m - k) * ta) * np.cos(k * th)) for k in range(1, n))
    low[n] = float((v / (np.cosh(m * ta) - 1)).min())
assert all(low[n] > 0 for n in (2, 3, 4, 5)) and low[6] < 0
print('5  deg g_k <= m-k, coefficients >= 0 => |L_k| <= (m-k) tau (4000 random cases, EXACT); brackets of eq:smallV exact; min V/(cosh(m tau)-1) over all |L_k| <= (m-k) tau (NUMERICAL): '
      + ', '.join(f'n={n}: {low[n]:.4f}' for n in low))

# ---- 6  n = 6: g_1 = g_3 = g_5 = 1, g_2 = 1+u^3, g_4 = 1+u, r^2 = 3/2, s^2 = 2/3, theta = pi, weight r^5
g = {1: lambda u: F(1), 2: lambda u: 1 + u ** 3, 3: lambda u: F(1), 4: lambda u: 1 + u, 5: lambda u: F(1)}
q = F(3, 2); assert q * q == F(3, 2) / F(2, 3); ch = lambda z: (z + 1 / z) / 2       # r/s = 3/2
V = ch(q ** 5) + sum(2 * (1 - F(k, 6)) * ch(q ** (k - 5) * g[k](F(3, 2)) / g[k](F(2, 3))) * (-1) ** k for k in range(1, 6))
assert V == F(-1043, 5184); print(f'6  n = 6: V = {V} = {float(V):.4f}; the degrees 0, 3, 0, 1, 0 are at most 5-k')

# ---- 7  Remark rem:three, H < -1.  n = (2/3, 2/3, 1/3): rational orthonormal u, v
a, b = F(2, 3), F(1, 3); nn = (a, a, b); uu = (F(1, 3), F(-2, 3), F(2, 3)); vv = (F(2, 3), F(-1, 3), F(-2, 3)); dot = lambda x, y: sum(p * q for p, q in zip(x, y))
assert [dot(nn, uu), dot(nn, vv), dot(uu, vv), dot(uu, uu), dot(vv, vv), dot(nn, nn)] == [0, 0, 0, 1, 1, 1]
rho2 = F(1); s = -rho2 * (1 + a * b) / 2                                    # ab = -1 - 2s/rho^2;  x_j = (rho/sqrt 2)(u_j + i v_j)
x2 = [rho2 / 2 * (p * p + q * q) for p, q in zip(uu, vv)]; assert x2 == [rho2 / 2 * (1 - t * t) for t in nn]
assert sum(p * p - q * q for p, q in zip(uu, vv)) == 0 == sum(p * q for p, q in zip(uu, vv))                      # E_2 = 0
assert sum(p * (s + t) for p, t in zip(uu, x2)) == 0 == sum(q * (s + t) for q, t in zip(vv, x2))                  # E_1 = 0
assert len(set(x2)) == 2; ratio = rho2 / -s
A_, B_, S_, R_, T_ = sp.symbols('A B S R T')
expr = (S_ + R_ / 2 * (1 - T_ ** 2) + R_ / 2 * (A_ + B_) * T_).subs(S_, -R_ * (1 + A_ * B_) / 2); assert sp.expand(expr + R_ / 2 * (T_ - A_) * (T_ - B_)) == 0
lo, hi = [2 / (1 + c) for c in (1 / (2 * sp.sqrt(2)), -1 / (2 * sp.sqrt(2)))]
assert sp.simplify(lo - (16 - 4 * sp.sqrt(2)) / 7) == 0 == sp.simplify(hi - (16 + 4 * sp.sqrt(2)) / 7)
ph = sp.symbols('ph'); assert sp.simplify(sp.cos(ph) / sp.sqrt(2) * sp.sin(ph) - sp.sin(2 * ph) / (2 * sp.sqrt(2))) == 0
assert 2 * F(1, 6) + F(4, 6) == 1 and F(1, 6) * F(4, 6) == F(1, 9)
print(f'7  n = 3, H < -1: exact irregular solution with n = (2/3,2/3,1/3), rho^2/(-1-H) = {ratio}; quadratic with roots a, b (Vieta), range [{float(lo):.6f}, {float(hi):.6f}], ab = 1/3 also with a != b')
# numerical count of the solutions n in S^2 for some ratios: sign changes / polishing from random starts
def count(s, rho2, N=4000):
    x = nrnd.normal(size=(N, 3)); x /= np.linalg.norm(x, axis=1)[:, None]; sol = []
    for _ in range(60):                                                    # Newton for (Y(n) - mu n, |n|^2 - 1) = 0 in (n, mu)
        if _ == 0: mu = (x * (s + rho2 / 2 * (1 - x * x))).sum(1)
        f = np.concatenate([s + rho2 / 2 * (1 - x * x) - mu[:, None] * x, ((x * x).sum(1) - 1)[:, None]], 1)
        Jm = np.zeros((N, 4, 4)); idx = np.arange(3); Jm[:, idx, idx] = -rho2 * x - mu[:, None]; Jm[:, :3, 3] = -x; Jm[:, 3, :3] = 2 * x
        dd = np.linalg.solve(Jm + 1e-13 * np.eye(4), -f[:, :, None])[:, :, 0]; st = np.minimum(1, 0.5 / np.maximum(np.abs(dd).max(1), 1e-300)); x = x + st[:, None] * dd[:, :3]; mu = mu + st * dd[:, 3]
    ok = (np.abs(s + rho2 / 2 * (1 - x * x) - mu[:, None] * x).max(1) < 1e-10) & (abs((x * x).sum(1) - 1) < 1e-10)
    for y in x[ok]:
        if all(np.abs(y - z).max() > 1e-6 for z in sol): sol.append(y)
    return len(sol)
out = [(q, count(-1.0, q)) for q in (1.0, 1.47, 1.48, 1.6, 2.0, 3.0, 3.09, 3.10, 5.0)]; pos = [(s_, count(s_, 1.0)) for s_ in (0.0, 0.3, 4.0)]
assert all((c == 2) == (not 1.4776 < q < 3.0938) for q, c in out) and all(c == 2 for _, c in pos)
print('7  number of solutions modulo rotation (NUMERICAL): s = -1, rho^2 = ' + ', '.join(f'{q}: {c}' for q, c in out) + '; s >= 0: ' + ', '.join(str(c) for _, c in pos))

# ---- 8  one modulus: M_Z = |Z| I has rank n, and the rank of M_Z is at most |Z|
for _ in range(300):
    n = int(nrnd.integers(2, 10)); z = int(nrnd.integers(1, n + 3)); Z = np.exp(2j * np.pi * nrnd.random(z)); ix = np.arange(n)[:, None] - np.arange(n)[None, :]
    M = sum(t ** ix for t in Z); assert np.linalg.matrix_rank(M, tol=1e-9) <= z and np.trace(M @ M).real >= n * n * z - 1e-9
print('8  rank M_Z <= |Z| and tr M_Z^2 >= n^2 |Z| for 300 random families (NUMERICAL)')
print(f'all checks passed, {time.time() - t0:.0f} s')
