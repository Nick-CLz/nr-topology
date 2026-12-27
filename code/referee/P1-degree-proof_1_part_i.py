#!/usr/bin/env python3
"""Checker P1, script 1: Proposition 8.5(i) (bounded degrees, n <= 5) and the example for n = 6.  No input files, about 20 s.

(a) exact: identity behind the paired test with rational data and arbitrary positive f_k, w;
(b) exact: the numbers 2 c_k (m-k)^2/m^2 of the estimate (40) for n = 2, 3, 4, 5 and the two bounds for n = 5;
(c) exact: |L_k| <= (m-k) log(r/s) for random polynomials with nonnegative coefficients and degree <= m-k (as an inequality between rationals);
(d) numerical: min over |L_k| <= (m-k) tau of the kernel, for n = 2..8, on a grid in (tau, theta) (the minimum over L is explicit);
(e) exact: the kernel value for n = 6;
(f) numerical: V > 0 for random functions in the larger class used in the proof (g_k nondecreasing, u^(k-m) g_k(u) nonincreasing);
(g) exact: the example for n = 5 after the proof of Theorem 1.6(ii) (degree 1400), and that it violates the sign condition if only p <= 4-k is allowed;
(h) numerical control of (i): for n <= 5 no vector y in C^N (N = n: order n-1; N = n-1 and one coordinate 0: order n-1) that is invariant under
    conjugation satisfies all sign conditions; one radius is computed from S_{n-1,0} = 0.
"""
import os, random, sys
os.environ.setdefault('OMP_NUM_THREADS', '1')
from fractions import Fraction as F
import numpy as np

rnd = random.Random(101); nr = np.random.default_rng(101)
ch = lambda z: (z + 1 / z) / 2                       # cosh(log z)

# (a) ---------------------------------------------------------------------------------------------
# w(r)^2 K(s,r) + w(s)^2 K(r,s) = 2 w(r) w(s) V(r,s), where K(r,R) = 1 + 2 sum c_k f_k(r)/f_k(R) C_k, with free symbols C_k in place of cos(k theta)
def R(): return F(rnd.randint(1, 50), rnd.randint(1, 50))
cnt = 0
for n in range(2, 9):
    m = n - 1; c = [None] + [1 - F(k, n) for k in range(1, n)]
    for _ in range(50):
        fr = [None] + [R() for _ in range(m)]; fs = [None] + [R() for _ in range(m)]; wr, ws = R(), R(); C = [None] + [R() - R() for _ in range(m)]
        K = lambda a, b: 1 + 2 * sum(c[k] * a[k] / b[k] * C[k] for k in range(1, n))
        V = (wr / ws + ws / wr) / 2 + 2 * sum(c[k] * ch((fr[k] / wr) / (fs[k] / ws)) * C[k] for k in range(1, n))
        assert wr ** 2 * K(fs, fr) + ws ** 2 * K(fr, fs) == 2 * wr * ws * V; cnt += 1
    assert 1 + 2 * sum(c[1:]) == n                    # F_n(0) = n
print(f'(a) identity of the paired test, exact rational data: {cnt} cases')

# (b) ---------------------------------------------------------------------------------------------
co = {n: [2 * (1 - F(k, n)) * F(n - 1 - k, n - 1) ** 2 for k in range(1, n - 1)] for n in range(2, 7)}
print('(b) coefficients of (cos k theta)_- in the bracket:', {n: [str(x) for x in v] for n, v in co.items()})
assert co[2] == [] and 1 - sum(co[3]) == F(2, 3) and 1 - sum(co[4]) == F(2, 9)
a1, a2, a3 = co[5]; assert (a1, a2, a3) == (F(9, 10), F(3, 10), F(1, 20))
assert 1 - a1 - a3 == F(1, 20)                        # cos 2 theta >= 0
assert 1 - a2 - a3 == F(13, 20) and F(13, 20) ** 2 > a1 ** 2 / 2       # cos 2 theta < 0: 13/20 - 9/(10 sqrt 2) > 0
th = np.linspace(0, np.pi, 2000001)
neg = lambda x: np.maximum(-x, 0)
for n in range(2, 7):
    b = 1 - sum((float(x) * neg(np.cos((k + 1) * th)) for k, x in enumerate(co[n])), np.zeros_like(th))
    print(f'    n = {n}: minimum of the bracket over theta = {b.min():.6f} at theta = {th[b.argmin()]:.4f}')
    assert (b.min() > 0) == (n <= 5)

# (c) ---------------------------------------------------------------------------------------------
cnt = 0; worst = F(0)
for n in range(2, 6):
    m = n - 1
    for _ in range(4000):
        r, s = R(), R()
        if r == s: continue
        if r < s: r, s = s, r
        for k in range(1, n):
            g = [F(rnd.choice([0, 0, 1, 5, 100]) * rnd.randint(1, 9)) for _ in range(m - k + 1)]; g[0] += F(1, rnd.randint(1, 1000))
            ev = lambda u: sum(x * u ** i for i, x in enumerate(g))
            eL = (r ** k * ev(r * r) / r ** m) / (s ** k * ev(s * s) / s ** m)          # exp(L_k)
            q = (r / s) ** (m - k); assert 1 / q <= eL <= q; cnt += 1
            if k == m: assert eL == 1
print(f'(c) exp(-(m-k) tau) <= exp(L_k) <= exp((m-k) tau) for random polynomials, exact: {cnt} cases')

# (d) ---------------------------------------------------------------------------------------------
# for fixed theta and tau the minimum over |L_k| <= (m-k) tau is attained at L_k = 0 where cos k theta >= 0 and at |L_k| = (m-k) tau where cos k theta < 0
th = np.linspace(0, np.pi, 4001); taus = np.concatenate([np.logspace(-3, 1.2, 600)])
for n in range(2, 9):
    m = n - 1; lo = np.inf; arg = None
    for t in taus:
        v = np.full_like(th, np.cosh(m * t))
        for k in range(1, n):
            ck = np.cos(k * th); v += 2 * (1 - k / n) * ck * np.where(ck < 0, np.cosh((m - k) * t), 1.0)
        v /= np.cosh(m * t) - 1
        if v.min() < lo: lo, arg = v.min(), (t, th[v.argmin()])
    print(f'(d) n = {n}: min V/(cosh(m tau)-1) over the admissible L = {lo:.4f} at tau = {arg[0]:.4f}, theta = {arg[1]:.4f}')
    assert (lo > 0) == (n <= 5)

# (e) ---------------------------------------------------------------------------------------------
g = {1: lambda u: F(1), 2: lambda u: 1 + u ** 3, 3: lambda u: F(1), 4: lambda u: 1 + u, 5: lambda u: F(1)}
r2, s2 = F(3, 2), F(2, 3); q = F(3, 2); assert q * q == r2 / s2             # q = r/s
eL = {k: q ** (k - 5) * g[k](r2) / g[k](s2) for k in g}
V = ch(q ** 5) + sum(2 * (1 - F(k, 6)) * ch(eL[k]) * (-1) ** k for k in g)
print('(e) n = 6: exp(L_k) =', {k: str(v) for k, v in eL.items()}, ' V(r,s,pi) =', V); assert V == F(-1043, 5184)

# (f) ---------------------------------------------------------------------------------------------
# log g_k(e^v) is any function with slopes in [0, m-k]; here piecewise linear with random slopes
lo = np.inf; cnt = 0
for n in range(2, 6):
    m = n - 1
    for _ in range(300):
        kn = np.sort(nr.uniform(-4, 4, 12)); val = {}
        for k in range(1, n):
            sl = nr.choice([0, 1], 13) * (m - k) if nr.random() < .5 else nr.uniform(0, m - k, 13)
            val[k] = (kn, sl)
        def logg(k, v):
            kn, sl = val[k]; x = np.concatenate([[-10], kn, [10]]); y = np.concatenate([[0], np.cumsum(np.diff(x) * sl)]); return np.interp(v, x, y)
        lr, ls = nr.uniform(-2, 2, 400), nr.uniform(-2, 2, 400); t = nr.uniform(0, np.pi, 400)
        v = np.cosh(m * (lr - ls))
        for k in range(1, n): v += 2 * (1 - k / n) * np.cosh((k - m) * (lr - ls) + logg(k, 2 * lr) - logg(k, 2 * ls)) * np.cos(k * t)
        lo = min(lo, (v / (np.cosh(m * (lr - ls)) - 1)).min()); cnt += 400
assert lo > 0
print(f'(f) random functions of the larger class, n = 2..5: {cnt} kernel values, min V/(cosh(m tau)-1) = {lo:.4f}')

# (g) ---------------------------------------------------------------------------------------------
mul = lambda a, b: (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
A, B, s1, c1 = (F(55, 73), F(48, 73)), (F(-60, 229), F(221, 229)), F(1499, 1500), F(-99, 100)
assert A[0] ** 2 + A[1] ** 2 == 1 == B[0] ** 2 + B[1] ** 2
pa = pb = (F(1), F(0)); sg = {}; low = {}
for k in range(1, 5):
    pa, pb = mul(pa, A), mul(pb, B); S = lambda p: 2 * pa[0] + 2 * s1 ** (k + 2 * p) * pb[0] + (-1) ** k * abs(c1) ** (k + 2 * p)
    sg[k] = ''.join('+' if S(p) > 0 else '-' for p in (1400, 90, 0)); low[k] = ''.join('+' if S(p) > 0 else '-' for p in range(5 - k))
print('(g) n = 5, signs for p = 1400, 90, 0:', sg, '; signs for 0 <= p <= 4-k only:', low); assert sg == {1: '++-', 2: '+--', 3: '-+-', 4: '--+'}
assert any(len(set(v)) == 1 for v in low.values())

# (h) ---------------------------------------------------------------------------------------------
B_ = 400000
for n in range(2, 6):
    m = n - 1; found = tried = 0
    for N in (n, n - 1):
        for reals in range(N % 2, N + 1, 2):
            q = (N - reals) // 2                                                # q conjugate pairs, `reals` real numbers of random sign
            if N < 1 or N == reals == 1: continue
            for spread in (1.0, 0.1):
                mu = np.array([1] * reals + [2] * q); psi = np.concatenate([np.pi * nr.integers(0, 2, (B_, reals)), nr.uniform(0, np.pi, (B_, q))], axis=1); r = np.exp(spread * nr.normal(size=(B_, reals + q)))
                j = reals + q - 1; co_ = mu * np.cos(m * psi); rest = (co_ * r ** m)[:, :j].sum(1); t = -rest / co_[:, j]; ok = t > 0; psi, r = psi[ok], r[ok].copy(); r[:, j] = t[ok] ** (1 / m); good = np.ones(len(r), bool)
                for k in range(1, m):
                    S = np.stack([(mu * np.cos(k * psi) * r ** (k + 2 * p)).sum(1) / (mu * r ** (k + 2 * p)).sum(1) for p in range(m - k + 1)]); good &= (S.max(0) > 1e-12) & (S.min(0) < -1e-12)
                if m > 1: found += int(good.sum()); tried += len(r)
    assert found == 0; print(f'(h) n = {n}: {tried} vectors with S_(n-1,0) = 0, none satisfies the sign conditions for 1 <= k <= n-2')
print('all assertions passed')
