#!/usr/bin/env python3
"""R13-credit: exact checks behind the comparison of the paper with two earlier texts.

Part 1 (Lean development of AFTD, OP-3583).  Notation: R(a,j) = (a)_j/j!.
 (a) op3583_planar_test k n l = (n+k+1-l) R(k+1,n-l) R(k+1,n+l) is lambda times the l-th coefficient of the paper's
     T_n^lambda with lambda = k+1 (all real k; tested for rational k), and for integers k = j, n = m-j it is the
     coefficient of e^{il theta} in Q_j.
 (b) a sequence with (i+1)(k+2+2m-2(i+1)) v_{i+1} = (k+2+2i)(m-i) v_i is proportional to the coefficient sequence of
     C_m^{(k/2+1)}(cos(theta/2)) as a Laurent polynomial in e^{i theta/2}.
 (c) the autocorrelation of v is annihilated by op3583_square_map k m, and the kernel of this map on sequences
     supported in 0..m is one-dimensional (the leading coefficients are not zero).
 (d) sum_k (1-k/n) phi(k^2) e^{ik theta} is the combination of the Q_j whose coefficients are
     j!^2 (-1)^j phi[m^2,...,(m-j)^2]/n, for ARBITRARY data phi(0), phi(1), ..., phi(m^2).
     So op3583_newton_nonneg (nodes x_j = m^2-(m-j)^2) together with op3583_trig_test gives inequality (cosine) of the
     paper for all data with alternating divided differences.

Part 2 (Lemma 4.1 of Khandhawit, arXiv:2612.15239).
 (e) For C = 2 cosh y the matrix T(C) of the paper has the off-diagonal entries coth(y) (h_k'/h_k)(y)/(m^2-k^2) and the
     diagonal entry m/m^2; that is, it is Khandhawit's matrix Toep(m, b_1, ..., b_m) in the variable log C, with the
     k-th diagonal divided by m^2-k^2.
"""
from fractions import Fraction as F
from math import comb, factorial
import random


def poch(a, k):
    r = F(1)
    for i in range(k):
        r *= a + i
    return r


def R(a, j):
    return F(0) if j < 0 else poch(F(a), j) / factorial(j)


def planar_test(k, n, l):
    return (n + k + 1 - l) * R(F(k) + 1, n - l) * R(F(k) + 1, n + l)


def square_map(k, n, v, i):
    def g(j):
        return v[j] if 0 <= j < len(v) else F(0)
    return ((k + 2 * (i + 1)) * (n - i) * (k + 2 + i + n) * g(i)
            - 2 * (i + 1) * ((k + 2) ** 2 + 2 * (k + 2) * n - (k + 2) - 2 * (i + 1) ** 2 + 2 * n * n) * g(i + 1)
            - (k - 2 * (i + 1)) * (i + 2 + n) * (k - i + n) * g(i + 2))


count = {c: 0 for c in "abcde"}

# (a)
for lam in [F(2), F(3), F(4), F(3, 2), F(5, 2), F(7, 3), F(11, 2)]:
    for N in range(0, 9):
        for l in range(N + 1):
            coeff = poch(lam + 1, N - l) / factorial(N - l) * poch(lam, N + l) / factorial(N + l)
            assert planar_test(lam - 1, N, l) == lam * coeff
            count["a"] += 1
for m in range(1, 15):
    for j in range(m + 1):
        for l in range(m - j + 1):
            assert planar_test(j, m - j, l) == (m + 1 - l) * comb(m - l, j) * comb(m + l, j)
            count["a"] += 1

# (b), (c)
for k in [F(1), F(2), F(3), F(5, 2), F(7, 3), F(9)]:
    mu = k / 2 + 1
    for m in range(1, 10):
        # C_m^{(mu)}(cos phi) = sum_i (mu)_i (mu)_{m-i} / (i! (m-i)!) e^{i(m-2i)phi}
        v = [poch(mu, i) / factorial(i) * poch(mu, m - i) / factorial(m - i) for i in range(m + 1)]
        for i in range(m):
            assert (i + 1) * (k + 2 + 2 * m - 2 * (i + 1)) * v[i + 1] == (k + 2 + 2 * i) * (m - i) * v[i]
            count["b"] += 1
        g = [sum(v[i] * v[i + l] for i in range(m + 1 - l)) for l in range(m + 1)]
        for i in range(m + 3):
            assert square_map(k, m, g, i) == 0
            count["c"] += 1
        assert all((k + 2 * (i + 1)) * (m - i) * (k + 2 + i + m) != 0 for i in range(m))

# (d)
random.seed(1)
for m in range(1, 10):
    n = m + 1
    nodes = [(m - i) ** 2 for i in range(m + 1)]
    for _ in range(5):
        phi = {s * s: F(random.randint(-9, 9), random.randint(1, 9)) for s in range(m + 1)}
        cur = [phi[x] for x in nodes]
        dd = [cur[0]]
        for o in range(1, m + 1):
            cur = [(cur[i + 1] - cur[i]) / F(nodes[i + o] - nodes[i]) for i in range(len(cur) - 1)]
            dd.append(cur[0])
        # the same divided differences in the variable x = m^2 - nu (the variable used by AFTD)
        xs = [m * m - v for v in nodes]
        assert all(xs[i] < xs[i + 1] for i in range(m))
        cur = [phi[v] for v in nodes]
        ddx = [cur[0]]
        for o in range(1, m + 1):
            cur = [(cur[i + 1] - cur[i]) / F(xs[i + o] - xs[i]) for i in range(len(cur) - 1)]
            ddx.append(cur[0])
        assert all(ddx[j] == (-1) ** j * dd[j] for j in range(m + 1))
        for k in range(m + 1):
            rhs = sum(F(factorial(j) ** 2, n) * ddx[j] * (n - k) * comb(m - k, j) * comb(m + k, j)
                      for j in range(m - k + 1))
            assert (1 - F(k, n)) * phi[k * k] == rhs
            # Newton test sums of op3583_newton_nonneg: products of (x_j - x_l) give the coefficients of Q_i
            for i in range(m + 1):
                pr = F(1)
                for l in range(i):
                    pr *= xs[m - k] - xs[l]
                assert pr == factorial(i) ** 2 * comb(m - k, i) * comb(m + k, i)
            count["d"] += 1

# (e)
for m in range(2, 9):
    for q in [F(3, 2), F(2), F(7, 3), F(5)]:        # q = e^y
        C = q + 1 / q
        coth = (q * q + 1) / (q * q - 1)
        for k in range(0, m):
            # h_k(y) = sum_l binom(m,l) binom(m,l+k) e^{(m-k-2l)y}
            h = sum(comb(m, l) * comb(m, l + k) * q ** (m - k - 2 * l) for l in range(m - k + 1))
            dh = sum(comb(m, l) * comb(m, l + k) * (m - k - 2 * l) * q ** (m - k - 2 * l) for l in range(m - k + 1))
            # g_k(C) = sum_l m!/(l!(l+k)!(m-2l-k)!) C^{m-2l-k}
            gam = [F(factorial(m), factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))
                   for l in range((m - k) // 2 + 1)]
            g0 = sum(c * C ** (m - 2 * l - k) for l, c in enumerate(gam))
            dg = sum(c * (m - 2 * l - k) * C ** (m - 2 * l - k) for l, c in enumerate(gam))   # C g_k'(C)
            assert g0 == h and dg / g0 == coth * dh / h
            count["e"] += 1

print("all checks passed (exact rational arithmetic):", ", ".join(f"({c}) {n}" for c, n in count.items()))
