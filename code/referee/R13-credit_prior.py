#!/usr/bin/env python3
"""Referee R13-credit: checks of statements that occur in three texts on GitHub which the paper does not cite.

  [M]  mxym/math, research/nr-powered-distance-rigidity (commit of 19 November 2026)
  [L]  jacksundaynature/lts-stopped-targets, mo-234062.md (commit of 5 December 2026)
  [S]  FlareZ123/sniper, problems/nikolov-rafailov-circle-rigidity (commits of 11 and 12 December 2026)

The aim is only to see whether the statements that would have to be credited are sound and coincide with
statements of the paper.  Everything refers to H = 0 unless a shift is mentioned.

 (a) EXACT      [S], companion note on shifted powers: identity for P_{D,1}, D = n-1.
 (b) EXACT      [L], Theorem C, against Lemma lem:nondeg of the paper: the 2x2 determinants agree up to the factor 2.
 (c) NUMERICAL  rank 2n-2 of the real Jacobian of the Fourier system at regular n-gons ([L] Theorem C, [S] note of 11 December).
 (d) NUMERICAL  [S], stability estimate: (d^2-B^2) rho^(2d) sum_{i<j} (u_i-u_j)^2 <= E.
 (e) EXACT      [M]: the test polynomial B_N equals K(r,R,theta) of the paper with f_k for p = n-1 and H = 0.
"""
import math
import random
from fractions import Fraction as Fr
from math import comb

import numpy as np

random.seed(13)


# ---------------------------------------------------------------- Laurent polynomials with rational coefficients
def mul(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            out[i + j] = out.get(i + j, Fr(0)) + x * y
    return {k: v for k, v in out.items() if v}


def add(*terms):
    out = {}
    for c, a in terms:
        for i, x in a.items():
            out[i] = out.get(i, Fr(0)) + Fr(c) * x
    return {k: v for k, v in out.items() if v}


def part_a(nmax=16):
    """2 n D^2 s^4 P_{D,1}(2x) = (n s C - 2 c S)^2 + [(n-1)(n-3) s^2 - c^2] S^2,  z = e^{ix}."""
    count = 0
    for n in range(2, nmax + 1):
        D = n - 1
        dz = {1: Fr(1), -1: Fr(-1)}                 # 2i s
        dzn = {n: Fr(1), -n: Fr(-1)}                # 2i S
        c = {1: Fr(1, 2), -1: Fr(1, 2)}
        C = {n: Fr(1, 2), -n: Fr(1, 2)}
        s2 = add((Fr(-1, 4), mul(dz, dz)))
        S2 = add((Fr(-1, 4), mul(dzn, dzn)))
        sS = add((Fr(-1, 4), mul(dz, dzn)))
        c2, C2, cC = mul(c, c), mul(C, C), mul(c, C)
        P = {0: Fr(1)}
        for k in range(1, D + 1):
            v = (1 - Fr(k, n)) * (1 - Fr(k * k, D * D))
            for e in (2 * k, -2 * k):
                P[e] = P.get(e, Fr(0)) + v
        lhs = add((2 * n * D * D, mul(mul(s2, s2), P)))
        rhs = add((n * n, mul(s2, C2)), (-4 * n, mul(sS, cC)), (4, mul(c2, S2)),
                  ((n - 1) * (n - 3), mul(s2, S2)), (-1, mul(c2, S2)))
        assert add((1, lhs), (-1, rhs)) == {}, n
        count += 1
    return count


# ---------------------------------------------------------------- radial functions for p = m = n-1, H = 0
def G(m, d, rho):
    return sum(comb(m, k) * comb(m, k + d) * rho ** k for k in range(m - d + 1))


def dG(m, d, rho):
    return sum(k * comb(m, k) * comb(m, k + d) * rho ** (k - 1) for k in range(1, m - d + 1))


def part_b(nmax=14):
    """[L]: A_d = d G_d + 2 rho G_d', B_d = d G_d.  Paper: a_k = k g_k + rho g_k', b_k = rho g_k'."""
    count = 0
    for n in range(2, nmax + 1):
        m = n - 1
        for rho in (Fr(1, 100), Fr(1, 3), Fr(1), Fr(7, 2), Fr(100)):
            for k in range(1, n):
                l = n - k
                A = {j: j * G(m, j, rho) + 2 * rho * dG(m, j, rho) for j in (k, l)}
                B = {j: j * G(m, j, rho) for j in (k, l)}
                a = {j: j * G(m, j, rho) + rho * dG(m, j, rho) for j in (k, l)}
                b = {j: rho * dG(m, j, rho) for j in (k, l)}
                assert A[k] == a[k] + b[k] and B[k] == a[k] - b[k]
                det = A[k] * B[l] + A[l] * B[k]
                assert det == 2 * (a[k] * a[l] - b[k] * b[l]) and det > 0
                count += 1
    return count


def part_c(nmax=9):
    """Rank of the real Jacobian of a -> (sum_j G_d(|a_j|^2) a_j^d)_{d=1..m} at a regular n-gon."""
    count, worst = 0, 1.0
    for n in range(2, nmax + 1):
        m = n - 1
        for r in (1e-2, 0.1, 0.5, 1.0, 2.0, 10.0):
            J = np.zeros((2 * m, 2 * n))
            for j in range(n):
                a = r * complex(math.cos(2 * math.pi * j / n + 0.3), math.sin(2 * math.pi * j / n + 0.3))
                rho = abs(a) ** 2
                for d in range(1, n):
                    g, gp = G(m, d, rho), dG(m, d, rho)
                    for q, da in enumerate((1.0, 1j)):
                        drho = 2 * (a.conjugate() * da).real
                        w = gp * drho * a ** d + g * d * a ** (d - 1) * da
                        J[2 * (d - 1), 2 * j + q] = w.real
                        J[2 * (d - 1) + 1, 2 * j + q] = w.imag
            J /= np.linalg.norm(J, axis=1, keepdims=True)
            sv = np.linalg.svd(J, compute_uv=False)
            ratio = sv[2 * m - 1] / sv[0]
            assert ratio > 1e-3, (n, r, ratio)
            worst = min(worst, ratio)
            count += 1
    return count, worst


def part_d(trials=4000):
    """Stability estimate of [S]; f_k(r) = r^k G_k(r^2), b_0 = (log(r^{-d} f_0(r)))' with respect to u = log r."""
    count, best = 0, 0.0
    for t in range(trials):
        n = random.randint(3, 9)
        d = n - 1
        spread = random.choice((0.001, 0.01, 0.1, 0.5, 1.5))
        centre = random.uniform(-1.0, 1.0)
        u = [centre + random.uniform(-spread, spread) for _ in range(n)]
        if random.random() < 0.5:
            th = [2 * math.pi * j / n + random.uniform(-spread, spread) for j in range(n)]
        else:
            th = [random.uniform(0, 2 * math.pi) for _ in range(n)]
        r = [math.exp(x) for x in u]
        U = max(abs(x) for x in u)
        g0 = [comb(d, l) ** 2 * math.exp((d - 2 * l) * U) for l in range(d + 1)]
        B = sum((d - 2 * l) * w for l, w in enumerate(g0)) / sum(g0)       # b_0 is nondecreasing in |u|
        assert 0 <= B < d

        def f(k, x):
            return x ** k * G(d, k, x * x)
        E = 0.0
        for k in range(1, d + 1):
            Fk = sum(f(k, r[i]) * complex(math.cos(k * th[i]), math.sin(k * th[i])) for i in range(n))
            E += 2 * (1 - k / n) * abs(Fk) * sum(r[i] ** (2 * d) / f(k, r[i]) for i in range(n))
        lhs = (d * d - B * B) * min(r) ** (2 * d) * sum((u[i] - u[j]) ** 2 for i in range(n) for j in range(i))
        assert lhs <= E * (1 + 1e-9) + 1e-12, (n, lhs, E)
        best = max(best, lhs / E if E else 0.0)
        count += 1
    return count, best


def part_e(nmax=12):
    """[M]: B_N = 1 + 2 sum (1-k/N) t^k [d_k(s t^2)/d_k(s)] cos k phi with t = r/R, s = R^2; paper: f_k(r)/f_k(R)."""
    count = 0
    for n in range(2, nmax + 1):
        m = n - 1
        for r, R in ((Fr(1, 3), Fr(1, 2)), (Fr(2, 3), Fr(1)), (Fr(1), Fr(5, 2)), (Fr(3), Fr(10, 3))):
            t, s = r / R, R * R
            for k in range(1, n):
                mine = (r ** k * G(m, k, r * r)) / (R ** k * G(m, k, R * R))
                theirs = t ** k * G(m, k, s * t * t) / G(m, k, s)
                assert mine == theirs
                count += 1
    return count


if __name__ == "__main__":
    print("(a) EXACT: identity for P_{D,1}, n = 2..16:", part_a(), "cases")
    print("(b) EXACT: determinants of [L] = 2 (a_k a_{n-k} - b_k b_{n-k}) > 0:", part_b(), "cases")
    c, w = part_c()
    print("(c) NUMERICAL: rank 2n-2 at regular n-gons, n = 2..9:", c, "cases, smallest sigma_{2m}/sigma_1 = %.3f" % w)
    c, b = part_d()
    print("(d) NUMERICAL: stability estimate of [S], n = 3..9:", c, "random configurations, largest lhs/E = %.3f" % b)
    print("(e) EXACT: test function of [M] = K(r,R,theta) of the paper:", part_e(), "coefficients")
    print("all checks passed")
