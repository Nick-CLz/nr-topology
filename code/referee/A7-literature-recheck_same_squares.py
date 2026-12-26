#!/usr/bin/env python3
"""A7-literature-recheck, script 2.   EXACT (Fractions) and symbolic (sympy).

Question (issue 2, the referee's proposed wording "what is different here: squares of Gegenbauer polynomials,
real lambda").  AFTD's angular step (blog post OP-3583 of 15 Dec 2026, Section 4; Lean: op3583_positive_square,
op3583_square_map, op3583_planar_residual, op3583_planar_comparison, op3583_trig_test) compares T_n with
    g_m(r) = sum_j v_j v_{j+r},   v_0 = 1,
    v_{j+1}/v_j = (k+2+2j)(m-j) / ((j+1)(k+2+2m-2(j+1))),    0 <= j < m,
so that Phi_t(g_m) = |sum_j v_j e^{ijt}|^2.   Claims tested here:

 (a) symbolic: this is the coefficient ratio of C_m^{(mu)}(cos(t/2)) with mu = k/2+1.  So AFTD's squares ARE the squares
     C_i^{(j/2+1)}(cos(t/2))^2 of the paper (l. 144-145 and Theorem thm:squares, mu = (lambda+1)/2, lambda = k+1);
 (b) my reading of the Lean definitions is right: the operator L_m annihilates g_m, and
     k L_m(T_m)(i) = 2(k+m+1) y(y+k)(y+k+1) R_k(m-r) R_k(m+r),  y = m-r, r = i+1   (op3583_planar_residual);
 (c) AFTD's T_n equals lambda * T_n^lambda of eq:T for real lambda = k+1;
 (d) T_n = sum_m beta_m g_m with beta_m * (sum_j v_j)^2 = lambda * kappa_m, kappa_m from eq:kappa2 of the paper.
     All beta_m >= 0 (which is what op3583_planar_comparison says, see the report, for k = 1 or k >= 2),
     beta_n > 0, beta_{n-1} = 0; also for the values 0 < k < 2, k != 1 that the Lean lemma leaves out.
"""
from fractions import Fraction as F
import sympy as sp


def poch(a, s):
    r = F(1)
    for i in range(s):
        r *= a + i
    return r


def fact(s):
    return poch(F(1), s)


# ---------------------------------------------------------------- (a) symbolic
j, m, k = sp.symbols("j m k", positive=True)
mu = k / 2 + 1
geg = (mu + j) * (m - j) / ((j + 1) * (mu + m - j - 1))          # ratio of (mu)_j (mu)_{m-j} / (j! (m-j)!)
aftd = (k + 2 + 2 * j) * (m - j) / ((j + 1) * (k + 2 + 2 * m - 2 * (j + 1)))
sym = sp.simplify(geg - aftd) == 0
print("[a] symbolic: AFTD ratio v_{j+1}/v_j  ==  Gegenbauer coefficient ratio with mu = k/2+1 :", sym)

# the coefficient formula itself, checked against sympy's Gegenbauer polynomials (independent of my normalisation)
z = sp.symbols("z")
okg = True
for M in range(0, 7):
    for kk in (sp.Integer(1), sp.Rational(5, 2), sp.Integer(4)):
        muv = kk / 2 + 1
        lhs = sp.expand(sp.gegenbauer(M, muv, (z + 1 / z) / 2))
        rhs = sp.expand(sum(sp.rf(muv, i) * sp.rf(muv, M - i) / (sp.factorial(i) * sp.factorial(M - i)) * z ** (M - 2 * i)
                            for i in range(M + 1)))
        okg &= sp.simplify(lhs - rhs) == 0
print("[a] C_M^(mu)(cos phi) = sum_i (mu)_i (mu)_{M-i}/(i!(M-i)!) e^{i(M-2i)phi}, M <= 6, against sympy :", okg)


# ---------------------------------------------------------------- AFTD objects
def v_seq(k, m):
    v = [F(1)]
    for i in range(m):
        v.append(v[-1] * (k + 2 + 2 * i) * (m - i) / ((i + 1) * (k + 2 + 2 * m - 2 * (i + 1))))
    return v


def auto(v):
    n = len(v)
    return [sum(v[i] * v[i + l] for i in range(n - l)) for l in range(n)]


def sqmap(k, n, u, i):           # op3583_square_map k n u  at index i (row r = i+1)
    U = lambda q: u[q] if q < len(u) else F(0)
    return ((k + 2 * (i + 1)) * (n - i) * (k + 2 + i + n) * U(i)
            - 2 * (i + 1) * ((k + 2) ** 2 + 2 * (k + 2) * n - (k + 2) - 2 * (i + 1) ** 2 + 2 * n * n) * U(i + 1)
            - (k - 2 * (i + 1)) * (i + 2 + n) * (k - i + n) * U(i + 2))


def Rf(a, s):
    return poch(a, s) / fact(s)


def T_aftd(k, n):
    return [(n + k + 1 - r) * Rf(k + 1, n - r) * Rf(k + 1, n + r) for r in range(n + 1)]


def T_paper(lam, N):             # eq:T
    return [poch(lam + 1, N - r) / fact(N - r) * poch(lam, N + r) / fact(N + r) for r in range(N + 1)]


def F43(num, den, M):            # terminating 4F3(-M,...;...;1)
    s = t = F(1)
    for q in range(M):
        for x in num:
            t *= x + q
        for x in den:
            t /= x + q
        t /= q + 1
        s += t
    return s


def kappa(lam, N, i):            # eq:kappa2 of the paper, lambda > 1
    M = N - i
    qf = lambda s: poch(lam + 1, s) / fact(s)
    Phi1 = F43([F(-M), N + lam + i, lam + 1 + i, lam / 2 + 1 + i], [lam + F(1, 2) + i, (lam + 1) / 2 + i, lam + 2 * i + 2], M)
    K = (poch(lam, N) * (lam + N) / (lam * fact(N)) * (-1) ** i * poch(F(-N), i) * poch(N + lam, i) * poch(lam / 2 + 1, i)
         / (poch(lam + 1 + i, i) * poch((lam + 1) / 2, i)) * poch(lam + F(1, 2) + i, M) / poch(F(1, 2), N))
    return K * (qf(i) - qf(N - 1)) * Phi1


ks = [F(1), F(2), F(3), F(4), F(7), F(5, 2), F(11, 3), F(1, 3), F(1, 2), F(3, 2), F(19, 10), F(1, 100)]
NM = 13
bad = dict(annihilate=0, residual=0, T=0, kappa=0, sign=0, middle=0, top=0)
cnt = 0
for kk in ks:
    lam = kk + 1
    for n in range(1, NM + 1):
        T = T_aftd(kk, n)
        bad["T"] += T != [lam * x for x in T_paper(lam, n)]
        g = [auto(v_seq(kk, q)) for q in range(n + 1)]
        bad["annihilate"] += any(sqmap(kk, n, g[n], i) != 0 for i in range(n + 4))
        for i in range(n):
            r = i + 1
            y = n - r
            bad["residual"] += kk * sqmap(kk, n, T, i) != 2 * (kk + n + 1) * y * (y + kk) * (y + kk + 1) * Rf(kk, n - r) * Rf(kk, n + r)
        # expansion T = sum beta_q g_q by downward elimination
        rest = list(T)
        beta = [F(0)] * (n + 1)
        for q in range(n, -1, -1):
            beta[q] = rest[q] / g[q][q]
            for r in range(q + 1):
                rest[r] -= beta[q] * g[q][r]
        assert all(x == 0 for x in rest)
        for q in range(n + 1):
            s = sum(v_seq(kk, q))
            bad["kappa"] += beta[q] * s * s != lam * kappa(lam, n, q)
            bad["sign"] += beta[q] < 0
            cnt += 1
        bad["middle"] += beta[n - 1] != 0
        bad["top"] += not beta[n] > 0
print(f"[b-d] k in {[str(x) for x in ks]}, n <= {NM}: {cnt} coefficients beta; failures {bad}")

# negative control: with a slightly different Gegenbauer parameter the operator must not annihilate, and signs must fail
def v_wrong(k, m, d):
    v = [F(1)]
    for i in range(m):
        v.append(v[-1] * (k + 2 + d + 2 * i) * (m - i) / ((i + 1) * (k + 2 + d + 2 * m - 2 * (i + 1))))
    return v


ctrl = sum(any(sqmap(F(2), 6, auto(v_wrong(F(2), 6, d)), i) != 0 for i in range(6)) for d in (F(1), F(-1), F(1, 10)))
print("[control] squares with a different parameter are not annihilated:", ctrl, "of 3")
ok = sym and okg and not any(bad.values()) and ctrl == 3
print("RESULT:", "PASS - AFTD's comparison squares are the paper's squares C_i^{(j/2+1)}(cos(t/2))^2, and the coefficients "
      "of the paper's Theorem thm:squares are AFTD's cone coefficients" if ok else "FAIL")
