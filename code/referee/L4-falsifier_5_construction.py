"""Checker L4, part 5: the construction in the proof of Theorem thm:limits(ii), carried out literally for n = 5,...,24.

For every n: the sets Lambda_l of the draft, the closed formulas for T_l(k), the sign conditions before and after the
perturbation, the second-order expansion with Q, then an integer a, the radii r_l and exponents p_j of the draft, positive
coefficients c_j(k), and finally E_k(x) for the polynomials g_k = sum_j c_j(k) tau^{p_j}, evaluated term by term with 60 digits.
At the end: the displayed formulas for n = 6 and for Q, and the first sentences of Part A (form of E_k for H >= -1).
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import time
from mpmath import mp, mpf, cos, sin, exp, pi

T0 = time.time()
mp.dps = 60


def groups(n, eps):
    """list of lists of angles, heaviest group first, as in the draft"""
    if n == 6:
        a, b = pi / 2 + eps, pi / 4
        return [[a, -a], [b, -b], [mpf(0)], [mpf(0)]]
    if n % 2:
        M = n // 2
        th = [(2 * l - 1) * pi / n for l in range(1, M + 1)]
    else:
        M = n // 2
        th = [2 * pi * l / n for l in range(1, M)]
    t1, t2 = th[0], th[1]
    th[0], th[1] = t1 + eps * sin(t2), t2 - eps * sin(t1)
    g = [[t, -t] for t in th] + [[pi]]
    return g if n % 2 else [[mpf(0)]] + g


def T(G, k):
    out, s = [], mpf(0)
    for A in G:
        s += sum(cos(k * t) for t in A)
        out.append(s)
    return out


def both(v, tol=mpf(10) ** -45):
    return max(v) > tol and min(v) < -tol


worst_T = worst_Q = worst_E = mpf(0)
rows = []
for n in range(5, 25):
    # unperturbed: formulas and signs for 2 <= k <= n-2
    if n != 6:
        G0 = groups(n, mpf(0))
        assert sum(len(A) for A in G0) == n
        M = n // 2
        for k in range(1, n):
            kap = k * pi / n
            v = T(G0, k)
            f = [sin(2 * l * kap) / sin(kap) for l in range(1, M + 1)] + [mpf(0)] if n % 2 else [sin((2 * l + 1) * kap) / sin(kap) for l in range(M)] + [mpf(0)]
            worst_T = max(worst_T, max(abs(a - b) for a, b in zip(v, f)))
            if 2 <= k <= n - 2:
                assert both(v), (n, k)
                assert (v[0] > 0) == (n % 2 == 0 or k < n / 2)
        assert T(G0, 1)[0] > 0 and (T(G0, n - 1)[0] < 0 if n % 2 else T(G0, n - 1)[0] > 0)
        t1, t2 = (pi / n, 3 * pi / n) if n % 2 else (2 * pi / n, 4 * pi / n)
        Q = sin(t2) ** 2 * cos(t1) + sin(t1) ** 2 * cos(t2)
        assert Q > 0
        if n % 2:
            assert abs(Q - 2 * sin(pi / n) ** 2 * cos(pi / n) * cos(2 * pi / n) * (3 + 2 * cos(2 * pi / n))) < mpf(10) ** -50
        e = mpf(10) ** -10
        G1 = groups(n, e)
        worst_Q = max(worst_Q, abs(T(G1, 1)[-1] / e ** 2 + Q), abs(T(G1, n - 1)[-1] / e ** 2 - (-1) ** (n + 1) * (n - 1) ** 2 * Q))
    # a perturbation that satisfies the criterion
    eps = mpf(1) / 2
    while not all(both(T(groups(n, eps), k)) for k in range(1, n)):
        eps /= 2
        assert eps > mpf(10) ** -8
    # take a smaller one: the statement is "if epsilon is small"
    for q in (2, 5, 20, 100):
        assert all(both(T(groups(n, eps / q), k)) for k in range(1, n)), (n, q)
    G = groups(n, eps)
    N = len(G)
    a = 2
    while True:
        r = [mpf(1)] + [exp(-mpf(a) ** (-2 * (N - l + 1)) / 2) for l in range(2, N + 1)]
        p = [a ** (2 * (N - j) + 1) for j in range(1, N)] + [0]
        lr = [mpf(0)] + [-mpf(a) ** (-2 * (N - l + 1)) / 2 for l in range(2, N + 1)]
        s = [[sum(cos(k * t) for t in A) for A in G] for k in range(1, n)]
        TT = [[sum(exp((k + 2 * p[j]) * lr[l]) * s[k - 1][l] for l in range(N)) for j in range(N)] for k in range(1, n)]
        if all(both(v) for v in TT):
            break
        a *= 2
    assert all(x > y for x, y in zip(r, r[1:])) and all(x > y for x, y in zip(p, p[1:]))
    # positive coefficients with sum_j c_j T~_j = 0, polynomials, zero
    for k in range(1, n):
        v = TT[k - 1]
        pos, neg = sum(x for x in v if x > 0), -sum(x for x in v if x < 0)
        c = [1 / pos if x > 0 else 1 / neg for x in v]
        assert min(c) > 0
        gk = [sum(cj * exp(2 * pj * lr[l]) for cj, pj in zip(c, p)) for l in range(N)]       # g_k(r_l^2)
        E = mpf(0)
        scale = mpf(0)
        for l in range(N):
            for t in G[l]:
                E += r[l] ** k * gk[l] * (cos(k * t) + 1j * sin(k * t))
                scale += r[l] ** k * gk[l]
        worst_E = max(worst_E, abs(E) / scale)
    rows.append((n, N, float(eps), a, len(str(p[0])) - 1))
print(f"formulas for T_l(k): largest error {mp.nstr(worst_T, 3)}; second-order terms -Q and (+-)(n-1)^2 Q: largest error {mp.nstr(worst_Q, 3)} at epsilon = 1e-10")
print(f"n = 5..24: sign conditions, order of radii and exponents, positive coefficients hold; largest |E_k(x)|/sum_j|x_j|^k g_k: {mp.nstr(worst_E, 3)}")
print("   (n, number N of sets, epsilon, first admissible power a of 2, order of magnitude of the degree 10^m):")
print("  ", rows)

# ---------------------------------------------------------------- displayed formulas, and the first sentences of Part A
import math
import numpy as np
import sympy as sp

e, t, tau = sp.symbols("e t tau", real=True)
L = [[sp.pi / 2 + e, -sp.pi / 2 - e], [sp.pi / 4, -sp.pi / 4], [0], [0]]
Tl = lambda l, k: sum(sp.cos(k * v) for A in L[:l] for v in A)
w = sp.sqrt(2)
shown = {(1, 1): -2 * sp.sin(e), (2, 1): w - 2 * sp.sin(e), (1, 2): -2 * sp.cos(2 * e), (4, 2): 2 - 2 * sp.cos(2 * e), (1, 3): 2 * sp.sin(3 * e),
         (2, 3): 2 * sp.sin(3 * e) - w, (1, 4): 2 * sp.cos(4 * e), (2, 4): 2 * sp.cos(4 * e) - 2, (1, 5): -2 * sp.sin(5 * e), (4, 5): 2 - w - 2 * sp.sin(5 * e)}
print("n = 6, the ten displayed values T_l(k): identities", all(sp.simplify(sp.expand_trig(Tl(*key) - v)) == 0 for key, v in shown.items()))
Q = sp.sin(3 * t) ** 2 * sp.cos(t) + sp.sin(t) ** 2 * sp.cos(3 * t)
print("formula for Q (t = pi/n): identity", sp.simplify(sp.expand_trig(Q - 2 * sp.sin(t) ** 2 * sp.cos(t) * sp.cos(2 * t) * (3 + 2 * sp.cos(2 * t)))) == 0)
rng = np.random.default_rng(0)
f, dev = math.factorial, 0.0
for n in range(2, 9):
    m = n - 1
    for H in (sp.Integer(-1), sp.Rational(-9, 10), sp.Rational(-1, 2), sp.Integer(0), sp.Integer(2)):
        x = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        z = np.exp(2j * np.pi * np.arange(64) / 64)
        co = np.fft.fft(((float(H) + np.abs(z[:, None] - x) ** 2) ** m).sum(1)) / 64
        for k in range(1, n):
            g = sp.Poly(sum(sp.Rational(f(m), f(l) * f(l + k) * f(m - 2 * l - k)) * tau ** l * (H + 1 + tau) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1)), tau)
            c = [g.coeff_monomial(tau ** i) for i in range(g.degree() + 1)]
            assert g.degree() == m - k and min(c) >= 0 and (c[0] > 0 if (H > -1 or k == m) else c[0] == 0)
            E = (x ** k * np.polyval([float(v) for v in c[::-1]], np.abs(x) ** 2)).sum()
            dev = max(dev, abs(co[-k] - (-1) ** k * E) / np.abs(co).max())
print(f"Part A, n = 2..8, H = -1, -9/10, -1/2, 0, 2: g_k has degree n-1-k, coefficients >= 0, g_k(0) > 0 for H > -1; Fourier coefficients: deviation {dev:.1e}")
print(f"total time {time.time() - T0:.1f}s")
