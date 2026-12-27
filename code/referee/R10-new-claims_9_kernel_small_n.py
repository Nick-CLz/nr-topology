#!/usr/bin/env python3
"""R10-new-claims, part 9: independent support for "part (iii) holds with eta_n = 1" for small n.

(A) EXACT.  T(C): symmetric Toeplitz matrix of order m = n-1 with diagonal 1/m and entries beta_k(C)/(m^2-k^2), beta_k = C g_k'/g_k,
    g_k(C) = [w^k](C+w+1/w)^m.  The paper encloses T(C) on intervals; here T(C) is treated as a matrix of rational functions of X = C^2:
    T(2) is positive definite (beta_k(2)/(m^2-k^2) = 1/(2m-1) < 1/m), the matrix is continuous in C > 0, and det T(C) is a rational function
    whose denominator is positive; so T(C) is positive definite for all C > 0 if the numerator of det T has no positive zero.
    By centrosymmetry det T splits into a symmetric and an antisymmetric block.  Absence of positive zeros is decided by Descartes' rule
    and bisection (Vincent-Collins-Akritas) in integer arithmetic.
(B) NUMERICAL.  Direct minimisation of calV(C_1,C_2,theta)/(cosh(m tau)-1) over C_2 > 0, tau > 0, theta (many starts), n = 3..8.
(C) EXACT/NUMERICAL. n = 30, C = 0.745: smallest eigenvalue of T(C) is negative (statement in Section 9.2), n = 29: positive on a grid.

    python3 R10-new-claims_9_kernel_small_n.py [n_max [n_min]]     default 11 3; if n_min is given only (A) is run, for n_min <= n <= n_max
"""
import sys
import time
from fractions import Fraction as Fr
from math import comb, factorial, gcd

import numpy as np
from scipy.optimize import minimize

t0 = time.time()
ok_all = True


def report(name, ok, extra=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {extra}", flush=True)


# ------------------------------------------------------------------ integer polynomials in X (lists, low degree first)
def trim(p):
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def add(p, q, c=1):
    r = [0] * max(len(p), len(q))
    for i, v in enumerate(p):
        r[i] += v
    for i, v in enumerate(q):
        r[i] += c * v
    return trim(r)


def mul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, v in enumerate(p):
        if v:
            for j, w in enumerate(q):
                r[i + j] += v * w
    return trim(r)


def divexact(p, q):
    p = p[:]
    if len(p) == 1 and p[0] == 0:
        return [0]
    out = [0] * (len(p) - len(q) + 1)
    for i in range(len(out) - 1, -1, -1):
        c, r = divmod(p[i + len(q) - 1], q[-1])
        assert r == 0
        out[i] = c
        if c:
            for j, w in enumerate(q):
                p[i + j] -= c * w
    assert not any(p)
    return trim(out)


def det(M):
    """Bareiss, with row exchanges"""
    n = len(M)
    M = [row[:] for row in M]
    prev, sign = [1], 1
    for k in range(n - 1):
        if M[k][k] == [0]:
            for i in range(k + 1, n):
                if M[i][k] != [0]:
                    M[k], M[i] = M[i], M[k]
                    sign = -sign
                    break
            else:
                return [0]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = divexact(add(mul(M[i][j], M[k][k]), mul(M[i][k], M[k][j]), -1), prev)
        prev = M[k][k]
    return [sign * c for c in M[-1][-1]]


def variations(p):
    s = [c > 0 for c in p if c != 0]
    return sum(a != b for a, b in zip(s, s[1:]))


def shift1(p):                                                 # p(x+1)
    p = p[:]
    n = len(p)
    for i in range(n - 1):
        for j in range(n - 2, i - 1, -1):
            p[j] += p[j + 1]
    return p


def var01(p):                                                  # variations for the interval (0,1): (1+x)^d p(1/(1+x))
    return variations(shift1(p[::-1]))


def no_root_01(p, depth=0, stat=None):
    """True if p has no root in the open interval (0,1); exact.  False if a root is found or proved."""
    if stat is not None:
        stat[0] += 1
        stat[1] = max(stat[1], depth)
    v = var01(p)
    if v == 0:
        return True
    if v == 1:
        return False
    if depth > 60:
        raise RuntimeError("depth")
    d = len(p) - 1
    half = [c << (d - i) for i, c in enumerate(p)]             # 2^d p(x/2)
    right = shift1(half)                                       # 2^d p((x+1)/2)
    if right[0] == 0:
        return False
    return no_root_01(half, depth + 1, stat) and no_root_01(right, depth + 1, stat)


def no_positive_root(p, stat):
    g = 0
    for c in p:
        g = gcd(g, c)
    p = [c // g for c in p]
    while p[0] == 0:                                           # factor X^a: only the zero X = 0
        p = p[1:]
    if variations(p) == 0:
        stat[0] += 1
        return True, "all coefficients of one sign"
    if sum(p) == 0:
        return False, "root at 1"
    a = no_root_01(p, 0, stat)
    b = no_root_01(p[::-1], 0, stat)                           # (1, infinity)
    return a and b, f"{variations(p)} sign changes, bisection"


# controls for the root test
assert no_positive_root([2, -3, 1], [0, 0])[0] is False        # (x-1)(x-2)
assert no_positive_root([6, -5, 1], [0, 0])[0] is False        # (x-2)(x-3)
assert no_positive_root([1, -1, 1], [0, 0])[0] is True
assert no_positive_root([26, -50, 25], [0, 0])[0] is True      # 25(x-1)^2+1
assert no_positive_root(mul([1, -3], [1, 0, 1]), [0, 0])[0] is False


def G_poly(m, k):
    """g_k(C) = C^e G_k(X), e = (m-k) mod 2; G_k as integer list"""
    q = [0] * ((m - k) // 2 + 1)
    for l in range((m - k) // 2 + 1):
        q[(m - k) // 2 - l] = factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))
    return q


def entries(m):
    """beta_k/(m^2-k^2) = num/den in X (k = 1..m-1); diagonal 1/m"""
    ent = {0: ([1], [m])}
    for k in range(1, m):
        G = G_poly(m, k)
        e = (m - k) % 2
        num = [(e + 2 * i) * c for i, c in enumerate(G)]
        den = [(m * m - k * k) * c for c in G]
        ent[k] = (trim(num), den)
    return ent


nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 11
nmin = int(sys.argv[2]) if len(sys.argv) > 2 else 3
only_A = len(sys.argv) > 2
for n in range(nmin, nmax + 1):
    t1 = time.time()
    m = n - 1
    ent = entries(m)
    if n <= 7:                                                 # entries against the definition at C = 3/2
        C = Fr(3, 2)
        for k in range(1, m):
            g = [sum(Fr(c) * C ** (2 * i + (m - k) % 2) for i, c in enumerate(G_poly(m, k)))]
            mult = sum(comb(m, l) * comb(m - l, l + k) * C ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
            dm = sum(comb(m, l) * comb(m - l, l + k) * (m - 2 * l - k) * C ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
            assert g[0] == mult
            num, den = ent[k]
            ev = lambda p: sum(Fr(c) * C ** (2 * i) for i, c in enumerate(p))
            assert ev(num) / ev(den) == dm / mult / (m * m - k * k)
    # T(2): beta_k(2)/(m^2-k^2) = 1/(2m-1)
    for k in range(1, m):
        num, den = ent[k]
        assert Fr(sum(c * 4 ** i for i, c in enumerate(num)), sum(c * 4 ** i for i, c in enumerate(den))) == Fr(1, 2 * m - 1)
    # block decomposition: T e = with J the flip; symmetric block: t_{i-j} + t_{i+j-...}
    h = m // 2
    idx = [i for i in range(m)]
    t = lambda d: abs(d)
    # rows i < ceil(m/2); symmetric vectors (v_i = v_{m-1-i}), antisymmetric vectors (v_i = -v_{m-1-i})
    blocks = []
    A = [[((t(i - j), 1), (t(i - (m - 1 - j)), 1)) for j in range(h)] for i in range(h)]
    B = [[((t(i - j), 1), (t(i - (m - 1 - j)), -1)) for j in range(h)] for i in range(h)]
    if m % 2:                                                  # middle entry: symmetrised with factor sqrt2; use 2 x middle row for a polynomial form
        for i in range(h):
            A[i].append(((t(i - h), 1),))
        A.append([((t(h - j), 2),) for j in range(h)] + [((0, 1),)])
    blocks = [A] + ([B] if h else [])
    verdict, info, stat = True, [], [0, 0]
    test_C = [Fr(3, 7), Fr(149, 200), Fr(19, 10), Fr(5)] if n <= 13 else [Fr(149, 200)]
    prod = {C: Fr(1) for C in test_C}                          # det T(C) from the two polynomial blocks, against a direct determinant
    for M in blocks:
        ks = sorted({k for row in M for cell in row for k, _ in cell})
        den = [1]
        for k in ks:
            if k > 0:
                den = mul(den, ent[k][1])
        den = [m * c for c in den]
        full = {}
        for k in ks:
            q = divexact(den, ent[k][1])
            full[k] = mul(ent[k][0], q)
        P = []
        for row in M:
            r = []
            for cell in row:
                s = [0]
                for k, c in cell:
                    s = add(s, full[k], c)
                r.append(s)
            P.append(r)
        D = det(P)
        for C in test_C:
            X = C * C
            ev = lambda p: sum(Fr(c) * X ** i for i, c in enumerate(p))
            prod[C] *= ev(D) / ev(den) ** len(M)
        # common factors with the (positive) denominators are harmless: they have no positive zeros
        good, how = no_positive_root(D, stat)
        val2 = sum(c * 4 ** i for i, c in enumerate(D))
        good = good and val2 > 0                               # sign at C = 2
        verdict = verdict and good
        info.append(f"order {len(M)}, degree {len(D) - 1} ({how})")
    for C in test_C:                                           # exact comparison with det T(C) from the definition of g_k
        g = [sum(comb(m, l) * comb(m - l, l + k) * C ** (m - 2 * l - k) for l in range((m - k) // 2 + 1)) for k in range(m)]
        dg = [sum(comb(m, l) * comb(m - l, l + k) * (m - 2 * l - k) * C ** (m - 2 * l - k) for l in range((m - k) // 2 + 1)) for k in range(m)]
        e = [Fr(1, m)] + [dg[k] / g[k] / (m * m - k * k) for k in range(1, m)]
        A_ = [[e[abs(i - j)] for j in range(m)] for i in range(m)]
        d, posdef = Fr(1), True
        for k in range(m):                                     # Gaussian elimination without exchanges: pivots > 0 iff positive definite
            piv = A_[k][k]
            posdef = posdef and piv > 0
            d *= piv
            for i in range(k + 1, m):
                f_ = A_[i][k] / piv
                A_[i] = [x - f_ * y for x, y in zip(A_[i], A_[k])]
        assert d == prod[C] and posdef, (n, C)
    report(f"(A) n = {n}: det T(C) has no zero for C > 0, so T(C) is positive definite and calV > 0", verdict,
           "; ".join(info) + f"; {stat[0]} intervals, depth {stat[1]}; {time.time() - t1:.1f} s")
if only_A:
    print(f"elapsed {time.time() - t0:.1f} s")
    print("ALL PASS" if ok_all else "SOME CHECK FAILED")
    sys.exit(0 if ok_all else 1)


# ------------------------------------------------------------------ (B)
def coeffs(m):
    return [np.array([factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k)) for l in range((m - k) // 2 + 1)], float)
            for k in range(m + 1)]


def calV_ratio(v, m, co):
    c2, tau, th = np.exp(v[0]), np.exp(v[1]), v[2]
    c1 = c2 * np.exp(tau)
    n = m + 1
    out = 2 * np.sinh(m * tau / 2) ** 2
    s = out
    for k in range(1, m):
        e = m - k - 2 * np.arange(len(co[k]))
        L = np.log(np.sum(co[k] * c1 ** e) / np.sum(co[k] * c2 ** e))
        s += 2 * (1 - k / n) * 2 * np.sinh(L / 2) ** 2 * np.cos(k * th)
    kk = np.arange(1, m + 1)
    F = 1 + 2 * np.sum((1 - kk / n) * np.cos(kk * th))
    return (s + max(F, 0.0)) / out


rng = np.random.default_rng(10)
for n in range(3, 9):
    m = n - 1
    co = coeffs(m)
    best = (9e9, None)
    for _ in range(60):
        v0 = np.array([rng.uniform(-4, 2), rng.uniform(-6, 1.5), rng.uniform(0, np.pi)])
        r = minimize(calV_ratio, v0, args=(m, co), method="Nelder-Mead", bounds=[(-9, 5), (-9, 2.5), (0, np.pi)],
                     options=dict(xatol=1e-7, fatol=1e-10, maxiter=1500))
        if r.fun < best[0]:
            best = (r.fun, r.x)
    c2, tau, th = np.exp(best[1][0]), np.exp(best[1][1]), best[1][2]
    lower = {3: 2 / 3, 4: 2 / 9}.get(n, 0.0)
    report(f"(B) n = {n}: min calV/(cosh(m tau)-1) = {best[0]:.6f}", best[0] > lower,
           f"at C_2 = {c2:.4g}, tau = {tau:.3g}, theta/(2 pi/n) = {th * n / (2 * np.pi):.4f}" + (f"; proved lower bound {lower:.4f}" if lower else ""))


# ------------------------------------------------------------------ (C)
def Tmat(m, C):
    ent = [1 / m]
    for k in range(1, m):
        G = [Fr(c) for c in G_poly(m, k)]
        e = (m - k) % 2
        X = Fr(C) ** 2
        g = sum(c * X ** i for i, c in enumerate(G))
        d = sum((e + 2 * i) * c * X ** i for i, c in enumerate(G))
        ent.append(float(d / g / (m * m - k * k)))
    return np.array([[ent[abs(i - j)] for j in range(m)] for i in range(m)])


l30 = np.linalg.eigvalsh(Tmat(29, Fr(745, 1000)))[0]
l29 = min(np.linalg.eigvalsh(Tmat(28, Fr(i, 50)))[0] for i in range(1, 101))
report("(C) n = 30, C = 0.745: smallest eigenvalue of T(C) negative; n = 29: positive on a grid of 100 points in (0,2]", l30 < 0 < l29, f"{l30:.3e}, {l29:.3e}")
print(f"elapsed {time.time() - t0:.1f} s")
print("ALL PASS" if ok_all else "SOME CHECK FAILED")
sys.exit(0 if ok_all else 1)
