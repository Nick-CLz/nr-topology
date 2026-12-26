#!/usr/bin/env python3
"""
F5-new-claims_toeplitz30.py  --  referee F5-new-claims

Checks around the Toeplitz criterion of the proposition on negative shifts.

 (1) EXACT:     g_k(2) = binom(2m, m+k) and beta_k(2)/(m^2-k^2) = 1/(2m-1) for 2 <= m <= 40;
                limits of beta_k at 0.
 (2) EXACT:     for n = 30 the matrix T(149/200) is NOT positive semidefinite
                (an integer vector v with v^T T v < 0, and the first nonpositive leading minor).
 (3) NUMERICAL: window of C in which T(C) is indefinite for n = 30,...; smallest eigenvalue for n = 29;
                the same for n = 31,...,60.
 (4) NUMERICAL: for C >= 2 (where the paper has a proof for every n) the smallest eigenvalue of T(C)
                is positive for 3 <= n <= 40 and n = 50, 60, 80, 2 <= C <= 1e6.

Runs in a few seconds.
"""
import os
import sys
from fractions import Fraction
from math import comb, factorial

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np


def gamma_table(m):
    f = [factorial(i) for i in range(m + 1)]
    return [[(m - 2 * l - k, f[m] // (f[l] * f[l + k] * f[m - 2 * l - k]))
             for l in range((m - k) // 2 + 1)] for k in range(m + 1)]


def g_exact(G, k, C):
    return sum(c * C ** e for e, c in G[k])


def beta_exact(G, m, k, C):
    if C == 0:
        return Fraction((m - k) % 2)
    num = sum(e * c * C ** e for e, c in G[k])
    return Fraction(num) / g_exact(G, k, C)


def T_exact(G, m, C):
    t = [Fraction(1, m)] + [beta_exact(G, m, k, C) / (m * m - k * k) for k in range(1, m)]
    return [[t[abs(i - j)] for j in range(m)] for i in range(m)]


def beta_float(G, m, C):
    out = np.zeros(m)
    for k in range(m):
        N = 0.0
        D = 0.0
        emax = m - k
        for e, c in G[k]:
            # common factor C^emax removed for C >= 1 (avoids overflow; all terms are positive)
            t = float(c) * (C ** (e - emax) if C >= 1.0 else C ** e)
            D += t
            N += e * t
        out[k] = N / D
    return out


def T_float(G, m, C):
    b = beta_float(G, m, C)
    t = np.array([1.0 / m] + [b[k] / (m * m - k * k) for k in range(1, m)])
    idx = np.abs(np.subtract.outer(np.arange(m), np.arange(m)))
    return t[idx]


def lmin(G, m, C):
    return float(np.linalg.eigvalsh(T_float(G, m, C))[0])


def leading_minor_signs(M):
    """Signs of the leading principal minors of an exact rational symmetric matrix (Bareiss on integers)."""
    n = len(M)
    L = 1
    for row in M:
        for x in row:
            d = x.denominator
            from math import gcd
            L = L * d // gcd(L, d)
    A = [[int(x * L) for x in row] for row in M]
    prev = 1
    signs = []
    for k in range(n):
        p = A[k][k]
        signs.append((p > 0) - (p < 0))
        if p == 0:
            break
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * p - A[i][k] * A[k][j]) // prev
        prev = p
    return signs


def main():
    ok = True
    # ---------------- (1) ----------------
    for m in range(2, 41):
        G = gamma_table(m)
        for k in range(0, m + 1):
            assert g_exact(G, k, Fraction(2)) == comb(2 * m, m + k), (m, k)
        for k in range(0, m):
            assert beta_exact(G, m, k, Fraction(2)) == Fraction(m * m - k * k, 2 * m - 1), (m, k)
            # limit at 0 = lowest exponent of g_k
            assert min(e for e, _ in G[k]) == (m - k) % 2
            # 0 <= beta_k <= m-k and monotone on a few rational points
            vals = [beta_exact(G, m, k, Fraction(j, 7)) for j in range(1, 40)]
            assert all(0 <= v <= m - k for v in vals) and all(x <= y for x, y in zip(vals, vals[1:]))
    print("(1) EXACT  g_k(2)=binom(2m,m+k), beta_k(2)=(m^2-k^2)/(2m-1), beta_k(0+)=parity, 0<=beta_k<=m-k,"
          " monotone on a grid: OK for 2<=m<=40")

    # ---------------- (2) ----------------
    n = 30
    m = n - 1
    G = gamma_table(m)
    C = Fraction(149, 200)
    Tq = T_exact(G, m, C)
    Tf = np.array([[float(x) for x in row] for row in Tq])
    w, V = np.linalg.eigh(Tf)
    v = V[:, 0]
    vi = [int(round(x * 10 ** 6)) for x in v]
    q = sum(vi[i] * Tq[i][j] * vi[j] for i in range(m) for j in range(m))
    nv = sum(x * x for x in vi)
    print("(2) n=30, C=149/200: float lambda_min = %.6e" % w[0])
    print("    EXACT  v^T T v / v^T v = %.6e  with the integer vector v = round(1e6 * eigenvector);"
          " sign(v^T T v) = %d" % (float(q / nv), (q > 0) - (q < 0)))
    ok &= (q < 0)
    sg = leading_minor_signs(Tq)
    first_bad = next((i + 1 for i, s in enumerate(sg) if s <= 0), None)
    print("    EXACT  first leading principal minor that is not positive: order", first_bad)
    ok &= first_bad is not None
    # the same exact test for n=29 at the same point must give 'positive definite'
    G29 = gamma_table(28)
    sg29 = leading_minor_signs(T_exact(G29, 28, C))
    print("    EXACT  n=29, C=149/200: all 28 leading principal minors positive:", all(s > 0 for s in sg29))
    ok &= all(s > 0 for s in sg29)

    # ---------------- (3) ----------------
    Cs = np.linspace(0.005, 2.0, 400)
    print("(3) NUMERICAL (double precision eigenvalues), grid 0.005..2 step 0.005, then local refinement")
    print("    n   min_C lambda_min   at C      window where lambda_min<0")
    for n in [26, 27, 28, 29, 30, 31, 32, 35, 40, 50, 60]:
        m = n - 1
        G = gamma_table(m)
        lam = np.array([lmin(G, m, c) for c in Cs])
        i = int(lam.argmin())
        # refine the minimum by golden section on [C_{i-1}, C_{i+1}]
        a, b = Cs[max(i - 1, 0)], Cs[min(i + 1, len(Cs) - 1)]
        gr = (5 ** 0.5 - 1) / 2
        for _ in range(40):
            c1 = b - gr * (b - a)
            c2 = a + gr * (b - a)
            if lmin(G, m, c1) < lmin(G, m, c2):
                b = c2
            else:
                a = c1
        cm = (a + b) / 2
        lm = lmin(G, m, cm)
        win = ""
        if lm < 0:
            neg = Cs[lam < 0]
            lo, hi = neg.min(), neg.max()
            # bisect the two ends
            x0, x1 = lo - 0.005, lo
            for _ in range(40):
                xm = (x0 + x1) / 2
                if lmin(G, m, xm) < 0:
                    x1 = xm
                else:
                    x0 = xm
            y0, y1 = hi, hi + 0.005
            for _ in range(40):
                ym = (y0 + y1) / 2
                if lmin(G, m, ym) < 0:
                    y0 = ym
                else:
                    y1 = ym
            win = "(%.5f, %.5f)" % (x1, y0)
        print("   %3d   %+.6e   %.5f   %s" % (n, lm, cm, win))

    # ---------------- (4) ----------------
    worst = 1.0
    for n in list(range(3, 41)) + [50, 60, 80]:
        m = n - 1
        G = gamma_table(m)
        for C in np.concatenate([np.linspace(2.0, 4.0, 21), np.logspace(np.log10(4.0), 6, 25)]):
            lm = lmin(G, m, float(C))
            worst = min(worst, lm * m)       # lambda_min relative to the diagonal entry 1/m
            if lm <= 0:
                ok = False
                print("    !!! n=%d C=%g lambda_min=%g" % (n, C, lm))
    print("(4) NUMERICAL  C>=2, n=3..40,50,60,80, C in [2,1e6]: smallest m*lambda_min(T(C)) = %.4e  (>0 expected)" % worst)
    print("RESULT:", "all checks passed" if ok else "SOME CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
