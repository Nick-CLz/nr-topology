#!/usr/bin/env python3
"""R03-toeplitz, part 3.  No file of the repository is read.

  A  EXACT: for n = 30 the matrix T(C) of Section 9.2 (sec:toeplitz) is not positive semidefinite
     at C = 0.745 = 149/200.  Two exact proofs: an integer vector v with v^T T v < 0 (rational
     arithmetic), and the exact leading principal minors (fraction-free elimination of the matrix
     multiplied by the common denominator): the first 28 are positive, the determinant is negative,
     so there is exactly one negative eigenvalue.  For n = 29 all minors are positive at this C.
  B  NUMERICAL (double precision): min over a grid of C in (0,2] of lambda_min(T(C)), n = 3..34.
  C  NUMERICAL (mpmath, 30 digits): the kernel calV(C1,C2,theta) of (eq:calV) on random points and
     on the zeros of the Fejer kernel, n = 3..31 (a plausibility test of Theorem thm:kernelneg).
  D  NUMERICAL (double precision): the infinitesimal kernel m^2 + 2 sum c_k beta_k^2 cos k theta,
     n = 3..40 (the failure of T(C) > 0 at n = 30 is a failure of the sufficient condition only).
"""
import os
import sys
import time
from fractions import Fraction as Fr
from math import factorial, lcm

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np
import mpmath as mp

OK = True
T00 = time.time()


def check(name, cond):
    global OK
    print(("  ok   " if cond else "  FAIL ") + name)
    if not cond:
        OK = False


def gam(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))


def beta_exact(m, k, C):
    """exact rational beta_k(C) for rational C > 0"""
    g = Fr(0)
    d = Fr(0)
    for l in range((m - k) // 2 + 1):
        e = m - 2 * l - k
        t = gam(m, k, l) * C ** e
        g += t
        d += e * t
    return d / g


def T_exact(n, C):
    m = n - 1
    t = [Fr(1, m)] + [beta_exact(m, k, C) / (m * m - k * k) for k in range(1, m)]
    return [[t[abs(i - j)] for j in range(m)] for i in range(m)], t


def leading_minors(M):
    """exact leading principal minors of an integer matrix by fraction-free (Bareiss) elimination;
    stops at the first zero minor"""
    n = len(M)
    A = [row[:] for row in M]
    prev = 1
    out = []
    for k in range(n):
        p = A[k][k]
        out.append(p)
        if p == 0:
            break
        Ak = A[k]
        for i in range(k + 1, n):
            Ai = A[i]
            aki = Ak[i]
            for j in range(i, n):
                qv, rem = divmod(Ai[j] * p - aki * Ak[j], prev)
                assert rem == 0
                Ai[j] = qv
        prev = p
    return out


def is_pd_bareiss(M):
    n = len(M)
    A = [row[:] for row in M]
    prev = 1
    for k in range(n):
        p = A[k][k]
        if p <= 0:
            return False
        Ak = A[k]
        for i in range(k + 1, n):
            Ai = A[i]
            aki = Ak[i]
            for j in range(i, n):
                qv, rem = divmod(Ai[j] * p - aki * Ak[j], prev)
                assert rem == 0
                Ai[j] = qv
        prev = p
    return True


# ------------------------------------------------------------------ A
print("A. EXACT: T(C) at C = 0.745 = 149/200")
C0 = Fr(149, 200)
for n in (30, 29):
    m = n - 1
    T, t = T_exact(n, C0)
    Tf = np.array([[float(x) for x in row] for row in T])
    wv, V = np.linalg.eigh(Tf)
    print("   n = %d: double-precision eigenvalues: smallest %.6e, second %.6e, largest %.6e" % (n, wv[0], wv[1], wv[-1]))
    v = [int(round(x * 10 ** 6)) for x in V[:, 0]]
    q = sum(v[i] * T[i][j] * v[j] for i in range(m) for j in range(m))          # exact rational number
    vv = sum(x * x for x in v)
    print("   n = %d: exact Rayleigh quotient v^T T v / v^T v = %.6e for v = round(10^6 * eigenvector)" % (n, float(q / vv)))
    L = 1
    for x in t:
        L = lcm(L, x.denominator)
    ti = [int(x * L) for x in t]
    mins = leading_minors([[ti[abs(i - j)] for j in range(m)] for i in range(m)])
    sg = [1 if x > 0 else (-1 if x < 0 else 0) for x in mins]
    print("   n = %d: signs of the exact leading principal minors of orders 1..%d: %d positive, %d negative, %d zero" % (
        n, m, sg.count(1), sg.count(-1), sg.count(0)))
    if n == 30:
        check("n = 30: v^T T(0.745) v < 0 exactly, hence T(0.745) is not positive semidefinite", q < 0)
        check("n = 30: minors of orders 1..28 positive, determinant negative (exactly one negative eigenvalue)",
              sg == [1] * 28 + [-1])
        print("   v =", v)
    else:
        check("n = 29: all leading principal minors of T(0.745) are positive (positive definite)", sg == [1] * 28)
T, t = T_exact(30, Fr(3, 4))
L = 1
for x in t:
    L = lcm(L, x.denominator)
ti = [int(x * L) for x in t]
mins = leading_minors([[ti[abs(i - j)] for j in range(29)] for i in range(29)])
check("n = 30: det T(3/4) < 0 as well (exact), first 28 minors positive", all(x > 0 for x in mins[:28]) and mins[28] < 0)
print("   [%.1f s]" % (time.time() - T00))

# ------------------------------------------------------------------ B
print("B. NUMERICAL (double precision): min over C in (0,2] (grid step 1/1000, and the limit C -> 0) of lambda_min(T(C))")


def t_float(m, Cs):
    """array (len(Cs), m): row = [1/m, t_1(C), ..., t_{m-1}(C)]"""
    out = np.empty((len(Cs), m))
    out[:, 0] = 1.0 / m
    for k in range(1, m):
        g = np.zeros(len(Cs))
        d = np.zeros(len(Cs))
        for l in range((m - k) // 2 + 1):
            e = m - 2 * l - k
            term = float(gam(m, k, l)) * Cs ** e
            g += term
            d += e * term
        out[:, k] = d / g / (m * m - k * k)
    return out


def lam_min_row(row):
    m = len(row)
    idx = np.abs(np.subtract.outer(np.arange(m), np.arange(m)))
    return float(np.linalg.eigvalsh(row[idx])[0])


print("    n   min lambda_min      at C     lambda_min at C->0   lambda_min(T(2))")
first_bad = None
Cs = np.arange(1, 2001) / 1000.0
for n in range(3, 35):
    m = n - 1
    rows = t_float(m, Cs)
    lams = [lam_min_row(r) for r in rows]
    j = int(np.argmin(lams))
    row0 = np.array([1.0 / m] + [((m - k) % 2) / (m * m - k * k) for k in range(1, m)])
    print("   %2d   %+.6e   %.3f   %+.6e        %+.6e" % (n, lams[j], Cs[j], lam_min_row(row0), lams[-1]))
    if min(lams[j], lam_min_row(row0)) < 0 and first_bad is None:
        first_bad = n
check("numerically the minimum is positive for n <= 29 and negative from n = 30 on (first negative: n = %s)" % first_bad, first_bad == 30)


def lam30(Cv):
    return lam_min_row(t_float(29, np.array([Cv]))[0])


def bisect(f, lo, hi):
    flo = f(lo)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if (f(mid) > 0) == (flo > 0):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


z1, z2 = bisect(lam30, 0.5, 0.7), bisect(lam30, 0.8, 1.2)
print("   n = 30: lambda_min(T(C)) < 0 for %.4f < C < %.4f (double precision)" % (z1, z2))
print("   [%.1f s]" % (time.time() - T00))

# ------------------------------------------------------------------ C
print("C. NUMERICAL (30 digits): the kernel (eq:calV) on random points")
mp.mp.dps = 30


def g_mp(m, k, C):
    return sum(gam(m, k, l) * C ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))


def calV(n, C1, C2, th):
    m = n - 1
    tau = mp.log(C1 / C2)
    s = mp.cosh(m * tau)
    for k in range(1, m + 1):
        Lk = mp.log(g_mp(m, k, C1) / g_mp(m, k, C2))
        s += 2 * (1 - mp.mpf(k) / n) * mp.cosh(Lk) * mp.cos(k * th)
    return s


import random
rnd = random.Random(2026)
worst = None
bad = 0
npts = 0
for n in range(3, 32):
    for trial in range(120):
        C2 = mp.mpf(10) ** rnd.uniform(-2.5, 0.8)
        C1 = C2 * mp.exp(mp.mpf(10) ** rnd.uniform(-3, 0.3))
        if trial % 2 == 0:
            th = 2 * mp.pi * rnd.randint(1, n - 1) / n          # zeros of the Fejer kernel
        else:
            th = mp.mpf(rnd.uniform(0, 2 * 3.141592653589793))
        val = calV(n, C1, C2, th)
        tau = mp.log(C1 / C2)
        rel = val / tau ** 2
        npts += 1
        if val <= 0:
            bad += 1
        if worst is None or rel < worst[0]:
            worst = (rel, n, C1, C2, th)
print("   smallest value of calV/tau^2 found: %s at n = %d, C1 = %s, C2 = %s, theta = %s" % (
    mp.nstr(worst[0], 6), worst[1], mp.nstr(worst[2], 8), mp.nstr(worst[3], 8), mp.nstr(worst[4], 8)))
check("calV > 0 at all %d sampled points (n = 3..31)" % npts, bad == 0)
print("   [%.1f s]" % (time.time() - T00))

# ------------------------------------------------------------------ D
print("D. NUMERICAL (double precision): the infinitesimal kernel W(C,theta) = m^2 + 2 sum_{k=1}^{m-1} c_k beta_k(C)^2 cos k theta")
print("   (calV = F_n + tau^2 W/2 + O(tau^4) as C1, C2 -> C; W >= 0 at the zeros of F_n is necessary for Theorem thm:kernelneg)")
Cg = np.exp(np.linspace(np.log(1e-3), np.log(1e3), 1500))
thg = np.linspace(0, np.pi, 1201)
wmin = None
for n in range(3, 41):
    m = n - 1
    ks = np.arange(1, m)
    B = np.empty((len(Cg) + 2, m - 1))
    for k in ks:
        g = np.zeros(len(Cg))
        d = np.zeros(len(Cg))
        for l in range((m - k) // 2 + 1):
            e = m - 2 * l - k
            term = float(gam(m, k, l)) * Cg ** e
            g += term
            d += e * term
        B[:len(Cg), k - 1] = d / g
        B[len(Cg), k - 1] = (m - k) % 2            # C -> 0
        B[len(Cg) + 1, k - 1] = m - k              # C -> infinity
    W = m * m + 2 * (B ** 2 * (1 - ks / n)) @ np.cos(np.outer(ks, thg))
    v = float(W.min()) / m ** 2
    if wmin is None or v < wmin[0]:
        wmin = (v, n)
print("   smallest value of W/m^2 over 1e-3 <= C <= 1e3 (1500 points), the limits C -> 0 and C -> infinity, and 1201 angles, n = 3..40: %.5f (n = %d)" % wmin)
check("W > 0 on the grid for n = 3..40 (no sign of a failure of the theorem beyond n = 29)", wmin[0] > 0)
print("   [%.1f s]" % (time.time() - T00))

print()
print("ALL CHECKS PASSED" if OK else "SOME CHECK FAILED")
sys.exit(0 if OK else 1)
