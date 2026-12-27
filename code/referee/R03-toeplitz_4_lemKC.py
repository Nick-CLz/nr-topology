#!/usr/bin/env python3
"""R03-toeplitz, part 4.  No file of the repository is read.

EXACT test of the consequence of Lemma lem:KC that is used in Section 9.2 (sec:toeplitz):
for C > 2 the Toeplitz matrix of order m with the entries beta_{|i-j|}(C)/(m^2-(i-j)^2)
(diagonal beta_0(C)/m^2) is positive definite.

Tested at dyadic points C > 2: the entries are rounded DOWN to multiples of 2^-K, the diagonal is
lowered by m 2^-K (which compensates the rounding in the Loewner order), and the resulting integer
matrix is tested by fraction-free (Bareiss) elimination.  A positive answer is a proof for the exact
matrix.  Near C = 2 the matrix is close to the rank-one matrix J/(2m-1); its smallest eigenvalue is
of the order (C-2)^(m-1), so K is chosen accordingly.

Also: T(2) = J/(2m-1) + (m-1)/(m(2m-1)) I is positive definite, n = 3..60.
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


# ------------------------------------------------------------------ C
print("EXACT: consequence of Lemma lem:KC for C > 2, and T(2)")


def certify_beta_toeplitz(n, Cv, K):
    m = n - 1
    lo = []
    for k in range(0, m):
        b = beta_exact(m, k, Cv) / (m * m - k * k)
        lo.append((b.numerator << K) // b.denominator)              # floor(2^K t_k), k = 0 included
    # true matrix - lower matrix has entries in [0, 2^-K): it is >= -m 2^-K I.  Hence it suffices that
    # T_lo - m 2^-K I is positive definite.
    M = [[lo[abs(i - j)] - (m if i == j else 0) for j in range(m)] for i in range(m)]
    return is_pd_bareiss(M)


good = True
count = 0
for n in range(3, 41):
    for Cv in (Fr(5, 2), Fr(17, 8), Fr(129, 64), Fr(3), Fr(4), Fr(7), Fr(32), Fr(1000)):
        count += 1
        if not certify_beta_toeplitz(n, Cv, 400):
            good = False
            print("   NOT certified: n=%d C=%s" % (n, Cv))
check("positive definite at C = 5/2, 2+1/8, 2+1/64, 3, 4, 7, 32, 1000 for n = 3..40 (K = 400)", good)
good = True
for (q, nmax) in ((10, 30), (20, 22), (40, 16)):
    for n in range(3, nmax + 1):
        m = n - 1
        Kq = q * m + 20 * m + 200
        if not certify_beta_toeplitz(n, 2 + Fr(1, 2 ** q), Kq):
            good = False
            print("   NOT certified: n=%d C=2+2^-%d K=%d" % (n, q, Kq))
check("positive definite at C = 2+2^-10 (n <= 30), 2+2^-20 (n <= 22), 2+2^-40 (n <= 16), K = (q+20)m+200", good)
good = True
for n in range(3, 61):
    m = n - 1
    # T(2) = J/(2m-1) + (1/m - 1/(2m-1)) I ; times m(2m-1): m off the diagonal, 2m-1 on it
    M = [[(2 * m - 1) if i == j else m for j in range(m)] for i in range(m)]
    for k in range(1, m):
        if beta_exact(m, k, Fr(2)) / (m * m - k * k) != Fr(1, 2 * m - 1):
            good = False
    if not is_pd_bareiss(M):
        good = False
check("T(2) = J/(2m-1) + (m-1)/(m(2m-1)) I is positive definite (Bareiss), n = 3..60", good)
print("   [%.1f s]" % (time.time() - T00))

print()
print("ALL CHECKS PASSED" if OK else "SOME CHECK FAILED")
sys.exit(0 if OK else 1)
