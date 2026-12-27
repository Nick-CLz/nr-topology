#!/usr/bin/env python3
"""R03-toeplitz, part 5 (written AFTER reading the function shifts() of code/check_proof.py).

The program of the paper does not test the criterion that is displayed in Section 9.2,
        T(a0) - rho0 I  positive definite,     rho0 = largest row sum of T(b0)-T(a0),         (L)
but the centred variant
        T(a0) + T(b0) - rho0 I  positive definite                                            (M)
(in rounded form: Mid = lo(a0)+hi(b0), rad = hi(b0)-lo(a0), diagonal 2 floor(2^60/m) with radius 2,
rho = largest row sum of rad, test: Mid - rho I positive definite).  (M) is sound as well: for
a0 <= C <= b0 the entries of 2T(C) - (T(a0)+T(b0)) are bounded by those of T(b0)-T(a0) in absolute
value.  (L) implies (M), so (M) needs fewer intervals.

This script is an independent implementation of (M) (own formulas for beta_k: C g_k'/g_k from the
coefficients gamma_{k,l}; own elimination routine with a check that every division is exact).
  1. With the stepping rule of the program (grid 2^-24, first step 1/8, step*5/4 after a success,
     step/2 after a failure) it must reproduce the numbers of intervals printed by
     `python3 code/check_proof.py shifts`, because floor and ceiling of the same rational numbers
     are taken.
  2. With greedy steps (largest b0 proposed by floating point, decided exactly) it gives the
     number of intervals that (M) really needs.
  3. For n = 29 it exhibits, in exact rational arithmetic, an interval of the program's cover on
     which the matrix T(a0) - rho0 I of the displayed criterion (L) is not positive definite: the
     cover of the program certifies (M), not (L).

No file of the repository is read; the numbers printed by check_proof.py on 2026-12-27 are quoted
below for comparison only.
Usage:  python3 R03-toeplitz_5_centered.py [nmin nmax]
"""
import os
import sys
import time
from math import factorial

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np

PRINTED_BY_CHECK_PROOF = [8, 8, 8, 8, 8, 8, 8, 8, 8, 10, 10, 12, 13, 15, 15, 18, 20, 21, 26, 29, 32, 38, 45, 54, 69, 103, 373]   # n = 3..29
K = 60


def gam(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))


class Entries:
    def __init__(self, m):
        self.m = m
        self.g = [[gam(m, k, l) for l in range((m - k) // 2 + 1)] for k in range(m)]
        self.den = [m * m - k * k for k in range(m)]

    def lohi(self, c, q):
        """floor and ceiling of 2^K beta_k(c/2^q)/(m^2-k^2), k = 0..m-1; c = 0: limits at C -> 0"""
        m = self.m
        lo, hi = [], []
        if c == 0:
            for k in range(m):
                num = ((m - k) % 2) << K
                lo.append(num // self.den[k])
                hi.append(-((-num) // self.den[k]))
            return lo, hi
        pw = [1] * (m + 1)
        for e in range(1, m + 1):
            pw[e] = pw[e - 1] * c
        for k in range(m):
            gs = ds = 0
            for l, ga in enumerate(self.g[k]):
                e = m - 2 * l - k
                t = (ga * pw[e]) << (2 * q * l)
                gs += t
                ds += e * t
            num = ds << K
            d = gs * self.den[k]
            lo.append(num // d)
            hi.append(-((-num) // d))
        return lo, hi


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
                if rem:
                    raise ArithmeticError("Bareiss division not exact")
                Ai[j] = qv
        prev = p
    return True


def centred_test(m, lo_a, hi_b):
    """exact decision of the rounded criterion (M) on [a0,b0]"""
    mid = [2 * ((1 << K) // m)] + [lo_a[k] + hi_b[k] for k in range(1, m)]
    rad = [2] + [hi_b[k] - lo_a[k] for k in range(1, m)]
    assert min(rad) >= 0
    rho = max(sum(rad[abs(i - j)] for j in range(m)) for i in range(m))
    return is_pd_bareiss([[mid[abs(i - j)] - (rho if i == j else 0) for j in range(m)] for i in range(m)])


def centred_float(m, lo_a, hi_b):
    """floating-point guess of lambda_min(Mid - rho I)/2^(K+1)  (only used to propose steps)"""
    sc = float(2 ** (K + 1))
    mid = [2.0 / m * 2 ** K / sc] + [(lo_a[k] + hi_b[k]) / sc for k in range(1, m)]
    rad = [0.0] + [(hi_b[k] - lo_a[k]) / sc for k in range(1, m)]
    idx = np.abs(np.subtract.outer(np.arange(m), np.arange(m)))
    rho = max(sum(rad[abs(i - j)] for j in range(m)) for i in range(m))
    return float(np.linalg.eigvalsh(np.array(mid)[idx])[0]) - rho


def cover_program_rule(n, keep_ends=None):
    m = n - 1
    E = Entries(m)
    Q = 24
    D = 1 << Q
    a = 0
    h = D // 8
    lo_a, _ = E.lohi(0, Q)
    steps = 0
    tests = 0
    ends = [0]
    while a < 2 * D:
        b = min(2 * D, a + h)
        lo_b, hi_b = E.lohi(b, Q)
        tests += 1
        if centred_test(m, lo_a, hi_b):
            steps += 1
            a, lo_a = b, lo_b
            ends.append(b)
            h = max(1, 5 * h // 4)
        else:
            h //= 2
            if h == 0:
                raise RuntimeError("n = %d: no certificate near C = %g" % (n, a / D))
    if keep_ends is not None:
        keep_ends.extend(ends)
    return steps, tests


def exact_t(m, c, q):
    """exact rationals t_k(c/2^q), k = 0..m-1 (index 0 unused); c = 0: limits"""
    from fractions import Fraction as Fr
    if c == 0:
        return [Fr((m - k) % 2, m * m - k * k) for k in range(m)]
    Cv = Fr(c, 2 ** q)
    out = []
    for k in range(m):
        g = d = Fr(0)
        for l in range((m - k) // 2 + 1):
            e = m - 2 * l - k
            t = gam(m, k, l) * Cv ** e
            g += t
            d += e * t
        out.append(d / g / (m * m - k * k))
    return out


def displayed_criterion_fails(n, ends, q=24):
    """EXACT: look for an interval [a0,b0] of the given cover on which the matrix T(a0) - rho0 I of the
    displayed criterion (L) is NOT positive definite: an integer vector v with v^T (T(a0) - rho0 I) v < 0
    (rational arithmetic).  Returns (a0, b0, exact value of the Rayleigh quotient as float, number of failing intervals in floating point)."""
    from fractions import Fraction as Fr
    m = n - 1
    idx = np.abs(np.subtract.outer(np.arange(m), np.arange(m)))
    worst = None
    nfail = 0
    for i in range(len(ends) - 1):
        ta = exact_t(m, ends[i], q)
        tb = exact_t(m, ends[i + 1], q)
        diff = [Fr(0)] + [tb[k] - ta[k] for k in range(1, m)]
        pre = [Fr(0)] * m
        for k in range(1, m):
            pre[k] = pre[k - 1] + diff[k]
        rho0 = max(pre[r] + pre[m - 1 - r] for r in range(m))
        row = np.array([1.0 / m - float(rho0)] + [float(x) for x in ta[1:]])
        wv, V = np.linalg.eigh(row[idx])
        if wv[0] < 0:
            nfail += 1
        if worst is None or wv[0] < worst[0]:
            worst = (wv[0], i, ta, rho0, V[:, 0])
    lam, i, ta, rho0, vec = worst
    v = [int(round(x * 10 ** 6)) for x in vec]
    quad = sum(v[r] * v[c] * ((Fr(1, m) - rho0) if r == c else ta[abs(r - c)]) for r in range(m) for c in range(m))
    vv = sum(x * x for x in v)
    return ends[i] / 2 ** q, ends[i + 1] / 2 ** q, quad < 0, float(quad / vv), nfail


def cover_greedy(n, Q=30):
    m = n - 1
    E = Entries(m)
    TWO = 2 << Q
    A = 0
    steps = 0
    tests = 0
    while A < TWO:
        lo_a, _ = E.lohi(A, Q)
        shrink = 0.0
        while True:
            def good(Bi):
                _, hi_b = E.lohi(Bi, Q)
                return centred_float(m, lo_a, hi_b) > 1e-12 + shrink
            if not good(A + 1):
                raise RuntimeError("n = %d: no admissible step at C = %g" % (n, A / 2 ** Q))
            loB, hiB = A + 1, TWO
            if good(hiB):
                Bi = hiB
            else:
                while hiB - loB > 1:
                    mid = (loB + hiB) // 2
                    if good(mid):
                        loB = mid
                    else:
                        hiB = mid
                Bi = loB
            _, hi_b = E.lohi(Bi, Q)
            tests += 1
            if centred_test(m, lo_a, hi_b):          # the exact decision
                break
            shrink = 2 * shrink + 1e-9
        steps += 1
        A = Bi
    return steps, tests


def main():
    pos = [int(x) for x in sys.argv[1:]]
    nmin, nmax = (pos[0], pos[1]) if len(pos) >= 2 else (3, 29)
    print("criterion (M): T(a0)+T(b0)-rho0 I > 0, rounded to multiples of 2^-60 as in the program of the paper")
    print("  n   program rule: intervals (exact tests)   printed by check_proof.py   greedy: intervals     sec")
    ok = True
    all_ends = {}
    for n in range(nmin, nmax + 1):
        t0 = time.time()
        ends = []
        s1, t1 = cover_program_rule(n, ends)
        all_ends[n] = ends
        s2, t2 = cover_greedy(n)
        ref = PRINTED_BY_CHECK_PROOF[n - 3] if 3 <= n <= 29 else None
        agree = (ref is None) or (ref == s1)
        ok = ok and agree
        print("%3d   %10d (%5d)                      %10s %s         %8d        %6.1f" % (
            n, s1, t1, ref, "" if agree else "  DIFFERENT", s2, time.time() - t0))
        sys.stdout.flush()
    print("RESULT:", "the numbers of intervals of the program are reproduced" if ok else "MISMATCH")
    if 29 in all_ends:
        a0, b0, neg, rq, nfail = displayed_criterion_fails(29, all_ends[29])
        print("n = 29: on %d of the %d intervals of the program's cover the matrix T(a0) - rho0 I of the displayed" % (nfail, len(all_ends[29]) - 1))
        print("        criterion has a negative eigenvalue (floating point).  EXACT witness on [%.10f, %.10f]:" % (a0, b0))
        print("        v^T (T(a0) - rho0 I) v / v^T v = %.4e for an integer vector v  ->  %s" % (
            rq, "T(a0) - rho0 I is NOT positive definite there" if neg else "no witness"))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
