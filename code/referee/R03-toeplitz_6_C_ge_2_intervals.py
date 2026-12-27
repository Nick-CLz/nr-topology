#!/usr/bin/env python3
"""R03-toeplitz, part 6: T(C) is positive definite for ALL C >= 2, 3 <= n <= 29, by exact
interval certificates -- independently of Lemma lem:KC (and hence of Lemma lem:stieltjes).

In the paper the range C >= 2 is settled by Lemma lem:KC.  Here the same conclusion is obtained by
the interval method of Section 9.2 itself, extended to [2, infinity]:
  * beta_k is nondecreasing on (0, infinity) and tends to m-k = deg g_k as C -> infinity, so
    t_k(C) = beta_k(C)/(m^2-k^2) lies between t_k(a0) and t_k(b0) for a0 <= C <= b0, where
    t_k(infinity) = 1/(m+k);
  * centred criterion: if T(a0)+T(b0)-rho0 I is positive definite (rho0 = largest row sum of
    T(b0)-T(a0)), then T(C) is positive definite on [a0,b0], because the entries of
    2T(C)-T(a0)-T(b0) are bounded in absolute value by those of T(b0)-T(a0);
  * rounding: Lo = floor(2^60 t_k(a0)), Hi = ceil(2^60 t_k(b0)), Mid = Lo+Hi, rad = Hi-Lo,
    diagonal 2 floor(2^60/m) with radius 2, rho = largest row sum of rad;  2^61 T(C) = Mid + E with
    |E_ij| <= rad_|i-j|, so "Mid - rho I positive definite" (decided by Bareiss elimination on
    integers) proves that T(C) is positive definite for every C in [a0,b0].
The last interval is [a0, infinity].  Floating point only proposes the end points.

Together with part 2 (0 < C <= 2) this gives: T(C) > 0 for all C > 0 and 3 <= n <= 29, with all
decisions in integer arithmetic and no use of Section 7.

No file of the repository is read.     Usage: python3 R03-toeplitz_6_C_ge_2_intervals.py [nmin nmax]
"""
import os
import sys
import time
from math import factorial

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np

K = 60
Q = 8                       # end points on the grid 2^-8
CAP = 1 << (Q + 60)         # finite end points are searched below 2^60
INF = None


def gam(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))


class Entries:
    def __init__(self, m):
        self.m = m
        self.g = [[gam(m, k, l) for l in range((m - k) // 2 + 1)] for k in range(m)]
        self.den = [m * m - k * k for k in range(m)]

    def lohi(self, c):
        """floor and ceiling of 2^K t_k(c/2^Q), k = 0..m-1; c = INF: the limits 1/(m+k)"""
        m = self.m
        lo, hi = [], []
        if c is INF:
            for k in range(m):
                num = 1 << K
                lo.append(num // (m + k))
                hi.append(-((-num) // (m + k)))
            return lo, hi
        pw = [1] * (m + 1)
        for e in range(1, m + 1):
            pw[e] = pw[e - 1] * c
        for k in range(m):
            gs = ds = 0
            for l, ga in enumerate(self.g[k]):
                e = m - 2 * l - k
                t = (ga * pw[e]) << (2 * Q * l)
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
    mid = [2 * ((1 << K) // m)] + [lo_a[k] + hi_b[k] for k in range(1, m)]
    rad = [2] + [hi_b[k] - lo_a[k] for k in range(1, m)]
    assert min(rad) >= 0
    rho = max(sum(rad[abs(i - j)] for j in range(m)) for i in range(m))
    return is_pd_bareiss([[mid[abs(i - j)] - (rho if i == j else 0) for j in range(m)] for i in range(m)])


def centred_float(m, lo_a, hi_b):
    sc = float(2 ** (K + 1))
    mid = [1.0 / m] + [(lo_a[k] + hi_b[k]) / sc for k in range(1, m)]
    rad = [0.0] + [(hi_b[k] - lo_a[k]) / sc for k in range(1, m)]
    idx = np.abs(np.subtract.outer(np.arange(m), np.arange(m)))
    rho = max(sum(rad[abs(i - j)] for j in range(m)) for i in range(m))
    return float(np.linalg.eigvalsh(np.array(mid)[idx])[0]) - rho


def cover(n):
    m = n - 1
    E = Entries(m)
    A = 2 << Q
    ends = [A]
    tests = 0
    while A is not INF:
        lo_a, _ = E.lohi(A)
        shrink = 0.0

        def good(Bi):
            _, hi_b = E.lohi(Bi)
            return centred_float(m, lo_a, hi_b) > 1e-12 + shrink

        while True:
            if good(INF):
                Bi = INF
            else:
                if not good(A + 1):
                    raise RuntimeError("n = %d: no admissible step at C = %g" % (n, A / 2 ** Q))
                loB, hiB = A + 1, max(CAP, 4 * A)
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
            _, hi_b = E.lohi(Bi)
            tests += 1
            if centred_test(m, lo_a, hi_b):              # the exact decision
                break
            shrink = 2 * shrink + 1e-9
        A = Bi
        ends.append(A)
    return ends, tests


def main():
    pos = [int(x) for x in sys.argv[1:]]
    nmin, nmax = (pos[0], pos[1]) if len(pos) >= 2 else (3, 29)
    print("T(C) > 0 on [2, infinity]: centred interval criterion, enclosures between multiples of 2^-%d, Bareiss" % K)
    print("  n  intervals  exact tests   finite end points (rounded)")
    for n in range(nmin, nmax + 1):
        t0 = time.time()
        ends, tests = cover(n)
        fin = [e / 2 ** Q for e in ends if e is not INF]
        shown = ", ".join("%.4g" % x for x in fin[:8]) + (", ..." if len(fin) > 8 else "")
        print("%3d  %9d  %11d   %s, inf   [%.1f s]" % (n, len(ends) - 1, tests, shown, time.time() - t0))
        sys.stdout.flush()
    print("RESULT: certificate complete for n = %d..%d on [2, infinity]" % (nmin, nmax))
    return 0


if __name__ == '__main__':
    sys.exit(main())
