#!/usr/bin/env python3
"""
F5-new-claims_toeplitz.py  --  referee F5-new-claims

Independent re-implementation of the computer-assisted part of the proposition on
negative shifts (Section "Negative shifts", part (ii)): for m = n-1 and C > 0 let

    g_k(C)    = sum_l gamma_{k,l} C^(m-2l-k),   gamma_{k,l} = m!/(l! (l+k)! (m-2l-k)!),
    beta_k(C) = C g_k'(C)/g_k(C),
    T(C)      = symmetric Toeplitz matrix of order m, 1/m on the diagonal,
                beta_k(C)/(m^2-k^2) at distance k (1 <= k < m).

CLAIM CHECKED HERE (EXACT): T(C) is positive definite for all 0 < C <= 2 and 3 <= n <= 29.

Method (written from the description in the paper only, without the paper's program):
(0,2] is covered by intervals [a,b] with dyadic rational end points (a = 0 means the limits
of beta_k at 0).  On [a,b] the beta_k are nondecreasing, hence for a <= C <= b

    2^60 T(C) = M_lo + E,   M_lo = Toeplitz( floor(2^60/m), floor(2^60 beta_k(a)/(m^2-k^2)) ),

where E is symmetric with nonnegative diagonal and off-diagonal entries in
[0, w_k], w_k = ceil(2^60 beta_k(b)/(m^2-k^2)) - floor(2^60 beta_k(a)/(m^2-k^2)).
So E >= -rho I with rho = largest row sum of the Toeplitz matrix of the w_k, and T(C) is
positive definite on [a,b] as soon as the INTEGER matrix M_lo - rho I is positive definite.
This is decided by fraction-free (Bareiss) elimination: all leading principal minors > 0.
All beta_k(C) at rational C are computed exactly with Python integers.

Usage:  python3 F5-new-claims_toeplitz.py [n_first [n_last]]      (default 3 29)
The whole range 3..29 takes about 15 seconds.  For n = 30 the procedure must fail (and does: the step
length shrinks below 2^-40 near C = 0.5923, where T(C) stops being positive definite); see also
F5-new-claims_toeplitz30.py for the exact proof that T(149/200) is not positive semidefinite for n = 30.

Note: the criterion used here is the one-sided one stated in the paper (T(a) - rho I).  The paper's own
program uses a midpoint variant (Mid - rho I with Mid = lo + hi), which allows intervals about twice as
long; so the numbers of intervals differ (here 3..777, there 8..373).
"""
import os
import sys
import time
from fractions import Fraction
from math import factorial

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # shared machine: one thread only
import numpy as np

SHIFT = 60
S = 1 << SHIFT


def gamma_table(m):
    f = [factorial(i) for i in range(m + 1)]
    return [[(m - 2 * l - k, f[m] // (f[l] * f[l + k] * f[m - 2 * l - k]))
             for l in range((m - k) // 2 + 1)] for k in range(m + 1)]


def beta_exact(G, m, k, C):
    """beta_k(C) as an exact Fraction, C a Fraction >= 0 (C = 0: the limit)."""
    if C == 0:
        return Fraction((m - k) % 2)
    A, B = C.numerator, C.denominator
    D = m - k
    num = 0
    den = 0
    for e, c in G[k]:
        t = c * A ** e * B ** (D - e)
        den += t
        num += e * t
    return Fraction(num, den)


def lo_hi(G, m, C):
    """floor and ceiling of 2^60 beta_k(C)/(m^2-k^2), k = 1..m-1 (index 0 unused)."""
    lo = [0] * m
    hi = [0] * m
    for k in range(1, m):
        b = beta_exact(G, m, k, C)
        q = b.numerator * S
        d = b.denominator * (m * m - k * k)
        lo[k] = q // d
        hi[k] = -((-q) // d)
    return lo, hi


def is_pd_int(M):
    """Exact test: all leading principal minors of the integer matrix M are > 0 (Bareiss)."""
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
            aik = Ai[k]
            for j in range(i, n):          # symmetric: only the upper triangle
                v = (Ai[j] * p - aik * Ak[j]) // prev
                Ai[j] = v
                A[j][i] = v
        prev = p
    return True


def interval_matrix(m, lo_a, hi_b):
    w = [0] + [hi_b[k] - lo_a[k] for k in range(1, m)]
    assert min(w) >= 0
    rho = max(sum(w[abs(i - j)] for j in range(m) if j != i) for i in range(m))
    d = S // m - rho
    M = [[d if i == j else lo_a[abs(i - j)] for j in range(m)] for i in range(m)]
    return M, rho


def float_lmin(M):
    return float(np.linalg.eigvalsh(np.array([[float(x) / S for x in row] for row in M]))[0])


def certify(n, verbose=False):
    """Cover (0,2] by certified intervals.  Returns (number of intervals, smallest float margin)."""
    m = n - 1
    G = gamma_table(m)
    two = Fraction(2)
    a = Fraction(0)
    lo_a, _ = lo_hi(G, m, a)
    step = Fraction(1, 4)
    count = 0
    margin = 1.0
    cache = {}
    while a < two:
        step = min(step * 2, two - a)
        while True:
            b = a + step
            if b not in cache:
                cache[b] = lo_hi(G, m, b)
            _, hi_b = cache[b]
            M, rho = interval_matrix(m, lo_a, hi_b)
            lm = float_lmin(M)
            # the float eigenvalue only steers the choice of the step; the decision is exact
            if lm > 1e-7 and is_pd_int(M):
                break
            step /= 2
            if step < Fraction(1, 1 << 40):
                raise RuntimeError("n=%d: no certificate near C=%s" % (n, float(a)))
        count += 1
        margin = min(margin, lm)
        if verbose:
            print("   [%s, %s]  rho*2^-60=%.3e  float lambda_min=%.3e" % (a, b, rho / S, lm))
        a = b
        lo_a = cache[b][0]
        cache = {}
    return count, margin


def main():
    n1 = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    n2 = int(sys.argv[2]) if len(sys.argv) > 2 else 29
    print("EXACT certificate: T(C) positive definite for all 0 < C <= 2")
    print("  n   intervals   smallest float lambda_min of the certified integer matrices / 2^60   seconds")
    tot = time.time()
    failed = []
    for n in range(n1, n2 + 1):
        t0 = time.time()
        try:
            cnt, mar = certify(n)
        except RuntimeError as e:
            # expected for n >= 30, where T(C) is not positive definite for all C
            failed.append(n)
            print("%3d   NO CERTIFICATE: %s      %.1f" % (n, e, time.time() - t0), flush=True)
            continue
        print("%3d   %6d      %.3e      %.1f" % (n, cnt, mar, time.time() - t0), flush=True)
    if failed:
        print("no certificate for n in %s; total %.1f s" % (failed, time.time() - tot))
        return 1
    print("all n in [%d,%d] certified; total %.1f s" % (n1, n2, time.time() - tot))
    return 0


if __name__ == "__main__":
    sys.exit(main())
