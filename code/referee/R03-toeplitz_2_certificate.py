#!/usr/bin/env python3
"""R03-toeplitz, part 2: an independent certificate for Section 9.2 (sec:toeplitz), 3 <= n <= 29.

Written WITHOUT looking at code/check_proof.py.  No file of the repository is read.

Claim to certify (m = n-1):  T(C) is positive definite for all 0 < C <= 2, where T(C) is the
symmetric Toeplitz matrix of order m with 1/m on the diagonal and

    t_k(C) = beta_k(C)/(m^2-k^2),   beta_k(C) = C g_k'(C)/g_k(C),   g_k(C) = sum_l gamma_{k,l} C^{m-2l-k},

at the places |i-j| = k, 1 <= k < m.

Method (that of the paper).  The beta_k are nondecreasing.  For an interval [a0,b0] (a0 = 0 means
the limits beta_k(0+) = (m-k) mod 2) let rho0 = largest row sum of T(b0)-T(a0).  If T(a0)-rho0*I is
positive definite, then T(C) is positive definite for a0 <= C <= b0.

How the decision is made here (all decisions in exact integer arithmetic).
  * endpoints are dyadic rationals c/2^Q; beta_k(c/2^Q) = D_k/G_k with exact integers D_k, G_k;
  * Lo_k(C) = floor(2^K t_k(C)),  Hi_k(C) = ceil(2^K t_k(C))   (exact integer floor / ceiling);
  * R' = max_i sum_{j != i} (Hi_{|i-j|}(b0) - Lo_{|i-j|}(a0))   -> R'/2^K >= rho0;
  * the integer matrix  M = m 2^K (T_lo(a0) - (R'+m-1)/2^K I):
        M_ii = 2^K - m (R' + m - 1),      M_ij = m Lo_{|i-j|}(a0);
  * M is tested for positive definiteness by fraction-free (Bareiss) elimination: all leading
    principal minors must be > 0 (Sylvester).
  Why this is sound:  0 <= T(a0) - T_lo(a0) <= 2^-K entrywise off the diagonal (zero on it), so
  T(a0) - T_lo(a0) >= -(m-1) 2^-K I;  hence  T(a0) - rho0 I  >=  T_lo(a0) - (R'+m-1) 2^-K I = M/(m 2^K).
  So "M positive definite" PROVES "T(a0) - rho0 I positive definite" for the exact matrices.

The cover is produced greedily: from a0, the right end b0 is the largest grid point for which a
floating-point guess says the test should pass; the exact test then decides (and the step is
shortened if it fails).  Floating point only proposes; it never decides.

Each cover is verified a second time with enclosures of width 2^-(K+40), and for n <= 11 a third
time with exact rational numbers and no rounding at all (T(a0) - rho0 I by rational elimination;
--rational-upto N changes the bound, n = 14 takes about half a minute).

Usage:  python3 R03-toeplitz_2_certificate.py [nmin nmax] [--K 60] [--Q 30] [--maxstep X] [--dump] [--rational-upto N]
"""
import os
import sys
import time
from fractions import Fraction as Fr
from math import factorial

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one core only (shared machine)
import numpy as np


def gam(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))


class Entries:
    """exact data for the off-diagonal entries t_k(C), k = 1..m-1, at dyadic C = c/2^q"""

    def __init__(self, m):
        self.m = m
        self.g = [[gam(m, k, l) for l in range((m - k) // 2 + 1)] for k in range(m)]
        self.den = [m * m - k * k for k in range(m)]

    def DG(self, c, q):
        """integers D_k, G_k > 0 (k = 0..m-1) with beta_k(c/2^q) = D_k/G_k (c >= 1)"""
        m = self.m
        pw = [1] * (m + 1)
        for e in range(1, m + 1):
            pw[e] = pw[e - 1] * c
        D, G = [], []
        for k in range(m):
            gs = 0
            ds = 0
            for l, ga in enumerate(self.g[k]):
                e = m - 2 * l - k
                t = (ga * pw[e]) << (2 * q * l)       # gamma c^e 2^{2ql} = 2^{q(m-k)} gamma C^e
                gs += t
                ds += e * t
            D.append(ds)
            G.append(gs)
        return D, G

    def frac(self, c, q):
        """exact rationals t_k(C), k = 0..m-1 (index 0 is beta_0/m^2, not used in T); c = 0 -> limit"""
        m = self.m
        if c == 0:
            return [Fr((m - k) % 2, self.den[k]) for k in range(m)]
        D, G = self.DG(c, q)
        return [Fr(D[k], G[k] * self.den[k]) for k in range(m)]

    def lohi(self, c, q, K):
        """Lo_k = floor(2^K t_k), Hi_k = ceil(2^K t_k), k = 0..m-1"""
        m = self.m
        lo, hi = [], []
        if c == 0:
            for k in range(m):
                num = ((m - k) % 2) << K
                d = self.den[k]
                lo.append(num // d)
                hi.append(-((-num) // d))
            return lo, hi
        D, G = self.DG(c, q)
        for k in range(m):
            num = D[k] << K
            d = G[k] * self.den[k]
            lo.append(num // d)
            hi.append(-((-num) // d))
        return lo, hi


def max_row_sum(diff, m):
    """largest row sum of the symmetric Toeplitz matrix with zero diagonal and entries diff[k], k=1..m-1"""
    pre = [0] * m
    for k in range(1, m):
        pre[k] = pre[k - 1] + diff[k]
    return max(pre[i] + pre[m - 1 - i] for i in range(m))


def is_pd_bareiss(M):
    """exact: symmetric integer matrix positive definite?  (leading principal minors by Bareiss)"""
    n = len(M)
    A = [row[:] for row in M]
    prev = 1
    for k in range(n):
        p = A[k][k]                       # = k+1-st leading principal minor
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


def test_matrix(m, K, lo_a, Rp):
    d = (1 << K) - m * (Rp + m - 1)
    return [[d if i == j else m * lo_a[abs(i - j)] for j in range(m)] for i in range(m)]


def float_lmin(m, K, lo_a):
    T = np.empty((m, m))
    sc = float(2 ** K)
    for i in range(m):
        for j in range(m):
            T[i, j] = 1.0 / m if i == j else lo_a[abs(i - j)] / sc
    return float(np.linalg.eigvalsh(T)[0])


def cover(n, K=60, Q=30, maxstep=None, verbose=False):
    """returns (list of grid endpoints 0 = A_0 < A_1 < ... < A_N = 2*2^Q, statistics)"""
    m = n - 1
    E = Entries(m)
    TWO = 2 << Q
    A = 0
    pts = [0]
    nbareiss = 0
    min_margin = None
    min_step = None
    lam_min_seen = None
    while A < TWO:
        lo_a, _ = E.lohi(A, Q, K)
        lam = float_lmin(m, K, lo_a)
        lam_min_seen = lam if lam_min_seen is None else min(lam_min_seen, lam)
        shrink = 1.0
        while True:
            # largest admissible R' according to the floating-point guess
            Rmax = int((lam * (1.0 - 1e-9) * shrink - 1e-13) * 2 ** K) - (m - 1)
            hi_cap = TWO if maxstep is None else min(TWO, A + maxstep)

            def Rp_of(Bi):
                _, hi_b = E.lohi(Bi, Q, K)
                return max_row_sum([0] + [hi_b[k] - lo_a[k] for k in range(1, m)], m)

            if Rmax < 0 or Rp_of(A + 1) > Rmax:
                raise RuntimeError("n=%d: no admissible step at C=%r (float lambda_min=%g)" % (n, A / 2 ** Q, lam))
            loB, hiB = A + 1, hi_cap
            if Rp_of(hiB) <= Rmax:
                Bi = hiB
            else:
                while hiB - loB > 1:                 # invariant: Rp_of(loB) <= Rmax < Rp_of(hiB)
                    mid = (loB + hiB) // 2
                    if Rp_of(mid) <= Rmax:
                        loB = mid
                    else:
                        hiB = mid
                Bi = loB
            Rp = Rp_of(Bi)
            nbareiss += 1
            if is_pd_bareiss(test_matrix(m, K, lo_a, Rp)):      # THE exact decision
                break
            shrink *= 0.999
        margin = lam - (Rp + m - 1) / 2 ** K
        min_margin = margin if min_margin is None else min(min_margin, margin)
        step = (Bi - A) / 2 ** Q
        min_step = step if min_step is None else min(min_step, step)
        if verbose:
            print("    [%.10f, %.10f]  lambda_min(T(a0)) ~ %.3e  rho ~ %.3e" % (A / 2 ** Q, Bi / 2 ** Q, lam, Rp / 2 ** K))
        A = Bi
        pts.append(A)
    return pts, dict(nbareiss=nbareiss, min_margin=min_margin, min_step=min_step, lam_min=lam_min_seen)


def verify_cover(n, pts, K, Q):
    """re-verify a given cover with the exact test at precision K (independent of how it was found)"""
    m = n - 1
    E = Entries(m)
    assert pts[0] == 0 and pts[-1] == (2 << Q) and all(pts[i] < pts[i + 1] for i in range(len(pts) - 1))
    for i in range(len(pts) - 1):
        lo_a, _ = E.lohi(pts[i], Q, K)
        _, hi_b = E.lohi(pts[i + 1], Q, K)
        Rp = max_row_sum([0] + [hi_b[k] - lo_a[k] for k in range(1, m)], m)
        if not is_pd_bareiss(test_matrix(m, K, lo_a, Rp)):
            return False
    return True


def verify_cover_rational(n, pts, Q):
    """fully rational version (no rounding at all): T(a0) - rho0 I by exact LDL^T with Fractions.
    Only for small n (the numbers are huge)."""
    m = n - 1
    E = Entries(m)
    for i in range(len(pts) - 1):
        ta = E.frac(pts[i], Q)
        tb = E.frac(pts[i + 1], Q)
        rho0 = max_row_sum([Fr(0)] + [tb[k] - ta[k] for k in range(1, m)], m)
        A = [[(Fr(1, m) - rho0) if r == c else ta[abs(r - c)] for c in range(m)] for r in range(m)]
        # exact Gaussian elimination without pivoting; pivots must be > 0
        for k in range(m):
            p = A[k][k]
            if p <= 0:
                return False
            for r in range(k + 1, m):
                f = A[r][k] / p
                if f:
                    for c in range(k, m):
                        A[r][c] -= f * A[k][c]
    return True


def selftest():
    """Bareiss against sympy on random symmetric integer matrices"""
    import random
    import sympy as sp
    rnd = random.Random(12345)
    for trial in range(60):
        N = rnd.randint(1, 7)
        B = [[rnd.randint(-4, 4) for _ in range(N)] for _ in range(N)]
        S = [[sum(B[i][k] * B[j][k] for k in range(N)) + (rnd.randint(-2, 3) if i == j else 0) for j in range(N)] for i in range(N)]
        Ms = sp.Matrix(S)
        minors = [Ms[:k, :k].det() for k in range(1, N + 1)]
        want = all(x > 0 for x in minors)
        if is_pd_bareiss(S) != want:
            return False
    # the exact entries against a direct evaluation of C g_k'(C)/g_k(C) with Fractions and against sympy
    for trial in range(40):
        m = rnd.randint(2, 12)
        q = rnd.randint(0, 9)
        c = rnd.randint(1, 3 << q)
        Cv = Fr(c, 2 ** q)
        E = Entries(m)
        t = E.frac(c, q)
        lo, hi = E.lohi(c, q, 60)
        for k in range(m):
            g = sum(gam(m, k, l) * Cv ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
            dg = sum(gam(m, k, l) * (m - 2 * l - k) * Cv ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
            if t[k] != dg / g / (m * m - k * k):
                return False
            if not (Fr(lo[k], 2 ** 60) <= t[k] <= Fr(hi[k], 2 ** 60) and 0 <= hi[k] - lo[k] <= 1):
                return False
    Cs, ws = sp.symbols('C w')
    for m in (2, 5, 8):
        for k in range(m):
            gk = sp.Poly(sp.expand((Cs * ws + ws ** 2 + 1) ** m), ws).coeff_monomial(ws ** (m + k))
            bk = sp.simplify(Cs * sp.diff(gk, Cs) / gk)
            if sp.Rational(Entries(m).frac(5, 2)[k]) != bk.subs(Cs, sp.Rational(5, 4)) / (m * m - k * k):
                return False
    lo0, hi0 = Entries(7).lohi(0, 0, 60)
    if [x > 0 for x in lo0] != [(7 - k) % 2 == 1 for k in range(7)]:
        return False
    # max_row_sum against the definition
    for trial in range(30):
        N = rnd.randint(2, 9)
        d = [0] + [rnd.randint(0, 50) for _ in range(N - 1)]
        direct = max(sum(d[abs(i - j)] for j in range(N) if j != i) for i in range(N))
        if direct != max_row_sum(d, N):
            return False
    return True


def main():
    args = sys.argv[1:]
    K, Q, maxstep, dump, ratmax = 60, 30, None, False, 11
    pos = []
    i = 0
    while i < len(args):
        if args[i] == '--K':
            K = int(args[i + 1]); i += 2
        elif args[i] == '--Q':
            Q = int(args[i + 1]); i += 2
        elif args[i] == '--maxstep':
            maxstep = float(args[i + 1]); i += 2
        elif args[i] == '--dump':
            dump = True; i += 1
        elif args[i] == '--rational-upto':
            ratmax = int(args[i + 1]); i += 2
        else:
            pos.append(int(args[i])); i += 1
    nmin, nmax = (pos + [3, 29])[:2] if len(pos) >= 2 else (3, 29)
    ms = None if maxstep is None else max(1, int(maxstep * 2 ** Q))
    print("self-test of the exact routines:", "ok" if selftest() else "FAILED")
    print("K = %d (enclosures between multiples of 2^-%d), endpoints on the grid 2^-%d%s" % (K, K, Q, "" if ms is None else ", steps <= %g" % maxstep))
    print("  n  intervals  exact-tests  min lambda_min(T(a0))  min margin   shortest step   re-verified(K+40)  rational   sec")
    allok = True
    counts = []
    for n in range(nmin, nmax + 1):
        t0 = time.time()
        pts, st = cover(n, K, Q, ms)
        ok2 = verify_cover(n, pts, K + 40, Q)
        ok3 = verify_cover_rational(n, pts, Q) if n <= ratmax else None
        allok = allok and ok2 and (ok3 is not False)
        counts.append(len(pts) - 1)
        print("%3d  %9d  %11d  %21.6e  %10.3e  %14.3e   %s  %s  %6.1f" % (
            n, len(pts) - 1, st['nbareiss'], st['lam_min'], st['min_margin'], st['min_step'],
            "yes" if ok2 else "NO ", {True: "yes", False: "NO ", None: " - "}[ok3], time.time() - t0))
        if dump:
            print("     endpoints*2^%d:" % Q, pts)
        sys.stdout.flush()
    print("numbers of intervals, n = %d..%d:" % (nmin, nmax), counts)
    print("RESULT:", "certificate complete for n = %d..%d" % (nmin, nmax) if allok else "FAILURE")
    return 0 if allok else 1


if __name__ == '__main__':
    sys.exit(main())
