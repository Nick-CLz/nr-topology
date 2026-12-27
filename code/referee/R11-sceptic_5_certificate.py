"""R11-sceptic, part 5: the only computational link of the paper (Section sec:toeplitz, n <= 29).

An independent exact certificate that the Toeplitz matrix T(C) of Section sec:toeplitz is positive definite for all
0 < C <= 2.  Nothing from the repository is imported.  Written from the text only:
   T(C)_{ii} = 1/m,   T(C)_{ij} = beta_k(C)/(m^2-k^2),  k = |i-j|, 1 <= k < m,   beta_k = C g_k'/g_k.

Method.  beta_k is nondecreasing in C.  For a0 <= C <= b0 let lo_k <= T_k(a0), hi_k >= T_k(b0) be multiples of 2^-B.
Then lo_k <= T_k(C) <= hi_k, so T(C) = (lo+hi)/2 + E with |E_ij| <= (hi_k-lo_k)/2 and ||E|| <= max row sum.
Everything is multiplied by 2^B; the matrix  Lo + Hi - rho I  is an integer matrix, and its positive definiteness is decided
by Sylvester's criterion with Bareiss' fraction-free elimination (exact integers).
Floating point is used only to GUESS the interval endpoints.

Two different sets of parameters are used, so that the result does not depend on one subdivision:
   python3 R11-sceptic_5_certificate.py  n1 n2 [B] [eta]
B = 80 bits by default (the paper uses 60).
Also:  python3 R11-sceptic_5_certificate.py selftest -> building blocks against independent definitions, negative controls
       python3 R11-sceptic_5_certificate.py fail     -> n = 30: T(C) is not positive semidefinite (exact), n <= 4 by hand
"""
import os
import sys
import time
from fractions import Fraction
from math import factorial

for _v in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):   # shared machine: one thread
    os.environ.setdefault(_v, "1")

import numpy as np


def gamma(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))


class Family:
    def __init__(self, n):
        self.n = n
        self.m = n - 1
        m = self.m
        self.poly = [[(m - 2 * l - k, gamma(m, k, l)) for l in range((m - k) // 2 + 1)] for k in range(m + 1)]
        # consistency of the coefficients with the definition g_k(C) = [w^k](C+w+1/w)^m at C = 1, 3 (integers)
        for C in (1, 3):
            row = {0: 1}
            for _ in range(m):
                new = {}
                for e, c in row.items():
                    for de, f in ((0, C), (1, 1), (-1, 1)):
                        new[e + de] = new.get(e + de, 0) + f * c
                row = new
            for k in range(m + 1):
                assert row[k] == sum(c * C ** d for d, c in self.poly[k])

    def beta(self, k, num, den):
        """beta_k(num/den) as a pair of integers (numerator, denominator); num = 0 means the limit C -> 0"""
        if num == 0:
            return ((self.m - k) % 2, 1)
        val = der = 0
        top = self.m - k
        for d, c in self.poly[k]:
            term = c * num ** d * den ** (top - d)
            val += term
            der += d * term
        return der, val

    def beta_float(self, k, C):
        if C == 0:
            return float((self.m - k) % 2)
        # evaluate with scaling to avoid overflow
        logs = [(d, float(np.log(float(c))) + d * np.log(C)) for d, c in self.poly[k]]
        mx = max(v for _, v in logs)
        w = [(d, np.exp(v - mx)) for d, v in logs]
        s = sum(x for _, x in w)
        return sum(d * x for d, x in w) / s

    def entries_float(self, C):
        m = self.m
        return np.array([1.0 / m] + [self.beta_float(k, C) / (m * m - k * k) for k in range(1, m)])


def toeplitz(v):
    m = len(v)
    idx = np.abs(np.subtract.outer(np.arange(m), np.arange(m)))
    return np.asarray(v)[idx]


def float_margin(lo, hi):
    T = toeplitz(lo + hi)
    diff = toeplitz(hi - lo)
    return np.linalg.eigvalsh(T)[0] - diff.sum(axis=1).max()


def bareiss_positive_definite(M):
    """M: symmetric integer matrix (list of lists).  True iff all leading principal minors are > 0 (exact)."""
    n = len(M)
    A = [row[:] for row in M]
    prev = 1
    for k in range(n):
        p = A[k][k]
        if p <= 0:
            return False
        for i in range(k + 1, n):
            aik = A[i][k]
            rowi = A[i]
            rowk = A[k]
            for j in range(i, n):
                rowi[j] = (rowi[j] * p - aik * rowk[j]) // prev
            for j in range(k + 1, i):
                rowi[j] = A[j][i]
        prev = p
    return True


def exact_check(fam, a, b, B):
    """a, b = Fractions, 0 <= a < b.  Exact verification of the criterion on [a, b] (for a = 0: on (0, b])."""
    m = fam.m
    one = 1 << B
    lo = [one // m]                      # floor(2^B/m)
    hi = [-((-one) // m)]                # ceil(2^B/m)
    for k in range(1, m):
        num, den = fam.beta(k, a.numerator, a.denominator)
        lo.append((one * num) // (den * (m * m - k * k)))
        num, den = fam.beta(k, b.numerator, b.denominator)
        hi.append(-((-one * num) // (den * (m * m - k * k))))
    diff = [h - l for h, l in zip(hi, lo)]
    if min(diff) < 0:
        return False
    rho = max(sum(diff[abs(i - j)] for j in range(m)) for i in range(m))
    M = [[lo[abs(i - j)] + hi[abs(i - j)] - (rho if i == j else 0) for j in range(m)] for i in range(m)]
    return bareiss_positive_definite(M)


def certify(n, B=80, eta=0.5):
    """cover (0, 2]; eta in (0,1): the interval is chosen so that the floating margin is about eta * lambda_min"""
    fam = Family(n)
    a = Fraction(0)
    count = 0
    lam_min = 1e9
    while a < 2:
        lo = fam.entries_float(float(a))
        lam = np.linalg.eigvalsh(toeplitz(lo))[0]
        lam_min = min(lam_min, lam)
        # largest dyadic step (bisection on the step) with positive floating margin
        step_ok = None
        s_lo, s_hi = 0.0, 2.0 - float(a)
        if float_margin(lo, fam.entries_float(2.0)) > eta * lam:
            step_ok = 2.0 - float(a)
        else:
            for _ in range(40):
                mid = 0.5 * (s_lo + s_hi)
                if float_margin(lo, fam.entries_float(float(a) + mid)) > eta * lam:
                    s_lo = mid
                else:
                    s_hi = mid
            step_ok = s_lo
        q = 1 << 24
        b = min(Fraction(2), Fraction(int((float(a) + step_ok) * q), q))
        if b <= a:
            return False, count, float(a), lam_min
        if not exact_check(fam, a, b, B):
            return False, count, float(a), lam_min
        count += 1
        a = b
    return True, count, 2.0, lam_min


def exact_quadratic_form_n30():
    """n = 30: an integer vector v with v^T T(C) v < 0 at C = 0.745 (exact rational arithmetic)"""
    fam = Family(30)
    m = fam.m
    C = Fraction(745, 1000)
    ent = [Fraction(1, m)]
    for k in range(1, m):
        num, den = fam.beta(k, C.numerator, C.denominator)
        ent.append(Fraction(num, den * (m * m - k * k)))
    T = toeplitz(np.array([float(e) for e in ent]))
    w, V = np.linalg.eigh(T)
    v = [int(round(x * 10 ** 6)) for x in V[:, 0]]
    val = sum(v[i] * v[j] * ent[abs(i - j)] for i in range(m) for j in range(m))
    return w[0], float(val) / sum(x * x for x in v), val < 0


def selftest():
    """the building blocks of the certificate against independent definitions"""
    import random
    import sympy as sp
    rnd = random.Random(5)
    ok = True
    pos = 0
    # 1. Bareiss + Sylvester against the leading principal minors computed by sympy
    for _ in range(400):
        N = rnd.randint(1, 6)
        A = [[rnd.randint(-4, 4) for _ in range(N)] for _ in range(N)]
        S = [[sum(A[i][k] * A[j][k] for k in range(N)) + (rnd.randint(-3, 3) if i == j else 0) for j in range(N)] for i in range(N)]
        want = all(sp.Matrix(N, N, lambda i, j: S[i][j])[:r, :r].det() > 0 for r in range(1, N + 1))
        ok = ok and bareiss_positive_definite(S) == want
        pos += want
    print("self-test 1: positive definiteness of 400 random integer matrices agrees with sympy: %s (%d positive definite)" % (ok, pos))
    # 2. beta_k(C) = m C [w^k](C+w+1/w)^{m-1} / [w^k](C+w+1/w)^m at rational C
    ok2 = True
    for n in (3, 4, 7, 12, 29):
        fam = Family(n)
        m = n - 1
        for _ in range(3):
            C = Fraction(rnd.randint(1, 400), rnd.randint(200, 300))
            rows = [{0: Fraction(1)}]
            for _i in range(m):
                new = {}
                for e, c in rows[-1].items():
                    for de, g in ((0, C), (1, 1), (-1, 1)):
                        new[e + de] = new.get(e + de, 0) + g * c
                rows.append(new)
            for k in range(m):
                num, den = fam.beta(k, C.numerator, C.denominator)
                ok2 = ok2 and Fraction(num, den) == m * C * rows[m - 1].get(k, 0) / rows[m][k]
    print("self-test 2: beta_k(C) from the definition, n in {3,4,7,12,29}: %s" % ok2)
    # 3. T(C) at three rational points for n = 29 by an exact LDL^T with Fractions (another algorithm, no interval, no rounding)
    fam = Family(29)
    m = 28
    ok3 = True
    for C in (Fraction(1, 2), Fraction(3, 4), Fraction(3, 2)):
        ent = [Fraction(1, m)] + [Fraction(*fam.beta(k, C.numerator, C.denominator)) / (m * m - k * k) for k in range(1, m)]
        A = [[ent[abs(i_ - j_)] for j_ in range(m)] for i_ in range(m)]
        for k in range(m):
            if A[k][k] <= 0:
                ok3 = False
                break
            for r in range(k + 1, m):
                q = A[r][k] / A[k][k]
                A[r] = [x - q * y for x, y in zip(A[r], A[k])]
    print("self-test 3: T(C) positive definite at C = 1/2, 3/4, 3/2, n = 29, exact LDL^T: %s" % ok3)
    # 4. negative controls: the criterion must refuse n = 30 near C = 0.745 and a too long interval for n = 29
    r1 = exact_check(Family(30), Fraction(745, 1000), Fraction(745, 1000) + Fraction(1, 10 ** 9), 80)
    r2 = exact_check(Family(29), Fraction(7, 10), Fraction(8, 10), 80)
    print("self-test 4: refused for n = 30 at C = 0.745: %s; refused for n = 29 on [0.7, 0.8]: %s" % (not r1, not r2))
    return ok and ok2 and ok3 and (not r1) and (not r2)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "selftest":
        sys.exit(0 if selftest() else 1)
    if len(sys.argv) > 1 and sys.argv[1] == "fail":
        lam, q, neg = exact_quadratic_form_n30()
        print("n=30, C=0.745: smallest eigenvalue (float) %.6e; exact Rayleigh quotient of a rational vector %.6e; negative: %s"
              % (lam, q, neg))
        # smallest eigenvalue over a grid, floating point, n = 28..31
        for n in (28, 29, 30, 31):
            fam = Family(n)
            best = min((np.linalg.eigvalsh(toeplitz(fam.entries_float(c)))[0], c) for c in np.linspace(0.002, 2, 1000))
            print("n=%d: grid minimum of lambda_min(T(C)) on (0,2]: %.6e at C=%.3f" % (n, best[0], best[1]))
        for n in (3, 4):
            m = n - 1
            s = 1 - 2 * sum((1 - Fraction(k, n)) * Fraction((m - k) ** 2, m * m) for k in range(1, m))
            print("n=%d: bracket in the case n<=4 of Section sec:toeplitz = %s" % (n, s))
        sys.exit(0 if neg else 1)
    n1, n2 = int(sys.argv[1]), int(sys.argv[2])
    B = int(sys.argv[3]) if len(sys.argv) > 3 else 80
    eta = float(sys.argv[4]) if len(sys.argv) > 4 else 0.02
    allok = True
    for n in range(n1, n2 + 1):
        t0 = time.time()
        ok, cnt, upto, lam = certify(n, B, eta)
        allok = allok and ok
        print("n=%2d  T(C) > 0 on (0,2] verified exactly: %s   intervals %4d   min lambda_min(T(a0)) ~ %.3e   %.1f s"
              % (n, ok if ok else "FAILED at C=%.5f" % upto, cnt, lam, time.time() - t0), flush=True)
    print("ALL VERIFIED" if allok else "NOT VERIFIED")
    sys.exit(0 if allok else 1)
