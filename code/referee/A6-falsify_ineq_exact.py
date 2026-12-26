#!/usr/bin/env python3
"""A6-falsify, statement (1), rigorous point tests in exact arithmetic (n = 2..40).

Claim tested:  V_0 - F_n(theta) - cosh(mD) + cosh(L_0) >= 0  and  L_0 < mD   for y_1 > y_2 >= 0.
The left side equals  G = sum_{|k|<=m} c_|k| (cosh L_|k| - 1) e^{ik theta},  and
cosh L_k - 1 = (h_k(y_1) - h_k(y_2))^2 / (2 h_k(y_1) h_k(y_2)),  so no logarithm is needed.

Method.  y_i = log t_i with t_i RATIONAL, hence X_i = 2 cosh y_i = t_i + 1/t_i is rational and every h_k(y_i) is an exact
rational number.  h_k is computed as an integer (after scaling) by the downward recurrence
      (m-k+1) h_{k-1} = (m+k+1) h_{k+1} + k X h_k,   h_m = 1,
which I derived from  P d/dphi(P^m) = m P' P^m, P = X + 2 cos phi; it is compared with the binomial formula below.
cos(theta) is a rational number c, so cos(k theta) = T_k(c) is exact too.
Only the last step (a sum of n products) is rounded, with floor divisions and an explicit error bound, so a printed
"certified > 0" is a rigorous statement about that sample (theta = arccos c, y_i = log t_i).
R = G / (cosh L_0 - 1) is what is printed (same sign as G).

usage:  python3 A6-falsify_ineq_exact.py [n_lo n_hi [seed [n_random]]]
"""
import sys, math, random, time
from fractions import Fraction as Fr
import numpy as np

K = 220                      # fractional bits of the final rounding
ONE = 1 << K


def H_int(m, P, Q):
    """integers Q^(m-k) h_k(X), X = P/Q, k = 0..m, by the positive downward recurrence (all divisions exact)"""
    H = [0] * (m + 2)
    H[m] = 1
    for k in range(m, 0, -1):
        num = (m + k + 1) * Q * Q * H[k + 1] + k * P * H[k]
        q, r = divmod(num, m - k + 1)
        assert r == 0
        H[k - 1] = q
    return H[:m + 1]


def selftest():
    for m in (1, 2, 3, 6, 11):
        for t in (Fr(1), Fr(7, 5), Fr(13, 2)):
            X = t + 1 / t
            H = H_int(m, X.numerator, X.denominator)
            c = [Fr(1)]                                  # definition: multiply out (X + w + 1/w)^m, exactly
            for _ in range(m):
                c = [(X * c[i - 1] if 1 <= i <= len(c) else 0) + (c[i] if i < len(c) else 0) + (c[i - 2] if i >= 2 else 0)
                     for i in range(len(c) + 2)]
            for k in range(m + 1):
                assert Fr(H[k], X.denominator ** (m - k)) == c[m + k] == c[m - k]
                b = sum(math.comb(m, b) * math.comb(m, b + k) * t ** (2 * b + k - m) for b in range(m - k + 1))
                assert Fr(H[k], X.denominator ** (m - k)) == b
    return True


def cos_table(n):
    """rows: rational c = cos(theta); columns: floor(2^K T_k(c)), k = 0..m; error in [0,1) units"""
    m = n - 1
    den = 10 ** 12
    cs, tag = [], []
    for l in range(1, n // 2 + 1):                      # Fejer zeros and neighbours
        th = 2 * math.pi * l / n
        for off in (0.0, 1e-7, -1e-7, 1e-3 / n, -1e-3 / n, 0.1 / n, -0.1 / n):
            cs.append(math.cos(th + off)); tag.append('fejer')
    for off in (0.0, 1e-6, 1e-3, 0.01, 0.1 / n, 0.5 / n, 1.0 / n, 2.0 / n, 3.0 / n):   # near pi
        cs.append(math.cos(math.pi - off)); tag.append('pi')
    for g in range(0, 4 * n + 1):                       # uniform grid, step pi/(4n)
        cs.append(math.cos(math.pi * g / (4 * n))); tag.append('grid')
    rows = []
    csr = []
    for c in cs:
        cn = max(-den, min(den, int(round(c * den))))
        g = math.gcd(cn, den); a, d = cn // g, den // g
        csr.append(a / d)
        row = [ONE]
        T0, T1, dk = 1, a, d                             # d^k T_k(c)
        for k in range(1, m + 1):
            row.append((T1 << K) // dk)
            T0, T1 = T1, 2 * a * T1 - d * d * T0
            dk *= d
        rows.append(row)
    return np.array(rows, dtype=object), csr, tag


def one_pair(n, t1, t2, C):
    """rigorous lower bounds of R(theta) at all tabulated theta; returns (min lower bound, index, L_0 < mD exactly?)"""
    m = n - 1
    X1 = t1 + 1 / t1; X2 = t2 + 1 / t2
    Q1, Q2 = X1.denominator, X2.denominator
    H1 = H_int(m, X1.numerator, Q1); H2 = H_int(m, X2.numerator, Q2)
    A = [H1[k] * Q2 ** (m - k) for k in range(m + 1)]
    B = [H2[k] * Q1 ** (m - k) for k in range(m + 1)]
    d0 = A[0] - B[0]
    assert d0 > 0
    n0 = A[0] * B[0]; e0 = d0 * d0
    # coefficient of cos(k theta): (2 if k else 1) (n-k)/n * w_k/w_0
    coef = []
    for k in range(m + 1):
        num = (A[k] - B[k]) ** 2 * n0 * (n - k) * (2 if k else 1)
        coef.append((num << K) // (A[k] * B[k] * e0 * n))
    v = C.dot(np.array(coef, dtype=object))              # scaled by 2^(2K)
    # stored values are floors: true cos = (C+a)/2^K, true coefficient = (co+b)/2^K with 0 <= a,b < 1 and |C| <= 2^K + 1, so
    # |true product - C*co| = |C b + a co + a b| <= 2^K + 2 + co   in units 2^(-2K)
    err = sum(coef) + (m + 1) * (ONE + 2)
    i = min(range(len(v)), key=lambda j: v[j])
    low = v[i] - err
    # L_0 < m D  <=>  h_0(y1)/h_0(y2) < (t1/t2)^m
    lhs = Fr(A[0], B[0]); rhs = (t1 / t2) ** m
    return low / float(1 << K) / float(1 << K), i, lhs < rhs


def structured(n):
    """(t_1, t_2): y_2 = 0, tiny, moderate, near log n, large; D tiny ... large"""
    e = Fr(1)
    t2s = [Fr(1), 1 + Fr(1, 10 ** 9), 1 + Fr(1, 10 ** 4), 1 + Fr(1, 50), Fr(11, 10), Fr(3, 2), Fr(3),
           Fr(max(2, round(n ** 0.5 * 10)), 10) if n > 1 else Fr(2), Fr(n), Fr(3 * n, 2), Fr(n * n)]
    ds = [1 + Fr(1, 10 ** 10), 1 + Fr(1, 10 ** 5), 1 + Fr(1, 1000), 1 + Fr(1, 50), Fr(11, 10), Fr(13, 10), Fr(2), Fr(5), Fr(50)]
    return [(t2 * d, t2) for t2 in t2s for d in ds]


def main():
    lo = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    hi = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    nr = int(sys.argv[4]) if len(sys.argv) > 4 else 60
    rng = random.Random(1000 * seed + lo)
    print('selftest recurrence = definition (expanded power) = binomial formula (exact):', selftest())
    t0 = time.time(); total = 0; pairs = 0; worst_all = None; fails = 0; bad0 = 0
    for n in range(lo, hi + 1):
        C, cs, tag = cos_table(n)
        P = structured(n)
        for _ in range(nr):
            y2 = rng.choice([0, rng.uniform(0, 0.3), rng.uniform(0, 2), rng.uniform(0, 2 * math.log(n + 1))])
            D = math.exp(rng.uniform(math.log(1e-4), math.log(4)))
            t2 = Fr(math.exp(y2)).limit_denominator(1000); t2 = max(t2, Fr(1))
            t1 = t2 * (1 + Fr(max(1, int(round((math.exp(D) - 1) * 10 ** 5))), 10 ** 5))
            P.append((t1, t2))
        best = None
        for t1, t2 in P:
            low, i, ok0 = one_pair(n, t1, t2, C)
            total += len(cs); pairs += 1
            if low <= 0:
                fails += 1
                print('  NOT CERTIFIED POSITIVE: n', n, 't1', t1, 't2', t2, 'cos', cs[i], 'lower bound R', low)
            if not ok0:
                bad0 += 1; print('  L_0 < mD FAILS: n', n, t1, t2)
            if best is None or low < best[0]:
                best = (low, math.log(t2), math.log(t1 / t2), math.acos(max(-1, min(1, cs[i]))) / math.pi, tag[i])
        print('n=%2d  pairs %4d  thetas/pair %4d  min certified R = %.10f  2n*R = %.6f  at y2=%.3e D=%.3e theta/pi=%.5f (%s)' %
              (n, len(P), len(cs), best[0], 2 * n * best[0], best[1], best[2], best[3], best[4]))
        if worst_all is None or 2 * n * best[0] < worst_all[0]:
            worst_all = (2 * n * best[0], n)
    print('TOTAL: %d samples (%d pairs), not certified positive: %d, L_0<mD violated: %d, smallest 2n*R: %.6f (n=%d), %.1fs' %
          (total, pairs, fails, bad0, worst_all[0], worst_all[1], time.time() - t0))


if __name__ == '__main__':
    main()
