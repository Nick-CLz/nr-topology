#!/usr/bin/env python3
"""S2-small-n_sharpconvex.py -- referee S2-small-n: Remark rem:sharpconvex of paper/main.tex, term by term.

With b_k = h_k'/h_k at y = y_2, X = e^{2 y_2} = C n^3, c_k = 1 - k/n, s_1(k) = m(m-k)/(k+1):
   I_2 = c_1 b_1^2 - 2 c_2 b_2^2 + c_3 b_3^2 .
(A) I_2 for n in {50, 100, 300, 1000} and C in {0.03, 0.05, 1/18, 0.06, 0.1}:
      - mpmath (mp.dps = 60) from the exponential sums h_k(y) = sum_b C(m,b)C(m,b+k) e^{(2b+k-m)y} and their
        y-derivatives at y = log(C n^3)/2;
      - EXACT rational value (X rational, integer Horner), which must agree with mpmath to ~55 digits;
      - the limit 6 - 1/(3C), and the paper's two-term approximation (6n-16)/n - SD2[4 c_k (m-k) s_1(k)/X].
(B) the single steps of the remark, with explicit constants:
      - eq. (beta): 2 s_1/X - 2 s_1^2/X^2 <= beta_k <= 2 s_1/X  (exact check, k = 1, 2, 3);
      - n * | c_k b_k^2 - c_k (m-k)^2 + 4 c_k (m-k) s_1(k)/X |  stays bounded (the "O(1/n)");
      - second difference at k = 2 of c_k (m-k)^2 equals (6n-16)/n exactly;
      - n * | SD2[4 c_k (m-k) s_1(k)/X] - 1/(3C) | stays bounded;
      - n * | I_2 - (6 - 1/(3C)) | stays bounded.
(C) the expansion in D for FIXED n: L_k = b_k D + O(D^2) and Delta_2 = (D^2/2) I_2 + O(D^3):
      (Delta_2 - (D^2/2) I_2)/D^3 for D = 1e-2 .. 1e-6 (mp.dps = 80) and its predicted limit (1/4) dI_2/dy.
(D) the conclusion: sign of Delta_2 for small D at e^{2 y_2} = C n^3, C < 1/18, and the first n from which I_2 < 0.

mpmath high precision + exact rationals; no floats except in the printing.
Usage: python3 S2-small-n_sharpconvex.py [ABC|D]     (two separate runs, each well under 3 CPU minutes)
"""
from fractions import Fraction
from math import comb

import mpmath as mp


def pk(m, k):
    return [comb(m, b) * comb(m, b + k) for b in range(m - k + 1)]


def b_exact(m, k, X):
    """b_k = h_k'/h_k at e^{2y} = X (Fraction), exactly:  2 X p_k'(X)/p_k(X) - (m-k).
    With X = P/Q:  sum_b co[b] P^b Q^(d-b) and sum_b b co[b] P^b Q^(d-b) by Horner (integers)."""
    X = Fraction(X)
    P, Q = X.numerator, X.denominator
    co = pk(m, k)
    d = m - k
    num = 0
    den = 0
    Qp = 1
    for b in range(d, -1, -1):
        t = co[b] * Qp
        den = den * P + t
        num = num * P + b * t
        Qp *= Q
    return Fraction(2 * num, den) - d


def b_horner_mp(m, k, X):
    """the same number in mpmath (X an mpf), by Horner."""
    co = pk(m, k)
    d = m - k
    num = mp.mpf(0)
    den = mp.mpf(0)
    for b in range(d, -1, -1):
        den = den * X + co[b]
        num = num * X + b * co[b]
    return 2 * num / den - d


def b_mp(m, k, y):
    """b_k(y) = h_k'(y)/h_k(y) from the exponential sums (mpmath)."""
    co = pk(m, k)
    s0 = mp.mpf(0)
    s1 = mp.mpf(0)
    for b, v in enumerate(co):
        e = 2 * b + k - m
        t = v * mp.exp(e * y)
        s0 += t
        s1 += e * t
    return s1 / s0


def db_mp(m, k, y):
    """b_k'(y) = h_k''/h_k - b_k^2 (mpmath)."""
    co = pk(m, k)
    s0 = s1 = s2 = mp.mpf(0)
    for b, v in enumerate(co):
        e = 2 * b + k - m
        t = v * mp.exp(e * y)
        s0 += t
        s1 += e * t
        s2 += e * e * t
    return s2 / s0 - (s1 / s0) ** 2


def logh_mp(m, k, y):
    co = pk(m, k)
    return mp.log(mp.fsum(v * mp.exp((2 * b + k - m) * y) for b, v in enumerate(co)))


def I2_exact(n, X):
    m = n - 1
    c = [Fraction(n - k, n) for k in range(4)]
    b = [None] + [b_exact(m, k, X) for k in (1, 2, 3)]
    return c[1] * b[1] ** 2 - 2 * c[2] * b[2] ** 2 + c[3] * b[3] ** 2, b


def main_abc():
    mp.mp.dps = 60
    Cs = [Fraction(3, 100), Fraction(1, 20), Fraction(1, 18), Fraction(3, 50), Fraction(1, 10)]
    ns = [50, 100, 300, 1000]
    print("(A) I_2 at e^{2 y_2} = C n^3  (exact rational, printed to 12 digits; |mp - exact| in brackets)")
    print("      C      limit 6-1/(3C) |" + "".join("      n=%-5d        " % n for n in ns))
    table = {}
    for C in Cs:
        row = "  %-7s %12.6f   |" % (str(C), float(6 - 1 / (3 * C)))
        for n in ns:
            m = n - 1
            X = C * n ** 3
            I2, b = I2_exact(n, X)
            y = mp.log(mp.mpf(X.numerator) / X.denominator) / 2
            bm = [None] + [b_mp(m, k, y) for k in (1, 2, 3)]
            I2m = (mp.mpf(n - 1) / n) * bm[1] ** 2 - 2 * (mp.mpf(n - 2) / n) * bm[2] ** 2 + (mp.mpf(n - 3) / n) * bm[3] ** 2
            err = abs(I2m - mp.mpf(I2.numerator) / I2.denominator)
            assert err < mp.mpf(10) ** (-45), err
            table[(C, n)] = I2
            row += " %+13.9f (%.0e)" % (float(I2), float(err))
        print(row)
    print("    sign pattern: I_2 < 0 for C < 1/18 only once n is large enough (see (D)); I_2 > 0 at C = 1/18 for all four n.")

    print("\n(B) the steps of the remark (exact rationals; printed as floats)")
    print("   n     C      max_k n*|c_k b_k^2 - [c_k(m-k)^2 - 4c_k(m-k)s_1/X]|   n*|SD2[4c(m-k)s_1/X] - 1/(3C)|   "
          "n*(I_2 - (6-1/(3C)))   beta bounds")
    for C in Cs:
        for n in ns + [2000]:
            m = n - 1
            X = C * n ** 3
            I2, b = I2_exact(n, X)
            ck = [Fraction(n - k, n) for k in range(4)]
            s1 = [Fraction(m * (m - k), k + 1) for k in range(4)]
            okb = True
            dev = Fraction(0)
            for k in (1, 2, 3):
                beta = (m - k) - b[k]
                lo = 2 * s1[k] / X - 2 * s1[k] ** 2 / X ** 2
                hi = 2 * s1[k] / X
                okb = okb and (lo <= beta <= hi)
                approx = ck[k] * (m - k) ** 2 - 4 * ck[k] * (m - k) * s1[k] / X
                dev = max(dev, abs(ck[k] * b[k] ** 2 - approx))
            g = [ck[k] * (m - k) ** 2 for k in range(4)]
            assert g[1] - 2 * g[2] + g[3] == Fraction(6 * n - 16, n)
            q = [4 * ck[k] * (m - k) * s1[k] / X for k in range(4)]
            sd_q = q[1] - 2 * q[2] + q[3]
            print("  %5d  %-6s  %18.6f %40.6f %26.6f      %s" % (
                n, str(C), float(n * dev), float(n * abs(sd_q - 1 / (3 * C))), float(n * (I2 - (6 - 1 / (3 * C)))), okb))
    print("   (second difference at k=2 of c_k (m-k)^2 == (6n-16)/n: exact assertion passed for all rows;")
    print("    1/2 - 2/3 + 1/4 =", Fraction(1, 2) - Fraction(2, 3) + Fraction(1, 4), ", (4/C)*(1/12) = 1/(3C))")

    print("\n(C) expansion in D at fixed n (mp.dps = 80): r2 = (L_2 - b_2 D)/D^2 -> b_2'/2,  "
          "R = (Delta_2 - (D^2/2) I_2)/D^3 -> (1/4) dI_2/dy")
    mp.mp.dps = 80
    for (n, C) in [(50, Fraction(3, 100)), (300, Fraction(1, 20)), (1000, Fraction(1, 20))]:
        m = n - 1
        X = C * n ** 3
        y2 = mp.log(mp.mpf(X.numerator) / X.denominator) / 2
        ck = [mp.mpf(n - k) / n for k in range(4)]
        bb = [None] + [b_mp(m, k, y2) for k in (1, 2, 3)]
        dbb = [None] + [db_mp(m, k, y2) for k in (1, 2, 3)]
        I2 = ck[1] * bb[1] ** 2 - 2 * ck[2] * bb[2] ** 2 + ck[3] * bb[3] ** 2
        dI2 = 2 * (ck[1] * bb[1] * dbb[1] - 2 * ck[2] * bb[2] * dbb[2] + ck[3] * bb[3] * dbb[3])
        lh2 = [None] + [logh_mp(m, k, y2) for k in (1, 2, 3)]
        print("  n=%d, C=%s: I_2 = %s, (1/4) dI_2/dy = %s, b_2'/2 = %s" % (
            n, C, mp.nstr(I2, 12), mp.nstr(dI2 / 4, 12), mp.nstr(dbb[2] / 2, 12)))
        for Dexp in (2, 3, 4, 5, 6):
            D = mp.mpf(10) ** (-Dexp)
            Lk = [None] + [logh_mp(m, k, y2 + D) - lh2[k] for k in (1, 2, 3)]
            d = [None] + [ck[k] * mp.cosh(Lk[k]) for k in (1, 2, 3)]
            Delta2 = d[1] - 2 * d[2] + d[3]
            R = (Delta2 - D * D / 2 * I2) / D ** 3
            r2 = (Lk[2] - bb[2] * D) / D ** 2
            print("      D=1e-%d: Delta_2 = %s   Delta_2/(D^2/2) = %s   R = %s   r2 = %s" % (
                Dexp, mp.nstr(Delta2, 8), mp.nstr(Delta2 / (D * D / 2), 12), mp.nstr(R, 10), mp.nstr(r2, 10)))



def main_d():
    print("(D) first n with I_2(n, C n^3) < 0, and the sign for all larger n: exact rational sign for n <= 400 (every n),")
    print("    mpmath (dps 50, |I_2| > 1e-6 asserted) for n = 500, 700, ..., 2900, 3000")
    mp.mp.dps = 50
    for C in [Fraction(1, 100), Fraction(2, 100), Fraction(3, 100), Fraction(4, 100), Fraction(1, 20),
              Fraction(53, 1000), Fraction(55, 1000), Fraction(1, 18)]:
        first = None
        changes = 0
        prev = None
        nlist = list(range(8, 401)) + list(range(500, 3000, 200)) + [3000]
        last_val = None
        for n in nlist:
            X = C * n ** 3
            if X < 1:
                continue
            if n <= 400:
                val = I2_exact(n, X)[0]
                s = val < 0
                last_val = float(val)
            else:
                m = n - 1
                Xm = mp.mpf(X.numerator) / X.denominator
                bb = [None] + [b_horner_mp(m, k, Xm) for k in (1, 2, 3)]
                val = (mp.mpf(n - 1) / n) * bb[1] ** 2 - 2 * (mp.mpf(n - 2) / n) * bb[2] ** 2 + (mp.mpf(n - 3) / n) * bb[3] ** 2
                assert abs(val) > mp.mpf(10) ** (-6), (C, n, val)
                s = val < 0
                last_val = float(val)
            if s and first is None:
                first = n
            if prev is not None and s != prev:
                changes += 1
            prev = s
        print("   C = %-8s: first n with I_2 < 0: %s ; sign changes along the n-list: %d ; I_2 at n=3000: %+.6f (limit %+.6f)" % (
            str(C), first, changes, last_val, float(6 - 1 / (3 * C))))


if __name__ == "__main__":
    import sys
    which = sys.argv[1] if len(sys.argv) > 1 else "ABC"
    if which.upper() == "D":
        main_d()
    else:
        main_abc()
