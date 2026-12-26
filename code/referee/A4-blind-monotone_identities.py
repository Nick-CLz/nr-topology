#!/usr/bin/env python3
"""A4-blind-monotone, script 2: EXACT checks of every algebraic identity used in the proof of (**).

Notation of the proof.  t = coth y - 1 > 0,  so dt/dy = -1/sinh^2 y = -t(t+2).
    p(t,k) = sum_{i=0}^m A_i(k) t^i,   A_i(k) = (m+i)! / (2^i i! (m-i)!) * (k+i+1)(k+i+2)...(k+m)
    w(y,k) = e^{-ky} p(t,k),           H(y,k) = sinh(y)^m w(y,k)
Checked here, all in integer / rational arithmetic:
 [1] 2(i+1)(i+1+k) A_{i+1} = (m-i)(m+i+1) A_i, as polynomials in k                         (m <= 40)
 [2] t(t+2) p_tt + (2t+2+2k) p_t - m(m+1) p = 0, as a polynomial in (t,k); this is equivalent to
     w'' = (k^2 + m(m+1)/sinh^2 y) w                                                       (m <= 40)
 [3] p(0,k) = (k+1)...(k+m),  A_m = (2m-1)!! (no k), all coefficients of A_i(k) are > 0     (m <= 40)
 [4] h_k from its definition satisfies h'' - 2m coth(y) h' + (m^2-k^2) h = 0                (m <= 40, all k)
 [5] h_k(y) = binom(2m,m+k)/(2m-1)!! * H(y,k) for all integers 0 <= k <= m, as a polynomial
     identity in e^{2y}                                                                    (m <= 40, all k)
 [6] h_m = 1; H(y,m) = (2m-1)!! for every y                                                (m <= 40)
 [7] with M = w'/w:  (w^2 dM/dnu)' = w^2 and (w^2 M_2)' = -2 w^2 M_1^2, as rational functions (m <= 4)
 [8] (-1)^j d^j M/dnu^j * k^(2j-1) p^(j+1) is a polynomial in (t,k); its sign is checked exactly on a
     rational grid and, where true, from the positivity of all its coefficients             (small m, j)
"""
import sys
import time
from fractions import Fraction as F
from math import comb, factorial


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def padd(a, b, c=1):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + c * (b[i] if i < len(b) else 0) for i in range(n)]


def A_polys(m):
    out = []
    for i in range(m + 1):
        q = [F(factorial(m + i), 2 ** i * factorial(i) * factorial(m - i))]
        for s in range(i + 1, m + 1):
            q = pmul(q, [F(s), F(1)])
        out.append(q)
    return out


def dfact(m):
    r = 1
    for s in range(1, 2 * m, 2):
        r *= s
    return r


def peval(a, x):
    r = 0
    for c in reversed(a):
        r = r * x + c
    return r


def main(mmax=40):
    t0 = time.time()
    for m in range(1, mmax + 1):
        A = A_polys(m)
        # [1]
        for i in range(m):
            lhs = [2 * (i + 1) * c for c in pmul(A[i + 1], [F(i + 1), F(1)])]
            rhs = [(m - i) * (m + i + 1) * c for c in A[i]]
            assert not any(padd(lhs, rhs, -1)), ("1", m, i)
        # [2] coefficient of t^i of t(t+2)p_tt + (2t+2+2k)p_t - m(m+1)p
        Z = A + [[F(0)]]
        for i in range(m + 1):
            e = [(i * (i - 1) + 2 * i - m * (m + 1)) * c for c in Z[i]]
            e = padd(e, [2 * (i + 1) * i * c for c in Z[i + 1]])
            e = padd(e, [(i + 1) * c for c in pmul(Z[i + 1], [F(2), F(2)])])
            assert not any(e), ("2", m, i)
        # [3]
        q = [F(1)]
        for s in range(1, m + 1):
            q = pmul(q, [F(s), F(1)])
        assert A[0] == q and A[m] == [dfact(m)] and all(c > 0 for a in A for c in a), ("3", m)
        for k in range(m + 1):
            a = [comb(m, j) * comb(m, j + k) for j in range(m - k + 1)]  # h_k = sum a_j x^(m-k-2j)
            # [4] times (x^2-1): sum a_j [ (e^2+m^2-k^2)(x^2-1) - 2m e (x^2+1) ] x^e = 0
            co = {}
            for j, c in enumerate(a):
                e = m - k - 2 * j
                g = e * e + m * m - k * k
                co[e + 2] = co.get(e + 2, 0) + c * (g - 2 * m * e)
                co[e] = co.get(e, 0) + c * (-g - 2 * m * e)
            assert not any(co.values()), ("4", m, k)
            # [5] x^(m+k) H = 2^-m sum_i A_i(k) 2^i (X-1)^(m-i),  x^(m+k) h_k = sum_j a_j X^(m-j)
            lhs = [F(0)] * (m + 1)
            for i in range(m + 1):
                ci = peval(A[i], F(k)) * F(2) ** (i - m)
                for s in range(m - i + 1):
                    lhs[s] += ci * comb(m - i, s) * (-1) ** (m - i - s)
            kap = F(comb(2 * m, m + k), dfact(m))
            rhs = [F(0)] * (m + 1)
            for j, c in enumerate(a):
                rhs[m - j] += c
            assert [kap * z for z in lhs] == rhs, ("5", m, k)
            if k == m:  # [6]
                assert a == [1] and lhs == [F(0)] * m + [F(dfact(m))], ("6", m)
    print(f"[1]-[6] exact, all 1 <= m <= {mmax} and all 0 <= k <= m: OK  ({time.time() - t0:.1f}s)")


def rational_part():
    import sympy as sp
    t0 = time.time()
    t, k = sp.symbols('t k', positive=True)
    for m in range(1, 5):
        A = A_polys(m)
        p = sum(sp.Rational(c.numerator, c.denominator) * k ** r * t ** i
                for i, a in enumerate(A) for r, c in enumerate(a))
        T = t * (t + 2)
        M = -k - T * sp.diff(p, t) / p
        dy = lambda f: -T * sp.diff(f, t)                      # d/dy of a function of (t,k)
        dyw2 = lambda g: -2 * k * p ** 2 * g + dy(p ** 2 * g)  # e^{2ky} d/dy (w^2 g)
        dnu = lambda f: sp.together(sp.diff(f, k) / (2 * k))
        # Riccati
        assert sp.cancel(sp.together(dy(M) + M ** 2 - k ** 2 - m * (m + 1) * T)) == 0
        M1 = dnu(M)
        assert sp.cancel(sp.together(dyw2(M1) - p ** 2)) == 0
        M2 = dnu(M1)
        assert sp.cancel(sp.together(dyw2(M2) + 2 * p ** 2 * M1 ** 2)) == 0
        if m <= 3:
            M3 = dnu(M2)
            assert sp.cancel(sp.together(dyw2(M3) + 6 * p ** 2 * M1 * M2)) == 0
    print(f"[7] Riccati equation and the integrated equations for M_1, M_2 (m<=4), M_3 (m<=3): OK  ({time.time() - t0:.1f}s)")
    t0 = time.time()
    res = []
    for m, jmax in ((1, 8), (2, 6), (3, 4), (4, 3), (5, 2)):
        A = A_polys(m)
        p = sp.Poly(sum(sp.Rational(c.numerator, c.denominator) * k ** r * t ** i
                        for i, a in enumerate(A) for r, c in enumerate(a)), t, k)
        kk = sp.Poly(k, t, k)
        N = -kk * p - sp.Poly(t * (t + 2), t, k) * p.diff(t)      # M = N/p
        # j = 1:  M_1 = (N_k p - N p_k) / (2 k p^2)
        num = (N.diff(k) * p - N * p.diff(k)) * sp.Rational(1, 2)
        for j in range(1, jmax + 1):
            # M_j = num / (k^(2j-1) p^(j+1))
            if j > 1:
                # derivative of num/(k^a p^b), a=2j-3, b=j, over 2k
                a, b = 2 * j - 3, j
                num = (num.diff(k) * kk * p - num * (a * p + b * kk * p.diff(k))) * sp.Rational(1, 2)
            sg = (-1) ** j
            coeffs = [sg * c for c in num.coeffs()]
            allpos = all(c >= 0 for c in coeffs)
            grid = all(sg * num.eval({t: sp.Rational(u), k: sp.Rational(v)}) > 0
                       for u in ('1/1000', '1/7', '1', '9/2', '100', '100000')
                       for v in ('1/1000', '1/5', '1', '7/3', '12', '1000'))
            res.append((m, j, 'all coefficients >= 0' if allpos else 'mixed coefficients', 'grid > 0' if grid else 'GRID FAILS'))
            assert grid
    print("[8] sign of (-1)^j M_j, exact:")
    for r in res:
        print("     m=%d j=%d: %s, %s" % r)
    print(f"     ({time.time() - t0:.1f}s)")


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    if part in ("all", "poly"):
        main(int(sys.argv[2]) if len(sys.argv) > 2 else 40)
    if part in ("all", "rational"):
        rational_part()
