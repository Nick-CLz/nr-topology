"""N5-falsify_j_monotone.py -- exact test of the facts about beta_k that step 3(b) of the handoff uses:
beta_k(C) = C g_k'(C)/g_k(C) is nondecreasing in C > 0 (g_k is a polynomial with nonnegative coefficients, so
C beta_k'(C) is the variance of the exponent under the weights gamma_{k,l} C^(m-2l-k)), and therefore
beta_k(C) <= beta_k(2) = mu_k = (m^2-k^2)/(2m-1) for C <= 2, beta_k(C) >= mu_k for C >= 2; also beta_k <= m-k.

usage: python3 N5-falsify_j_monotone.py m1 [m2 ...]

For every m: a grid of rational values of C (geometric from 1e-4 to 1e4, refined around 2), all k = 0..m.
(1) exact rational beta_k at consecutive grid points: beta_k(C_i) <= beta_k(C_{i+1});
(2) exact sign of the derivative at each grid point: C beta_k'(C) = C g_k'/g_k + C^2 g_k''/g_k - beta_k^2, from the
    exact values of g_k, g_k', g_k'' (closed coefficients gamma_{k,l}, independent of the recurrence used in (1));
(3) beta_k(C) - mu_k has the sign of C - 2; 0 <= beta_k <= m-k; limits at the ends of the grid.
(4) exact, for all C at once: g_k(C) = C^e h_k(C^2) with e = (m-k) mod 2 and h_k(s) = sum_l gamma_{k,l} s^(d-l),
    d = floor((m-k)/2).  The number of distinct real roots of h_k(-s) in (0, infinity) is counted exactly (Sturm
    sequence, sympy).  If it equals d, then h_k(s) = gamma_{k,0} prod_i (s + a_i) with a_i > 0, hence
    beta_k(C) = e + sum_i 2 C^2/(C^2 + a_i), which is increasing in C > 0 (strictly, if d >= 1).  This proves the
    monotonicity of all beta_k for the given m.
"""
import importlib
import os
import sys
import time
from fractions import Fraction
from math import factorial

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
L = importlib.import_module("N5-falsify_lib")
import sympy as sp

ms = [int(a) for a in sys.argv[1:]] or [29, 30]


def grid():
    pts = set()
    for i in range(0, 161):                      # geometric, 1e-4 .. 1e4
        x = 10 ** (-4 + 8 * i / 160)
        pts.add(Fraction(x).limit_denominator(10 ** 6))
    for e in range(1, 8):                        # around 2
        pts.add(2 - Fraction(1, 10 ** e))
        pts.add(2 + Fraction(1, 10 ** e))
    for j in range(1, 80):                       # uniform in (0, 4)
        pts.add(Fraction(j, 20))
    pts.add(Fraction(2))
    pts.add(Fraction(149, 200))
    return sorted(p for p in pts if p > 0)


def g_derivs(m, k, C):
    """exact g_k(C), C g_k'(C), C^2 g_k''(C) from the closed coefficients gamma_{k,l} = m!/(l!(l+k)!(m-2l-k)!)"""
    g = g1 = g2 = Fraction(0)
    fm = factorial(m)
    l = 0
    while m - 2 * l - k >= 0:
        e = m - 2 * l - k
        t = Fraction(fm, factorial(l) * factorial(l + k) * factorial(e)) * C ** e
        g += t
        g1 += e * t
        g2 += e * (e - 1) * t
        l += 1
    return g, g1, g2


for m in ms:
    t0 = time.time()
    Cs = grid()
    prev = None
    bad_mono = bad_sign = bad_mu = bad_range = bad_cmp = 0
    min_rel_incr = None
    min_der = None
    nder = 0
    for C in Cs:
        be = L.beta_exact(m, C)
        if prev is not None:
            for k in range(m + 1):
                if be[k] < prev[k]:
                    bad_mono += 1
        for k in range(m + 1):
            mu = Fraction(m * m - k * k, 2 * m - 1)
            dlt = be[k] - mu
            if (C < 2 and dlt > 0) or (C > 2 and dlt < 0) or (C == 2 and dlt != 0):
                bad_mu += 1
            if be[k] < 0 or be[k] > m - k:
                bad_range += 1
        prev = be
    # (2) the derivative, on a thinner set of points (exact, independent formula)
    for C in Cs[::4]:
        be = L.beta_exact(m, C)
        for k in range(m + 1):
            g, g1, g2 = g_derivs(m, k, C)
            b = g1 / g
            if b != be[k]:
                bad_cmp += 1
            der = b + g2 / g - b * b                 # C d beta_k / dC
            nder += 1
            if der < 0:
                bad_sign += 1
            if k < m - 1:                            # beta_m = 0 and beta_{m-1} = 1 are constant
                r = float(der)
                if min_der is None or r < min_der[0]:
                    min_der = (r, float(C), k)
    lo = L.beta_exact(m, Cs[0])
    hi = L.beta_exact(m, Cs[-1])
    lim0 = max(abs(float(lo[k]) - ((m - k) % 2)) for k in range(m + 1))
    liminf = max(abs(float(hi[k]) - (m - k)) for k in range(m + 1))
    print("m = %d: %d values of C in [%.0e, %.0e], k = 0..%d" % (m, len(Cs), float(Cs[0]), float(Cs[-1]), m))
    print("  (1) beta_k(C_i) <= beta_k(C_{i+1}) (exact): violations %d" % bad_mono)
    print("  (2) C beta_k'(C) >= 0 at %d points (C, k) (exact, closed coefficients): violations %d;"
          " the two formulas for beta_k differ at %d points; smallest value for k <= m-2: %.3e at C = %.4g, k = %d"
          % (nder, bad_sign, bad_cmp, min_der[0], min_der[1], min_der[2]))
    print("  (3) sign(beta_k - mu_k) = sign(C - 2): violations %d;  0 <= beta_k <= m-k: violations %d;"
          "  |beta_k - parity(m-k)| <= %.1e at C = 1e-4,  |beta_k - (m-k)| <= %.1e at C = 1e4"
          % (bad_mu, bad_range, lim0, liminf))
    # (4) all roots of h_k real and negative (exact)
    S = sp.symbols('s')
    fm = factorial(m)
    notreal = []
    for k in range(m + 1):
        d = (m - k) // 2
        if d == 0:
            continue
        # h_k(-s) = sum_l gamma_{k,l} (-s)^(d-l)
        coeffs = [sp.Integer(fm // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))) * (-1) ** (d - l)
                  for l in range(d + 1)]
        P = sp.Poly(coeffs, S)                      # highest power first: l = 0 belongs to s^d
        cnt = P.count_roots(0, sp.oo)
        if P.eval(0) == 0 or cnt != d:
            notreal.append((k, d, cnt))
    print("  (4) all roots of h_k real, simple and negative (exact Sturm count) for every k with m-k >= 2: %s%s"
          % (not notreal, "" if not notreal else "  exceptions (k, degree, count): %s" % notreal[:5]))
    print("  time %.1f s" % (time.time() - t0))
