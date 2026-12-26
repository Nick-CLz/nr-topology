"""N5-falsify_i_toeplitz.py -- a test of the ingredient of step 4 that is taken from the paper (Remark rem:second).

usage: python3 N5-falsify_i_toeplitz.py m1 [m2 ...]

Step 4 uses, for a factor with zeta_j = C > 2: "the numbers gamma_k = beta_k(C)/(m^2 - k^2), 0 <= k < m, are Fourier
coefficients of a positive function".  What the convolution argument needs is a positive measure with the Fourier
coefficients gamma_|k| for |k| < m, and by the theorem of Caratheodory and Toeplitz such a measure exists if and only
if the Toeplitz matrix
        T'(C) = [ gamma_|i-j| ]_{i,j = 0..m-1}
is positive semidefinite.  This is tested here with the exact rational beta_k:
  (1) for C in a list of rational values from 2 to 1e4 (and 12 random ones): the pivots of the elimination without
      pivoting (LDL^T) of T'(C), from the exact rational entries with max(400, 12m) digits (the pivots are as small
      as (C-2)^(m-1) gamma_0 next to C = 2, so double precision is useless here); T'(C) is positive definite if and
      only if all pivots are positive.  For m <= 30 and the values of C with small numerator and denominator the
      leading principal minors are in addition computed exactly (fraction-free elimination on the integer matrix;
      this is the slow part, about 20 to 40 s per m).  At C = 2 all
      gamma_k are equal to 1/(2m-1), so the matrix has rank one (positive semidefinite).
  (2) for 0 < C < 2 (no claim in the chain; for information): the smallest eigenvalue (double precision) of the
      matrix with the entries beta_k(C)/(m^2-k^2), and of the one with the interpolated exponents tb_k = b_e(C;k^2).
  (3) control: the matrix T(C) of the paper (1/m on the diagonal, beta_k/(m^2-k^2) off the diagonal) at C = 0.745;
      the paper states that it is not positive semidefinite for n = 30 (and proves positive definiteness for n <= 29).
"""
import importlib
import math
import os
import random
import sys
import time
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
L = importlib.import_module("N5-falsify_lib")
import numpy as np
import mpmath as mp

ms = [int(a) for a in sys.argv[1:]] or [29, 30]
rng = random.Random(5)


def leading_minors(gam):
    """exact leading principal minors of the Toeplitz matrix [gam_|i-j|] (gam: list of Fractions), returned as the
    list of the ratios minor_k/(minor_{k-1} gam_0) (the pivots relative to gam_0), as Fractions.  Bareiss elimination
    on the integer matrix."""
    n = len(gam)
    den = 1
    for x in gam:
        den = den * x.denominator // math.gcd(den, x.denominator)
    g = [int(x * den) for x in gam]
    A = [[g[abs(i - j)] for j in range(n)] for i in range(n)]
    prev = 1
    minors = []
    for k in range(n):
        p = A[k][k]
        minors.append(p)
        if p == 0:
            break
        for i in range(k + 1, n):
            Ai = A[i]
            aik = Ai[k]
            Ak = A[k]
            for j in range(i, n):                       # symmetric: upper triangle only
                Ai[j] = (Ai[j] * p - aik * Ak[j]) // prev
        # restore the lower triangle of the remaining block (the entries A[i][k'] are read in the later steps)
        for i in range(k + 1, n):
            for j in range(i + 1, n):
                A[j][i] = A[i][j]
        prev = p
    ratios = []
    for k, mk in enumerate(minors):
        pk = Fraction(mk, minors[k - 1]) if k > 0 else Fraction(mk)      # pivot of the integer matrix
        ratios.append(pk / g[0])
    return minors, ratios


def pivots_mp(gam, dps=400):
    """pivots of the LDL^T elimination of the Toeplitz matrix [gam_|i-j|] with dps digits, relative to gam_0"""
    old = mp.mp.dps
    mp.mp.dps = dps
    try:
        n = len(gam)
        g = [L.frac_to_mp(x) for x in gam]
        A = [[g[abs(i - j)] for j in range(n)] for i in range(n)]
        piv = []
        for k in range(n):
            p = A[k][k]
            piv.append(p / g[0])
            if p == 0:
                break
            Ak = A[k]
            for i in range(k + 1, n):
                f = Ak[i] / p
                Ai = A[i]
                for j in range(i, n):
                    Ai[j] -= f * Ak[j]
        return [mp.mpf(x) for x in piv]
    finally:
        mp.mp.dps = old


def fl(x):
    """float of a Fraction that may be far below the double range: returns (mantissa, exponent10) as a string"""
    if x == 0:
        return "0"
    s = -1 if x < 0 else 1
    x = abs(x)
    e = (x.numerator.bit_length() - x.denominator.bit_length()) * math.log10(2)
    e10 = int(math.floor(e))
    mant = float(x / Fraction(10) ** e10)
    while mant >= 10:
        mant /= 10
        e10 += 1
    while mant < 1:
        mant *= 10
        e10 -= 1
    return "%s%.3fe%+d" % ("-" if s < 0 else "", mant, e10)


CS_ABOVE = [Fraction(2), Fraction(200001, 100000), Fraction(201, 100), Fraction(21, 10), Fraction(5, 2), Fraction(3),
            Fraction(5), Fraction(10), Fraction(100), Fraction(10000)]
CS_ABOVE += sorted(Fraction(int(2000 + 10 ** rng.uniform(0, 4.2)), 1000) for _ in range(12))
CS_BELOW = [Fraction(1, 100), Fraction(1, 10), Fraction(1, 4), Fraction(1, 2), Fraction(149, 200), Fraction(1),
            Fraction(3, 2), Fraction(19, 10), Fraction(1999, 1000)]

for m in ms:
    t0 = time.time()
    DPS = max(400, 12 * m)          # the smallest pivot is of the order (C-2)^(m-1) gamma_0
    print("m = %d" % m)
    print("  (1) C >= 2: T'(C) = [beta_|i-j|(C)/(m^2 - |i-j|^2)], order m; pivots of the elimination without pivoting")
    npd = 0
    nexact = 0
    for C in CS_ABOVE:
        be = L.beta_exact(m, C)
        gam = [be[k] / (m * m - k * k) for k in range(m)]
        if C == 2:
            print("      C = 2:        all gamma_k = 1/(2m-1): %s  (rank one, positive semidefinite)"
                  % all(x == Fraction(1, 2 * m - 1) for x in gam))
            continue
        piv = pivots_mp(gam, DPS)
        pos = len(piv) == m and all(x > 0 for x in piv)
        npd += pos
        line = ("      C = %-9.6g all %d pivots positive (%d digits): %s;  smallest pivot/gamma_0 = %s (order %d)"
                % (float(C), m, DPS, pos, mp.nstr(min(piv), 4), piv.index(min(piv)) + 1))
        if m <= 30 and C.denominator <= 2 and C.numerator <= 20000:
            minors, ratios = leading_minors(gam)
            posx = all(x > 0 for x in minors) and len(minors) == m
            nexact += posx
            dev = max(abs(mp.mpf(r.numerator) / mp.mpf(r.denominator) / p - 1) for r, p in zip(ratios, piv))
            line += ";  exact minors all positive: %s (pivots agree to %s)" % (posx, mp.nstr(dev, 2))
        print(line)
    print("      positive definite for %d of the %d values C > 2 (exact confirmation for %d of them)"
          % (npd, len(CS_ABOVE) - 1, nexact))
    print("  (2) 0 < C < 2 (no claim in the chain): smallest eigenvalue/gamma_0 (double precision)")
    for C in CS_BELOW:
        be = L.beta_exact(m, C)
        gam = np.array([float(be[k] / (m * m - k * k)) for k in range(m)])
        z = C * C / 4
        tb = []
        for k in range(m):
            (g, h), = L.ge_series(m, k * k, z, prec=512, tol_bits=200)
            tb.append(float(Fraction(h, g) / (m * m - k * k)))
        tb = np.array(tb)
        idx = np.abs(np.subtract.outer(np.arange(m), np.arange(m)))
        e1 = np.linalg.eigvalsh(gam[idx])[0] / gam[0]
        e2 = np.linalg.eigvalsh(tb[idx])[0] / tb[0]
        print("      C = %-7.6g with beta_k: %10.4f    with tb_k = b_e(C;k^2): %10.4f" % (float(C), e1, e2))
    C = Fraction(149, 200)
    be = L.beta_exact(m, C)
    gam = [Fraction(1, m)] + [be[k] / (m * m - k * k) for k in range(1, m)]
    piv = pivots_mp(gam, DPS)
    garr = np.array([float(x) for x in gam])
    idx = np.abs(np.subtract.outer(np.arange(m), np.arange(m)))
    lo = np.linalg.eigvalsh(garr[idx])[0]
    neg = [k + 1 for k, x in enumerate(piv) if x <= 0]
    print("  (3) the matrix T(C) of the paper (1/m on the diagonal) at C = 0.745: smallest eigenvalue * m = %.6f; "
          "elimination with %d digits: %s" % (lo * m, DPS, ("first nonpositive pivot at order %d (%s): not positive definite"
                                                       % (neg[0], mp.nstr(piv[neg[0] - 1], 4))) if neg
                                              else "all %d pivots positive: positive definite" % m))
    print("  time %.1f s" % (time.time() - t0))
