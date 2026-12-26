"""N5-falsify_lib.py -- common routines of verifier N5-falsify.

Own code, written from the definitions in notes/NEGATIVE-SHIFTS-handoff.md; nothing is imported
from the provers' scripts.

Notation: m >= 2, n = m+1, c_k = 1 - k/n,
  g_k(C) = [w^k](C + w + 1/w)^m = sum_l gamma_{k,l} C^(m-2l-k),  gamma_{k,l} = m!/(l!(l+k)!(m-2l-k)!),
  L_k = log(g_k(C1)/g_k(C2)),  tau = log(C1/C2),
  V(C1,C2,theta) = cosh(m tau) + 2 sum_{k=1}^m c_k cosh(L_k) cos(k theta).
For rational C1, C2 the numbers cosh(m tau) and cosh(L_k) are rational; they are computed exactly.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")       # one CPU-bound thread only (the machine is shared)
import math
from fractions import Fraction
from math import factorial
import numpy as np
import mpmath as mp

# ----------------------------------------------------------------------------------------------
# the polynomials g_k, exactly
# ----------------------------------------------------------------------------------------------
_gam_cache = {}


def gamma_table(m):
    if m not in _gam_cache:
        fm = factorial(m)
        _gam_cache[m] = [[fm // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))
                          for l in range((m - k) // 2 + 1)] for k in range(m + 1)]
    return _gam_cache[m]


def G_hom(m, p, q):
    """Integers G_k = q^m g_k(p/q) and D_k = q^m * (C g_k'(C)) at C = p/q, for k = 0..m."""
    gam = gamma_table(m)
    P = [p ** (m - j) * q ** j for j in range(m + 1)]      # P[j] = p^(m-j) q^j
    G = [0] * (m + 1)
    D = [0] * (m + 1)
    for k in range(m + 1):
        s = 0
        d = 0
        for l, g in enumerate(gam[k]):
            t = g * P[2 * l + k]
            s += t
            d += (m - 2 * l - k) * t
        G[k] = s
        D[k] = d
    return G, D


def g_exact(m, C):
    """list of Fractions g_k(C), k = 0..m, for a Fraction C > 0"""
    C = Fraction(C)
    G, _ = G_hom(m, C.numerator, C.denominator)
    qm = C.denominator ** m
    return [Fraction(x, qm) for x in G]


def beta_exact(m, C):
    """list of Fractions beta_k(C) = C g_k'(C)/g_k(C), k = 0..m"""
    C = Fraction(C)
    G, D = G_hom(m, C.numerator, C.denominator)
    return [Fraction(d, g) for g, d in zip(G, D)]


def V_coeffs(m, C1, C2):
    """Exact Fractions A[0] = cosh(m tau), A[k] = c_k cosh(L_k) (k = 1..m), and the list of exact
    ratios rho_k = g_k(C1)/g_k(C2) (k = 0..m).   V = A[0] + 2 sum_{k>=1} A[k] cos(k theta)."""
    C1 = Fraction(C1)
    C2 = Fraction(C2)
    n = m + 1
    p1, q1 = C1.numerator, C1.denominator
    p2, q2 = C2.numerator, C2.denominator
    G1, _ = G_hom(m, p1, q1)
    G2, _ = G_hom(m, p2, q2)
    q1m = q1 ** m
    q2m = q2 ** m
    r = Fraction(p1 * q2, q1 * p2)
    rm = r ** m
    A = [(rm + 1 / rm) / 2]
    rho = [Fraction(G1[0] * q2m, G2[0] * q1m)]
    for k in range(1, m + 1):
        rk = Fraction(G1[k] * q2m, G2[k] * q1m)
        rho.append(rk)
        A.append(Fraction(n - k, n) * (rk + 1 / rk) / 2)
    return A, rho


def normalised(m, A):
    """float arrays for the grid search.
       d[k] = (A_k - c_k)/(A_0 - 1) (k = 1..m)  so that V = F_n + (A_0-1) W,  W = 1 + 2 sum d_k cos(k theta);
       inv = 1/(A_0 - 1) as float (may be 0.0 for huge tau)."""
    n = m + 1
    den = A[0] - 1
    d = np.empty(m + 1)
    d[0] = 0.5
    for k in range(1, m + 1):
        d[k] = float((A[k] - Fraction(n - k, n)) / den)
    try:
        inv = float(1 / den)
    except OverflowError:
        inv = float('inf')
    return d, inv



# ----------------------------------------------------------------------------------------------
# fast exact evaluation: three-term recurrence in k.
# From w P'(w) (C + w + 1/w) = m (w - 1/w) P(w) for P = (C + w + 1/w)^m:
#     (m+k+1) g_{k+1} + C k g_k - (m-k+1) g_{k-1} = 0,     g_m = 1, g_{m+1} = 0.
# With C = p/q and Gt_k := q^(m-k) g_k(p/q) (integers):
#     Gt_{k-1} = ( (m+k+1) q^2 Gt_{k+1} + p k Gt_k ) / (m-k+1)      (exact division).
# ----------------------------------------------------------------------------------------------
def G_rec(m, p, q):
    """integers Gt_k = q^(m-k) g_k(p/q), k = 0..m"""
    Gt = [0] * (m + 2)
    Gt[m] = 1
    q2 = q * q
    for k in range(m, 0, -1):
        num = (m + k + 1) * q2 * Gt[k + 1] + p * k * Gt[k]
        quo, rem = divmod(num, m - k + 1)
        if rem:
            raise ArithmeticError("G_rec: inexact division")
        Gt[k - 1] = quo
    return Gt[:m + 1]


def _expm1_ratio(N, D):
    """float (N-D)/D for positive integers N >= D; returns (x, logratio) with x = inf on overflow"""
    try:
        x = (N - D) / D
    except OverflowError:
        x = float('inf')
    if x == float('inf'):
        return x, math.log(N) - math.log(D)
    return x, math.log1p(x)


def coeffs_fast(m, p1, p2, q):
    """Floating point coefficients for the grid search, from exact integers.
    C1 = p1/q > C2 = p2/q.  Returns (d, inv, logA0) with
       d[0] = 1/2,  d[k] = c_k (cosh L_k - 1)/(cosh(m tau) - 1)  (k >= 1),
       inv = 1/(cosh(m tau) - 1)   (0.0 if it underflows),  logA0 = log cosh(m tau),
    so that V/(cosh(m tau)-1) = inv * F_n(theta) + 2 sum_{k>=0} d_k cos(k theta).
    The differences g_k(C1) - g_k(C2) are formed exactly, so there is no cancellation for small tau."""
    n = m + 1
    G1 = G_rec(m, p1, q)
    G2 = G_rec(m, p2, q)
    x0, l0 = _expm1_ratio(p1 ** m, p2 ** m)          # e^{m tau} - 1,  m tau
    d = np.empty(m + 1)
    d[0] = 0.5
    if x0 < 1e150:
        h0 = x0 * x0 / (2.0 * (1.0 + x0))            # cosh(m tau) - 1
        inv = 1.0 / h0 if h0 > 0 else float('inf')
        logA0 = math.log1p(h0)
        for k in range(1, m + 1):
            xk, lk = _expm1_ratio(G1[k], G2[k])
            hk = xk * xk / (2.0 * (1.0 + xk))
            d[k] = (n - k) / n * hk / h0
    else:
        # huge tau: work with logarithms; cosh(L)-1 = e^L (1 + e^{-2L})/2 - 1
        logh0 = l0 - math.log(2.0)
        inv = math.exp(-logh0) if logh0 < 700 else 0.0
        logA0 = logh0
        for k in range(1, m + 1):
            xk, lk = _expm1_ratio(G1[k], G2[k])
            if lk > 30:
                d[k] = (n - k) / n * math.exp(lk - l0)
            else:
                hk = math.cosh(lk) - 1.0 if lk > 1e-3 else xk * xk / (2.0 * (1.0 + xk))
                d[k] = (n - k) / n * hk * math.exp(-logh0) if logh0 < 700 else 0.0
    return d, inv, logA0


def fejer(n, theta):
    """F_n(theta) = (1/n)(sin(n theta/2)/sin(theta/2))^2, numpy array"""
    theta = np.asarray(theta, dtype=float)
    s = np.sin(theta / 2)
    out = np.empty_like(theta)
    small = np.abs(s) < 1e-12
    out[small] = n
    out[~small] = (np.sin(n * theta[~small] / 2) / s[~small]) ** 2 / n
    return out


def V_mp(m, A, theta, dps=60):
    """High precision values from the exact coefficients: returns (V, V/A0, V/(A0-1)) as mp.mpf."""
    old = mp.mp.dps
    mp.mp.dps = dps
    try:
        th = mp.mpf(theta)
        A0 = mp.mpf(A[0].numerator) / mp.mpf(A[0].denominator)
        s = A0
        for k in range(1, m + 1):
            s += 2 * (mp.mpf(A[k].numerator) / mp.mpf(A[k].denominator)) * mp.cos(k * th)
        return s, s / A0, s / (A0 - 1)
    finally:
        mp.mp.dps = old


def V_direct_mp(m, C1, C2, theta, dps=60):
    """V straight from the definition with logarithms and hyperbolic cosines (independent of V_coeffs)."""
    old = mp.mp.dps
    mp.mp.dps = dps
    try:
        n = m + 1
        C1 = mp.mpf(C1.numerator) / C1.denominator if isinstance(C1, Fraction) else mp.mpf(C1)
        C2 = mp.mpf(C2.numerator) / C2.denominator if isinstance(C2, Fraction) else mp.mpf(C2)
        gam = gamma_table(m)

        def g(k, C):
            return mp.fsum(gam[k][l] * C ** (m - 2 * l - k) for l in range(len(gam[k])))
        tau = mp.log(C1 / C2)
        s = mp.cosh(m * tau)
        for k in range(1, m + 1):
            Lk = mp.log(g(k, C1) / g(k, C2))
            s += 2 * (1 - mp.mpf(k) / n) * mp.cosh(Lk) * mp.cos(k * mp.mpf(theta))
        return s
    finally:
        mp.mp.dps = old


# ----------------------------------------------------------------------------------------------
# the even solution g_e(C; nu) by its power series, in fixed point integer arithmetic
#   g_e = sum_s T_s,  T_s = prod_{i<s} ((m-2i)^2 - nu) * z^s/(2s)!,   z = C^2/4  (0 <= z <= 1)
#   C dg_e/dC = sum_s 2s T_s.
# The series converges for z < 1, and also at z = 1 (terms ~ s^(-m-3/2)).
# ----------------------------------------------------------------------------------------------
def _to_fixed(x, prec):
    """round a Fraction / int / float / mpf to an integer multiple of 2^-prec"""
    if isinstance(x, int):
        return x << prec
    if isinstance(x, Fraction):
        return (x.numerator << prec) // x.denominator
    if isinstance(x, float):
        f = Fraction(x)
        return (f.numerator << prec) // f.denominator
    # mpmath number: exact binary value sign * man * 2^exp
    sign, man, exp, _bc = mp.mpf(x)._mpf_
    man = int(man)
    if sign:
        man = -man
    exp = int(exp)
    return (man << (prec + exp)) if prec + exp >= 0 else (man >> (-(prec + exp)))


def ge_series(m, nu, z, prec=512, nder=0, tol_bits=None, smax=400000, info=None):
    """Even solution and its nu-derivatives.
    Returns a list [(g, h), (g_nu, h_nu), (g_nunu, h_nunu)][:nder+1] of pairs of Python ints scaled by 2^prec,
    where g = g_e(C;nu), h = C dg_e/dC.  nu, z may be int, Fraction, float or mpf (converted exactly/rounded
    to 2^-prec).  Truncation: after the last possible sign change, when all remaining terms (times 4 s^2)
    are below 2^-tol_bits."""
    if tol_bits is None:
        tol_bits = prec - 96
    NU = _to_fixed(nu, prec)
    Z = _to_fixed(z, prec)
    one = 1 << prec
    thr = 1 << (prec - tol_bits) if prec > tol_bits else 1
    T0 = one
    T1 = 0
    T2 = 0
    g0 = one
    h0 = 0
    g1 = h1 = g2 = h2 = 0
    # sign changes are possible while (m-2s)^2 - nu < 0, i.e. |m-2s| < sqrt(nu)
    kap2 = NU >> prec
    s = 0
    big = one
    while True:
        fac = (((m - 2 * s) ** 2) << prec) - NU
        den = (2 * s + 1) * (2 * s + 2)
        if nder >= 2:
            T2 = ((((T2 * fac) >> prec) - 2 * T1) * Z >> prec) // den
        if nder >= 1:
            T1 = ((((T1 * fac) >> prec) - T0) * Z >> prec) // den
        T0 = (((T0 * fac) >> prec) * Z >> prec) // den
        s += 1
        g0 += T0
        h0 += 2 * s * T0
        a0 = abs(T0)
        if a0 > big:
            big = a0
        if nder >= 1:
            g1 += T1
            h1 += 2 * s * T1
        if nder >= 2:
            g2 += T2
            h2 += 2 * s * T2
        if 2 * s > m and (2 * s - m) ** 2 > kap2 + 1 and s > m:
            mx = a0
            if nder >= 1:
                mx = max(mx, abs(T1))
            if nder >= 2:
                mx = max(mx, abs(T2))
            if mx * 4 * s * s < thr:
                break
        if s > smax:
            raise RuntimeError("ge_series: no convergence (m=%d, s=%d)" % (m, s))
    if info is not None:
        info['terms'] = s
        info['maxterm_bits'] = big.bit_length() - prec
    out = [(g0, h0)]
    if nder >= 1:
        out.append((g1, h1))
    if nder >= 2:
        out.append((g2, h2))
    return out


def be_float(m, nu, z, prec=384, tol_bits=120):
    """b_e(C;nu) = C g_e'/g_e as float (z = C^2/4); truncation error of the series below 2^-tol_bits"""
    (g, h), = ge_series(m, nu, z, prec=prec, nder=0, tol_bits=tol_bits)
    return _ratio(h, g)


def _ratio(a, b):
    """float(a/b) for big integers without overflow"""
    return float(Fraction(a, b))


def be_sigma_float(m, nu, z, prec=384, tol_bits=120):
    """returns (b_e, sigma) as floats, sigma = -(m^2-nu) d/dnu log b_e"""
    (g, h), (g1, h1) = ge_series(m, nu, z, prec=prec, nder=1, tol_bits=tol_bits)
    # b = h/g ; db/dnu = (h1 g - h g1)/g^2 ; d log b/dnu = h1/h - g1/g
    dlog = Fraction(h1, h) - Fraction(g1, g)
    nuf = Fraction(nu) if not isinstance(nu, Fraction) else nu
    return _ratio(h, g), float(-(m * m - nuf) * dlog)


def be_mp(m, nu, z, prec=512, nder=0, tol_bits=None):
    """mp.mpf values: nder=0 -> b ; nder=1 -> (b, db/dnu) ; nder=2 -> (b, db/dnu, d2b/dnu2); also returns g"""
    res = ge_series(m, nu, z, prec=prec, nder=nder, tol_bits=tol_bits)
    old = mp.mp.prec
    mp.mp.prec = prec
    try:
        sc = mp.mpf(2) ** (-prec)
        g = mp.mpf(res[0][0]) * sc
        h = mp.mpf(res[0][1]) * sc
        b = h / g
        if nder == 0:
            return b, g
        g1 = mp.mpf(res[1][0]) * sc
        h1 = mp.mpf(res[1][1]) * sc
        b1 = (h1 * g - h * g1) / g ** 2
        if nder == 1:
            return b, b1, g
        g2 = mp.mpf(res[2][0]) * sc
        h2 = mp.mpf(res[2][1]) * sc
        b2 = (h2 * g - h * g2) / g ** 2 - 2 * g1 * (h1 * g - h * g1) / g ** 3
        return b, b1, b2, g
    finally:
        mp.mp.prec = old


def ge_mp(m, nu, z, prec=512):
    """g_e(C;nu) as mp.mpf (precision prec bits)"""
    (g, h), = ge_series(m, nu, z, prec=prec, nder=0)
    old = mp.mp.prec
    mp.mp.prec = prec
    try:
        return mp.mpf(g) * mp.mpf(2) ** (-prec)
    finally:
        mp.mp.prec = old


def frac_to_mp(x):
    return mp.mpf(x.numerator) / mp.mpf(x.denominator)
