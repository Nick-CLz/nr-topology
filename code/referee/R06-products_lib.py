#!/usr/bin/env python3
"""Referee R06-products: own implementation of the functions used in Section 9.5.

b_e(C; nu) = C d/dC log g_e(C; nu),   0 < C < 2,
g_e(C; nu) = sum_{s>=0} z^s/(2s)! prod_{i<s} ((m-2i)^2 - nu),  z = C^2/4
(Lemma lem:even(i) of the paper).

Two independent implementations:

  be_mp(m, C, nu)    directly from the series above, summed in fixed-point
                     arithmetic with Python integers (the working precision
                     covers the cancellation: g_e >= (1-z)^(m/2), terms up to
                     e^m/(1-z)); the nu-derivatives of order 1 and 2 are
                     obtained by termwise differentiation (jets).  Returns mpf
                     with about 30 correct digits.  C and nu may be Fractions.

  be_fast(m, C, nu)  numpy doubles, from the Euler-transformed series
                     g_e = (1-z)^(m+1/2) * sum_s z^s/(2s)! prod_{i<s}((m+1+2i)^2 - nu),
                     whose terms are positive for nu < (m+1)^2 (no cancellation in the sum).
                     b and its nu-derivatives are written as mean / covariances
                     with respect to the positive weights.

Also: beta_k(C) = C g_k'(C)/g_k(C) from the polynomials g_k (floats or exact).
"""
import math
from fractions import Fraction

import numpy as np
import mpmath as mp


# ----------------------------------------------------------------------------
# high-precision implementation from the series of Lemma lem:even(i)
# (fixed-point arithmetic with Python integers; results returned as mpf)
# ----------------------------------------------------------------------------
def _to_fraction(q):
    if isinstance(q, Fraction):
        return q
    if isinstance(q, int):
        return Fraction(q)
    if isinstance(q, float):
        return Fraction(q)            # exact value of the double
    if isinstance(q, mp.mpf):
        man, exp = int(q.man), int(q.exp)
        fr = Fraction(man) * (Fraction(2) ** exp)
        return -fr if q < 0 else fr
    raise TypeError(type(q))


def _series_fixed(m, C, nu, digits, want_jets=True):
    """Sum the series g_e = sum_s T_s z^s, T_s = prod_{i<s}((m-2i)^2-nu)/(2s)!,
    and h = sum_s s T_s z^s, together with the first two nu-derivatives, in
    fixed-point arithmetic with P bits.  Returns integers (g0,g1,g2,h0,h1,h2), P."""
    Cq = _to_fraction(C)
    nuq = _to_fraction(nu)
    zq = Cq * Cq / 4
    zf = float(zq)
    assert 0 < zf < 1
    # cancellation: the terms are as large as e^m/(1-z), while g_e >= (1-z)^(m/2)
    loss = m * 0.4343 + (m / 2.0 + 3) * (-math.log10(1 - zf)) + 6
    dig = digits + loss + 12
    P = int(dig * 3.3219281) + 8
    ONE = 1 << P
    Z = (zq.numerator * ONE) // zq.denominator
    NU = (nuq.numerator * ONE) // nuq.denominator
    nterms = int((dig + 6) * math.log(10) / (-math.log(zf))) + m + 20
    P0, P1, P2 = ONE, 0, 0
    g0, g1, g2 = ONE, 0, 0
    h0 = h1 = h2 = 0
    for s in range(nterms):
        c = (((m - 2 * s) ** 2) << P) - NU
        den = (2 * s + 1) * (2 * s + 2)
        if want_jets:
            P2 = ((((P2 * c) >> P) - 2 * P1) * Z >> P) // den
            P1 = ((((P1 * c) >> P) - P0) * Z >> P) // den
        P0 = (((P0 * c) >> P) * Z >> P) // den
        g0 += P0
        h0 += (s + 1) * P0
        if want_jets:
            g1 += P1
            g2 += P2
            h1 += (s + 1) * P1
            h2 += (s + 1) * P2
    return (g0, g1, g2, h0, h1, h2), P


def be_mp(m, C, nu, digits=30):
    """Return (b, b_nu, b_nunu) for b = b_e(C; nu) = 2 z d_z log g_e, as mpf with
    about `digits` correct digits, from the series of Lemma lem:even(i)."""
    (g0, g1, g2, h0, h1, h2), P = _series_fixed(m, C, nu, digits)
    old = mp.mp.prec
    mp.mp.prec = P + 20
    try:
        G0, G1, G2, H0, H1, H2 = [mp.mpf(q) for q in (g0, g1, g2, h0, h1, h2)]
        R0 = H0 / G0
        R1 = (H1 - R0 * G1) / G0
        R2 = (H2 - 2 * R1 * G1 - R0 * G2) / G0
        res = (2 * R0, 2 * R1, 2 * R2)
    finally:
        mp.mp.prec = old
    return tuple(+r for r in res)


def ge_mp(m, C, nu, digits=30):
    """g_e(C; nu) from the series of Lemma lem:even(i) (value only)."""
    (g0, _, _, _, _, _), P = _series_fixed(m, C, nu, digits, want_jets=False)
    old = mp.mp.prec
    mp.mp.prec = P + 20
    try:
        g = mp.mpf(g0) / (mp.mpf(1) * (1 << P))
    finally:
        mp.mp.prec = old
    return +g


# ----------------------------------------------------------------------------
# fast double implementation (Euler-transformed series, positive terms)
# ----------------------------------------------------------------------------
def be_fast(m, C, nu):
    """Return (b, b_nu, b_nunu) as floats, for 0 < C < 2 and nu < (m+1)^2."""
    z = C * C / 4.0
    assert 0.0 < z < 1.0
    N = int((m + 100) / (1.0 - z)) + 50
    i = np.arange(N, dtype=np.float64)
    c = (m + 1 + 2 * i) ** 2 - nu                 # positive
    inv = 1.0 / c
    logT = np.concatenate(([0.0], np.cumsum(np.log(c) - np.log((2 * i + 1) * (2 * i + 2)))))
    A1 = np.concatenate(([0.0], -np.cumsum(inv)))          # d/dnu log T_s
    S2 = np.concatenate(([0.0], np.cumsum(inv * inv)))     # -d/dnu A1
    s = np.arange(N + 1, dtype=np.float64)
    lw = logT + s * math.log(z)
    w = np.exp(lw - lw.max())
    W = w.sum()
    sbar = (w * s).sum() / W
    abar = (w * A1).sum() / W
    ds = s - sbar
    dA = A1 - abar
    cov1 = (w * ds * dA).sum() / W
    cov2 = (w * ds * (dA * dA - S2)).sum() / W
    b = 2.0 * (sbar - (m + 0.5) * z / (1.0 - z))
    return b, 2.0 * cov1, 2.0 * cov2


def sigma_pack(m, C, nu, fn=None):
    """Return dict with b, sigma = -(m^2-nu) d_nu log b, dsig = d_nu sigma,
    d = (m^2-nu) d_nu sigma, computed from (b, b_nu, b_nunu)."""
    if fn is None:
        fn = be_fast
    b, b1, b2 = fn(m, C, nu)
    v = m * m - nu
    sig = -v * b1 / b
    dsig = b1 / b - v * (b2 / b - (b1 / b) ** 2)
    return dict(b=b, b1=b1, b2=b2, sigma=sig, dsigma=dsig, d=v * dsig)


# ----------------------------------------------------------------------------
# the polynomials g_k and beta_k = C g_k'/g_k
# ----------------------------------------------------------------------------
def gamma_coeffs(m, k):
    """List of (exponent, coefficient) of g_k(C) = sum_l gamma_{k,l} C^(m-2l-k)."""
    out = []
    for l in range((m - k) // 2 + 1):
        g = math.factorial(m) // (math.factorial(l) * math.factorial(l + k) * math.factorial(m - 2 * l - k))
        out.append((m - 2 * l - k, g))
    return out


def beta_poly(m, k, C):
    """beta_k(C) = C g_k'(C)/g_k(C); exact if C is a Fraction, float otherwise."""
    co = gamma_coeffs(m, k)
    if isinstance(C, Fraction):
        num = sum(g * e * C ** e for e, g in co)
        den = sum(g * C ** e for e, g in co)
        return num / den
    if isinstance(C, mp.mpf):
        num = mp.fsum(g * e * C ** e for e, g in co)
        den = mp.fsum(g * C ** e for e, g in co)
        return num / den
    # floats: scale by the top power to avoid overflow
    e0 = co[0][0]
    num = sum(float(g) * e * C ** (e - e0) for e, g in co)
    den = sum(float(g) * C ** (e - e0) for e, g in co)
    return num / den


def beta_tilde_row(m, C, fn=None):
    """[tilde beta_k(C) for k = 0..m]: b_e(C; k^2) for C < 2, beta_k(C) for C >= 2."""
    if C >= 2:
        return [beta_poly(m, k, C) for k in range(m + 1)]
    if fn is None:
        fn = be_fast
    row = [fn(m, C, float(k * k))[0] for k in range(m)]
    row.append(0.0)     # b_e(C; m^2) = 0 exactly, since g_e(.; m^2) = 1
    return row
