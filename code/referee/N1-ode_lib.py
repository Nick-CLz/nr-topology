#!/usr/bin/env python3
"""N1-ode, library: high-precision evaluation of b_e(C; nu) and of its first two derivatives in v = m^2 - nu.

Own implementation (not the provers').  Method:
  g_e(C; nu) = F(z) = 2F1(alpha, beta; 1/2; z), z = C^2/4, alpha + beta = -m, alpha*beta = v/4, so the
  coefficients of all series below are polynomial in v and Taylor jets in v (order 2) are carried exactly
  through the recurrences (no numerical differentiation).
    z <= 1/2 : series at z = 0, f_{i+1} = f_i (i^2 - m i + v/4) / ((i+1)(i+1/2)).
    z >  1/2 : F = A R(y) + B y^(m+1/2) S(y), y = 1 - z, with the two Frobenius solutions at z = 1
               r_{i+1} = r_i (i^2 - m i + v/4) / ((i+1)(i+1/2-m)),
               s_{i+1} = s_i (v/4 + (m+1/2+i)(i+1/2)) / ((i+1)(m+3/2+i)),
               and A, B (jets in v) from matching value and derivative at z = 1/2.
  b = dot g / g = 2 z F_z / F.

A jet is a triple (c0, c1, c2) = (value, d/dv, (1/2) d^2/dv^2).
"""
from mpmath import mp, mpf

# ------------------------------------------------------------------ jets of order 2


def jmul(a, b):
    return (a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[1] * b[1] + a[2] * b[0])


def jinv(a):
    i0 = 1 / a[0]
    i1 = -a[1] * i0 * i0
    i2 = -(a[2] * i0 + a[1] * i1) * i0
    return (i0, i1, i2)


def jdiv(a, b):
    return jmul(a, jinv(b))


def jadd(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def jsub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def jscale(c, a):
    return (c * a[0], c * a[1], c * a[2])


def work_dps(m, target=50):
    """working precision: target digits + allowance for the cancellation in the alternating parts of the series"""
    return int(target + 40 + 0.5 * m)


def _series(m, v, x, kind):
    """sum_{i>=0} c_i x^i, c_0 = 1, c_{i+1} = c_i (p_i + delta/4)/q_i  (delta = increment of v).
    Returns (S, D): jets of the sum and of x d/dx of the sum."""
    quarter = mpf(1) / 4
    half = mpf(1) / 2
    v4 = v / 4
    t0, t1, t2 = mpf(1), mpf(0), mpf(0)
    s0 = s1 = s2 = mpf(0)
    d0 = d1 = d2 = mpf(0)
    tol = mpf(10) ** (-mp.dps)
    i = 0
    hits = 0
    while True:
        s0 += t0
        s1 += t1
        s2 += t2
        if i:
            d0 += i * t0
            d1 += i * t1
            d2 += i * t2
        if kind == 0:            # F at z = 0
            p = i * i - m * i + v4
            q = (i + 1) * (i + half)
        elif kind == 1:          # R at y = 0
            p = i * i - m * i + v4
            q = (i + 1) * (i + half - m)
        else:                    # S at y = 0
            p = v4 + (m + half + i) * (i + half)
            q = (i + 1) * (m + 1 + half + i)
        f = x / q
        n0 = p * t0
        n1 = p * t1 + quarter * t0
        n2 = p * t2 + quarter * t1
        t0, t1, t2 = n0 * f, n1 * f, n2 * f
        i += 1
        # stop only in the regime of geometric decay (i > m, term ratio < 0.9; for i > m the ratio
        # p_i x / q_i is eventually decreasing or stays below x), and when every jet component of the
        # next term is negligible against both sums at the full working precision
        if i > m + 1 and abs(p * f) < 0.9:
            k = i + 1
            if (t0 == 0 or (abs(t0) * k <= tol * abs(d0) and abs(t0) * 10 <= tol * abs(s0))) and \
               (t1 == 0 or (abs(t1) * k <= tol * abs(d1) and abs(t1) * 10 <= tol * abs(s1))) and \
               (t2 == 0 or (abs(t2) * k <= tol * abs(d2) and abs(t2) * 10 <= tol * abs(s2))):
                hits += 1
                if hits >= 3:
                    break
            else:
                hits = 0
        if i > 400000:
            raise RuntimeError("series did not converge")
    return (s0, s1, s2), (d0, d1, d2)


_AB_cache = {}


def _connection(m, v):
    """jets of A, B with F = A R(y) + B y^(m+1/2) S(y)"""
    key = (m, v, mp.dps)
    if key in _AB_cache:
        return _AB_cache[key]
    half = mpf(1) / 2
    F, zF = _series(m, v, half, 0)                 # F(1/2), z F_z(1/2)
    Fz = jscale(2, zF)                             # F_z(1/2)
    R, yR = _series(m, v, half, 1)
    S, yS = _series(m, v, half, 2)
    Ry = jscale(2, yR)
    pw = half ** (m + half)                        # y^(m+1/2) at y = 1/2
    Sfull = jscale(pw, S)
    # d/dy [y^(m+1/2) S] = y^(m-1/2) [ (m+1/2) S + y S_y ]
    Sy = jscale(pw * 2, jadd(jscale(m + half, S), yS))
    # A R + B Sfull = F ;  A Ry + B Sy = -Fz
    det = jsub(jmul(R, Sy), jmul(Sfull, Ry))
    A = jdiv(jsub(jmul(F, Sy), jmul(Sfull, jscale(-1, Fz))), det)
    B = jdiv(jsub(jmul(R, jscale(-1, Fz)), jmul(F, Ry)), det)
    _AB_cache[key] = (A, B)
    return A, B


def F_and_zFz(m, v, z=None, y=None):
    """jets of F = g_e and of z F_z at z (give z, or y = 1 - z for points close to C = 2)."""
    if z is None:
        z = 1 - y
    if y is None:
        y = 1 - z
    half = mpf(1) / 2
    if z <= half:
        F, zF = _series(m, v, z, 0)
        return F, zF
    A, B = _connection(m, v)
    R, yR = _series(m, v, y, 1)
    S, yS = _series(m, v, y, 2)
    pw = y ** (m + half)
    Sfull = jscale(pw, S)
    ySy = jscale(pw, jadd(jscale(m + half, S), yS))      # y d/dy of y^(m+1/2) S
    F = jadd(jmul(A, R), jmul(B, Sfull))
    yFy = jadd(jmul(A, yR), jmul(B, ySy))
    # z F_z = -z F_y = -(z/y) y F_y
    zF = jscale(-z / y, yFy)
    return F, zF


def b_jet(m, v, z=None, y=None):
    """jet (b, b_v, b_vv/2) of b_e = 2 z F_z / F at z = C^2/4"""
    F, zF = F_and_zFz(m, v, z=z, y=y)
    return jscale(2, jdiv(zF, F)), F


def quantities(m, v, z=None, y=None):
    """all quantities of step 7 at (m, v, z): dict with b, eta, eps, eps_v, omega, zeta, sigma, F"""
    if z is None:
        z = 1 - y
    if y is None:
        y = 1 - z
    (b, b1, b2h), F = b_jet(m, v, z=z, y=y)
    b2 = 2 * b2h
    zeta = y / z
    out = dict(m=m, v=v, z=z, y=y, zeta=zeta, b=b, eta=b1, bvv=b2, F=F[0])
    if v != 0:
        eps = b / (v * b1) - 1
        eps_v = 1 / v - b / (v * v * b1) - b * b2 / (v * b1 * b1)
        out.update(eps=eps, eps_v=eps_v, omega=b * mp.sqrt(zeta / v), sigma=v * b1 / b)
    return out


def be_exact_poly(m, k, Cq):
    """exact b_e(C; k^2) = C g_k'/g_k for m-k even at a rational C (fractions)"""
    from fractions import Fraction
    from math import comb
    assert (m - k) % 2 == 0
    num = Fraction(0)
    den = Fraction(0)
    for j in range(0, m - k + 1, 2):
        c = comb(m, j) * comb(m - j, (m - j - k) // 2)
        den += c * Cq ** j
        num += j * c * Cq ** j
    return num / den
