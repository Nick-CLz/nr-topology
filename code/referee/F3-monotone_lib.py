#!/usr/bin/env python3
"""
Referee F3-monotone: small library used by the scripts F3-monotone_3*.py ... (own code,
written from the definitions in Section 6 of paper/main.tex only).

  u(y;kappa) = e^{(p-kappa) y} 2F1(-p, kappa-p; kappa+1; e^{-2y})
  psi = u / sinh^p y,   b = d/dy log u,   chi = p coth y - b

* direct summation for real or complex kappa (values and y-derivatives)
* truncated power series arithmetic and the Taylor coefficients of b(y;nu) and of
  log u(y;sqrt(nu)) in delta = nu - nu0, obtained WITHOUT numerical differentiation:
  the coefficients of the 2F1 are rational in kappa, so they are expanded in
  eps = kappa - kappa0 by the recursion
      a_l = a_{l-1} * z (l-1-p)/l * (kappa-p+l-1)/(kappa+l),
  and the result is composed with eps(delta) = sqrt(nu0+delta) - sqrt(nu0).
"""
from mpmath import mp, mpf, mpc, exp, sqrt, log, binomial, sinh, cosh


# ------------------------------------------------------------------ direct summation
def sums(p, kappa, z):
    """S0 = sum a_l z^l (= the 2F1), S1 = sum l a_l z^l, S2 = sum l^2 a_l z^l;
    kappa may be complex (Re kappa > -1)."""
    tol = mpf(10) ** (-(mp.dps + 8))
    a = kappa * 0 + 1
    S0 = a
    S1 = a * 0
    S2 = a * 0
    l = 0
    small = 0
    while True:
        l += 1
        a = a * ((l - 1 - p) * z / l) * (kappa - p + l - 1) / (kappa + l)
        if a == 0:
            break
        S0 += a
        S1 += l * a
        S2 += l * l * a
        if abs(a) * l * l < tol * abs(S0):
            small += 1
            if small > 6:
                break
        else:
            small = 0
        if l > 400000:
            raise RuntimeError("series too slow")
    return S0, S1, S2


def u3(p, kappa, y):
    """u, u', u''"""
    S0, S1, S2 = sums(p, kappa, exp(-2 * y))
    r = p - kappa
    e = exp(r * y)
    return e * S0, e * (r * S0 - 2 * S1), e * (r * r * S0 - 4 * r * S1 + 4 * S2)


def psi2(p, kappa, y):
    """psi, psi'"""
    u0, u1, _ = u3(p, kappa, y)
    s = sinh(y)
    ps = u0 / s ** p
    return ps, u1 / s ** p - p * cosh(y) / s * ps


def b_val(p, kappa, y):
    S0, S1, _ = sums(p, kappa, exp(-2 * y))
    return p - kappa - 2 * S1 / S0


def chi_val(p, kappa, y):
    return p * cosh(y) / sinh(y) - b_val(p, kappa, y)


# ------------------------------------------------------------------ truncated series
def smul(a, b, n):
    c = [mpf(0)] * (n + 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j in range(0, n + 1 - i):
            c[i + j] += ai * b[j]
    return c


def sinv(a, n):
    c = [mpf(0)] * (n + 1)
    c[0] = 1 / a[0]
    for k in range(1, n + 1):
        t = mpf(0)
        for i in range(1, k + 1):
            t += a[i] * c[k - i]
        c[k] = -t / a[0]
    return c


def scompose(a, e, n):
    """a(e(delta)) for a series e without constant term (Horner)"""
    res = [mpf(0)] * (n + 1)
    for coeff in reversed(a):
        res = smul(res, e, n)
        res[0] += coeff
    return res


def sexp(a, n):
    c = [mpf(0)] * (n + 1)
    c[0] = exp(a[0])
    for k in range(1, n + 1):
        t = mpf(0)
        for i in range(1, k + 1):
            t += i * a[i] * c[k - i]
        c[k] = t / k
    return c


def slog(a, n):
    c = [mpf(0)] * (n + 1)
    c[0] = log(a[0])
    for k in range(1, n + 1):
        t = k * a[k]
        for i in range(1, k):
            t -= i * c[i] * a[k - i]
        c[k] = t / (k * a[0])
    return c


def sums_eps(p, kappa0, y, n):
    """series in eps = kappa - kappa0 (order n) of D = sum_l a_l z^l and N = sum_l l a_l z^l"""
    z = exp(-2 * y)
    tol = mpf(10) ** (-(mp.dps + 10))
    a = [mpf(0)] * (n + 1)
    a[0] = mpf(1)
    D = list(a)
    Nn = [mpf(0)] * (n + 1)
    l = 0
    small = 0
    while True:
        l += 1
        f = (l - 1 - p) * z / l
        if f == 0:
            break
        c0 = kappa0 - p + l - 1          # multiply by (c0 + eps)
        new = [mpf(0)] * (n + 1)
        new[0] = c0 * a[0]
        for j in range(1, n + 1):
            new[j] = c0 * a[j] + a[j - 1]
        d0 = kappa0 + l                  # divide by (d0 + eps)
        q = [mpf(0)] * (n + 1)
        q[0] = new[0] / d0
        for j in range(1, n + 1):
            q[j] = (new[j] - q[j - 1]) / d0
        a = [f * qj for qj in q]
        m = mpf(0)
        for j in range(n + 1):
            D[j] += a[j]
            Nn[j] += l * a[j]
            m = max(m, abs(a[j]))
        if m * l < tol * abs(D[0]):
            small += 1
            if small > 8:
                break
        else:
            small = 0
        if l > 400000:
            raise RuntimeError("slow series")
    return D, Nn


def eps_of_delta(nu0, n):
    k0 = sqrt(nu0)
    e = [mpf(0)] * (n + 1)
    for j in range(1, n + 1):
        e[j] = k0 * binomial(mpf(1) / 2, j) / nu0 ** j
    return e


def b_taylor(p, nu0, y, n):
    """Taylor coefficients in delta = nu - nu0 of b(y;nu), order n"""
    k0 = sqrt(nu0)
    D, Nn = sums_eps(p, k0, y, n)
    quo = smul(Nn, sinv(D, n), n)
    b_eps = [-2 * qj for qj in quo]
    b_eps[0] += p - k0
    b_eps[1] += -1
    return scompose(b_eps, eps_of_delta(nu0, n), n)


def logu_taylor(p, nu0, y, n):
    """Taylor coefficients in delta of log u(y; sqrt(nu)), order n"""
    k0 = sqrt(nu0)
    D, _ = sums_eps(p, k0, y, n)
    lg = slog(D, n)
    lg[0] += (p - k0) * y
    lg[1] += -y
    return scompose(lg, eps_of_delta(nu0, n), n)


def normalised(coeffs, nu0):
    """(-1)^j c_j nu0^(j-1/2)/|binom(1/2,j)|, j>=1  (equals 1 for the model function -sqrt(nu))"""
    out = [None]
    for j in range(1, len(coeffs)):
        out.append((-1) ** j * coeffs[j] * nu0 ** j / (sqrt(nu0) * abs(binomial(mpf(1) / 2, j))))
    return out


def adaptive(fun, nu0, n, dps_list=(50, 130, 320, 800)):
    """Evaluate the Taylor coefficients fun(n) with increasing precision until every
    normalised coefficient is at least 10^15 times larger than the working accuracy.
    (The singular part of b at nu=0 has amplitude 4^p/psi(y;0)^2 ~ y^(2p), so for small y,
    small nu and large p the high coefficients are far below 50-digit resolution.)
    Returns (coefficients, digits used, resolved?)."""
    old = mp.dps
    try:
        for d in dps_list:
            mp.dps = d
            c = fun(n)
            nrm = normalised(c, nu0)
            floor_ = mpf(10) ** (-(d - 15))
            if all(abs(v) > floor_ for v in nrm[1:]):
                return c, d, True
        return c, d, False
    finally:
        mp.dps = old
