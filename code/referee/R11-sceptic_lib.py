"""Common helpers for the checks of referee R11-sceptic.

Everything here is written from the definitions in paper/main.tex only
(labels eq:hk, eq:u, eq:Q, eq:T, eq:calV, lem:even).  No other file of the
repository is imported.
"""
from fractions import Fraction
from math import comb, factorial

import mpmath as mp


# ----------------------------------------------------------------------------
# polynomials g_k (Section sec:negkernel):  g_k(C) = [w^k] (C + w + 1/w)^m
# ----------------------------------------------------------------------------
def gamma_kl(m, k, l):
    """gamma_{k,l} = m! / (l! (l+k)! (m-2l-k)!)"""
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))


def g_coeffs(m, k):
    """coefficients of g_k as a dict {degree: integer}"""
    return {m - 2 * l - k: gamma_kl(m, k, l) for l in range((m - k) // 2 + 1)}


def g_val(m, k, C):
    """g_k(C) and C*g_k'(C); C may be Fraction, int or mpf"""
    val = 0
    der = 0
    for d, c in g_coeffs(m, k).items():
        term = c * C ** d
        val += term
        der += d * term
    return val, der


def beta(m, k, C):
    """beta_k(C) = C g_k'(C) / g_k(C)"""
    val, der = g_val(m, k, C)
    return der / val


def beta_limit0(m, k):
    """limit of beta_k(C) as C -> 0"""
    return (m - k) % 2


# ----------------------------------------------------------------------------
# even / odd solutions of eq:odeC (Lemma lem:even) and their log-derivatives
# ----------------------------------------------------------------------------
def g_even(m, C, nu, terms=None):
    """g_e(C;nu) and C d/dC g_e, by the power series of Lemma lem:even(i)"""
    C = mp.mpf(C)
    nu = mp.mpf(nu)
    z = C * C / 4
    s = 0
    term = mp.mpf(1)
    val = mp.mpf(0)
    der = mp.mpf(0)
    tol = mp.mpf(10) ** (-mp.mp.dps - 5)
    while True:
        val += term
        der += 2 * s * term
        factor = ((m - 2 * s) ** 2 - nu) * z / ((2 * s + 1) * (2 * s + 2))
        term = term * factor
        s += 1
        if term == 0:
            break
        if s > 50 and abs(term) < tol * abs(val) and abs(factor) < 1:
            break
        if s > 200000:
            raise RuntimeError("series for g_e does not converge")
    return val, der


def g_odd(m, C, nu):
    """g_o(C;nu) and C d/dC g_o"""
    C = mp.mpf(C)
    nu = mp.mpf(nu)
    z = C * C / 4
    s = 0
    term = C
    val = mp.mpf(0)
    der = mp.mpf(0)
    tol = mp.mpf(10) ** (-mp.mp.dps - 5)
    while True:
        val += term
        der += (2 * s + 1) * term
        factor = ((m - 1 - 2 * s) ** 2 - nu) * z / ((2 * s + 2) * (2 * s + 3))
        term = term * factor
        s += 1
        if term == 0:
            break
        if s > 50 and abs(term) < tol * abs(val) and abs(factor) < 1:
            break
        if s > 200000:
            raise RuntimeError("series for g_o does not converge")
    return val, der


def b_even(m, C, nu):
    val, der = g_even(m, C, nu)
    return der / val


def b_odd(m, C, nu):
    val, der = g_odd(m, C, nu)
    return der / val


# ----------------------------------------------------------------------------
# the functions h_k, u, b of Sections sec:fourier and sec:monotone (real p)
# ----------------------------------------------------------------------------
def u_fun(p, y, kappa):
    """u(y;kappa) = e^{(p-kappa)y} 2F1(-p, kappa-p; kappa+1; e^{-2y})"""
    w = mp.e ** (-2 * y)
    return mp.e ** ((p - kappa) * y) * mp.hyp2f1(-p, kappa - p, kappa + 1, w)


def h_fun(p, k, y):
    """h_k(y) by the series eq:hkseries (y>0) or the closed form at y=0"""
    if y == 0:
        return mp.gamma(2 * p + 1) * mp.rgamma(p + k + 1) * mp.rgamma(p - k + 1)
    return (-1) ** k * mp.rf(-p, k) / mp.factorial(k) * u_fun(p, y, k)


def h_int(p, k, y):
    """h_k(y) by the integral eq:hk"""
    f = lambda psi: (2 * mp.cosh(y) - 2 * mp.cos(psi)) ** p * mp.cos(k * psi)
    return (-1) ** k * mp.quad(f, mp.linspace(0, 2 * mp.pi, 9)) / (2 * mp.pi)


def b_fun(p, y, nu):
    """b(y;nu) = d/dy log u(y; sqrt(nu))"""
    kappa = mp.sqrt(nu)
    w = mp.e ** (-2 * y)
    a, b_, c = -p, kappa - p, kappa + 1
    F = mp.hyp2f1(a, b_, c, w)
    dF = a * b_ / c * mp.hyp2f1(a + 1, b_ + 1, c + 1, w)
    return (p - kappa) - 2 * w * dF / F


def L_fun(p, y1, y2, nu):
    """L(nu) = log u(y1;sqrt nu) - log u(y2;sqrt nu)"""
    kappa = mp.sqrt(nu)
    return mp.log(u_fun(p, y1, kappa) / u_fun(p, y2, kappa))


# ----------------------------------------------------------------------------
# trigonometric sums
# ----------------------------------------------------------------------------
def fejer(n, theta):
    m = n - 1
    return 1 + 2 * sum((1 - mp.mpf(k) / n) * mp.cos(k * theta) for k in range(1, m + 1))


def divided_differences(xs, fs):
    """Newton divided differences f[x0], f[x0,x1], ..., f[x0..xN]"""
    n = len(xs)
    table = list(fs)
    out = [table[0]]
    for j in range(1, n):
        table = [(table[i + 1] - table[i]) / (xs[i + j] - xs[i]) for i in range(n - j)]
        out.append(table[0])
    return out


def Q_coeffs(m, j):
    """coefficients (k=0..m-j) of Q_j of eq:Q, n=m+1"""
    n = m + 1
    return [(n - k) * comb(m - k, j) * comb(m + k, j) for k in range(0, m - j + 1)]


def cos_poly(coeffs, theta):
    """c_0 + 2 sum_{k>=1} c_k cos(k theta)"""
    return coeffs[0] + 2 * sum(c * mp.cos(k * theta) for k, c in enumerate(coeffs) if k >= 1)


def load_lib_note():
    return "R11-sceptic_lib loaded"
