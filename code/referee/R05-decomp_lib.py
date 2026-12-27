#!/usr/bin/env python3
"""R05-decomp: common functions (own code, written from the definitions in paper/main.tex only).

Notation of Section 9 of the paper: n >= 3, m = n-1, c_k = 1-k/n,
  g_k(C)   = sum_l gamma_{k,l} C^{m-2l-k},  gamma_{k,l} = m!/(l!(l+k)!(m-2l-k)!)
  beta_k   = C g_k'/g_k
  g_e(C;nu) = sum_s z^s/(2s)! prod_{i<s}((m-2i)^2-nu),  z = C^2/4          (Lemma lem:even)
  b_e      = C d/dC log g_e
  tilde beta_k(C) = b_e(C;k^2) for 0<C<2,  beta_k(C) for C>=2             (Section sec:decomp)

Two independent evaluations of g_e are provided:
  ge_series : the power series of Lemma lem:even(i), summed directly;
  ge_hyp    : g_e = 2F1(-(m-kappa)/2, -(m+kappa)/2; 1/2; z), kappa = sqrt(nu)  (my identification), via mpmath.
"""
from math import factorial
import mpmath as mp


def set_dps(d):
    mp.mp.dps = d


def gamma_list(m, k):
    """[(exponent, gamma_{k,l})] of the polynomial g_k."""
    fm = factorial(m)
    return [(m - 2 * l - k, fm // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k)))
            for l in range((m - k) // 2 + 1)]


def gk_and_beta(m, k, C):
    """(g_k(C), beta_k(C)) for C > 0 (mp numbers)."""
    C = mp.mpf(C)
    g = mp.mpf(0)
    dg = mp.mpf(0)
    for e, co in gamma_list(m, k):
        t = co * C ** e
        g += t
        dg += e * t
    return g, dg / g


def gk_low(m, k):
    """lowest coefficient of g_k: g_k(0) if m-k even, g_k'(0) if m-k odd."""
    lst = gamma_list(m, k)
    e, co = lst[-1]
    assert e == (m - k) % 2
    return co


def ge_series(m, nu, C, rel=None, smax=200000):
    """(g_e, C d/dC g_e) by direct summation of the series of Lemma lem:even(i)."""
    C = mp.mpf(C)
    nu = mp.mpf(nu)
    z = C * C / 4
    if rel is None:
        rel = mp.mpf(10) ** (-(mp.mp.dps - 3))
    term = mp.mpf(1)
    tot = mp.mpf(1)
    dtot = mp.mpf(0)     # sum of 2 s * term  ( = C d/dC )
    s = 0
    while s < smax:
        term = term * z * ((m - 2 * s) ** 2 - nu) / ((2 * s + 1) * (2 * s + 2))
        s += 1
        tot += term
        dtot += 2 * s * term
        if term == 0:
            break
        if s > m + 2 and abs(2 * s * term) < rel * min(abs(tot), 1) * (1 - z):
            break
    return tot, dtot


def go_series(m, nu, C, rel=None, smax=200000):
    """g_o by direct summation of the series of Lemma lem:even(i); returns (g_o, C d/dC g_o)."""
    C = mp.mpf(C)
    nu = mp.mpf(nu)
    z = C * C / 4
    if rel is None:
        rel = mp.mpf(10) ** (-(mp.mp.dps - 3))
    term = mp.mpf(1)
    tot = mp.mpf(1)
    dtot = mp.mpf(1)     # sum of (2s+1) * term
    s = 0
    while s < smax:
        term = term * z * ((m - 1 - 2 * s) ** 2 - nu) / ((2 * s + 2) * (2 * s + 3))
        s += 1
        tot += term
        dtot += (2 * s + 1) * term
        if term == 0:
            break
        if s > m + 2 and abs((2 * s + 1) * term) < rel * min(abs(tot), 1) * (1 - z):
            break
    return C * tot, C * dtot


def ge_hyp(m, nu, C):
    """(g_e, C d/dC g_e) from the hypergeometric form; valid for 0 <= C <= 2 (z <= 1)."""
    C = mp.mpf(C)
    nu = mp.mpf(nu)
    kap = mp.sqrt(nu)
    a = -(m - kap) / 2
    b = -(m + kap) / 2
    z = C * C / 4
    g = mp.hyp2f1(a, b, mp.mpf(1) / 2, z)
    # d/dz 2F1(a,b;c;z) = (ab/c) 2F1(a+1,b+1;c+1;z),  ab/c = (m^2-nu)/2
    dgz = (m * m - nu) / 2 * mp.hyp2f1(a + 1, b + 1, mp.mpf(3) / 2, z)
    return g, 2 * z * dgz


def be_hyp(m, nu, C):
    g, dg = ge_hyp(m, nu, C)
    return dg / g


def be_at_2(m, nu):
    """limit of b_e(C;nu) as C -> 2- from Gauss's formula (my derivation): (m^2-nu)/(2m-1)."""
    return (mp.mpf(m) ** 2 - nu) / (2 * m - 1)


def tilde_beta(m, k, C):
    """interpolated exponent of Section sec:decomp."""
    C = mp.mpf(C)
    if C < 2:
        return be_hyp(m, k * k, C)
    return gk_and_beta(m, k, C)[1]


class Potentials(object):
    """For fixed n: log g_k(C) and P_k(C) = int^C tilde beta_k dC/C (normalised by P_k(0+) = 0)
    at given points C.  L_k = lg[C1]-lg[C2],  Lambda_k = P[C1]-P[C2]."""

    def __init__(self, n):
        self.n = n
        self.m = n - 1
        m = self.m
        self.c = [mp.mpf(n - k) / n for k in range(m + 1)]
        self.lg2 = []
        self.P2 = []
        for k in range(m + 1):
            self.lg2.append(mp.log(gk_and_beta(m, k, 2)[0]))
            self.P2.append(mp.log(ge_hyp(m, k * k, 2)[0]))

    def at(self, C):
        """returns (lg, P, beta, tbeta): lists over k = 0..m."""
        m = self.m
        C = mp.mpf(C)
        lg, P, be, tb = [], [], [], []
        for k in range(m + 1):
            g, b = gk_and_beta(m, k, C)
            lgk = mp.log(g)
            lg.append(lgk)
            be.append(b)
            if C < 2:
                ge, dge = ge_hyp(m, k * k, C)
                P.append(mp.log(ge))
                tb.append(dge / ge)
            elif C == 2:
                P.append(self.P2[k])
                tb.append(b)
            else:
                P.append(self.P2[k] + lgk - self.lg2[k])
                tb.append(b)
        return lg, P, be, tb


def fejer(n, theta):
    theta = mp.mpf(theta)
    s = mp.sin(theta / 2)
    if abs(s) < mp.mpf(10) ** (-mp.mp.dps // 2):
        return mp.mpf(n)
    return (mp.sin(n * theta / 2) / s) ** 2 / n
