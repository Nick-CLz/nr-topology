"""
N3-slack_lib.py -- common functions for the verifier N3-slack (steps 2 and 3 of
notes/NEGATIVE-SHIFTS-handoff.md).  Written from scratch; nothing is imported from the provers' scripts.

Objects (m >= 1 integer, n = m+1, nu real, v = m^2 - nu):
  g_k(C)   = [w^k](C + w + 1/w)^m                      exact integer coefficients
  g_e, g_o = even / odd power series solution of (C^2-4) g'' + (1-2m) C g' + (m^2-nu) g = 0,
             a_{j+2} = a_j ((m-j)^2 - nu) / (4 (j+1)(j+2)),  g_e: a_0 = 1, a_1 = 0;  g_o: a_0 = 0, a_1 = 1
  b = C g'/g  (logarithmic derivative with respect to log C)

Evaluation of g_e, g_o for 0 < C <= 2 (z = C^2/4, u = 1 - z):
  z <= 1/2 : the power series itself (ratio of consecutive terms -> z);
  z >  1/2 : the connection formula at the regular singular point z = 1 (exponents 0 and m + 1/2)
             F(a,b;c;z) = G1 F(a,b;a+b-c+1;u) + G2 u^(c-a-b) F(c-a,c-b;c-a-b+1;u),
             G1 = Gamma(c)Gamma(c-a-b)/(Gamma(c-a)Gamma(c-b)),  G2 = Gamma(c)Gamma(a+b-c)/(Gamma(a)Gamma(b)).
The two branches are compared with each other and with mpmath.hyp2f1 in N3-slack_0_selftest.py.
All series are summed in integer fixed point arithmetic (G fractional bits); nu and C are exact Fractions.
"""
from fractions import Fraction
from math import factorial
import mpmath as mp

# ----------------------------------------------------------------------------- polynomials g_k

_GK = {}


def gk_coeffs(m, k):
    """{exponent: coefficient} of g_k(C) = [w^k](C + w + 1/w)^m  (multinomial coefficients)."""
    key = (m, k)
    if key not in _GK:
        co = {}
        for l in range((m - k) // 2 + 1):
            e = m - 2 * l - k
            co[e] = factorial(m) // (factorial(l) * factorial(l + k) * factorial(e))
        _GK[key] = co
    return _GK[key]


def gk_exact(m, k, C):
    """exact (g_k(C), C g_k'(C)) as Fractions, C a Fraction or an int."""
    C = Fraction(C)
    a, b = C.numerator, C.denominator
    deg = m - k
    N = 0
    DN = 0
    for e, co in gk_coeffs(m, k).items():
        t = co * a ** e * b ** (deg - e)
        N += t
        DN += e * t
    den = b ** deg
    return Fraction(N, den), Fraction(DN, den)


def beta_exact(m, k, C):
    g, dg = gk_exact(m, k, C)
    return dg / g


def mu(m, k):
    return Fraction(m * m - k * k, 2 * m - 1)


# ----------------------------------------------------------------------------- fixed point series


def _series(numf, denf, X, G):
    """sum_{l>=0} t_l,  t_0 = 1,  t_{l+1} = t_l * numf(l)/denf(l) * x   (x = X / 2^G, |x| < 1).
    Returns (S0, D1) in fixed point with G fractional bits:  S0 = sum t_l,  D1 = d S0/dx = sum l t_l / x.
    numf, denf: integer valued.  Rounding of every term is towards zero."""
    t = 1 << G
    S0 = t
    D1 = 0
    l = 0
    while True:
        n = numf(l)
        d = denf(l)
        if d < 0:
            n, d = -n, -d
        val = t * n
        s = val // d if val >= 0 else -((-val) // d)          # s = c_{l+1} x^l
        val = s * X
        t = (val >> G) if val >= 0 else -((-val) >> G)         # t = c_{l+1} x^{l+1}
        l += 1
        if s == 0:
            break
        S0 += t
        D1 += l * s
        if l > 200000:
            raise RuntimeError("series does not converge")
    return S0, D1


def _fix(C, G):
    C = Fraction(C)
    return (C.numerator << G) // C.denominator


def _tomp(val, G):
    return mp.ldexp(mp.mpf(val), -G)


_GAM = {}


def _conn(m, nu, which):
    """connection coefficients (G1, G2) at working precision for the even (which=0) or odd (which=1) solution."""
    key = (m, nu, which, mp.mp.prec)
    if key in _GAM:
        return _GAM[key]
    nuq = mp.mpf(nu.numerator) / nu.denominator
    kap = mp.sqrt(nuq) if nu >= 0 else mp.mpc(0, mp.sqrt(-nuq))
    if which == 0:
        a = -(m + kap) / 2
        b = -(m - kap) / 2
        c = mp.mpf(1) / 2
    else:
        a = (1 - m - kap) / 2
        b = (1 - m + kap) / 2
        c = mp.mpf(3) / 2
    G1 = mp.gamma(c) * mp.gamma(c - a - b) * mp.rgamma(c - a) * mp.rgamma(c - b)
    G2 = mp.gamma(c) * mp.gamma(a + b - c) * mp.rgamma(a) * mp.rgamma(b)
    G1 = mp.re(G1)
    G2 = mp.re(G2)
    _GAM[key] = (G1, G2)
    return G1, G2


def eo(m, nu, C, which, method="auto"):
    """(g, C g') at the current mp precision for the even (which=0) or odd (which=1) solution, 0 < C <= 2.
    nu and C are exact (Fraction / int).  method: 'auto', 'direct' (power series in C), 'conn' (connection formula)."""
    nu = Fraction(nu)
    C = Fraction(C)
    if not (0 < C <= 2):
        raise ValueError("C must be in (0,2]")
    nn, nd = nu.numerator, nu.denominator
    z = C * C / 4
    u = 1 - z
    prec = mp.mp.prec
    if method == "auto":
        method = "direct" if z <= Fraction(1, 2) else "conn"
    if method == "direct":
        # guard bits: the terms can be as large as about (1 + C/2 + ...)^m, i.e. a few bits per unit of m
        G = prec + 96 + 4 * m
        if which == 0:
            numf = lambda l: nd * (m - 2 * l) ** 2 - nn
            denf = lambda l: nd * (2 * l + 1) * (2 * l + 2)
        else:
            numf = lambda l: nd * (m - 1 - 2 * l) ** 2 - nn
            denf = lambda l: nd * (2 * l + 2) * (2 * l + 3)
        Z = _fix(z, G)
        S0, D1 = _series(numf, denf, Z, G)
        F = _tomp(S0, G)
        dF = _tomp(D1, G)                      # dF/dz
        zq = mp.mpf(z.numerator) / z.denominator
        if which == 0:
            g = F
            Cdg = 2 * zq * dF
        else:
            Cq = mp.mpf(C.numerator) / C.denominator
            g = Cq * F
            Cdg = g + Cq * 2 * zq * dF
        return g, Cdg
    # connection formula
    G1, G2 = _conn(m, nu, which)
    if u == 0:
        Pv, dP, Qv, dQ = mp.mpf(1), None, mp.mpf(1), mp.mpf(0)
        # P'(0) = first coefficient
        if which == 0:
            dP = mp.mpf(nd * m * m - nn) / (nd * 2 * (1 - 2 * m))
        else:
            dP = mp.mpf(nd * (m - 1) ** 2 - nn) / (nd * 2 * (1 - 2 * m))
        upow = mp.mpf(0)
        upow1 = mp.mpf(0)                       # u^(m-1/2), m >= 1
    else:
        G = prec + 96 + 6 * m
        U = _fix(u, G)
        if which == 0:
            numP = lambda l: nd * (m - 2 * l) ** 2 - nn
            numQ = lambda l: nd * (m + 1 + 2 * l) ** 2 - nn
        else:
            numP = lambda l: nd * (m - 1 - 2 * l) ** 2 - nn
            numQ = lambda l: nd * (m + 2 + 2 * l) ** 2 - nn
        denP = lambda l: nd * 2 * (2 * l + 1 - 2 * m) * (l + 1)
        denQ = lambda l: nd * 2 * (2 * m + 3 + 2 * l) * (l + 1)
        S0, D1 = _series(numP, denP, U, G)
        Pv, dP = _tomp(S0, G), _tomp(D1, G)
        if G2 != 0:
            S0, D1 = _series(numQ, denQ, U, G)
            Qv, dQ = _tomp(S0, G), _tomp(D1, G)
        else:
            Qv, dQ = mp.mpf(0), mp.mpf(0)
        uq = mp.mpf(u.numerator) / u.denominator
        upow1 = mp.power(uq, m - mp.mpf(1) / 2)
        upow = upow1 * uq
    uq = mp.mpf(u.numerator) / u.denominator
    F = G1 * Pv + G2 * upow * Qv
    dFdu = G1 * dP + G2 * (upow1 * (m + mp.mpf(1) / 2) * Qv + upow * dQ)
    CdF = -2 * (1 - uq) * dFdu                  # C d/dC = 2 z d/dz = -2 (1-u) d/du
    if which == 0:
        return F, CdF
    Cq = mp.mpf(C.numerator) / C.denominator
    g = Cq * F
    return g, g + Cq * CdF


def eo_safe(m, nu, C, which, digits=45, method="auto"):
    """eo() with an a posteriori control of rounding: the working precision is raised until two consecutive
    evaluations (precisions P and 1.5 P + 64 bits) agree to `digits` significant digits in g and in C g'
    (C g' = 0 is accepted only where it is exactly true: even solution, nu = m^2).  Returns (g, C g')."""
    saved = mp.mp.prec
    prec = int((digits + 25) * 3.33)
    prev = None
    tol = mp.mpf(10) ** (-digits)
    try:
        while True:
            mp.mp.prec = prec
            g, d = eo(m, nu, C, which, method)
            if prev is not None:
                ok_g = abs(g - prev[0]) <= tol * abs(g)
                # C g' is exactly 0 only for the even solution at nu = m^2 (g_e = 1); a computed 0 is not accepted otherwise
                true_zero = (which == 0 and Fraction(nu) == m * m)
                ok_d = (true_zero and d == 0 and prev[1] == 0) or (d != 0 and abs(d - prev[1]) <= tol * abs(d))
                if ok_g and ok_d:
                    return g, d
            prev = (g, d)
            prec = prec * 3 // 2 + 64
            if prec > 400000:
                raise RuntimeError("eo_safe: precision limit reached (m=%s nu=%s C=%s)" % (m, nu, C))
    finally:
        mp.mp.prec = saved


def wronskian(m, C):
    """(1 - C^2/4)^(m - 1/2) at the current precision (C exact)."""
    C = Fraction(C)
    u = 1 - C * C / 4
    return mp.power(mp.mpf(u.numerator) / u.denominator, m - mp.mpf(1) / 2)


def mpq(x):
    """Fraction -> mpf at the current precision."""
    x = Fraction(x)
    return mp.mpf(x.numerator) / x.denominator


def log_ratio(num, den):
    """log(num/den) for positive Fractions, by log1p of the exact difference."""
    r = Fraction(num) / Fraction(den) - 1
    return mp.log1p(mpq(r))
