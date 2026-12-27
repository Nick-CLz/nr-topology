"""R01-monotone_lib.py -- helper routines for the referee checks of Section 6 (sec:monotone).

Own implementation, written from the formulas of the paper only:

    u(y;kappa)  = e^{(p-kappa)y} 2F1(-p, kappa-p; kappa+1; w),   w = e^{-2y}
    b(y;nu)     = d/dy log u(y;sqrt(nu)) = (p-kappa) - 2 E/F,
                  F = sum_l alpha_l w^l,  E = sum_l l alpha_l w^l  (= w dF/dw)
    chi(y;nu)   = p coth(y) - b(y;nu)

The nu-derivatives are obtained by truncated power series ("jets"):
  step 1: jets in delta = kappa - kappa0 of F and E (term recurrence of the Gauss series),
  step 2: jet of b in delta,
  step 3: composition with delta(eps) = sqrt(nu0+eps) - kappa0, which gives the Taylor
          coefficients t_j = (1/j!) d^j b / d nu^j at nu0 = kappa0^2.

Three arithmetic back ends: exact (fractions.Fraction, terminating series, i.e. integer p),
fixed point with Python integers (fast, any real p), and plain mpmath.
"""
from fractions import Fraction
import mpmath as mp


# --------------------------------------------------------------------------
# truncated power series over any field (lists of length J+1)
# --------------------------------------------------------------------------
def jet_mul(a, b):
    n = len(a)
    r = [a[0] * 0] * n
    for i in range(n):
        ai = a[i]
        if ai == 0:
            continue
        for k in range(n - i):
            r[i + k] = r[i + k] + ai * b[k]
    return r


def jet_div(a, b):
    """a / b, b[0] != 0."""
    n = len(a)
    q = []
    for i in range(n):
        s = a[i]
        for k in range(1, i + 1):
            s = s - b[k] * q[i - k]
        q.append(s / b[0])
    return q


def jet_compose(f, g):
    """f(g(eps)) for a jet f in delta and a jet g in eps with g[0] == 0 (Horner)."""
    n = len(f)
    r = [f[0] * 0] * n
    for i in range(n - 1, -1, -1):
        r = jet_mul(r, g)
        r[0] = r[0] + f[i]
    return r


def sqrt_shift_jet(kappa0, J, one):
    """delta(eps) = sqrt(kappa0^2 + eps) - kappa0 = kappa0 * sum_{i>=1} binom(1/2,i) (eps/kappa0^2)^i."""
    nu0 = kappa0 * kappa0
    g = [one * 0]
    c = one  # binom(1/2, i) / nu0^i
    for i in range(1, J + 1):
        # binom(1/2,i) = binom(1/2,i-1) * (1/2 - (i-1)) / i  =  binom(1/2,i-1) * (3-2i)/(2i)
        c = c * (3 - 2 * i) / (2 * i) / nu0
        g.append(kappa0 * c)
    return g


def b_jet_from_FE(F, E, p, kappa0, J, one):
    """jet of b in delta from the jets of F and E."""
    q = jet_div(E, F)
    b = [-2 * x for x in q]
    b[0] = b[0] + (p - kappa0)
    if J >= 1:
        b[1] = b[1] - one
    return b


def to_eps_jet(b_delta, kappa0, J, one):
    return jet_compose(b_delta, sqrt_shift_jet(kappa0, J, one))


# --------------------------------------------------------------------------
# back end 1: exact rational arithmetic, terminating series (p a nonnegative integer)
# --------------------------------------------------------------------------
def FE_exact(p, kappa0, w, J):
    """p: int >= 0, kappa0 > 0 and w: Fractions.  Jets (in delta) of F and E, exactly."""
    p = int(p)
    kappa0 = Fraction(kappa0)
    w = Fraction(w)
    T = [Fraction(1)] + [Fraction(0)] * J
    F = T[:]
    E = [Fraction(0)] * (J + 1)
    for l in range(1, p + 1):
        c1 = kappa0 + l - 1 - p
        c2 = kappa0 + l
        s = w * Fraction(l - 1 - p, l)
        new = [c1 * T[0]] + [c1 * T[i] + T[i - 1] for i in range(1, J + 1)]
        q = [new[0] / c2]
        for i in range(1, J + 1):
            q.append((new[i] - q[i - 1]) / c2)
        T = [s * x for x in q]
        for i in range(J + 1):
            F[i] += T[i]
            E[i] += l * T[i]
    return F, E


def b_taylor_exact(p, kappa0, w, J):
    """Taylor coefficients t_0..t_J of nu -> b(y;nu) at nu0 = kappa0^2 (exact Fractions)."""
    F, E = FE_exact(p, kappa0, w, J)
    one = Fraction(1)
    bd = b_jet_from_FE(F, E, Fraction(p), Fraction(kappa0), J, one)
    return to_eps_jet(bd, Fraction(kappa0), J, one)


# --------------------------------------------------------------------------
# back end 2: fixed point with Python integers (any real p >= 0, 0 < w < 1)
# --------------------------------------------------------------------------
def _fix(x, bits):
    """mpf -> integer with 'bits' fractional bits (rounded)."""
    return int(mp.floor(mp.ldexp(x, bits) + mp.mpf(1) / 2))


def FE_fixed(p, kappa0, w, J, bits, guard=64, lmax=5_000_000):
    """Jets in delta of F and E as integers scaled by 2^bits.  p, kappa0, w are mpf
    (mp.prec must be at least bits+20 when they are created).  Terms are added until
    l*max|T_l| is below 2^-(bits-guard) times (1-w)^2."""
    one = 1 << bits
    half = one >> 1
    P = _fix(p, bits)
    K = _fix(kappa0, bits)
    Wf = _fix(w, bits)
    T = [one] + [0] * J
    F = T[:]
    E = [0] * (J + 1)
    thr = ((one - Wf) * (one - Wf)) >> bits        # (1-w)^2
    thr = max(1, thr >> (bits - guard))             # (1-w)^2 * 2^guard ulps
    l = 0
    lmin = int(mp.ceil(p)) + 3
    rng = range(1, J + 1)
    while True:
        l += 1
        c1 = K + (l - 1) * one - P
        c2 = K + l * one
        s = (Wf * ((l - 1) * one - P) // l + half) >> bits
        n0 = (c1 * T[0] + half) >> bits
        q0 = ((n0 << bits) + (c2 >> 1)) // c2
        newT = [(s * q0 + half) >> bits]
        prev = T[0]
        qprev = q0
        for i in rng:
            ni = ((c1 * T[i] + half) >> bits) + prev
            prev = T[i]
            qi = (((ni - qprev) << bits) + (c2 >> 1)) // c2
            qprev = qi
            newT.append((s * qi + half) >> bits)
        T = newT
        mx = 0
        for i in range(J + 1):
            ti = T[i]
            F[i] += ti
            E[i] += l * ti
            a = ti if ti >= 0 else -ti
            if a > mx:
                mx = a
        if l >= lmin and mx * l < thr:
            break
        if l > lmax:
            raise RuntimeError("series did not converge")
    return F, E, l


def b_taylor_fixed(p, y, nu0, J, digits):
    """Taylor coefficients t_0..t_J of nu -> b(y;nu) at nu0>0, target ~digits significant digits
    of the series sums.  Returns (list of mpf, number of terms).  Sets mp.dps itself."""
    bits = int(digits * 3.3219281) + 96
    mp.mp.prec = bits + 40
    p = mp.mpf(p)
    y = mp.mpf(y)
    nu0 = mp.mpf(nu0)
    kappa0 = mp.sqrt(nu0)
    w = mp.exp(-2 * y)
    F, E, nterms = FE_fixed(p, kappa0, w, J, bits)
    Fm = [mp.ldexp(mp.mpf(x), -bits) for x in F]
    Em = [mp.ldexp(mp.mpf(x), -bits) for x in E]
    one = mp.mpf(1)
    bd = b_jet_from_FE(Fm, Em, p, kappa0, J, one)
    return to_eps_jet(bd, kappa0, J, one), nterms


# --------------------------------------------------------------------------
# back end 3: plain mpmath series (values only, no jets); used for u, psi, h_k
# --------------------------------------------------------------------------
def FE_mp(p, kappa, w):
    """F = 2F1(-p,kappa-p;kappa+1;w) and E = w dF/dw by direct summation (current mp.prec).
    kappa may be complex; 0 <= w < 1."""
    p = mp.mpf(p)
    T = mp.mpf(1)
    F = T
    E = mp.mpf(0)
    l = 0
    eps = mp.ldexp(1, -mp.mp.prec - 10) * (1 - w) ** 2
    lmin = int(mp.ceil(p)) + 3
    while True:
        l += 1
        T = T * w * (l - 1 - p) * (kappa + l - 1 - p) / (l * (kappa + l))
        F += T
        E += l * T
        if l >= lmin and abs(T) * l < eps * max(abs(F), mp.mpf(1)):
            break
        if l > 5_000_000:
            raise RuntimeError("series did not converge")
    return F, E


def u_mp(p, kappa, y):
    w = mp.exp(-2 * mp.mpf(y))
    F, _ = FE_mp(p, kappa, w)
    return mp.exp((mp.mpf(p) - kappa) * y) * F


def psi_mp(p, kappa, y):
    return u_mp(p, kappa, y) / mp.sinh(y) ** mp.mpf(p)


def b_mp(p, kappa, y):
    w = mp.exp(-2 * mp.mpf(y))
    F, E = FE_mp(p, kappa, w)
    return (mp.mpf(p) - kappa) - 2 * E / F


def chi_mp(p, kappa, y):
    return mp.mpf(p) * mp.coth(y) - b_mp(p, kappa, y)


def h_series(p, k, y):
    """h_k(y) for y>0 by (eq:hkseries); for y == 0 the Gamma formula of Lemma lem:hk."""
    p = mp.mpf(p)
    if y == 0:
        return mp.gamma(2 * p + 1) * mp.rgamma(p + k + 1) * mp.rgamma(p - k + 1)
    pref = mp.mpf(1)
    for i in range(k):
        pref = pref * (p - i) / (i + 1)        # (-1)^k (-p)_k / k!
    return pref * u_mp(p, mp.mpf(k), y)


def divided_differences(xs, fs):
    """Newton divided differences f[x0], f[x0,x1], ..., f[x0..xn]."""
    n = len(xs)
    col = list(fs)
    out = [col[0]]
    for j in range(1, n):
        col = [(col[i + 1] - col[i]) / (xs[i + j] - xs[i]) for i in range(n - j)]
        out.append(col[0])
    return out
