# A2-squares: small exact helper library (referee pass on Step 3 of notes/PROOF-all-n.md).
# Everything is generic over the coefficient ring: Fraction, or an element of the field Q(X) (sympy.polys.fields),
# so the same code runs "for a rational lambda" and "symbolically in lambda".
# Objects are built from DEFINITIONS only (three term recurrences of Chebyshev and Gegenbauer polynomials);
# no hypergeometric identity is used to build a reference value.  Floats are rejected everywhere (function exact).
from fractions import Fraction as F


def one(x):
    """the unit of the ring of x (never a plain int: int/int would silently give a float)"""
    if isinstance(x, (int, F)):
        return F(1)
    return x.field.one


def zero(x):
    if isinstance(x, (int, F)):
        return F(0)
    return x.field.zero


def ring(x, v):
    """the rational number v as an element of the ring of x"""
    v = F(v)
    if isinstance(x, (int, F)):
        return v
    return x.field.one * v.numerator / v.denominator


def fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def rf(a, n):
    """rising factorial (a)_n, n >= 0"""
    r = one(a)
    for i in range(n):
        r = r * (a + i)
    return r


def binom(n, k):
    if k < 0 or k > n:
        return 0
    return fact(n) // (fact(k) * fact(n - k))


# polynomials = lists of coefficients, lowest degree first
def padd(a, b, c=1):
    n = max(len(a), len(b))
    r = [0] * n
    for i, v in enumerate(a):
        r[i] = r[i] + v
    for i, v in enumerate(b):
        r[i] = r[i] + v * c
    return r


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u == 0:
            continue
        for k, v in enumerate(b):
            if v == 0:
                continue
            r[i + k] = r[i + k] + u * v
    return r


def pad(a, n):
    a = list(a)
    while len(a) < n:
        a.append(0)
    for v in a[n:]:
        assert v == 0
    return a[:n]


def exact(a):
    for v in a:
        assert not isinstance(v, float), 'float contamination'


def peq(a, b):
    exact(a)
    exact(b)
    n = max(len(a), len(b))
    a = pad(a, n)
    b = pad(b, n)
    return all(x == y for x, y in zip(a, b))


_cheb = {}


def cos_k(k):
    """cos(k theta) as polynomial in t = sin^2(theta/2): T_k(1-2t), Chebyshev recurrence (integers)"""
    if k in _cheb:
        return _cheb[k]
    if k == 0:
        p = [1]
    elif k == 1:
        p = [1, -2]
    else:
        p = padd(pmul([2, -4], cos_k(k - 1)), cos_k(k - 2), -1)
    _cheb[k] = p
    return p


def even_x_to_t(p):
    """p(x) even polynomial in x (coefficients by powers of x) -> polynomial in t, x^2 = 1-t"""
    assert all(v == 0 for v in p[1::2])
    z = p[0::2]
    r = [0]
    q = [1]
    for c in z:
        r = padd(r, q, c)
        q = pmul(q, [1, -1])
    return r


def gegenbauer(i, mu):
    """C_i^{(mu)}(x), coefficients by powers of x, from  l C_l = 2x(l+mu-1) C_{l-1} - (l+2mu-2) C_{l-2}"""
    u, o = one(mu), zero(mu)
    a = [u]
    if i == 0:
        return a
    b = [o, 2 * mu]
    for l in range(2, i + 1):
        c = padd(pmul([0, 2 * (mu + l - 1)], b), a, -(2 * mu + l - 2))
        c = [(u * v) / l for v in c]
        a, b = b, c
    return b


def geg_sq_normalised(i, mu):
    """[C_i^{(mu)}(x)/C_i^{(mu)}(1)]^2 as polynomial in t=1-x^2 (both parities); second value C_i^{(mu)}(1)"""
    c = gegenbauer(i, mu)
    v1 = sum(c[1:], c[0]) * one(mu)
    sq = pmul(c, c)
    p = even_x_to_t(sq)
    w = one(mu) / (v1 * v1)
    r = [v * w for v in p]
    exact(r)
    return r, v1


def T_coeff(N, lam, k):
    k = abs(k)
    return rf(lam + 1, N - k) * rf(lam, N + k) / (fact(N - k) * fact(N + k))


def T_poly(N, lam):
    """T_N as polynomial in t, straight from the definition"""
    r = [zero(lam)]
    for k in range(N + 1):
        r = padd(r, cos_k(k), T_coeff(N, lam, k) * (1 if k == 0 else 2))
    exact(r)
    return pad(r, N + 1)


def g(N, lam, k):
    k = abs(k)
    return rf(lam, N - k) * rf(lam, N + k) / (fact(N - k) * fact(N + k))


def hyp_terms(num, den, smax):
    """terms of the hypergeometric series sum_s prod(num)_s/(prod(den)_s s!) at argument 1, s=0..smax,
    computed with full Pochhammer symbols; raises ZeroDivisionError if a denominator vanishes"""
    out = []
    for s in range(smax + 1):
        a = one(num[0])
        for u in num:
            a = a * rf(u, s)
        b = one(num[0])
        for u in den:
            b = b * rf(u, s)
        b = b * fact(s)
        out.append(a / b)
    exact(out)
    return out


def hyp1(num, den, smax):
    t = hyp_terms(num, den, smax)
    return sum(t[1:], t[0])


def kappa_by_elimination(N, lam):
    """solve T_N = sum kappa_i [C_i^{(mu)}(x)/C_i^{(mu)}(1)]^2 by back substitution in powers of t; no formula used"""
    mu = (lam + 1) / 2
    r = T_poly(N, lam)
    kap = [None] * (N + 1)
    for i in range(N, -1, -1):
        sq, _ = geg_sq_normalised(i, mu)
        kap[i] = r[i] / sq[i]
        r = padd(r, sq, -kap[i])
    exact(kap)
    assert all(v == 0 for v in r)
    return kap
