#!/usr/bin/env python3
"""S2-small-n_lib.py -- referee S2-small-n: own exact arithmetic for Proposition prop:small of paper/main.tex.

Written WITHOUT reading code/certify_convexity.py (independent construction).  Everything is exact
(Python integers / fractions.Fraction); nothing here is floating point.

Objects
  * the polynomials p_k are taken from the DEFINITION of h_k as the k-th Fourier coefficient of
    (2 cosh y + 2 cos psi)^m, i.e. the coefficient of z^k in (t + 1/t + z + 1/z)^m, t = e^y, obtained by m
    convolutions with the 4-point stencil (function laurent_table); the binomial formula of eq. (hk) is only
    used as an assertion;
  * bivariate integer polynomials are dense tables c[i][j] (coefficient of x^i y^j); products of polynomials
    with NONNEGATIVE coefficients are done by Kronecker substitution (one big-integer product), and are
    cross-checked against a naive product in the self test;
  * the numerators are N_j = Pplus_j - Pminus_j where, with B_k = p_k(X) p_k(X w^2),
    T_k = p_k(X w^2)^2 + w^(2(m-k)) p_k(X)^2 (so that cosh L_k = T_k / (2 w^(m-k) B_k)), and the conventions
    B_0 = 1, T_0 = w^(2m) + 1 (the term d_0 = cosh mD), B_{m+1} = 1, d_{m+1} = 0:
        Pplus_j  = (n-j+1) T_{j-1} B_j B_{j+1} + (n-j-1) w^2 T_{j+1} B_{j-1} B_j
        Pminus_j = 2 (n-j) w T_j B_{j-1} B_{j+1}
        M_j      = 2 n w^(m-j+1) B_{j-1} B_j B_{j+1}            (the denominator stated in the paper)
    The identity Delta_j = N_j / M_j is NOT assumed: it is tested against the definition of Delta_j in exact
    rational arithmetic (function delta_from_definition) by the scripts that use this library.
"""
from fractions import Fraction
from math import comb


# ----------------------------------------------------------------------------- p_k from the definition
def laurent_table(m):
    """Coefficients of (t + 1/t + z + 1/z)^m as a dict {(e_t, e_z): integer}."""
    cur = {(0, 0): 1}
    for _ in range(m):
        nxt = {}
        for (et, ez), c in cur.items():
            for dt, dz in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                key = (et + dt, ez + dz)
                nxt[key] = nxt.get(key, 0) + c
        cur = nxt
    return cur


def p_polys(m, check=True):
    """p[k][b] (k = 0..m, b = 0..m-k): h_k(y) = sum_b p[k][b] e^{(2b+k-m) y}, from the Laurent table."""
    tab = laurent_table(m)
    P = []
    for k in range(m + 1):
        row = [tab.get((2 * b + k - m, k), 0) for b in range(m - k + 1)]
        if check:
            # everything of z-degree k must sit on the exponents 2b+k-m, and agree with eq. (hk)
            tot = sum(c for (et, ez), c in tab.items() if ez == k)
            assert tot == sum(row), (m, k)
            assert row == [comb(m, b) * comb(m, b + k) for b in range(m - k + 1)], (m, k)
        P.append(row)
    return P


# ----------------------------------------------------------------------------- dense bivariate polynomials
class BP:
    """Dense bivariate polynomial with Python-integer coefficients: c[i][j] <-> x^i y^j."""
    __slots__ = ("c", "dx", "dy")

    def __init__(self, c):
        self.c = c
        self.dx = len(c) - 1
        self.dy = len(c[0]) - 1

    @staticmethod
    def const(v):
        return BP([[v]])

    @staticmethod
    def in_x(coeffs):
        return BP([[v] for v in coeffs])

    @staticmethod
    def in_y(coeffs):
        return BP([list(coeffs)])

    def nterms(self):
        return (self.dx + 1) * (self.dy + 1)

    def maxabs(self):
        return max(max(abs(v) for v in row) for row in self.c)

    def is_nonneg(self):
        return all(v >= 0 for row in self.c for v in row)

    def scale(self, s):
        return BP([[s * v for v in row] for row in self.c])

    def add(self, other, sign=1):
        dx = max(self.dx, other.dx)
        dy = max(self.dy, other.dy)
        out = [[0] * (dy + 1) for _ in range(dx + 1)]
        for i, row in enumerate(self.c):
            o = out[i]
            for j, v in enumerate(row):
                o[j] = v
        for i, row in enumerate(other.c):
            o = out[i]
            for j, v in enumerate(row):
                o[j] += sign * v
        return BP(out)

    def sub(self, other):
        return self.add(other, -1)

    def mul(self, other):
        return kron_mul(self, other)

    def evaluate(self, x, y):
        """Exact value at (x, y) (integers or Fractions), by Horner in both variables."""
        acc = 0
        for row in reversed(self.c):
            r = 0
            for v in reversed(row):
                r = r * y + v
            acc = acc * x + r
        return acc

    def equals(self, other):
        d = self.sub(other)
        return all(v == 0 for row in d.c for v in row)


def kron_mul(P, Q):
    """Product of two polynomials with NONNEGATIVE coefficients, by Kronecker substitution."""
    assert P.is_nonneg() and Q.is_nonneg(), "kron_mul needs nonnegative coefficients"
    dx = P.dx + Q.dx
    dy = P.dy + Q.dy
    R = dy + 1
    mp = P.maxabs()
    mq = Q.maxabs()
    if mp == 0 or mq == 0:
        return BP([[0] * R for _ in range(dx + 1)])
    # every coefficient of the product is a sum of at most min(#terms) products, each <= mp*mq
    bits = mp.bit_length() + mq.bit_length() + min(P.nterms(), Q.nterms()).bit_length() + 1
    sb = (bits + 7) // 8

    def pack(S):
        buf = bytearray((S.dx + 1) * R * sb)
        for i, row in enumerate(S.c):
            off = i * R * sb
            for j, v in enumerate(row):
                if v:
                    buf[off + j * sb: off + (j + 1) * sb] = v.to_bytes(sb, "little")
        return int.from_bytes(buf, "little")

    prod = pack(P) * pack(Q)
    total = (dx + 1) * R * sb
    raw = prod.to_bytes(total, "little")       # raises OverflowError if the slot bound were wrong
    out = []
    for i in range(dx + 1):
        base = i * R * sb
        out.append([int.from_bytes(raw[base + j * sb: base + (j + 1) * sb], "little") for j in range(R)])
    return BP(out)


def naive_mul(P, Q):
    """Schoolbook product (any signs); used only to test kron_mul."""
    out = [[0] * (P.dy + Q.dy + 1) for _ in range(P.dx + Q.dx + 1)]
    for i1, r1 in enumerate(P.c):
        for j1, v1 in enumerate(r1):
            if v1 == 0:
                continue
            for i2, r2 in enumerate(Q.c):
                o = out[i1 + i2]
                for j2, v2 in enumerate(r2):
                    o[j1 + j2] += v1 * v2
    return BP(out)


# ----------------------------------------------------------------------------- building blocks
def blocks_original(n):
    """A_k = p_k(X), Q_k = p_k(X w^2) as polynomials in (x, y) = (X, w); and the monomial maker for w^e."""
    m = n - 1
    p = p_polys(m)
    A, Q = {}, {}
    for k in range(1, m + 1):
        A[k] = BP.in_x(p[k])
        d = m - k
        tab = [[0] * (2 * d + 1) for _ in range(d + 1)]
        for i, v in enumerate(p[k]):
            tab[i][2 * i] = v
        Q[k] = BP(tab)

    def wpow(e):
        return BP.in_y([0] * e + [1])
    return A, Q, wpow


def blocks_shifted(n, X0):
    """The same blocks after X = X0 + a, w = 1 + b, as polynomials in (x, y) = (a, b), by binomial expansion."""
    m = n - 1
    p = p_polys(m)
    A, Q = {}, {}
    for k in range(1, m + 1):
        d = m - k
        # p_k(X0 + a) = sum_s a^s sum_{i>=s} p_k[i] C(i,s) X0^(i-s)
        acoef = [sum(p[k][i] * comb(i, s) * X0 ** (i - s) for i in range(s, d + 1)) for s in range(d + 1)]
        A[k] = BP.in_x(acoef)
        # p_k((X0+a)(1+b)^2) = sum_i p_k[i] (X0+a)^i (1+b)^(2i)
        tab = [[0] * (2 * d + 1) for _ in range(d + 1)]
        for i, v in enumerate(p[k]):
            for s in range(i + 1):
                cs = v * comb(i, s) * X0 ** (i - s)
                row = tab[s]
                for t in range(2 * i + 1):
                    row[t] += cs * comb(2 * i, t)
        Q[k] = BP(tab)

    def wpow(e):
        return BP.in_y([comb(e, t) for t in range(e + 1)])
    return A, Q, wpow


def numerator_parts(n, A, Q, wpow, js=None):
    """Return {j: (Pplus_j, Pminus_j)} for j in js (default 1..m), from the blocks (see module docstring)."""
    m = n - 1
    one = BP.const(1)
    B = {0: one, m + 1: one}
    T = {0: wpow(2 * m).add(one), m + 1: BP.const(0)}
    for k in range(1, m + 1):
        B[k] = A[k].mul(Q[k])
        T[k] = Q[k].mul(Q[k]).add(wpow(2 * (m - k)).mul(A[k].mul(A[k])))
    out = {}
    for j in (js if js is not None else range(1, m + 1)):
        t1 = T[j - 1].mul(B[j].mul(B[j + 1])).scale(n - j + 1)
        if n - j - 1 > 0:
            t3 = wpow(2).mul(T[j + 1]).mul(B[j - 1].mul(B[j])).scale(n - j - 1)
            pplus = t1.add(t3)
        else:
            pplus = t1
        pminus = wpow(1).mul(T[j]).mul(B[j - 1].mul(B[j + 1])).scale(2 * (n - j))
        out[j] = (pplus, pminus)
    return out, B


def denominators(n, B, wpow):
    """M_j = 2 n w^(m-j+1) B_{j-1} B_j B_{j+1} (paper's denominator), j = 1..m."""
    m = n - 1
    return {j: wpow(m - j + 1).mul(B[j - 1].mul(B[j].mul(B[j + 1]))).scale(2 * n) for j in range(1, m + 1)}


def taylor_shift(N, X0):
    """Coefficient table of N(X0 + a, 1 + b) from the table of N(X, w) (signed integers allowed)."""
    dx, dy = N.dx, N.dy
    c = [row[:] for row in N.c]
    # shift in the first variable (synthetic division, column by column)
    if X0 != 0:
        for j in range(dy + 1):
            col = [c[i][j] for i in range(dx + 1)]
            for i in range(dx):
                for l in range(dx - 1, i - 1, -1):
                    col[l] += X0 * col[l + 1]
            for i in range(dx + 1):
                c[i][j] = col[i]
    # shift in the second variable by 1
    for i in range(dx + 1):
        row = c[i]
        for j in range(dy):
            for l in range(dy - 1, j - 1, -1):
                row[l] += row[l + 1]
    return BP(c)


# ----------------------------------------------------------------------------- the definition of Delta_j
def h_values(m, t):
    """[h_0(y), ..., h_m(y)] at e^y = t (Fraction), straight from the Laurent table (definition (hk))."""
    tab = laurent_table(m)
    vals = [Fraction(0)] * (m + 1)
    for (et, ez), c in tab.items():
        if 0 <= ez <= m:
            vals[ez] += c * Fraction(t) ** et
    return vals


def delta_from_definition(n, u, w):
    """Exact [Delta_1, ..., Delta_n, Delta_{n+1}] for e^{y_2} = u, e^D = w (Fractions; X = u^2), from the
    definitions of the paper: d_0 = cosh(mD), d_k = c_k cosh(log(h_k(y_1)/h_k(y_2))), d_k = 0 for k >= n."""
    m = n - 1
    u = Fraction(u)
    w = Fraction(w)
    h2 = h_values(m, u)
    h1 = h_values(m, u * w)
    d = [(w ** m + w ** (-m)) / 2]
    for k in range(1, m + 1):
        r = h1[k] / h2[k]
        d.append(Fraction(n - k, n) * (r + 1 / r) / 2)
    d += [Fraction(0)] * 3
    return [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 2)]


def summarize_shifted(S):
    """Statistics of a shifted numerator table S (BP, signed): returns a dict."""
    neg = 0
    zero = 0
    pos = 0
    minv = None
    minpos = None
    for row in S.c:
        for v in row:
            if v < 0:
                neg += 1
            elif v == 0:
                zero += 1
            else:
                pos += 1
                if minpos is None or v < minpos:
                    minpos = v
            if minv is None or v < minv:
                minv = v
    pure_b = [(t, v) for t, v in enumerate(S.c[0]) if v != 0]
    return dict(dx=S.dx, dy=S.dy, neg=neg, zero=zero, pos=pos, minv=minv, minpos=minpos, pure_b=pure_b)
