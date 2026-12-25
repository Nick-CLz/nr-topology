"""Referee R3-nondeg-compact -- script 3: the closed parameter rectangle Q = [0,1] x [0,inf] of Theorem thm:compact.

PART X (EXACT, rational arithmetic in the cyclotomic field Q(omega) = Q[z]/Phi_n(z), n = 2..9).
   The real-linear map dx -> A dx + B conj(dx) has real rank = complex rank of [[A, B], [conj B, conj A]].
   A = dF/da, B = dF/d(abar) are obtained by sympy differentiation of the polynomial one-point summand (not from
   the differential formula of the paper), evaluated at the polygon x_j = R omega^j with rational R and rational
   parameters; the rank is computed by exact Gaussian elimination over Q(omega).  Expected: 2n-2, and
   A x* = 0, B conj(x*) = 0 (so the kernel is C x*).  Data:
     X1  the family F(.; kappa, delta), kappa = eps*delta, on the closed rectangle (corners, sides, interior):
         radius-1 polygon; by homogeneity this is the unit-sphere polygon with delta' = delta/n.
     X2  the chart G(.; eps, eta) at delta = infinity (eta = 0), near it, and at the corners (eps, eta) = (0,0), (1,0).
     X3  random polynomial profiles with nonnegative rational coefficients (general Lemma lem:nondeg), R in {1/2, 1, 3/2}.
     X4  negative control: g_k(t) = 1 - (k(n-k)/n)(t-1) (decreasing): rank must drop to n-1.
PART R (float64): scale-free nondegeneracy margin  min_k (1 - b_k b_{n-k} / (a_k a_{n-k}))  of Lemma lem:nondeg at the
   unit-sphere polygon over a grid of the closed rectangle (both charts), n = 2..40; and the smallest singular
   value of the row-normalised Jacobian for n = 2..9 at the four corners and on the sides.
PART Z (float64, evidence only): Newton/Levenberg-Marquardt search for zeros of the normalised system on the unit
   sphere from random starting points, for n = 3, 4, 5, with parameters on the three added sides, at the four
   corners, very close to the corners, and in the interior.  Every converged zero is classified as polygon / not
   polygon via its power sums.  (For these n the conjecture is known/claimed in the literature, so no non-polygon
   zero is expected anywhere; the point of the test is that the compactified family behaves as the paper says.)
   Positive control: for delta = -1/2 (outside the paper's range) the family has non-polygonal zeros, e.g.
   (1, i, 0)/sqrt(2) for n = 3, and the same search finds them.
Run time: about half a minute.
"""
import os
import sys
import random
from fractions import Fraction
from math import comb, factorial

import numpy as np
import sympy as sp
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))


def gamma(m, k, b):
    return factorial(m) // (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))


# ----------------------------------------------------------------------------------------------------------
# exact arithmetic in Q(omega)
# ----------------------------------------------------------------------------------------------------------
class Cyc:
    """Q(omega), omega = exp(2 pi i/n), realised as Q[z]/Phi_n(z).  Elements: lists of d = phi(n) Fractions."""

    def __init__(self, n):
        z = sp.symbols('z')
        self.n = n
        self.phi = [Fraction(int(c)) for c in reversed(sp.Poly(sp.cyclotomic_poly(n, z), z).all_coeffs())]
        assert self.phi[-1] == 1
        self.d = len(self.phi) - 1
        self.zero = [Fraction(0)] * self.d
        self.pw = []
        for p in range(n):
            c = [Fraction(0)] * (p + 1); c[p] = Fraction(1)
            self.pw.append(self.reduce(c))

    def reduce(self, c):
        c = list(c)
        while len(c) > self.d:
            lead = c.pop()
            deg = len(c)                       # degree of the removed term
            if lead != 0:
                for i in range(self.d):        # z^deg = -sum_i phi_i z^(deg-d+i)
                    c[deg - self.d + i] -= lead * self.phi[i]
        return c + [Fraction(0)] * (self.d - len(c))

    def omega(self, p):
        return self.pw[p % self.n]

    def add(self, a, b):
        return [x + y for x, y in zip(a, b)]

    def sub(self, a, b):
        return [x - y for x, y in zip(a, b)]

    def scal(self, q, a):
        return [q * x for x in a]

    def mul(self, a, b):
        c = [Fraction(0)] * (2 * self.d - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        c[i + j] += x * y
        return self.reduce(c)

    def is_zero(self, a):
        return not any(a)

    def inv(self, a):
        d = self.d
        # matrix of multiplication by a; solve M y = e_0 over Q
        cols = []
        for j in range(d):
            e = [Fraction(0)] * d; e[j] = Fraction(1)
            cols.append(self.mul(a, e))
        M = [[cols[j][i] for j in range(d)] + [Fraction(1 if i == 0 else 0)] for i in range(d)]
        for c in range(d):
            piv = next(i for i in range(c, d) if M[i][c] != 0)
            M[c], M[piv] = M[piv], M[c]
            pv = M[c][c]
            M[c] = [v / pv for v in M[c]]
            for i in range(d):
                if i != c and M[i][c] != 0:
                    f = M[i][c]
                    M[i] = [v - f * w for v, w in zip(M[i], M[c])]
        y = [M[i][d] for i in range(d)]
        one = self.mul(a, y)
        assert one[0] == 1 and not any(one[1:])
        return y

    def rank(self, M):
        M = [row[:] for row in M]
        rows, cols = len(M), len(M[0])
        r = 0
        for c in range(cols):
            piv = next((i for i in range(r, rows) if not self.is_zero(M[i][c])), None)
            if piv is None:
                continue
            M[r], M[piv] = M[piv], M[r]
            iv = self.inv(M[r][c])
            M[r] = [self.mul(iv, e) for e in M[r]]
            for i in range(rows):
                if i != r and not self.is_zero(M[i][c]):
                    f = M[i][c]
                    M[i] = [self.sub(e, self.mul(f, p)) for e, p in zip(M[i], M[r])]
            r += 1
            if r == rows:
                break
        return r


A_SYM, AB_SYM = sp.symbols('a abar')


def wirtinger_rows(K, n, R, profile_coeffs):
    """profile_coeffs[k-1] = list of Fractions c_i with g_k(t) = sum_i c_i t^i.
    Returns the exact complexified Jacobian (2m x 2n over Q(omega)) at x_j = R omega^j, and (A x*, B conj x*)."""
    m = n - 1
    Arows, Brows, Acrows, Bcrows = [], [], [], []
    kerA, kerB = [], []
    for k in range(1, n):
        cs = profile_coeffs[k - 1]
        phi = A_SYM ** k * sum(sp.Rational(c.numerator, c.denominator) * (A_SYM * AB_SYM) ** i for i, c in enumerate(cs))
        dA = sp.Poly(sp.expand(sp.diff(phi, A_SYM)), A_SYM, AB_SYM)
        dB = sp.Poly(sp.expand(sp.diff(phi, AB_SYM)), A_SYM, AB_SYM)

        def ev(poly, j, conj=False):
            val = K.zero
            for (p, q), c in poly.terms():
                c = Fraction(int(c.p), int(c.q)) * R ** (p + q)
                e = j * (p - q)
                val = K.add(val, K.scal(c, K.omega(-e if conj else e)))
            return val
        Arow = [ev(dA, j) for j in range(n)]
        Brow = [ev(dB, j) for j in range(n)]
        Arows.append(Arow); Brows.append(Brow)
        Acrows.append([ev(dA, j, conj=True) for j in range(n)])
        Bcrows.append([ev(dB, j, conj=True) for j in range(n)])
        # A x* and B conj(x*)
        sA = K.zero; sB = K.zero
        for j in range(n):
            sA = K.add(sA, K.mul(Arow[j], K.scal(R, K.omega(j))))
            sB = K.add(sB, K.mul(Brow[j], K.scal(R, K.omega(-j))))
        kerA.append(K.is_zero(sA)); kerB.append(K.is_zero(sB))
    M = [Arows[i] + Brows[i] for i in range(m)] + [Bcrows[i] + Acrows[i] for i in range(m)]
    return M, all(kerA) and all(kerB)


def poly_mul(p, q):
    r = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return r


def poly_pow(p, e):
    r = [Fraction(1)]
    for _ in range(e):
        r = poly_mul(r, p)
    return r


def poly_add(p, q):
    L = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(L)]


def profile_F(m, k, kappa, delta):
    """coefficients in t of g_k(t) = sum_b gamma kappa^b t^b (delta+t)^(m-2b-k)."""
    g = [Fraction(0)]
    for b in range((m - k) // 2 + 1):
        term = poly_mul([Fraction(0)] * b + [Fraction(gamma(m, k, b)) * kappa ** b], poly_pow([delta, Fraction(1)], m - 2 * b - k))
        g = poly_add(g, term)
    return g


def profile_G(m, k, eps, eta):
    g = [Fraction(0)]
    for b in range((m - k) // 2 + 1):
        term = poly_mul([Fraction(0)] * b + [Fraction(gamma(m, k, b)) * (eps * eta) ** b], poly_pow([Fraction(1), eta], m - 2 * b - k))
        g = poly_add(g, term)
    return g


def part_exact():
    print("== PART X: exact rank over Q(omega), n = 2..9 ==")
    rng = random.Random(11)
    Fr = Fraction
    all_ok = True
    for n in range(2, 10):
        m = n - 1
        K = Cyc(n)
        bad = []
        cnt = 0
        # X1: F-chart, kappa = eps*delta
        for eps in (Fr(0), Fr(1, 3), Fr(1)):
            for delta in (Fr(0), Fr(1, 50), Fr(1, 5), Fr(1), Fr(4), Fr(50)):
                prof = [profile_F(m, k, eps * delta, delta) for k in range(1, n)]
                M, ker = wirtinger_rows(K, n, Fr(1), prof)
                rk = K.rank(M); cnt += 1
                if rk != 2 * m or not ker:
                    bad.append(('F', eps, delta, rk, ker))
        # X2: G-chart
        for eps in (Fr(0), Fr(1, 2), Fr(1)):
            for eta in (Fr(0), Fr(1, 100), Fr(1, 7), Fr(1)):
                prof = [profile_G(m, k, eps, eta) for k in range(1, n)]
                M, ker = wirtinger_rows(K, n, Fr(1), prof)
                rk = K.rank(M); cnt += 1
                if rk != 2 * m or not ker:
                    bad.append(('G', eps, eta, rk, ker))
        # X3: random admissible polynomial profiles
        for R in (Fr(1, 2), Fr(1), Fr(3, 2)):
            for _ in range(2):
                prof = []
                for k in range(1, n):
                    deg = rng.randint(0, 4)
                    cs = [Fr(rng.randint(0, 5), rng.randint(1, 4)) for _ in range(deg + 1)]
                    if not any(cs):
                        cs[0] = Fr(1)
                    if rng.random() < 0.3:
                        cs[0] = Fr(0)              # profile vanishing at t = 0 (still positive on (0,inf))
                        if not any(cs):
                            cs = [Fr(0), Fr(1)]
                    prof.append(cs)
                M, ker = wirtinger_rows(K, n, R, prof)
                rk = K.rank(M); cnt += 1
                if rk != 2 * m or not ker:
                    bad.append(('rand', R, prof, rk, ker))
        # X4: negative control
        prof = [[Fr(1) + Fr(k * (n - k), n), -Fr(k * (n - k), n)] for k in range(1, n)]
        M, ker = wirtinger_rows(K, n, Fr(1), prof)
        rk_neg = K.rank(M)
        ok = (not bad) and rk_neg == m
        all_ok &= ok
        print(f"   n={n} (deg Phi_n = {K.d}): {cnt} admissible data sets, exact rank = {2 * m} = 2n-2 and kernel contains C x* "
              f"in {cnt - len(bad)}/{cnt};  negative control rank = {rk_neg} (predicted {m})  {'OK' if ok else 'FAIL ' + str(bad[:2])}")
    print("   RESULT PART X:", "exact rank 2n-2 in all admissible cases" if all_ok else "FAILURE")
    return all_ok


# ----------------------------------------------------------------------------------------------------------
# float: the family and its Jacobian
# ----------------------------------------------------------------------------------------------------------
def prof_vals(m, chart, p1, p2, t):
    """g_k(t), g_k'(t) for k = 1..m. chart 'F': (p1,p2) = (kappa, delta); chart 'G': (p1,p2) = (eps, eta)."""
    g = np.zeros(m + 1); dg = np.zeros(m + 1)
    for k in range(1, m + 1):
        for b in range((m - k) // 2 + 1):
            e = m - 2 * b - k
            if chart == 'F':
                c = gamma(m, k, b) * p1 ** b; base = p2 + t; dbase = 1.0
            else:
                c = gamma(m, k, b) * (p1 * p2) ** b; base = 1 + p2 * t; dbase = p2
            tb = t ** b
            g[k] += c * tb * base ** e
            dtb = b * t ** (b - 1) if b >= 1 else 0.0
            dbe = e * base ** (e - 1) * dbase if e >= 1 else 0.0
            dg[k] += c * (dtb * base ** e + tb * dbe)
    return g, dg


def margin(n, chart, p1, p2):
    """min_k (1 - b_k b_{n-k}/(a_k a_{n-k})) at the unit-sphere polygon (t = 1/n)."""
    m = n - 1; t = 1.0 / n
    g, dg = prof_vals(m, chart, p1, p2, t)
    k = np.arange(1, m + 1)
    a = k * g[1:] + t * dg[1:]; b = t * dg[1:]
    assert np.all(g[1:] > 0) and np.all(dg[1:] >= 0)
    return float(np.min(1 - b * b[::-1] / (a * a[::-1])))


def sys_val(avec, chart, p1, p2):
    n = len(avec); m = n - 1
    t = np.abs(avec) ** 2
    out = np.zeros(m, complex)
    for k in range(1, m + 1):
        s = np.zeros(n)
        for b in range((m - k) // 2 + 1):
            e = m - 2 * b - k
            if chart == 'F':
                s = s + gamma(m, k, b) * p1 ** b * t ** b * (p2 + t) ** e
            else:
                s = s + gamma(m, k, b) * (p1 * p2) ** b * t ** b * (1 + p2 * t) ** e
        out[k - 1] = (avec ** k * s).sum()
    return out


def jac_real(avec, chart, p1, p2):
    n = len(avec); m = n - 1
    J = np.zeros((2 * m, 2 * n))
    for j in range(n):
        t = abs(avec[j]) ** 2
        g, dg = prof_vals(m, chart, p1, p2, t)
        for k in range(1, m + 1):
            A = avec[j] ** (k - 1) * (k * g[k] + t * dg[k])
            B = avec[j] ** (k + 1) * dg[k]
            J[2 * (k - 1), 2 * j] = (A + B).real; J[2 * (k - 1) + 1, 2 * j] = (A + B).imag
            J[2 * (k - 1), 2 * j + 1] = (1j * (A - B)).real; J[2 * (k - 1) + 1, 2 * j + 1] = (1j * (A - B)).imag
    return J


def chart_of(eps, delta):
    """delta in [0, inf] (np.inf allowed) -> (chart, p1, p2)."""
    if delta <= 1.0:
        return 'F', eps * delta, delta
    eta = 0.0 if np.isinf(delta) else 1.0 / delta
    return 'G', eps, eta


def part_rectangle():
    print("== PART R: nondegeneracy margin on the closed rectangle (float64) ==")
    eps_grid = np.concatenate([[0.0], np.logspace(-8, 0, 33)])
    dl_grid = np.concatenate([[0.0], np.logspace(-8, 8, 65), [np.inf]])
    print("   min over (eps, delta) in a 34 x 67 grid of [0,1] x [0,inf] of  min_k (1 - b_k b_(n-k)/(a_k a_(n-k))):")
    line = []
    worst_all = 1.0
    for n in list(range(2, 13)) + [16, 20, 30, 40]:
        w = np.inf; arg = None
        for eps in eps_grid:
            for dl in dl_grid:
                ch, p1, p2 = chart_of(eps, dl)
                mg = margin(n, ch, p1, p2)
                if mg < w:
                    w, arg = mg, (eps, dl)
        worst_all = min(worst_all, w)
        line.append(f"n={n}: {w:.4f} at (eps,delta)=({arg[0]:.1e},{arg[1]:.1e})")
    for i in range(0, len(line), 3):
        print("     " + " | ".join(line[i:i + 3]))
    print(f"   smallest margin found: {worst_all:.4f} > 0  (the lemma only needs > 0 pointwise)")
    print("   smallest singular value / largest of the row-normalised Jacobian at the unit-sphere polygon:")
    ok = worst_all > 0
    for n in range(2, 10):
        omega = np.exp(2j * np.pi * np.arange(n) / n)
        a_star = omega / np.sqrt(n)
        vals = {}
        for name, (eps, dl) in {'(0,0)': (0.0, 0.0), '(1,0)': (1.0, 0.0), '(0,inf)': (0.0, np.inf), '(1,inf)': (1.0, np.inf),
                                '(0,1)': (0.0, 1.0), '(1,1)': (1.0, 1.0), '(.5,1e-3)': (0.5, 1e-3), '(.5,1e3)': (0.5, 1e3)}.items():
            ch, p1, p2 = chart_of(eps, dl)
            J = jac_real(a_star, ch, p1, p2)
            J = J / np.linalg.norm(J, axis=1, keepdims=True)
            sv = np.linalg.svd(J, compute_uv=False)
            vals[name] = sv[-1] / sv[0]
            # kernel check
            v1 = np.empty(2 * n); v1[0::2] = a_star.real; v1[1::2] = a_star.imag
            v2 = np.empty(2 * n); v2[0::2] = (1j * a_star).real; v2[1::2] = (1j * a_star).imag
            ok &= np.abs(J @ v1).max() < 1e-12 and np.abs(J @ v2).max() < 1e-12 and sv[-1] / sv[0] > 1e-3
        print(f"     n={n}: " + "  ".join(f"{k}:{v:.3f}" for k, v in vals.items()))
    print("   RESULT PART R:", "margin positive everywhere on the grid, including sides and corners" if ok else "FAILURE")
    return ok


# ----------------------------------------------------------------------------------------------------------
# float: zero search on the sphere
# ----------------------------------------------------------------------------------------------------------
def solve_from(a0, chart, p1, p2, gauge):
    n = len(a0); m = n - 1
    # row scales so that the residuals are O(1): value of the k-th profile at t = 1/n times n^(-k/2)
    g, _ = prof_vals(m, chart, p1, p2, 1.0 / n)
    sc = np.array([g[k] * n ** (-(k - 1) / 2) for k in range(1, m + 1)])

    def res(u):
        a = u[:n] + 1j * u[n:]
        F = sys_val(a, chart, p1, p2) / sc
        return np.concatenate([F.real, F.imag, [np.vdot(a, a).real - 1.0, np.vdot(gauge, a).imag]])

    u0 = np.concatenate([a0.real, a0.imag])
    sol = least_squares(res, u0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
    a = sol.x[:n] + 1j * sol.x[n:]
    return a, np.abs(res(sol.x)).max()


def is_polygon(a, tol=1e-6):
    n = len(a)
    ps = max(abs((a ** k).sum()) for k in range(1, n))
    return ps < tol


def part_zero_search():
    print("== PART Z: random-start zero search on the unit sphere (float64; evidence only) ==")
    rng = np.random.default_rng(5)
    tiny, huge = 1e-7, 1e7
    params = [('side delta=0 (S_inf), eps=0.4', 0.4, 0.0), ('side eps=0 (S_delta), delta=0.3', 0.0, 0.3),
              ('side eps=0 (S_delta), delta=4', 0.0, 4.0), ('side delta=inf (power sums), eps=0.6', 0.6, np.inf),
              ('corner (0,0)', 0.0, 0.0), ('corner (1,0)', 1.0, 0.0), ('corner (0,inf)', 0.0, np.inf), ('corner (1,inf)', 1.0, np.inf),
              ('near corner (0,0)', tiny, tiny), ('near corner (1,0)', 1.0, tiny), ('near corner (0,inf)', tiny, huge),
              ('near corner (1,inf)', 1.0, huge),
              ('interior H=0, delta=0.05', 1.0, 0.05), ('interior H=0, delta=1', 1.0, 1.0), ('interior H=0, delta=20', 1.0, 20.0),
              ('interior eps=0.5, delta=0.5', 0.5, 0.5), ('interior eps=0.1, delta=3', 0.1, 3.0), ('interior eps=0.9, delta=0.2', 0.9, 0.2)]
    total_conv = total_poly = 0
    nonpoly = []
    for n in (3, 4, 5):
        starts = 40 if n < 5 else 30
        conv_n = poly_n = 0
        for name, eps, dl in params:
            ch, p1, p2 = chart_of(eps, dl)
            for _ in range(starts):
                a0 = rng.normal(size=n) + 1j * rng.normal(size=n)
                if rng.random() < 0.25:                       # some starts with a point near the origin
                    a0[rng.integers(n)] *= 1e-3
                a0 /= np.linalg.norm(a0)
                gauge = rng.normal(size=n) + 1j * rng.normal(size=n)
                a, r = solve_from(a0, ch, p1, p2, gauge)
                if r < 1e-10 and abs(np.linalg.norm(a) - 1) < 1e-9:
                    conv_n += 1
                    if is_polygon(a):
                        poly_n += 1
                    else:
                        nonpoly.append((n, name, a, r))
        total_conv += conv_n; total_poly += poly_n
        print(f"   n={n}: {len(params)} parameter points x {starts} starts: converged zeros {conv_n}, of which regular n-gons {poly_n}")
    if nonpoly:
        print("   NON-POLYGON ZEROS FOUND (inspect!):")
        for n, name, a, r in nonpoly[:10]:
            print(f"     n={n} {name}: residual {r:.1e}, |a_j| = {np.round(np.abs(a), 6)}, max power sum {max(abs((a ** k).sum()) for k in range(1, n)):.2e}")
    ok = total_conv > 0 and total_conv == total_poly

    # Positive control (OUTSIDE the range of the paper: delta = -1/2 < 0, i.e. H + 1 < 0, where the profiles
    # (delta + t)^(m-k) change sign and Lemma lem:nondeg / Theorem thm:B do not apply).  There the family does have
    # non-polygonal zeros, e.g. n = 3: a = (1, i, 0)/sqrt(2)  (F_1 = 2 sum a_j (delta + |a_j|^2) = 0, F_2 = sum a_j^2 = 0).
    # The same search must find such zeros; this shows that the search and the classifier are able to detect them.
    a_ex = np.array([1, 1j, 0]) / np.sqrt(2)
    r_ex = np.abs(sys_val(a_ex, 'F', 0.0, -0.5)).max()
    pc_conv = pc_non = 0
    for n in (3, 4):
        for _ in range(40):
            a0 = rng.normal(size=n) + 1j * rng.normal(size=n)
            a0 /= np.linalg.norm(a0)
            gauge = rng.normal(size=n) + 1j * rng.normal(size=n)
            a, r = solve_from(a0, 'F', 0.15, -0.5, gauge)
            if r < 1e-10 and abs(np.linalg.norm(a) - 1) < 1e-9:
                pc_conv += 1
                if not is_polygon(a):
                    pc_non += 1
    print(f"   positive control (delta = -1/2, outside the paper's range): explicit zero (1,i,0)/sqrt2 has residual {r_ex:.1e} "
          f"and is not a polygon; search for n = 3, 4: {pc_conv} converged zeros, {pc_non} of them NON-polygonal")
    ok &= pc_non > 0 and r_ex < 1e-14 and not is_polygon(a_ex)
    print("   RESULT PART Z:", "every converged zero in the closed rectangle is a regular n-gon; the positive control "
          "finds non-polygonal zeros outside it" if ok else "see above")
    return ok


if __name__ == '__main__':
    okx = part_exact()
    okr = part_rectangle()
    okz = part_zero_search()
    sys.exit(0 if (okx and okr and okz) else 1)
