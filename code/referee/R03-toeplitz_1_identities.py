#!/usr/bin/env python3
"""R03-toeplitz, part 1: the identities of Sections 9, 9.1 and 9.2 that the text uses.

Everything here is EXACT (rational / integer / computer algebra) unless a block is
explicitly marked NUMERICAL.  No file of the repository is read.
Numbering used below: Theorem 9.1 = thm:kernelneg, Proposition 9.2 = prop:negative,
Lemma 9.3 = lem:KC, Lemma 7.2 = lem:stieltjes, Theorem 1.2 = thm:cosine.

Blocks
  A  g_k(C) = coefficient of w^k in (C+w+1/w)^m          (multinomial formula for gamma_{k,l})
  B  Fourier coefficient of (H+|e^{it}-x|^2)^m for symbolic real H; f_k(r)/r^m = g_k(C(r))
  C  the counterexamples of Proposition 9.2(i): n = 3..10, several H < -1
  D  d log C / d log r, the two brackets of the case n <= 4
  E  beta_k(2) = (m^2-k^2)/(2m-1); limits of beta_k at C -> 0; monotonicity of beta_k (sampled)
  F  the expansion of calV into F_n + sum_i ... P^{2i}: term by term (exact) and NUMERICAL
     (30 digits), with all terms of the series positive; n up to 29
  G  NUMERICAL: Fourier coefficients of pi cosh(sqrt s (pi-theta))/(sqrt s sinh(pi sqrt s))
  H  NUMERICAL: beta_k(2 cosh y) = coth(y) b(y;k^2) with u = e^{(p-k)y} 2F1(-p,k-p;k+1;e^{-2y})
  I  NUMERICAL: the Stieltjes representation of Lemma 7.2 as it is used in Lemma 9.3
  J  NUMERICAL: the cosine sums of (m^2-k^2)^{2i} (Theorem 1.2 for the polynomials (m^2-nu)^{2i})
  K  the remark of Section 9.1: for C < 2 the beta_k(C) are not the values at k^2 of a function
     whose derivatives alternate in sign (sign of divided differences, sample points)
"""
import os
import random
import sys
from fractions import Fraction as Fr
from math import comb, factorial

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one core only (shared machine)
import numpy as np
import sympy as sp
import mpmath as mp

OK = True


def check(name, cond):
    global OK
    print(("  ok   " if cond else "  FAIL ") + name)
    if not cond:
        OK = False


def gam(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))


def g_poly(m, k):
    # coefficients of g_k as dict exponent -> integer, from the gamma formula of the paper
    return {m - 2 * l - k: gam(m, k, l) for l in range((m - k) // 2 + 1)}


def g_val(m, k, C):
    return sum(c * C ** e for e, c in g_poly(m, k).items())


def gp_val(m, k, C):
    # C * g_k'(C)
    return sum(c * e * C ** e for e, c in g_poly(m, k).items())


def beta(m, k, C):
    return Fr(gp_val(m, k, C), 1) / g_val(m, k, C)


# ---------------------------------------------------------------- A
print("A. g_k(C) is the coefficient of w^k in (C+w+1/w)^m, n = 3..14")
C, w = sp.symbols('C w')
good = True
for n in range(3, 15):
    m = n - 1
    P = sp.Poly(sp.expand((C * w + w ** 2 + 1) ** m), w)          # = w^m (C+w+1/w)^m
    for k in range(0, m + 1):
        coeff = sp.expand(P.coeff_monomial(w ** (m + k)))
        mine = sum(c * C ** e for e, c in g_poly(m, k).items())
        if sp.expand(coeff - mine) != 0:
            good = False
        if sp.expand(P.coeff_monomial(w ** (m - k)) - coeff) != 0:   # symmetric in k -> -k
            good = False
check("gamma_{k,l} = m!/(l!(l+k)!(m-2l-k)!) reproduces the coefficients", good)
check("g_m = 1", all(g_poly(n - 1, n - 1) == {0: 1} for n in range(3, 40)))
good = all(g_poly(n - 1, 0)[n - 1] == 1 and g_poly(n - 1, 0)[n - 3] == (n - 1) * (n - 2) for n in range(3, 40))
check("g_0 contains C^m and m(m-1)C^(m-2)", good)

# ---------------------------------------------------------------- B
print("B. Fourier coefficients for symbolic real H, n = 3..9")
H, r, z = sp.symbols('H r z')
good1 = good2 = True
for n in range(3, 10):
    m = n - 1
    # x = r (theta_j = 0), z = e^{i theta}:  H+|z-x|^2 = H+1+r^2 - r(z+1/z)
    expr = sp.expand(z ** m * (H + 1 + r ** 2 - r * (z + 1 / z)) ** m)
    P = sp.Poly(expr, z)
    for k in range(1, m + 1):
        coeff = P.coeff_monomial(z ** (m - k))                     # coefficient of z^{-k}
        fk = sum(gam(m, k, l) * r ** (2 * l + k) * (H + 1 + r ** 2) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
        if sp.expand(coeff - (-1) ** k * fk) != 0:
            good1 = False
        Cr = (H + 1 + r ** 2) / r
        gk = sum(c * Cr ** e for e, c in g_poly(m, k).items())
        if sp.simplify(fk / r ** m - gk) != 0:
            good2 = False
check("coefficient of e^{-ik theta} is (-1)^k f_k(r) (polynomial identity in H, r)", good1)
check("f_k(r)/r^m = g_k((H+1+r^2)/r)", good2)

# ---------------------------------------------------------------- C
print("C. counterexamples of Proposition 9.2(i)")
zz = sp.symbols('zz')
good = True
for n in range(3, 11):
    for Hval in (sp.Rational(-3, 2), sp.Integer(-2), sp.Rational(-11, 10), sp.Integer(-5)):
        R = sp.sqrt(-1 - Hval)
        om = [sp.exp(2 * sp.pi * sp.I * j / n) for j in range(n)]
        if n % 2 == 0:
            # n/2 equal pairs: x_1 with multiplicity n/2 and -x_1 with multiplicity n/2
            us = [sp.Integer(1)] * (n // 2) + [sp.Integer(-1)] * (n // 2)
        else:
            us = [-om[0]] + om[1:]
        # the general formula H+|z-x|^2 = H+1+R^2 - (z conj(x) + conj(z) x), not its simplified form
        tot = sum((Hval + 1 + R ** 2 - R * (zz * sp.conjugate(u) + u / zz)) ** (n - 1) for u in us)
        P = sp.Poly(sp.expand(zz ** (n - 1) * tot), zz)
        worst = 0
        for d in range(0, 2 * (n - 1) + 1):
            if d == n - 1:
                continue
            worst = max(worst, abs(sp.N(P.coeff_monomial(zz ** d), 60)))
        if worst > sp.Float(10) ** (-50):
            good = False
        if n % 2 == 0:
            if not (len(set(us)) == 2 and n >= 4):                 # two distinct points only
                good = False
        else:
            # -x_1 is not a vertex of the polygon (n odd), and x_2, x_3 determine the polygon
            if any(abs(sp.N(-om[0] - om[j], 30)) < 1e-20 for j in range(n)):
                good = False
check("non-constant Fourier coefficients vanish (60 digits); the configurations are not regular n-gons", good)
good = True
Rs = sp.symbols('R', positive=True)
for n in (4, 6, 8):
    tot = (n // 2) * (-Rs * (zz + 1 / zz)) ** (n - 1) + (n // 2) * (Rs * (zz + 1 / zz)) ** (n - 1)
    if sp.expand(tot) != 0:
        good = False
check("even n: the sum over n/2 equal pairs is identically 0 (symbolic in R)", good)
good = True
for n in (3, 5):
    om = [sp.exp(2 * sp.pi * sp.I * j / n) for j in range(n)]
    us = [-om[0]] + om[1:]
    tot = sum((-Rs * (zz * sp.conjugate(u) + u / zz)) ** (n - 1) for u in us)
    P = sp.Poly(sp.expand(zz ** (n - 1) * tot), zz)
    for d in range(0, 2 * (n - 1) + 1):
        if d == n - 1:
            continue
        if sp.simplify(sp.expand_complex(P.coeff_monomial(zz ** d))) != 0:
            good = False
check("odd n = 3, 5: one vertex reflected, the non-constant coefficients vanish (exact radicals)", good)
xr, xi, t = sp.symbols('xr xi t', real=True)
Hx = -1 - (xr ** 2 + xi ** 2)
lhs = Hx + (sp.cos(t) - xr) ** 2 + (sp.sin(t) - xi) ** 2
rhs = -2 * (sp.cos(t) * xr + sp.sin(t) * xi)
check("H+|z-x|^2 = -2 Re(z conj x) when |x|^2 = -1-H, |z| = 1", sp.simplify(lhs - rhs) == 0)

# ---------------------------------------------------------------- D
print("D. C(r), and the brackets of the case n <= 4")
rr, HH = sp.symbols('rr HH', positive=True)   # HH = H+1
Cr = (HH + rr ** 2) / rr
check("d log C / d log r = (r^2-H-1)/(r^2+H+1)", sp.simplify(rr * sp.diff(Cr, rr) / Cr - (rr ** 2 - HH) / (rr ** 2 + HH)) == 0)


def bracket(n):
    m = n - 1
    return 1 - 2 * sum(Fr(n - k, n) * Fr((m - k) ** 2, m ** 2) for k in range(1, m))


check("bracket = 2/3 for n = 3", bracket(3) == Fr(2, 3))
check("bracket = 2/9 for n = 4", bracket(4) == Fr(2, 9))
check("bracket < 0 for n = 5..40 (so this argument stops at n = 4)", all(bracket(n) < 0 for n in range(5, 41)))
print("     bracket(5) =", bracket(5))

# ---------------------------------------------------------------- E
print("E. beta_k at C = 2, at C -> 0, monotonicity")
good = True
for n in range(3, 61):
    m = n - 1
    for k in range(0, m + 1):
        if g_val(m, k, 2) != comb(2 * m, m + k):
            good = False
        if beta(m, k, Fr(2)) != Fr(m * m - k * k, 2 * m - 1):
            good = False
check("g_k(2) = binom(2m,m+k) and beta_k(2) = (m^2-k^2)/(2m-1), n = 3..60", good)
good = True
for n in range(3, 41):
    m = n - 1
    for k in range(0, m + 1):
        lowest = min(g_poly(m, k).keys())
        if lowest != (m - k) % 2:
            good = False
        b = beta(m, k, Fr(1, 10 ** 9))
        if abs(b - lowest) > Fr(1, 10 ** 6):
            good = False
check("lim_{C->0} beta_k = 0 (m-k even), 1 (m-k odd), n = 3..40", good)
good = True
grid = [Fr(j, 64) for j in range(1, 6 * 64 + 1)]
for n in range(3, 31):
    m = n - 1
    for k in range(0, m + 1):
        prev = Fr((m - k) % 2)
        for Cv in grid:
            b = beta(m, k, Cv)
            if b < prev or b > m - k:
                good = False
            prev = b
    if not (beta(m, 0, Fr(10 ** 6)) < m):
        good = False
check("0 <= beta_k <= m-k, nondecreasing on a grid of step 1/64 in (0,6], beta_0 < m; n = 3..30", good)

# ---------------------------------------------------------------- F
print("F. expansion of the kernel calV")
# calV - F_n = (cosh m tau - 1) + 2 sum_{k=1}^{m-1} c_k (cosh L_k - 1) cos k theta.  With P_0 = tau/m,
# P_k = L_k/(m^2-k^2):  c_0 (m^2)^{2i} P_0^{2i} = (m tau)^{2i},  (m^2-k^2)^{2i} P_k^{2i} = L_k^{2i}.
tau, L = sp.symbols('tau L')
good = True
for n in range(3, 12):
    m = n - 1
    for i in range(1, 5):
        if sp.expand((m ** 2) ** (2 * i) * (tau / m) ** (2 * i) - (m * tau) ** (2 * i)) != 0:
            good = False
        for k in range(1, m):
            if sp.expand((m * m - k * k) ** (2 * i) * (L / (m * m - k * k)) ** (2 * i) - L ** (2 * i)) != 0:
                good = False
check("term-by-term identity of the expansion (exact)", good)
mp.mp.dps = 30
good = True
for n in range(3, 12):
    for th in (mp.mpf('0.3'), mp.mpf('1.7'), mp.mpf('2.9')):
        lhs = 1 + 2 * sum((1 - mp.mpf(k) / n) * mp.cos(k * th) for k in range(1, n))
        rhs = (mp.sin(n * th / 2) / mp.sin(th / 2)) ** 2 / n
        if abs(lhs - rhs) > mp.mpf(10) ** (-25):
            good = False
check("NUMERICAL: Fejer kernel formula (30 digits)", good)
rnd = random.Random(7)
good = True
worst = mp.mpf(0)
minterm = None
for n in (3, 4, 5, 8, 13, 21, 28, 29):
    m = n - 1
    for trial in range(12):
        C2 = mp.mpf(rnd.uniform(0.02, 2.5))
        tv = mp.mpf(rnd.choice([0.02, 0.3, 1.0])) * mp.mpf(rnd.uniform(0.2, 1.0))
        C1 = C2 * mp.exp(tv)
        th = 2 * mp.pi * rnd.randint(1, n - 1) / n if trial % 2 else mp.mpf(rnd.uniform(0, 6.28))
        ck = lambda k: 1 - mp.mpf(k) / n
        Lk = [mp.log(g_val(m, k, C1) / g_val(m, k, C2)) for k in range(0, m + 1)]
        V = mp.cosh(m * tv) + 2 * mp.fsum(ck(k) * mp.cosh(Lk[k]) * mp.cos(k * th) for k in range(1, m + 1))
        Fn = 1 + 2 * mp.fsum(ck(k) * mp.cos(k * th) for k in range(1, m + 1))
        P = [tv / m] + [Lk[k] / (m * m - k * k) for k in range(1, m)]
        terms = []
        for i in range(1, 80):
            tm = ((m * m * P[0]) ** (2 * i) + 2 * mp.fsum(ck(k) * ((m * m - k * k) * P[k]) ** (2 * i) * mp.cos(k * th) for k in range(1, m))) / mp.factorial(2 * i)
            terms.append(tm)
            rel = tm * mp.factorial(2 * i) / (m * tv) ** (2 * i)
            minterm = rel if minterm is None else min(minterm, rel)
        if min(terms) <= 0:
            good = False
        worst = max(worst, abs(V - Fn - mp.fsum(terms)) / abs(V))
check("NUMERICAL: calV = F_n + series (largest relative deviation %s), all terms positive (smallest term/(m tau)^{2i}: %s)" % (
    mp.nstr(worst, 3), mp.nstr(minterm, 4)), good and worst < mp.mpf(10) ** (-24))

# ---------------------------------------------------------------- G
print("G. NUMERICAL (40 digits): Fourier coefficients of pi cosh(a(pi-theta))/(a sinh(pi a)) are 1/(a^2+k^2)")
mp.mp.dps = 40
good = True
for s in (mp.mpf('0.01'), mp.mpf(1), mp.mpf('7.3'), mp.mpf(150)):
    a = mp.sqrt(s)
    for k in range(0, 8):
        val = mp.quad(lambda th: mp.pi * mp.cosh(a * (mp.pi - th)) / (a * mp.sinh(mp.pi * a)) * mp.cos(k * th), mp.linspace(0, 2 * mp.pi, 2 * (k + 2) + 1)) / (2 * mp.pi)
        if abs(val - 1 / (s + k * k)) > mp.mpf(10) ** (-30):
            good = False
check("Fourier coefficients", good)

# ---------------------------------------------------------------- H
print("H. NUMERICAL (40 digits): beta_k(2 cosh y) = coth(y) d/dy log u(y;k), u from (eq:u), p = m")
good = True
for n in (3, 4, 7, 12, 30):
    m = n - 1
    for y in (mp.mpf('0.05'), mp.mpf('0.8'), mp.mpf(3)):
        Cv = 2 * mp.cosh(y)
        for k in range(0, m):
            u = lambda yy: mp.exp((m - k) * yy) * mp.hyp2f1(-m, k - m, k + 1, mp.exp(-2 * yy))
            b = mp.diff(u, y) / u(y)
            gk = sum(c * Cv ** e for e, c in g_poly(m, k).items())
            gpk = sum(c * e * Cv ** e for e, c in g_poly(m, k).items())
            if abs(gpk / gk - mp.coth(y) * b) > mp.mpf(10) ** (-20) * (1 + abs(b)):
                good = False
            # g_k(2 cosh y) = h_k(y) = sum_l binom(m,l) binom(m,l+k) e^{(m-k-2l)y}
            hk = sum(comb(m, l) * comb(m, l + k) * mp.exp((m - k - 2 * l) * y) for l in range(0, m - k + 1))
            if abs(hk - gk) > mp.mpf(10) ** (-25) * abs(gk):
                good = False
check("beta_k = coth(y) b(y;k^2) and g_k(2cosh y) = h_k(y)", good)

# ---------------------------------------------------------------- I
print("I. NUMERICAL: Stieltjes representation used in Lemma 9.3 (p = m): beta_k(C)/(m^2-k^2) = coth(y) int rho_y(s) ds/(s+k^2)")
mp.mp.dps = 25


def rho(y, s, p):
    kap = 1j * mp.sqrt(s)
    wv = mp.exp(-2 * y)
    F = mp.mpc(0)                      # terminating series for integer p
    term = mp.mpc(1)
    for j in range(0, p + 1):
        F += term
        term = term * (-p + j) * (kap - p + j) / ((kap + 1 + j) * (j + 1)) * wv
    psi = mp.exp((p - kap) * y) * F / mp.sinh(y) ** p
    return 4 ** p * mp.sqrt(s) / (mp.pi * (s + p * p) * abs(psi) ** 2)


worst = 0
for n in (3, 5, 8):
    m = n - 1
    for y in (mp.mpf('0.4'), mp.mpf('1.2')):
        Cv = 2 * mp.cosh(y)
        for k in range(0, m):
            # substitution s = t^2; the tail behaves like 2/(pi t^2)
            f = lambda tt: 2 * tt * rho(y, tt * tt, m) / (tt * tt + k * k) if tt > 0 else mp.mpf(0)
            Tmax = mp.mpf(4000)
            val = mp.quad(f, [0, 0.5, 1, 2, 5, 10, 30, 100, 300, 1000, Tmax])
            tail = 2 / (mp.pi * Tmax)   # rho(s) = 1/(pi sqrt s) (1 + O(1/sqrt s))
            lhs = mp.coth(y) * (val + tail)
            gk = sum(c * Cv ** e for e, c in g_poly(m, k).items())
            gpk = sum(c * e * Cv ** e for e, c in g_poly(m, k).items())
            rhs = gpk / gk / (m * m - k * k)
            worst = max(worst, abs(lhs - rhs) / rhs)
print("     largest relative deviation (tail of the s-integral replaced by its leading term):", mp.nstr(worst, 5))
check("representation holds to the accuracy of the tail estimate (< 2e-4)", worst < mp.mpf('2e-4'))

# ---------------------------------------------------------------- J
print("J. NUMERICAL (double precision, 4001 angles): S_i(theta) = 1 + 2 sum_{k=1}^{m-1} c_k (1-k^2/m^2)^{2i} cos k theta >= 0")
# S_i = m^{-4i} sum_{|k|<m} c_|k| (m^2-k^2)^{2i} e^{ik theta}.  For i >= IBIG the sum is positive for a
# trivial reason: 2 sum_k c_k (1-k^2/m^2)^{2i} < 1 (decreasing in i; checked in exact arithmetic at i = IBIG).
IBIG = 1700
ths = np.linspace(0, np.pi, 4001)
glob = None
trivial_ok = True
for n in range(3, 31):
    m = n - 1
    ks = np.arange(1, m)
    cosm = np.cos(np.outer(ks, ths))
    base = (1 - ks ** 2 / m ** 2) ** 2
    for i0 in range(1, IBIG, 100):
        ii = np.arange(i0, min(i0 + 100, IBIG))
        coef = (1 - ks / n) * base[None, :] ** ii[:, None]          # (len(ii), m-1)
        S = 1 + 2 * coef @ cosm
        mins = S.min(axis=1)
        j = int(np.argmin(mins))
        if glob is None or mins[j] < glob[0]:
            glob = (float(mins[j]), n, int(ii[j]))
    if not 2 * sum(Fr(n - k, n) * Fr(m * m - k * k, m * m) ** (2 * IBIG) for k in range(1, m)) < 1:
        trivial_ok = False
print("     smallest value found for 1 <= i < %d: %.3e at n = %d, i = %d" % (IBIG, glob[0], glob[1], glob[2]))
check("cosine sums of (m^2-k^2)^{2i} positive on the grid, n = 3..30, all i from 1 to %d" % (IBIG - 1), glob[0] > 1e-9)
check("EXACT: 2 sum_k c_k (1-k^2/m^2)^{2i} < 1 at i = %d, n = 3..30 (so S_i > 0 for all i >= %d)" % (IBIG, IBIG), trivial_ok)

# ---------------------------------------------------------------- K
print("K. EXACT: the remark of Section 9.1 on C < 2 (divided differences of k^2 -> beta_k(C) at the nodes k^2)")


def wrong_order(m, Cv):
    """smallest order j >= 1 such that some divided difference f[nu_i,...,nu_{i+j}] of f(k^2) = beta_k(C)
    has (-1)^j f[...] < 0 (consecutive nodes 0, 1, 4, ..., m^2); None if there is none"""
    xs = [Fr(k * k) for k in range(m + 1)]
    table = [beta(m, k, Cv) for k in range(m + 1)]
    for j in range(1, m + 1):
        table = [(table[i + 1] - table[i]) / (xs[i + j] - xs[i]) for i in range(m + 1 - j)]
        if any((-1) ** j * v < 0 for v in table):
            return j
    return None


good_lt = good_ge = True
for m in (4, 6, 10, 15):
    for Cv in (Fr(1, 2), Fr(1), Fr(3, 2), Fr(19, 10), Fr(199, 100), Fr(1999, 1000)):
        if wrong_order(m, Cv) not in (1, 2):
            good_lt = False
    for Cv in (Fr(2), Fr(21, 10), Fr(3)):
        if wrong_order(m, Cv) is not None:
            good_ge = False
check("C < 2 (six values up to 1.999, m = 4, 6, 10, 15): a divided difference of order 1 or 2 has the wrong sign", good_lt)
check("C = 2, 2.1, 3: all divided differences have the signs of a function with alternating derivatives", good_ge)

print()
print("ALL CHECKS PASSED" if OK else "SOME CHECK FAILED")
sys.exit(0 if OK else 1)
