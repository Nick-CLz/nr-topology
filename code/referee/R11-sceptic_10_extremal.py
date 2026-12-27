"""R11-sceptic, part 10: extremal tests of Theorem thm:cosine and of the remarks.

W1  thm:cosine for the extreme rays of the cone eq:cm: phi = (c-nu)_+^{m-1} (limit case) and (c-nu)_+^{m+1}, 0 < c <= m^2,
    and phi = (m^2-nu)^j: exact signs of a_j, exact minimum by Sturm sequences for small n, grid for larger n     EXACT / NUMERICAL
W2  order m-1 instead of m does not suffice (so the count of derivatives in thm:cosine is used): explicit examples   EXACT
W3  Q_j >= 0: exact (Sturm sequences in x = cos theta), all 0 <= j <= m <= 16                                      EXACT
W4  weights 1 in Section sec:toeplitz / prop:products: sum_{|k|<m}(m^2-k^2)^2 e^{ik theta} is negative somewhere      EXACT
W5  the explicit identity of Section sec:remarks                                                                NUMERICAL
W6  Laplacian remark: j!^2 Q_j = (d_z1 d_z2)^j u^2                                                              EXACT
Run:  python3 R11-sceptic_10_extremal.py
"""
import random
import sys
from fractions import Fraction
from math import comb, factorial

import mpmath as mp
import sympy as sp

FAIL = []


def report(name, ok, extra=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""), flush=True)
    if not ok:
        FAIL.append(name)


# ---------------------------------------------------------------- exact polynomials in x = cos(theta), Sturm sequences
def cheb_poly(coeffs):
    """c_0 + 2 sum c_k cos(k theta) as a polynomial in x (list of Fractions, low degree first)"""
    n = len(coeffs)
    T = [[Fraction(1)], [Fraction(0), Fraction(1)]]
    for _ in range(2, n):
        a = [Fraction(0)] + [2 * v for v in T[-1]]
        b = T[-2] + [Fraction(0)] * (len(a) - len(T[-2]))
        T.append([u - v for u, v in zip(a, b)])
    out = [Fraction(0)] * n
    for k, c in enumerate(coeffs):
        for i, v in enumerate(T[k]):
            out[i] += (c if k == 0 else 2 * c) * v
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def ev(p, x):
    r = Fraction(0)
    for c in reversed(p):
        r = r * x + c
    return r


def polyrem(a, b):
    a = a[:]
    while len(a) >= len(b) and any(a):
        f = a[-1] / b[-1]
        d = len(a) - len(b)
        for i, c in enumerate(b):
            a[i + d] -= f * c
        a.pop()
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a or [Fraction(0)]


def nonneg_on_interval(p):
    """exact: p >= 0 on [-1,1].  p >= 0 iff p has no sign change; test the squarefree odd part via Sturm count of sign changes."""
    # remove square factors: p >= 0 on the interval iff every root of odd multiplicity in (-1,1) is absent and p >= 0 at one non-root
    x = sp.symbols("x")
    P = sp.Poly([sp.Rational(c.numerator, c.denominator) for c in reversed(p)], x)
    if P.is_zero:
        return True
    lead, factors = P.sqf_list()
    odd = sp.Poly(1, x)
    for f, e in factors:
        if e % 2 == 1:
            odd = odd * f
    # odd part must have no root in the open interval (-1,1)
    if odd.degree() > 0:
        cnt = odd.count_roots(-1, 1)
        for s in (-1, 1):
            if odd.eval(s) == 0:
                cnt -= 1
        if cnt > 0:
            return False
    for t in (Fraction(1, 7), Fraction(-3, 11), Fraction(5, 13), Fraction(2, 17)):
        v = ev(p, t)
        if v != 0:
            return v > 0
    return False


def W1():
    ok_a = ok_s = True
    cnt = 0
    # exact for small n: exponent m-1 (limit case, only m-2 times differentiable at c) and m+1
    for n in range(2, 9):
        m = n - 1
        cs = sorted({Fraction(m * m * i, 13) for i in range(1, 14)} | {Fraction(k * k) + Fraction(1, 9) for k in range(m)} | {Fraction(k * k) for k in range(1, m + 1)})
        for c in cs:
            for ex in (m - 1, m, m + 1):
                if ex == 0:
                    continue
                phi = lambda nu: (c - nu) ** ex if nu < c else Fraction(0)
                nodes = [Fraction((m - i) ** 2) for i in range(m + 1)]
                tab = [phi(v) for v in nodes]
                a = [tab[0]]
                for j in range(1, m + 1):
                    tab = [(tab[i + 1] - tab[i]) / (nodes[i + j] - nodes[i]) for i in range(m + 1 - j)]
                    a.append((-1) ** j * tab[0])
                if min(a) < 0:
                    ok_a = False
                coeff = [Fraction(n - k, n) * phi(Fraction(k * k)) for k in range(m + 1)]
                if not nonneg_on_interval(cheb_poly(coeff)):
                    ok_s = False
                cnt += 1
    report("W1a thm:cosine for phi = (c-nu)_+^e, e in {m-1,m,m+1}, n <= 8, %d cases: a_j >= 0 and the sum >= 0 (exact)" % cnt, ok_a and ok_s)
    mp.mp.dps = 40
    rnd = random.Random(2)
    worst = mp.inf
    for n in (12, 20, 33):
        m = n - 1
        for _ in range(25):
            c = mp.mpf(m * m) * mp.mpf(rnd.random()) ** rnd.choice([0.3, 1, 3])
            phi = lambda nu: (1 - nu / c) ** (m - 1) if nu < c else mp.mpf(0)
            co = [(1 - mp.mpf(k) / n) * phi(k * k) for k in range(m + 1)]
            tot = co[0] + 2 * sum(co[1:])
            for i in range(0, 4 * n + 1):
                th = mp.pi * i / (4 * n)
                worst = min(worst, (co[0] + 2 * sum(co[k] * mp.cos(k * th) for k in range(1, m + 1))) / tot)
    report("W1b the same for phi = (1-nu/c)_+^{m-1}, n = 12, 20, 33, random c (grid)", worst > -mp.mpf(10) ** -30, "min ratio %s" % mp.nstr(worst, 4))


def W2():
    # phi = (c-nu)_+^{e} with small e has e+1 alternating derivatives in the weak sense; find the first failure for n = 3..7
    info = []
    for n in range(3, 8):
        m = n - 1
        fails = []
        for ex in range(1, m):
            bad = False
            for i in range(1, 60):
                c = Fraction(m * m * i, 60)
                phi = lambda nu: (c - nu) ** ex if nu < c else Fraction(0)
                coeff = [Fraction(n - k, n) * phi(Fraction(k * k)) for k in range(m + 1)]
                if not nonneg_on_interval(cheb_poly(coeff)):
                    bad = True
                    break
            if bad:
                fails.append(ex)
        info.append("n=%d (m=%d): exponents with a negative sum %s" % (n, m, fails))
    print("      information W2, phi = (c-nu)_+^e, 1 <= e <= m-1, c = i m^2/60: " + "; ".join(info))


def W3():
    ok = True
    cnt = 0
    for m in range(1, 17):
        n = m + 1
        for j in range(0, m + 1):
            coeff = [Fraction((n - k) * comb(m - k, j) * comb(m + k, j)) for k in range(m - j + 1)]
            if not nonneg_on_interval(cheb_poly(coeff)):
                ok = False
            cnt += 1
    report("W3  prop:Q: Q_j >= 0 for all 0 <= j <= m <= 16, %d polynomials (exact, square-free part and Sturm)" % cnt, ok)


def W4():
    m = 12
    coeff = [Fraction((m * m - k * k) ** 2) for k in range(m)]
    p = cheb_poly(coeff)
    neg = min((ev(p, Fraction(i, 200)), i) for i in range(-200, 201))
    report("W4  weights 1: sum_{|k|<m}(m^2-k^2)^2 e^{ik theta} < 0 somewhere, m = 12 (exact), so thm:cosine, sec:toeplitz and prop:products all need c_k",
           neg[0] < 0, "value/value(0) = %.4f at cos theta = %s" % (float(neg[0] / ev(p, Fraction(1))), Fraction(neg[1], 200)))


def W5():
    mp.mp.dps = 40
    rnd = random.Random(6)
    worst = 0
    mn = mp.inf
    for _ in range(25):
        n = rnd.randint(2, 6)
        m = n - 1
        H = mp.mpf(rnd.choice([0, 0.4, 2.5]))
        r = [mp.mpf(rnd.choice([0, 1, 1, 1])) * mp.mpf(rnd.uniform(0.1, 3)) for _ in range(n)]
        th = [mp.mpf(rnd.uniform(0, 6.28)) for _ in range(n)]
        J = [j for j in range(n) if r[j] > 0]
        if not J:
            continue
        f = lambda k, a: sum(mp.mpf(factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))) * a ** (2 * l + k) * (H + 1 + a * a) ** (m - 2 * l - k)
                             for l in range((m - k) // 2 + 1))
        c = lambda k: 1 - mp.mpf(k) / n
        V = lambda a, b, t: mp.cosh(m * mp.log(a / b)) + 2 * sum(c(k) * mp.cosh(mp.log(f(k, a) / a ** m) - mp.log(f(k, b) / b ** m)) * mp.cos(k * t) for k in range(1, m + 1))
        lhs = (n - len(J)) * sum(r[i] ** (2 * m) for i in J) + sum(2 * r[i] ** m * r[j] ** m * V(r[i], r[j], th[i] - th[j]) for i in J for j in J if i < j)
        E = [sum(f(k, r[j]) * mp.expj(k * th[j]) for j in J) for k in range(1, m + 1)]
        rhs = 2 * mp.re(sum(c(k) * E[k - 1] * sum(r[i] ** (2 * m) * mp.expj(-k * th[i]) / f(k, r[i]) for i in J) for k in range(1, m + 1)))
        worst = max(worst, abs(lhs - rhs) / (1 + abs(lhs)))
        mn = min(mn, lhs)
    report("W5  explicit identity in Section sec:remarks", worst < mp.mpf(10) ** -30 and mn > -mp.mpf(10) ** -30, "max rel. error %s" % mp.nstr(worst, 3))


def W6():
    z1, z2 = sp.symbols("z1 z2")
    ok = True
    for m in range(1, 7):
        u2 = sp.expand(sum(z1 ** a * z2 ** (m - a) for a in range(m + 1)) ** 2)
        for j in range(m + 1):
            d = u2
            for _ in range(j):
                d = sp.diff(d, z1, z2)
            d = sp.expand(d)
            target = 0
            for k in range(-(m - j), m - j + 1):
                target += (m + 1 - abs(k)) * comb(m - abs(k), j) * comb(m + abs(k), j) * z1 ** (m - j + k) * z2 ** (m - j - k)
            if sp.expand(d - factorial(j) ** 2 * target) != 0:
                ok = False
    report("W6  (d_z1 d_z2)^j u^2 = j!^2 sum (n-|k|) C(m-|k|,j) C(m+|k|,j) z1^{m-j+k} z2^{m-j-k}, m <= 6 (exact)", ok)


if __name__ == "__main__":
    for f in (W1, W2, W3, W4, W5, W6):
        f()
    print()
    print("FAILED: %s" % FAIL if FAIL else "all checks of part 10 passed")
    sys.exit(1 if FAIL else 0)
