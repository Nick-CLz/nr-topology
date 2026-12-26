"""N4-assembly (a), (d): the bookkeeping of step 4.

1. EXACT (sympy): g_k is g_k(0) g_e(.;k^2) (m-k even) or g_k'(0) g_o(.;k^2) (m-k odd), m <= 14; the Wronskian identity
   g_e g_o' - g_e' g_o = (1-C^2/4)^(m-1/2) as power series up to order 40 (m = 5, 6, symbolic nu).
2. 40 digits: 0 < b_e(C;k^2) <= beta_k(C) <= m-k on a grid of C in (0,2) incl. C -> 0 and C -> 2 (m = 29, 30, all k),
   tilde beta_k = beta_k for m-k even; lim_{C->2-} b_e(C;k^2) = (m^2-k^2)/(2m-1)  (so tilde beta_k is bounded; (a)).
3. The coefficient identity of the reduction (d): for |k| <= m
       c_|k| prod_j tbeta_|k|(zeta_j) = m^(2N) (2m-1)^(-#{zeta_j = 2}) omega(|k|/m) prod_{zeta_j > 2} beta_|k|(zeta_j)/(m^2-k^2)
   (N = #{zeta_j >= 2}), random tuples with entries < 2, = 2, > 2.
4. Theorem thm:cosine for phi = (m^2-nu)^J:  S_J(theta) = sum_{|k|<=m} c_|k| (m^2-k^2)^J e^{ik theta} >= 0:
   exact Sturm root count on [-1,1] of the polynomial in cos(theta) for m in {29, 30}, J in {1,2,3,4,6,10}
   (and for 2 <= m <= 12, 1 <= J <= 6), plus the hypotheses (eq:cm) of the theorem for this phi.
5. (a) at the level of M: sum_{i<=I} (1/(2i)!) sum_k c_|k| Lambda_|k|^(2i) e^{ik theta} converges to M(theta) (Lambda_k by quadrature
   of tilde beta_k, compared with L_k = log g_k(C_1)/g_k(C_2) for m-k even), one pair straddling C = 2.
"""
import importlib
import random
from fractions import Fraction
from math import comb, factorial
import mpmath as mp
import sympy as sp

L = importlib.import_module("N4-assembly_lib")


def part1():
    ok = True
    C = sp.symbols("C")
    for m in range(1, 15):
        for k in range(0, m + 1):
            gk = sum(sp.Integer(L.gamma_kl(m, k, l)) * C ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
            nu = k * k
            if (m - k) % 2 == 0:
                # g_e(.;k^2) terminates
                ser = 0
                P = sp.Integer(1)
                s = 0
                while P != 0 and s <= m:
                    ser += P * (C ** 2 / 4) ** s / sp.factorial(2 * s)
                    P *= (m - 2 * s) ** 2 - nu
                    s += 1
                fac = sp.Integer(L.gamma_kl(m, k, (m - k) // 2))
                if P != 0 or sp.expand(gk - fac * ser) != 0 or fac <= 0:
                    ok = False
                    print("  MISMATCH even", m, k)
            else:
                ser = 0
                P = sp.Integer(1)
                s = 0
                while P != 0 and s <= m:
                    ser += C * P * (C ** 2 / 4) ** s / sp.factorial(2 * s + 1)
                    P *= (m - 1 - 2 * s) ** 2 - nu
                    s += 1
                fac = sp.Integer(L.gamma_kl(m, k, (m - k - 1) // 2))
                if P != 0 or sp.expand(gk - fac * ser) != 0 or fac <= 0:
                    ok = False
                    print("  MISMATCH odd", m, k)
    # Wronskian as a power series, symbolic nu
    nu = sp.symbols("nu")
    for m in (5, 6):
        order = 40
        ge = 0
        P = sp.Integer(1)
        for s in range(order // 2 + 1):
            ge += P * C ** (2 * s) / (4 ** s * sp.factorial(2 * s))
            P = sp.expand(P * ((m - 2 * s) ** 2 - nu))
        go = 0
        P = sp.Integer(1)
        for s in range(order // 2 + 1):
            go += P * C ** (2 * s + 1) / (4 ** s * sp.factorial(2 * s + 1))
            P = sp.expand(P * ((m - 1 - 2 * s) ** 2 - nu))
        W = sp.expand(ge * sp.diff(go, C) - sp.diff(ge, C) * go)
        target = sp.series((1 - C ** 2 / 4) ** (sp.Rational(2 * m - 1, 2)), C, 0, order).removeO()
        diff = sp.Poly(sp.expand(W - target), C)
        low = [c for (e,), c in diff.terms() if e < order]
        if any(sp.simplify(c) != 0 for c in low):
            ok = False
            print("  Wronskian series mismatch, m =", m)
    print("1. g_k = positive multiple of g_e / g_o (m <= 14) and Wronskian series (m = 5, 6, symbolic nu), exact:", "OK" if ok else "FAIL")
    return ok


def part2():
    mp.mp.dps = 60
    ok = True
    worst_ratio = mp.mpf(0)
    min_be = None
    worst_even = mp.mpf(0)
    worst_w = mp.mpf(0)
    worst_wr = mp.mpf(0)
    min_diff = None
    grid = ["1e-6", "0.001", "0.05", "0.3", "0.745", "1", "1.4", "1.8", "1.95", "1.999", "1.999999"]
    for m in (29, 30):
        for Cs in grid:
            C = mp.mpf(Cs)
            for k in range(0, m):
                be = L.be(m, C, k * k)
                bk = L.beta_k(m, k, C)
                if not (0 < be <= bk * (1 + mp.mpf(10) ** -40) and bk <= m - k):
                    ok = False
                    print("  ORDER VIOLATION m,k,C:", m, k, Cs, mp.nstr(be, 10), mp.nstr(bk, 10))
                worst_ratio = max(worst_ratio, be / (m - k))
                min_be = be if min_be is None else min(min_be, be)
                if (m - k) % 2 == 0:
                    worst_even = max(worst_even, abs(be - bk) / bk)
                else:
                    D, N = L.ge_jets(m, C, k * k, 0)
                    go, ngo = L.go_jets(m, C, k * k)
                    # beta_k = b_o
                    worst_w = max(worst_w, abs(ngo / go - bk) / bk)
                    # b_o - b_e = C (1-C^2/4)^(m-1/2)/(g_e g_o); the difference is resolvable at 60 digits only for C <= 1.8
                    # (for C = 1.999999 it is of size 1e-171)
                    if C <= mp.mpf("1.8"):
                        mp.mp.dps = 130          # the difference of the two exponents is small; use more digits here
                        Ch = mp.mpf(Cs)
                        D, N = L.ge_jets(m, Ch, k * k, 0)
                        go, ngo = L.go_jets(m, Ch, k * k)
                        lhs = ngo / go - N[0] / D[0]
                        rhs = Ch * (1 - Ch * Ch / 4) ** (mp.mpf(2 * m - 1) / 2) / (D[0] * go)
                        worst_wr = max(worst_wr, abs(lhs - rhs) / abs(rhs))
                        min_diff = lhs if min_diff is None else min(min_diff, lhs)
                        mp.mp.dps = 60
    print("2. 0 < b_e(C;k^2) <= beta_k(C) <= m-k on the grid (m = 29, 30): %s; max b_e/(m-k) = %s; min b_e = %s" % ("OK" if ok else "FAIL", mp.nstr(worst_ratio, 6), mp.nstr(min_be, 3)))
    print("   m-k even: max |b_e - beta_k|/beta_k = %s;  m-k odd: max |beta_k - b_o|/beta_k = %s" % (mp.nstr(worst_even, 3), mp.nstr(worst_w, 3)))
    print("   m-k odd, C <= 1.8 (130 digits): b_o - b_e = C(1-C^2/4)^(m-1/2)/(g_e g_o), max relative deviation %s; min (b_o - b_e) = %s" % (mp.nstr(worst_wr, 3), mp.nstr(min_diff, 3)))
    # limit at C -> 2-
    worst = mp.mpf(0)
    for m in (29, 30):
        for k in (0, 1, 7, m - 2, m - 1):
            target = mp.mpf(m * m - k * k) / (2 * m - 1)
            prev = None
            for eps in ("1e-4", "1e-6", "1e-8"):
                be = L.be(m, 2 - mp.mpf(eps), k * k)
                dev = abs(be - target) / target
                prev = dev
            worst = max(worst, prev)
    print("   lim_{C->2-} b_e(C;k^2) = (m^2-k^2)/(2m-1): relative deviation at 2 - 1e-8 is at most", mp.nstr(worst, 3))
    return ok and worst_even < mp.mpf(10) ** -40 and worst_w < mp.mpf(10) ** -40 and worst_wr < mp.mpf(10) ** -40 and worst < mp.mpf(10) ** -4


def part3():
    mp.mp.dps = 50
    rnd = random.Random(4)
    worst = mp.mpf(0)
    for m in (5, 29, 30):
        a = mp.mpf(m) / (m + 1)
        for trial in range(12):
            J = rnd.choice([2, 3, 4])
            zetas = []
            for j in range(J):
                r = rnd.random()
                if r < 0.4:
                    zetas.append(mp.mpf(rnd.uniform(0.01, 1.99)))
                elif r < 0.6:
                    zetas.append(mp.mpf(2))
                else:
                    zetas.append(mp.mpf(rnd.uniform(2.01, 6)))
            N = sum(1 for z in zetas if z >= 2)
            n2 = sum(1 for z in zetas if z == 2)
            for k in range(0, m + 1):
                ck = 1 - mp.mpf(k) / (m + 1)
                lhs = ck
                for z in zetas:
                    lhs *= L.tbeta(m, k, z)
                x = mp.mpf(k) / m
                omega = 1 - a * x
                for z in zetas:
                    omega *= (1 - x * x) if z >= 2 else (L.be(m, z, (m * x) ** 2) if k < m else mp.mpf(0))
                rhs = mp.mpf(m) ** (2 * N) / mp.mpf(2 * m - 1) ** n2 * omega
                if k < m:
                    for z in zetas:
                        if z > 2:
                            rhs *= L.beta_k(m, k, z) / (m * m - k * k)
                    worst = max(worst, abs(lhs - rhs) / abs(lhs))
                else:
                    worst = max(worst, abs(lhs), abs(omega))
    print("3. coefficient identity of the reduction, random tuples (entries < 2, = 2, > 2), all |k| <= m: max relative deviation", mp.nstr(worst, 3))
    return worst < mp.mpf(10) ** -40


def cosine_poly(m, J):
    """n * S_J as a polynomial in x = cos(theta) with integer coefficients."""
    x = sp.symbols("x")
    n = m + 1
    expr = sp.Integer(n) * sp.Integer(m) ** (2 * J)
    for k in range(1, m):
        expr += 2 * sp.Integer(n - k) * sp.Integer(m * m - k * k) ** J * sp.chebyshevt(k, x)
    return sp.Poly(sp.expand(expr), x, domain="ZZ")


def nonneg_on_interval(P):
    """Exact test that the integer polynomial P is >= 0 on [-1,1]: the product of the square-free factors of odd
    multiplicity has no root in the open interval (-1,1), and P is positive at an interior point. Returns (nonneg, strictly_positive)."""
    x = P.gen
    _, facs = P.sqf_list()
    Q = sp.Poly(1, x, domain="ZZ")
    for f, mult in facs:
        if mult % 2 == 1:
            Q = Q * f
    r_closed = Q.count_roots(-1, 1) if Q.degree() > 0 else 0
    r_open = r_closed - (1 if Q.eval(-1) == 0 else 0) - (1 if Q.eval(1) == 0 else 0)
    r_all = P.count_roots(-1, 1)
    pt = sp.Rational(1, 7)
    while P.eval(pt) == 0:
        pt = pt / 3
    nonneg = (r_open == 0) and P.eval(pt) > 0
    return nonneg, nonneg and r_all == 0


def part4():
    ok = True
    cases = [(m, J) for m in range(2, 13) for J in range(1, 7)] + [(m, J) for m in (29, 30) for J in (1, 2, 3, 4, 6, 10)]
    zeros = []
    for (m, J) in cases:
        P = cosine_poly(m, J)
        nonneg, strict = nonneg_on_interval(P)
        if not nonneg:
            ok = False
            print("  thm:cosine check FAILS: m=%d J=%d" % (m, J))
        if nonneg and not strict:
            zeros.append((m, J))
    print("4. S_J(theta) = sum c_|k| (m^2-k^2)^J e^{ik theta} >= 0 for all theta, exact (Sturm), %d cases incl. m = 29, 30: %s" % (len(cases), "OK" if ok else "FAIL"))
    print("   cases with a zero in [0, pi] (nonnegative but not positive):", zeros)
    # hypotheses (eq:cm) for phi = (m^2 - nu)^J: (-1)^j phi^(j) = J(J-1)..(J-j+1) (m^2-nu)^(J-j) >= 0 on (0, m^2)
    nu, M2 = sp.symbols("nu M2", positive=True)
    okh = True
    for J in range(0, 9):
        phi = (M2 - nu) ** J
        for j in range(0, 12):
            d = sp.simplify((-1) ** j * sp.diff(phi, nu, j) - sp.ff(J, j) * (M2 - nu) ** (J - j) if j <= J else (-1) ** j * sp.diff(phi, nu, j))
            if d != 0:
                okh = False
    print("   hypotheses (eq:cm) for phi = (m^2-nu)^J, J <= 8, j <= 11 (symbolic):", "OK" if okh else "FAIL")
    return ok and okh


def part5():
    mp.mp.dps = 40
    m = 29
    C2, C1 = mp.mpf("1.3"), mp.mpf("2.9")
    Lam = []
    worst = mp.mpf(0)
    for k in range(0, m + 1):
        f = lambda s, k=k: L.tbeta(m, k, mp.exp(s))
        lam = mp.quad(f, [mp.log(C2), mp.log(2)]) + mp.quad(f, [mp.log(2), mp.log(C1)])
        Lk = mp.log(L.gk(m, k, C1) / L.gk(m, k, C2))
        if (m - k) % 2 == 0:
            worst = max(worst, abs(lam - Lk))
        if not (-mp.mpf(10) ** -30 <= lam <= Lk + mp.mpf(10) ** -30 and Lk <= (m - k) * mp.log(C1 / C2) + mp.mpf(10) ** -30):
            print("  ORDER VIOLATION 0 <= Lambda_k <= L_k <= (m-k) tau at k =", k)
        Lam.append(lam)
    print("5. m = 29, (C_2, C_1) = (1.3, 2.9): max |Lambda_k - L_k| over m-k even:", mp.nstr(worst, 3))
    worst_series = mp.mpf(0)
    for th in [0, mp.mpf("0.1"), mp.mpf("0.21"), 1, mp.pi]:
        Mth = sum((1 - mp.mpf(abs(k)) / (m + 1)) * (mp.cosh(Lam[abs(k)]) - 1) * mp.cos(k * th) for k in range(-m, m + 1))
        ser = mp.mpf(0)
        for i in range(1, 80):
            ser += sum((1 - mp.mpf(abs(k)) / (m + 1)) * Lam[abs(k)] ** (2 * i) * mp.cos(k * th) for k in range(-m, m + 1)) / mp.factorial(2 * i)
        worst_series = max(worst_series, abs(Mth - ser) / abs(Mth))
    print("   series over even J of sum_k c_|k| Lambda_|k|^J e^{ik theta}/J! against M(theta): max relative deviation", mp.nstr(worst_series, 3))
    return worst < mp.mpf(10) ** -30 and worst_series < mp.mpf(10) ** -30


if __name__ == "__main__":
    r = [part1(), part2(), part3(), part4(), part5()]
    print("ALL OK" if all(r) else "SOME FAILED")
