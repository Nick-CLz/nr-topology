"""R11-sceptic, part 1: the chain of Theorem thm:main.

A. EXACT    eq:QT, Theorem thm:squares with kappa_i from eq:kappa2/eq:second
B. EXACT    the two closed forms in the proof of Proposition prop:elementary
C. NUMERIC  Lemma lem:hk, Lemma lem:ode, Proposition prop:monotone (real p)
D. NUMERIC  Theorem thm:kernel for real p >= m, y1, y2 >= 0
Run:  python3 R11-sceptic_1_main_chain.py
"""
import importlib.util
import os
import random
import sys
from fractions import Fraction

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r11lib", os.path.join(HERE, "R11-sceptic_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

FAIL = []


def report(name, ok, extra=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""))
    if not ok:
        FAIL.append(name)


# ---------------------------------------------------------------------------
# A. exact: Q_j = (j+1) T_{m-j}^{j+1};  T = sum kappa_i Chat_i^2
# ---------------------------------------------------------------------------
t, x = sp.symbols("t x")
half = sp.Rational(1, 2)


def cos_k_poly(k):
    if k == 0:
        return sp.Integer(1)
    return sum(sp.rf(-k, s) * sp.rf(k, s) / (sp.rf(half, s) * sp.factorial(s)) * t ** s for s in range(k + 1))


def T_coeff(N, lam, k):
    return sp.rf(lam + 1, N - k) / sp.factorial(N - k) * sp.rf(lam, N + k) / sp.factorial(N + k)


def T_poly(N, lam):
    expr = T_coeff(N, lam, 0)
    for k in range(1, N + 1):
        expr += 2 * T_coeff(N, lam, k) * cos_k_poly(k)
    return sp.expand(expr)


def Chat_sq(i, mu):
    """(C_i^mu(cos(theta/2))/C_i^mu(1))^2 as a polynomial in t = sin^2(theta/2), from Gegenbauer polynomials"""
    Ci = sp.expand(sp.gegenbauer(i, mu, x))
    c1 = Ci.subs(x, 1)
    sq = sp.Poly(sp.expand((Ci / c1) ** 2), x)
    expr = 0
    for (e,), c in sq.terms():
        assert e % 2 == 0
        expr += c * (1 - t) ** (e // 2)
    return sp.expand(expr)


def hyp43(top, bottom, M):
    s_sum = 0
    for s in range(M + 1):
        num = sp.Integer(1)
        for a in top:
            num *= sp.rf(a, s)
        den = sp.factorial(s)
        for b in bottom:
            den *= sp.rf(b, s)
        s_sum += num / den
    return s_sum


def kappa(N, lam, i):
    M = N - i
    q = lambda j: sp.rf(lam + 1, j) / sp.factorial(j)
    K = (sp.rf(lam, N) * (lam + N) / (lam * sp.factorial(N))
         * (-1) ** i * sp.rf(-N, i) * sp.rf(N + lam, i) * sp.rf(lam / 2 + 1, i)
         / (sp.rf(lam + 1 + i, i) * sp.rf((lam + 1) / 2, i))
         * sp.rf(lam + half + i, M) / sp.rf(half, N))
    Phi1 = hyp43([-M, N + lam + i, lam + 1 + i, lam / 2 + 1 + i],
                 [lam + half + i, (lam + 1) / 2 + i, lam + 2 * i + 2], M)
    Phi1_second = None
    Psi_terms_positive = True
    if M >= 2:
        Psi = 0
        for s in range(M - 1):
            term = (sp.rf(-M, s) * sp.rf(2 - M, s) * sp.rf(1 + i, s) * sp.rf(lam / 2 + 1 + i, s)
                    / (sp.rf(lam + 2 * i + 2, s) * sp.rf(sp.Rational(3, 2) - M, s)
                       * sp.rf((3 - lam) / 2 - M, s) * sp.factorial(s)))
            if not term > 0:
                Psi_terms_positive = False
            Psi += term
        Phi1_second = (sp.rf((lam - 1) / 2, M) * sp.rf(-half, M)
                       / (sp.rf(lam + half + i, M) * sp.rf((lam + 1) / 2 + i, M)) * Psi)
    return K * (q(i) - q(N - 1)) * Phi1, K, Phi1, Phi1_second, Psi_terms_positive


def part_A():
    ok = True
    for m in range(1, 13):
        for j in range(0, m):
            N, lam = m - j, j + 1
            for k in range(0, N + 1):
                if lib.Q_coeffs(m, j)[k] != (j + 1) * T_coeff(N, lam, k):
                    ok = False
    report("A1 eq:QT  Q_j = (j+1) T_{m-j}^{j+1}, m <= 12 (exact)", ok)

    ok_dec = ok_second = ok_sign = ok_K = True
    cases = [(N, lam) for N in range(1, 7) for lam in
             (sp.Integer(2), sp.Integer(3), sp.Integer(4), sp.Integer(5), sp.Integer(7),
              sp.Rational(5, 2), sp.Rational(7, 3), sp.Rational(11, 10), sp.Rational(29, 4))]
    for N, lam in cases:
        mu = (lam + 1) / 2
        total = 0
        for i in range(N + 1):
            kap, K, Phi1, Phi1b, pos = kappa(N, lam, i)
            if not K > 0:
                ok_K = False
            M = N - i
            if Phi1b is not None and sp.simplify(Phi1 - Phi1b) != 0:
                ok_second = False
            if not pos:
                ok_second = False
            if M == 0 and not kap > 0:
                ok_sign = False
            if M == 1 and kap != 0:
                ok_sign = False
            if M >= 2 and not kap > 0:
                ok_sign = False
            total += kap * Chat_sq(i, mu)
        if sp.expand(total - T_poly(N, lam)) != 0:
            ok_dec = False
    report("A2 thm:squares  T = sum kappa_i Chat_i^2 with eq:kappa2, %d cases N<=6 (exact)" % len(cases), ok_dec)
    report("A3 eq:second  Whipple form of Phi_1, all terms of Psi positive (exact)", ok_second)
    report("A4 signs  K_i>0, kappa_N>0, kappa_{N-1}=0, kappa_i>0 (i<=N-2) (exact)", ok_sign and ok_K)

    # Whipple's transformation itself, generic rational parameters
    ok = True
    rnd = random.Random(5)
    for _ in range(40):
        M = rnd.randint(1, 5)
        a, b, c, d, e = [sp.Rational(rnd.randint(1, 40), rnd.randint(1, 9)) for _ in range(5)]
        f = a + b + c + 1 - d - e - M
        lhs = hyp43([-M, a, b, c], [d, e, f], M)
        try:
            rhs = (sp.rf(e - a, M) * sp.rf(f - a, M) / (sp.rf(e, M) * sp.rf(f, M))
                   * hyp43([-M, a, d - b, d - c], [d, a - e - M + 1, a - f - M + 1], M))
        except ZeroDivisionError:
            continue
        if rhs is sp.nan or lhs is sp.nan or sp.zoo in (lhs, rhs):
            continue
        if sp.simplify(lhs - rhs) != 0:
            ok = False
    report("A5 eq:whipple at 40 random rational parameter sets (exact)", ok)


# ---------------------------------------------------------------------------
# B. Proposition prop:elementary
# ---------------------------------------------------------------------------
def part_B():
    ok_g = ok_d = ok_chain = True
    for N in range(1, 10):
        for lam in (Fraction(3, 2), Fraction(2), Fraction(3), Fraction(11, 10), Fraction(17, 3), Fraction(40)):
            A = []
            for k in range(0, N + 1):
                num = Fraction(1)
                for i in range(N - k):
                    num *= (lam + 1 + i)
                    num /= (i + 1)
                for i in range(N + k):
                    num *= (lam + i)
                    num /= (i + 1)
                A.append(num)
            A.append(Fraction(0))
            rho = (lam - 1) / (N * (N + lam))
            g = [A[k] - A[k + 1] - rho * (k * A[k] + (k + 1) * A[k + 1]) for k in range(N + 1)]
            for k in range(N + 1):
                closed = A[k] * (N + k + 1 + rho * k * (2 * k * k + 2 * k - N)) / ((N - k + lam) * (N + k + 1))
                if closed != g[k]:
                    ok_g = False
            for k in range(N):
                l = N - k
                r = l ** 3 + k * l ** 2 - (2 * k + 1) * l + k * (k + 1) * (2 * k + 1)
                q = N * N - (3 * k + 1) * N + k * (2 * k + 1) * (k + 2)
                closed = (2 * (k + 1) * rho * A[k] * (r + (lam - 1) * q)
                          / ((N - k + lam) * (N + k + 1) * (N - k - 1 + lam) * (N + k + 2)))
                if closed != g[k] - g[k + 1]:
                    ok_d = False
                if r < 0 or q < 0:
                    ok_chain = False
            if not all(g[k] >= g[k + 1] for k in range(N)) or not g[N] > 0:
                ok_chain = False
    report("B1 closed form of g_k (exact, N<=9, 6 values of lambda)", ok_g)
    report("B2 closed form of g_k - g_{k+1} with r, q (exact)", ok_d)
    report("B3 g_0 >= ... >= g_N > 0 and r, q >= 0 (exact)", ok_chain)

    mp.mp.dps = 30
    worst = mp.inf
    for N in (1, 2, 5, 9):
        for lam in (mp.mpf("1.05"), mp.mpf(2), mp.mpf("3.5"), mp.mpf(12)):
            A = [mp.rf(lam + 1, N - k) / mp.factorial(N - k) * mp.rf(lam, N + k) / mp.factorial(N + k)
                 for k in range(N + 1)]
            T = lambda th: lib.cos_poly(A, th)
            expo = 2 * N * (N + lam) / (lam - 1)
            for i in range(0, 201):
                th = mp.pi * i / 200
                lower = T(0) * mp.cos(th / 2) ** expo if i < 200 else 0
                worst = min(worst, (T(th) - lower) / T(0))
    report("B4 prop:elementary lower bound on a grid (numerical)", worst > -mp.mpf(10) ** (-25),
           "min (T - bound)/T(0) = %s" % mp.nstr(worst, 5))


# ---------------------------------------------------------------------------
# C. Lemma hk, Lemma ode, Proposition monotone
# ---------------------------------------------------------------------------
def part_C():
    mp.mp.dps = 30
    rnd = random.Random(11)
    worst = 0
    for _ in range(12):
        p = mp.mpf(rnd.uniform(0.3, 6.5))
        k = rnd.randint(0, 7)
        y = mp.mpf(rnd.uniform(0.05, 2.0))
        a, b = lib.h_fun(p, k, y), lib.h_int(p, k, y)
        worst = max(worst, abs(a - b) / (abs(a) + abs(b) + mp.mpf(10) ** -20))
    report("C1 lem:hk series = integral, real p, also k > p (numerical)", worst < mp.mpf(10) ** -12,
           "max rel. diff %s" % mp.nstr(worst, 3))

    worst = 0
    for _ in range(12):
        p = mp.mpf(rnd.uniform(1, 6))
        kap = mp.mpf(rnd.uniform(0, 8))
        y = mp.mpf(rnd.uniform(0.2, 2.0))
        u = lambda yy: lib.u_fun(p, yy, kap)
        res = mp.diff(u, y, 2) - 2 * p * mp.coth(y) * mp.diff(u, y) + (p * p - kap * kap) * u(y)
        worst = max(worst, abs(res) / abs(u(y)))
    report("C2 lem:ode(i) residual (numerical)", worst < mp.mpf(10) ** -12, "max %s" % mp.nstr(worst, 3))

    # complete monotonicity of b(y;.) on (0, infinity): divided differences on random nodes
    mp.mp.dps = 60
    ok = True
    min_abs = mp.inf
    for trial in range(10):
        p = mp.mpf(rnd.uniform(1, 9))
        y = mp.mpf(rnd.uniform(0.05, 3.0))
        nodes = sorted(mp.mpf(rnd.uniform(0.01, 1.6 * float(p * p))) for _ in range(9))
        vals = [lib.b_fun(p, y, nu) for nu in nodes]
        dd = lib.divided_differences(nodes, vals)
        for j in range(1, len(dd)):
            if not (-1) ** j * dd[j] > 0:
                ok = False
        min_abs = min(min_abs, min(abs(v) for v in dd[1:]))
    report("C3 prop:monotone(i): (-1)^j b[nu_0..nu_j] > 0, j<=8, random nodes also above p^2 (numerical, 60 digits)",
           ok, "smallest |divided difference| %s" % mp.nstr(min_abs, 3))

    ok = True
    for _ in range(10):
        p = mp.mpf(rnd.uniform(1, 9))
        y = mp.mpf(rnd.uniform(0.05, 3.0))
        if abs(lib.b_fun(p, y, p * p)) > mp.mpf(10) ** -40 or not lib.b_fun(p, y, 0) > 0:
            ok = False
    report("C4 prop:monotone(ii): b(y;p^2)=0 and b(y;0)>0 (numerical)", ok)


# ---------------------------------------------------------------------------
# D. Theorem thm:kernel
# ---------------------------------------------------------------------------
def core_defect(n, p, y1, y2, thetas):
    m = n - 1
    L = [mp.log(lib.h_fun(p, k, y1) / lib.h_fun(p, k, y2)) for k in range(m + 1)]
    out = mp.inf
    for th in thetas:
        v = (mp.cosh(L[0]) - 1) + 2 * sum((1 - mp.mpf(k) / n) * (mp.cosh(L[k]) - 1) * mp.cos(k * th)
                                           for k in range(1, m + 1))
        out = min(out, v / (mp.cosh(L[0]) - 1 + mp.mpf(10) ** -40))
    return out


def part_D():
    mp.mp.dps = 30
    rnd = random.Random(3)
    worst = mp.inf
    for _ in range(40):
        n = rnd.randint(2, 9)
        m = n - 1
        p = mp.mpf(m) + mp.mpf(rnd.choice([0, 0, 0.001, 0.3, 1.7, 5.2]))
        y1 = mp.mpf(rnd.choice([0, 0.01, 0.3, 1.0, 2.5]))
        y2 = mp.mpf(rnd.choice([0.0, 0.02, 0.5, 1.5, 4.0]))
        if y1 == y2:
            continue
        thetas = [mp.pi * i / 60 for i in range(61)]
        worst = min(worst, core_defect(n, p, y1, y2, thetas))
    report("D1 thm:kernel, eq:toshow >= 0 for real p >= m, y1,y2 >= 0 incl. 0 (numerical)",
           worst > -mp.mpf(10) ** -20, "min of (lhs of eq:toshow)/(cosh L_0 - 1) = %s" % mp.nstr(worst, 5))


if __name__ == "__main__":
    part_A()
    part_B()
    part_C()
    part_D()
    print()
    print("FAILED: %s" % FAIL if FAIL else "all checks of part 1 passed")
    sys.exit(1 if FAIL else 0)
