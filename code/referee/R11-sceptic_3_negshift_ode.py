"""R11-sceptic, part 3: the differential-equation lemmas of Section sec:negative.

F1  Lemma lem:even (i)-(iv), eq:bexp, eq:riccati
F2  Lemma lem:exponent (i)-(iv) and the auxiliary inequalities of its proof
F3  Lemma lem:bobe, eq:tildebeta
F4  Lemma lem:KC, second statement (exact), and monotonicity of beta_k
F5  Lemma lem:slack: the closed forms (exact) and S > 0 from the definition (numerical)
All NUMERICAL results use 40 digits; ranges are printed.
Run:  python3 R11-sceptic_3_negshift_ode.py
"""
import importlib.util
import os
import random
import sys
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r11lib", os.path.join(HERE, "R11-sceptic_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

mp.mp.dps = 40
FAIL = []


def report(name, ok, extra=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""))
    if not ok:
        FAIL.append(name)


# hypergeometric forms (derived by the referee from Lemma lem:even(i)):
#   g_e = 2F1((-m-k)/2, (-m+k)/2; 1/2; z),  g_o = C 2F1((1-m-k)/2, (1-m+k)/2; 3/2; z),  z = C^2/4, k = sqrt(nu)
def ge_hyp(m, C, nu):
    C = mp.mpf(C)
    kap = mp.sqrt(mp.mpc(nu))
    z = C * C / 4
    a, b, c = (-m - kap) / 2, (-m + kap) / 2, mp.mpf(1) / 2
    F = mp.hyp2f1(a, b, c, z)
    dF = a * b / c * mp.hyp2f1(a + 1, b + 1, c + 1, z)
    return mp.re(F), mp.re(2 * z * dF)


def go_hyp(m, C, nu):
    C = mp.mpf(C)
    kap = mp.sqrt(mp.mpc(nu))
    z = C * C / 4
    a, b, c = (1 - m - kap) / 2, (1 - m + kap) / 2, mp.mpf(3) / 2
    F = mp.hyp2f1(a, b, c, z)
    dF = a * b / c * mp.hyp2f1(a + 1, b + 1, c + 1, z)
    return mp.re(C * F), mp.re(C * F + C * 2 * z * dF)


def be(m, C, nu):
    v, d = ge_hyp(m, C, nu)
    return d / v


def bo(m, C, nu):
    v, d = go_hyp(m, C, nu)
    return d / v


def F1():
    rnd = random.Random(1)
    worst_series = worst_ode = worst_w = 0
    ok_iii = True
    for _ in range(30):
        m = rnd.choice([2, 3, 4, 7, 12, 29])
        C = mp.mpf(rnd.uniform(0.05, 1.95))
        nu = mp.mpf(rnd.uniform(-3 * m * m, m * (m + 1) - 0.01))
        v1, d1 = lib.g_even(m, C, nu)
        v2, d2 = ge_hyp(m, C, nu)
        w1, e1 = lib.g_odd(m, C, nu)
        w2, e2 = go_hyp(m, C, nu)
        worst_series = max(worst_series, abs(v1 - v2) / abs(v1), abs(d1 - d2) / (abs(d1) + 1), abs(w1 - w2) / abs(w1),
                           abs(e1 - e2) / abs(e1))
        for g in (lambda c: lib.g_even(m, c, nu)[0], lambda c: lib.g_odd(m, c, nu)[0]):
            res = (C * C - 4) * mp.diff(g, C, 2) + (1 - 2 * m) * C * mp.diff(g, C) + (m * m - nu) * g(C)
            worst_ode = max(worst_ode, abs(res) / (abs(g(C)) * (m * m + abs(nu) + 1)))
        # (iii)
        if not v1 >= (1 - C * C / 4) ** (mp.mpf(m) / 2) * (1 - mp.mpf(10) ** -30) or not w1 > 0:
            ok_iii = False
        # (iv) Wronskian  g_e g_o' - g_o g_e' = (1 - C^2/4)^(m-1/2)
        # (the two products are huge for nu << 0, so the error is measured relative to them)
        W = (v1 * e1 - w1 * d1) / C
        worst_w = max(worst_w, abs(W - (1 - C * C / 4) ** (m - mp.mpf(1) / 2)) / (abs(v1 * e1 / C) + 1))
    report("F1a lem:even(i): series = 2F1 form, and eq:odeC residual", worst_series < mp.mpf(10) ** -30 and worst_ode < mp.mpf(10) ** -25,
           "max diff %s, max residual %s" % (mp.nstr(worst_series, 3), mp.nstr(worst_ode, 3)))
    report("F1b lem:even(iii): g_e >= (1-C^2/4)^(m/2), g_o > 0, also for nu < 0 and nu near m(m+1)", ok_iii)
    report("F1c lem:even(iv): Wronskian", worst_w < mp.mpf(10) ** -28, "max error %s" % mp.nstr(worst_w, 3))

    # (ii) g_k is a positive multiple of g_e or g_o (exactly, in rational arithmetic, via the recurrence)
    ok = True
    for m in range(2, 13):
        for k in range(0, m + 1):
            co = lib.g_coeffs(m, k)
            for j in range(0, m + 1):
                lhs = 4 * (j + 1) * (j + 2) * co.get(j + 2, 0)
                rhs = ((m - j) ** 2 - k * k) * co.get(j, 0)
                if lhs != rhs:
                    ok = False
            if (m - k) % 2 == 0 and co.get(0, 0) <= 0:
                ok = False
            if (m - k) % 2 == 1 and co.get(1, 0) <= 0:
                ok = False
    report("F1d lem:even(ii): recurrence for the coefficients of g_k with nu = k^2 (exact, m <= 12)", ok)

    # eq:bexp
    worst = 0
    for m, nu in ((3, mp.mpf(2)), (9, mp.mpf(-5)), (29, mp.mpf(100))):
        v = m * m - nu
        for z in (mp.mpf(10) ** -4, mp.mpf(10) ** -5):
            C = 2 * mp.sqrt(z)
            e1 = be(m, C, nu) - (v * z - v * (v + 2 * m - 2) / 3 * z * z)
            e2 = bo(m, C, nu) - (1 + ((m - 1) ** 2 - nu) / 3 * z)
            worst = max(worst, abs(e1) / z ** 3 / (v ** 3 + 1), abs(e2) / z ** 2 / (v ** 2 + m ** 4))
    report("F1e eq:bexp: remainders are O(z^3), O(z^2)", worst < 10, "scaled remainder %s" % mp.nstr(worst, 3))

    # eq:riccati
    worst = 0
    for _ in range(12):
        m = rnd.choice([2, 5, 13, 29])
        C = mp.mpf(rnd.uniform(0.1, 1.9))
        nu = mp.mpf(rnd.uniform(-m * m, m * m))
        rho = 4 / C ** 2 - 1
        v = m * m - nu
        for bf in (be, bo):
            b = bf(m, C, nu)
            bdot = C * mp.diff(lambda c: bf(m, c, nu), C)
            worst = max(worst, abs(rho * bdot - (v - rho * b * b - (2 * m - 1 - rho) * b)) / (v + m))
    report("F1f eq:riccati for b_e and b_o", worst < mp.mpf(10) ** -25, "max residual %s" % mp.nstr(worst, 3))


def exponent_quantities(m, C, nu):
    v = m * m - nu
    rho = 4 / C ** 2 - 1
    f = lambda x_: be(m, C, x_)
    b = f(nu)
    db = mp.diff(f, nu)
    d2b = mp.diff(f, nu, 2)
    sigma = -v * db / b
    # d sigma / d nu
    dsigma = db / b - v * d2b / b + v * db * db / (b * b)
    return v, rho, b, db, sigma, dsigma


def F2():
    rnd = random.Random(7)
    margins = {"i_low": mp.inf, "i_up": mp.inf, "i_rb2": mp.inf, "ii_db": mp.inf, "ii_lo": mp.inf, "ii_hi": mp.inf,
               "iii": mp.inf, "iv_lo": mp.inf, "iv_hi": mp.inf, "f2": mp.inf, "eps<varpi": mp.inf}
    count = 0
    pts = []
    for m in (2, 3, 4, 7, 13, 20, 29, 45):
        for C in (0.02, 0.3, 0.8, 1.3, 1.7, 1.95, 1.995):
            for frac in (-40.0, -1.0, 0.0, 0.3, 0.8, 0.97, 0.9999):
                pts.append((m, mp.mpf(C), mp.mpf(frac) * m * m))
    for _ in range(60):
        m = rnd.choice([2, 3, 5, 8, 14, 29, 30, 60])
        pts.append((m, mp.mpf(rnd.uniform(0.01, 1.99)), mp.mpf(rnd.uniform(-2, 1)) * m * m))
    for m, C, nu in pts:
        if nu >= m * m:
            continue
        v, rho, b, db, sigma, dsigma = exponent_quantities(m, C, nu)
        count += 1
        c0 = mp.mpf(2 * m + 1) / 3
        margins["i_low"] = min(margins["i_low"], b / v)
        margins["i_up"] = min(margins["i_up"], (v / (rho + c0) - b) / v)
        margins["i_rb2"] = min(margins["i_rb2"], (v - rho * b * b) / v)
        margins["ii_db"] = min(margins["ii_db"], -db * 1)
        margins["ii_lo"] = min(margins["ii_lo"], sigma - mp.mpf(1) / 2)
        margins["ii_hi"] = min(margins["ii_hi"], 1 - sigma)
        margins["iii"] = min(margins["iii"], 3 * v / (8 * m + 4) - (1 / sigma - 1))
        margins["iv_lo"] = min(margins["iv_lo"], dsigma * v)
        margins["iv_hi"] = min(margins["iv_hi"], sigma * (1 - sigma) - dsigma * v)
        margins["f2"] = min(margins["f2"], (v - rho * b * b - m * b) / v)
        eps = 1 / sigma - 1
        varpi = b * mp.sqrt(rho / v)
        margins["eps<varpi"] = min(margins["eps<varpi"], varpi - eps)
    ok = all(val > 0 for val in margins.values())
    report("F2  lem:exponent (i)-(iv) and Steps 7, 8 at %d points, m in [2,60], 0.01<C<1.995, -40 m^2 <= nu < m^2" % count, ok,
           "minimal margins: " + ", ".join("%s=%s" % (k, mp.nstr(val, 3)) for k, val in margins.items()))


def F3():
    rnd = random.Random(9)
    lo = mp.inf
    hi = mp.inf
    pts = []
    for m in (2, 3, 6, 13, 29, 44):
        for C in (0.01, 0.4, 1.0, 1.6, 1.97, 1.999):
            for frac in (-10.0, 0.0, 0.5, 0.98, 1.0):
                pts.append((m, mp.mpf(C), mp.mpf(frac) * m * m))
    worst_formula = 0
    for m, C, nu in pts:
        ge, dge = ge_hyp(m, C, nu)
        go, dgo = go_hyp(m, C, nu)
        d = dgo / go - dge / ge
        # d is compared with the closed form C (1-C^2/4)^(m-1/2) / (g_e g_o) > 0 of the proof; the difference of the
        # two logarithmic derivatives itself can be below the working precision (e.g. 1e-130 for m=44, C=1.999)
        closed = C * (1 - C * C / 4) ** (m - mp.mpf(1) / 2) / (ge * go)
        worst_formula = max(worst_formula, abs(d - closed))
        lo = min(lo, closed)
        hi = min(hi, 1 - closed)
    report("F3a lem:bobe: 0 < b_o - b_e < 1 at %d points (nu <= m^2, incl. nu = m^2 and nu < 0)" % len(pts),
           lo > 0 and hi > 0 and worst_formula < mp.mpf(10) ** -30,
           "min d = %s, min 1-d = %s, |d - closed form| <= %s" % (mp.nstr(lo, 3), mp.nstr(hi, 3), mp.nstr(worst_formula, 3)))
    # eq:tildebeta at integer k: beta_k = b_e or b_o at nu = k^2
    worst = 0
    for m in (2, 5, 9, 14):
        for k in range(0, m + 1):
            for C in (mp.mpf("0.3"), mp.mpf("1.2"), mp.mpf("1.9")):
                bk = lib.beta(m, k, C)
                ref = be(m, C, k * k) if (m - k) % 2 == 0 else bo(m, C, k * k)
                worst = max(worst, abs(bk - ref))
    report("F3b beta_k = b_e(.;k^2) (m-k even) or b_o(.;k^2) (m-k odd) on (0,2)", worst < mp.mpf(10) ** -30,
           "max diff %s" % mp.nstr(worst, 3))
    # continuity of b_e(C; k^2) at C = 2 (not claimed in the paper; referee's remark): limit is (m^2-k^2)/(2m-1)
    m, k = 9, 4
    lim = be(m, mp.mpf(2) - mp.mpf(10) ** -12, k * k)
    print("      remark: b_e(2-0; k^2) = %s, beta_k(2) = %s  (m=9, k=4, m-k odd)" % (mp.nstr(lim, 12), mp.nstr(mp.mpf(m * m - k * k) / (2 * m - 1), 12)))


def F4():
    ok = True
    for m in range(2, 40):
        for k in range(0, m + 1):
            if lib.beta(m, k, Fraction(2)) != Fraction(m * m - k * k, 2 * m - 1):
                ok = False
    report("F4a lem:KC: beta_k(2) = (m^2-k^2)/(2m-1) (exact, m < 40)", ok)
    ok = True
    for m in (2, 5, 11, 28):
        for k in range(0, m + 1):
            prev = Fraction(lib.beta_limit0(m, k))
            for i in range(1, 400):
                C = Fraction(i, 40)
                cur = lib.beta(m, k, C)
                if cur < prev or cur > m - k:
                    ok = False
                prev = cur
    report("F4b beta_k nondecreasing, limit at 0 is 0/1 by parity, beta_k <= m-k (exact on a grid)", ok)


def slack_S(n, C1, C2):
    m = n - 1
    tau = mp.log(C1 / C2)
    two = mp.mpf(2)
    S = mp.cosh(m * tau)
    Lam = {}
    L = {}
    for k in range(0, m + 1):
        L[k] = mp.log(lib.g_val(m, k, C1)[0] / lib.g_val(m, k, C2)[0])
        if (m - k) % 2 == 0 or C2 >= 2:
            Lam[k] = L[k]
        else:
            top = min(C1, two)
            lam = mp.log(ge_hyp(m, top, k * k)[0] / ge_hyp(m, C2, k * k)[0])
            if C1 > 2:
                lam += mp.log(lib.g_val(m, k, C1)[0] / lib.g_val(m, k, two)[0])
            Lam[k] = lam
    S -= mp.cosh(Lam[0])
    for k in range(1, m):
        if (m - k) % 2 == 1:
            S -= 2 * (1 - mp.mpf(k) / n) * (mp.cosh(L[k]) - mp.cosh(Lam[k]))
    return S, L, Lam, tau


def F5():
    ok = True
    for m in range(7, 400):
        n = m + 1
        bb0 = Fraction(m * m, 2 * m - 1)
        js = [j for j in range(1, m) if j % 2 == 1]
        Sigma2 = Fraction(sum(j * (j + 1) for j in js), n)
        Sigma1 = sum(Fraction(j + 1, n) * Fraction(m * m - (m - j) ** 2, 2 * m - 1) for j in js)
        if not Sigma2 <= Fraction(m * m * (2 * m + 3), 12 * n):
            ok = False
        if not Sigma1 <= Sigma2:
            ok = False
        e1 = m * (m - bb0) - Fraction(m * m * (2 * m + 3), 6 * n)
        if e1 != Fraction(m * m * (2 * m * m - 4 * m - 3), 6 * n * (2 * m - 1)) or e1 <= 0:
            ok = False
        e2 = (m * m - bb0 * bb0) / 2 - Fraction(m * m * (2 * m + 3), 6 * n)
        if e2 != Fraction(m ** 3 * (m * m - 7 * m + 1), 6 * n * (2 * m - 1) ** 2) or e2 <= 0:
            ok = False
    report("F5a lem:slack: the two closed forms and their positivity, 7 <= m < 400 (exact)", ok)

    rnd = random.Random(21)
    worst = mp.inf
    cnt = 0
    viol_order = False
    for n in (8, 9, 10, 14, 30, 31, 47):
        for _ in range(14):
            C2 = mp.mpf(10) ** rnd.uniform(-2.5, 0.6)
            C1 = C2 * mp.mpf(10) ** rnd.uniform(0.001, 1.2)
            S, L, Lam, tau = slack_S(n, C1, C2)
            cnt += 1
            worst = min(worst, S / (mp.cosh((n - 1) * tau) - 1))
            for k in L:
                if not (-mp.mpf(10) ** -30 <= Lam[k] <= L[k] + mp.mpf(10) ** -30 and L[k] <= (n - 1 - k) * tau + mp.mpf(10) ** -30):
                    viol_order = True
    report("F5b lem:slack: S > 0 from the definition eq:slack, n in {8,9,10,14,30,31,47}, %d pairs C1 > C2" % cnt,
           worst > 0, "min S/(cosh(m tau)-1) = %s" % mp.nstr(worst, 4))
    report("F5c eq:LamL: 0 <= Lambda_k <= L_k <= (m-k) tau at the same points", not viol_order)
    # how sharp is n >= 8?  (S may still be positive for smaller n; this is information only)
    info = []
    for n in (3, 4, 5, 6, 7):
        w = mp.inf
        for _ in range(40):
            C2 = mp.mpf(10) ** rnd.uniform(-2.5, 0.3)
            C1 = C2 * mp.mpf(10) ** rnd.uniform(0.001, 1.0)
            S, L, Lam, tau = slack_S(n, C1, C2)
            w = min(w, S / (mp.cosh((n - 1) * tau) - 1))
        info.append("n=%d: %s" % (n, mp.nstr(w, 3)))
    print("      information: min S/(cosh(m tau)-1) over random pairs for n < 8 (not claimed): " + "; ".join(info))


if __name__ == "__main__":
    F1()
    F2()
    F3()
    F4()
    F5()
    print()
    print("FAILED: %s" % FAIL if FAIL else "all checks of part 3 passed")
    sys.exit(1 if FAIL else 0)
