"""R11-sceptic, part 8: symbolic verification (all parameters free) of the displayed identities on which the inequality chains rest.

S1  Proposition prop:elementary: closed forms of g_k, g_k - g_{k+1} (N, k, lambda free); discriminant of q; r
S2  Lemma lem:even / eq:riccati / eq:bexp (series in z with m, nu free)
S3  Lemma lem:exponent, Steps 2-9: every displayed derivative formula (rho, v, b, eta, eps, eps_v, m free)
S4  Lemma lem:bobe
S5  Lemma lem:slack (m, tau_1, tau_2 free)
S6  Lemma lem:elementary (x, delta, w, m free)
S7  the case n <= 4, |r eta'| <= 1, d log C/d log r, the threshold remark
All EXACT (sympy).     Run:  python3 R11-sceptic_8_symbolic.py
"""
import sys

import sympy as sp

FAIL = []


def zero(name, *exprs):
    """every expression must vanish separately"""
    ok = all(sp.simplify(sp.together(expr)) == 0 for expr in exprs)
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok:
        FAIL.append(name)
        print("       ", [sp.simplify(expr) for expr in exprs])


def true(name, cond):
    ok = bool(cond)
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok:
        FAIL.append(name)


def S1():
    N, k, lam, A = sp.symbols("N k lambda A", positive=True)
    ratio = lambda k_: (N - k_) * (N + k_ + lam) / ((N - k_ + lam) * (N + k_ + 1))
    rho = (lam - 1) / (N * (N + lam))
    A0, A1 = A, A * ratio(k)
    A2 = A1 * ratio(k + 1)
    g = lambda kk, a, b: a - b - rho * (kk * a + (kk + 1) * b)
    gk, gk1 = g(k, A0, A1), g(k + 1, A1, A2)
    zero("S1a g_k closed form", gk - A * (N + k + 1 + rho * k * (2 * k ** 2 + 2 * k - N)) / ((N - k + lam) * (N + k + 1)))
    l = N - k
    r = l ** 3 + k * l ** 2 - (2 * k + 1) * l + k * (k + 1) * (2 * k + 1)
    q = N ** 2 - (3 * k + 1) * N + k * (2 * k + 1) * (k + 2)
    zero("S1b g_k - g_{k+1} closed form", gk - gk1 - 2 * (k + 1) * rho * A * (r + (lam - 1) * q)
         / ((N - k + lam) * (N + k + 1) * (N - k - 1 + lam) * (N + k + 2)))
    zero("S1c discriminant of q", (3 * k + 1) ** 2 - 4 * k * (2 * k + 1) * (k + 2) - (1 - 2 * k - 11 * k ** 2 - 8 * k ** 3))
    zero("S1d g_N = A_N (N+1)/(N+lambda)", gk.subs(k, N) - A * (N + 1) / (N + lam))
    j, m = sp.symbols("j m", positive=True)
    zero("S1e exponent 2N(N+lambda)/(lambda-1) = 2n(m-j)/j for lambda=j+1, N=m-j",
         (2 * N * (N + lam) / (lam - 1)).subs({lam: j + 1, N: m - j}) - 2 * (m + 1) * (m - j) / j)


def S2():
    m, nu, z, v = sp.symbols("m nu z v")
    # series of g_e, g_o/C up to z^3
    ge = 1 + sum(z ** s / sp.factorial(2 * s) * sp.prod([(m - 2 * i) ** 2 - nu for i in range(s)]) for s in range(1, 5))
    go = 1 + sum(z ** s / sp.factorial(2 * s + 1) * sp.prod([(m - 1 - 2 * i) ** 2 - nu for i in range(s)]) for s in range(1, 5))
    be = sp.series(2 * z * sp.diff(ge, z) / ge, z, 0, 4).removeO()
    bo = sp.series(1 + 2 * z * sp.diff(go, z) / go, z, 0, 4).removeO()
    V = m ** 2 - nu
    zero("S2a eq:bexp for b_e to order z^2", be.coeff(z, 0), be.coeff(z, 1) - V, be.coeff(z, 2) + V * (V + 2 * m - 2) / 3)
    zero("S2b eq:bexp for b_o to order z", bo.coeff(z, 0) - 1, bo.coeff(z, 1) - ((m - 1) ** 2 - nu) / 3)
    # Riccati: rho bdot = v - rho b^2 - (2m-1-rho) b,  rho = 1/z - 1, to order z^2
    for name, b in (("b_e", be), ("b_o", bo)):
        rho = 1 / z - 1
        res = sp.expand(sp.series(sp.expand(rho * 2 * z * sp.diff(b, z) - V + rho * b ** 2 + (2 * m - 1 - rho) * b), z, 0, 3).removeO())
        zero("S2c eq:riccati for %s as a power series, orders z^-1..z^2" % name, sp.simplify(res))
    # leading terms used in the proof of lem:exponent, from b_e (three orders)
    eta = sp.expand(-sp.diff(be, nu))
    c0 = (2 * m + 1) / 3
    f1 = sp.series(V / (1 / z - 1 + c0) - be, z, 0, 3).removeO()
    zero("S2d f_1 = v^2 z^2/3 + O(z^3)", sp.expand(f1 - V ** 2 * z ** 2 / 3))
    eps = sp.series(sp.cancel(sp.together(be / z)) / (V * sp.expand(eta / z)) - 1, z, 0, 3).removeO()
    zero("S2e eps = v z/3 + O(z^2)", eps.coeff(z, 0), eps.coeff(z, 1) - V / 3)
    epsv = -sp.diff(eps, nu)
    f3 = sp.expand(sp.simplify(eps / V - epsv))
    zero("S2f f_3 = (2v/45) z^2 + O(z^3)", f3.coeff(z, 0), f3.coeff(z, 1), f3.coeff(z, 2) - 2 * V / 45)


def S3():
    m, rho, v, b, eta, e, ev = sp.symbols("m rho v b eta epsilon epsilon_v", positive=True)
    rhod = -2 * (rho + 1)
    bd = (v - rho * b ** 2 - (2 * m - 1 - rho) * b) / rho                       # eq:riccati
    zero("S3.0 rho-dot = -2(rho+1)", sp.diff(4 / sp.Symbol("C") ** 2 - 1, sp.Symbol("C")) * sp.Symbol("C") + 2 * (4 / sp.Symbol("C") ** 2))
    # eq:eta = d/dv of eq:riccati
    zero("S3.2 eq:eta", rho * ((1 - 2 * rho * b * eta - (2 * m - 1 - rho) * eta) / rho) + (2 * rho * b + 2 * m - 1 - rho) * eta - 1)
    etad = (1 - (2 * rho * b + 2 * m - 1 - rho) * eta) / rho
    vp = b * sp.sqrt(rho / v)
    vpd = bd * sp.sqrt(rho / v) + b * rhod / (2 * rho) * sp.sqrt(rho / v)
    zero("S3.3 eq:varpi (first form)", rho * vpd - sp.sqrt(rho / v) * (v - rho * b ** 2 - 2 * m * b))
    zero("S3.3 eq:varpi (second form)", rho * vpd - (sp.sqrt(rho * v) * (1 - vp ** 2) - 2 * m * vp))
    c0 = (2 * m + 1) / 3
    b0 = v / (rho + c0)
    f1d = -v * rhod / (rho + c0) ** 2 - bd.subs(b, b0)
    zero("S3.4 rho f_1-dot at a zero of f_1", rho * f1d - v * (rho * v + c0 * (4 * m - 4) / 3) / (rho + c0) ** 2)
    # rho b^2 < v b - c0 b^2 <= v^2/(4 c0) = 3 v^2/(8m+4)
    zero("S3.4 v^2/(4c_0) - (v b - c_0 b^2) is a square", v ** 2 / (4 * c0) - (v * b - c0 * b ** 2) - c0 * (b - v / (2 * c0)) ** 2)
    zero("S3.4 v^2/(4c_0) = 3v^2/(8m+4)", v ** 2 / (4 * c0) - 3 * v ** 2 / (8 * m + 4))
    # eps = b/(v eta) - 1, i.e. eta = b/(v(1+e))
    et = b / (v * (1 + e))
    epsd = (bd / (v * eta) - b * etad / (v * eta ** 2)).subs(eta, et)
    zero("S3.5 eq:eps", rho * epsd - (1 + e) * (rho * b - v * e / b))
    zero("S3.5 derivative of 1-eps at eps=1", -epsd.subs(e, 1) - 2 * (v - rho * b ** 2) / (rho * b))
    e0 = 3 * v / (8 * m + 4)
    zero("S3.6 derivative of eps_0-eps at eps=eps_0", -epsd.subs(e, e0) - (1 + e0) * (v * e0 - rho * b ** 2) / (rho * b))
    # f_2 = v - rho b^2 - m b;  at a zero v = rho b^2 + m b
    v2 = rho * b ** 2 + m * b
    f2d = (-rhod * b ** 2 - 2 * rho * b * bd - m * bd).subs(v, v2)
    zero("S3.7 rho f_2-dot at a zero of f_2", rho * f2d - m * b * (2 * rho * b + m - 1 - rho))
    zero("S3.7 rho + 2c_0 - m - 1 = rho + (m-1)/3", 2 * c0 - m - 1 - (m - 1) / 3)
    # Step 8: at eps = varpi
    w = sp.symbols("varpi", positive=True)
    bw = w * sp.sqrt(v / rho)
    diff8 = (rho * vpd - rho * epsd.subs(e, w)).subs(b, bw)
    zero("S3.8 rho d(varpi-eps) at eps = varpi", diff8 - 2 * sp.sqrt(rho / v) * (v - rho * bw ** 2 - m * bw))
    # Step 9: eps_v; differentiate eq:eps with respect to v (b_v = eta, eps_v = ev)
    rhs = (1 + e) * (rho * b - v * e / b)
    rhs_v = sp.diff(rhs, v) + sp.diff(rhs, b) * et + sp.diff(rhs, e) * ev
    NN = v / b * (1 + 2 * e) - rho * b
    zero("S3.9 eq:epsv", rhs_v + NN * ev - (rho * b ** 2 / v - e ** 2) / b)
    f3 = e / v - ev
    f3d_rho = rhs / v - rhs_v
    zero("S3.9 eq:f3", f3d_rho + NN * f3 - 2 * e ** 2 / b)
    s = 1 / (1 + e)
    zero("S3.9 sigma^2 eps/v = sigma(1-sigma)/v", s ** 2 * e / v - s * (1 - s) / v)


def S4():
    m, rho, v, be, d, z = sp.symbols("m rho v b_e d z")
    bd = lambda b: (v - rho * b ** 2 - (2 * m - 1 - rho) * b)
    zero("S4a equation for d = b_o - b_e", bd(be + d) - bd(be) + d * (rho * (2 * be + d) + 2 * m - 1 - rho))
    zero("S4b derivative of 1-d at d=1", (d * (rho * (2 * be + d) + 2 * m - 1 - rho)).subs(d, 1) - (2 * rho * be + 2 * m - 1))
    # d = 1 + ((m-1)^2 - nu) z/3 - v z = 1 - (2v+2m-1) z/3
    zero("S4c expansion of d", ((m - 1) ** 2 - (m ** 2 - v)) / 3 - v + (2 * v + 2 * m - 1) / 3)


def S5():
    m, t1, t2 = sp.symbols("m tau_1 tau_2", positive=True)
    n = m + 1
    bb0 = m ** 2 / (2 * m - 1)
    B = bb0 * t1 + m * t2
    h = (m - bb0) * t1
    zero("S5a m tau = B + h", m * (t1 + t2) - B - h)
    zero("S5b h = m(m-1)/(2m-1) tau_1", h - m * (m - 1) / (2 * m - 1) * t1)
    zero("S5c h(B+h/2) = tau_1[((m^2-bb0^2)/2) tau_1 + m(m-bb0) tau_2]", h * (B + h / 2) - t1 * ((m ** 2 - bb0 ** 2) / 2 * t1 + m * (m - bb0) * t2))
    t = sp.symbols("t")
    zero("S5d (1/2n) int_0^m t(t+1) dt", sp.integrate(t * (t + 1), (t, 0, m)) / (2 * n) - m ** 2 * (2 * m + 3) / (12 * n))
    zero("S5e first closed form", m * (m - bb0) - m ** 2 * (2 * m + 3) / (6 * n) - m ** 2 * (2 * m ** 2 - 4 * m - 3) / (6 * n * (2 * m - 1)))
    zero("S5f second closed form", (m ** 2 - bb0 ** 2) / 2 - m ** 2 * (2 * m + 3) / (6 * n) - m ** 3 * (m ** 2 - 7 * m + 1) / (6 * n * (2 * m - 1) ** 2))
    true("S5g both positive for m >= 7", all((2 * mm * mm - 4 * mm - 3) > 0 and (mm * mm - 7 * mm + 1) > 0 for mm in range(7, 50))
         and max(sp.Poly(m ** 2 - 7 * m + 1, m).nroots()) < 7 and max(sp.Poly(2 * m ** 2 - 4 * m - 3, m).nroots()) < 7)


def S6():
    x, a, d, w, m, s, th = sp.symbols("x a delta w m varsigma vartheta", positive=True)
    t = 1 - x ** 2
    R_ = sp.Rational
    zero("S6a 1+t-s-(1-x^2 s) = t(1-s)", 1 + t - s - (1 - x ** 2 * s) - t * (1 - s))
    zero("S6b 1+t-s <= 3/2 (1-x^2 s) iff (1-2s) - x^2(2-3s) <= 0", 2 * (1 + t - s - R_(3, 2) * (1 - x ** 2 * s)) - ((1 - 2 * s) - x ** 2 * (2 - 3 * s)))
    D = (1 - a * x) / t
    zero("S6c case U<0", a - R_(3, 2) * x * (1 - 2 * a * x - 2 * x ** 2 * D) - 3 * x * D - (a - R_(9, 2) * x + 6 * a * x ** 2))
    true("S6c' 81/4 < 24 (29/30)^2", R_(81, 4) < 24 * R_(29, 30) ** 2)
    sg, s2 = sp.symbols("Sigma Sigma_2", positive=True)
    U = 2 * a * x - 1 + 2 * x ** 2 * D * sg
    zero("S6d case U>=0", a * sg + x * sg * U - 2 * x * D * (2 * sg - s2) - (sg * (a * (1 + 2 * x ** 2) - x) - 2 * x * D * (2 * sg - s2 - x ** 2 * sg ** 2)))
    E = a * (1 + 2 * x ** 2) - x - 2 * x * D * (2 - R_(1, 2) * (1 + 2 * x ** 2))
    P = 1 - 3 * x + x ** 2 + 4 * x ** 3
    Rr = 1 + 4 * x ** 2 - 4 * x ** 4
    zero("S6e tE = (1-x)P - delta R", (t * E - ((1 - x) * P - d * Rr)).subs(a, 1 - d))
    zero("S6f R = 2-(2x^2-1)^2", Rr - 2 + (2 * x ** 2 - 1) ** 2)
    zero("S6g tangents at 3/7", (x ** 2 - (R_(6, 7) * x - R_(9, 49)) - (x - R_(3, 7)) ** 2),
         (x ** 3 - (R_(27, 49) * x - R_(54, 343)) - (x - R_(3, 7)) ** 2 * (x + R_(6, 7))))
    zero("S6h resulting bound of P", 1 - 3 * x + (R_(6, 7) * x - R_(9, 49)) + 4 * (R_(27, 49) * x - R_(54, 343)) - (R_(64, 343) + R_(3, 49) * x))
    true("S6i values", P.subs(x, R_(3, 5)) == R_(53, 125) and P.subs(x, R_(5, 6)) == R_(163, 108) and Rr.subs(x, R_(5, 6)) == R_(599, 324)
         and sp.diff(P, x).subs(x, R_(3, 7)) == R_(3, 49))
    true("S6j the three bounds of tE", R_(2, 5) * R_(64, 343) == R_(128, 1715) and R_(128, 1715) - R_(1, 15) > 0
         and R_(1, 6) * R_(53, 125) - R_(1, 15) == R_(1, 250) and R_(4, 3) * R_(163, 108) - R_(599, 324) == R_(53, 324))
    # (4m+2)/(3m^2) > (4/3)/(m+1)
    zero("S6k (4m+2)(m+1) - 4m^2 = 6m+2", (4 * m + 2) * (m + 1) - 4 * m ** 2 - (6 * m + 2))
    true("S6l theta_29 = 236/2523 < 1/10", R_(8 * 29 + 4, 3 * 29 ** 2) == R_(236, 2523) and R_(236, 2523) < R_(1, 10))
    zero("S6m 2 - s_*(1+2x^2) with s_*=1/(1+w)", (2 - (1 + 2 * x ** 2) / (1 + w)) - (2 * w + 2 * t - 1) / (1 + w))
    zero("S6n 2xD = 2x/(1+x) + 2 delta x^2/t", (2 * x * D - 2 * x / (1 + x) - 2 * d * x ** 2 / t).subs(a, 1 - d))
    zero("S6o delta/theta_m = 3m^2/((m+1)(8m+4))", (1 / (m + 1)) / ((8 * m + 4) / (3 * m ** 2)) - 3 * m ** 2 / ((m + 1) * (8 * m + 4)))
    true("S6p numbers of case (b)", R_(14, 5) * R_(29, 30) - 1 == R_(128, 75) and 1 + R_(22, 5) * R_(3, 8) == R_(53, 20)
         and R_(128, 75) - R_(53, 20) * R_(3, 5) == R_(7, 60) and (R_(11, 5) - 1) / 2 == R_(3, 5))
    true("S6q 3m^2/((m+1)(8m+4)) < 3/8", sp.simplify((m + 1) * (8 * m + 4) - 8 * m ** 2 - 12 * m - 4) == 0)


def S7():
    r, h, beta, m = sp.symbols("r h beta m", positive=True)
    C = (h + r ** 2) / r
    zero("S7a d log C/d log r = (r^2-h)/(r^2+h), h = H+1", r * sp.diff(sp.log(C), r) - (r ** 2 - h) / (r ** 2 + h))
    eta = sp.log(beta / r + (1 - beta) * r)
    zero("S7b r eta'", r * sp.diff(eta, r) - ((1 - beta) * r - beta / r) / ((1 - beta) * r + beta / r))
    x = sp.Rational(1, 2)
    a = m / (m + 1)
    D = (1 - a * x) / (1 - x ** 2)
    U = 2 * a * x - 1 + 2 * x ** 2 * D
    zero("S7c rem:threshold: value (m-13)/(6(m+1)) at J=2, sigma=1/2, x=1/2", a + x * U - 2 * x * D * sp.Rational(3, 2) - (m - 13) / (6 * (m + 1)))
    true("S7c' the point is admissible exactly for m >= 4 (theta_m <= t = 3/4), and U > 0 there",
         [mm for mm in range(1, 14) if sp.Rational(8 * mm + 4, 3 * mm * mm) <= sp.Rational(3, 4)] == list(range(4, 14)) and all(U.subs(m, mm) > 0 for mm in range(4, 14)))
    y = sp.symbols("y")
    zero("S7d cosh(m l)-1 >= m^2 (cosh l - 1): series coefficients m^{2i} >= m^2", sp.series(sp.cosh(m * y) - 1 - m ** 2 * (sp.cosh(y) - 1), y, 0, 6).removeO()
         - (m ** 4 - m ** 2) * y ** 4 / 24)


if __name__ == "__main__":
    for f in (S1, S2, S3, S4, S5, S6, S7):
        f()
    print()
    print("FAILED: %s" % FAIL if FAIL else "all checks of part 8 passed")
    sys.exit(1 if FAIL else 0)
