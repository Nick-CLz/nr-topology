"""R11-sceptic, part 4: Proposition prop:products and its lemmas.

G1  Lemma lem:computation (symbolic, J = 3 generic factors)                       EXACT
G2  Lemma lem:elementary at random rational points, m >= 29                        EXACT
G3  where Lemma lem:elementary fails: m = 13 (the point of Remark rem:threshold),
    scan of m = 10..29, and the weights 1 (a = 0)                                  EXACT / NUMERICAL
G4  eq:ranges, G' < 0, the Gaussian lower bound and eq:poisson for concrete zeta   NUMERICAL
G5  M_J >= 0 from the definition, n = 30, 31, 41; information for n < 30           NUMERICAL
Run:  python3 R11-sceptic_4_products.py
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

mp.mp.dps = 30
FAIL = []


def report(name, ok, extra=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""))
    if not ok:
        FAIL.append(name)


def be(m, C, nu):
    C = mp.mpf(C)
    kap = mp.sqrt(mp.mpc(nu))
    z = C * C / 4
    a, b, c = (-m - kap) / 2, (-m + kap) / 2, mp.mpf(1) / 2
    F = mp.hyp2f1(a, b, c, z)
    dF = a * b / c * mp.hyp2f1(a + 1, b + 1, c + 1, z)
    return mp.re(2 * z * dF / F)


# ---------------------------------------------------------------------------
def G1():
    x, a, s0 = sp.symbols("x a sigma0")
    As = [sp.Function("A%d" % i)(x) for i in (1, 2, 3)]
    t = 1 - x ** 2
    A = As[0] * As[1] * As[2]
    omega = (1 - a * x) * A
    sig = sum(-t * sp.diff(Aj, x) / (2 * x * Aj) for Aj in As)
    D = (1 - a * x) / t
    U = 2 * a * x - 1 + 2 * x ** 2 * D * sig
    mu = s0 + (sig - s0) / x ** 2
    lhs = sp.diff(-sp.diff(omega, x) - 2 * s0 * x * omega, x)
    rhs = -2 * x * A / t * (a * sig + x * mu * U - 2 * x * D * (sig + t * sp.diff(sig, x) / (2 * x)))
    report("G1  lem:computation, eq:computation (symbolic, three generic factors)", sp.simplify(lhs - rhs) == 0)


def elementary_lhs(a, x, sigmas):
    t = 1 - x * x
    sigma = sum(sigmas)
    D = (1 - a * x) / t
    U = 2 * a * x - 1 + 2 * x * x * D * sigma
    mustar = sum(s * (1 + t - s) / (1 - x * x * s) for s in sigmas)
    q = sum(s * (2 - s) for s in sigmas)
    return a * sigma + x * min(sigma * U, mustar * U) - 2 * x * D * q


def s_star(m, x):
    t = 1 - x * x
    th = Fraction(8 * m + 4, 3 * m * m)
    return max(Fraction(1, 2), th / (th + t))


def G2():
    rnd = random.Random(2)
    worst = None
    cnt = 0
    for _ in range(12000):
        m = rnd.choice([29, 29, 29, 30, 31, 40, 64, 200, 5000, 10 ** 6])
        a = Fraction(m, m + 1)
        J = rnd.choice([2, 2, 2, 3, 4, 7, 20])
        kind = rnd.random()
        if kind < 0.15:
            x = Fraction(rnd.randint(1, 999), 10 ** 6)
        elif kind < 0.4:
            x = 1 - Fraction(rnd.randint(1, 9999), 10 ** rnd.randint(4, 9))
        else:
            x = Fraction(rnd.randint(1, 9999), 10 ** 4)
        lo = s_star(m, x)
        sig = []
        for _j in range(J):
            r = rnd.random()
            if r < 0.4:
                sig.append(lo)
            elif r < 0.55:
                sig.append(Fraction(1))
            else:
                sig.append(lo + (1 - lo) * Fraction(rnd.randint(0, 1000), 1000))
        val = elementary_lhs(a, x, sig)
        cnt += 1
        rel = val / sum(sig)
        if worst is None or rel < worst[0]:
            worst = (rel, m, J, x)
    report("G2  lem:elementary at %d random rational points, m >= 29, J in {2,...,20} (exact)" % cnt, worst[0] > 0,
           "min lhs/sigma = %.6f at m=%d, J=%d, x=%.6f" % (float(worst[0]), worst[1], worst[2], float(worst[3])))


def G3():
    # the point of Remark rem:threshold
    m = 13
    x = Fraction(12, 25)
    val = elementary_lhs(Fraction(m, m + 1), x, [Fraction(1, 2), Fraction(1, 2)])
    ok_range = s_star(m, x) == Fraction(1, 2)
    report("G3a rem:threshold: lem:elementary is false for m=13, J=2, sigma_j=1/2, x=12/25 (exact)", val < 0 and ok_range,
           "lhs = %s = %.6f" % (val, float(val)))
    # scan: smallest m for which the inequality survives a grid search with J=2, sigma_j = s_*
    first_ok = None
    res = []
    for m in range(10, 31):
        a = Fraction(m, m + 1)
        mn = None
        for i in range(1, 2000):
            x = Fraction(i, 2000)
            lo = s_star(m, x)
            for sig in ([lo, lo], [lo, Fraction(1)], [Fraction(1), Fraction(1)], [lo, lo, lo]):
                v = elementary_lhs(a, x, sig) / sum(sig)
                if mn is None or v < mn:
                    mn = v
        res.append((m, float(mn)))
        if mn > 0 and first_ok is None:
            first_ok = m
        if mn <= 0:
            first_ok = None
    print("      scan (x = i/2000, sigma_j in {s_*, 1}, J = 2, 3): min lhs/sigma for m = 10..30:")
    print("      " + "  ".join("%d:%.4f" % r for r in res))
    report("G3b the grid minimum is positive exactly for m >= 14 (so m >= 29 is not sharp, as the paper says)", first_ok == 14,
           "first m with positive minimum from there on: %s" % first_ok)
    # weights 1, i.e. a = 0
    val = elementary_lhs(Fraction(0), Fraction(1, 2), [Fraction(1), Fraction(1)])
    report("G3c with a = 0 (weights c_k replaced by 1) the inequality of lem:elementary fails (exact)", val < 0,
           "lhs = %s at x=1/2, J=2, sigma_j=1" % val)


# ---------------------------------------------------------------------------
def omega_fun(m, zetas):
    a = mp.mpf(m) / (m + 1)

    def A(xv):
        prod = mp.mpf(1)
        for z in zetas:
            prod *= be(m, z, m * m * xv * xv) if z < 2 else (1 - xv * xv)
        return prod

    return (lambda xv: (1 - a * xv) * A(xv)), A, a


def sigma_fun(m, zeta, nu):
    if zeta >= 2:
        return mp.mpf(1)
    f = lambda x_: be(m, zeta, x_)
    return -(m * m - nu) * mp.diff(f, nu) / f(nu)


def G4():
    ok_ranges = ok_G = ok_gauss = ok_poisson = True
    worstG = -mp.inf
    err_poisson = mp.mpf(0)
    cases = [(29, [0.5, 1.5]), (29, [0.05, 0.05]), (29, [1.99, 1.0, 2.0]), (30, [1.2, 3.0]), (29, [1.9, 1.9, 1.9, 0.3]),
             (36, [0.7, 2.0, 5.0, 1.1])]
    for m, zetas in cases:
        zetas = [mp.mpf(z) for z in zetas]
        om, A, a = omega_fun(m, zetas)
        th_m = mp.mpf(8 * m + 4) / (3 * m * m)
        sig0 = [sigma_fun(m, z, 0) for z in zetas]
        lam = 2 * sum(sig0)
        # eq:ranges
        for xv in (mp.mpf("0.05"), mp.mpf("0.3"), mp.mpf("0.6"), mp.mpf("0.9"), mp.mpf("0.99")):
            t = 1 - xv * xv
            for z, s0 in zip(zetas, sig0):
                s = sigma_fun(m, z, m * m * xv * xv)
                mu_j = s0 + (s - s0) / xv ** 2
                if z < 2:
                    ds = mp.diff(lambda x_: sigma_fun(m, z, m * m * x_ * x_), xv)
                    d_j = t * ds / (2 * xv)
                else:
                    d_j = mp.mpf(0)
                eps = mp.mpf(10) ** -18
                if not (max(mp.mpf(1) / 2, th_m / (th_m + t)) - eps <= s <= 1 + eps):
                    ok_ranges = False
                if not (s - eps <= mu_j <= s * (1 + t - s) / (1 - xv * xv * s) + eps):
                    ok_ranges = False
                if not (-eps <= d_j <= s * (1 - s) + eps):
                    ok_ranges = False
        # G' < 0 on (0,1), computed from omega directly
        G = lambda xv: -mp.diff(om, xv) - lam * xv * om(xv)
        for xv in (mp.mpf("0.02"), mp.mpf("0.2"), mp.mpf("0.5"), mp.mpf("0.8"), mp.mpf("0.97")):
            dG = mp.diff(G, xv)
            worstG = max(worstG, dG / A(xv))
            if not dG < 0:
                ok_G = False
        # Gaussian lower bound for the cosine transform, and eq:poisson
        what = lambda xi: mp.quad(lambda xv: om(xv) * mp.cos(xi * xv), mp.linspace(0, 1, 9))
        w0 = what(0)
        for xi in (mp.mpf(1), mp.mpf(4), mp.mpf(9)):
            if not what(xi) >= w0 * mp.e ** (-xi * xi / (2 * lam)):
                ok_gauss = False
        if m == 29 and len(zetas) == 2:
            # omega^(xi) = -omega'(0)/xi^2 + O(xi^-3), because omega'(1) = 0 for J >= 2; the tail |l| > L of the sum is therefore
            # -omega'(0)/(2 pi m)^2 (zeta(2,L+1+u) + zeta(2,L+1-u)) + O(L^-3), u = theta/(2 pi), and omega'(0) = -a A(0).
            # (An earlier version of this test cut the sum off at |l| <= 3 without the tail and failed for that reason only.)
            L = 3
            for theta in (mp.mpf("0.3"), mp.mpf("2.0")):
                u = theta / (2 * mp.pi)
                lhs = sum(om(mp.mpf(abs(k)) / m) * mp.cos(k * theta) for k in range(-m, m + 1))
                rhs = 2 * m * sum(what(m * (theta + 2 * mp.pi * l)) for l in range(-L, L + 1))
                rhs += 2 * m * a * A(mp.mpf(0)) / (2 * mp.pi * m) ** 2 * (mp.zeta(2, L + 1 + u) + mp.zeta(2, L + 1 - u))
                err_poisson = max(err_poisson, abs(lhs - rhs) / abs(lhs))
                if abs(lhs - rhs) > mp.mpf(10) ** -4 * abs(lhs):
                    ok_poisson = False
    report("G4a eq:ranges for sigma_j, mu_j, d_j (numerical, 6 choices of zeta, m in {29,30,36})", ok_ranges)
    report("G4b G' < 0 on (0,1), from omega by numerical differentiation", ok_G, "max G'/A = %s" % mp.nstr(worstG, 4))
    report("G4c omega^(xi) >= omega^(0) exp(-xi^2/(2 lambda)) at xi = 1, 4, 9", ok_gauss)
    report("G4d eq:poisson for omega built from b_e(zeta_j; m^2 x^2), |l| <= 3 plus the tail of -omega'(0)/xi^2", ok_poisson,
           "max rel. error %s" % mp.nstr(err_poisson, 3))


def tilde_beta_row(m, zeta):
    """the numbers tilde beta_k(zeta), k = 0..m"""
    if zeta < 2:
        return [be(m, zeta, k * k) if k < m else mp.mpf(0) for k in range(m + 1)]
    return [lib.beta(m, k, zeta) for k in range(m + 1)]


def MJ_min(n, zetas, ngrid=None):
    m = n - 1
    rows = [tilde_beta_row(m, mp.mpf(z)) for z in zetas]
    coeff = []
    for k in range(m + 1):
        prod = 1 - mp.mpf(k) / n
        for r in rows:
            prod *= r[k]
        coeff.append(prod)
    ngrid = ngrid or 6 * n
    mn = mp.inf
    for i in range(ngrid + 1):
        th = mp.pi * i / ngrid
        mn = min(mn, lib.cos_poly(coeff, th))
    return mn / lib.cos_poly(coeff, 0)


def G5():
    rnd = random.Random(4)
    worst = mp.inf
    cnt = 0
    for n in (30, 31, 41):
        for _ in range(10):
            J = rnd.choice([2, 2, 3, 4, 6])
            zetas = []
            for _j in range(J):
                r = rnd.random()
                if r < 0.6:
                    zetas.append(10 ** rnd.uniform(-2, 0.3) if rnd.random() < 0.8 else rnd.uniform(1.9, 1.9999))
                elif r < 0.7:
                    zetas.append(2.0)
                else:
                    zetas.append(2 + 10 ** rnd.uniform(-3, 1.5))
            zetas = [min(z, 1.99995) if z < 2 else z for z in zetas]
            worst = min(worst, MJ_min(n, zetas))
            cnt += 1
    report("G5a prop:products: M_J(theta; zeta) >= 0 from the definition, n in {30,31,41}, %d random zeta, J in {2,3,4,6}" % cnt,
           worst > -mp.mpf(10) ** -20, "min M_J(theta)/M_J(0) = %s" % mp.nstr(worst, 4))
    # information: the same quantity for n < 30, where the proposition is not claimed
    info = []
    for n in (3, 4, 5, 6, 8, 11, 14, 20, 29):
        w = mp.inf
        for _ in range(8):
            J = rnd.choice([2, 2, 3, 4])
            zetas = [10 ** rnd.uniform(-2, 0.3) for _j in range(J)]
            zetas = [min(z, 1.9999) for z in zetas]
            w = min(w, MJ_min(n, zetas))
        info.append("n=%d: %s" % (n, mp.nstr(w, 3)))
    print("      information (not claimed in the paper): min M_J/M_J(0) for n < 30, all zeta_j < 2: " + "; ".join(info))
    # J = 1 is excluded in the proposition; what happens there?
    info = []
    for n in (30, 41):
        w = min(MJ_min(n, [z]) for z in (0.05, 0.5, 1.0, 1.5, 1.95))
        info.append("n=%d: %s" % (n, mp.nstr(w, 3)))
    print("      information: J = 1 (excluded in prop:products): min M_1/M_1(0): " + "; ".join(info))


if __name__ == "__main__":
    G1()
    G2()
    G3()
    G4()
    G5()
    print()
    print("FAILED: %s" % FAIL if FAIL else "all checks of part 4 passed")
    sys.exit(1 if FAIL else 0)
