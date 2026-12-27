"""R11-sceptic, part 6: the end of the chain of Theorem thm:negshift, tested from the definitions.

H1  Lemma lem:stieltjes: b(y;nu) = (p^2-nu) int rho_y(s)/(s+nu) ds, real p >= 1, nu >= 0 incl. nu=0 and nu > p^2   NUMERICAL
H2  Lemma lem:KC: hat K_C(k) = coth(y) int rho_y(s)/(s+k^2) ds and beta_k = (m^2-k^2) hat K_C(k)                  NUMERICAL
H3  Theorem thm:kernelneg: V(C1,C2,theta) > 0; hunt with a local minimiser over (C1, C2, theta)                     NUMERICAL
H4  the infinitesimal form  m^2 + 2 sum c_k beta_k(C)^2 cos k theta > 0  (C1 -> C2), n = 3..61                       NUMERICAL
H5  V >= F_n + M + S (Lemma lem:decomp) and S > 0 (Lemma lem:slack), M >= 0 from the definitions, n >= 8            NUMERICAL
H6  eq:poisson with the exact tail of the l-sum (repairs the test G4d of part 4, whose truncation was too crude)     NUMERICAL
Run:  python3 R11-sceptic_6_kernel.py
"""
import importlib.util
import os
import random
import sys

for _v in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import mpmath as mp
import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r11lib", os.path.join(HERE, "R11-sceptic_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

FAIL = []


def report(name, ok, extra=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""), flush=True)
    if not ok:
        FAIL.append(name)


# ---------------------------------------------------------------------------
def rho_density(p, y, s):
    """varrho_y(s) of Lemma lem:stieltjes"""
    kappa = 1j * mp.sqrt(s)
    w = mp.e ** (-2 * y)
    psi = 2 ** p * mp.e ** (-kappa * y) * (1 - w) ** (-p) * mp.hyp2f1(-p, kappa - p, kappa + 1, w)
    return 4 ** p * mp.sqrt(s) / (mp.pi * (s + p * p) * abs(psi) ** 2)


def stieltjes(p, y, nu):
    # substitution s = x^2; the density behaves like sqrt(s) at 0 and s^{-1/2} * const/(s) at infinity
    f = lambda x: 2 * x * rho_density(p, y, x * x) / (x * x + nu)
    pts = [0, mp.mpf(1) / 2, 1, 2, 4, 8, 16, 32, 64]
    head = mp.quad(f, pts)
    # tail: x = 1/u
    tail = mp.quad(lambda u: f(1 / u) / u ** 2, [0, mp.mpf(1) / 128, mp.mpf(1) / 64])
    return head + tail


def H1():
    mp.mp.dps = 20
    worst = 0
    for p, y, nu in ((mp.mpf(1), mp.mpf("0.7"), 0), (mp.mpf("2.5"), mp.mpf("0.4"), mp.mpf(3)), (mp.mpf(4), mp.mpf("1.1"), mp.mpf(0)),
                     (mp.mpf("3.3"), mp.mpf("0.8"), mp.mpf(20)), (mp.mpf(6), mp.mpf("0.5"), mp.mpf(25))):
        lhs = lib.b_fun(p, y, mp.mpf(nu))
        rhs = (p * p - nu) * stieltjes(p, y, mp.mpf(nu))
        worst = max(worst, abs(lhs - rhs) / abs(lhs))
    report("H1  lem:stieltjes at 5 points, real p, nu = 0, nu < p^2 and nu > p^2", worst < mp.mpf(10) ** -8, "max rel. error %s" % mp.nstr(worst, 3))


def H2():
    mp.mp.dps = 20
    worst = 0
    for m, C in ((4, mp.mpf("2.3")), (6, mp.mpf(3)), (3, mp.mpf("2.05"))):
        y = mp.acosh(C / 2)
        for k in range(0, m):
            khat = mp.coth(y) * stieltjes(mp.mpf(m), y, mp.mpf(k * k))
            worst = max(worst, abs(lib.beta(m, k, C) - (m * m - k * k) * khat) / lib.beta(m, k, C))
    report("H2  lem:KC  beta_k(C) = (m^2-k^2) hat K_C(k), C > 2", worst < mp.mpf(10) ** -8, "max rel. error %s" % mp.nstr(worst, 3))


# ---------------------------------------------------------------------------
class Fast:
    """double precision evaluation of log g_k(C) for all k (all terms positive, so no cancellation)"""

    def __init__(self, n):
        self.n = n
        self.m = m = n - 1
        self.c = 1 - np.arange(m + 1) / n
        self.tab = []
        for k in range(m + 1):
            l = np.arange((m - k) // 2 + 1)
            lg = gammaln(m + 1) - gammaln(l + 1) - gammaln(l + k + 1) - gammaln(m - 2 * l - k + 1)
            self.tab.append((m - 2 * l - k, lg))

    def logg(self, logC):
        out = np.empty(self.m + 1)
        for k, (d, lg) in enumerate(self.tab):
            v = lg + d * logC
            mx = v.max()
            out[k] = mx + np.log(np.exp(v - mx).sum())
        return out

    def beta(self, logC):
        out = np.empty(self.m + 1)
        for k, (d, lg) in enumerate(self.tab):
            v = lg + d * logC
            w = np.exp(v - v.max())
            out[k] = (d * w).sum() / w.sum()
        return out

    def V_norm(self, logC1, logC2, thetas):
        """V / (cosh(m tau) - 1 + F_n-scale): returns min over thetas of (V)/(cosh m tau) and of (V-F_n)/(cosh m tau -1)"""
        m, n = self.m, self.n
        tau = logC1 - logC2
        L = self.logg(logC1) - self.logg(logC2)
        k = np.arange(1, m + 1)
        cs = np.cos(np.outer(thetas, k))
        # cosh L - 1 = 2 sinh^2(L/2), scaled by exp(-m tau) to avoid overflow
        sc = m * tau
        chm = lambda x: 0.5 * (np.exp(x / 1.0 - sc) + np.exp(-x - sc)) - np.exp(-sc) if sc > 1 else 2 * np.sinh(x / 2) ** 2
        base = chm(np.array([m * tau]))[0]
        val = base + 2 * (cs * (self.c[1:] * chm(L[1:]))).sum(axis=1)
        F = 1 + 2 * (cs * self.c[1:]).sum(axis=1)
        if sc > 1:
            total = val + F * np.exp(-sc)
            top = base + np.exp(-sc)
        else:
            total = val + F
            top = base + 1
        return (val / base), (total / top)


def H3():
    rnd = random.Random(12)
    rng_info = []
    worst = 1e9
    worst_excess = 1e9
    for n in (3, 4, 5, 6, 7, 8, 11, 14, 20, 28, 29, 30, 31, 45, 61, 90):
        F = Fast(n)
        thetas = np.linspace(0, np.pi, 24 * n + 1)
        best = (1e9, None)
        for _ in range(60 if n < 40 else 25):
            lc2 = rnd.uniform(-6, 2)
            lc1 = lc2 + 10 ** rnd.uniform(-3, 0.7)
            ex, tot = F.V_norm(lc1, lc2, thetas)
            i = int(np.argmin(ex))
            if ex[i] < best[0]:
                best = (ex[i], (lc1, lc2, thetas[i]))
            worst = min(worst, tot.min())

        def obj(z):
            lc2, d, th = z
            d = np.exp(d)
            return F.V_norm(lc2 + d, lc2, np.array([th]))[0][0]

        lc1, lc2, th = best[1]
        r = minimize(obj, [lc2, np.log(lc1 - lc2), th], method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-7, "fatol": 1e-12})
        rng_info.append((n, min(best[0], r.fun), np.exp(r.x[0]), np.exp(r.x[1]), r.x[2]))
        worst_excess = min(worst_excess, r.fun, best[0])
    report("H3  thm:kernelneg: V > 0 and even V > F_n, random search plus local minimisation, 16 values of n in [3,90]",
           worst > 0 and worst_excess > 0,
           "min (V-F_n)/(cosh(m tau)-1) = %.3e, min V/cosh(m tau) = %.3e" % (worst_excess, worst))
    print("      minimisers (n: value, C2, tau, theta): " + "; ".join("%d: %.2e, %.3f, %.3f, %.3f" % t for t in rng_info))


def H4():
    worst = (1e9, None)
    per_n = []
    for n in range(3, 62):
        F = Fast(n)
        m = n - 1
        thetas = np.linspace(0, np.pi, 16 * n + 1)
        cs = np.cos(np.outer(thetas, np.arange(1, m + 1)))
        wn = (1e9, None)
        for lc in np.concatenate([np.linspace(-7, 0.69, 60), np.linspace(0.6932, 3, 12)]):
            b = F.beta(lc)
            val = (m * m + 2 * (cs * (F.c[1:] * b[1:] ** 2)).sum(axis=1)) / (m * m)
            i = int(np.argmin(val))
            if val[i] < wn[0]:
                wn = (val[i], (np.exp(lc), thetas[i]))
        per_n.append((n, wn[0]))
        if wn[0] < worst[0]:
            worst = (wn[0], (n,) + wn[1])
    report("H4  infinitesimal kernel m^2 + 2 sum c_k beta_k^2 cos k theta > 0, all n in [3,61]", worst[0] > 0,
           "minimum/m^2 = %.4f at (n, C, theta) = (%d, %.4f, %.4f)" % ((worst[0],) + worst[1]))
    print("      per n (every 6th): " + "  ".join("%d:%.3f" % t for t in per_n[::6]))


def be_hyp(m, C, nu):
    C = mp.mpf(C)
    kap = mp.sqrt(mp.mpc(nu))
    z = C * C / 4
    a, b, c = (-m - kap) / 2, (-m + kap) / 2, mp.mpf(1) / 2
    return mp.re(mp.hyp2f1(a, b, c, z))


def H5():
    mp.mp.dps = 40
    rnd = random.Random(8)
    ok = True
    mnM = mnS = mnV = mp.inf
    cnt = 0
    for n in (8, 9, 13, 14, 22, 30, 31, 37):
        m = n - 1
        for _ in range(7):
            lc2 = rnd.uniform(-4, 1.0)
            lc1 = lc2 + 10 ** rnd.uniform(-2, 0.3)
            C1, C2 = mp.e ** mp.mpf(lc1), mp.e ** mp.mpf(lc2)
            tau = mp.log(C1 / C2)
            L, Lam = [], []
            for k in range(m + 1):
                Lk = mp.log(lib.g_val(m, k, C1)[0] / lib.g_val(m, k, C2)[0])
                L.append(Lk)
                if (m - k) % 2 == 0 or C2 >= 2:
                    Lam.append(Lk)
                else:
                    top = min(C1, mp.mpf(2))
                    lam = mp.log(be_hyp(m, top, k * k) / be_hyp(m, C2, k * k))
                    if C1 > 2:
                        lam += mp.log(lib.g_val(m, k, C1)[0] / lib.g_val(m, k, mp.mpf(2))[0])
                    Lam.append(lam)
            c = [1 - mp.mpf(k) / n for k in range(m + 1)]
            S = mp.cosh(m * tau) - mp.cosh(Lam[0]) - 2 * sum(c[k] * (mp.cosh(L[k]) - mp.cosh(Lam[k]))
                                                             for k in range(1, m) if (m - k) % 2 == 1)
            top = mp.cosh(m * tau) - 1
            for i in range(0, 8 * n + 1):
                th = mp.pi * i / (8 * n)
                cosk = [mp.cos(k * th) for k in range(m + 1)]
                Fn = 1 + 2 * sum(c[k] * cosk[k] for k in range(1, m + 1))
                M = (mp.cosh(Lam[0]) - 1) + 2 * sum(c[k] * (mp.cosh(Lam[k]) - 1) * cosk[k] for k in range(1, m + 1))
                V = mp.cosh(m * tau) + 2 * sum(c[k] * mp.cosh(L[k]) * cosk[k] for k in range(1, m + 1))
                if V - Fn - M - S < -mp.mpf(10) ** -30 * top:
                    ok = False
                mnM = min(mnM, M / top)
                mnV = min(mnV, (V - Fn) / top)
            mnS = min(mnS, S / top)
            cnt += 1
    report("H5  V >= F_n + M + S, M >= 0, S > 0 from the definitions, 8 values of n in [8,37], %d pairs" % cnt,
           ok and mnM > -mp.mpf(10) ** -30 and mnS > 0,
           "minima relative to cosh(m tau)-1:  M %s,  S %s,  V-F_n %s" % (mp.nstr(mnM, 3), mp.nstr(mnS, 3), mp.nstr(mnV, 3)))


def H6():
    """omega = (1-ax)(1-x^2)^J, exact cosine transforms; the l-sum is corrected by the tail of -omega'(0)/xi^2 + omega'(1) cos(xi)/xi^2"""
    worst = 0
    for m, J, theta in ((29, 2, mp.mpf("0.3")), (29, 2, mp.mpf(2)), (5, 3, mp.mpf("1.1")), (7, 1, mp.mpf("0.9")), (12, 1, mp.mpf("2.5"))):
        mp.mp.dps = 90
        a = mp.mpf(m) / (m + 1)
        co = [mp.mpf(0)] * (2 * J + 2)
        for i in range(J + 1):
            c = mp.binomial(J, i) * (-1) ** i
            co[2 * i] += c
            co[2 * i + 1] -= a * c

        def what(xi):
            I = [mp.sin(xi) / xi]
            K = [(1 - mp.cos(xi)) / xi]
            for j in range(1, len(co)):
                I.append((mp.sin(xi) - j * K[j - 1]) / xi)
                K.append((-mp.cos(xi) + j * I[j - 1]) / xi)
            return mp.fsum(c * q for c, q in zip(co, I))

        om = lambda x: mp.polyval(co[::-1], x)
        d0, d1 = co[1], mp.fsum(j * co[j] for j in range(1, len(co)))
        lhs = mp.fsum(om(mp.mpf(abs(k)) / m) * mp.cos(k * theta) for k in range(-m, m + 1))
        Lmax = 60
        rhs = 2 * m * mp.fsum(what(m * (theta + 2 * mp.pi * l)) for l in range(-Lmax, Lmax + 1))
        u = theta / (2 * mp.pi)
        tail = (d1 * mp.cos(m * theta) - d0) / (m * 2 * mp.pi) ** 2 * (mp.zeta(2, Lmax + 1 + u) + mp.zeta(2, Lmax + 1 - u))
        worst = max(worst, abs(lhs - rhs - 2 * m * tail) / abs(lhs))
    report("H6  eq:poisson incl. the factor 2m, omega'(1) = 0 and omega'(1) != 0, tail corrected", worst < mp.mpf(10) ** -5,
           "max rel. error %s" % mp.nstr(worst, 3))


if __name__ == "__main__":
    H1()
    H2()
    H3()
    H4()
    H5()
    H6()
    print()
    print("FAILED: %s" % FAIL if FAIL else "all checks of part 6 passed")
    sys.exit(1 if FAIL else 0)
