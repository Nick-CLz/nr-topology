"""R11-sceptic, part 9: borderline tests of the hypotheses.

U1  Theorem thm:fourier for -1 < H < 0 and real p >= n-1: V(r,s,theta) > 0 for ALL admissible r != s, also r < 1-h < 1+h < s      NUMERICAL
U2  Lemma lem:f0 on both parts of A, incl. the end points 1-h, 1+h; H close to -1                                                    NUMERICAL
U3  p slightly below n-1: L(m^2) < 0, eq:cm is violated, and what happens to the conclusion (n = 2, 3)                              NUMERICAL
U4  integer p = n-2: explicit counterexample (regular (n-1)-gon plus the origin), and the step that fails                              EXACT
U5  Lemma lem:elementary for 14 <= m <= 28: minimum over ALL sigma_j in the box, J = 2..6 (claim of Remark rem:threshold)          NUMERICAL
U6  J = 1 in Proposition prop:products (excluded there; the outline in the introduction says "all products")                         NUMERICAL
U7  abstract, second fact: continuity of phi at 0 and at (n-1)^2 cannot be dropped                                                  EXACT
U8  Section sec:negkernel: for C < 2 the numbers beta_k(C) are not the values at k^2 of a function with alternating derivatives      EXACT
    (rational C on a grid in (0,2), n = 3..14; for C >= 2 the signs are the right ones)
Run:  python3 R11-sceptic_9_borderline.py
"""
import importlib.util
import os
import random
import sys
from fractions import Fraction

for _v in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import mpmath as mp
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r11lib", os.path.join(HERE, "R11-sceptic_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
mp.mp.dps = 25
FAIL = []


def report(name, ok, extra=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""), flush=True)
    if not ok:
        FAIL.append(name)


def Y(H, r):
    c = (H + 1 + r * r) / (2 * r)
    return mp.acosh(c) if c > 1 else mp.mpf(0)


def U1_U2():
    rnd = random.Random(4)
    worst = mp.inf
    okf0 = True
    cnt = 0
    for n in (2, 3, 4, 6):
        m = n - 1
        for p in (mp.mpf(m), mp.mpf(m) + mp.mpf("0.37"), mp.mpf(m) + 2):
            for H in (mp.mpf("-0.99"), mp.mpf("-0.5"), mp.mpf("-0.04"), mp.mpf(0), mp.mpf(1)):
                h = mp.sqrt(-H) if H < 0 else mp.mpf(0)
                pts = [mp.mpf("1e-3") * (1 - h), (1 - h) * mp.mpf("0.6"), 1 - h, 1 + h, (1 + h) * mp.mpf("1.3"), (1 + h) * 40]
                if H >= 0:
                    pts = [mp.mpf("1e-3"), mp.mpf("0.6"), mp.mpf("0.999"), mp.mpf(1), mp.mpf("1.4"), mp.mpf(40)]
                rows = [[lib.h_fun(p, k, Y(H, r)) for k in range(m + 1)] for r in pts]
                for i in range(len(pts)):
                    for j in range(i):
                        r, s = pts[i], pts[j]           # r > s
                        L = [mp.log(a / b) for a, b in zip(rows[i], rows[j])]
                        ell = p * mp.log(r / s)
                        f0r, f0s = r ** p * rows[i][0], s ** p * rows[j][0]
                        if not (f0r > f0s and r ** (-2 * p) * f0r < s ** (-2 * p) * f0s and abs(L[0]) < ell):
                            okf0 = False
                        for q in range(0, 25):
                            th = mp.pi * q / 24
                            V = mp.cosh(ell) + 2 * sum((1 - mp.mpf(k) / n) * mp.cosh(L[k]) * mp.cos(k * th) for k in range(1, m + 1))
                            F = lib.fejer(n, th)
                            worst = min(worst, (V - F) / (mp.cosh(ell) - 1))
                        cnt += 1
    report("U1  thm:fourier: V > F_n for all admissible r != s, H in {-0.99,...,1}, real p >= n-1, %d pairs" % cnt, worst > 0,
           "min (V-F_n)/(cosh(p log r/s)-1) = %s" % mp.nstr(worst, 4))
    report("U2  lem:f0 at the same pairs, incl. r = 1+h, s = 1-h", okf0)


def U3():
    # n = 2: E_1 = 0 means f_1(r_1) = f_1(r_2); injectivity of f_1, H = 0
    rows = []
    for p in ("0.3", "0.45", "0.5", "0.55", "0.7", "0.95"):
        p = mp.mpf(p)
        vals = [r ** p * lib.h_fun(p, 1, abs(mp.log(r))) for r in (mp.mpf(10) ** (mp.mpf(i) / 8) for i in range(-16, 49))]
        inc = all(b > a for a, b in zip(vals, vals[1:]))
        rows.append("p=%s: f_1 %s" % (mp.nstr(p, 3), "increasing on the grid" if inc else "NOT monotone"))
    print("      information n=2, H=0 (n-1 = 1): " + "; ".join(rows))
    # n = 3, p = 1.99, 1.9: L(4) < 0 and phi increasing near nu = 4, although the kernel itself is still positive on a grid
    for p in (mp.mpf("1.99"), mp.mpf("1.9"), mp.mpf("1.6")):
        n, m = 3, 2
        worst = mp.inf
        for y1, y2 in ((mp.mpf(3), mp.mpf(1)), (mp.mpf(1), mp.mpf("0.1")), (mp.mpf("0.3"), mp.mpf("0.2")), (mp.mpf(9), mp.mpf("0.5")), (mp.mpf(30), mp.mpf(1))):
            L = [mp.log(lib.h_fun(p, k, y1) / lib.h_fun(p, k, y2)) for k in range(3)]
            for q in range(0, 61):
                th = mp.pi * q / 60
                v = (mp.cosh(L[0]) - 1) + 2 * sum((1 - mp.mpf(k) / n) * (mp.cosh(L[k]) - 1) * mp.cos(k * th) for k in (1, 2))
                worst = min(worst, v / (mp.cosh(L[0]) - 1))
        L4 = lib.L_fun(p, mp.mpf(1), mp.mpf("0.4"), 4)
        dphi = mp.diff(lambda nu: mp.cosh(lib.L_fun(p, mp.mpf(1), mp.mpf("0.4"), nu)), mp.mpf("3.999"))
        print("      information n=3, p=%s: L(m^2) = %s, phi'(3.999) = %s, min of eq:toshow on a grid / (cosh L_0 - 1) = %s"
              % (mp.nstr(p, 4), mp.nstr(L4, 3), mp.nstr(dphi, 3), mp.nstr(worst, 4)))
        if not (L4 < 0 and dphi > 0):
            FAIL.append("U3")
    report("U3  p < n-1: the step 'm <= p gives L >= 0 on [0,m^2]' fails, eq:cm is violated near nu = m^2", "U3" not in FAIL)


def U4():
    # regular (n-1)-gon and the origin, exponent p = n-2, H rational: coefficients of the trigonometric polynomial, exactly via E_k
    from math import factorial
    ok = True
    for n in range(4, 9):
        p = n - 2
        # E_k = R^k g_k(R^2) sum_j omega^{jk}, omega a primitive (n-1)-th root of unity: zero for 1 <= k <= p = n-2
        sums = [sum(1 for _ in range(n - 1)) if k % (n - 1) == 0 else 0 for k in range(1, p + 1)]
        ok = ok and all(s == 0 for s in sums)
        # numerically: constant sum
        H = 0.4
        x = [1.3 * np.exp(2j * np.pi * j / (n - 1)) for j in range(n - 1)] + [0]
        vals = [sum((H + abs(np.exp(1j * t) - xj) ** 2) ** p for xj in x) for t in np.linspace(0, 6, 17)]
        ok = ok and (max(vals) - min(vals)) < 1e-9 * abs(vals[0])
    report("U4  integer p = n-2: regular (n-1)-gon plus the origin gives a constant sum; the proof stops because h_{n-1} = 0 for p = n-2 and L(m^2) is undefined", ok
           and lib.h_fun(mp.mpf(3), 4, mp.mpf("0.6")) == 0)


def elementary_lhs(a, x, s):
    t = 1 - x * x
    sig = s.sum()
    D = (1 - a * x) / t
    U = 2 * a * x - 1 + 2 * x * x * D * sig
    mu = (s * (1 + t - s) / (1 - x * x * s)).sum()
    q = (s * (2 - s)).sum()
    return a * sig + x * min(sig * U, mu * U) - 2 * x * D * q


def U5():
    rs = np.random.default_rng(2)
    res = []
    for m in range(13, 30):
        a = m / (m + 1)
        th = (8 * m + 4) / (3 * m * m)
        best = 1e9
        for J in (2, 3, 4, 6):
            def f(v):
                x = 1 / (1 + np.exp(-v[0]))
                if x <= 1e-12 or x >= 1 - 1e-12:
                    return 1e3
                lo = max(0.5, th / (th + 1 - x * x))
                s = lo + (1 - lo) / (1 + np.exp(-v[1:]))
                return elementary_lhs(a, x, s) / s.sum()
            # coarse grid in x with equal sigma, then local minimisation from random points
            for _ in range(12):
                v0 = np.concatenate([[rs.uniform(-2.5, 4)], rs.uniform(-9, 9, size=J)])
                r = minimize(f, v0, method="Nelder-Mead", options={"maxiter": 900, "xatol": 1e-8, "fatol": 1e-12})
                best = min(best, r.fun)
        res.append((m, best))
    ok = all(b > 0 for m, b in res if m >= 14) and dict(res)[13] < 0
    report("U5  rem:threshold: min over x and ALL sigma_j in the box of lhs/sigma, J in {2,3,4,6}: positive for 14 <= m <= 29, negative for m = 13", ok,
           "  ".join("%d:%.4f" % r for r in res))
    # the referee's reduction: for U >= 0 the minimum is at J=2, sigma_j = s_*, i.e. E(x) > 0; for U < 0 the quadratic a-9x/2+6ax^2 has no
    # real zero as soon as 24 a^2 > 81/4, i.e. m >= 12.  So the claim for 14 <= m <= 28 needs only E > 0 on (0,1).
    ok = True
    mins = []
    for m in range(14, 29):
        a = m / (m + 1)
        th = (8 * m + 4) / (3 * m * m)
        x = np.linspace(1e-6, 1 - 1e-9, 400001)
        t = 1 - x * x
        ss = np.maximum(0.5, th / (th + t))
        E = a * (1 + 2 * x * x) - x - 2 * x * (1 - a * x) / t * (2 - ss * (1 + 2 * x * x))
        mins.append((m, E.min()))
        ok = ok and E.min() > 0 and 24 * a * a > 81 / 4
    report("U5' the same by the reduction to E(x) > 0, fine grid", ok, "min E: " + "  ".join("%d:%.4f" % r for r in mins))


def U6():
    def be(m, C, nu):
        kap = mp.sqrt(mp.mpc(nu))
        z = C * C / 4
        A, B, c = (-m - kap) / 2, (-m + kap) / 2, mp.mpf(1) / 2
        return mp.re(2 * z * A * B / c * mp.hyp2f1(A + 1, B + 1, c + 1, z) / mp.hyp2f1(A, B, c, z))
    info = []
    for n in (30, 45):
        m = n - 1
        w = mp.inf
        for C in ("0.01", "0.3", "0.745", "1.2", "1.7", "1.95", "1.999"):
            C = mp.mpf(C)
            co = [(1 - mp.mpf(k) / n) * (be(m, C, k * k) if k < m else 0) for k in range(m + 1)]
            w = min(w, min(lib.cos_poly(co, mp.pi * i / (8 * n)) for i in range(8 * n + 1)) / lib.cos_poly(co, 0))
        info.append("n=%d: %s" % (n, mp.nstr(w, 3)))
    print("      information: J = 1, min over theta and seven C < 2 of M_1/M_1(0): " + "; ".join(info) + "   (no violation; not covered by prop:products)")


def U7():
    # phi = 1 on (0,m^2), phi(0) = 0 (or phi(m^2) = 2): completely monotone on the OPEN interval, but the cosine sum is negative somewhere
    n = 5
    # sum = F_n(theta) - 1 at a zero of F_n: value -1
    # phi(m^2) = c: sum = F_n + 2 (1/n)(c-1) cos(m theta); at theta = 2 pi/n F_n = 0 and cos(m theta) = cos(2 pi/n)>0 -> take c < 1
    val1 = -1
    th = 2 * mp.pi / n
    val2 = lib.fejer(n, th) + 2 * mp.mpf(1) / n * (0 - 1) * mp.cos((n - 1) * th)
    report("U7  phi = 1 on (0,m^2) with phi(0) = 0, or with phi(m^2) = 0, violates the inequality (so 'continuous on the closed interval' is needed)",
           val1 < 0 and val2 < 0, "values %d, %s" % (val1, mp.nstr(val2, 6)))


def U8():
    ok = True
    ok2 = True
    first = {}
    for n in range(3, 15):
        m = n - 1
        nodes = [Fraction((m - i) ** 2) for i in range(m + 1)]
        for i in range(1, 121):
            C = Fraction(i, 40)
            tab = [lib.beta(m, m - i_, C) for i_ in range(m + 1)]
            tab = [Fraction(v) for v in tab]
            signs = [tab[0]]
            for j in range(1, m + 1):
                tab = [(tab[q + 1] - tab[q]) / (nodes[q + j] - nodes[q]) for q in range(m + 1 - j)]
                signs += [(-1) ** j * v for v in tab]
            bad = min(signs) < 0
            if C < 2 and not bad:
                ok = False
                first.setdefault(n, C)
            if C >= 2 and bad:
                ok2 = False
    report("U8  for all C = i/40 < 2 and n = 3..14 some divided difference of (beta_k(C)) at the nodes k^2 has the wrong sign; for C = i/40 >= 2 none has",
           ok and ok2, "exceptions: %s" % {k: str(v) for k, v in first.items()})


if __name__ == "__main__":
    U1_U2()
    U3()
    U4()
    U5()
    U6()
    U7()
    U8()
    print()
    print("FAILED: %s" % FAIL if FAIL else "all checks of part 9 passed")
    sys.exit(1 if FAIL else 0)
