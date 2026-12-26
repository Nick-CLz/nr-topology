"""N5-falsify_g_wronskian.py -- the sign of b_o - b_e (step 3(a)) next to C = 2, and the limit C_2 -> 2 of the
slack ratio S/(cosh(m tau) - 1).

usage: python3 N5-falsify_g_wronskian.py m1 [m2 ...]

(1) For m-k odd, g_o := g_k/g_k'(0) is the odd solution for nu = k^2 with g_o ~ C, and g_e is the even solution
    with g_e(0) = 1.  Abel's formula for (C^2-4) g'' + (1-2m) C g' + (m^2-nu) g = 0 gives the Wronskian
        g_e g_o' - g_e' g_o = (1 - C^2/4)^(m-1/2),
    hence   d := b_o - b_e = C (1 - C^2/4)^(m-1/2) / (g_e g_o).                                          (W)
    (W) is tested where d can be formed by subtraction (C <= 1.9): the exact difference of beta_k(C) (rational)
    and b_e (1024-bit series, truncation below 2^-600) against the right-hand side (120 digits).
(2) Next to C = 2 the difference d is far below the truncation error of any feasible series, so its sign cannot
    be found by subtraction.  By (W) the sign of d is the sign of g_e, because g_o > 0 (positive coefficients).
    g_e(C;k^2) is evaluated on a grid of C in (0, 2] and at points next to 2 (and at C = 2, where it is compared
    with Gauss's value Gamma(1/2) Gamma(m+1/2)/(Gamma((m-k+1)/2) Gamma((m+k+1)/2))).
    Reported: the minimum of g_e, and the size of d from (W).
(3) The limit C_2 -> 2- of S/(cosh(m tau) - 1): there Lambda_k = L_k for all k, so S = cosh(m tau) - cosh L_0 with
    C_2 = 2, C_1 = 2 e^tau.  Its minimum over tau is compared with 1 - m^2/(2m-1)^2 (the value at tau -> 0).
"""
import importlib
import math
import os
import sys
import time
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
L = importlib.import_module("N5-falsify_lib")
import mpmath as mp

ms = [int(a) for a in sys.argv[1:]] or [29]
mp.mp.dps = 120


def fixed_to_mp(x, prec):
    return mp.mpf(x) * mp.mpf(2) ** (-prec)


for m in ms:
    t0 = time.time()
    gam = L.gamma_table(m)
    ks = [k for k in range(m) if (m - k) % 2 == 1]
    # ---- (1) the Wronskian identity ------------------------------------------------------------------
    worst = mp.mpf(0)
    dmin = (mp.inf, None)
    dmax = (-mp.inf, None)
    cnt = 0
    for C in (Fraction(1, 100), Fraction(1, 10), Fraction(1, 2), Fraction(149, 200), Fraction(1), Fraction(3, 2),
              Fraction(9, 5), Fraction(19, 10)):
        G, D = L.G_hom(m, C.numerator, C.denominator)
        qm = C.denominator ** m
        z = C * C / 4
        for k in ks:
            (g, h), = L.ge_series(m, k * k, z, prec=1024, tol_bits=600)
            d_direct = Fraction(D[k], G[k]) - Fraction(h, g)                  # beta_k - b_e, exact for the truncated series
            ge = fixed_to_mp(g, 1024)
            go = L.frac_to_mp(Fraction(G[k], qm)) / gam[k][(m - k - 1) // 2]   # g_k / (coefficient of C^1)
            zm = L.frac_to_mp(z)
            d_formula = L.frac_to_mp(C) * (1 - zm) ** m / mp.sqrt(1 - zm) / (ge * go)
            dd = L.frac_to_mp(d_direct)
            worst = max(worst, abs(dd / d_formula - 1))
            cnt += 1
            if dd < dmin[0]:
                dmin = (dd, (float(C), k))
            if dd > dmax[0]:
                dmax = (dd, (float(C), k))
    print("m = %d: (1) Wronskian identity d = C (1-C^2/4)^(m-1/2)/(g_e g_o) at %d points (C <= 1.9, all k with m-k odd):"
          % (m, cnt))
    print("        max relative deviation %s;  d ranges from %s (C = %g, k = %d) to %s (C = %g, k = %d)"
          % (mp.nstr(worst, 3), mp.nstr(dmin[0], 4), dmin[1][0], dmin[1][1], mp.nstr(dmax[0], 12), dmax[1][0], dmax[1][1]))
    # ---- (2) positivity of g_e on (0, 2] ----------------------------------------------------------------
    N = 200 if m <= 31 else (100 if m <= 60 else 50)
    grid = [Fraction(2 * j, N) for j in range(1, N + 1)]
    near = [Fraction(2) - Fraction(1, 10 ** e) for e in (2, 3, 4, 5, 6, 7, 9)]
    gmin = (mp.inf, None)
    npos = 0
    ntot = 0
    for C in grid + near:
        z = C * C / 4
        for k in ks:
            (g, h), = L.ge_series(m, k * k, z, prec=512, tol_bits=160)
            ge = fixed_to_mp(g, 512)
            ntot += 1
            if ge > 0:
                npos += 1
            if ge < gmin[0]:
                gmin = (ge, (float(C), k))
    # Gauss's value at C = 2
    gauss_dev = mp.mpf(0)
    for k in ks:
        (g, h), = L.ge_series(m, k * k, Fraction(1), prec=512, tol_bits=160)
        ge = fixed_to_mp(g, 512)
        ref = mp.gamma(mp.mpf(1) / 2) * mp.gamma(m + mp.mpf(1) / 2) / (mp.gamma(mp.mpf(m - k + 1) / 2) * mp.gamma(mp.mpf(m + k + 1) / 2))
        gauss_dev = max(gauss_dev, abs(ge / ref - 1))
    print("        (2) g_e(C;k^2) > 0 at %d of %d points (grid C = 2j/%d, and C = 2 - 10^-e, e = 2..9; all k with m-k odd);"
          % (npos, ntot, N))
    print("            min g_e = %s at C = %.10g, k = %d;  g_e(2;k^2) against Gauss's value: max relative deviation %s"
          % (mp.nstr(gmin[0], 6), gmin[1][0], gmin[1][1], mp.nstr(gauss_dev, 3)))
    # size of d from (W) next to 2
    line = []
    for C in near:
        z = C * C / 4
        G, D = L.G_hom(m, C.numerator, C.denominator)
        qm = C.denominator ** m
        lo, hi = mp.inf, -mp.inf
        for k in ks:
            (g, h), = L.ge_series(m, k * k, z, prec=512, tol_bits=160)
            ge = fixed_to_mp(g, 512)
            go = L.frac_to_mp(Fraction(G[k], qm)) / gam[k][(m - k - 1) // 2]
            zm = L.frac_to_mp(z)
            d = L.frac_to_mp(C) * (1 - zm) ** m / mp.sqrt(1 - zm) / (ge * go)
            lo, hi = min(lo, d), max(hi, d)
        line.append("2-%.0e: [%s, %s]" % (float(2 - C), mp.nstr(lo, 3), mp.nstr(hi, 3)))
    print("            d from (W), range over k, at C = " + ";  ".join(line))
    # ---- (3) the limit C_2 -> 2- of S/(cosh(m tau) - 1) -------------------------------------------------
    mp.mp.dps = 40
    g0 = lambda C: mp.fsum(gam[0][l] * C ** (m - 2 * l) for l in range(len(gam[0])))
    g02 = g0(mp.mpf(2))

    def ratio(lt):
        tau = mp.exp(lt)
        L0 = mp.log(g0(2 * mp.exp(tau)) / g02)
        return (mp.cosh(m * tau) - mp.cosh(L0)) / (mp.cosh(m * tau) - 1)
    lts = [mp.log(mp.mpf(10)) * (-5 + 4.5 * i / 300) for i in range(301)]          # tau from 1e-5 to 0.32
    vals = [ratio(lt) for lt in lts]
    i = min(range(len(vals)), key=lambda j: vals[j])
    a_, b_ = lts[max(i - 1, 0)], lts[min(i + 1, len(lts) - 1)]
    gr = (mp.sqrt(5) - 1) / 2
    for _ in range(60):
        c_ = b_ - gr * (b_ - a_)
        d_ = a_ + gr * (b_ - a_)
        if ratio(c_) < ratio(d_):
            b_ = d_
        else:
            a_ = c_
    lt = (a_ + b_) / 2
    limit0 = 1 - mp.mpf(m * m) / (2 * m - 1) ** 2
    print("        (3) C_2 = 2, C_1 = 2 e^tau: min over tau of (cosh(m tau) - cosh L_0)/(cosh(m tau) - 1) = %s at tau = %s (m tau = %s);"
          % (mp.nstr(ratio(lt), 9), mp.nstr(mp.exp(lt), 4), mp.nstr(m * mp.exp(lt), 4)))
    print("            value at tau -> 0: 1 - m^2/(2m-1)^2 = %s;  at tau = 1e-5: %s;  at tau = 0.32: %s"
          % (mp.nstr(limit0, 9), mp.nstr(vals[0], 9), mp.nstr(vals[-1], 9)))
    mp.mp.dps = 120
    print("        time %.1f s" % (time.time() - t0))
