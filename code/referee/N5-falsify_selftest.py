"""N5-falsify_selftest.py -- checks of the library N5-falsify_lib.py against independent formulas.

1. g_k from the closed coefficients vs the Laurent expansion of (C + w + 1/w)^m (exact).
2. g_k(2) = binom(2m, m+k), beta_k(2) = (m^2-k^2)/(2m-1) (exact).
3. g_k solves (C^2-4) g'' + (1-2m) C g' + (m^2-k^2) g = 0 (exact, polynomial identity).
4. V from the exact rational coefficients vs V from the definition with log and cosh (60 digits).
5. The power series of g_e vs mpmath.hyp2f1, vs the polynomial g_k/g_k(0) (m-k even), and the
   Gauss value at C = 2; the nu-derivatives vs numerical differentiation.
"""
import importlib
import math
import random
import sys
import os
from fractions import Fraction
from math import comb, factorial
import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
L = importlib.import_module("N5-falsify_lib")

random.seed(20261226)
ok = True


def check(name, cond, extra=""):
    global ok
    print(("PASS " if cond else "FAIL ") + name + (" " + extra if extra else ""))
    if not cond:
        ok = False


# 1. Laurent expansion
def laurent(m, C):
    # coefficients of w^j, j=-m..m of (C + w + 1/w)^m, exact
    co = {0: Fraction(1)}
    for _ in range(m):
        nw = {}
        for j, v in co.items():
            nw[j] = nw.get(j, 0) + C * v
            nw[j + 1] = nw.get(j + 1, 0) + v
            nw[j - 1] = nw.get(j - 1, 0) + v
        co = nw
    return co


bad = 0
for m in (2, 3, 7, 14, 29, 30):
    for C in (Fraction(3, 7), Fraction(745, 1000), Fraction(2), Fraction(31, 10)):
        co = laurent(m, C)
        g = L.g_exact(m, C)
        for k in range(m + 1):
            if co[k] != g[k]:
                bad += 1
check("1. g_k = [w^k](C+w+1/w)^m exactly (6 values of m, 4 of C)", bad == 0)

# 2. C = 2
bad = 0
for m in (2, 5, 29, 30, 45):
    g = L.g_exact(m, Fraction(2))
    b = L.beta_exact(m, Fraction(2))
    for k in range(m + 1):
        if g[k] != comb(2 * m, m + k) or b[k] != Fraction(m * m - k * k, 2 * m - 1):
            bad += 1
check("2. g_k(2) = binom(2m,m+k), beta_k(2) = (m^2-k^2)/(2m-1)", bad == 0)

# 3. ODE for the polynomial g_k (coefficientwise)
bad = 0
for m in (2, 3, 8, 29, 30):
    gam = L.gamma_table(m)
    for k in range(m + 1):
        q = [0] * (m + 3)
        for l, c in enumerate(gam[k]):
            q[m - 2 * l - k] = c
        for j in range(m + 1):
            # coefficient of C^j: j(j-1) q_j - 4 (j+2)(j+1) q_{j+2} + (1-2m) j q_j + (m^2-k^2) q_j
            r = j * (j - 1) * q[j] - 4 * (j + 2) * (j + 1) * q[j + 2] + (1 - 2 * m) * j * q[j] + (m * m - k * k) * q[j]
            if r != 0:
                bad += 1
check("3. (C^2-4)g'' + (1-2m)Cg' + (m^2-k^2)g = 0 for g = g_k", bad == 0)

# 4. V two ways
mp.mp.dps = 60
worst = mp.mpf(0)
for m in (5, 14, 29, 30, 45):
    for _ in range(4):
        C2 = Fraction(random.randint(1, 4000), 1000)
        C1 = C2 * Fraction(random.randint(1001, 3000), 1000)
        th = random.uniform(0, 3.2)
        A, rho = L.V_coeffs(m, C1, C2)
        v1 = L.V_mp(m, A, th, dps=60)[0]
        v2 = L.V_direct_mp(m, C1, C2, th, dps=60)
        worst = max(worst, abs(v1 - v2) / abs(L.frac_to_mp(A[0])))
check("4. V (exact coefficients) = V (definition), relative to cosh(m tau)", worst < mp.mpf(10) ** (-50),
      "max deviation %s" % mp.nstr(worst, 3))

# 5. even solution
mp.mp.dps = 60
worst = mp.mpf(0)
worstb = mp.mpf(0)
maxbits = 0
for m in (2, 3, 7, 14, 29, 30, 45, 100):
    for _ in range(6):
        C = mp.mpf(random.uniform(0.01, 1.99))
        nu = mp.mpf(random.uniform(0, m * m))
        z = C * C / 4
        kap = mp.sqrt(nu)
        ref = mp.hyp2f1(-(m + kap) / 2, -(m - kap) / 2, mp.mpf(1) / 2, z)
        refd = 2 * z * (m * m - nu) / 2 * mp.hyp2f1(1 - (m + kap) / 2, 1 - (m - kap) / 2, mp.mpf(3) / 2, z)
        info = {}
        (g, h), = L.ge_series(m, nu, z, prec=640, info=info)
        maxbits = max(maxbits, info['maxterm_bits'])
        mp.mp.prec = 640
        gg = mp.mpf(g) * mp.mpf(2) ** (-640)
        hh = mp.mpf(h) * mp.mpf(2) ** (-640)
        mp.mp.dps = 60
        worst = max(worst, abs(gg - ref) / abs(ref))
        worstb = max(worstb, abs(hh - refd) / abs(refd))
check("5a. series g_e = 2F1(-(m+kappa)/2,-(m-kappa)/2;1/2;C^2/4) (mpmath), relative", worst < mp.mpf(10) ** (-45),
      "max dev g %s, C g' %s; largest term 2^%d" % (mp.nstr(worst, 3), mp.nstr(worstb, 3), maxbits))

# polynomial class
worst = mp.mpf(0)
for m in (7, 14, 29, 30):
    for k in range(m % 2, m + 1, 2):
        C = Fraction(random.randint(1, 1999), 1000)
        z = C * C / 4
        gk = L.g_exact(m, C)[k]
        gk0 = Fraction(factorial(m), factorial((m - k) // 2) * factorial((m + k) // 2))
        (g, h), = L.ge_series(m, k * k, z, prec=512)
        val = Fraction(g, 1 << 512)
        dev = abs(val - gk / gk0) / (gk / gk0)
        worst = max(worst, L.frac_to_mp(dev))
check("5b. g_e(.;k^2) = g_k/g_k(0) for m-k even", worst < mp.mpf(10) ** (-100), "max dev %s" % mp.nstr(worst, 3))

# Gauss value at C = 2 (z = 1) and limit b_e(2;nu) = (m^2-nu)/(2m-1)
worst = mp.mpf(0)
worstb = mp.mpf(0)
for m in (14, 29, 30, 45):
    for nu in (0, 1, (m - 1) ** 2, Fraction(m * m, 3), m * m - 1, 4):
        (g, h), = L.ge_series(m, nu, 1, prec=640, tol_bits=200)
        mp.mp.prec = 640
        gg = mp.mpf(g) * mp.mpf(2) ** (-640)
        hh = mp.mpf(h) * mp.mpf(2) ** (-640)
        mp.mp.dps = 60
        nuf = L.frac_to_mp(Fraction(nu))
        kap = mp.sqrt(nuf)
        ref = mp.gamma(mp.mpf(1) / 2) * mp.gamma(m + mp.mpf(1) / 2) / (mp.gamma((m + 1 + kap) / 2) * mp.gamma((m + 1 - kap) / 2))
        worst = max(worst, abs(gg - ref) / abs(ref))
        worstb = max(worstb, abs(hh / gg - (m * m - nuf) / (2 * m - 1)))
check("5c. g_e(2;nu) = Gamma(1/2)Gamma(m+1/2)/(Gamma((m+1+kappa)/2)Gamma((m+1-kappa)/2)); b_e(2;nu) = (m^2-nu)/(2m-1)",
      worst < mp.mpf(10) ** (-40) and worstb < mp.mpf(10) ** (-35),
      "max dev %s, %s" % (mp.nstr(worst, 3), mp.nstr(worstb, 3)))

# nu-derivatives vs central differences of the series itself (step 1e-8 in nu, 60-digit arithmetic)
worst1 = mp.mpf(0)
worst2 = mp.mpf(0)
for m in (14, 29, 45):
    for _ in range(4):
        C = Fraction(random.randint(50, 1950), 1000)
        nu = Fraction(random.randint(1, m * m * 1000 - 1), 1000)
        z = C * C / 4
        b, b1, b2, g = L.be_mp(m, nu, z, prec=640, nder=2)
        hstep = Fraction(1, 10 ** 12)
        bp, _ = L.be_mp(m, nu + hstep, z, prec=640)
        bm, _ = L.be_mp(m, nu - hstep, z, prec=640)
        mp.mp.dps = 80
        d1 = (bp - bm) / (2 * L.frac_to_mp(hstep))
        d2 = (bp - 2 * b + bm) / L.frac_to_mp(hstep) ** 2
        worst1 = max(worst1, abs(d1 - b1) / abs(b1))
        worst2 = max(worst2, abs(d2 - b2) / abs(b2))
        mp.mp.dps = 60
check("5d. db_e/dnu and d2b_e/dnu2 from the differentiated series vs central differences",
      worst1 < mp.mpf(10) ** (-18) and worst2 < mp.mpf(10) ** (-10),
      "max rel dev %s, %s" % (mp.nstr(worst1, 3), mp.nstr(worst2, 3)))


# 6. fast path: three-term recurrence in k and double precision coefficients (also for huge tau)
import numpy as np
bad = 0
worst = 0.0
nlog = 0
for m in (2, 3, 14, 29, 30, 45, 100):
    for trial in range(8):
        e = random.choice([10, 20, 44])
        q = 1 << e
        p2 = random.randint(1, 4 * q)
        p1 = p2 + random.randint(1, max(2, int(q * random.choice([1e-6, 1e-3, 0.1, 3, 40]))))
        if trial >= 6:                       # huge tau (logarithmic branch of coeffs_fast)
            p2 = random.randint(1, 1 << (e // 2))
            p1 = p2 * random.randint(10 ** 6, 10 ** 9)
        G, _ = L.G_hom(m, p1, q)
        Gt = L.G_rec(m, p1, q)
        for k in range(m + 1):
            if Gt[k] * q ** k != G[k]:
                bad += 1
        A, rho = L.V_coeffs(m, Fraction(p1, q), Fraction(p2, q))
        dref, invref = L.normalised(m, A)
        d, inv, logA0 = L.coeffs_fast(m, p1, p2, q)
        if (p1 / p2) ** m > 1e150 if m * math.log(p1 / p2) < 700 else True:
            nlog += 1
        dev = float(np.max(np.abs(d[1:] - dref[1:]) / np.maximum(np.abs(dref[1:]), 1e-290)))
        worst = max(worst, dev)
        if 0 < invref < float('inf') and inv > 0:
            worst = max(worst, abs(inv - invref) / invref)
check("6. G_rec = G_hom exactly; coeffs_fast = exact coefficients (56 pairs, %d of them on the logarithmic branch)" % nlog,
      bad == 0 and worst < 1e-12, "max rel dev %.2e" % worst)

print("ALL PASS" if ok else "SOME CHECKS FAILED")
