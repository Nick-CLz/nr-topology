"""
N3-slack_0_selftest.py -- validation of N3-slack_lib.py (no statement of the handoff is tested here, only my tools).

 T1  g_k coefficients (multinomial formula) against a brute force Laurent expansion of (C + w + 1/w)^m, m <= 12.
 T2  eo(): power series branch against the connection-formula branch on the overlap 0.3 <= z <= 0.7.
 T3  eo() against mpmath.hyp2f1 (independent implementation) on (0,2), incl. points very close to 0 and to 2.
 T4  the derivative output: Wronskian identity  g_e (C g_o') - (C g_e') g_o = C (1 - C^2/4)^(m-1/2).
 T5  polynomial cases: g_k = g_k(0) g_e(.;k^2) (m-k even), g_k = g_k'(0) g_o(.;k^2) (m-k odd), value and derivative.
 T6  value at C = 2:  b(2) = (m^2 - nu)/(2m-1) for both solutions (when g(2) != 0).
 T7  Del_k = L_k - Lambda_k of N3-slack_d_chain.py against the integral of d_W = C W/(g_e g_o) (quadrature, mpmath 2F1).
 T8  S of N3-slack_d_chain.py against a naive evaluation from the definition in the handoff (tb_k = b_e(.;k^2) below 2
     for ALL k, beta_k above 2), using only mpmath.hyp2f1 and floating multinomial sums.
Precision: eo_safe() with 45 controlled digits (T2-T4), 60 digits (T5, T6); tolerance 1e-40 (relative).
"""
import os
import sys
import random
import importlib.util
from fractions import Fraction
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("n3lib", os.path.join(HERE, "N3-slack_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
import mpmath as mp

mp.mp.dps = 60
TOL = mp.mpf(10) ** (-40)
random.seed(20261226)
bad = 0


def rel(a, b):
    a = mp.mpf(a)
    b = mp.mpf(b)
    s = max(abs(a), abs(b))
    return abs(a - b) / s if s != 0 else mp.mpf(0)


# ---------------------------------------------------------------- T1
def brute(m):
    # Laurent polynomial in w with polynomial coefficients in C: dict {wpow: {Cpow: coeff}}
    P = {0: {0: 1}}
    for _ in range(m):
        Q = {}
        for wp, pc in P.items():
            for cp, co in pc.items():
                for dw, dc in ((0, 1), (1, 0), (-1, 0)):
                    d = Q.setdefault(wp + dw, {})
                    d[cp + dc] = d.get(cp + dc, 0) + co
        P = Q
    return P


n1 = 0
for m in range(1, 13):
    P = brute(m)
    for k in range(0, m + 1):
        if {e: c for e, c in P[k].items() if c != 0} != lib.gk_coeffs(m, k):
            bad += 1
            print("T1 FAIL", m, k)
        n1 += 1
print("T1  multinomial formula for g_k = brute force expansion: %d cases (m <= 12)" % n1)


# ---------------------------------------------------------------- T2, T3, T4
def rand_nu(m):
    r = random.random()
    if r < 0.3:
        k = random.randint(0, m)
        return Fraction(k * k)
    if r < 0.5:
        return Fraction(random.randint(0, 1000 * m * m), 1000)
    if r < 0.65:
        return -Fraction(random.randint(0, 3000 * m * m), 1000)
    if r < 0.8:
        return Fraction(m * m) - Fraction(random.randint(0, 2000 * m), 1000)       # just below m^2
    if r < 0.9:
        return Fraction(m * m)
    return Fraction((m - 1) ** 2)


def hyp_ref(m, nu, C, which):
    """g and C g' from mpmath.hyp2f1 (real nu >= 0 only)."""
    kap = mp.sqrt(lib.mpq(nu))
    z = lib.mpq(C) ** 2 / 4
    Cq = lib.mpq(C)
    if which == 0:
        a, b, c = -(m + kap) / 2, -(m - kap) / 2, mp.mpf(1) / 2
        F = mp.hyp2f1(a, b, c, z)
        dF = a * b / c * mp.hyp2f1(a + 1, b + 1, c + 1, z)
        return F, 2 * z * dF
    a, b, c = (1 - m - kap) / 2, (1 - m + kap) / 2, mp.mpf(3) / 2
    F = mp.hyp2f1(a, b, c, z)
    dF = a * b / c * mp.hyp2f1(a + 1, b + 1, c + 1, z)
    return Cq * F, Cq * F + Cq * 2 * z * dF


mx2 = mp.mpf(0)
n2 = 0
for _ in range(300):
    m = random.choice([1, 2, 3, 5, 7, 8, 13, 20, 29, 30, 44, 60, 61, 100])
    nu = rand_nu(m)
    z = Fraction(random.randint(300, 700), 1000)
    # C = 2 sqrt(z) must be rational: take C rational and recompute z
    C = Fraction(int(2000 * float(z) ** 0.5), 1000)
    for which in (0, 1):
        g1, d1 = lib.eo_safe(m, nu, C, which, 45, "direct")
        g2, d2 = lib.eo_safe(m, nu, C, which, 45, "conn")
        e = max(rel(g1, g2), rel(d1, d2))
        mx2 = max(mx2, e)
        n2 += 1
        if e > TOL:
            bad += 1
            print("T2 FAIL", m, nu, C, which, mp.nstr(e, 5))
print("T2  series branch = connection branch on the overlap: %d cases, max relative difference %s" % (n2, mp.nstr(mx2, 3)))

mx3 = mp.mpf(0)
mx4 = mp.mpf(0)
n3 = 0
Cs_special = [Fraction(1, 10 ** 12), Fraction(1, 10 ** 6), Fraction(1, 100), Fraction(2) - Fraction(1, 10 ** 3),
              Fraction(2) - Fraction(1, 10 ** 8), Fraction(2) - Fraction(1, 10 ** 15), Fraction(141, 100), Fraction(142, 100)]
for it in range(260):
    m = random.choice([1, 2, 3, 5, 7, 8, 13, 20, 29, 30, 44, 60, 61, 100])
    nu = rand_nu(m)
    if it < 8 * 14:
        C = Cs_special[it % 8]
    else:
        C = Fraction(random.randint(1, 1999), 1000)
    ge, dge = lib.eo_safe(m, nu, C, 0, 45)
    go, dgo = lib.eo_safe(m, nu, C, 1, 45)
    # T4 Wronskian
    W = lib.wronskian(m, C)
    lhs = ge * dgo - dge * go
    rhs = lib.mpq(C) * W
    # the identity is tested relative to the natural size of the two products (cancellation is inherent)
    e4 = abs(lhs - rhs) / ((abs(ge) + abs(dge)) * (abs(go) + abs(dgo)))
    mx4 = max(mx4, e4)
    if e4 > TOL:
        bad += 1
        print("T4 FAIL", m, nu, C, mp.nstr(e4, 5))
    if nu >= 0:
        for which, (g, d) in ((0, (ge, dge)), (1, (go, dgo))):
            mp.mp.dps = 90
            gr, dr = hyp_ref(m, nu, C, which)
            mp.mp.dps = 60
            e = max(rel(g, gr), abs(d - dr) / max(abs(gr), abs(dr)))
            mx3 = max(mx3, e)
            n3 += 1
            if e > TOL:
                bad += 1
                print("T3 FAIL", m, nu, C, which, mp.nstr(e, 5))
print("T3  eo() = mpmath.hyp2f1 (nu >= 0): %d cases, max relative difference %s" % (n3, mp.nstr(mx3, 3)))
print("T4  Wronskian identity g_e (C g_o') - (C g_e') g_o = C (1-C^2/4)^(m-1/2): 260 cases, max relative defect %s" % mp.nstr(mx4, 3))

# ---------------------------------------------------------------- T5
mx5 = mp.mpf(0)
n5 = 0
for m in [1, 2, 3, 4, 7, 8, 29, 30, 60]:
    for k in range(0, m + 1):
        for C in [Fraction(1, 1000), Fraction(1, 2), Fraction(7, 5), Fraction(3, 2), Fraction(199, 100), Fraction(2)]:
            g, dg = lib.gk_exact(m, k, C)
            co = lib.gk_coeffs(m, k)
            which = (m - k) % 2
            lead = co[which]                    # g_k(0) or g_k'(0)
            ge, dge = lib.eo(m, Fraction(k * k), C, which)
            e = max(rel(lead * ge, lib.mpq(g)), abs(lead * dge - lib.mpq(dg)) / lib.mpq(g))
            mx5 = max(mx5, e)
            n5 += 1
            if e > TOL:
                bad += 1
                print("T5 FAIL", m, k, C, mp.nstr(e, 5))
print("T5  g_k = g_k(0) g_e(.;k^2) or g_k'(0) g_o(.;k^2) by parity of m-k, values and derivatives: %d cases, max rel. diff. %s" % (n5, mp.nstr(mx5, 3)))

# ---------------------------------------------------------------- T6
mx6 = mp.mpf(0)
n6 = 0
for m in [1, 2, 3, 7, 8, 29, 30, 60, 61]:
    for nu in [Fraction(0), Fraction(1), Fraction(m * m), Fraction((m - 1) ** 2), Fraction(m * m, 3), -Fraction(5 * m * m, 2), Fraction(m * m) - Fraction(1, 7)]:
        for which in (0, 1):
            g, dg = lib.eo(m, nu, Fraction(2), which)
            if abs(g) < mp.mpf(10) ** (-40):
                continue
            e = abs(dg / g - lib.mpq(Fraction(m * m) - nu) / (2 * m - 1))
            mx6 = max(mx6, e)
            n6 += 1
            if e > TOL:
                bad += 1
                print("T6 FAIL", m, nu, which, mp.nstr(e, 5))
print("T6  b(2) = (m^2-nu)/(2m-1) for g_e and g_o: %d cases, max defect %s" % (n6, mp.nstr(mx6, 3)))

# ---------------------------------------------------------------- T7
# Del_k = L_k - Lambda_k as used in N3-slack_d_chain.py (logarithm of ratios) against int d_W dC/C, d_W = C W/(g_e g_o)
spec2 = importlib.util.spec_from_file_location("n3chain", os.path.join(HERE, "N3-slack_d_chain.py"))
chn = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(chn)
mx7 = mp.mpf(0)
n7 = 0
for m, C1, C2 in [(7, Fraction(6, 5), Fraction(3, 10)), (8, Fraction(19, 10), Fraction(1)), (29, Fraction(1, 10), Fraction(1, 20)), (30, Fraction(3, 2), Fraction(1, 5)), (12, Fraction(5), Fraction(1, 2))]:
    mp.mp.dps = 60
    r = chn.chain(m, C1, C2)
    Chi = min(C1, Fraction(2))
    for k in range(m + 1):
        if (m - k) % 2 == 0:
            continue
        lead = lib.gk_coeffs(m, k)[1]

        def dW(t):
            # C = e^t is not rational: evaluate with mpmath.hyp2f1 (independent of lib.eo)
            Cq = mp.exp(t)
            z = Cq * Cq / 4
            ge = mp.hyp2f1(-(m + k) / mp.mpf(2), -(m - k) / mp.mpf(2), mp.mpf(1) / 2, z)
            go = Cq * mp.hyp2f1((1 - m - k) / mp.mpf(2), (1 - m + k) / mp.mpf(2), mp.mpf(3) / 2, z)
            return Cq * (1 - z) ** (m - mp.mpf(1) / 2) / (ge * go)

        mp.mp.dps = 30
        a_, b_ = mp.log(lib.mpq(C2)), mp.log(lib.mpq(Chi))
        val = mp.quad(dW, mp.linspace(a_, b_, 7))
        e = abs(val / r["Del"][k] - 1)
        mx7 = max(mx7, e)
        n7 += 1
        if e > mp.mpf(10) ** (-20):
            bad += 1
            print("T7 FAIL", m, k, C1, C2, mp.nstr(e, 5))
mp.mp.dps = 60
print("T7  Del_k of the chain script = int C W/(g_e g_o) dC/C (quadrature, 2F1 from mpmath): %d cases, max relative difference %s" % (n7, mp.nstr(mx7, 3)))

# ---------------------------------------------------------------- T8
# S of the chain script against a naive evaluation that uses only mpmath.hyp2f1 (also for the polynomials g_k)
mx8 = mp.mpf(0)
for m, C1, C2 in [(7, Fraction(6, 5), Fraction(3, 10)), (30, Fraction(21, 10), Fraction(19, 10)), (29, Fraction(4), Fraction(1)), (8, Fraction(1, 5), Fraction(1, 6)), (13, Fraction(3), Fraction(5, 2))]:
    mp.mp.dps = 60
    r = chn.chain(m, C1, C2)
    mp.mp.dps = 80
    n = m + 1

    def gpoly(k, C):          # g_k by direct multinomial sum in mpf (independent of gk_exact's integer code path)
        Cq = lib.mpq(C)
        return mp.fsum(mp.factorial(m) / (mp.factorial(l) * mp.factorial(l + k) * mp.factorial(m - 2 * l - k)) * Cq ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))

    def gev(k, C):
        z = lib.mpq(C) ** 2 / 4
        return mp.hyp2f1(-(m + k) / mp.mpf(2), -(m - k) / mp.mpf(2), mp.mpf(1) / 2, z)

    tau = mp.log(lib.mpq(C1) / lib.mpq(C2))
    Chi = min(C1, Fraction(2))
    Cmid = max(C2, Fraction(2))
    Lk = [mp.log(gpoly(k, C1) / gpoly(k, C2)) for k in range(m + 1)]
    Lamk = []
    for k in range(m + 1):
        if C2 >= 2:
            Lamk.append(Lk[k])
        else:
            lam = mp.log(gev(k, Chi) / gev(k, C2))
            if C1 > 2:
                lam += mp.log(gpoly(k, C1) / gpoly(k, Cmid))
            Lamk.append(lam)
    Sn = mp.cosh(m * tau) - mp.cosh(Lamk[0]) - 2 * mp.fsum((1 - mp.mpf(k) / n) * (mp.cosh(Lk[k]) - mp.cosh(Lamk[k])) for k in range(1, m) if (m - k) % 2 == 1)
    e = abs(Sn / r["S"] - 1)
    # also: Lambda_k = L_k for m-k even when the even solution is used for ALL k (this is the definition in the handoff)
    e2 = max(abs(Lamk[k] - Lk[k]) for k in range(m + 1) if (m - k) % 2 == 0)
    mx8 = max(mx8, e, e2)
    if e > mp.mpf(10) ** (-45) or e2 > mp.mpf(10) ** (-45):
        bad += 1
        print("T8 FAIL", m, C1, C2, mp.nstr(e, 5), mp.nstr(e2, 5))
mp.mp.dps = 60
print("T8  S of the chain script = naive evaluation with tb_k = b_e(.;k^2) for ALL k below 2 (mpmath.hyp2f1): 5 pairs, max relative difference %s" % mp.nstr(mx8, 3))

print("SELFTEST", "ALL OK" if bad == 0 else "FAILURES: %d" % bad)
sys.exit(0 if bad == 0 else 1)
