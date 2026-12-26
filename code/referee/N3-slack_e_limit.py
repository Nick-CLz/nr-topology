"""
N3-slack_e_limit.py -- the slack in the limit tau -> 0 on a dense grid of C in (0,2)  (the most delicate regime:
S is of second order in tau there).

Usage:  python3 N3-slack_e_limit.py M_LO M_HI

For 0 < C < 2 and C_1 = C e^(tau/2), C_2 = C e^(-tau/2), tau -> 0:
     2 S / tau^2  ->  s(C) := m^2 - b_e(C;0)^2 - 2 sum_{0<k<m, m-k odd} c_k (beta_k(C)^2 - b_e(C;k^2)^2),
     2 (cosh(m tau) - cosh Lambda_0)/tau^2 -> s0(C) := m^2 - b_e(C;0)^2.
With d_k = beta_k - b_e(.;k^2) = C (1-C^2/4)^(m-1/2) g_k'(0) / (g_e(C;k^2) g_k(C))  (m-k odd; Wronskian, no cancellation):
     beta_k^2 - b_e^2 = d_k (2 beta_k - d_k).
The proof of step 3 (limit of its chain) gives  s(C) >= (m^2 - mu_0^2) - 4 Sig1 = 2 * bracket1.

Checked at every grid point (beta_k exact rational, g_e with 45 controlled digits, everything else 50 digits):
   L1  0 < d_k < 1 and b_e(C;k^2) = beta_k - d_k > 0   for all k with m-k odd (including k = 0 for odd m)
   L2  beta_k <= mu_k,  b_e(C;0) <= mu_0
   L3  per k:  d_k (2 beta_k - d_k) <= 2 d_k beta_k <= 2 beta_k <= 2 mu_k           (the pointwise chain)
   L4  s(C) >= 2 bracket1 (exact Sig1)  [and >= 2 bracket1 with the Hermite-Hadamard bound, which is > 0 iff m >= 7]
   L5  s(C) > 0
Printed per m: min over the grid of s/s0 (= lim S/slack) and where; min of s/(2 bracket1); max over k and C of d_k.
"""
import os
import sys
import importlib.util
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("n3lib", os.path.join(HERE, "N3-slack_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
import mpmath as mp

mp.mp.dps = 50
F = Fraction
mlo = int(sys.argv[1])
mhi = int(sys.argv[2])
bad = 0
N = 160


def grid(m):
    g = [F(2 * i, N) for i in range(1, N)]
    g += [F(c, 100 * m) for c in (25, 50, 100, 150, 170, 200, 300, 500)]
    g += [F(1, 10 ** 6), F(1, 1000), F(2) - F(1, 1000), F(2) - F(1, 10 ** 6)]
    return sorted(set(c for c in g if 0 < c < 2))


for m in range(mlo, mhi + 1):
    n = m + 1
    ks = [k for k in range(0, m) if (m - k) % 2 == 1]            # includes k = 0 when m is odd
    O = [k for k in ks if k > 0]
    mu = {k: lib.mu(m, k) for k in range(m + 1)}
    s1 = sum(F(n - k, n) * mu[k] for k in O)
    br1 = (m * m - mu[0] ** 2) / 2 - 2 * s1
    HH = F(m * m * (2 * m + 3), 12 * (m + 1))
    br1b = (m * m - mu[0] ** 2) / 2 - 2 * HH
    lead = {k: lib.gk_coeffs(m, k)[1] for k in ks}               # g_k'(0)
    best = None
    best4 = None
    maxd = (mp.mpf(0), None)
    for C in grid(m):
        Cq = lib.mpq(C)
        W = lib.wronskian(m, C)
        d = {}
        be = {}
        bt = {}
        for k in ks:
            g, dg = lib.gk_exact(m, k, C)
            beta = dg / g
            ge = lib.eo_safe(m, F(k * k), C, 0, 45)[0]
            dk = Cq * W * lead[k] / (ge * lib.mpq(g))
            d[k] = dk
            bt[k] = beta
            be[k] = lib.mpq(beta) - dk
            ok = (0 < dk < 1) and be[k] > 0 and beta <= mu[k]
            if dk > maxd[0]:
                maxd = (dk, (k, C))
            if k in O:
                b = lib.mpq(beta)
                t1 = dk * (2 * b - dk)
                ok = ok and t1 <= 2 * dk * b <= 2 * b <= 2 * lib.mpq(mu[k])
            if not ok:
                bad += 1
                print("FAIL L1-L3 m=%d k=%d C=%s d=%s be=%s" % (m, k, C, mp.nstr(dk, 10), mp.nstr(be[k], 10)))
        if m % 2 == 1:
            be0 = be[0]
        else:
            g, dg = lib.gk_exact(m, 0, C)
            be0 = lib.mpq(dg / g)
        if not be0 <= lib.mpq(mu[0]):
            bad += 1
            print("FAIL L2 m=%d C=%s" % (m, C))
        s0 = m * m - be0 ** 2
        s = s0 - 2 * mp.fsum(lib.mpq(F(n - k, n)) * d[k] * (2 * lib.mpq(bt[k]) - d[k]) for k in O)
        if not s > 0:
            bad += 1
            print("FAIL L5 m=%d C=%s s=%s" % (m, C, mp.nstr(s, 10)))
        if not s >= 2 * lib.mpq(br1):
            bad += 1
            print("FAIL L4 m=%d C=%s s=%s 2br1=%s" % (m, C, mp.nstr(s, 10), mp.nstr(2 * lib.mpq(br1), 10)))
        r = s / s0
        if best is None or r < best[0]:
            best = (r, C)
        if br1 > 0:
            r4 = s / (2 * lib.mpq(br1))
            if best4 is None or r4 < best4[0]:
                best4 = (r4, C)
    print("m=%3d: %d points; min s/s0 = %s at C = %s (m C = %.3f); 2*bracket1 = %s (exact Sig1), %s (bound); min s/(2 bracket1) = %s at C = %s; max d_k = 1 - %s (k=%s, C=%s)"
          % (m, len(grid(m)), mp.nstr(best[0], 7), best[1], float(best[1] * m), mp.nstr(2 * lib.mpq(br1), 6), mp.nstr(2 * lib.mpq(br1b), 6),
             mp.nstr(best4[0], 6) if best4 else "n/a", best4[1] if best4 else "n/a", mp.nstr(1 - maxd[0], 4), maxd[1][0], maxd[1][1]))

print("LIMIT m=%d..%d" % (mlo, mhi), "ALL OK" if bad == 0 else "FAILURES: %d" % bad)
sys.exit(0 if bad == 0 else 1)
