"""R02-stieltjes, script 7: Lemma lem:KC (Section 9) against Lemma lem:stieltjes.

 A. EXACT (Fractions): g_k(2) = binom(2m, m+k), g_k'(2) = m binom(2m-2, m-1+k),
    beta_k(2) = (m^2-k^2)/(2m-1) for 2 <= m <= 40, 0 <= k <= m, from the polynomials g_k.
 B. NUMERICAL (mpmath, 30 digits): for C = 2 cosh y > 2,
        beta_k(C) = C g_k'(C)/g_k(C)   (from the polynomial g_k)
    equals  coth(y) b(y;k^2)  and  (m^2-k^2) coth(y) int_0^infty rho_y(s)/(s+k^2) ds   (0 <= k < m),
    with the density rho_y of Lemma lem:stieltjes for p = m.
 C. NUMERICAL (numpy, double precision, m = 3, C = 3): the function K_C(theta) of the proof is computed
    on a grid; it is positive, has a logarithmic singularity at theta = 0, and its Fourier coefficients
    (1/2pi) int K_C e^{-ik theta} equal beta_k(C)/(m^2-k^2) for k < m.
"""
import os, sys, importlib.util, time, math
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
from fractions import Fraction as Fr
from math import comb, factorial
import numpy as np
from mpmath import mp, mpf, acosh, cosh, sinh, coth, pi

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r02lib", os.path.join(here, "R02-stieltjes_lib.py"))
L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)
t0 = time.time()

def gamma_kl(m, k, l):
    return Fr(factorial(m), factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))

def g_and_dg(m, k, C):
    g = sum(gamma_kl(m, k, l) * C ** (m - 2 * l - k) for l in range(0, (m - k) // 2 + 1))
    dg = sum(gamma_kl(m, k, l) * (m - 2 * l - k) * C ** (m - 2 * l - k - 1) for l in range(0, (m - k) // 2 + 1) if m - 2 * l - k >= 1)
    return g, dg

# ------------------------------------------------------------------ A
cnt = 0
for m in range(2, 41):
    for k in range(0, m + 1):
        g, dg = g_and_dg(m, k, Fr(2))
        assert g == comb(2 * m, m + k)
        assert dg == (m * comb(2 * m - 2, m - 1 + k) if m - 1 + k <= 2 * m - 2 else 0)
        assert 2 * dg / g == Fr(m * m - k * k, 2 * m - 1)
        cnt += 1
print("A. beta_k(2) = (m^2-k^2)/(2m-1), g_k(2), g_k'(2): exact, %d cases (2 <= m <= 40)" % cnt)

# ------------------------------------------------------------------ B
mp.dps = 30
worst_b = 0; worst_int = 0; cnt = 0
for m in (2, 3, 6, 11):
    for Cs in ('2.001', '2.5', '4', '30'):
        C = mpf(Cs); y = acosh(C / 2)
        tab = L.density_table(mpf(m), y, mpf(1) / 256)
        for k in range(0, m):
            g = sum(mpf(gamma_kl(m, k, l).numerator) / gamma_kl(m, k, l).denominator * C ** (m - 2 * l - k) for l in range(0, (m - k) // 2 + 1))
            dg = sum(mpf(gamma_kl(m, k, l).numerator) / gamma_kl(m, k, l).denominator * (m - 2 * l - k) * C ** (m - 2 * l - k - 1)
                     for l in range(0, (m - k) // 2 + 1) if m - 2 * l - k >= 1)
            beta = C * dg / g
            v1 = coth(y) * L.b_of(mpf(m), y, k * k)
            v2 = coth(y) * L.stieltjes_rhs(mpf(m), tab, k * k)
            worst_b = max(worst_b, abs(beta - v1) / beta); worst_int = max(worst_int, abs(beta - v2) / beta)
            cnt += 1
print("B. beta_k(C) vs coth(y) b(y;k^2): max rel. diff %s;  vs (m^2-k^2) coth(y) int rho_y/(s+k^2): max rel. diff %s  (%d cases, m in {2,3,6,11}, C in {2.001, 2.5, 4, 30})"
      % (mp.nstr(worst_b, 3), mp.nstr(worst_int, 3), cnt))

# ------------------------------------------------------------------ C
m = 3; C = 3.0; y = math.acosh(C / 2)
def D_int(p, y, t):
    w = math.exp(-2 * y)
    kap = 1j * t
    F = np.ones_like(kap); term = np.ones_like(kap)
    for l in range(p):
        term = term * ((l - p) * w / (l + 1)) * ((kap - p + l) / (kap + 1 + l))
        F = F + term
    return (1 - w) ** (2 * p) / np.abs(F) ** 2
tx, tw = np.polynomial.legendre.leggauss(30)
panels = [(0.0, 1.0)] + [(10.0 ** j, 10.0 ** (j + 1)) for j in range(0, 22)]
tt = np.concatenate([(a + b) / 2 + (b - a) / 2 * tx for a, b in panels])
twt = np.concatenate([(b - a) / 2 * tw for a, b in panels])
D = D_int(m, y, tt)
ux, uw = np.polynomial.legendre.leggauss(300)
u = (ux + 1) / 2; uwt = uw / 2
th = np.pi * u ** 4; thw = uwt * 4 * np.pi * u ** 3
cothy = math.cosh(y) / math.sinh(y)
# K_C(theta) = coth(y) int rho_y(s) pi cosh(sqrt s (pi-theta))/(sqrt s sinh(pi sqrt s)) ds,  s = t^2
base = twt * 2 * tt * D / (tt ** 2 + m * m) / (-np.expm1(-2 * np.pi * tt))
K = lambda a: cothy * np.sum(base * (np.exp(-tt * a) + np.exp(-tt * (2 * np.pi - a))))
Kg = np.array([K(a) for a in th])
print("C. m = 3, C = 3: K_C > 0 on the grid: %s, K_C(pi) = %.6f; near theta = 0: K_C(theta) - 2 coth(y) log(1/theta) = %.6f, %.6f, %.6f at theta = 1e-4, 1e-8, 1e-12 (logarithmic singularity)"
      % (bool(Kg.min() > 0), K(np.pi), K(1e-4) - 2 * cothy * math.log(1e4), K(1e-8) - 2 * cothy * math.log(1e8), K(1e-12) - 2 * cothy * math.log(1e12)))
for k in range(0, m + 2):
    Khat = float(np.sum(thw * Kg * np.cos(k * th)) / np.pi)
    if k < m:
        g, dg = g_and_dg(m, k, Fr(3))
        beta = float(3 * dg / g)
        print("   k=%d: Khat(k) = %.12f,  beta_k(C)/(m^2-k^2) = %.12f" % (k, Khat, beta / (m * m - k * k)))
    else:
        print("   k=%d: Khat(k) = %.12f  (k >= m: finite; for k = m both sides of the identity of the lemma vanish)" % (k, Khat))
print("time %.1f s" % (time.time() - t0))
